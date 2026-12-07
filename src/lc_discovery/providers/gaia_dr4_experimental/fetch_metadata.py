"""Check and flatten a Gaia DR4 ``EPOCH_PHOTOMETRY_CCD`` product.

Time metadata comes from the product's own TIMESYS. The CCD sampling
issues two PhotCals (docs/providers/gaia_dr4_experimental.md, section 4):

- ``mag``: the product's own PhotCal (filter, 3328.164 Jy, Vega,
  wavelength), plus reference magnitude 0, the meaning of a Vega zero-point
  flux (the flux of a magnitude-0 source); converts magnitudes to Jy. The
  magnitudes are the archive's, on the processing zero point (v3.4).
- ``flux``, ``flux_error`` (electron/s): the pair (1 electron/s, G0) with
  the official DR4 G0 (v3.5), ``config.GAIA_DR4_G_ZERO_POINT_MAG``. G0 is not
  in the product (see config.py and
  docs/providers/gaia_dr4_experimental/gaia_dr4_photometric_calibration.md).

The two zero points differ by 0.0036 mag, so flux -> mag with the issued
PhotCal gives the archive ``mag`` + 0.0036. This is stated in the product:
in each PhotCal GROUP's DESCRIPTION, in the FIELD descriptions and in an
INFO ``photometric_system``. Every product is checked first: its own ``mag``
and ``flux`` must give the processing G0
(``config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG``) within
``config.ZERO_POINT_CHECK_TOLERANCE_MAG``, otherwise nothing is issued.
"""

from __future__ import annotations

import io
import logging
from dataclasses import dataclass

import numpy as np
from astropy.io.votable import parse as parse_votable
from astropy.table import MaskedColumn, Table
from volightcurve import PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.providers.gaia_dr4_experimental import config

logger = logging.getLogger(__name__)

_UT_FILTER_ID = "photdm:photometryfilter.identifier"
_UT_ZP_FLUX = "photdm:photcal.zeropoint.flux.value"
_UT_ZP_MAG = ("photdm:photcal.zeropoint.referencemagnitudevalue", "photdm:photcal.zeropoint.referencemagnitude.value")
_UT_MAG_SYS = "photdm:photcal.magnitudesystem.type"
_UT_WAVELENGTH = "photdm:photometryfilter.spectrallocation.value"

# (issued name, SM column, AF column)
_FLAT_SERIES = (
    ("obs_time", "sm_obs_time", "af_obs_time"),
    ("flux", "sm_flux", "af_flux"),
    ("flux_error", "sm_flux_error", "af_flux_error"),
    ("flux_over_error", "sm_flux_over_error", "af_flux_over_error"),
    ("mag", "sm_mag", "af_mag"),
)
_FLUX_OUTPUTS = ("flux", "flux_error")
_MAG_OUTPUTS = ("mag",)
_CALIBRATED_OUTPUTS = _FLUX_OUTPUTS + _MAG_OUTPUTS
_TRANSIT_COLUMNS = ("transit_id", "transit_acq_flags", "transit_proc_flags")

_G_OFFSET_MAG = round(config.GAIA_DR4_G_ZERO_POINT_MAG - config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG, 4)

# Texts written into the issued VOTable. They state values from config, so a
# changed constant changes the text with it.
_FLUX_PHOTCAL_DESCRIPTION = (
    f"Gaia DR4 official G zero point (passbands v3.5): {config.GAIA_DR4_G_ZERO_POINT_MAG} mag "
    f"for {config.GAIA_DR4_G_ZERO_POINT_FLUX:g} electron/s. Added by lc_discovery; the archive "
    "product does not carry it. The archive mag column was computed with the processing zero "
    f"point (passbands v3.4), {config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG} mag, so flux converted "
    f"with this calibration gives mag + {_G_OFFSET_MAG} (G_v3.5 = G_archive + {_G_OFFSET_MAG}). "
    f"Sources: {config.PHOTOMETRIC_SYSTEM_REFERENCES}."
)
_MAG_PHOTCAL_DESCRIPTION = (
    "Calibration of the archive mag column, from the archive product's own PhotCal "
    "(filter, zero-point flux, magnitude system, wavelength). Reference magnitude 0 is added "
    "by lc_discovery: a Vega zero-point flux is the flux of a magnitude-0 source. The "
    "magnitudes are the archive's, computed with the processing G zero point (passbands v3.4), "
    f"{config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG} mag for 1 electron/s; on the official DR4 "
    f"system (passbands v3.5, {config.GAIA_DR4_G_ZERO_POINT_MAG} mag) G = mag + {_G_OFFSET_MAG}. "
    f"Sources: {config.PHOTOMETRIC_SYSTEM_REFERENCES}."
)
# FIELD descriptions. Columns taken from the archive carry the archive's own
# DESCRIPTION (see _archive_description); the texts below are added after it.
_CALIBRATION_NOTES = {
    "flux": (
        "Its PhotCal uses the official DR4 G zero point "
        f"{config.GAIA_DR4_G_ZERO_POINT_MAG} (v3.5)."
    ),
    "flux_error": "Same PhotCal as flux.",
    "mag": (
        "Values as in the Gaia archive, computed with the processing zero point "
        f"{config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG} (v3.4). Official DR4 (v3.5) G = mag + "
        f"{_G_OFFSET_MAG}; converting flux with its PhotCal gives that value, not this one."
    ),
}
_TRANSIT_NOTE = "Repeated on every row of the transit."

# Columns lc_discovery adds; names, UCDs and texts agreed with the developer.
_CCD_STRIP = "ccd_strip"
_CCD_STRIP_UCD = "meta.id"
_CCD_STRIP_DESCRIPTION = (
    "The Gaia focal-plane CCD strip that took this observation: SM (sky mapper; "
    "archive sm_* columns) or AF (astrometric field; archive af_* arrays)."
)
_AF_POSITION = "af_position"
_AF_POSITION_DESCRIPTION = (
    "Position (1-9) of this observation in its transit's archive af_* arrays; "
    "empty for SM rows. Not a confirmed AF strip number."
)
_PHOTOMETRIC_SYSTEM_INFO = {
    "name": "photometric_system",
    "value": "Gaia DR4 G: flux PhotCal v3.5 (official), mag column v3.4 (processing)",
    "content": (
        f"Gaia DR4 publishes two G zero points for fluxes in electron/s: "
        f"{config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG} (passbands v3.4, used to compute every "
        f"archive magnitude) and {config.GAIA_DR4_G_ZERO_POINT_MAG} (passbands v3.5, the official "
        "released value). The flux PhotCal here uses the official value; the mag column is the "
        f"archive's. Hence converting flux with its PhotCal gives mag + {_G_OFFSET_MAG}, not the "
        f"mag column. Sources: "
        f"{config.PHOTOMETRIC_SYSTEM_REFERENCES}."
    ),
}


@dataclass(frozen=True)
class ArchivePhotCal:
    """Calibration exactly as one archive PhotCal GROUP declares it."""

    filter_id: str
    zp_flux: float
    zp_flux_unit: str
    magnitude_system: str
    zp_mag: float | None
    zp_mag_unit: str | None
    effective_wavelength: float | None
    effective_wavelength_unit: str | None
    field_refs: tuple[str, ...]

    def photometry_filter(self) -> PhotometryFilter:
        """Returns the filter exactly as the product declares it.

        Returns:
            PhotometryFilter: Filter identifier and effective wavelength.
        """
        return PhotometryFilter(
            filter_id=self.filter_id,
            spectral_location=self.effective_wavelength,
            spectral_location_unit=self.effective_wavelength_unit,
        )

    def mag_photdm(self) -> PhotDM:
        """PhotDM for magnitude columns: the product's Jy zero point.

        The product declares the zero-point flux (Jy) but not the magnitude it
        belongs to. A Vega zero-point flux is the flux of a magnitude-0
        source, so the reference magnitude is 0 unless the product declares
        one. This reading is ours, not the archive's (provider note, section 4).
        The DESCRIPTION says so and names the zero point of these magnitudes.

        Returns:
            PhotDM: Converts these magnitudes to flux density in Jy.
        """
        photometry_filter = self.photometry_filter()
        photcal = PhotCal(
            zp_flux=self.zp_flux,
            zp_flux_unit=self.zp_flux_unit,
            zp_mag=self.zp_mag if self.zp_mag is not None else 0.0,
            zp_mag_unit=self.zp_mag_unit or "mag",
            mag_sys=self.magnitude_system,
            photometry_filter=photometry_filter,
            description=_MAG_PHOTCAL_DESCRIPTION,
        )
        return PhotDM(photcal=photcal, photometry_filter=photometry_filter)

    def flux_photdm(self, flux_unit: str) -> PhotDM:
        """PhotDM for electron/s flux columns: the pair (1 flux_unit, G0).

        G0 is ``config.GAIA_DR4_G_ZERO_POINT_MAG``, the official DR4 value
        (passbands v3.5), not a product value; see config.py. Filter,
        magnitude system and wavelength are the product's. The DESCRIPTION
        states G0, its sources, and the 0.0036 mag offset from the archive mag.

        Args:
            flux_unit (str): Unit of the flux columns, as the product declares it.

        Returns:
            PhotDM: Converts these fluxes to Gaia G magnitudes.
        """
        photometry_filter = self.photometry_filter()
        photcal = PhotCal(
            zp_flux=config.GAIA_DR4_G_ZERO_POINT_FLUX,
            zp_flux_unit=flux_unit,
            zp_mag=config.GAIA_DR4_G_ZERO_POINT_MAG,
            zp_mag_unit="mag",
            mag_sys=self.magnitude_system,
            photometry_filter=photometry_filter,
            description=_FLUX_PHOTCAL_DESCRIPTION,
        )
        return PhotDM(photcal=photcal, photometry_filter=photometry_filter)


def _fail(source_id, message: str) -> ValueError:
    """Builds a ``ValueError`` naming the provider and source.

    Args:
        source_id: Gaia DR4 source identifier.
        message (str): What is wrong with the product.

    Returns:
        ValueError: Error to raise.
    """
    return ValueError(
        f"{config.DISPLAY_NAME}: EPOCH_PHOTOMETRY_CCD product for source_id {source_id} {message}"
    )


def _text(value) -> str | None:
    """Returns a PARAM value as stripped text, or ``None`` when empty.

    Args:
        value: Astropy PARAM value.

    Returns:
        str or None: Text value.
    """
    if value is None or value is np.ma.masked:
        return None
    if isinstance(value, bytes):
        value = value.decode()
    text = str(value).strip()
    return text or None


def _number(value) -> float | None:
    """Returns a PARAM value as a finite float, or ``None``.

    Args:
        value: Astropy PARAM value.

    Returns:
        float or None: Numeric value.
    """
    if value is None or value is np.ma.masked:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if np.isfinite(number) else None


def _parse(raw_bytes: bytes, source_id):
    """Parses product bytes as a VOTable.

    Args:
        raw_bytes (bytes): Downloaded product.
        source_id: Gaia DR4 source identifier, for errors.

    Returns:
        tuple: (VOTableFile, first TableElement).

    Raises:
        ValueError: When the bytes are not a VOTable with a table.
    """
    try:
        votable = parse_votable(io.BytesIO(raw_bytes), verify="ignore")
        return votable, votable.get_first_table()
    except Exception as exc:
        head = raw_bytes[:80].decode("utf-8", "replace").strip()
        raise _fail(source_id, f"could not be parsed as a VOTable ({exc}); starts with {head!r}") from exc


def read_archive_photcal(table_element, *, source_id) -> ArchivePhotCal:
    """Reads the single PhotCal GROUP the archive attached to the product.

    Matches the GROUP by ``utype`` or ``name`` containing ``photcal`` in any
    case (Gaia DR4 writes ``PHOTCAL`` / ``PhotDM:PhotCal``).

    Args:
        table_element: Astropy VOTable ``TableElement``.
        source_id: Gaia DR4 source identifier, for errors.

    Returns:
        ArchivePhotCal: Declared calibration and the fields it references.

    Raises:
        ValueError: When there is not exactly one PhotCal GROUP, or it lacks
            a filter identifier, a zero-point flux with unit, or a magnitude system.
    """
    groups = [
        group
        for group in table_element.groups
        if "photcal" in (group.utype or "").lower() or "photcal" in (group.name or "").lower()
    ]
    if len(groups) != 1:
        raise _fail(source_id, f"has {len(groups)} PhotCal GROUPs; this provider expects exactly one.")
    group = groups[0]

    params = {}
    field_refs = []
    for entry in group.entries:
        kind = type(entry).__name__
        if kind == "FieldRef":
            field_refs.append(entry.ref)
        elif kind in ("Param", "ParamRef"):
            param = entry.get_ref() if kind == "ParamRef" else entry
            params[(param.utype or "").lower()] = param

    filter_param = params.get(_UT_FILTER_ID)
    zp_param = params.get(_UT_ZP_FLUX)
    sys_param = params.get(_UT_MAG_SYS)
    filter_id = _text(filter_param.value) if filter_param is not None else None
    zp_flux = _number(zp_param.value) if zp_param is not None else None
    zp_unit = str(zp_param.unit) if zp_param is not None and zp_param.unit is not None else None
    mag_sys = _text(sys_param.value) if sys_param is not None else None
    missing = [
        name
        for name, value in (
            ("filter identifier", filter_id),
            ("zero-point flux", zp_flux),
            ("zero-point flux unit", zp_unit),
            ("magnitude system", mag_sys),
        )
        if value is None
    ]
    if missing:
        raise _fail(
            source_id,
            f"has a PhotCal GROUP without {', '.join(missing)}. "
            "This provider does not fill calibration in.",
        )

    zp_mag_param = next((params[ut] for ut in _UT_ZP_MAG if ut in params), None)
    wl_param = params.get(_UT_WAVELENGTH)
    return ArchivePhotCal(
        filter_id=filter_id,
        zp_flux=zp_flux,
        zp_flux_unit=zp_unit,
        magnitude_system=mag_sys,
        zp_mag=_number(zp_mag_param.value) if zp_mag_param is not None else None,
        zp_mag_unit=str(zp_mag_param.unit) if zp_mag_param is not None and zp_mag_param.unit else None,
        effective_wavelength=_number(wl_param.value) if wl_param is not None else None,
        effective_wavelength_unit=str(wl_param.unit) if wl_param is not None and wl_param.unit else None,
        field_refs=tuple(field_refs),
    )


def _require_timesys(votable, source_id):
    """Returns the product's single TIMESYS.

    Args:
        votable: Parsed VOTable file.
        source_id: Gaia DR4 source identifier, for errors.

    Returns:
        TimeSys element with ``timeorigin``, ``timescale``, ``refposition``.

    Raises:
        ValueError: When there is not exactly one TIMESYS, or it lacks an origin or scale.
    """
    timesys = list(votable.iter_timesys())
    if len(timesys) != 1:
        raise _fail(source_id, f"has {len(timesys)} TIMESYS elements; expected exactly one.")
    item = timesys[0]
    if item.timeorigin is None or not item.timescale:
        raise _fail(source_id, "has a TIMESYS without timeorigin or timescale.")
    return item


def _check_g_zero_point(flux, mag, *, source_id) -> float:
    """Checks that the product's own mag and flux use the processing G0.

    The archive computed ``mag = ZP - 2.5 * log10(flux)``, so
    ``mag + 2.5 * log10(flux)`` gives back the zero point it used. If that
    differs from ``config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG`` (v3.4) the
    archive magnitudes were recomputed (for example on the v3.5 system), and
    the texts this module writes about the mag column would be wrong.

    Args:
        flux: Flux values in electron/s (masked or NaN allowed).
        mag: Magnitudes of the same observations.
        source_id: Gaia DR4 source identifier, for errors.

    Returns:
        float: Median zero point implied by the product.

    Raises:
        ValueError: When no observation has both values, or the implied zero
            point differs from G0 by more than the tolerance.
    """
    flux = np.ma.filled(np.ma.asarray(flux, dtype=float), np.nan)
    mag = np.ma.filled(np.ma.asarray(mag, dtype=float), np.nan)
    usable = np.isfinite(flux) & np.isfinite(mag) & (flux > 0)
    if not usable.any():
        raise _fail(source_id, "has no observation with both flux and mag to check the G zero point.")
    implied = mag[usable] + 2.5 * np.log10(flux[usable])
    worst = float(np.max(np.abs(implied - config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG)))
    if worst > config.ZERO_POINT_CHECK_TOLERANCE_MAG:
        raise _fail(
            source_id,
            f"has magnitudes computed with a G zero point of {float(np.median(implied)):.5f} mag "
            f"(mag + 2.5*log10(flux)), not the processing value "
            f"{config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG}; worst difference {worst:.5f} mag. "
            "The archive magnitudes have changed: revise the zero points and texts in config.py "
            "and fetch_metadata.py.",
        )
    return float(np.median(implied))


def _archive_description(field) -> str:
    """Returns a FIELD's archive DESCRIPTION, whitespace-normalised.

    Args:
        field: Astropy VOTable ``Field``.

    Returns:
        str: The text, or ``"(none in the archive)"`` when the archive gives none.
    """
    text = " ".join((field.description or "").split()).rstrip(".")
    return text or "(none in the archive)"


def _merged_description(out: str, sm_field, af_field) -> str:
    """Builds the description of a column merged from an SM column and an AF array.

    Args:
        out (str): Issued column name.
        sm_field: Archive ``sm_*`` FIELD.
        af_field: Archive ``af_*`` FIELD.

    Returns:
        str: Both archive descriptions, then any calibration note.
    """
    text = (
        f"SM rows ({sm_field.name}): {_archive_description(sm_field)}. "
        f"AF rows ({af_field.name}): {_archive_description(af_field)}."
    )
    note = _CALIBRATION_NOTES.get(out)
    return f"{text} {note}" if note else text


def _masked_values(cell) -> np.ma.MaskedArray:
    """Returns one array cell as a float masked array with NaN masked.

    Args:
        cell: Scalar or array table cell.

    Returns:
        numpy.ma.MaskedArray: 1-D values.
    """
    values = np.ma.masked_invalid(np.ma.asarray(cell, dtype=float).ravel())
    return values


def flatten_ccd_product(
    raw_bytes: bytes,
    *,
    source_id,
    ra_deg: float | None = None,
    dec_deg: float | None = None,
) -> bytes:
    """CCD sampling: issues one row per CCD observation (SM and each AF entry).

    Args:
        raw_bytes (bytes): Downloaded product.
        source_id: Gaia DR4 source identifier.
        ra_deg (float, optional): Source right ascension for the issued VOTable.
        dec_deg (float, optional): Source declination for the issued VOTable.

    Returns:
        bytes: VOTable written by ``volightcurve.write_vo_lightcurve``.

    Raises:
        ValueError: When the product lacks a column this layout needs, the
            archive PhotCal does not cover it, or no observation has a time.
    """
    votable, table_element = _parse(raw_bytes, source_id)
    timesys = _require_timesys(votable, source_id)
    archive_photcal = read_archive_photcal(table_element, source_id=source_id)
    if archive_photcal.filter_id != config.GAIA_DR4_G_FILTER_IDENTIFIER:
        raise _fail(
            source_id,
            f"is calibrated for {archive_photcal.filter_id!r}; the electron/s zero point "
            f"this provider adds is for {config.GAIA_DR4_G_FILTER_IDENTIFIER!r} only.",
        )
    table = table_element.to_table()
    fields = {field.name: field for field in table_element.fields}

    needed = [name for _out, sm, af in _FLAT_SERIES for name in (sm, af)] + list(_TRANSIT_COLUMNS)
    absent = [name for name in needed if name not in table.colnames]
    if absent:
        raise _fail(source_id, f"lacks columns {absent}; the CCD layout has changed.")
    uncalibrated = [
        name
        for out, sm, af in _FLAT_SERIES
        if out in _CALIBRATED_OUTPUTS
        for name in (sm, af)
        if name not in archive_photcal.field_refs
    ]
    if uncalibrated:
        raise _fail(source_id, f"does not attach its PhotCal to {uncalibrated}.")

    series: dict[str, list[np.ma.MaskedArray]] = {out: [] for out, _sm, _af in _FLAT_SERIES}
    ccd: list[np.ndarray] = []
    af_position: list[np.ma.MaskedArray] = []
    transit: dict[str, list[np.ndarray]] = {name: [] for name in _TRANSIT_COLUMNS}

    for row in table:
        af_time = _masked_values(row["af_obs_time"])
        n_af = af_time.size
        blocks = {}
        for out, sm, af in _FLAT_SERIES:
            sm_value = _masked_values(row[sm])
            af_values = _masked_values(row[af])
            if af_values.size != n_af:
                raise _fail(source_id, f"has {af} of length {af_values.size}, af_obs_time {n_af}.")
            blocks[out] = np.ma.concatenate([sm_value, af_values])
        keep = ~np.ma.getmaskarray(blocks["obs_time"])
        for out in series:
            series[out].append(blocks[out][keep])
        ccd.append(np.array(["SM"] + ["AF"] * n_af, dtype=object)[keep])
        position = np.ma.array(np.arange(n_af + 1), mask=[True] + [False] * n_af)
        af_position.append(position[keep])
        for name in _TRANSIT_COLUMNS:
            transit[name].append(np.full(int(keep.sum()), row[name]))

    if not series["obs_time"] or sum(len(part) for part in series["obs_time"]) == 0:
        raise _fail(source_id, "has no observation with a time.")

    out_table = Table()
    for out, sm, af in _FLAT_SERIES:
        field = fields[sm]
        out_table[out] = MaskedColumn(np.ma.concatenate(series[out]), name=out, unit=field.unit)
        out_table[out].info.meta = {"ucd": field.ucd} if field.ucd else {}
        out_table[out].description = _merged_description(out, field, fields[af])
    out_table[_CCD_STRIP] = np.concatenate(ccd)
    out_table[_CCD_STRIP].info.meta = {"ucd": _CCD_STRIP_UCD}
    out_table[_CCD_STRIP].description = _CCD_STRIP_DESCRIPTION
    out_table[_AF_POSITION] = MaskedColumn(np.ma.concatenate(af_position).astype(np.int16))
    out_table[_AF_POSITION].description = _AF_POSITION_DESCRIPTION
    for name in _TRANSIT_COLUMNS:
        out_table[name] = np.concatenate(transit[name])
        if fields[name].ucd:
            out_table[name].info.meta = {"ucd": fields[name].ucd}
        out_table[name].description = f"{_archive_description(fields[name])}. {_TRANSIT_NOTE}"
    out_table.sort("obs_time")
    implied_zero_point = _check_g_zero_point(out_table["flux"], out_table["mag"], source_id=source_id)

    mag_photdm = archive_photcal.mag_photdm()
    # Generic astropy text ("electron / s"), not VOUnit ("'electron'.s**-1"):
    # volightcurve rejects the VOUnit form as a zero-point unit
    # (volightcurve docs/known_issues.md, issue 4).
    flux_photdm = archive_photcal.flux_photdm(fields["sm_flux"].unit.to_string())
    photdms = {name: flux_photdm for name in _FLUX_OUTPUTS}
    photdms.update({name: mag_photdm for name in _MAG_OUTPUTS})
    table_params = [
        {"name": param.name, "value": str(param.value), "datatype": param.datatype}
        for param in table_element.params
        if param.name in ("source_id", "solution_id")
    ]
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        out_table,
        f"Gaia DR4 {source_id} {archive_photcal.filter_id} CCD",
        refposition=timesys.refposition,
        timescale=timesys.timescale,
        timeorigin=float(timesys.timeorigin),
        ra=ra_deg,
        dec=dec_deg,
        binary=False,
        photdms=photdms,
        infos=[_PHOTOMETRIC_SYSTEM_INFO],
        table_params=table_params,
    )
    logger.info(
        "%s flattened source_id=%s transits=%s observations=%s filter=%s "
        "flux G0=%s (mag column implies %.5f)",
        config.DISPLAY_NAME,
        source_id,
        len(table),
        len(out_table),
        archive_photcal.filter_id,
        config.GAIA_DR4_G_ZERO_POINT_MAG,
        implied_zero_point,
    )
    return buffer.getvalue()
