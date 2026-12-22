"""Issue light curves from Gaia DR4 ``EPOCH_PHOTOMETRY_CCD`` and ``EPOCH_PHOTOMETRY`` files.

- CCD sampling (``flatten_ccd_product``): G only, one row per AF CCD
  observation, and per SM observation when ``config.CCD_SAMPLING_INCLUDE_SM``
  is True (currently False).
- Transit sampling (``issue_transit_band``): one band (G, BP or RP) of the
  three in the file, one row per transit with a time in that band.

Time metadata comes from the file's own TIMESYS. Each issued light curve is one
measurement (``measure`` GROUP: flux, its error and signal-to-noise ratio, mag,
mag_error, time, transit flags) with these calibrations (PHOTCAL GROUPs, which list
values only; docs/providers/gaia_dr4_esac.md, section 4):

- ``flux`` (electron/s), three groups, none marked as preferred:
  ``Pogson`` with the processing zero point (passbands v3.4), ``Pogson`` with the
  official one (v3.5), both from ``config.GAIA_DR4_BANDS`` and not in the file; and
  ``LinearFlux`` to Jy with the file's own zero-point flux (3328.164 Jy for G),
  our choice (``_linear_photcal_description``). Each has its own ``photCalIdentifier``.
- ``mag``: the file's own PhotCal for the band (filter, zero-point flux in Jy,
  Vega, wavelength), plus reference magnitude 0, the meaning of a Vega zero-point
  flux. The magnitudes are the archive's, on the processing zero point (v3.4).
  ``mag_error`` is not in the archive: volightcurve calculates it from
  ``flux_over_error`` (``_add_mag_error``).

The two Pogson zero points differ (G 0.0036, BP 0.0060, RP 0 mag): flux -> mag with
the v3.4 group gives the archive ``mag``, with the v3.5 group ``mag`` + that offset.
The GROUP DESCRIPTIONs, the FIELD descriptions and an INFO ``photometric_system``
say so.

Optional, temporary check (data-sniffing experiment; switch
``config.CHECK_PROCESSING_ZERO_POINT``): the file's own ``mag`` and ``flux``
must give the band's processing zero point within
``config.ZERO_POINT_CHECK_TOLERANCE_MAG``, otherwise nothing is issued.
"""

from __future__ import annotations

import io
import logging
from dataclasses import dataclass

import numpy as np
from astropy.io.votable import parse as parse_votable
from astropy.table import MaskedColumn, Table
from volightcurve import (
    LinearFluxZeroPoint,
    Measurement,
    PhotCal,
    PhotDM,
    PhotometryFilter,
    write_vo_lightcurve,
)

from lc_discovery.providers.gaia_dr4_esac import config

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
_FLUX_SNR = "flux_over_error"
_MAG_ERROR = "mag_error"  # added, not in the archive
_MAG_OUTPUTS = ("mag", _MAG_ERROR)
_CALIBRATED_OUTPUTS = _FLUX_OUTPUTS + _MAG_OUTPUTS
_TRANSIT_COLUMNS = ("transit_id", "transit_acq_flags", "transit_proc_flags")

_CCD_PRODUCT = config.RETRIEVAL_TYPE_EPOCH_PHOTOMETRY_CCD
_TRANSIT_PRODUCT = config.RETRIEVAL_TYPE_EPOCH_PHOTOMETRY
_G = config.GAIA_DR4_BANDS["G"]


def _offset_text(band: config.GaiaBand) -> str:
    """Official minus processing zero point of a band, as written in the texts (e.g. 0.0036)."""
    return f"{band.zero_point_mag - band.processing_zero_point_mag:.4f}"


# Texts written into the issued VOTable. They state values from config, so a
# changed constant changes the text with it.
def _pogson_photcal_description(band: config.GaiaBand, official: bool) -> str:
    """DESCRIPTION of one electron/s Pogson PhotCal GROUP of a band."""
    c, off = band.code, _offset_text(band)
    if official:
        text = (
            f"Gaia DR4 official {c} zero point (passbands v3.5): {band.zero_point_mag} mag for "
            f"{config.GAIA_DR4_G_ZERO_POINT_FLUX:g} electron/s, the released value. flux "
            f"converted with it gives mag + {off} ({c}_v3.5 = {c}_archive + {off})."
        )
    else:
        text = (
            f"Gaia DR4 processing {c} zero point (passbands v3.4): "
            f"{band.processing_zero_point_mag} mag for {config.GAIA_DR4_G_ZERO_POINT_FLUX:g} "
            "electron/s, used to compute every archive magnitude; flux converted with it gives "
            "the mag column."
        )
    if official:
        text += (
            " Marked meta.main: the calibration lc_discovery recommends for this flux (our "
            "experiment; the proposed annotation marks no group as preferred)."
        )
    return (
        f"{text} Added by lc_discovery; the archive product does not carry it. The "
        f"photCalIdentifier is ours. Sources: {config.PHOTOMETRIC_SYSTEM_REFERENCES}."
    )


def _linear_reference_flux(band: config.GaiaBand, reference_magnitude: float) -> float:
    """Flux in electron/s of a source of ``reference_magnitude`` on the processing zero point.

    10^(0.4 (ZP_v3.4 - m0)), six significant digits (as in the annotation proposal, 5.1).
    """
    return float(f"{10 ** (0.4 * (band.processing_zero_point_mag - reference_magnitude)):.6g}")


def _linear_photcal_description(band: config.GaiaBand, zp_flux: float, zp_flux_unit: str,
                                reference_flux: float) -> str:
    """DESCRIPTION of the LinearFlux PhotCal GROUP of a band (flux in electron/s to Jy)."""
    c = band.code
    return (
        f"flux in electron/s to flux density in {zp_flux_unit}: f = {zp_flux:g} {zp_flux_unit} x "
        f"flux / {reference_flux:g} electron/s. This calibration is an arbitrary choice of "
        f"lc_discovery. {zp_flux:g} {zp_flux_unit} is the archive product's own zero-point flux "
        f"of the {c} magnitudes; we read it as the flux of a magnitude-0 source on the processing "
        f"zero point (passbands v3.4, {band.processing_zero_point_mag} mag for 1 electron/s), so "
        f"the reference is 10^(0.4 x {band.processing_zero_point_mag}) electron/s. The archive "
        "does not say so. An alternative is the c_nu of ESA's passband files (zeropt_v3.4.txt, "
        "zeropt_v3.5.txt in gaia-dr4-passbands-20261218.zip, read in W m-2 Hz-1 for 1 "
        f"electron/s), which gives {_ESA_C_NU_JY[c][0]} Jy (v3.4) or {_ESA_C_NU_JY[c][1]} Jy (v3.5) "
        f"for {c} = 0, not {zp_flux:g} {zp_flux_unit}. The photCalIdentifier is ours."
    )


# Flux density of a Vega magnitude-0 source from ESA's c_nu, per band: (v3.4, v3.5), in Jy.
# c_nu * 1e26 * 10^(0.4 ZpVEG), from zeropt_v3.4.txt and zeropt_v3.5.txt (ESA,
# gaia-dr4-passbands-20261218.zip); c_nu in W m-2 Hz-1 reproduces ESA's ZpAB.
# Mentioned as the alternative only; not used.
_ESA_C_NU_JY = {"G": ("3336.45", "3336.96"), "BP": ("3674.76", "3679.05"), "RP": ("2626.81", "2622.95")}


def _mag_photcal_description(band: config.GaiaBand) -> str:
    """DESCRIPTION of the archive (Jy) PhotCal GROUP of one band."""
    c = band.code
    return (
        "Calibration of the archive mag column, from the archive product's own PhotCal "
        "(filter, zero-point flux, magnitude system, wavelength). Reference magnitude 0 is added "
        "by lc_discovery: a Vega zero-point flux is the flux of a magnitude-0 source. The "
        f"magnitudes are the archive's, computed from flux with the processing {c} zero point "
        f"(passbands v3.4), {band.processing_zero_point_mag} mag for 1 electron/s; on the official "
        f"DR4 system (passbands v3.5, {band.zero_point_mag} mag) {c} = mag + {_offset_text(band)}. "
        f"Sources: {config.PHOTOMETRIC_SYSTEM_REFERENCES}."
    )


def _calibration_notes(band: config.GaiaBand) -> dict[str, str]:
    """Texts added after the archive description of the calibrated columns."""
    c = band.code
    return {
        "flux": (
            f"Three calibrations, none preferred: {c} zero point {band.processing_zero_point_mag} "
            f"(processing, v3.4), {band.zero_point_mag} (official, v3.5), and a linear one to Jy."
        ),
        "mag": (
            "Values as in the Gaia archive, computed with the processing zero point "
            f"{band.processing_zero_point_mag} (v3.4). Official DR4 (v3.5) {c} = mag + "
            f"{_offset_text(band)}."
        ),
    }


def _photometric_system_info(band: config.GaiaBand) -> dict:
    """INFO ``photometric_system`` of one band's light curve."""
    c, off = band.code, _offset_text(band)
    return {
        "name": "photometric_system",
        "value": f"Gaia DR4 {c}: flux PhotCals v3.4 and v3.5, mag column v3.4 (processing)",
        "content": (
            f"Gaia DR4 publishes two {c} zero points for fluxes in electron/s: "
            f"{band.processing_zero_point_mag} (passbands v3.4, used to compute every "
            f"archive magnitude) and {band.zero_point_mag} (passbands v3.5, the official "
            "released value). flux has a PhotCal for each; the mag column is the archive's. "
            f"Converting flux with the v3.4 PhotCal gives the mag column, with the v3.5 PhotCal "
            f"mag + {off}. Sources: "
            f"{config.PHOTOMETRIC_SYSTEM_REFERENCES}."
        ),
    }


_MAG_ERROR_DESCRIPTION = (
    "Uncertainty of mag. Not in the Gaia archive: calculated from the archive signal-to-noise ratio "
    "as 2.5/ln(10) / flux_over_error (first-order error propagation). The uncertainty of the zero "
    "point is not included. Good for high signal-to-noise ratios; at 10 the true interval is already "
    "asymmetric, and at a few or less the value means little. Empty where mag is empty, or where "
    "flux_over_error is empty, zero or negative."
)

_TRANSIT_NOTE = "Repeated on every row of the transit."

# Columns lc_discovery adds; names, UCDs and texts agreed with the developer.
_CCD_STRIP = "ccd_strip"
_CCD_STRIP_UCD = "meta.id"
_CCD_STRIP_DESCRIPTION = (
    "The Gaia focal-plane CCD strip that took this observation: SM (sky mapper; "
    "archive sm_* columns) or AF (astrometric field; archive af_* arrays)."
)
_CCD_STRIP_AF_ONLY_NOTE = "This light curve holds AF observations only; SM observations are left out."
_AF_POSITION = "af_position"
_AF_POSITION_DESCRIPTION = (
    "Position (1-9) of this observation in its transit's archive af_* arrays; "
    "empty for SM rows. Not a confirmed AF strip number."
)
_AF_POSITION_AF_ONLY_DESCRIPTION = (
    "Position (1-9) of this observation in its transit's archive af_* arrays. "
    "Not a confirmed AF strip number."
)
# Transit light curve: (issued name, EPOCH_PHOTOMETRY column suffix after "<prefix>_").
_TRANSIT_SERIES = (
    ("obs_time", "obs_time"),
    ("flux", "flux"),
    ("flux_error", "flux_error"),
    ("flux_over_error", "flux_over_error"),
    ("mag", "mag"),
)
# G only: number of CCD observations averaged into the transit value.
_G_N_OBS = ("n_obs", "g_n_obs")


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

    def mag_photdm(self, band: config.GaiaBand) -> PhotDM:
        """PhotDM for magnitude columns: the product's Jy zero point.

        The product declares the zero-point flux (Jy) but not the magnitude it
        belongs to. A Vega zero-point flux is the flux of a magnitude-0
        source, so the reference magnitude is 0 unless the product declares
        one. This reading is ours, not the archive's (provider note, section 4).
        The DESCRIPTION says so and names the zero point of these magnitudes.

        Args:
            band (config.GaiaBand): Band of this PhotCal, for the DESCRIPTION.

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
            description=_mag_photcal_description(band),
        )
        return PhotDM(photcal=photcal, photometry_filter=photometry_filter)

    def flux_photdms(self, flux_unit: str, band: config.GaiaBand) -> list[PhotDM]:
        """Calibrations of the electron/s flux: Pogson v3.4, Pogson v3.5, LinearFlux to Jy.

        The two Pogson zero points are the band's DR4 values (``config.GAIA_DR4_BANDS``),
        not product values; see config.py. The LinearFlux group uses the product's
        zero-point flux and our reading of it (``_linear_photcal_description``). Filter,
        magnitude system and wavelength are the product's.

        Args:
            flux_unit (str): VOUnit text of the flux columns, as the issued file carries it.
            band (config.GaiaBand): Band of these fluxes.

        Returns:
            list[PhotDM]: One object per group, each with its own ``photCalIdentifier``;
                the v3.5 group is marked ``main`` (our recommendation, conventions 5.18
                of volightcurve).
        """
        photometry_filter = self.photometry_filter()

        def photdm(identifier: str, description: str, main: bool = False, **zero_point) -> PhotDM:
            photcal = PhotCal(
                **zero_point,
                main=main,
                mag_sys=self.magnitude_system,
                photometry_filter=photometry_filter,
                identifier=f"{self.filter_id}/{identifier}",
                description=description,
            )
            return PhotDM(photcal=photcal, photometry_filter=photometry_filter)

        def pogson(zero_point_mag: float, version: str, official: bool) -> PhotDM:
            return photdm(
                f"{self.magnitude_system}/{version}",
                _pogson_photcal_description(band, official),
                main=official,  # our recommendation (meta.main, an experiment)
                zp_flux=config.GAIA_DR4_G_ZERO_POINT_FLUX, zp_flux_unit=flux_unit,
                zp_mag=zero_point_mag, zp_mag_unit="mag",
            )

        reference_flux = _linear_reference_flux(band, self.zp_mag if self.zp_mag is not None else 0.0)
        linear = photdm(
            self.zp_flux_unit,
            _linear_photcal_description(band, self.zp_flux, self.zp_flux_unit, reference_flux),
            zero_point=LinearFluxZeroPoint(
                zp_flux=self.zp_flux, zp_flux_unit=self.zp_flux_unit,
                zp_mag=reference_flux, zp_mag_unit=flux_unit,
            ),
        )
        return [
            pogson(band.processing_zero_point_mag, "v3.4", official=False),
            pogson(band.zero_point_mag, "v3.5", official=True),
            linear,
        ]


def _fail(source_id, message: str, product: str = _CCD_PRODUCT) -> ValueError:
    """Builds a ``ValueError`` naming the provider, product and source.

    Args:
        source_id: Gaia DR4 source identifier.
        message (str): What is wrong with the product.
        product (str): Data-server retrieval type of the file.

    Returns:
        ValueError: Error to raise.
    """
    return ValueError(f"{config.DISPLAY_NAME}: {product} product for source_id {source_id} {message}")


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


def _parse(raw_bytes: bytes, source_id, product: str = _CCD_PRODUCT):
    """Parses product bytes as a VOTable.

    Args:
        raw_bytes (bytes): Downloaded product.
        source_id: Gaia DR4 source identifier, for errors.
        product (str): Data-server retrieval type, for errors.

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
        raise _fail(source_id, f"could not be parsed as a VOTable ({exc}); starts with {head!r}", product) from exc


def read_archive_photcals(table_element, *, source_id, product: str = _CCD_PRODUCT) -> list[ArchivePhotCal]:
    """Reads every PhotCal GROUP the archive attached to the product.

    Matches a GROUP by ``utype`` or ``name`` containing ``photcal`` in any
    case (Gaia DR4 writes ``PHOTCAL`` / ``PhotDM:PhotCal``).

    Args:
        table_element: Astropy VOTable ``TableElement``.
        source_id: Gaia DR4 source identifier, for errors.
        product (str): Data-server retrieval type, for errors.

    Returns:
        list[ArchivePhotCal]: One per GROUP, in document order (possibly empty).

    Raises:
        ValueError: When a PhotCal GROUP lacks a filter identifier, a
            zero-point flux with unit, or a magnitude system.
    """
    return [
        _read_photcal_group(group, source_id=source_id, product=product)
        for group in table_element.groups
        if "photcal" in (group.utype or "").lower() or "photcal" in (group.name or "").lower()
    ]


def read_archive_photcal(table_element, *, source_id, product: str = _CCD_PRODUCT) -> ArchivePhotCal:
    """Reads the single PhotCal GROUP of a one-band product (``EPOCH_PHOTOMETRY_CCD``).

    Args:
        table_element: Astropy VOTable ``TableElement``.
        source_id: Gaia DR4 source identifier, for errors.
        product (str): Data-server retrieval type, for errors.

    Returns:
        ArchivePhotCal: Declared calibration and the fields it references.

    Raises:
        ValueError: When there is not exactly one PhotCal GROUP, or it is incomplete.
    """
    photcals = read_archive_photcals(table_element, source_id=source_id, product=product)
    if len(photcals) != 1:
        raise _fail(source_id, f"has {len(photcals)} PhotCal GROUPs; this provider expects exactly one.", product)
    return photcals[0]


def _read_photcal_group(group, *, source_id, product: str) -> ArchivePhotCal:
    """Reads one archive PhotCal GROUP.

    Args:
        group: Astropy VOTable ``Group``.
        source_id: Gaia DR4 source identifier, for errors.
        product (str): Data-server retrieval type, for errors.

    Returns:
        ArchivePhotCal: Declared calibration and the fields it references.

    Raises:
        ValueError: When the GROUP lacks a filter identifier, a zero-point
            flux with unit, or a magnitude system.
    """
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
            product,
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


def _require_timesys(votable, source_id, product: str = _CCD_PRODUCT):
    """Returns the product's single TIMESYS.

    Args:
        votable: Parsed VOTable file.
        source_id: Gaia DR4 source identifier, for errors.
        product (str): Data-server retrieval type, for errors.

    Returns:
        TimeSys element with ``timeorigin``, ``timescale``, ``refposition``.

    Raises:
        ValueError: When there is not exactly one TIMESYS, or it lacks an origin or scale.
    """
    timesys = list(votable.iter_timesys())
    if len(timesys) != 1:
        raise _fail(source_id, f"has {len(timesys)} TIMESYS elements; expected exactly one.", product)
    item = timesys[0]
    if item.timeorigin is None or not item.timescale:
        raise _fail(source_id, "has a TIMESYS without timeorigin or timescale.", product)
    return item


def _check_zero_point(flux, mag, *, band: config.GaiaBand, source_id, product: str) -> float:
    """Optional, temporary check: the product's own mag and flux use the band's processing zero point.

    Part of the data-sniffing experiment; runs only when
    ``config.CHECK_PROCESSING_ZERO_POINT`` is true.

    The archive computed ``mag = ZP - 2.5 * log10(flux)``, so
    ``mag + 2.5 * log10(flux)`` gives back the zero point it used. If that
    differs from the band's processing (v3.4) zero point, the archive
    magnitudes were recomputed (for example on the v3.5 system), and the
    texts this module writes about the mag column would be wrong.

    Args:
        flux: Flux values in electron/s (masked or NaN allowed).
        mag: Magnitudes of the same observations.
        band (config.GaiaBand): Band of these values.
        source_id: Gaia DR4 source identifier, for errors.
        product (str): Data-server retrieval type, for errors.

    Returns:
        float: Median zero point implied by the product.

    Raises:
        ValueError: When no observation has both values, or the implied zero
            point differs from the processing value by more than the tolerance.
    """
    flux = np.ma.filled(np.ma.asarray(flux, dtype=float), np.nan)
    mag = np.ma.filled(np.ma.asarray(mag, dtype=float), np.nan)
    usable = np.isfinite(flux) & np.isfinite(mag) & (flux > 0)
    if not usable.any():
        raise _fail(
            source_id, f"has no observation with both flux and mag to check the {band.code} zero point.", product
        )
    implied = mag[usable] + 2.5 * np.log10(flux[usable])
    worst = float(np.max(np.abs(implied - band.processing_zero_point_mag)))
    if worst > config.ZERO_POINT_CHECK_TOLERANCE_MAG:
        raise _fail(
            source_id,
            f"has magnitudes computed with a {band.code} zero point of {float(np.median(implied)):.5f} mag "
            f"(mag + 2.5*log10(flux)), not the processing value "
            f"{band.processing_zero_point_mag}; worst difference {worst:.5f} mag. "
            "The archive magnitudes have changed: revise the zero points and texts in config.py "
            "and fetch_metadata.py.",
            product,
        )
    return float(np.median(implied))


def _flux_unit_text(field) -> str:
    """Returns the VOUnit text of a flux FIELD's unit, for the zero-point PARAM.

    Astropy does not keep the archive's unit text; it parses it. The issued
    flux columns are written with ``unit.to_string("vounit")``
    (``volightcurve`` writer), which for the archive's ``'electron'.s**-1``
    gives ``'electron'.s**-1`` again. The zero point gets the same text, so the
    file spells this unit one way only. Two spellings (``electron / s`` on
    the zero point, ``'electron'.s**-1`` on the columns) made Astropy read
    them as different units (``volightcurve`` docs/known_issues.md, issue 5).

    Args:
        field: Astropy VOTable ``Field`` of a flux column.

    Returns:
        str: Unit text, as the issued flux columns carry it.
    """
    return field.unit.to_string("vounit")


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
    """Builds the description of a column taken from an AF array (and an SM column).

    Args:
        out (str): Issued column name.
        sm_field: Archive ``sm_*`` FIELD, or ``None`` when SM is left out.
        af_field: Archive ``af_*`` FIELD.

    Returns:
        str: The archive description(s), then any calibration note.
    """
    text = f"AF rows ({af_field.name}): {_archive_description(af_field)}."
    if sm_field is not None:
        text = f"SM rows ({sm_field.name}): {_archive_description(sm_field)}. {text}"
    note = _calibration_notes(_G).get(out)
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
    extra_table_params: list[dict] | None = None,
) -> bytes:
    """CCD sampling: issues one row per CCD observation (each AF entry; SM too if switched on).

    ``config.CCD_SAMPLING_INCLUDE_SM`` (hard-coded, currently False) decides
    whether the SM observation of each transit is issued as a row as well.
    Left out, the ``sm_*`` columns are neither required nor read.

    Args:
        raw_bytes (bytes): Downloaded product.
        source_id: Gaia DR4 source identifier.
        ra_deg (float, optional): Source right ascension for the issued VOTable.
        dec_deg (float, optional): Source declination for the issued VOTable.
        extra_table_params (list[dict], optional): Further TABLE PARAMs, e.g.
            ``period`` and ``epoch`` (``period_epoch.period_epoch_params``).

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

    include_sm = config.CCD_SAMPLING_INCLUDE_SM

    def used(sm: str, af: str) -> tuple[str, ...]:
        return (sm, af) if include_sm else (af,)

    needed = [name for _out, sm, af in _FLAT_SERIES for name in used(sm, af)] + list(_TRANSIT_COLUMNS)
    absent = [name for name in needed if name not in table.colnames]
    if absent:
        raise _fail(source_id, f"lacks columns {absent}; the CCD layout has changed.")
    uncalibrated = [
        name
        for out, sm, af in _FLAT_SERIES
        if out in _CALIBRATED_OUTPUTS
        for name in used(sm, af)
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
            af_values = _masked_values(row[af])
            if af_values.size != n_af:
                raise _fail(source_id, f"has {af} of length {af_values.size}, af_obs_time {n_af}.")
            blocks[out] = np.ma.concatenate([_masked_values(row[sm]), af_values]) if include_sm else af_values
        keep = ~np.ma.getmaskarray(blocks["obs_time"])
        for out in series:
            series[out].append(blocks[out][keep])
        n_sm = 1 if include_sm else 0
        ccd.append(np.array(["SM"] * n_sm + ["AF"] * n_af, dtype=object)[keep])
        position = np.ma.array(np.arange(1 - n_sm, n_af + 1), mask=[True] * n_sm + [False] * n_af)
        af_position.append(position[keep])
        for name in _TRANSIT_COLUMNS:
            transit[name].append(np.full(int(keep.sum()), row[name]))

    if not series["obs_time"] or sum(len(part) for part in series["obs_time"]) == 0:
        raise _fail(source_id, "has no observation with a time.")

    out_table = Table()
    for out, sm, af in _FLAT_SERIES:
        # Unit and UCD from the SM column when SM is issued (as before), else from AF.
        field = fields[sm] if include_sm else fields[af]
        out_table[out] = MaskedColumn(np.ma.concatenate(series[out]), name=out, unit=field.unit)
        out_table[out].info.meta = {"ucd": field.ucd} if field.ucd else {}
        out_table[out].description = _merged_description(out, fields[sm] if include_sm else None, fields[af])
    out_table[_CCD_STRIP] = np.concatenate(ccd)
    out_table[_CCD_STRIP].info.meta = {"ucd": _CCD_STRIP_UCD}
    out_table[_CCD_STRIP].description = (
        _CCD_STRIP_DESCRIPTION if include_sm else f"{_CCD_STRIP_DESCRIPTION} {_CCD_STRIP_AF_ONLY_NOTE}"
    )
    out_table[_AF_POSITION] = MaskedColumn(np.ma.concatenate(af_position).astype(np.int16))
    out_table[_AF_POSITION].description = _AF_POSITION_DESCRIPTION if include_sm else _AF_POSITION_AF_ONLY_DESCRIPTION
    for name in _TRANSIT_COLUMNS:
        out_table[name] = np.concatenate(transit[name])
        if fields[name].ucd:
            out_table[name].info.meta = {"ucd": fields[name].ucd}
        out_table[name].description = f"{_archive_description(fields[name])}. {_TRANSIT_NOTE}"
    out_table.sort("obs_time")
    return _write_light_curve(
        out_table,
        band=_G,
        archive_photcal=archive_photcal,
        flux_unit=_flux_unit_text(fields["sm_flux" if include_sm else "af_flux"]),
        timesys=timesys,
        table_element=table_element,
        table_name=f"Gaia DR4 {source_id} {archive_photcal.filter_id} CCD",
        source_id=source_id,
        product=_CCD_PRODUCT,
        ra_deg=ra_deg,
        dec_deg=dec_deg,
        n_input_rows=len(table),
        extra_table_params=extra_table_params,
    )


def _add_mag_error(out_table: Table, mag_photdm: PhotDM) -> None:
    """Adds ``mag_error`` after ``mag``, calculated by volightcurve from ``flux_over_error``.

    Args:
        out_table (astropy.table.Table): Issued columns with ``flux_over_error`` and
            ``mag``; changed in place.
        mag_photdm (PhotDM): Calibration of ``mag``; its zero-point type gives the formula.
    """
    snr = np.ma.filled(np.ma.asarray(out_table["flux_over_error"], dtype=float), np.nan)
    sigma = mag_photdm.photcal.zero_point.snr_to_mag_err(snr)
    values = np.ma.masked_invalid(sigma.value)
    values = np.ma.masked_where(np.ma.getmaskarray(np.ma.masked_invalid(out_table["mag"])), values)
    column = MaskedColumn(values, name=_MAG_ERROR, unit=sigma.unit, description=_MAG_ERROR_DESCRIPTION)
    out_table.add_column(column, index=out_table.colnames.index("mag") + 1)
    mag_ucd = (out_table["mag"].info.meta or {}).get("ucd") or "phot.mag"
    out_table[_MAG_ERROR].info.meta = {"ucd": f"stat.error;{mag_ucd}"}


def _write_light_curve(
    out_table: Table,
    *,
    band: config.GaiaBand,
    archive_photcal: ArchivePhotCal,
    flux_unit: str,
    timesys,
    table_element,
    table_name: str,
    source_id,
    product: str,
    ra_deg: float | None,
    dec_deg: float | None,
    n_input_rows: int,
    extra_table_params: list[dict] | None = None,
) -> bytes:
    """Runs the optional zero-point check, adds ``mag_error``, the PhotCals and the measurement, writes the VOTable.

    Args:
        out_table (astropy.table.Table): Issued columns with ``flux``,
            ``flux_error``, ``flux_over_error`` and ``mag``, sorted by time;
            ``mag_error`` is added to it.
        band (config.GaiaBand): Band of the light curve.
        archive_photcal (ArchivePhotCal): The file's PhotCal for this band.
        flux_unit (str): VOUnit text of the flux columns (``_flux_unit_text``).
        timesys: The file's TIMESYS.
        table_element: Archive ``TableElement`` (for ``source_id``/``solution_id`` PARAMs).
        table_name (str): Name of the issued TABLE.
        source_id: Gaia DR4 source identifier.
        product (str): Data-server retrieval type, for errors and the log.
        ra_deg (float, optional): Source right ascension.
        dec_deg (float, optional): Source declination.
        n_input_rows (int): Rows in the archive table, for the log.
        extra_table_params (list[dict], optional): Further TABLE PARAMs, written after
            ``source_id`` and ``solution_id``.

    Returns:
        bytes: VOTable written by ``volightcurve.write_vo_lightcurve``.
    """
    # Optional, temporary (data-sniffing experiment): see config.CHECK_PROCESSING_ZERO_POINT.
    implied_zero_point = None
    if config.CHECK_PROCESSING_ZERO_POINT:
        implied_zero_point = _check_zero_point(
            out_table["flux"], out_table["mag"], band=band, source_id=source_id, product=product
        )

    mag_photdm = archive_photcal.mag_photdm(band)
    _add_mag_error(out_table, mag_photdm)
    # flux_unit is the flux columns' own VOUnit text (_flux_unit_text).
    calibrations = {"flux": archive_photcal.flux_photdms(flux_unit, band), "mag": [mag_photdm]}
    measurement = Measurement(
        {
            "obs_time": "time.epoch",
            "flux": "phot.flux",
            "flux_error": "stat.error;phot.flux",
            _FLUX_SNR: "stat.snr;phot.flux",
            "mag": "phot.mag",
            _MAG_ERROR: "stat.error;phot.mag",
            **{name: "meta.code.qual" for name in _TRANSIT_COLUMNS[1:]},
        },
        description=(
            "flux and mag are one value of one transit or CCD observation; the transit flags "
            "are repeated on every row of the transit."
        ),
    )
    table_params = [
        {"name": param.name, "value": str(param.value), "datatype": param.datatype}
        for param in table_element.params
        if param.name in ("source_id", "solution_id")
    ] + list(extra_table_params or [])
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        out_table,
        table_name,
        refposition=timesys.refposition,
        timescale=timesys.timescale,
        timeorigin=float(timesys.timeorigin),
        ra=ra_deg,
        dec=dec_deg,
        binary=False,
        calibrations=calibrations,
        measurements=[measurement],
        infos=[_photometric_system_info(band)],
        table_params=table_params,
    )
    logger.info(
        "%s issued %s source_id=%s band=%s input_rows=%s rows=%s filter=%s "
        "flux zero points=%s (v3.4), %s (v3.5) (mag column implies %s)",
        config.DISPLAY_NAME,
        product,
        source_id,
        band.code,
        n_input_rows,
        len(out_table),
        archive_photcal.filter_id,
        band.processing_zero_point_mag,
        band.zero_point_mag,
        "not checked" if implied_zero_point is None else f"{implied_zero_point:.5f}",
    )
    return buffer.getvalue()


def issue_transit_band(
    raw_bytes: bytes,
    *,
    source_id,
    band_code: str,
    ra_deg: float | None = None,
    dec_deg: float | None = None,
    extra_table_params: list[dict] | None = None,
) -> bytes:
    """Transit sampling: issues one band of an ``EPOCH_PHOTOMETRY`` file, one row per transit.

    The file holds G, BP and RP side by side, one row per transit. Rows without
    a time in the requested band are dropped. Columns: ``obs_time``, ``flux``,
    ``flux_error``, ``flux_over_error``, ``mag`` (from ``<band>_*``), ``n_obs``
    for G only (``g_n_obs``), and the transit columns. Each carries the
    archive's own description; calibrated columns get a calibration note.
    The per-CCD flag arrays are not carried (their layout is unknown).

    Args:
        raw_bytes (bytes): Downloaded ``EPOCH_PHOTOMETRY`` file.
        source_id: Gaia DR4 source identifier.
        band_code (str): ``G``, ``BP`` or ``RP``.
        ra_deg (float, optional): Source right ascension for the issued VOTable.
        dec_deg (float, optional): Source declination for the issued VOTable.
        extra_table_params (list[dict], optional): Further TABLE PARAMs, e.g.
            ``period`` and ``epoch`` (``period_epoch.period_epoch_params``).

    Returns:
        bytes: Single-band VOTable written by ``volightcurve.write_vo_lightcurve``.

    Raises:
        ValueError: When the band is unknown, the file has no complete PhotCal
            for it, lacks a column this layout needs, or has no transit with a
            time in the band.
    """
    product = _TRANSIT_PRODUCT
    if band_code not in config.GAIA_DR4_BANDS:
        raise _fail(source_id, f"was asked for band {band_code!r}; known: {sorted(config.GAIA_DR4_BANDS)}.", product)
    band = config.GAIA_DR4_BANDS[band_code]
    votable, table_element = _parse(raw_bytes, source_id, product)
    timesys = _require_timesys(votable, source_id, product)
    photcals = [
        photcal
        for photcal in read_archive_photcals(table_element, source_id=source_id, product=product)
        if photcal.filter_id == band.filter_identifier
    ]
    if len(photcals) != 1:
        raise _fail(
            source_id, f"has {len(photcals)} PhotCal GROUPs for {band.filter_identifier!r}; expected exactly one.", product
        )
    archive_photcal = photcals[0]

    table = table_element.to_table()
    fields = {field.name: field for field in table_element.fields}
    series = [(out, f"{band.column_prefix}_{suffix}") for out, suffix in _TRANSIT_SERIES]
    if band.code == "G":
        series.append(_G_N_OBS)
    needed = [archive for _out, archive in series] + list(_TRANSIT_COLUMNS)
    absent = [name for name in needed if name not in table.colnames]
    if absent:
        raise _fail(source_id, f"lacks columns {absent}; the transit layout has changed.", product)
    calibrated = [archive for out, archive in series if out in _CALIBRATED_OUTPUTS]
    uncalibrated = [name for name in calibrated if name not in archive_photcal.field_refs]
    if uncalibrated:
        raise _fail(source_id, f"does not attach its {band.code} PhotCal to {uncalibrated}.", product)

    time_column = dict(series)["obs_time"]
    keep = ~np.ma.getmaskarray(np.ma.masked_invalid(np.ma.asarray(table[time_column], dtype=float)))
    if not keep.any():
        raise _fail(source_id, f"has no transit with a {band.code} time.", product)

    notes = _calibration_notes(band)
    out_table = Table()
    for out, archive in series:
        field = fields[archive]
        values = np.ma.asarray(table[archive])[keep]
        if values.dtype.kind == "f":
            values = np.ma.masked_invalid(values.astype(float))
        out_table[out] = MaskedColumn(values, name=out, unit=field.unit)
        out_table[out].info.meta = {"ucd": field.ucd} if field.ucd else {}
        text = f"{_archive_description(field)}."
        out_table[out].description = f"{text} {notes[out]}" if out in notes else text
    for name in _TRANSIT_COLUMNS:
        out_table[name] = np.asarray(table[name])[keep]
        if fields[name].ucd:
            out_table[name].info.meta = {"ucd": fields[name].ucd}
        out_table[name].description = f"{_archive_description(fields[name])}."
    out_table.sort("obs_time")
    return _write_light_curve(
        out_table,
        band=band,
        archive_photcal=archive_photcal,
        flux_unit=_flux_unit_text(fields[dict(series)["flux"]]),
        timesys=timesys,
        table_element=table_element,
        table_name=f"Gaia DR4 {source_id} {archive_photcal.filter_id} transit",
        source_id=source_id,
        product=product,
        ra_deg=ra_deg,
        dec_deg=dec_deg,
        n_input_rows=len(table),
        extra_table_params=extra_table_params,
    )
