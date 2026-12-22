"""VOTable of one ASAS-SN Sky Patrol V3 light curve."""

from __future__ import annotations

import io
import logging

from astropy.table import Column, MaskedColumn, Table
from volightcurve import Measurement, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.providers.asassn import config
from lc_discovery.providers.asassn.v3_lightcurve import V3Lightcurve, band_photcal

logger = logging.getLogger(__name__)

_SUFFIX = {"red": "", "sub": "_sub", "sub_ref": "_sub_ref"}
_FLUX_UCD = {
    "red": "phot.flux;em.opt",
    "sub": "phot.flux;em.opt;arith.diff",
    "sub_ref": "phot.flux;em.opt",
}
_MAG_UCD = {key: ucd.replace("phot.flux", "phot.mag") for key, ucd in _FLUX_UCD.items()}

_UNITS = {"flux": "mJy", "flux_err": "mJy", "mag": "mag", "mag_err": "mag", "limit": "mag"}

# Photometry type -> descriptions of its own columns.
_DESCRIPTIONS = {
    "red": {
        "flux": "Total flux measured on the original (reduced) image; V3 product red",
        "flux_err": "1-sigma statistical error of flux",
        "mag": "Magnitude of flux; empty if not detected (see limit)",
        "mag_err": "Error of mag; empty if not detected",
        "limit": "5-sigma limiting magnitude of the original image",
        "detected": "1 = flux is above 5 sigma, 0 = not detected",
        "quality": (
            "Quality flags of the measurement on the original image (bit mask, 0 = no flag; "
            "bits in the INFO element quality_bits)"
        ),
    },
    "sub": {
        "flux": (
            "Flux change since the reference image, measured on the difference image; it can "
            "be negative; V3 product sub"
        ),
        "flux_err": "1-sigma statistical error of flux_sub, without the reference image",
        "mag": (
            "Magnitude of the positive excess flux flux_sub above the reference image. It "
            "describes only the excess; for the total magnitude use mag_sub_ref. Empty if "
            "flux_sub is not above 5 sigma"
        ),
        "mag_err": "Error of mag_sub; empty where mag_sub is empty",
        "limit": "5-sigma limiting magnitude of the difference image",
        "detected": "1 = flux_sub is above 5 sigma, 0 = not",
        "quality": (
            "Quality flags of the measurement on the difference image (bit mask, 0 = no flag; "
            "bits in the INFO element quality_bits)"
        ),
    },
    "sub_ref": {
        "flux": (
            "Total flux: the flux change on the difference image plus the flux in the "
            "reference image (INFO element reference_flux); calculated by this plugin, the "
            "same as V3 product sub_ref"
        ),
        "flux_err": "1-sigma statistical error of flux_sub_ref, without the reference flux error",
        "mag": (
            "Magnitude of flux_sub_ref, calculated with the zero point of its photcal group; "
            "empty if not detected"
        ),
        "mag_err": "Error of mag_sub_ref; empty if not detected",
        "detected": "1 = flux_sub_ref is above 5 sigma, 0 = not detected",
    },
}

# Role of each V3 column in the measurement of its photometry type (proposal 3.2).
# The limit is the detection threshold of the image, an ancillary member (_ucd).
_ROLES = {
    "flux": "phot.flux",
    "flux_err": "stat.error;phot.flux",
    "mag": "phot.mag",
    "mag_err": "stat.error;phot.mag",
    "limit": "instr.sensitivity;phot.mag",
    "detected": "meta.code",
    "quality": "meta.code.qual",
}

_CALIBRATION_NOTES = {
    "red": "Photometry on the original image (flux, mag).",
    "sub": (
        "Photometry on the difference image (flux_sub, mag_sub): flux relative to the "
        "reference image."
    ),
    "sub_ref": "Difference image plus reference flux (flux_sub_ref, mag_sub_ref).",
}

_LIMIT_ROLE_NOTE = (
    "The limit is the detection threshold of the image, not a value (UCD "
    "instr.sensitivity;phot.mag, a choice of lc_discovery)."
)
_MEASUREMENT_NOTES = {
    "red": f"Original image: flux and mag are one value. {_LIMIT_ROLE_NOTE}",
    "sub": (
        "Difference image: flux_sub and mag_sub are one value, relative to the reference "
        f"image. {_LIMIT_ROLE_NOTE}"
    ),
    "sub_ref": "Difference image plus reference flux: flux_sub_ref and mag_sub_ref are one value.",
}


def _column_name(product: str, column: str) -> str:
    """Returns the issued name of a V3 column, for example ``flux_sub_err``.

    Args:
        product (str): Photometry type.
        column (str): V3 column name.

    Returns:
        str: Column name in the VOTable.
    """
    base, error = (column[:-4], "_err") if column.endswith("_err") else (column, "")
    return f"{base}{_SUFFIX[product]}{error}"


def _ucd(product: str, column: str) -> str:
    """Returns the UCD of a photometry column.

    Args:
        product (str): Photometry type.
        column (str): V3 column name.

    Returns:
        str: UCD.
    """
    return {
        "flux": _FLUX_UCD[product],
        "flux_err": "stat.error;phot.flux;em.opt",
        "mag": _MAG_UCD[product],
        "mag_err": "stat.error;phot.mag;em.opt",
        # The detection threshold of the image, not a value (UCD list 1.6:
        # instr.sensitivity "Instrument sensitivity, detection threshold"); our choice.
        "limit": "instr.sensitivity;phot.mag",
        "detected": "meta.code",
        "quality": "meta.code.qual",
    }[column]


def _calibration(band: config.AsassnBandSpec, product: str) -> PhotDM:
    """Builds the calibration of one photometry type.

    Args:
        band (config.AsassnBandSpec): Band.
        product (str): Photometry type.

    Returns:
        PhotDM: A separate object for each type, so that each gets its own group.
    """
    return PhotDM(
        photcal=band_photcal(
            band, f"{_CALIBRATION_NOTES[product]} {band.calibration_origin}"
        ),
        photometry_filter=PhotometryFilter(
            filter_id=band.filter_identifier,
            name=band.filter_name,
            spectral_location=band.effective_wavelength_m,
            spectral_location_unit="m",
        ),
    )


def build_table(
    lightcurve: V3Lightcurve,
) -> tuple[Table, dict[str, list[PhotDM]], list[Measurement]]:
    """Builds the table with units, UCDs and descriptions.

    Each photometry type is one measurement: its flux and magnitude are one value
    (proposal 3.2), with their errors, the time, the limit, and the flags.

    Args:
        lightcurve (V3Lightcurve): Joined light curve.

    Returns:
        tuple: The table, the calibrations of each value column, and the measurements.
    """
    band = config.band_spec_for_code(lightcurve.band_code)
    table = Table()
    table["bjd"] = Column(
        lightcurve.bjd,
        unit="d",
        description="Barycentric Julian Date (TDB) at mid-exposure",
        meta={"ucd": "time.epoch"},
    )
    # The camera comes first of the code columns, so it is the default label.
    table["camera"] = Column(
        lightcurve.camera, description="ASAS-SN camera", meta={"ucd": "meta.id;instr"}
    )
    table["field"] = Column(
        lightcurve.sky_field,
        description="ASAS-SN sky field; each field has its own calibration",
        meta={"ucd": "meta.id;obs.field"},
    )
    calibrations: dict[str, list[PhotDM]] = {}
    measurements: list[Measurement] = []
    for product, descriptions in _DESCRIPTIONS.items():
        calibration = _calibration(band, product)
        members = {"bjd": "time.epoch"}
        for column, description in descriptions.items():
            name = _column_name(product, column)
            unit = _UNITS.get(column)
            table[name] = MaskedColumn(
                lightcurve.values[product][column],
                unit=unit,
                description=description,
                meta={"ucd": _ucd(product, column)},
            )
            members[name] = _ROLES[column]
            if column in ("flux", "mag"):
                calibrations[name] = [calibration]
        measurements.append(Measurement(members, description=_MEASUREMENT_NOTES[product]))
    return table, calibrations, measurements


def _reference_text(lightcurve: V3Lightcurve) -> str:
    """Lists the reference flux of each camera and field of this band.

    Args:
        lightcurve (V3Lightcurve): Joined light curve.

    Returns:
        str: For example ``br F0042+42_0868: 0.3758 +/- 0.0407 mJy``, or an empty string.
    """
    items = lightcurve.metas.get("sub", {}).get("reference_fluxes") or []
    return "; ".join(
        f"{item.get('camera')} {item.get('field')}: {float(item['flux_mjy']):.4f} +/- "
        f"{float(item['flux_err_mjy']):.4f} mJy"
        for item in items
        if item.get("band") == lightcurve.band_code
        and item.get("flux_mjy") is not None
        and item.get("flux_err_mjy") is not None
    )


def _table_description(lightcurve: V3Lightcurve) -> str:
    """Writes the description of the table.

    Args:
        lightcurve (V3Lightcurve): Joined light curve.

    Returns:
        str: Plain text.
    """
    band = config.band_spec_for_code(lightcurve.band_code)
    parts = [
        f"{band.filter_name} light curve of {lightcurve.name} ({lightcurve.kind} "
        f"{lightcurve.object_id}) from ASAS-SN Sky Patrol V3. One row is one image, measured "
        "in up to three ways: on the original image (flux, mag), as a change since a "
        "reference image (flux_sub, mag_sub), and as that change plus the reference flux "
        "(flux_sub_ref, mag_sub_ref). An empty cell means that V3 gives no such measurement.",
        "All rows are kept, also flagged ones (quality) and non-detections (detected = 0), "
        "whose flux is a real measurement and can be negative. The errors are statistical "
        "only.",
    ]
    if lightcurve.missing:
        names = ", ".join(_column_name(product, "flux") for product in lightcurve.missing)
        parts.append(f"V3 has no data in this band for: {names}.")
    preliminary = [
        f"{count} in {_column_name(product, 'flux')}"
        for product, count in lightcurve.preliminary.items()
        if count
    ]
    if preliminary:
        parts.append(
            "The newest rows are preliminary and the next V3 release replaces them: "
            f"{', '.join(preliminary)}."
        )
    return " ".join(parts)


def _infos(lightcurve: V3Lightcurve) -> list[dict]:
    """Builds the INFO elements: flags, reference fluxes, releases and citation.

    Args:
        lightcurve (V3Lightcurve): Joined light curve.

    Returns:
        list[dict]: INFO elements for the writer.
    """
    infos = [
        {
            "name": "quality_bits",
            "value": config.V3_QUALITY_BITS,
            "content": f"Meaning of the quality bits, from {config.V3_URL}/flags. "
            "quality_sub uses bits 0 to 5 only.",
        }
    ]
    references = _reference_text(lightcurve)
    if references:
        infos.append(
            {
                "name": "reference_flux",
                "value": references,
                "content": "Flux in the reference image of each camera and field: "
                "flux_sub_ref = flux_sub + this value.",
            }
        )
    for product, meta in lightcurve.metas.items():
        column = _column_name(product, "flux")
        used_by = "flux_sub and flux_sub_ref" if product == "sub" else column
        if meta.get("release_id"):
            infos.append(
                {
                    "name": f"release_{column}",
                    "value": str(meta["release_id"]),
                    "content": f"Sky Patrol V3 release of {used_by}.",
                }
            )
        if meta.get("citation"):
            infos.append(
                {
                    "name": f"citation_{column}",
                    "value": str(meta["citation"]),
                    "content": f"For {used_by}.",
                }
            )
    thanks = next(
        (m["acknowledgement"] for m in lightcurve.metas.values() if m.get("acknowledgement")), None
    )
    if thanks:
        infos.append({"name": "acknowledgement", "value": str(thanks)})
    return infos


def _params(lightcurve: V3Lightcurve) -> list[dict]:
    """Builds the TABLE parameters.

    Args:
        lightcurve (V3Lightcurve): Joined light curve.

    Returns:
        list[dict]: PARAM elements for the writer.
    """
    params = [
        {
            "name": f"{lightcurve.kind}_id",
            "value": lightcurve.object_id,
            "ucd": "meta.id;meta.main",
            "description": f"Sky Patrol V3 {lightcurve.kind} id.",
        },
        {
            "name": "object_name",
            "value": lightcurve.name,
            "ucd": "meta.id",
            "description": "Name of the object in Sky Patrol V3.",
        },
    ]
    for name, value, ucd, text in (
        ("ra", lightcurve.ra_deg, "pos.eq.ra;meta.main", "Right ascension given by V3."),
        ("dec", lightcurve.dec_deg, "pos.eq.dec;meta.main", "Declination given by V3."),
    ):
        if value is not None:
            params.append(
                {"name": name, "value": value, "datatype": "double", "unit": "deg",
                 "ucd": ucd, "description": text}
            )
    return params


def issue_votable(lightcurve: V3Lightcurve) -> bytes:
    """Writes the light curve as a VOTable.

    Args:
        lightcurve (V3Lightcurve): Joined light curve.

    Returns:
        bytes: VOTable document.
    """
    table, calibrations, measurements = build_table(lightcurve)
    band = config.band_spec_for_code(lightcurve.band_code)
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        table,
        f"{lightcurve.name} {band.filter_name}",
        refposition=config.V3_REFPOSITION,
        timescale=config.V3_TIMESCALE,
        timeorigin=0.0,
        binary=False,
        calibrations=calibrations,
        measurements=measurements,
        infos=_infos(lightcurve),
        table_params=_params(lightcurve),
        table_description=_table_description(lightcurve),
    )
    logger.info(
        "%s issued %s=%s band=%s rows=%s",
        config.DISPLAY_NAME,
        lightcurve.kind,
        lightcurve.object_id,
        lightcurve.band_code,
        len(table),
    )
    return buffer.getvalue()
