"""VOTable of one SuperWASP series.

The archive's values are issued unchanged, also the suspicious ones; the descriptions say
how to recognise them. Added here: ``hjd`` (from ``TMID``), ``camera`` (from ``IMAGEID``),
and ``mag`` and ``mag_err``, which volightcurve calculates from ``flux`` and ``flux_err``.
"""

from __future__ import annotations

import io
import logging

import numpy as np
from astropy import units as u
from astropy.table import Column, MaskedColumn, Table
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.providers.superwasp_dr1 import config

logger = logging.getLogger(__name__)

_SECONDS_PER_DAY = 86400.0

_PAPER = "Butters et al. 2010 (arXiv:1009.5306), Sect. 4.1"
_FORMULA = f"{_PAPER}, Eq. 2: magnitude = 15 - 2.5 log10(flux in micro Vega)."
_FLUX_CALIBRATION = (
    "Calibration of the corrected flux (flux). "
    f"{_FORMULA} A micro Vega is a ratio, so it has no unit. The TAMUZ correction gives "
    '"a more consistent measurement between different cameras and years" (same section); it '
    "was not made where flag is 0."
)
# Measured on 2026-12-16; the numbers by star are in docs/providers/superwasp_dr1.md, section 5.
_FLUX2_CALIBRATION = (
    "Calibration of the flux before the TAMUZ correction (flux2). "
    f"{_FORMULA} By definition it is the same as for the corrected flux: \"In both the flux "
    'cases the units are given as micro Vegas" (same section). In practice each camera and year '
    "has its own offset. lc_discovery compared the magnitudes of flux2 and flux in five stars: "
    "the median difference (flux2 minus flux) of a star is between -0.20 and +0.06 mag, and "
    "that of one camera in one year (at least 100 points) between -0.24 and +0.32 mag. So "
    "magnitudes calculated from flux2 are not on one scale. The archive gives no zero point "
    "for each camera, and none was invented."
)

DATA_WARNINGS = (
    "All values are issued as the archive gives them; please check them before use. "
    "(1) flag = 0: the camera correction (TAMUZ) was not made, and flux is normally a copy of "
    "the uncorrected flux2; such points can be offset from the corrected ones. "
    "(2) Faint stars: flux_err is negative in many rows where flux2 is negative; flux2_err "
    "is positive there. "
    "(3) Faint stars: some rows have a negative flux2 but a positive flux; they look like "
    "normal points but are not. "
    "(4) flux2 has a different offset for each camera and year (see its photcal group). "
    "Compare flux with flux2 and use flag, camera, exposure_id, ccdx and ccdy to select or "
    "correct points."
)


_SERIES_TEXT = {
    config.UNFILTERED.code: (
        "These are the points of 2004, taken without a filter; the later points of the object, "
        "taken with a filter, are a separate light curve."
    ),
    config.FILTERED.code: (
        "These are the points taken with the broad-band filter, 400 to 700 nm, from 2006 on; "
        "points of 2004, taken without a filter, are a separate light curve."
    ),
}


def _calibrations(series: config.WaspSeries) -> tuple[PhotDM, PhotDM, PhotDM]:
    """Builds the calibrations of ``flux``, ``flux2`` and ``mag``.

    A photcal group lists values only; ``flux`` and ``flux2`` get one group each, with
    their own descriptions, although the numbers are equal.

    Args:
        series (config.WaspSeries): Series.

    Returns:
        tuple[PhotDM, PhotDM, PhotDM]: Three objects, so that each gets its own group.
    """
    filtered = bool(series.filter_identifier)
    phot_filter = PhotometryFilter(
        filter_id=series.filter_identifier or None,
        name=series.filter_name,
        spectral_location=config.FILTER_EFFECTIVE_WAVELENGTH_M if filtered else None,
        spectral_location_unit="m",
    )
    no_filter = (
        ""
        if filtered
        else " The telescopes had no filter in 2004, so there is no filter identifier and no "
        "zero point in Jy."
    )

    def micro_vega(text: str) -> PhotCal:
        return PhotCal(
            zp_flux=config.ZP_FLUX_MICRO_VEGA,
            zp_mag=config.ZP_MAG,
            zp_mag_unit="mag",
            mag_sys=config.MAG_SYS,
            description=f"{text}{no_filter}",
        )

    if filtered:
        mag = PhotCal(
            zp_flux=config.FILTER_ZP_FLUX_JY,
            zp_flux_unit="Jy",
            zp_mag=0.0,
            zp_mag_unit="mag",
            mag_sys=config.MAG_SYS,
            description=(
                "Calibration of mag, calculated from flux. Zero point of the filter from the SVO Filter Profile Service "
                "(WASP/SuperWASP.SW). Added by lc_discovery; the archive does not give it."
            ),
        )
    else:
        mag = micro_vega(f"Calibration of mag, calculated from flux. {_FORMULA}")
    flux, flux2 = micro_vega(_FLUX_CALIBRATION), micro_vega(_FLUX2_CALIBRATION)
    return tuple(
        PhotDM(photcal=photcal, photometry_filter=phot_filter) for photcal in (flux, flux2, mag)
    )


_SHARED = {"hjd": "time.epoch", "flag": "meta.code.qual", "camera": "meta.id;instr"}
_MEASUREMENTS = (
    Measurement(
        {**_SHARED, "flux": "phot.flux", "flux_err": "stat.error;phot.flux",
         "mag": "phot.mag", "mag_err": "stat.error;phot.mag"},
        description="One value, given as flux and as mag (calculated from flux by lc_discovery). "
                    "camera is ancillary.",
    ),
    Measurement(
        {**_SHARED, "flux2": "phot.flux", "flux2_err": "stat.error;phot.flux"},
        description="The flux before the TAMUZ correction. camera is ancillary.",
    ),
)


def build_table(rows: Table, series: config.WaspSeries) -> tuple[Table, dict, tuple]:
    """Builds the issued table with UCDs and descriptions.

    Args:
        rows (astropy.table.Table): Rows from ``lightcurve.fetch_series``.
        series (config.WaspSeries): Series of these rows.

    Returns:
        tuple: The table, the calibrations of each value column, and the two measure
            groups (``flux`` with ``mag``; ``flux2``), both with ``flag`` and ``camera``.
    """
    flux_calibration, flux2_calibration, mag_calibration = _calibrations(series)
    zero_point = flux_calibration.photcal.zero_point
    flux = np.asarray(rows["TAMFLUX2"], dtype=float)
    flux_err = np.asarray(rows["TAMFLUX2_ERR"], dtype=float)
    detected = flux > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        mag = zero_point.flux_to_mag(flux * u.dimensionless_unscaled).value
        mag_err = zero_point.flux_err_to_mag_err(flux, flux_err).value

    micro_vega = u.dimensionless_unscaled  # a ratio; declared, or the flux cannot be converted
    table = Table()

    def add(name, values, ucd, description, unit=None, mask=None):
        kind = Column if mask is None else MaskedColumn
        extra = {} if mask is None else {"mask": mask}
        table[name] = kind(values, unit=unit, description=description, meta={"ucd": ucd}, **extra)

    add("hjd", np.asarray(rows["TMID"], dtype=float) / _SECONDS_PER_DAY + config.TMID_JD_REF,
        "time.epoch",
        "Heliocentric Julian Date of mid-exposure (archive column TMID, whole seconds). The "
        "archive does not name the time scale; UTC was found by lc_discovery from the exposure "
        "start times in exposure_id", unit="d")
    add("camera", rows["camera"], "meta.id;instr",
        "WASP camera, the first three digits of exposure_id. Cameras can differ in zero point")
    add("flux", rows["TAMFLUX2"], "phot.flux;em.opt",
        "Corrected flux in micro Vega (archive column TAMFLUX2; TAMUZ correction for the "
        "differences between cameras and years). Where flag is 0 the correction was not made. "
        "Can be negative. Not reliable where flux2 is negative and this value is positive", unit=micro_vega)
    add("flux_err", rows["TAMFLUX2_ERR"], "stat.error;phot.flux;em.opt",
        "Error of flux in micro Vega (archive column TAMFLUX2_ERR). The archive gives negative "
        "errors in many rows where flux2 is negative", unit=micro_vega)
    add("mag", np.where(detected, mag, np.nan), "phot.mag;em.opt",
        "Magnitude, calculated by lc_discovery from flux: 15 - 2.5 log10(flux). Empty where "
        "flux is zero or negative", unit="mag", mask=~detected)
    add("mag_err", np.where(detected, mag_err, np.nan), "stat.error;phot.mag;em.opt",
        "Error of mag, calculated by lc_discovery from flux and flux_err without the sign of "
        "flux_err; a negative flux_err makes it suspicious. Empty where mag is empty",
        unit="mag", mask=~detected)
    add("flux2", rows["FLUX2"], "phot.flux;em.opt",
        "Flux before the TAMUZ correction, in micro Vega (archive column FLUX2). Each camera and "
        "year has its own offset, see the photcal group", unit=micro_vega)
    add("flux2_err", rows["FLUX2_ERR"], "stat.error;phot.flux;em.opt",
        "Error of flux2 in micro Vega (archive column FLUX2_ERR)", unit=micro_vega)
    add("flag", rows["FLAG"], "meta.code.qual",
        "Bit mask of the archive: 32 = the TAMUZ correction was made; 0 = it was not, and flux "
        "is normally a copy of flux2")
    # Not "image_id": volightcurve takes a name with "mag" in it for a magnitude.
    add("exposure_id", rows["IMAGEID"], "meta.id;obs.image",
        "Archive column IMAGEID: camera (3 digits), UTC start of the exposure (YYYYMMDDhhmmss), "
        "one more digit")
    add("ccdx", rows["CCDX"], "pos.cartesian.x;instr.det", "X position on the CCD in 1/16 pixel")
    add("ccdy", rows["CCDY"], "pos.cartesian.y;instr.det", "Y position on the CCD in 1/16 pixel")
    calibrations = {"flux": [flux_calibration], "mag": [mag_calibration], "flux2": [flux2_calibration]}
    return table, calibrations, _MEASUREMENTS


def issue_votable(rows: Table, *, name: str, series: config.WaspSeries) -> bytes:
    """Writes one series as a VOTable.

    Args:
        rows (astropy.table.Table): Rows from ``lightcurve.fetch_series``.
        name (str): Archive name of the object.
        series (config.WaspSeries): Series of these rows.

    Returns:
        bytes: VOTable document.
    """
    table, calibrations, measurements = build_table(rows, series)
    position = (
        ("ra", rows.meta["ra_deg"], "pos.eq.ra;meta.main", "Right ascension given by the archive."),
        ("dec", rows.meta["dec_deg"], "pos.eq.dec;meta.main", "Declination given by the archive."),
    )
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        table,
        f"{name} {series.filter_name}",
        refposition=config.WASP_REFPOSITION,
        timescale=config.WASP_TIMESCALE,
        timeorigin=0.0,
        binary=False,
        calibrations=calibrations,
        measurements=list(measurements),
        infos=[
            {"name": "data_warnings", "value": DATA_WARNINGS},
            {"name": "citation", "value": "2010A&A...520L..10B", "content": "Butters et al. 2010"},
            {"name": "acknowledgement", "value": config.ACKNOWLEDGEMENT},
        ],
        table_params=[
            {"name": "object_name", "value": name, "ucd": "meta.id;meta.main",
             "description": "Name of the object in the SuperWASP archive."},
            *(
                {"name": key, "value": value, "datatype": "double", "unit": "deg", "ucd": ucd,
                 "description": text}
                for key, value, ucd, text in position
            ),
        ],
        table_description=(
            f"Light curve of {name} from SuperWASP (Wide Angle Search for Planets), a survey for "
            "transiting planets with wide-field cameras on La Palma and in South Africa, 2004 to "
            f"2008. Source: public data release 1 at {config.WASP_URL}, described in Butters et "
            "al. 2010, A&A 520, L10 (https://arxiv.org/abs/1009.5306). "
            f"{_SERIES_TEXT[series.code]} "
            "One row is the aperture photometry of one 30 s exposure of one camera; two cameras "
            "can take the same moment. The pixels are 13.7 arcsec wide, so a close neighbour can "
            "add its light. The main columns are flux (corrected for the differences between "
            "cameras and years by the survey, method TAMUZ) and mag (calculated from it). "
            f"{DATA_WARNINGS}"
        ),
    )
    logger.info(
        "%s issued %s series=%s rows=%s", config.DISPLAY_NAME, name, series.code, len(table)
    )
    return buffer.getvalue()
