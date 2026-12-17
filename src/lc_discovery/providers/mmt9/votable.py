"""VOTable of one MMT-9 light curve.

The measurements that pass the quality cuts of the archive are issued with unchanged values; the
document says how many were left out and gives the address of the full table. The magnitude is the
one without a colour correction. What the archive does not tell is named as unknown.
"""

from __future__ import annotations

import io
import logging

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Column, MaskedColumn, Table
from volightcurve import PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.providers.mmt9 import config

logger = logging.getLogger(__name__)

_HELP = "http://survey.favor2.info/favor2/search/photometry"
_COOSYS_ID = "system"

UNKNOWNS = (
    "Not stated by the archive: "
    "(a) the time scale. Local time is excluded: the eclipses of AA And agree with the UTC times of "
    "another archive (FRAM) to about one minute; "
    "(b) whether the time is the start or the middle of the exposure; "
    "(c) whether it has a heliocentric or barycentric correction; "
    "(d) the exposure time of each measurement; the first page says mostly 20 to 60 s; "
    "(e) the zero point in Jy; "
    "(f) the meaning of the numbers in the column flags."
)
_FIXED = (
    "(1) Fixed position: the star is measured at its position from Gaia DR2 (epoch 2015.5), the same "
    "in all years. A star with a large proper motion leaves the aperture, and its brightness falls "
    "falsely; lc_discovery saw this for Groombridge 1830 (7 arcsec per year). "
)
_FOUND = (
    "(1) Different objects: these points are not of one star of the archive's catalogue (Gaia DR2, G "
    "brighter than 14). They were detected on the images within "
    f"{config.UNCATALOGUED_RADIUS_ARCSEC:g} arcsec of the position and can be different objects; see "
    "the column distance_arcsec. "
)
WARNINGS = (
    "(2) Neighbours: a pixel has about 16 arcsec and the aperture a radius of 1.5 FWHM, so close "
    "neighbours add their light. "
    "(3) Precision: \"A single measurement does not get more accurate than roughly 0.02 mag\" "
    f"({_HELP}). For AA And (V = 10.8) lc_discovery found a scatter of 0.048 mag around the folded "
    "light curve, 2.2 times the errors in mag_err (2026-12-16). "
    "(4) Colour: mag has no colour correction. The archive corrects it by mag + (B-V) * color_term; "
    "do this with the known B-V of the star. The archive's own light curves use a B-V fitted to the "
    "light curve, which can be wrong: 1.03 for RR Lyr, 0.435 in the Hipparcos Catalogue. "
    "(5) Channels: the nine cameras can differ; for AA And by up to 0.03 mag. Compare them with the "
    "column channel. "
    "(6) False points: a star with only a few measurements can have false ones that pass the quality "
    "cuts. Seen in M67: a star of G = 12.6 with 15 good points and a median of 6.3 mag."
)


def _calibration() -> PhotDM:
    """Builds the calibration of the magnitude and its error."""
    return PhotDM(
        photcal=PhotCal(
            zp_flux=config.FILTER_ZP_FLUX_JY,
            zp_flux_unit="Jy",
            zp_mag=0.0,
            zp_mag_unit="mag",
            mag_sys=config.MAG_SYS,
            description=(
                "Calibration of mag and mag_err. The images are taken without a filter and calibrated "
                "against Gaia DR3 synthetic photometry; the archive: \"The resulting magnitudes are in "
                f"the Johnson V system, as the Clear band is closest to it\" ({_HELP}). The zero point "
                "in Jy and the Vega system are a choice of lc_discovery, the archive gives none: "
                f"{config.FILTER_IDENTIFIER} of the SVO Filter Profile Service."
            ),
        ),
        photometry_filter=PhotometryFilter(
            filter_id=config.FILTER_IDENTIFIER,
            name=config.FILTER_NAME,
            spectral_location=config.FILTER_EFFECTIVE_WAVELENGTH_M,
            spectral_location_unit="m",
        ),
    )


def build_table(rows: Table, ra_deg: float, dec_deg: float) -> Table:
    """Builds the issued table with UCDs and descriptions.

    Args:
        rows (astropy.table.Table): Good rows from ``fetch_light_curve``.
        ra_deg (float): Right ascension of the light curve.
        dec_deg (float): Declination of the light curve.

    Returns:
        astropy.table.Table: The same rows, in the same order.
    """
    table = Table()

    def add(name, source, ucd, description, unit=None):
        values = np.asarray(rows[source]) if isinstance(source, str) else source
        # A value that the archive writes as nan becomes an empty cell.
        missing = np.isnan(values) if values.dtype.kind == "f" else np.zeros(len(values), dtype=bool)
        if missing.any():
            column = MaskedColumn(np.ma.array(values, mask=missing), unit=unit, description=description)
        else:
            column = Column(values, unit=unit, description=description)
        column.meta["ucd"] = ucd
        table[name] = column

    distance = SkyCoord(ra_deg * u.deg, dec_deg * u.deg).separation(
        SkyCoord(np.asarray(rows["RA"]) * u.deg, np.asarray(rows["Dec"]) * u.deg)
    )
    add("mjd", "MJD", "time.epoch",
        "Modified Julian Date of the archive (MJD). Unknown: the time scale, whether it is the start or "
        "the middle of the exposure, and whether it is corrected to the Sun or the barycentre", "d")
    add("mag", "Mag", "phot.mag;em.opt.V",
        "Magnitude of the archive without a colour correction (Mag), white light calibrated to "
        "Johnson V", "mag")
    add("mag_err", "Magerr", "stat.error;phot.mag;em.opt.V", "Error of mag (Magerr)", "mag")
    add("channel", "Channel", "meta.id;instr", "Number of the camera, 1 to 9 (Channel)")
    add("color_term", "ColorTerm", "stat.fit.param",
        "Colour term of the image (ColorTerm). Corrected magnitude: mag + (B-V) * color_term")
    add("flags", "Flags", "meta.code",
        "Flags of the archive (Flags). It does not explain the numbers; it says that a blended star "
        "is kept among the good points")
    add("distance_arcsec", np.asarray(distance.arcsec), "pos.angDistance",
        "Distance of the measured position from the position of the light curve. Added by lc_discovery",
        "arcsec")
    add("ra_measured", "RA", "pos.eq.ra", "Right ascension of the aperture or of the detection (RA)", "deg")
    add("dec_measured", "Dec", "pos.eq.dec", "Declination of the aperture or of the detection (Dec)", "deg")
    add("x", "X", "pos.cartesian.x;instr.det", "Position on the detector (X)", "pix")
    add("y", "Y", "pos.cartesian.y;instr.det", "Position on the detector (Y)", "pix")
    add("fwhm", "FWHM", "instr.det.psf", "Seeing of the image (FWHM); the archive gives no unit")
    add("crowding", "Crowding", "stat.parameter", "Archive column Crowding, not explained")
    add("flux_radius", "FluxRadius", "stat.parameter", "Archive column FluxRadius, not explained")
    add("concentration", "Concentration", "stat.parameter",
        "Concentration of the light of the measurement (Concentration)")
    add("centroid_offset", "CentroidOffset", "stat.parameter", "Archive column CentroidOffset, not explained")
    add("std", "Std", "stat.stdev;arith.zp", "Scatter of the photometric residuals of the image (Std)", "mag")
    add("zp_std", "ZpStd", "stat.stdev;arith.zp", "Spatial variation of the zero point of the image (ZpStd)",
        "mag")
    add("nstars", "Nstars", "meta.number;arith.zp", "Archive column Nstars, not explained; probably the "
        "number of calibration stars")
    add("final_frac", "FinalFrac", "stat.parameter",
        "Fraction of the calibration stars kept in the fit of the image (FinalFrac)")
    return table


def issue_votable(archive: Table, *, ra_deg: float, dec_deg: float, catalogued: bool) -> bytes:
    """Writes the light curve as a VOTable.

    Args:
        archive (astropy.table.Table): All rows from ``fetch_light_curve``; some must be good.
        ra_deg (float): Right ascension of the light curve.
        dec_deg (float): Declination of the light curve.
        catalogued (bool): A star of the catalogue of the archive.

    Returns:
        bytes: VOTable document.
    """
    rows = archive[np.asarray(archive["good"])]
    table = build_table(rows, ra_deg, dec_deg)
    place = f"{ra_deg:.5f} {dec_deg:+.5f}"
    name = f"MMT-9 {place}"
    radius = config.STAR_RADIUS_ARCSEC if catalogued else config.UNCATALOGUED_RADIUS_ARCSEC
    full_table = (
        f"{config.ARCHIVE_URL}/text?ra={ra_deg % 360.0:.7f}&dec={dec_deg:.7f}&sr={radius / 3600.0:.7f}"
    )
    selection = (
        f"{len(rows)} of the {len(archive)} measurements of the archive are given; "
        f"{len(archive) - len(rows)} do not pass its quality cuts and were left out."
    )
    warnings = f"Please check the data before use. {_FIXED if catalogued else _FOUND}{WARNINGS}"
    calibration = _calibration()
    where = (
        "Position of the star in the archive: Gaia DR2, ICRS, epoch J2015.5."
        if catalogued
        else "Position of the search."
    )
    reference = {"ref": _COOSYS_ID} if catalogued else {}
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        table,
        f"{name} {config.FILTER_NAME}",
        refposition=config.REFPOSITION,
        timescale=config.TIMESCALE,
        timeorigin=config.MJD_ORIGIN,
        binary=False,
        coosys_id=_COOSYS_ID,
        coosys_system="ICRS" if catalogued else None,
        coosys_epoch="J2015.5" if catalogued else None,
        photdms={"mag": calibration, "mag_err": calibration},
        infos=[
            {"name": "data_warnings", "value": warnings},
            {"name": "not_stated_by_the_archive", "value": UNKNOWNS},
            {"name": "left_out_rows", "value": selection},
            {"name": "full_table", "value": full_table},
            {"name": "reference", "value": "10.1002/asna.201813509", "content": "Karpov et al. 2018"},
        ],
        table_params=[
            {"name": "object_name", "value": name, "ucd": "meta.id;meta.main",
             "description": "Made of the position; the archive does not name stars."},
            {"name": "ra", "value": ra_deg, "datatype": "double", "unit": "deg",
             "ucd": "pos.eq.ra;meta.main", "description": f"Right ascension. {where}", **reference},
            {"name": "dec", "value": dec_deg, "datatype": "double", "unit": "deg",
             "ucd": "pos.eq.dec;meta.main", "description": f"Declination. {where}", **reference},
        ],
        table_description=(
            f"Light curve at RA {ra_deg:.5f}, Dec {dec_deg:+.5f} (degrees) from the sky survey of MMT-9 "
            "(Mini-MegaTORTORA), nine wide-field cameras in the Caucasus, Russia. Source: "
            "http://survey.favor2.info/favor2/. One row is one measurement on one image in white light. "
            f"{selection} The address of the full table is in the INFO full_table. {warnings} {UNKNOWNS} "
            "The archive lists publications about the instrument (INFO reference is the one about the "
            "photometric calibration); it does not say how to cite its light curves."
        ),
    )
    logger.info("%s issued %s rows=%s", config.DISPLAY_NAME, name, len(table))
    return buffer.getvalue()
