"""VOTable of one MMT-9 light curve.

The measurements that pass the quality cuts of the archive are issued with unchanged values; the
document says how many were left out and gives the address of the full table. Both magnitudes of the
archive are issued, each with its own calibration. What the archive does not tell is named as unknown.
"""

from __future__ import annotations

import io
import logging

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Column, MaskedColumn, Table
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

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
    "(e) the response in white light, which V curve mag_calib refers to, and any zero point in Jy; "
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
    "(4) Colour: mag is in white light, not in V; its zero point is set by V, so it equals V only for a "
    "star with B-V = 0. mag_calib is the magnitude corrected by the archive: mag + (B-V) * color_term. "
    "The archive fits this B-V to the light curve itself (PARAM b_v_used), and it can be wrong: 1.03 for "
    "RR Lyr (0.435 in the Hipparcos Catalogue), 46.9 for a star in M67. Compare it with the known B-V "
    "of the star before you use mag_calib; with the known B-V, correct mag yourself. "
    "(5) Channels: the nine cameras can differ; for AA And by up to 0.04 mag. Compare them with the "
    "column channel. "
    "(6) False points: a star with only a few measurements can have false ones that pass the quality "
    "cuts. Seen in M67: a star of G = 12.6 with 15 good points and a median of 6.3 mag."
)


# Ancillary members of both measure groups (proposal 3.2); their roles are the column UCDs.
# There is no quality flag: the archive does not explain flags. The other columns
# (ra_measured, dec_measured, x, y, flux_radius, zp_std, final_frac) are not members.
ANCILLARY = ("flags", "fwhm", "std", "nstars", "color_term", "distance_arcsec", "channel",
             "crowding", "concentration", "centroid_offset")
MEASUREMENT_NOTE = (
    "flags, fwhm, std, nstars, color_term, distance_arcsec, channel, crowding, concentration and "
    "centroid_offset are ancillary, not values. flags is not a quality flag: the archive does not "
    "explain its numbers."
)


def _measurements(table: Table) -> list[Measurement]:
    """Builds the measure groups of mag and of mag_calib, with the same ancillary members."""
    ancillary = {name: table[name].meta["ucd"] for name in ANCILLARY}
    return [
        Measurement({"mjd": "time.epoch", value: "phot.mag", f"{value}_err": "stat.error;phot.mag",
                     **ancillary}, description=MEASUREMENT_NOTE)
        for value in ("mag", "mag_calib")
    ]


def _white_light_calibration() -> PhotDM:
    """Builds the calibration of ``mag``: white light, no zero point in Jy is known."""
    return PhotDM(
        photcal=PhotCal(
            description=(
                "Calibration of mag. White light, without a filter (the archive calls it "
                "Clear). Each image has a zero point from Gaia DR3 synthetic photometry in V; the archive: "
                "\"The stored magnitude has the zero point applied but not the color term\" "
                f"({_HELP}). So mag is not a magnitude in V. The response in white light, the zero point in Jy "
                "and the magnitude system are not given by the archive; none is written."
            )
        ),
        photometry_filter=PhotometryFilter(name=config.CLEAR_NAME),
    )


def _v_calibration() -> PhotDM:
    """Builds the calibration of ``mag_calib``."""
    return PhotDM(
        photcal=PhotCal(
            zp_flux=config.FILTER_ZP_FLUX_JY,
            zp_flux_unit="Jy",
            zp_mag=0.0,
            zp_mag_unit="mag",
            mag_sys=config.MAG_SYS,
            description=(
                "Calibration of mag_calib: white light corrected to V with the colour "
                "term of the image. The archive: \"The resulting magnitudes are in the Johnson V system, as "
                f"the Clear band is closest to it\" ({_HELP}). It does not say which V curve is meant and "
                "gives no zero point in Jy. The filter identifier, the zero point and the Vega system are a "
                f"choice of lc_discovery: {config.FILTER_IDENTIFIER} of the SVO Filter Profile Service, where "
                "the zero point is calculated, not measured."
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
    add("mag", "Mag", "phot.mag;em.opt",
        "White-light magnitude of the archive (Mag). Its zero point is set by V, but the colour of the star "
        "is not corrected, so it is not a magnitude in V", "mag")
    add("mag_err", "Magerr", "stat.error;phot.mag;em.opt", "Error of mag (Magerr)", "mag")
    add("mag_calib", "MagCalib", "phot.mag;em.opt.V",
        "V magnitude of the archive (MagCalib): mag + (B-V) * color_term, with the B-V of the PARAM b_v_used. "
        "The archive fits this B-V to the light curve; it can be wrong", "mag")
    add("mag_calib_err", "Magerr", "stat.error;phot.mag;em.opt.V",
        "Error of mag_calib: the same numbers as mag_err, because the archive gives one error (Magerr) for "
        "both. The error of the B-V is not included", "mag")
    add("channel", "Channel", "meta.id;instr", "Number of the camera, 1 to 9 (Channel)")
    add("color_term", "ColorTerm", "stat.fit.param",
        "Colour term of the image (ColorTerm); mag_calib = mag + (B-V) * color_term")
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
    white_light, v_band = _white_light_calibration(), _v_calibration()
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
        f"{name} {config.CLEAR_NAME}",
        refposition=config.REFPOSITION,
        timescale=config.TIMESCALE,
        timeorigin=config.MJD_ORIGIN,
        binary=False,
        coosys_id=_COOSYS_ID,
        coosys_system="ICRS" if catalogued else None,
        coosys_epoch="J2015.5" if catalogued else None,
        calibrations={"mag": [white_light], "mag_calib": [v_band]},
        measurements=_measurements(table),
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
            {"name": "b_v_used", "value": archive.meta["b_v"], "datatype": "double", "unit": "mag",
             "ucd": "phot.color;em.opt.B;em.opt.V",
             "description": "B-V that the archive used for mag_calib. Fitted to the light curve, not a "
                            "measured colour of the star."},
        ],
        table_description=(
            f"Light curve at RA {ra_deg:.5f}, Dec {dec_deg:+.5f} (degrees) from the sky survey of MMT-9 "
            "(Mini-MegaTORTORA), nine wide-field cameras in the Caucasus, Russia. Source: "
            "http://survey.favor2.info/favor2/. One row is one measurement on one image in white light, "
            "with two magnitudes: mag (not corrected) and mag_calib (corrected to V by the archive). "
            f"{selection} The address of the full table is in the INFO full_table. {warnings} {UNKNOWNS} "
            "The archive lists publications about the instrument (INFO reference is the one about the "
            "photometric calibration); it does not say how to cite its light curves."
        ),
    )
    logger.info("%s issued %s rows=%s", config.DISPLAY_NAME, name, len(table))
    return buffer.getvalue()
