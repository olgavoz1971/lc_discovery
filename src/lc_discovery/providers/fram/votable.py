"""VOTable of one FRAM light curve: one band around one position.

The clean measurements are issued with unchanged values; the document says how many were left
out and why, and gives the address of the full table. The column ``time`` is left out: it is
``mjd`` written as a date. Added here: ``distance_arcsec``. What the archive does not tell is
named as unknown.
"""

from __future__ import annotations

import io
import logging

import numpy as np
from astropy.table import Column, MaskedColumn, Table
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.providers.fram import config
from lc_discovery.providers.fram.catalog import FramRequest
from lc_discovery.providers.fram.measurements import clean

logger = logging.getLogger(__name__)

_HELP = "http://fram.fzu.cz/archive/search/photometry/"

UNKNOWNS = (
    "Not stated by the archive: "
    "(a) whether the time is the start or the middle of the exposure; "
    "(b) whether the time has a heliocentric or barycentric correction, so refposition is UNKNOWN; "
    "(c) the exposure time; "
    "(d) the zero point and the magnitude system; "
    "(e) the meaning of the numbers in the column flags; "
    "(f) the reference frame of the measured positions; "
    "(g) the aperture of the photometry."
)


# Ancillary members of the measure group (proposal 3.2); their roles are the column UCDs.
# There is no quality flag: the archive does not explain flags. ra_measured,
# dec_measured, site, image_id and night are not members.
ANCILLARY = ("flags", "fwhm", "std", "nstars", "color_term", "distance_arcsec", "ccd")
MEASUREMENT_NOTE = (
    "flags, fwhm, std, nstars, color_term, distance_arcsec and ccd are ancillary, not values. "
    "flags is not a quality flag: the archive does not explain its numbers."
)


def _measurement(table: Table) -> Measurement:
    """Builds the one measure group: time, mag, its error and the ancillary members."""
    members = {"mjd": "time.epoch", "mag": "phot.mag", "magerr": "stat.error;phot.mag"}
    members.update({name: table[name].meta["ucd"] for name in ANCILLARY})
    return Measurement(members, description=MEASUREMENT_NOTE)


def _data_warnings(request: FramRequest) -> str:
    """Writes what the user has to know before using the data."""
    return (
        "Please check the data before use. "
        "(1) Other stars: the archive has no star list. The table has the measurements within "
        f"{request.radius_arcsec:g} arcsec of the position; the plugin offers 10 arcsec for a crowded "
        "field and 40 arcsec for an isolated star. A neighbour can be taken when the star itself was "
        "not detected on a frame. A small radius does not remove the light of a neighbour that falls "
        "on the same pixels; the pixels of the wide-field cameras are 6 or 14.1 arcsec wide. "
        "(2) Precision: for AA And (V = 10.9) lc_discovery found a scatter of about 0.05 mag around the "
        "folded light curve (2026-12-16), 1.1 to 1.4 times the errors in magerr. "
        "(3) Cameras: the cameras \"sit tenths of a magnitude apart\" "
        f"({_HELP}); compare them with the columns site and ccd. "
        "(4) Colour: mag is the default magnitude of the archive, without a colour correction. "
        "Its help page: a star whose colour differs from the calibration stars \"picks up an offset "
        "that follows the color response of the frame\"; the effect is largest in B."
    )


def _selection(archive: Table, rows: Table) -> str:
    """Says which rows of the archive are not in the light curve."""
    bad = int(np.count_nonzero(~np.asarray(np.ma.filled(archive["good"], False)).astype(bool)))
    return (
        f"{len(rows)} of the {len(archive)} measurements of the archive are given. Left out: {bad} that "
        "do not pass the quality cuts of the archive (its column good), and "
        f"{len(archive) - bad - len(rows)} that are probably another object: farther than 2.5 pixels of "
        "the camera from the position, or not the nearest one on the frame (rule of the program "
        "lcserver, https://github.com/karpov-sv/lcserver)."
    )


def _calibration(band: str) -> PhotDM:
    """Builds the calibration of the magnitude (a PHOTCAL group lists values only).

    Args:
        band (str): Band of the archive.

    Returns:
        PhotDM: With a zero point for B, V, R and I; without any value for other bands.
    """
    if band in config.CALIBRATION:
        zero_point, wavelength = config.CALIBRATION[band]
        identifier = config.BANDS[band]
        return PhotDM(
            photcal=PhotCal(
                zp_flux=zero_point,
                zp_flux_unit="Jy",
                zp_mag=0.0,
                zp_mag_unit="mag",
                mag_sys=config.MAG_SYS,
                description=(
                    "Calibration of mag. The zero point in Jy, the filter identifier and "
                    "the Vega system are a choice of lc_discovery; the archive states none of them. "
                    f"The values are of {identifier} in the SVO Filter Profile Service. That B, V, R, I "
                    "are Johnson-Cousins bands, calibrated against Gaia DR3 synthetic photometry, is "
                    "written in the program lcserver (https://github.com/karpov-sv/lcserver)."
                ),
            ),
            photometry_filter=PhotometryFilter(
                filter_id=identifier,
                name=band,
                spectral_location=wavelength,
                spectral_location_unit="m",
            ),
        )
    what = {
        "N": "N is the channel without a filter. It is calibrated against R of a catalogue, as "
        "written in the program lcserver (https://github.com/karpov-sv/lcserver), so it is not a "
        "standard band. ",
        "z": "The z filter is on the La Palma telescope. ",
    }.get(band, f"The archive does not describe the band {band}. ")
    return PhotDM(
        photcal=PhotCal(
            description=(
                f"Calibration of mag. {what}The zero point and the magnitude system are "
                "unknown; none is written."
            )
        ),
        photometry_filter=PhotometryFilter(name=band),
    )


def build_table(rows: Table, request: FramRequest) -> Table:
    """Builds the issued table with UCDs and descriptions.

    Args:
        rows (astropy.table.Table): Clean rows of one band.
        request (FramRequest): What the light curve was asked for.

    Returns:
        astropy.table.Table: The same rows, in the same order.
    """
    table = Table()
    light = config.BAND_UCD.get(request.band, "em.opt")

    def add(name, ucd, description, unit=None, kind=None, source=None):
        values = rows[source or name]
        if kind is not None:
            values = values.astype(kind)
        values = values.data if isinstance(values, (Column, MaskedColumn)) else values
        column = MaskedColumn if np.ma.is_masked(values) else Column
        table[name] = column(values, unit=unit, description=description, meta={"ucd": ucd})

    add("mjd", "time.epoch",
        "Modified Julian Date of the exposure (words of the archive), UTC. Unknown: whether it is the "
        "start or the middle of the exposure, and whether it is corrected to the Sun or the "
        "barycentre", unit="d")
    add("mag", f"phot.mag;{light}",
        f"Magnitude in the band {request.band} of the archive, without a colour correction", unit="mag")
    add("magerr", f"stat.error;phot.mag;{light}", "Error of mag", unit="mag")
    add("distance_arcsec", "pos.angDistance",
        "Distance of the measured position from the position of the request. Added by lc_discovery",
        unit="arcsec")
    add("site", "meta.id;instr.obsty",
        "Site. auger, auger2: Pierre Auger Observatory, Argentina; cta-n: La Palma, Spain; cta-s0, "
        "cta-s1: Paranal, Chile", kind=str)
    add("ccd", "meta.id;instr",
        "Camera of the site. NF and C: narrow field, WF: wide field. The names were matched to the "
        "telescopes of http://fram.fzu.cz/ as in lcserver", kind=str)
    add("flags", "meta.code",
        "Flags of the archive; it does not explain the numbers")
    # Other names than in the archive: ra and dec are the position of the request (PARAM).
    add("ra_measured", "pos.eq.ra",
        "Right ascension measured on the frame (archive column ra); reference frame not stated",
        unit="deg", source="ra")
    add("dec_measured", "pos.eq.dec",
        "Declination measured on the frame (archive column dec); reference frame not stated",
        unit="deg", source="dec")
    add("fwhm", "instr.det.psf", "Archive column fwhm, in pixels of the camera", unit="pix")
    add("std", "stat.stdev;arith.zp", "Scatter of the photometric zero point of the frame", unit="mag")
    add("nstars", "meta.number;arith.zp", "Number of calibration stars in the frame")
    add("color_term", "stat.fit.param",
        "Colour term of the frame. The archive does not describe the column; its help page applies "
        "the colour term with B-V. It is not applied in mag")
    add("image_id", "meta.id;obs.image", "Number of the frame (the exposure) in the archive")
    add("night", "meta.id;obs", "Observing night, YYYYMMDD", kind=str)
    return table


def issue_votable(archive: Table, request: FramRequest) -> bytes:
    """Writes the light curve as a VOTable.

    Args:
        archive (astropy.table.Table): All rows of one band from ``fetch_measurements``; some
            of them must be clean.
        request (FramRequest): What the light curve was asked for.

    Returns:
        bytes: VOTable document.
    """
    rows = clean(archive)
    table = build_table(rows, request)
    selection = _selection(archive, rows)
    full_table = (
        f"{config.VOTABLE_URL}?ra={request.ra_deg % 360.0:.7f}&dec={request.dec_deg:.7f}"
        f"&sr={request.radius_arcsec / 3600.0:.7f}"
    )
    name = f"FRAM {request.ra_deg:.5f} {request.dec_deg:+.5f}"
    warnings = _data_warnings(request)
    calibration = _calibration(request.band)
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        table,
        f"{name} {request.band} {request.radius_arcsec:g} arcsec",
        refposition=config.REFPOSITION,
        timescale=config.TIMESCALE,
        timeorigin=config.MJD_ORIGIN,
        binary=False,
        calibrations={"mag": [calibration]},
        measurements=[_measurement(table)],
        infos=[
            {"name": "data_warnings", "value": warnings},
            {"name": "not_stated_by_the_archive", "value": UNKNOWNS},
            {"name": "left_out_rows", "value": selection},
            {"name": "full_table", "value": full_table},
            {"name": "reference", "ID": "reference_2019", "value": "10.1051/epjconf/201919702008",
             "content": "Janecek et al. 2019"},
            {"name": "reference", "ID": "reference_2010", "value": "10.1155/2010/849382",
             "content": "Prouza et al. 2010"},
        ],
        table_params=[
            {"name": "object_name", "value": name, "ucd": "meta.id;meta.main",
             "description": "Made of the position of the request; the archive does not name stars."},
            {"name": "ra", "value": request.ra_deg, "datatype": "double", "unit": "deg",
             "ucd": "pos.eq.ra;meta.main", "description": "Right ascension of the request."},
            {"name": "dec", "value": request.dec_deg, "datatype": "double", "unit": "deg",
             "ucd": "pos.eq.dec;meta.main", "description": "Declination of the request."},
            {"name": "radius", "value": request.radius_arcsec, "datatype": "double", "unit": "arcsec",
             "ucd": "pos.angDistance", "description": "Radius of the light curve around the position."},
        ],
        table_description=(
            f"Light curve in the band {request.band} within {request.radius_arcsec:g} arcsec of RA {request.ra_deg:.5f}, Dec "
            f"{request.dec_deg:+.5f} (degrees) from the FRAM archive: small robotic telescopes of the "
            "Institute of Physics of the Czech Academy of Sciences in Argentina, La Palma and Chile. "
            "Source: http://fram.fzu.cz/. "
            f"One row is one measurement on one exposure. {selection} The address of the full table is "
            "in the INFO full_table. "
            f"{warnings} {UNKNOWNS} "
            "The archive lists publications about the telescopes (INFO reference); it does not say "
            "how to cite its light curves."
        ),
    )
    logger.info("%s issued %s %s rows=%s", config.DISPLAY_NAME, name, request.band, len(table))
    return buffer.getvalue()
