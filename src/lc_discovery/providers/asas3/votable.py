"""VOTable of one ASAS-3 light curve.

Every row of the archive's file is issued, also those of neighbours and those without a
measurement. The values are unchanged, with one exception: 29.999 and 99.999 become empty
cells. Added here: ``mag`` and ``mag_err`` (the aperture the archive chose), ``is_requested``
and the full HJD.
"""

from __future__ import annotations

import io
import logging
from collections import Counter

import numpy as np
from astropy.table import Column, MaskedColumn, Table
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.providers.asas3 import config

logger = logging.getLogger(__name__)

_APERTURES = range(5)
_HELP = "https://www.astrouw.edu.pl/asas/explanations.html"

DATA_WARNINGS = (
    "Please check the data before use. "
    "(1) Other stars: the archive gives every entry within 25 arcsec. is_requested is 1 for the "
    "star that was asked for and 0 for the others; designation names the star of each row. One "
    "real star can have two designations, so the rows with 0 are not always another star. "
    "(2) Errors: all the errors are averages for the whole frame, not errors of this star "
    f'("ERR_x are not individual photometric errors, but average for the frame", {_HELP}). '
    "Compared with the real scatter of four stars they were about 3 times too large at 9.3 mag, "
    "right at 11.9 mag and about 3 times too small at 13.7 mag. "
    "(3) Fields: the same star can have an offset of 0.1 to 0.2 mag between two fields (same "
    "page); compare them with the column field. "
    "(4) Empty magnitudes: 29.999 (not measured) and 99.999 (not explained by the archive) were "
    "replaced by empty cells; nothing else was changed and no row was removed. "
    "(5) grade: A best data; B mean data; C like A and B but with a missing measurement; "
    'D "worst data, probably useless". '
    "(6) Stars brighter than about 8 mag are saturated. The pixels are 15 arcsec wide, so a close "
    "neighbour can add its light; then the magnitude gets brighter from mag_0 to mag_4. "
    "(7) Colour: the magnitudes have no colour correction, so a star whose colour differs from that "
    "of the calibration stars (Tycho) can have an offset. The archive gives neither its size nor a "
    "colour term."
)


_MEASUREMENT_NOTE = (
    "grade is the quality of the frame (A to D), the flag of every magnitude of the row."
)


def _calibration(value: str, aperture: str) -> PhotDM:
    """Builds the calibration of one magnitude (a PHOTCAL group lists values only).

    Args:
        value (str): Magnitude column.
        aperture (str): Text naming the aperture.

    Returns:
        PhotDM: A new object.
    """
    return PhotDM(
        photcal=PhotCal(
            zp_flux=config.FILTER_ZP_FLUX_JY,
            zp_flux_unit="Jy",
            zp_mag=0.0,
            zp_mag_unit="mag",
            mag_sys=config.MAG_SYS,
            description=(
                f"Calibration of {value}, {aperture}. The archive on its magnitudes: "
                '"converted to Johnson\'s V using V=v+const calibration only (no color '
                'correction)"; the constant is the median for Tycho stars, whose V was calculated from '
                "the Tycho magnitudes VT and BT; accurate on average to about 0.05 mag; "
                f'"ASAS never pretended to be on any standard system" ({_HELP}). '
                "The archive names no filter curve and gives no zero point in Jy. The filter "
                "identifier, the zero point and the Vega system are a choice of lc_discovery: "
                "Generic/Johnson.V of the SVO Filter Profile Service, where the zero point is "
                "calculated, not measured."
            ),
        ),
        photometry_filter=PhotometryFilter(
            filter_id=config.FILTER_IDENTIFIER,
            name=config.FILTER_NAME,
            spectral_location=config.FILTER_EFFECTIVE_WAVELENGTH_M,
            spectral_location_unit="m",
        ),
    )


def build_table(rows: Table, designation: str) -> tuple[Table, dict, list[Measurement]]:
    """Builds the issued table with UCDs and descriptions.

    Args:
        rows (astropy.table.Table): Rows from ``lightcurve.fetch_star``.
        designation (str): Archive name of the star that was asked for.

    Returns:
        tuple: The table, the calibrations of each magnitude, and one measure group per
            magnitude: time ``hjd``, the error, the flag ``grade``; ``aperture`` is ancillary
            in the group of ``mag``. ``is_requested``, ``flag`` and the ids are not members.
    """
    table = Table()
    calibrations: dict[str, list[PhotDM]] = {}
    measurements: list[Measurement] = []

    def add(name, values, ucd, description, unit=None):
        kind = MaskedColumn if np.ma.isMaskedArray(values) else Column
        table[name] = kind(values, unit=unit, description=description, meta={"ucd": ucd})

    def add_magnitude(name, values, errors, aperture, source):
        missing = np.isin(values, config.NOT_MEASURED)
        error_name = f"{name}_err"
        add(name, np.ma.array(np.where(missing, np.nan, values), mask=missing),
            "phot.mag;em.opt.V",
            f"V magnitude, {aperture} ({source}). Empty: 29.999 (not measured) or 99.999 in the "
            "archive", unit="mag")
        add(error_name, errors, "stat.error;phot.mag;em.opt.V",
            f"Error for {name} ({source.replace('MAG', 'MER')}). An average for the whole "
            "frame, not the error of this star", unit="mag")
        calibrations[name] = [_calibration(name, aperture)]
        members = {"hjd": "time.epoch", name: "phot.mag", error_name: "stat.error;phot.mag",
                   "grade": "meta.code.qual"}
        if name == "mag":
            members["aperture"] = "instr.setup"
        measurements.append(Measurement(members, description=_MEASUREMENT_NOTE))

    magnitudes = np.array([rows[f"MAG_{number}"] for number in _APERTURES])
    errors = np.array([rows[f"MER_{number}"] for number in _APERTURES])
    chosen = np.asarray(rows["aperture"]), np.arange(len(rows))
    # The archive gives 5 decimals; the rounding removes the noise of the addition.
    add("hjd", np.round(np.asarray(rows["HJD"]) + config.HJD_OFFSET, 5), "time.epoch",
        "Heliocentric Julian Date given by the archive, for the start of the exposure: add 90 s "
        "for the middle of the 180 s exposure. The archive names neither the time scale nor the "
        "moment; UTC and the start were found by lc_discovery from 12 stars observed also by "
        "SuperWASP (+89 s, formal error 4 s). There is one value for the whole frame, not for "
        "each star", unit="d")
    add("is_requested", (np.asarray(rows["designation"]) == designation).astype(np.int16),
        "meta.code",
        f"1 = row of {designation}, the star that was asked for; 0 = another entry of the archive "
        "within 25 arcsec. Use it to remove the other rows")
    add_magnitude("mag", magnitudes[chosen], errors[chosen],
                  "in the aperture the archive chose for the star, see the column aperture",
                  "the first MAG column of the archive")
    add("aperture", np.asarray(rows["aperture"], dtype=np.int16), "instr.setup",
        "Number of the aperture used in mag and mag_err, 0 to 4; the archive chooses it by the "
        "brightness of the star")
    add("designation", np.asarray(rows["designation"]).astype(str), "meta.id;src",
        "Name of the star in the archive, made of its position: hhmmss+ddmm.m")
    add("field", np.asarray(rows["field"]).astype(str), "meta.id;obs.field",
        "Observed field. The same star can have an offset of 0.1 to 0.2 mag between fields")
    add("grade", np.asarray(rows["GRADE"]).astype(str), "meta.code.qual",
        "Quality of the frame: A best data; B mean data; C like A and B, with a missing "
        "measurement; D worst data, probably useless")
    for number in _APERTURES:
        add_magnitude(f"mag_{number}", magnitudes[number], errors[number],
                      f"in a circular aperture {number + 2} pixels wide", f"archive column MAG_{number}")
    add("frame", np.asarray(rows["FRAME"], dtype=np.int64), "meta.id;obs.image",
        "Number of the frame (the exposure) in the archive")
    if "FLAG" in rows.colnames:
        add("flag", np.asarray(rows["FLAG"], dtype=np.int64), "meta.code",
            "Archive column FLAG. The archive does not explain it and gives it for few stars")
    return table, calibrations, measurements


def _rows_by_star(table: Table) -> str:
    """Says how many rows and magnitudes each designation has."""
    measured = ~np.ma.getmaskarray(table["mag"])
    names = np.asarray(table["designation"])
    rows, magnitudes = Counter(names.tolist()), Counter(names[measured].tolist())
    return "; ".join(
        f"{name}: {count} rows, {magnitudes[name]} with a value in mag"
        for name, count in rows.most_common()
    )


def issue_votable(rows: Table, *, designation: str) -> bytes:
    """Writes the light curve as a VOTable.

    Args:
        rows (astropy.table.Table): Rows from ``lightcurve.fetch_star``.
        designation (str): Archive name of the star that was asked for.

    Returns:
        bytes: VOTable document.
    """
    table, calibrations, measurements = build_table(rows, designation)
    contents = _rows_by_star(table)
    name = f"ASAS J{designation}"
    position = (
        ("ra", rows.meta["ra_deg"], "pos.eq.ra;meta.main", "Right ascension given by the archive."),
        ("dec", rows.meta["dec_deg"], "pos.eq.dec;meta.main", "Declination given by the archive."),
    )
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        table,
        f"{name} {config.FILTER_NAME}",
        refposition=config.ASAS_REFPOSITION,
        timescale=config.ASAS_TIMESCALE,
        timeorigin=0.0,
        binary=False,
        calibrations=calibrations,
        measurements=measurements,
        infos=[
            {"name": "data_warnings", "value": DATA_WARNINGS},
            {"name": "rows_by_star", "value": contents},
            {"name": "citation", "value": "1997AcA....47..467P", "content": "Pojmanski 1997"},
            {"name": "citation", "value": "2002AcA....52..397P", "content": "Pojmanski 2002"},
        ],
        table_params=[
            {"name": "object_name", "value": name, "ucd": "meta.id;meta.main",
             "description": "Name of the star that was asked for, in the ASAS archive."},
            *(
                {"name": key, "value": value, "datatype": "double", "unit": "deg", "ucd": ucd,
                 "description": text}
                for key, value, ucd, text in position
            ),
        ],
        table_description=(
            f"Light curve of {name} from ASAS-3, the third stage of the All Sky Automated Survey "
            "at Las Campanas Observatory, Chile, in the V band, 2000 to 2009. Source: the ASAS-3 "
            "Photometric V-band Catalogue, https://www.astrouw.edu.pl/asas/, described in "
            "Pojmanski 1997, AcA 47, 467 and 2002, AcA 52, 397. "
            "One row is the aperture photometry of one star on one 180 s exposure. The main "
            "columns are mag and mag_err, the aperture the archive chose; mag_0 to mag_4 are the "
            f"five apertures. All observed fields are together. The table contains {contents}. "
            f"{DATA_WARNINGS}"
        ),
    )
    logger.info("%s issued %s rows=%s", config.DISPLAY_NAME, designation, len(table))
    return buffer.getvalue()
