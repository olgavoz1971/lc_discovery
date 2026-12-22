"""Catalogue rows and VOTable of the NGTS plugin.

Some light curves of the release have the name of another star (found on 2026-12-16, see
docs/providers/ngts_dr2.md, section 4). Every light curve is compared with the star list, and the
file says whether the two agree. Nothing is corrected or held back.
"""

from __future__ import annotations

import io
import logging
from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.table import Column, MaskedColumn, Table
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.ngts_dr2 import config
from lc_discovery.providers.ngts_dr2.archive import NgtsStar

logger = logging.getLogger(__name__)

_APERTURE_NOTE = "The aperture has a radius of 15 arcsec, so close neighbours add their light."
_AFFECTED_NOTE = (
    "WARNING: this star is in the field {field}, where light curves have the names of other stars. "
    "The light curve can be wrong. It is checked when it is downloaded (INFO assignment_check in the "
    "file). "
)


DATA_WARNINGS = (
    "Please check the data before use. "
    "(1) Star: in 28 of the 72 NGTS fields some light curves do not fit the star list of the same "
    "release and probably belong to another star (test of a few stars in each field by "
    "lc_discovery, 2026-12-16). These are the fields where the star list has fewer stars than "
    f"Table 2 of the release description ({config.RELEASE_URL}). In one field an original file was "
    "checked: its light curves have the names of other stars, and ESO's TAP service repeats them. "
    "Read the INFO assignment_check of this file. "
    "(2) Flux: only relative photometry. ESO gives no zero point, so the flux has no magnitude. "
    '(3) "Erroneous flux measurements produced by the pipeline were either set to \'not a '
    f"number' (NaN) or to zero\" ({config.RELEASE_URL}, section 3.4). NaN is an empty cell here; "
    "zeros are unchanged. "
    "(4) flag is not 0 for suspicious points, see its description. "
    "(5) The aperture has a radius of 15 arcsec, so close neighbours add their light."
)


def _row_note(star: NgtsStar) -> str:
    """Writes the note of a search row, with a warning in the affected fields."""
    field = config.AFFECTED_FIELDS.get(star.n_points)
    return ("" if field is None else _AFFECTED_NOTE.format(field=field)) + _APERTURE_NOTE


def catalog_from_stars(stars: list[tuple[NgtsStar, float]]) -> Table:
    """Turns the found stars into catalogue rows.

    Args:
        stars (list[tuple[NgtsStar, float]]): Stars with distances in arcseconds.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty).
    """
    if not stars:
        return empty_catalog_table()
    rows = [
        {
            "distance_arcsec": distance,
            "ra_deg": star.ra_deg,
            "dec_deg": star.dec_deg,
            "object_name": star.source_id,
            "filter_name": config.FILTER_NAME,
            "filter_identifier": config.FILTER_IDENTIFIER,
            "lc_key": encode_lc_key(config.PROVIDER_ID, {"source_id": star.source_id}),
            "n_points": star.n_points,
            "survey": config.SURVEY,
            "provider_note": _row_note(star),
            **({} if star.mag is None else {"mag": star.mag}),
        }
        for star, distance in stars
    ]
    return validate_catalog_table(Table(rows))


@dataclass(frozen=True)
class CurveSummary:
    """Numbers of a light curve that the star list has too.

    Attributes:
        flag_counts (tuple[int, ...]): Points with each bit of ``config.COUNTED_FLAG_BITS``.
        flux (float or None): Median flux of the good points; None when there are fewer than
            ``config.MIN_GOOD_POINTS``.
    """

    flag_counts: tuple[int, ...]
    flux: float | None

    def flux_fits(self, star: NgtsStar) -> bool | None:
        """Compares the flux with the mean flux of a star.

        Args:
            star (NgtsStar): Row of the star list.

        Returns:
            bool or None: Whether they agree; None when they cannot be compared.
        """
        if self.flux is None or star.flux_mean is None or star.flux_mean <= 0:
            return None
        return abs(self.flux / star.flux_mean - 1) <= config.FLUX_TOLERANCE


def summarise(rows: Table) -> CurveSummary:
    """Counts the flags of a light curve and finds its median flux.

    Args:
        rows (astropy.table.Table): Light curve from ``archive.fetch_star``.

    Returns:
        CurveSummary: The numbers.
    """
    flag = np.ma.filled(np.ma.asarray(rows["flag"]), 0).astype(np.int64)
    flux = np.ma.filled(np.ma.asarray(rows["sysflux"], dtype=float), np.nan)
    good = flux[(flag == 0) & (flux != 0) & np.isfinite(flux)]
    return CurveSummary(
        tuple(int(np.count_nonzero(flag >> bit & 1)) for bit in config.COUNTED_FLAG_BITS),
        float(np.median(good)) if len(good) >= config.MIN_GOOD_POINTS else None,
    )


def _suggestion(curve: CurveSummary, same_counts: list[NgtsStar] | None) -> str:
    """Says which star of the field fits a wrong light curve."""
    if same_counts is None:
        return "The star that fits could not be searched for, because the query failed."
    if not same_counts:
        return "No star of the field in the star list has these numbers of flagged points."
    fitting = [star for star in same_counts if curve.flux_fits(star)]
    found = f"{len(same_counts)} star(s) of the field have these numbers of flagged points"
    if len(fitting) != 1:
        return f"{found}, and the flux fits {len(fitting)} of them, so no star is suggested."
    star = fitting[0]
    return (
        f"SUGGESTION: it fits {star.source_id} (RA {star.ra_deg:.5f}, Dec {star.dec_deg:.5f}, mean "
        f"flux {star.flux_mean:.1f} adu/s). {found}, and the flux fits only this one. This is a "
        "suggestion of lc_discovery, not of ESO; the name and the position in this file are unchanged."
    )


def assignment_check(
    star: NgtsStar, curve: CurveSummary, same_counts: list[NgtsStar] | None = None
) -> tuple[bool, str]:
    """Compares a light curve with the row of its star in ESO's star list.

    Both tables count the same flags, so other numbers mean a light curve of another star. The
    flux is the second check: few flagged points can be equal by chance.

    Args:
        star (NgtsStar): Row of the star list.
        curve (CurveSummary): Numbers of the light curve.
        same_counts (list[NgtsStar], optional): Stars with the flag counts of the light curve;
            None when they are not known. Used only when the light curve is wrong.

    Returns:
        tuple[bool, str]: Whether they agree, and a text for the file.
    """
    found = "too few good points" if curve.flux is None else f"{curve.flux:.1f} adu/s (median)"
    listed = "none" if star.flux_mean is None else f"{star.flux_mean:.1f} adu/s (mean)"
    numbers = (
        f"Points with flag bits {', '.join(map(str, config.COUNTED_FLAG_BITS))}: "
        f"{curve.flag_counts} in the light curve, {star.flag_counts} in the star list. Flux: {found} "
        f"in the light curve, {listed} in the star list."
    )
    if curve.flag_counts != star.flag_counts:
        return False, (
            f"WARNING: WRONG LIGHT CURVE. ESO gives it under the name {star.source_id}, but it is "
            f"not the light curve of this star in the star list of the same release. {numbers} "
            f"{_suggestion(curve, same_counts)}"
        )
    if curve.flux_fits(star) is False:
        return False, (
            f"WARNING: this can be a wrong light curve. The flags fit {star.source_id} in the star "
            f"list of the same release, but the flux differs by more than {config.FLUX_TOLERANCE:.0%}. "
            f"{numbers}"
        )
    return True, f"OK: the light curve fits the star list of the same release. {numbers}"


# The measure group (proposal 3.2): time, flux, its error and the ESO quality flag.
_MEASUREMENT = Measurement(
    {"hjd": "time.epoch", "flux": "phot.flux", "flux_err": "stat.error;phot.flux",
     "flag": "meta.code.qual"}
)


def _calibration() -> PhotDM:
    """Builds the photometry description of the flux: a filter and no zero point."""
    return PhotDM(
        photcal=PhotCal(
            description=(
                "Calibration of flux. There is no zero point on purpose: \"The NGTS "
                "pipeline performs only relative photometry as an absolute photometric calibration "
                f"is not necessary for the primary science goal of the survey\" ({config.RELEASE_URL}, "
                "section 5). The filter is Paranal/NGTS.NGTS of the SVO Filter Profile Service, 520 "
                "to 890 nm."
            )
        ),
        photometry_filter=PhotometryFilter(
            filter_id=config.FILTER_IDENTIFIER,
            name=config.FILTER_NAME,
            spectral_location=config.FILTER_EFFECTIVE_WAVELENGTH_M,
            spectral_location_unit="m",
        ),
    )


def _magnitude_param(star: NgtsStar) -> list[dict]:
    """Writes the catalogue magnitude of the star as a table parameter, if there is one."""
    if star.mag is None:
        return []
    return [
        {"name": "ngts_mag", "value": star.mag, "datatype": "double", "unit": "mag",
         "ucd": "phot.mag;em.opt.I;stat.mean",  # as in ESO's star list
         "description": "Magnitude of the star object_name in ESO's star list (NGTS_MAG: \"NGTS "
                        "magnitude derived from cross-match with APASS I band\"). It is not "
                        "calculated from this light curve and is not a zero point of flux."}
    ]


def issue_votable(star: NgtsStar, rows: Table, agrees: bool, check: str) -> bytes:
    """Writes the light curve as a VOTable.

    Args:
        star (NgtsStar): Row of the star list.
        rows (astropy.table.Table): Light curve from ``archive.fetch_star``.
        agrees (bool): Whether the light curve fits the star list.
        check (str): Text of ``assignment_check``.

    Returns:
        bytes: VOTable document.
    """
    if not agrees:
        logger.warning("%s %s", config.DISPLAY_NAME, check)
    table = Table()

    def add(name, values, ucd, description, unit=None):
        kind = MaskedColumn if np.ma.isMaskedArray(values) else Column
        table[name] = kind(values, unit=unit, description=description, meta={"ucd": ucd})

    add("hjd", np.asarray(rows["hjd"], dtype=float), "time.epoch",
        "Heliocentric Julian Date in UTC, calculated by NGTS for each star, in whole seconds. It "
        "is the middle of the 10 s exposure: found by lc_discovery from the file headers of six "
        "fields, ESO does not state it", unit="d")
    for name, source, ucd, text in (
        ("flux", "sysflux", "phot.flux;em.opt",
         "Flux (ESO column SYSFLUX) after the removal of common trends with the SYSREM "
         "algorithm. Relative photometry. 0 can mean a wrong measurement"),
        ("flux_err", "flux_err", "stat.error;phot.flux;em.opt",
         "Error of flux (ESO column FLUX_ERR), with the extra noise of the image added by SYSREM"),
    ):
        values = np.ma.masked_invalid(np.ma.asarray(rows[source], dtype=np.float32))
        add(name, np.ma.array(values.filled(np.nan), mask=np.ma.getmaskarray(values)), ucd, text,
            unit=u.adu / u.s)
    add("flag", np.ma.filled(np.ma.asarray(rows["flag"]), 0).astype(np.int32), "meta.code.qual",
        "Sum of: 1 = saturation; 2 = cosmic ray (not used); 4 = laser, aircraft or similar crosses "
        "the aperture; 8 = outlier of more than 7 sigma; 16 = spike of a bright star. 0 = no "
        f"problem known ({config.RELEASE_URL}, Table 3)")

    calibration = _calibration()
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        table,
        f"{star.source_id} {config.FILTER_NAME}",
        refposition=config.REFPOSITION,
        timescale=config.TIMESCALE,
        timeorigin=0.0,
        binary=True,  # up to 250 000 rows
        calibrations={"flux": [calibration]},
        measurements=[_MEASUREMENT],
        infos=[
            {"name": "assignment_check", "value": check},
            {"name": "data_warnings", "value": DATA_WARNINGS},
            {"name": "citation", "value": "2018MNRAS.475.4476W", "content": "Wheatley et al. 2018"},
            {"name": "acknowledgement", "value": config.ACKNOWLEDGEMENT},
        ],
        table_params=[
            {"name": "object_name", "value": star.source_id, "ucd": "meta.id;meta.main",
             "description": "Name of the star in NGTS DR2."},
            {"name": "ra", "value": star.ra_deg, "datatype": "double", "unit": "deg",
             "ucd": "pos.eq.ra;meta.main", "description": "Right ascension in ESO's star list."},
            {"name": "dec", "value": star.dec_deg, "datatype": "double", "unit": "deg",
             "ucd": "pos.eq.dec;meta.main", "description": "Declination in ESO's star list."},
            *_magnitude_param(star),
        ],
        table_description=(
            f"{'' if agrees else check + ' '}"
            f"Light curve of {star.source_id} from NGTS (Next Generation Transit Survey), twelve "
            "20 cm telescopes at Paranal, Chile, that look for transiting planets; data release 2, "
            f"2015 to 2018. Source: ESO, table {config.LIGHTCURVE_TABLE} at {config.TAP_URL}, "
            f"described at {config.RELEASE_URL} and in Wheatley et al. 2018, MNRAS 475, 4476. "
            "One row is the aperture photometry of one 10 s exposure, every 13 s. The main column is "
            f"flux. {check if agrees else ''} {DATA_WARNINGS}"
        ),
    )
    logger.info("%s issued %s rows=%s agrees=%s", config.DISPLAY_NAME, star.source_id, len(table), agrees)
    return buffer.getvalue()
