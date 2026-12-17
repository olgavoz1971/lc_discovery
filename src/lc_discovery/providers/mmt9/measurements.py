"""Reading of the two text tables of the archive: every measurement, and the good points."""

from __future__ import annotations

import re

import numpy as np
from astropy.table import Table

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.providers.mmt9 import config
from lc_discovery.providers.mmt9.client import download

# The columns of the page "text", in its order (2026-12-16).
COLUMNS = (
    "Date", "Time", "MJD", "Channel", "RA", "Dec", "Mag", "Magerr", "X", "Y", "FWHM", "Flags",
    "Cat", "ColorTerm", "Crowding", "FluxRadius", "Concentration", "CentroidOffset", "Std",
    "ZpStd", "Nstars", "FinalFrac", "MagCalib",
)  # fmt: skip
_TEXT = ("Date", "Time")
_WHOLE = ("Channel", "Flags", "Cat", "Nstars")
# First line of the page: "# MagCalib = Mag + (B-V)*ColorTerm with B-V = 0.2674"
_COLOUR = re.compile(r"^#\s*MagCalib = Mag \+ \(B-V\)\*ColorTerm with B-V = (\S+)\s*$", re.MULTILINE)


def read_text_table(text: str, *, url: str) -> Table:
    """Reads every measurement from the page ``text``.

    Args:
        text (str): Content of the page.
        url (str): Its address, for error messages.

    Returns:
        astropy.table.Table: All rows and columns of the archive; possibly empty. ``meta["b_v"]`` is
        the B-V that the archive used for ``MagCalib``.

    Raises:
        ProviderResponseFormatError: The page has an unexpected form.
    """
    try:
        lines = [line for line in text.splitlines() if line.strip()]
        if not any(tuple(line[1:].split()) == COLUMNS for line in lines if line.startswith("#")):
            raise ValueError("no line with the known column names")
        colour = _COLOUR.search(text)
        if colour is None:
            raise ValueError("no line with the B-V of MagCalib")
        rows = [line.split() for line in lines if not line.startswith("#")]
        if any(len(row) != len(COLUMNS) for row in rows):
            raise ValueError("a row with a wrong number of columns")
        values = list(zip(*rows, strict=True)) if rows else [()] * len(COLUMNS)
        table = Table(meta={"b_v": float(colour[1])})
        for name, column in zip(COLUMNS, values, strict=True):
            kind = str if name in _TEXT else np.int64 if name in _WHOLE else float
            table[name] = np.array(column, dtype=kind)
        if not np.isfinite([table["RA"], table["Dec"], table["MJD"]]).all():
            raise ValueError("a row without a position or a time")
    except ValueError as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the answer of the archive has an unexpected form ({exc}).",
            url=url,
            cause=exc,
        ) from exc
    return table


def fetch_measurements(ra_deg: float, dec_deg: float, radius_arcsec: float) -> Table:
    """Downloads every measurement in a cone.

    Args:
        ra_deg (float): Right ascension of the centre.
        dec_deg (float): Declination of the centre.
        radius_arcsec (float): Radius.

    Returns:
        astropy.table.Table: See ``read_text_table``.

    Raises:
        ValueError: The archive failed.
    """
    response = download("text", ra_deg, dec_deg, radius_arcsec)
    return read_text_table(response.text, url=response.url)


def read_good_points(text: str, *, url: str) -> set[tuple[float, float, float]]:
    """Reads the points that pass the quality cuts, from the page ``mjd``.

    Args:
        text (str): Content of the page.
        url (str): Its address, for error messages.

    Returns:
        set[tuple[float, float, float]]: Time, colour-corrected magnitude and error of each point.

    Raises:
        ProviderResponseFormatError: The page has an unexpected form.
    """
    try:
        lines = [line for line in text.splitlines() if line.strip()]
        if not lines or lines[0].lstrip("#").split()[:3] != ["MJD", "Mag", "Magerr"]:
            raise ValueError("no line with the known column names")
        points = set()
        for line in lines[1:]:
            mjd, mag, error = line.split()[:3]
            points.add((float(mjd), float(mag), float(error)))
    except ValueError as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the table of good points has an unexpected form ({exc}).",
            url=url,
            cause=exc,
        ) from exc
    return points


def fetch_light_curve(ra_deg: float, dec_deg: float, *, catalogued: bool) -> Table:
    """Downloads every measurement of one star and marks the good ones.

    The full table does not say which points pass the quality cuts of the archive. The second
    table has only those; its numbers are the same, so the rows are found again.

    Args:
        ra_deg (float): Right ascension of the star.
        dec_deg (float): Declination of the star.
        catalogued (bool): A star of the catalogue; False for the objects that are not in it.

    Returns:
        astropy.table.Table: Rows of the archive with one more column, ``good``.

    Raises:
        ValueError: The archive failed, or its two tables do not agree.
    """
    radius = config.STAR_RADIUS_ARCSEC if catalogued else config.UNCATALOGUED_RADIUS_ARCSEC
    table = fetch_measurements(ra_deg, dec_deg, radius)
    response = download("mjd", ra_deg, dec_deg, radius)
    good = read_good_points(response.text, url=response.url)
    keys = list(
        zip(*(np.asarray(table[name]).tolist() for name in ("MJD", "MagCalib", "Magerr")), strict=True)
    )
    if good - set(keys):
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the two tables of the archive do not agree. Please try again in "
            "some minutes.",
            url=response.url,
        )
    table["good"] = np.array([key in good for key in keys], dtype=bool)
    return table[(np.asarray(table["Cat"]) == 1) == catalogued]
