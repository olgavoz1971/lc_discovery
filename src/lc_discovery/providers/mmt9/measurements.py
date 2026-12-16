"""Reading of the full text table of the archive."""

from __future__ import annotations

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


def read_text_table(text: str, *, url: str) -> Table:
    """Reads every measurement from the page ``text``.

    Args:
        text (str): Content of the page.
        url (str): Its address, for error messages.

    Returns:
        astropy.table.Table: All rows and columns of the archive; possibly empty.

    Raises:
        ProviderResponseFormatError: The page has an unexpected form.
    """
    try:
        lines = [line for line in text.splitlines() if line.strip()]
        if not any(tuple(line[1:].split()) == COLUMNS for line in lines if line.startswith("#")):
            raise ValueError("no line with the known column names")
        rows = [line.split() for line in lines if not line.startswith("#")]
        if any(len(row) != len(COLUMNS) for row in rows):
            raise ValueError("a row with a wrong number of columns")
        values = list(zip(*rows, strict=True)) if rows else [()] * len(COLUMNS)
        table = Table()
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
