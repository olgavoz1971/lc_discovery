"""Reads the text table of ATLAS and computes our quality flag."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
from astropy.table import Table

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.forced_photometry.atlas import config

TEXT_COLUMNS = ("F", "Obs")
NUMBER_COLUMNS = (
    "MJD", "m", "dm", "uJy", "duJy", "err", "chi/N", "RA", "Dec", "x", "y",
    "maj", "min", "phi", "apfit", "mag5sig", "Sky",
)

# quality_flag is a decision of lc_discovery, not a product of ATLAS. Values 1 to 32 are the
# parts of the cleaning recipe in the FAQ of ATLAS; 64 is the limit that the program lcserver
# uses (https://github.com/karpov-sv/lcserver, lcserver/processing/atlas.py).
# (value, rule in the issued column names, the same rule on the columns of ATLAS)
CHECKS: tuple[tuple[int, str, Callable[[Table], np.ndarray]], ...] = (
    (1, "flux_err < 10000", lambda t: t["duJy"] < 10000),
    (2, "err_code == 0", lambda t: t["err"] == 0),
    (4, "x > 100 && x < 10460 && y > 100 && y < 10460",
     lambda t: (t["x"] > 100) & (t["x"] < 10460) & (t["y"] > 100) & (t["y"] < 10460)),
    (8, "maj > 1.6 && maj < 5 && min > 1.6 && min < 5",
     lambda t: (t["maj"] > 1.6) & (t["maj"] < 5) & (t["min"] > 1.6) & (t["min"] < 5)),
    (16, "apfit > -1 && apfit < -0.1", lambda t: (t["apfit"] > -1) & (t["apfit"] < -0.1)),
    (32, "mag5sig > 17 && sky > 17", lambda t: (t["mag5sig"] > 17) & (t["Sky"] > 17)),
    (64, "chi_n < 100", lambda t: t["chi/N"] < 100),
)


def parse_result(text: str, url: str) -> Table:
    """Reads the table of one task.

    Args:
        text (str): Text of the server: a header that starts with ``###`` and rows with
            columns separated by spaces.
        url (str): Where it comes from, for an error.

    Returns:
        astropy.table.Table: All rows with the column names of ATLAS. Numbers are double;
        ``nan`` of the server stays NaN.

    Raises:
        ProviderResponseFormatError: When a column is missing or a row cannot be read. No
            row is skipped.
    """
    lines = [line for line in text.splitlines() if line.strip()]
    names = lines[0].lstrip("#").split() if lines else []
    missing = [name for name in (*NUMBER_COLUMNS, *TEXT_COLUMNS) if name not in names]
    if missing:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the result has no column(s) {', '.join(missing)}.", url=url
        )
    rows = [line.split() for line in lines[1:]]
    for number, row in enumerate(rows, start=2):
        if len(row) != len(names):
            raise ProviderResponseFormatError(
                f"{config.DISPLAY_NAME}: line {number} of the result has {len(row)} values "
                f"instead of {len(names)}.",
                url=url,
            )
    table = Table()
    for name in (*NUMBER_COLUMNS, *TEXT_COLUMNS):
        values = [row[names.index(name)] for row in rows]
        try:
            table[name] = np.array(values, dtype=str if name in TEXT_COLUMNS else float)
        except ValueError as exc:
            raise ProviderResponseFormatError(
                f"{config.DISPLAY_NAME}: the column {name} of the result has a value that is "
                "not a number.",
                url=url,
                cause=exc,
            ) from exc
    return table


def quality_flag(table: Table) -> np.ndarray:
    """Computes the flag: 0, or the sum of the values of the failed checks.

    Args:
        table (astropy.table.Table): Table from ``parse_result``.

    Returns:
        numpy.ndarray: One 16-bit integer per row. A missing number fails its check.
    """
    flag = np.zeros(len(table), dtype="int16")
    for value, _, check in CHECKS:
        flag[~np.asarray(check(table), dtype=bool)] += value
    return flag
