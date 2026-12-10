"""Reads the ``@@@``-delimited answer of the VSX ``api.delim`` view.

The answer is a header line with the 27 names of ``config.EXPECTED_COLUMNS`` and one line per
observation. A heavily observed star gives hundreds of MB, so the summary streams over the
lines and keeps only counts, and the band selection splits only the lines of that band.
"""

from __future__ import annotations

from dataclasses import dataclass

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.providers.aavso_aid import config

_BAND_INDEX = config.EXPECTED_COLUMNS.index("band")
_JD_INDEX = config.EXPECTED_COLUMNS.index("JD")
_FAINTER_INDEX = config.EXPECTED_COLUMNS.index("fainterThan")


@dataclass
class BandSummary:
    """What one band of one star holds.

    Attributes:
        band: AAVSO band short name.
        n_points: Number of observations, upper limits included.
        n_upper_limits: Observations with ``fainterThan`` = 1.
        jd_min: First Julian Date, as submitted.
        jd_max: Last Julian Date, as submitted.
    """

    band: str
    n_points: int = 0
    n_upper_limits: int = 0
    jd_min: float | None = None
    jd_max: float | None = None


def _format_error(message: str, url: str) -> ProviderResponseFormatError:
    """Builds the error raised when the answer is not in the expected format.

    Args:
        message (str): What is wrong.
        url (str): Request URL, for the error.

    Returns:
        ProviderResponseFormatError: The error.
    """
    return ProviderResponseFormatError(f"{config.DISPLAY_NAME}: {message}", url=url)


def _lines(text: str) -> list[str]:
    """Splits the answer into non-empty lines.

    Args:
        text (str): Answer text.

    Returns:
        list[str]: Lines without line ends; empty lines are left out.
    """
    return [line for line in text.splitlines() if line.strip()]


def check_header(lines: list[str], *, url: str) -> None:
    """Checks that the first line is the expected 27-name header.

    Args:
        lines (list[str]): Answer lines.
        url (str): Request URL, for the error.

    Raises:
        ProviderResponseFormatError: When the answer is empty or the header differs.
    """
    if not lines:
        raise _format_error("the observation answer is empty (no header line).", url)
    header = tuple(lines[0].split(config.DELIMITER))
    if header != config.EXPECTED_COLUMNS:
        raise _format_error(
            f"unexpected observation header {lines[0][:200]!r}; the AAVSO format may have changed.",
            url,
        )


def _fields(line: str, number: int, *, url: str) -> list[str]:
    """Splits one observation line and checks its field count.

    Args:
        line (str): One observation line.
        number (int): Line number (1 = header), for the error.
        url (str): Request URL, for the error.

    Returns:
        list[str]: The 27 field texts.

    Raises:
        ProviderResponseFormatError: When the line does not have 27 fields.
    """
    fields = line.split(config.DELIMITER)
    if len(fields) != len(config.EXPECTED_COLUMNS):
        raise _format_error(
            f"observation line {number} has {len(fields)} fields, expected "
            f"{len(config.EXPECTED_COLUMNS)}.",
            url,
        )
    return fields


def summarise_bands(text: str, *, url: str) -> list[BandSummary]:
    """Counts the observations of each band.

    Args:
        text (str): ``api.delim`` answer.
        url (str): Request URL, for errors.

    Returns:
        list[BandSummary]: One entry per band, in order of first appearance.

    Raises:
        ProviderResponseFormatError: When the header or a line is malformed, or a JD is not a number.
    """
    lines = _lines(text)
    check_header(lines, url=url)
    summaries: dict[str, BandSummary] = {}
    for number, line in enumerate(lines[1:], start=2):
        fields = _fields(line, number, url=url)
        band = fields[_BAND_INDEX].strip()
        try:
            jd = float(fields[_JD_INDEX])
        except ValueError:
            raise _format_error(f"observation line {number} has JD {fields[_JD_INDEX]!r}.", url) from None
        item = summaries.setdefault(band, BandSummary(band=band))
        item.n_points += 1
        if fields[_FAINTER_INDEX].strip() == "1":
            item.n_upper_limits += 1
        item.jd_min = jd if item.jd_min is None else min(item.jd_min, jd)
        item.jd_max = jd if item.jd_max is None else max(item.jd_max, jd)
    return list(summaries.values())


def band_rows(text: str, band: str, *, url: str) -> list[list[str]]:
    """Returns the observation lines of one band, split into fields.

    Args:
        text (str): ``api.delim`` answer.
        band (str): AAVSO band short name.
        url (str): Request URL, for errors.

    Returns:
        list[list[str]]: One list of 27 field texts per observation of the band, in the order
        of the answer.

    Raises:
        ProviderResponseFormatError: When the header or a selected line is malformed.
    """
    lines = _lines(text)
    check_header(lines, url=url)
    rows = []
    for number, line in enumerate(lines[1:], start=2):
        head = line.split(config.DELIMITER, _BAND_INDEX + 1)
        if len(head) <= _BAND_INDEX or head[_BAND_INDEX].strip() != band:
            continue
        rows.append(_fields(line, number, url=url))
    return rows
