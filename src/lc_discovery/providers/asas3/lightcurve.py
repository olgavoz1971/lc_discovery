"""Download of one ASAS-3 light curve: the text file, read into one table.

A file is a list of entries. An entry is one star in one observed field, with its own
header; the archive puts every entry within 25 arcsec into the file. The values are kept
exactly as the archive gives them, also 29.999 (not measured) and 99.999. What they mean,
and how they are issued, is decided where the VOTable is written.
"""

from __future__ import annotations

import re
from typing import Any

from astropy.table import Table

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.providers.asas3 import config
from lc_discovery.providers.asas3.client import get

_LIGHTCURVE_PAGE = "asas_cgi_get_data"
_HEADER_LINE = re.compile(r"#(ndata|dataset|desig|cra|cdec)=\s*(.*)")
_DATASET = re.compile(r"\d+ ; \d+ (F\d{4}[+-]\d\d_\d{3})")
_APERTURES = range(5)
_MAG_COLUMNS = [f"MAG_{number}" for number in _APERTURES]
_MER_COLUMNS = [f"MER_{number}" for number in _APERTURES]
_GRADES = frozenset("ABCD")
# Some files have one more column, for example 000001-3000.4. The archive does not explain
# it; it was 0 in all rows seen (2026-12-16).
_FLAG = "FLAG"


def _chosen_aperture(titles: list[str]) -> int:
    """Returns the aperture of the first magnitude column, after checking all titles.

    The archive puts the aperture that suits the star first, so the order of the columns
    differs from entry to entry.

    Args:
        titles (list[str]): Column titles of an entry.

    Returns:
        int: Number of the aperture, 0 to 4.

    Raises:
        ValueError: The titles are not the known ones.
    """
    mags, mers = titles[1:6], titles[6:11]
    if (
        [titles[0], *titles[11:]]
        not in (["HJD", "GRADE", "FRAME"], ["HJD", "GRADE", "FRAME", _FLAG])
        or sorted(mags) != _MAG_COLUMNS
        or [title.replace("MER_", "MAG_") for title in mers] != mags
    ):
        raise ValueError(f"unknown columns {' '.join(titles)!r}")
    return int(mags[0].removeprefix("MAG_"))


def _read_row(line: str, titles: list[str]) -> dict[str, Any]:
    """Reads one data line with the titles of its entry."""
    cells = line.split()
    if len(cells) != len(titles):
        raise ValueError(f"{len(cells)} values for {len(titles)} columns in {line.strip()!r}")
    row: dict[str, Any] = dict(zip(titles, cells, strict=True))
    if row["GRADE"] not in _GRADES:
        raise ValueError(f"unknown grade {row['GRADE']!r}")
    for title in ("HJD", *_MAG_COLUMNS, *_MER_COLUMNS):
        row[title] = float(row[title])
    for title in titles[12:]:  # FRAME, and FLAG where it exists
        row[title] = int(row[title])
    return row


def _read_entries(text: str) -> tuple[list[dict[str, Any]], dict[tuple[str, str], list[Any]]]:
    """Reads all data rows and the position of every entry.

    Args:
        text (str): The file.

    Returns:
        tuple: The rows; and for each (designation, field) its position in degrees and its
        number of rows, ``[ra, dec, count]``.

    Raises:
        ValueError: The file has an unknown form or is not complete.
    """
    rows: list[dict[str, Any]] = []
    entries: dict[tuple[str, str], list[Any]] = {}
    declared = 0
    header: dict[str, str] = {}
    titles: list[str] = []
    for line in text.splitlines():
        match = _HEADER_LINE.match(line)
        if match:
            key, value = match.groups()
            if key == "ndata":  # of one field, which can have several entries
                declared += int(value)
            elif key == "dataset":
                field = _DATASET.fullmatch(value.strip())
                if not field:
                    raise ValueError(f"unknown dataset {value!r}")
                header, titles = {"field": field.group(1)}, []
            else:
                header[key] = value.split()[0]
        elif re.match(r"#\s+HJD\s", line):
            titles = line[1:].split()
            aperture = _chosen_aperture(titles)
            entry = entries.setdefault(
                (header["desig"], header["field"]),
                [15.0 * float(header["cra"]), float(header["cdec"]), 0],
            )
        elif line.strip() and not line.startswith("#"):
            if not titles:
                raise ValueError("a data row without column titles")
            row = _read_row(line, titles)
            row.update(aperture=aperture, field=header["field"], designation=header["desig"])
            rows.append(row)
            entry[2] += 1
    if len(rows) != declared:
        raise ValueError(f"{len(rows)} rows, {declared} declared")
    return rows, entries


def read_text(text: str, *, designation: str, url: str) -> Table:
    """Reads a light curve file of the archive.

    Args:
        text (str): The file.
        designation (str): Archive name of the star that was asked for.
        url (str): Address of the file, for error messages.

    Returns:
        astropy.table.Table: Every row of the file, in the file's order: ``HJD`` (minus
        2450000), ``MAG_0`` to ``MAG_4``, ``MER_0`` to ``MER_4``, ``GRADE``, ``FRAME``,
        ``FLAG`` if the file has it, and from the header of the entry ``aperture`` (the one the archive chose), ``field`` and
        ``designation``. ``meta`` holds ``ra_deg`` and ``dec_deg`` of the star that was asked
        for, from its entry with the most rows.

    Raises:
        ProviderResponseFormatError: The file has an unexpected form, is not complete, or
            does not contain the star. For a name it cannot read, the archive sends the
            data of RA 0, Dec 0.
    """
    try:
        rows, entries = _read_entries(text)
        if len({_FLAG in row for row in rows}) > 1:
            raise ValueError("only some entries have a FLAG")
        own = [entry for (name, _field), entry in entries.items() if name == designation]
        if not own:
            raise ValueError("the star is not in it")
    except (KeyError, IndexError, ValueError) as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the light curve file of {designation} has an unexpected "
            f"form ({type(exc).__name__}: {exc}).",
            url=url,
            cause=exc,
        ) from exc
    flag = [_FLAG] if any(_FLAG in row for row in rows) else []
    names = ["HJD", *_MAG_COLUMNS, *_MER_COLUMNS, "GRADE", "FRAME", *flag]
    names += ["aperture", "field", "designation"]
    table = Table(rows=[[row[name] for name in names] for row in rows], names=names)
    table.meta["ra_deg"], table.meta["dec_deg"], _count = max(own, key=lambda entry: entry[2])
    return table


def fetch_star(designation: str) -> Table:
    """Downloads the light curve of a star, with all entries within 25 arcsec.

    Args:
        designation (str): Archive name from the search, for example ``013725-4540.7``.

    Returns:
        astropy.table.Table: See ``read_text``.

    Raises:
        ProviderUnavailableError: The archive failed or broke off the file.
        ProviderResponseFormatError: The file has an unexpected form.
    """
    # The archive's own form sends a POST request; its answer ends without the closing
    # chunk, which requests refuses. GET gives the same bytes and ends correctly.
    response = get(_LIGHTCURVE_PAGE, f"{designation},{config.ASAS_SOURCE}")
    return read_text(response.text, designation=designation, url=response.url)
