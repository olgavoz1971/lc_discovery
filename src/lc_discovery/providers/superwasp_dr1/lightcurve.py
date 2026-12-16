"""Download of one SuperWASP light curve: the FITS file, read and split into series.

The values are kept exactly as the archive gives them. What they mean, and which of them
can be issued, is decided where the VOTable is written.
"""

from __future__ import annotations

import io
import warnings

import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.units import UnitsWarning

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.providers.superwasp_dr1 import config
from lc_discovery.providers.superwasp_dr1.client import get

_FLUX_COLUMNS = ("FLUX2", "FLUX2_ERR", "TAMFLUX2", "TAMFLUX2_ERR")
_COLUMNS = ("TMID", *_FLUX_COLUMNS, "IMAGEID", "CCDX", "CCDY", "FLAG")
_FLUX_UNIT = "micro Vega"


def _image_ids(column) -> np.ndarray:
    """Returns the image ids as text, checked to have the known form.

    An id is 18 digits: the camera (3), the UTC start of the exposure as
    YYYYMMDDhhmmss (14), and one more digit.

    Args:
        column: ``IMAGEID`` of the FITS table.

    Returns:
        numpy.ndarray: The ids.

    Raises:
        ValueError: An id has another form.
    """
    ids = np.char.strip(np.asarray(column).astype(str))
    bad = [text for text in ids if len(text) != 18 or not text.isdigit()]
    if bad:
        raise ValueError(f"unknown IMAGEID {bad[0]!r}")
    return ids


def read_fits(raw_bytes: bytes, *, name: str, url: str) -> Table:
    """Reads a light curve file of the archive.

    Args:
        raw_bytes (bytes): The FITS file.
        name (str): Archive name of the object that was asked for.
        url (str): Address of the file, for error messages.

    Returns:
        astropy.table.Table: Every row and column of the file, unchanged, plus ``camera``
        (text) and ``year`` (of the exposure start, UTC), both taken from ``IMAGEID``.
        ``meta`` holds the position, ``ra_deg`` and ``dec_deg``.

    Raises:
        ProviderResponseFormatError: The file is not readable, belongs to another object,
            is not complete, or has an unexpected layout.
    """
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UnitsWarning)  # "micro Vega" is not an astropy unit
            with fits.open(io.BytesIO(raw_bytes)) as hdus:
                header, data = hdus[0].header, hdus["PHOTOMETRY"]
                found = str(header["OBJNAME"]).strip()
                if found != name:
                    raise ValueError(f"it holds {found!r}")
                if float(header["JD_REF"]) != config.TMID_JD_REF:
                    raise ValueError(f"JD_REF is {header['JD_REF']}")
                if len(data.data) != int(header["NPTS"]):
                    raise ValueError(f"{len(data.data)} rows, {header['NPTS']} declared")
                for column in _FLUX_COLUMNS:
                    unit = data.columns[column].unit
                    if unit != _FLUX_UNIT:
                        raise ValueError(f"the unit of {column} is {unit!r}")
                table = Table()
                table.meta["ra_deg"] = float(header["RA_OBJ"])
                table.meta["dec_deg"] = float(header["DEC_OBJ"])
                for column in _COLUMNS:
                    values = np.asarray(data.data[column])
                    if column == "IMAGEID":
                        values = _image_ids(values)
                    else:  # FITS is big-endian
                        values = values.astype(values.dtype.newbyteorder("="))
                    table[column] = values
    except Exception as exc:  # astropy raises many unrelated types for a broken file
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the light curve file of {name} has an unexpected form "
            f"({type(exc).__name__}: {exc}).",
            url=url,
            cause=exc,
        ) from exc
    ids = table["IMAGEID"].tolist()
    table["camera"] = np.array([text[:3] for text in ids], dtype="U3")
    table["year"] = np.array([int(text[3:7]) for text in ids], dtype=int)
    return table


def select_series(table: Table, series: config.WaspSeries, *, name: str) -> Table:
    """Returns the rows of one series.

    Args:
        table (astropy.table.Table): Table from ``read_fits``.
        series (config.WaspSeries): ``config.UNFILTERED`` (2004) or ``config.FILTERED``
            (2006 and later).
        name (str): Archive name of the object, for error messages.

    Returns:
        astropy.table.Table: At least one row.

    Raises:
        ValueError: The file has points whose filter is not known (2005), or none in
            this series.
    """
    year = np.asarray(table["year"])
    unknown = int(np.count_nonzero((year < 2004) | (year == 2005)))
    if unknown:
        raise ValueError(
            f"{config.DISPLAY_NAME}: {name} has {unknown} points taken before 2004 or in 2005. "
            "The survey paper does not say which filter was used then, so this light curve "
            "cannot be issued."
        )
    rows = table[year == 2004] if series.code == config.UNFILTERED.code else table[year >= 2006]
    if not len(rows):
        raise ValueError(
            f"{config.DISPLAY_NAME}: {name} has no points in the series "
            f"'{series.filter_name}'. All its {len(table)} points are in the other series."
        )
    return rows


def fetch_series(name: str, series: config.WaspSeries) -> Table:
    """Downloads an object and returns one of its series.

    Args:
        name (str): Archive name, for example ``1SWASP J013725.03-454040.3``.
        series (config.WaspSeries): ``config.UNFILTERED`` or ``config.FILTERED``.

    Returns:
        astropy.table.Table: The rows, with the archive's values.

    Raises:
        ProviderUnavailableError: The archive failed. It also answers HTTP 500 for a name
            it does not know.
        ProviderResponseFormatError: The file has an unexpected form.
        ValueError: The series has no points, or the filter of some points is not known.
    """
    response = get("download", {"object": name})
    table = read_fits(response.content, name=name, url=response.url)
    return select_series(table, series, name=name)
