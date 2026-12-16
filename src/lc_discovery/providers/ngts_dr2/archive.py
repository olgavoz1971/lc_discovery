"""Queries to the two NGTS tables of the ESO catalogue TAP service."""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.providers.ngts_dr2 import config
from lc_discovery.tap.client import run_tap_sync_query
from lc_discovery.tap.dialect import TapQueryDialect

_SOURCE_ID = re.compile(r"NGTSJ\d{6}\.\d[+-]\d{6}")
_COUNT_COLUMNS = tuple(f"flag_cnt_{bit}" for bit in config.COUNTED_FLAG_BITS)
_SOURCE_COLUMNS = (
    "source_id", "ra_ngts", "dec_ngts", "ngts_mag", "flux_mean", "npts_total", *_COUNT_COLUMNS
)
_LIGHTCURVE_COLUMNS = ("hjd", "sysflux", "flux_err", "flag")


@dataclass(frozen=True)
class NgtsStar:
    """One star of the NGTS source catalogue.

    Attributes:
        source_id (str): NGTS name, for example ``NGTSJ053202.8-361347``.
        ra_deg (float): Right ascension.
        dec_deg (float): Declination.
        mag (float or None): Catalogue magnitude.
        flux_mean (float or None): Mean flux of its light curve, in adu/s.
        n_points (int): Number of rows of its light curve.
        flag_counts (tuple[int, ...]): Number of points with each bit of
            ``config.COUNTED_FLAG_BITS``.
    """

    source_id: str
    ra_deg: float
    dec_deg: float
    mag: float | None
    flux_mean: float | None
    n_points: int
    flag_counts: tuple[int, ...]


def check_source_id(source_id: str) -> str:
    """Returns the name if it is an NGTS source name.

    Args:
        source_id (str): Text to check; it goes into a query.

    Returns:
        str: The same text.

    Raises:
        ValueError: The text has another form.
    """
    if not _SOURCE_ID.fullmatch(source_id):
        raise ValueError(f"{config.DISPLAY_NAME}: not an NGTS source name: {source_id!r}.")
    return source_id


def _query(adql: str, columns: tuple[str, ...]) -> Table:
    """Runs a query and checks the columns of the answer."""
    table = run_tap_sync_query(
        config.TAP_URL, adql, dialect=TapQueryDialect.ADQL_2_0, maxrec=config.MAX_ROWS
    )
    if tuple(name.lower() for name in table.colnames) != columns:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: unexpected columns {table.colnames}.", url=config.TAP_URL
        )
    table.rename_columns(table.colnames, list(columns))
    return table


def _stars(table: Table) -> list[NgtsStar]:
    """Turns rows of the source catalogue into stars."""

    def number(value) -> float | None:
        return None if np.ma.is_masked(value) or not np.isfinite(value) else float(value)

    return [
        NgtsStar(
            source_id=str(row["source_id"]).strip(),
            ra_deg=float(row["ra_ngts"]),
            dec_deg=float(row["dec_ngts"]),
            mag=number(row["ngts_mag"]),
            flux_mean=number(row["flux_mean"]),
            n_points=int(row["npts_total"]),
            flag_counts=tuple(int(row[name]) for name in _COUNT_COLUMNS),
        )
        for row in table
    ]


def search_position(
    ra_deg: float, dec_deg: float, radius_arcsec: float
) -> list[tuple[NgtsStar, float]]:
    """Finds the stars in a cone.

    Args:
        ra_deg (float): Centre right ascension.
        dec_deg (float): Centre declination.
        radius_arcsec (float): Radius.

    Returns:
        list[tuple[NgtsStar, float]]: Stars with their distance in arcseconds, nearest first.
    """
    # The service accepts only plain numbers in the circle.
    circle = f"CIRCLE('', {ra_deg % 360.0:.8f}, {dec_deg:.8f}, {radius_arcsec / 3600.0:.8f})"
    table = _query(
        f"SELECT {', '.join(_SOURCE_COLUMNS)} FROM {config.SOURCE_TABLE} "
        f"WHERE CONTAINS(POINT('', ra_ngts, dec_ngts), {circle}) = 1",
        _SOURCE_COLUMNS,
    )
    stars = _stars(table)
    if not stars:
        return []
    positions = SkyCoord([star.ra_deg for star in stars], [star.dec_deg for star in stars], unit=u.deg)
    distances = SkyCoord(ra_deg * u.deg, dec_deg * u.deg).separation(positions).arcsec
    return sorted(zip(stars, distances.tolist(), strict=True), key=lambda item: item[1])


def find_stars_with_counts(n_points: int, flag_counts: tuple[int, ...]) -> list[NgtsStar]:
    """Finds the stars of one field whose light curves have the given numbers of flagged points.

    Args:
        n_points (int): Number of rows of the light curve; it is different in every field.
        flag_counts (tuple[int, ...]): Points with each bit of ``config.COUNTED_FLAG_BITS``.

    Returns:
        list[NgtsStar]: Stars of the star list, possibly none or several.
    """
    counts = " AND ".join(
        f"{name} = {int(count)}" for name, count in zip(_COUNT_COLUMNS, flag_counts, strict=True)
    )
    return _stars(
        _query(
            f"SELECT {', '.join(_SOURCE_COLUMNS)} FROM {config.SOURCE_TABLE} "
            f"WHERE npts_total = {int(n_points)} AND {counts}",
            _SOURCE_COLUMNS,
        )
    )


def fetch_star(source_id: str) -> tuple[NgtsStar, Table]:
    """Downloads a light curve and the catalogue row of its star.

    Args:
        source_id (str): NGTS name.

    Returns:
        tuple[NgtsStar, astropy.table.Table]: The star, and all rows of the light curve by
        time: ``hjd``, ``sysflux``, ``flux_err``, ``flag``.

    Raises:
        ValueError: The name is not valid or the archive has no such star.
        ProviderResponseFormatError: The light curve is not complete.
    """
    where = f"WHERE source_id = '{check_source_id(source_id)}'"
    stars = _stars(
        _query(f"SELECT {', '.join(_SOURCE_COLUMNS)} FROM {config.SOURCE_TABLE} {where}", _SOURCE_COLUMNS)
    )
    if len(stars) != 1:
        raise ValueError(f"{config.DISPLAY_NAME}: {len(stars)} stars with the name {source_id}.")
    rows = _query(
        f"SELECT {', '.join(_LIGHTCURVE_COLUMNS)} FROM {config.LIGHTCURVE_TABLE} {where}",
        _LIGHTCURVE_COLUMNS,
    )
    if len(rows) != stars[0].n_points:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the light curve of {source_id} has {len(rows)} rows, the "
            f"star list says {stars[0].n_points}.",
            url=config.TAP_URL,
        )
    rows.sort("hjd")
    return stars[0], rows
