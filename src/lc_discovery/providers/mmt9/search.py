"""Search of the MMT-9 archive by position.

The archive has no page with a list of stars. It gives measurements, and the search finds the stars
in them: the stars of its catalogue are always measured at the same position.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from lc_discovery.providers.mmt9 import config
from lc_discovery.providers.mmt9.measurements import fetch_measurements

_ARCSEC_IN_RADIAN = 206264.80624709636


@dataclass(frozen=True)
class MmtStar:
    """One star of the archive, or all the objects that are not in its catalogue.

    Attributes:
        ra_deg (float): Right ascension; the searched one when ``catalogued`` is False.
        dec_deg (float): Declination; the searched one when ``catalogued`` is False.
        distance_arcsec (float): Distance from the searched position.
        catalogued (bool): Measured at a fixed catalogue position.
        n_points (int): Number of all measurements, good or not.
        mag (float): Their median magnitude, without a colour correction.
        t_min (float): First measurement, MJD.
        t_max (float): Last measurement, MJD.
    """

    ra_deg: float
    dec_deg: float
    distance_arcsec: float
    catalogued: bool
    n_points: int
    mag: float
    t_min: float
    t_max: float


def _star_numbers(ra: np.ndarray, dec: np.ndarray) -> np.ndarray:
    """Gives the same number to measurements of the same star.

    Args:
        ra (np.ndarray): Right ascensions, degrees.
        dec (np.ndarray): Declinations, degrees.

    Returns:
        np.ndarray: Number of the star of each measurement, 0 for the one with most points.
    """
    ra, dec = np.radians(ra), np.radians(dec)
    # Directions as vectors: no trouble at RA 0 and at the poles.
    points = np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    cells, inverse, counts = np.unique(
        np.round(points * _ARCSEC_IN_RADIAN * 2.0), axis=0, return_inverse=True, return_counts=True
    )
    cells = cells / 2.0  # arcseconds
    stars: list[np.ndarray] = []
    numbers = np.empty(len(cells), dtype=int)
    for index in np.argsort(-counts, kind="stable"):
        near = [np.linalg.norm(cells[index] - star) <= config.SAME_STAR_ARCSEC for star in stars]
        if any(near):
            numbers[index] = near.index(True)
        else:
            numbers[index] = len(stars)
            stars.append(cells[index])
    return numbers[np.ravel(inverse)]


def _star(rows: Table, position: SkyCoord, centre: SkyCoord, *, catalogued: bool) -> MmtStar:
    """Summarises the measurements of one star."""
    return MmtStar(
        ra_deg=float(position.ra.deg),
        dec_deg=float(position.dec.deg),
        distance_arcsec=float(centre.separation(position).arcsec),
        catalogued=catalogued,
        n_points=len(rows),
        mag=float(np.nanmedian(rows["Mag"])),
        t_min=float(np.min(rows["MJD"])),
        t_max=float(np.max(rows["MJD"])),
    )


def stars_from_measurements(
    table: Table, *, ra_deg: float, dec_deg: float, radius_arcsec: float
) -> list[MmtStar]:
    """Finds the stars in the measurements.

    Args:
        table (astropy.table.Table): Result of ``fetch_measurements``.
        ra_deg (float): Searched right ascension.
        dec_deg (float): Searched declination.
        radius_arcsec (float): Searched radius.

    Returns:
        list[MmtStar]: Catalogue stars inside the radius, nearest first; then one item for the
        objects that are not in the catalogue, when there are any near the position.
    """
    centre = SkyCoord(ra_deg % 360.0 * u.deg, dec_deg * u.deg)
    stars = []
    listed = table[np.asarray(table["Cat"]) == 1]
    if len(listed):
        numbers = _star_numbers(np.asarray(listed["RA"]), np.asarray(listed["Dec"]))
        for number in np.unique(numbers):
            rows = listed[numbers == number]
            # One real position of the archive: a mean would be wrong at RA 0.
            pairs = np.column_stack([np.round(rows["RA"], 6), np.round(rows["Dec"], 6)])
            values, counts = np.unique(pairs, axis=0, return_counts=True)
            ra, dec = values[np.argmax(counts)]
            stars.append(_star(rows, SkyCoord(ra * u.deg, dec * u.deg), centre, catalogued=True))
    stars = sorted(
        (star for star in stars if star.distance_arcsec <= radius_arcsec),
        key=lambda star: star.distance_arcsec,
    )
    others = table[np.asarray(table["Cat"]) != 1]
    if len(others):
        distance = centre.separation(SkyCoord(others["RA"] * u.deg, others["Dec"] * u.deg)).arcsec
        others = others[distance <= config.UNCATALOGUED_RADIUS_ARCSEC]
    if len(others):
        stars.append(_star(others, centre, centre, catalogued=False))
    return stars


def search_position(ra_deg: float, dec_deg: float, radius_arcsec: float) -> list[MmtStar]:
    """Finds the stars around a position.

    Args:
        ra_deg (float): Right ascension of the centre.
        dec_deg (float): Declination of the centre.
        radius_arcsec (float): Radius; the caller limits it.

    Returns:
        list[MmtStar]: See ``stars_from_measurements``.

    Raises:
        ValueError: The archive failed.
    """
    # The objects without a catalogue position are always looked for in their own radius.
    table = fetch_measurements(
        ra_deg, dec_deg, max(radius_arcsec, config.UNCATALOGUED_RADIUS_ARCSEC)
    )
    return stars_from_measurements(
        table, ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
    )
