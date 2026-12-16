"""Search of the ASAS-3 archive by position.

The answer is a web page with one line for each entry: designation, mean magnitude, its
scatter and the number of observations. A star has one entry for each observed field, all
with the same designation; they are joined here. The archive gives no coordinates, so the
position is read from the designation. A page in an unknown form is an error, never an
empty result: the archive sends its errors with HTTP 200.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from astropy import units as u
from astropy.coordinates import SkyCoord

from lc_discovery.errors import ProviderQueryRejectedError, ProviderResponseFormatError
from lc_discovery.providers.asas3 import config
from lc_discovery.providers.asas3.client import post

_SEARCH_PAGE = "asas_cat_input"
_DESIGNATION = re.compile(r"(\d\d)(\d\d)(\d\d)([+-])(\d\d)(\d\d\.\d)")
_LINK = re.compile(r"<a href=[^>]*>([^<]*)</a>(.*)", re.IGNORECASE)


@dataclass(frozen=True)
class AsasStar:
    """One designation of the archive, all its fields together.

    Attributes:
        designation (str): Archive name, for example ``013725-4540.7``.
        n_fields (int): Number of entries with this designation.
        n_points (int): Sum of their numbers of observations.
        mag (float): Mean magnitude of the entry with the most observations.
        ra_deg (float): Right ascension, from the designation.
        dec_deg (float): Declination, from the designation.
        distance_arcsec (float): Distance of this rounded position from the search centre.
    """

    designation: str
    n_fields: int
    n_points: int
    mag: float
    ra_deg: float
    dec_deg: float
    distance_arcsec: float


def designation_position(designation: str) -> tuple[float, float]:
    """Reads the J2000 position from a designation ``hhmmss+ddmm.m``.

    The designation is rounded to 1 s in right ascension (up to 7.5 arcsec off) and to
    0.1 arcmin in declination (up to 3 arcsec off).

    Args:
        designation (str): Archive name.

    Returns:
        tuple[float, float]: Right ascension and declination in degrees.

    Raises:
        ValueError: The text is not a designation.
    """
    match = _DESIGNATION.fullmatch(designation)
    if not match:
        raise ValueError(f"not an ASAS designation: {designation!r}")
    hours, minutes, seconds, sign, degrees, arcmin = match.groups()
    ra = 15.0 * (int(hours) + int(minutes) / 60.0 + int(seconds) / 3600.0)
    dec = int(degrees) + float(arcmin) / 60.0
    return ra % 360.0, -dec if sign == "-" else dec


def _entries(page: str) -> list[tuple[str, float, int]]:
    """Reads designation, magnitude and number of observations of every entry."""
    entries = []
    for line in page.splitlines():
        match = _LINK.search(line)
        # The first link repeats the position of the request, after a "#".
        if not match or line.startswith("<B>#"):
            continue
        mag, _scatter, n_points = match.group(2).split()
        entries.append((match.group(1), float(mag), int(n_points)))
    return entries


def read_search_page(page: str, *, ra_deg: float, dec_deg: float, url: str) -> list[AsasStar]:
    """Reads the stars from a search result page.

    Args:
        page (str): HTML of the page.
        ra_deg (float): Centre of the search, for the distances.
        dec_deg (float): Centre of the search, for the distances.
        url (str): Address of the page, for error messages.

    Returns:
        list[AsasStar]: Stars by distance, possibly none.

    Raises:
        ProviderQueryRejectedError: The archive did not understand the position.
        ProviderResponseFormatError: The page has an unexpected form.
    """
    if "unknown ID" in page:
        raise ProviderQueryRejectedError(
            f"{config.DISPLAY_NAME}: the archive did not understand the position "
            f"(RA {ra_deg}, Dec {dec_deg}).",
            url=url,
        )
    try:
        # A page that was cut on the way would silently miss stars.
        if "</HTML>" not in page.upper():
            raise ValueError("the page is not complete")
        entries = _entries(page)
        if not entries:
            if "<B>Not found (" in page:
                return []
            raise ValueError("no list of stars")
        grouped: dict[str, list[tuple[float, int]]] = {}
        for designation, mag, n_points in entries:
            grouped.setdefault(designation, []).append((mag, n_points))
        positions = [designation_position(designation) for designation in grouped]
    except ValueError as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the search result has an unexpected form ({exc}).",
            url=url,
            cause=exc,
        ) from exc
    centre = SkyCoord(ra_deg * u.deg, dec_deg * u.deg)
    distances = centre.separation(SkyCoord(positions, unit=u.deg)).arcsec
    stars = [
        AsasStar(
            designation=designation,
            n_fields=len(fields),
            n_points=sum(n_points for _mag, n_points in fields),
            mag=max(fields, key=lambda item: item[1])[0],
            ra_deg=ra,
            dec_deg=dec,
            distance_arcsec=float(distance),
        )
        for (designation, fields), (ra, dec), distance in zip(
            grouped.items(), positions, distances, strict=True
        )
    ]
    return sorted(stars, key=lambda item: item.distance_arcsec)


def search_position(ra_deg: float, dec_deg: float, radius_arcsec: float) -> list[AsasStar]:
    """Asks the archive for the stars in a cone.

    The archive searches a square with the half side ``radius_arcsec`` (checked on
    2026-12-16), so its corners are cut off here. The positions are rounded; a star up to
    ``config.DESIGNATION_ROUNDING_ARCSEC`` outside the circle can really be inside, and is
    kept. The archive has no limit of its own: one degree near the Galactic centre gave
    42 358 entries. The caller limits the radius.

    Args:
        ra_deg (float): Centre right ascension.
        dec_deg (float): Centre declination.
        radius_arcsec (float): Radius.

    Returns:
        list[AsasStar]: All stars found in the cone, by distance.
    """
    response = post(
        _SEARCH_PAGE,
        {
            "source": config.ASAS_SOURCE,
            # Right ascension in hours; plain decimals only.
            "coo": f"{ra_deg % 360.0 / 15.0:.8f},{dec_deg:+.7f}",
            "equinox": "2000",
            "nmin": "0",
            "box": f"{radius_arcsec:.4f}",
            "submit": "Search",
        },
    )
    stars = read_search_page(response.text, ra_deg=ra_deg, dec_deg=dec_deg, url=response.url)
    limit = radius_arcsec + config.DESIGNATION_ROUNDING_ARCSEC
    return [star for star in stars if star.distance_arcsec <= limit]
