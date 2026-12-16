"""Search of the SuperWASP archive by position.

The answer is a web page. Its table is read by the column titles. A page with neither the
table nor the sentence "No objects matching" is an error, never an empty result: the
archive sends its errors with HTTP 200.
"""

from __future__ import annotations

import html
import re
from dataclasses import dataclass

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time

from lc_discovery.errors import ProviderQueryRejectedError, ProviderResponseFormatError
from lc_discovery.providers.superwasp_dr1 import config
from lc_discovery.providers.superwasp_dr1.client import get

_NAME = "Object name"
_FLAGS = re.DOTALL | re.IGNORECASE


@dataclass(frozen=True)
class WaspObject:
    """One object of the archive.

    Attributes:
        name (str): Archive name, for example ``1SWASP J013725.03-454040.3``.
        n_points (int): Number of points, all years together.
        start_mjd (float): First observation, UTC.
        stop_mjd (float): Last observation, UTC.
        ra_deg (float): Right ascension.
        dec_deg (float): Declination.
        distance_arcsec (float): Distance from the search centre.
        mag (float or None): Magnitude given by the archive.
    """

    name: str
    n_points: int
    start_mjd: float
    stop_mjd: float
    ra_deg: float
    dec_deg: float
    distance_arcsec: float
    mag: float | None


def _text(fragment: str) -> str:
    """Returns the plain text of an HTML fragment, with single spaces."""
    return " ".join(html.unescape(re.sub(r"<[^>]*>", " ", fragment)).split())


def _table_rows(page: str) -> list[dict[str, str]]:
    """Reads the result table as one dict (column title -> text) per object."""
    rows: list[dict[str, str]] = []
    titles: list[str] = []
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", page, _FLAGS):
        cells = [_text(cell) for cell in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, _FLAGS)]
        if _NAME in cells:
            titles = cells
        elif titles:
            rows.append(dict(zip(titles, cells, strict=True)))
    return rows


def _raise_for_refusal(page: str, url: str) -> None:
    """Raises the archive's own message when the page is a refused search."""
    match = re.search(r"Please fix the following errors:(.*?)Position", _text(page), re.DOTALL)
    if match:
        raise ProviderQueryRejectedError(
            f"{config.DISPLAY_NAME}: the archive refused the search: {match.group(1).strip()}",
            url=url,
        )


def read_search_page(page: str, *, ra_deg: float, dec_deg: float, url: str) -> list[WaspObject]:
    """Reads the objects from a search result page.

    Args:
        page (str): HTML of the page.
        ra_deg (float): Centre of the search, for the distances.
        dec_deg (float): Centre of the search, for the distances.
        url (str): Address of the page, for error messages.

    Returns:
        list[WaspObject]: Objects by distance, possibly none.

    Raises:
        ProviderQueryRejectedError: The archive refused the search.
        ProviderResponseFormatError: The page has an unexpected form.
    """
    _raise_for_refusal(page, url)
    if "No objects matching" in page:
        return []
    centre = SkyCoord(ra_deg * u.deg, dec_deg * u.deg)
    objects = []
    try:
        for row in _table_rows(page):
            ra, dec = float(row["R.A."]), float(row["Declination"])
            objects.append(
                WaspObject(
                    name=row[_NAME],
                    n_points=int(row["NPTS"]),
                    start_mjd=float(Time(row["Observation start"], scale="utc").mjd),
                    stop_mjd=float(Time(row["Observation stop"], scale="utc").mjd),
                    ra_deg=ra,
                    dec_deg=dec,
                    # The archive rounds its own distance to 0.00001 deg (0.04 arcsec).
                    distance_arcsec=float(
                        centre.separation(SkyCoord(ra * u.deg, dec * u.deg)).arcsec
                    ),
                    mag=float(row["Magnitude"]) if row["Magnitude"] else None,
                )
            )
        if not objects:
            raise ValueError("no table of objects")
    except (KeyError, ValueError) as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the search result has an unexpected form "
            f"({type(exc).__name__}: {exc}).",
            url=url,
            cause=exc,
        ) from exc
    return sorted(objects, key=lambda item: item.distance_arcsec)


def search_position(ra_deg: float, dec_deg: float, radius_arcsec: float) -> list[WaspObject]:
    """Asks the archive for the objects in a cone.

    Args:
        ra_deg (float): Centre right ascension.
        dec_deg (float): Centre declination.
        radius_arcsec (float): Radius, at most ``config.WASP_MAX_RADIUS_DEG``.

    Returns:
        list[WaspObject]: The nearest ``config.WASP_MAX_OBJECTS`` objects at most. A full
        list can mean that the archive has more.
    """
    response = get(
        "search",
        {
            # Plain decimals only: the archive refuses numbers like "5e-05".
            "ra": f"{ra_deg % 360.0:.7f}",
            "dec": f"{dec_deg:.7f}",
            "radius": f"{radius_arcsec:.4f}",
            "radiusUnit": "sec",
            "limit": str(config.WASP_MAX_OBJECTS),
            "ptsmin": "1",
        },
    )
    return read_search_page(response.text, ra_deg=ra_deg, dec_deg=dec_deg, url=response.url)
