"""Search of ASAS-SN Sky Patrol V3: stars and transients.

V3 keeps two separate lists. Stars have a documented cone search. Transients have
none, so a box of right ascension and declination is asked from the table behind
the V3 web page, and the distance is checked here. That table is not in the V3 API
reference and can change without notice.

The only search is by position. V3 can also look up names and Gaia ids, but its name
search matches just the beginning of a name (``V4`` finds ``V488 Sge``), so names and
ids are left to the caller's name resolver.

An object can be in both lists. Both are always searched and nothing is hidden:
no distance tells safely whether a star and a transient are the same object.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass

from astropy import units as u
from astropy.coordinates import SkyCoord

from lc_discovery.errors import LcDiscoveryError, ProviderResponseFormatError
from lc_discovery.providers.asassn import config
from lc_discovery.providers.asassn.v3_client import get_json

logger = logging.getLogger(__name__)

_BOX_MARGIN_ARCSEC = 1.0  # covers the rounding of the table's limits


@dataclass(frozen=True)
class V3Star:
    """One star of the V3 catalogue.

    Attributes:
        star_id (int): V3 star id (not a V2 ``asas_sn_id``).
        name (str): V3 name, for example ``AV3_230522.84+474034.7``.
        ra_deg (float): ICRS right ascension, epoch 2015.5.
        dec_deg (float): ICRS declination, epoch 2015.5.
        distance_arcsec (float): Distance from the search centre.
        mag (float or None): Reference g magnitude of the catalogue.
        n_points (dict): Number of rows by band code, non-detections included.
    """

    star_id: int
    name: str
    ra_deg: float
    dec_deg: float
    distance_arcsec: float
    mag: float | None
    n_points: dict[str, int]


@dataclass(frozen=True)
class V3Transient:
    """One transient of V3.

    Attributes:
        transient_id (int): V3 transient id.
        name (str): TNS name, or the survey name when there is no TNS name.
        ra_deg (float): ICRS right ascension.
        dec_deg (float): ICRS declination.
        distance_arcsec (float): Distance from the search centre.
    """

    transient_id: int
    name: str
    ra_deg: float
    dec_deg: float
    distance_arcsec: float


@dataclass(frozen=True)
class V3SearchResult:
    """Stars and transients of one search, each sorted by distance.

    Attributes:
        stars (list[V3Star]): Stars inside the radius.
        transients (list[V3Transient]): Transients inside the radius.
        stars_truncated (bool): V3 holds more stars in the cone than returned.
        transients_error (str): Why transients could not be searched, or empty.
    """

    stars: list[V3Star]
    transients: list[V3Transient]
    stars_truncated: bool = False
    transients_error: str = ""


def _format_error(what: str, exc: Exception) -> ProviderResponseFormatError:
    """Builds the error for an answer without the expected fields.

    Args:
        what (str): Which answer it was.
        exc (Exception): The failure while reading it.

    Returns:
        ProviderResponseFormatError: The error to raise.
    """
    return ProviderResponseFormatError(
        f"{config.DISPLAY_NAME}: the Sky Patrol V3 answer to the {what} has an "
        f"unexpected form ({type(exc).__name__}: {exc}).",
        url=config.V3_URL,
        cause=exc,
    )


def _separation_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    """Returns the angular distance of two ICRS positions given in degrees."""
    first = SkyCoord(ra1 * u.deg, dec1 * u.deg)
    return float(first.separation(SkyCoord(ra2 * u.deg, dec2 * u.deg)).arcsec)


def stars_in_cone(
    ra_deg: float, dec_deg: float, radius_arcsec: float, *, limit: int
) -> tuple[list[V3Star], bool]:
    """Asks V3 for the stars in a cone.

    Args:
        ra_deg (float): Centre right ascension.
        dec_deg (float): Centre declination.
        radius_arcsec (float): Radius, at most ``config.V3_MAX_RADIUS_ARCSEC``.
        limit (int): Largest number of stars to return.

    Returns:
        tuple[list[V3Star], bool]: Stars by distance, and whether V3 has more.
    """
    body = get_json(
        "stars/cone",
        {"ra": ra_deg % 360.0, "dec": dec_deg, "r": radius_arcsec, "limit": limit},
    )
    try:
        stars = [
            V3Star(
                star_id=int(row["star_id"]),
                name=str(row["name"]),
                ra_deg=float(row["ra"]),
                dec_deg=float(row["dec"]),
                distance_arcsec=float(row["sep_arcsec"]),
                mag=None if row.get("mag") is None else float(row["mag"]),
                n_points={"g": int(row["n_epochs_g"]), "V": int(row["n_epochs_V"])},
            )
            for row in body["rows"]
        ]
        truncated = bool(body["truncated"])
    except (KeyError, TypeError, ValueError) as exc:
        raise _format_error("star search", exc) from exc
    return sorted(stars, key=lambda star: star.distance_arcsec), truncated


def _box_filters(ra_deg: float, dec_deg: float, radius_arcsec: float) -> list[dict]:
    """Builds the table limits of the box around a cone.

    Args:
        ra_deg (float): Centre right ascension.
        dec_deg (float): Centre declination.
        radius_arcsec (float): Cone radius.

    Returns:
        list[dict]: Query parameters; two sets when the box crosses RA 0.
    """

    def limits(low: float, high: float) -> str:
        # Plain decimals only: the table misreads "-5e-05" without an error.
        return f"{low:.7f}..{high:.7f}"

    ra = ra_deg % 360.0
    radius = (radius_arcsec + _BOX_MARGIN_ARCSEC) / 3600.0
    dec_part = {"f_dec": limits(max(dec_deg - radius, -90.0), min(dec_deg + radius, 90.0))}
    if abs(dec_deg) + radius >= 90.0:
        return [dec_part]  # the cone holds the pole: every right ascension
    half = math.degrees(
        math.asin(math.sin(math.radians(radius)) / math.cos(math.radians(dec_deg)))
    )
    low, high = ra - half, ra + half
    if low < 0.0:
        ranges = [(0.0, high), (low + 360.0, 360.0)]
    elif high > 360.0:
        ranges = [(low, 360.0), (0.0, high - 360.0)]
    else:
        ranges = [(low, high)]
    return [{"f_ra": limits(*ra_range), **dec_part} for ra_range in ranges]


def transients_in_cone(
    ra_deg: float, dec_deg: float, radius_arcsec: float
) -> list[V3Transient]:
    """Finds the V3 transients in a cone.

    Args:
        ra_deg (float): Centre right ascension.
        dec_deg (float): Centre declination.
        radius_arcsec (float): Radius.

    Returns:
        list[V3Transient]: Transients by distance.
    """
    found: dict[int, V3Transient] = {}
    for box in _box_filters(ra_deg, dec_deg, radius_arcsec):
        body = get_json("transients/table", {**box, "per": config.V3_TRANSIENT_TABLE_ROWS})
        try:
            columns, rows = body["columns"], body["rows"]
            if int(body["total"]) > len(rows):
                # A box this small never holds so many; the limits were not applied.
                raise ValueError(f"{body['total']} transients in one small box")
            for values in rows:
                row = dict(zip(columns, values, strict=True))
                ra, dec = float(row["ra"]), float(row["dec"])
                distance = _separation_arcsec(ra_deg, dec_deg, ra, dec)
                if distance > radius_arcsec:
                    continue
                transient_id = int(row["id"])
                name = row["tns_name"] or row["survey_name"] or f"AV3T{transient_id}"
                found[transient_id] = V3Transient(
                    transient_id=transient_id,
                    name=str(name),
                    ra_deg=ra,
                    dec_deg=dec,
                    distance_arcsec=distance,
                )
        except (KeyError, TypeError, ValueError) as exc:
            raise _format_error("transient search", exc) from exc
    return sorted(found.values(), key=lambda transient: transient.distance_arcsec)


def search_position(
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float,
    *,
    limit: int,
) -> V3SearchResult:
    """Searches both lists around a position.

    Args:
        ra_deg (float): Centre right ascension.
        dec_deg (float): Centre declination.
        radius_arcsec (float): Radius.
        limit (int): Largest number of stars.

    Returns:
        V3SearchResult: Both lists. When only the transient search failed, the
        stars are returned with ``transients_error`` set.

    Raises:
        LcDiscoveryError: The star search failed, or the transient search failed
            and there is nothing else to return.
    """
    stars, truncated = stars_in_cone(ra_deg, dec_deg, radius_arcsec, limit=limit)
    error = ""
    try:
        transients = transients_in_cone(ra_deg, dec_deg, radius_arcsec)
    except LcDiscoveryError as exc:
        if not any(sum(star.n_points.values()) for star in stars):
            raise
        logger.warning("%s transient search failed: %s", config.DISPLAY_NAME, exc)
        transients, error = [], str(exc)
    return V3SearchResult(stars, transients, truncated, error)
