"""Catalogue rows and ``lc_key`` of the MMT-9 plugin."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.mmt9 import config
from lc_discovery.providers.mmt9.search import MmtStar

POINTS_NOTE = (
    "The number of points and the median magnitude are of all measurements; the light curve has "
    "only those that pass the quality cuts of the archive."
)
STAR_NOTE = (
    "Measured at a fixed position from Gaia DR2 (epoch 2015.5), the same in all years. A star with "
    "a large proper motion leaves the aperture, and its brightness falls falsely (seen for stars that "
    "move 7 and 10 arcsec per year). "
)
UNCATALOGUED_NOTE = (
    "Objects that are not in the star list of the archive (Gaia DR2, G brighter than 14), detected on "
    f"the images within {config.UNCATALOGUED_RADIUS_ARCSEC:g} arcsec of the searched position. They can "
    "be different objects. "
)


def read_key_payload(payload: dict) -> tuple[float, float, bool]:
    """Reads the star from a key.

    Args:
        payload (dict): Decoded ``lc_key`` payload.

    Returns:
        tuple[float, float, bool]: Right ascension, declination, and whether it is a star of the
        catalogue.

    Raises:
        ValueError: The key is incomplete.
    """
    try:
        ra, dec, catalogued = float(payload["ra"]), float(payload["dec"]), payload["catalogued"]
        if not isinstance(catalogued, bool):
            raise TypeError("catalogued")
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"{config.DISPLAY_NAME}: incomplete light curve key.") from exc
    return ra, dec, catalogued


def catalog_from_stars(stars: list[MmtStar]) -> Table:
    """Turns the found stars into catalogue rows.

    Args:
        stars (list[MmtStar]): Result of the search.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty).
    """
    if not stars:
        return empty_catalog_table()
    rows = []
    for star in stars:
        place = f"{star.ra_deg:.5f} {star.dec_deg:+.5f}"
        rows.append(
            {
                "distance_arcsec": star.distance_arcsec,
                "ra_deg": star.ra_deg,
                "dec_deg": star.dec_deg,
                "object_name": f"MMT-9 {place}" if star.catalogued else f"not in catalogue, {place}",
                "filter_name": config.FILTER_NAME,
                "filter_identifier": config.FILTER_IDENTIFIER,
                "lc_key": encode_lc_key(
                    config.PROVIDER_ID,
                    {"ra": star.ra_deg, "dec": star.dec_deg, "catalogued": star.catalogued},
                ),
                "t_min": star.t_min,
                "t_max": star.t_max,
                "n_points": star.n_points,
                "mag": star.mag,
                "survey": config.SURVEY,
                "provider_note": (STAR_NOTE if star.catalogued else UNCATALOGUED_NOTE) + POINTS_NOTE,
            }
        )
    return validate_catalog_table(Table(rows))
