"""Catalogue rows and ``lc_key`` of the ASAS-3 plugin."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.asas3 import config
from lc_discovery.providers.asas3.search import AsasStar, designation_position

ROW_NOTE = (
    "{n_fields} observed field(s) together. The position comes from the archive's "
    "designation, which is rounded: it can be 8 arcsec off. The number of points is the "
    "archive's approximate count of measurements of this star; the light curve can have many "
    "more rows, also without a measurement. It contains every entry of the archive within "
    "{radius:g} arcsec, also those of close neighbours."
)


def star_lc_key(designation: str) -> str:
    """Builds the key of one star.

    Args:
        designation (str): Archive name of the star.

    Returns:
        str: Serialised key.
    """
    return encode_lc_key(config.PROVIDER_ID, {"designation": designation})


def read_key_payload(payload: dict) -> str:
    """Reads the designation from a key.

    Args:
        payload (dict): Decoded ``lc_key`` payload.

    Returns:
        str: Archive name of the star.

    Raises:
        ValueError: The key has no valid designation.
    """
    designation = str(payload.get("designation") or "")
    try:
        designation_position(designation)
    except ValueError as exc:
        raise ValueError(f"{config.DISPLAY_NAME}: incomplete light curve key.") from exc
    return designation


def catalog_from_stars(stars: list[AsasStar]) -> Table:
    """Turns the found stars into catalogue rows.

    Args:
        stars (list[AsasStar]): Stars sorted by distance.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty).
    """
    if not stars:
        return empty_catalog_table()
    rows = [
        {
            "distance_arcsec": star.distance_arcsec,
            "ra_deg": star.ra_deg,
            "dec_deg": star.dec_deg,
            "object_name": f"ASAS J{star.designation}",
            "filter_name": config.FILTER_NAME,
            "filter_identifier": config.FILTER_IDENTIFIER,
            "lc_key": star_lc_key(star.designation),
            "n_points": star.n_points,
            "mag": star.mag,
            "survey": config.SURVEY,
            "provider_note": ROW_NOTE.format(
                n_fields=star.n_fields, radius=config.LIGHTCURVE_RADIUS_ARCSEC
            ),
        }
        for star in stars
    ]
    return validate_catalog_table(Table(rows))
