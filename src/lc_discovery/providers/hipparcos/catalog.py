"""Catalogue rows and ``lc_key`` of the Hipparcos plugin."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.hipparcos import config
from lc_discovery.providers.hipparcos.search import HipStar


def read_key_payload(payload: dict) -> tuple[int, tuple[float, float] | None]:
    """Reads the star from a key.

    Args:
        payload (dict): Decoded ``lc_key`` payload.

    Returns:
        tuple[int, tuple[float, float] | None]: HIP number, and the position (J1991.25) when
        the key has it. The light curve page of the archive has no position.

    Raises:
        ValueError: The key is incomplete.
    """
    try:
        hip = int(payload["hip"])
        position = (float(payload["ra"]), float(payload["dec"])) if "ra" in payload else None
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"{config.DISPLAY_NAME}: incomplete light curve key.") from exc
    return hip, position


def _note(star: HipStar) -> str:
    """Writes the note of a row."""
    parts = []
    if star.n_accepted is not None:
        parts.append(
            f"{star.n_accepted} photometrically accepted transits; the light curve can have more, "
            "with flags."
        )
    if star.text_position:
        parts.append(
            "The star list gives this position only as text, without a proper motion, so it is not "
            "moved to centre_epoch."
        )
    if star.component in config.COMBINED_PHOTOMETRY:
        parts.append(config.COMBINED_PHOTOMETRY[star.component])
    elif star.component:
        parts.append(f"The photometry is of component {star.component} of a double or multiple system.")
    return " ".join(parts)


def catalog_from_stars(stars: list[tuple[HipStar, float]]) -> Table:
    """Turns the found stars into catalogue rows.

    Args:
        stars (list[tuple[HipStar, float]]): Stars with distances in arcseconds.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty).
    """
    rows = []
    for star, distance in stars:
        row = {
            "distance_arcsec": distance,
            "ra_deg": star.ra_deg,
            "dec_deg": star.dec_deg,
            "object_name": f"HIP {star.hip}",
            "filter_name": config.FILTER_NAME,
            "filter_identifier": config.FILTER_IDENTIFIER,
            "lc_key": encode_lc_key(
                config.PROVIDER_ID, {"hip": star.hip, "ra": star.ra_deg, "dec": star.dec_deg}
            ),
            "mag": star.mag,
            "survey": config.SURVEY,
            "provider_note": _note(star),
        }
        if star.variability:
            row["object_class"] = config.VARIABILITY_TYPES.get(star.variability, star.variability)
        if star.period is not None:
            row["period"] = star.period
        rows.append(row)
    return validate_catalog_table(Table(rows)) if rows else empty_catalog_table()
