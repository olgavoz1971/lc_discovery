"""Catalogue rows and ``lc_key`` of ASAS-SN Sky Patrol V3."""

from __future__ import annotations

from typing import Any

from astropy.table import Table

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.asassn import config
from lc_discovery.providers.asassn.v3_search import V3SearchResult, V3Star, V3Transient

STAR_NOTE_POINTS = "The number of points is approximate; the light curve can have newer ones."
NOTE_NO_TRANSIENTS = "Transients could not be checked: {error}"
TRANSIENT_NOTE = "Transient. The band is not confirmed; its light curve may be empty."
TRANSIENT_NOTE_STARS = (
    "If this is the same object as a listed star, the star light curve normally has "
    "the same observations and more."
)


def star_lc_key(star_id: int, band_code: str) -> str:
    """Builds the key of one star and band.

    Args:
        star_id (int): V3 star id.
        band_code (str): ``g`` or ``V``.

    Returns:
        str: Serialised key.
    """
    return encode_lc_key(config.PROVIDER_ID, {"star_id": str(star_id), "band": band_code})


def transient_lc_key(transient_id: int, band_code: str) -> str:
    """Builds the key of one transient and band.

    Args:
        transient_id (int): V3 transient id.
        band_code (str): ``g`` or ``V``.

    Returns:
        str: Serialised key.
    """
    return encode_lc_key(
        config.PROVIDER_ID, {"transient_id": str(transient_id), "band": band_code}
    )


def read_key_payload(payload: dict) -> tuple[str, str, str]:
    """Reads a V3 key, and refuses any other one.

    Args:
        payload (dict): Decoded ``lc_key`` payload.

    Returns:
        tuple[str, str, str]: ``star`` or ``transient``, its V3 id, and the band.

    Raises:
        ValueError: The key comes from V2, or it is incomplete.
    """
    if "asas_sn_id" in payload:
        raise ValueError(
            f"{config.DISPLAY_NAME}: this light curve was found in Sky Patrol V2, which no "
            "longer exists, and its star numbers are not valid in V3. "
            "Please search for the object again."
        )
    star_id, transient_id = payload.get("star_id"), payload.get("transient_id")
    if bool(star_id) == bool(transient_id) or not payload.get("band"):
        raise ValueError(f"{config.DISPLAY_NAME}: incomplete light curve key.")
    kind = "star" if star_id else "transient"
    return kind, str(star_id or transient_id), str(payload["band"])


def _star_rows(star: V3Star, *, note: str) -> list[dict[str, Any]]:
    """Returns one row for each band in which the star has points."""
    rows = []
    for band in config.ASASSN_BANDS:
        n_points = star.n_points[band.band_code]
        if n_points <= 0:
            continue
        row: dict[str, Any] = {
            "distance_arcsec": star.distance_arcsec,
            "ra_deg": star.ra_deg,
            "dec_deg": star.dec_deg,
            "object_name": star.name,
            "filter_name": band.filter_name,
            "lc_key": star_lc_key(star.star_id, band.band_code),
            "n_points": n_points,
            "survey": config.ASASSN_SURVEY,
            "provider_note": note,
        }
        if band.band_code == "g" and star.mag is not None:
            row["mag"] = star.mag
        rows.append(row)
    return rows


def _transient_rows(transient: V3Transient, *, note: str) -> list[dict[str, Any]]:
    """Returns one candidate row for each band of a transient."""
    return [
        {
            "distance_arcsec": transient.distance_arcsec,
            "ra_deg": transient.ra_deg,
            "dec_deg": transient.dec_deg,
            "object_name": transient.name,
            "filter_name": band.filter_name,
            "lc_key": transient_lc_key(transient.transient_id, band.band_code),
            "survey": config.ASASSN_SURVEY,
            "provider_note": note,
        }
        for band in config.ASASSN_BANDS
    ]


def catalog_from_result(result: V3SearchResult) -> Table:
    """Turns a search result into catalogue rows: stars first, then transients.

    Args:
        result (V3SearchResult): Both lists, each sorted by distance.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty).
    """
    failed = NOTE_NO_TRANSIENTS.format(error=result.transients_error)
    star_note = STAR_NOTE_POINTS
    transient_note = TRANSIENT_NOTE
    if result.stars:
        transient_note += f" {TRANSIENT_NOTE_STARS}"
    if result.transients_error:
        star_note = f"{failed} {star_note}"
        transient_note = f"{failed} {transient_note}"
    rows = [row for star in result.stars for row in _star_rows(star, note=star_note)]
    rows += [
        row
        for transient in result.transients
        for row in _transient_rows(transient, note=transient_note)
    ]
    if not rows:
        return empty_catalog_table()
    # Table(list of dicts) takes its columns from every row; absent cells are masked.
    return validate_catalog_table(Table(rows))
