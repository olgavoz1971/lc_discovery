"""Map Gaia DR2 SSA rows (``gaia.dr2_ts_ssa``) onto the discovery catalogue."""

from __future__ import annotations

from typing import Any

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.gaia_dr2_gavo import config
from lc_discovery.shared.tap_ssa_row import parse_ssa_location, row_value


def map_ssa_row_to_catalog_dict(row, *, distance_arcsec: float) -> dict[str, Any] | None:
    """Converts one Gaia DR2 SSA row to a discovery catalogue row.

    Args:
        row: TAP result row with the columns of ``config.SSA_SELECT_COLUMNS``.
        distance_arcsec (float): Separation from the search centre in arcseconds.

    Returns:
        dict or None: Catalogue row, or ``None`` without ``accref``, position or a DR2
            source_id in ``ssa_targname``.
    """
    accref = row_value(row, "accref")
    location = parse_ssa_location(row_value(row, "ssa_location"))
    target = str(row_value(row, "ssa_targname") or "")
    source_id = config.parse_dr2_source_id(target)
    if not accref or location is None or source_id is None:
        return None
    ra_deg, dec_deg = location
    band = str(row_value(row, "ssa_bandpass") or "unknown")
    catalog_row: dict[str, Any] = {
        "distance_arcsec": float(distance_arcsec),
        "ra_deg": ra_deg,
        "dec_deg": dec_deg,
        "object_name": config.format_dr2_name(source_id),
        "filter_name": band,
        "lc_key": encode_lc_key(
            config.PROVIDER_ID, {"accref": str(accref), "source_id": str(source_id), "band": band}
        ),
        "t_min": row_value(row, "time_min"),
        "t_max": row_value(row, "time_max"),
        "survey": config.DISPLAY_NAME,
    }
    target_class = row_value(row, "ssa_targclass")
    if target_class:
        catalog_row["object_class"] = str(target_class)
    n_points = row_value(row, "ssa_length")
    if n_points is not None:
        catalog_row["n_points"] = int(n_points)
    return catalog_row


def map_ssa_table_to_catalog(tap_table: Table, *, centre_ra_deg: float, centre_dec_deg: float) -> Table:
    """Maps a TAP SSA result onto the discovery catalogue schema.

    Args:
        tap_table (astropy.table.Table): Raw TAP result.
        centre_ra_deg (float): Search centre right ascension in degrees.
        centre_dec_deg (float): Search centre declination in degrees.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty).
    """
    centre = SkyCoord(ra=float(centre_ra_deg) * u.deg, dec=float(centre_dec_deg) * u.deg)
    rows: list[dict[str, Any]] = []
    for row in tap_table:
        location = parse_ssa_location(row_value(row, "ssa_location"))
        if location is None:
            continue
        source = SkyCoord(ra=location[0] * u.deg, dec=location[1] * u.deg)
        catalog_row = map_ssa_row_to_catalog_dict(
            row, distance_arcsec=centre.separation(source).to_value(u.arcsec)
        )
        if catalog_row is not None:
            rows.append(catalog_row)
    if not rows:
        return empty_catalog_table()
    return validate_catalog_table(Table(rows))
