"""Map BGDS DR2 SSA rows (``bgds2.ssa_time_series``) onto the discovery catalogue."""

from __future__ import annotations

from typing import Any

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from lc_discovery.catalog_schema import (
    CatalogExtraColumn,
    empty_catalog_table,
    validate_catalog_table,
)
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.bgds_dr2 import config
from lc_discovery.shared.gaia_dr3_source_id import format_gaia_source_name
from lc_discovery.shared.tap_ssa_row import parse_ssa_location, row_value

FIELD_FIELD = "bgds_field"
FIELD_VAR = "bgds_var"
EXTRA_COLUMNS = (
    CatalogExtraColumn(field=FIELD_FIELD, header="Field", width=110),
    CatalogExtraColumn(field=FIELD_VAR, header="Var", width=44),
)


def _optional_int(value: Any) -> int | None:
    """Returns an int, or ``None`` for an empty cell.

    Args:
        value: Cell value from ``row_value``.

    Returns:
        int or None: The value as an integer.
    """
    if value is None:
        return None
    return int(value)


def map_ssa_row_to_catalog_dict(row, *, distance_arcsec: float) -> dict[str, Any] | None:
    """Converts one BGDS SSA row to a discovery catalogue row.

    ``ssa_targname`` holds the survey field, not the star, so the object name is
    ``Gaia DR3 <gdr3_id>`` when the row has an id, otherwise the ``obs_id``.

    Args:
        row: TAP result row with the columns of ``config.SSA_SELECT_COLUMNS``.
        distance_arcsec (float): Separation from the search centre in arcseconds.

    Returns:
        dict or None: Catalogue row, or ``None`` without ``accref`` or position.
    """
    accref = row_value(row, "accref")
    location = parse_ssa_location(row_value(row, "ssa_location"))
    if not accref or location is None:
        return None
    ra_deg, dec_deg = location

    obs_id = str(row_value(row, "obs_id") or "")
    gdr3_id = _optional_int(row_value(row, "gdr3_id"))
    var = _optional_int(row_value(row, "var"))
    filter_name = str(row_value(row, "ssa_bandpass") or "unknown")

    lc_key = encode_lc_key(
        config.PROVIDER_ID,
        {"accref": str(accref), "obs_id": obs_id, "gdr3_id": gdr3_id, "var": var},
    )
    catalog_row: dict[str, Any] = {
        "distance_arcsec": float(distance_arcsec),
        "ra_deg": ra_deg,
        "dec_deg": dec_deg,
        "object_name": format_gaia_source_name(gdr3_id) if gdr3_id is not None else obs_id,
        "filter_name": filter_name,
        "lc_key": lc_key,
        "t_min": row_value(row, "time_min"),
        "t_max": row_value(row, "time_max"),
        "survey": config.DISPLAY_NAME,
        FIELD_FIELD: str(row_value(row, "field") or ""),
        FIELD_VAR: "" if var is None else str(var),
    }
    n_points = row_value(row, "ssa_length")
    if n_points is not None:
        catalog_row["n_points"] = int(n_points)
    med_mag = row_value(row, "med_mag")
    if med_mag is not None:
        catalog_row["mag"] = float(med_mag)
    return catalog_row


def map_ssa_table_to_catalog(
    tap_table: Table,
    *,
    centre_ra_deg: float,
    centre_dec_deg: float,
) -> Table:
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
            row,
            distance_arcsec=centre.separation(source).to_value(u.arcsec),
        )
        if catalog_row is not None:
            rows.append(catalog_row)
    if not rows:
        return empty_catalog_table(EXTRA_COLUMNS)
    return validate_catalog_table(Table(rows), EXTRA_COLUMNS)
