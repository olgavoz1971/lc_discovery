"""Map Gaia DR4 ``gaia_source`` TAP rows onto the discovery catalogue schema."""

from __future__ import annotations

from typing import Any

import numpy as np
from astropy.table import Table

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.gaia_dr4_experimental import config
from lc_discovery.shared.gaia_dr4_source_id import format_gaia_source_name


def _row_value(row, column: str):
    """Returns one TAP row value, or ``None`` when absent, empty or masked.

    Args:
        row: Astropy table row.
        column (str): Column name.

    Returns:
        object or None: Cell value.
    """
    if column not in row.colnames:
        return None
    value = row[column]
    if value is np.ma.masked or value is None or value == "":
        return None
    if isinstance(value, np.generic):
        value = value.item()
    return value


def map_source_table_to_catalog(source_table: Table, *, provider_id: str) -> Table:
    """Expands each ``gaia_source`` row into one catalogue row per sampling.

    Args:
        source_table (astropy.table.Table): ``gaia_source`` TAP result rows.
        provider_id (str): Registry slug stored in ``lc_key``.

    Returns:
        astropy.table.Table: Validated catalogue table (possibly empty).
    """
    rows: list[dict[str, Any]] = []
    for source_row in source_table:
        source_id = _row_value(source_row, "source_id")
        ra_val = _row_value(source_row, "ra")
        dec_val = _row_value(source_row, "dec")
        if source_id is None or ra_val is None or dec_val is None:
            continue
        mean_mag = _row_value(source_row, "phot_g_mean_mag")
        object_class = _row_value(source_row, config.CLASSIFIER_CLASS_COLUMN)

        for sampling, label in config.SAMPLING_LABELS.items():
            row: dict[str, Any] = {
                "distance_arcsec": 0.0,
                "ra_deg": float(ra_val),
                "dec_deg": float(dec_val),
                "object_name": format_gaia_source_name(source_id),
                "filter_name": config.FILTER_NAME,
                "lc_key": encode_lc_key(
                    provider_id,
                    {
                        "source_id": str(source_id),
                        "sampling": sampling,
                        "ra_deg": float(ra_val),
                        "dec_deg": float(dec_val),
                    },
                ),
                "survey": config.GAIA_SURVEY,
                "provider_note": config.PROVIDER_NOTE,
                config.FIELD_SAMPLING: label,
            }
            if mean_mag is not None:
                row["mag"] = float(mean_mag)
            if object_class is not None and str(object_class).strip():
                row["object_class"] = str(object_class).strip()
            rows.append(row)

    if not rows:
        return empty_catalog_table(config.CATALOG_EXTRA_COLUMNS)
    return validate_catalog_table(Table(rows), extra_columns=config.CATALOG_EXTRA_COLUMNS)
