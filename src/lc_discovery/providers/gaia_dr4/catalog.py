"""Map Gaia DR4 ``gaia_source`` TAP rows onto the discovery catalogue schema."""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.gaia_dr4 import config
from lc_discovery.shared.gaia_dr4_source_id import format_gaia_source_name

logger = logging.getLogger(__name__)


def _row_value(row, column: str):
    """Returns one TAP row value when the column exists.

    Args:
        row: Astropy table row.
        column (str): Column name.

    Returns:
        object or None: Cell value, or ``None`` when absent or masked.
    """
    if column not in row.colnames:
        return None
    value = row[column]
    if value is None or value == "":
        return None
    if isinstance(value, np.generic):
        value = value.item()
    if value is np.ma.masked:
        return None
    return value


def map_source_table_to_catalog(
    source_table: Table,
    *,
    provider_id: str,
    centre_ra_deg: float | None = None,
    centre_dec_deg: float | None = None,
) -> Table:
    """Expands ``gaia_source`` rows into three catalogue rows each (G, BP, RP).

    Epoch photometry itself is not queried here; discovery is a single
    lightweight ``gaia_source`` lookup, the same split as the DR3 providers.

    Args:
        source_table (astropy.table.Table): ``gaia_source`` TAP result rows.
        provider_id (str): Registry slug stored in ``lc_key``.
        centre_ra_deg (float, optional): Search centre right ascension in
            degrees, for the distance column. ``None`` for a direct id lookup.
        centre_dec_deg (float, optional): Search centre declination in
            degrees, for the distance column. ``None`` for a direct id lookup.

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

        if centre_ra_deg is not None and centre_dec_deg is not None:
            centre = SkyCoord(ra=centre_ra_deg * u.deg, dec=centre_dec_deg * u.deg)
            target = SkyCoord(ra=float(ra_val) * u.deg, dec=float(dec_val) * u.deg)
            distance_arcsec = float(centre.separation(target).arcsec)
        else:
            distance_arcsec = 0.0

        object_name = format_gaia_source_name(source_id)
        mean_mag = _row_value(source_row, "phot_g_mean_mag")
        object_class = _row_value(source_row, config.CLASSIFIER_CLASS_COLUMN)

        for band in config.GAIA_DR4_BANDS:
            lc_key = encode_lc_key(
                provider_id,
                {
                    "source_id": str(source_id),
                    "band": band.band_code,
                    "filter_name": band.filter_name,
                    "ra_deg": float(ra_val),
                    "dec_deg": float(dec_val),
                },
            )
            catalog_row: dict[str, Any] = {
                "distance_arcsec": distance_arcsec,
                "ra_deg": float(ra_val),
                "dec_deg": float(dec_val),
                "object_name": object_name,
                "filter_name": band.filter_name,
                "lc_key": lc_key,
                "filter_identifier": band.filter_identifier,
                "survey": config.GAIA_SURVEY,
                "provider_note": config.N_POINTS_PROVIDER_NOTE,
            }
            if mean_mag is not None and band.band_code == "G":
                try:
                    catalog_row["mag"] = float(mean_mag)
                except (TypeError, ValueError):
                    pass
            if object_class is not None and str(object_class).strip():
                catalog_row["object_class"] = str(object_class).strip()
            rows.append(catalog_row)

    if not rows:
        return empty_catalog_table()

    return validate_catalog_table(Table(rows))
