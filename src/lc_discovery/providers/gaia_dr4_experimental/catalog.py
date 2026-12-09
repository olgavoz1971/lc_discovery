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


def _catalog_rows(source_row, *, provider_id: str) -> list[dict[str, Any]]:
    """Catalogue rows of one source: CCD (G), then transit G, BP and RP.

    Args:
        source_row: One ``gaia_source`` TAP row.
        provider_id (str): Registry slug stored in ``lc_key``.

    Returns:
        list[dict]: Catalogue rows (empty when the row lacks id or position).
    """
    source_id = _row_value(source_row, "source_id")
    ra_val = _row_value(source_row, "ra")
    dec_val = _row_value(source_row, "dec")
    if source_id is None or ra_val is None or dec_val is None:
        return []
    # distance_arcsec: from the cone query (at J2017.5, or at the centre
    # epoch when one was given); 0 for an id lookup.
    distance = _row_value(source_row, "distance_arcsec")
    mean_mag = _row_value(source_row, "phot_g_mean_mag")
    object_class = _row_value(source_row, config.CLASSIFIER_CLASS_COLUMN)

    variants = [(config.SAMPLING_CCD, "G")] + [(config.SAMPLING_TRANSIT, code) for code in config.TRANSIT_BAND_CODES]
    rows = []
    for sampling, band_code in variants:
        band = config.GAIA_DR4_BANDS[band_code]
        payload = {"source_id": str(source_id), "sampling": sampling}
        if sampling == config.SAMPLING_TRANSIT:
            payload["band"] = band_code
        payload.update({"ra_deg": float(ra_val), "dec_deg": float(dec_val)})
        row: dict[str, Any] = {
            "distance_arcsec": float(distance) if distance is not None else 0.0,
            "ra_deg": float(ra_val),
            "dec_deg": float(dec_val),
            "object_name": format_gaia_source_name(source_id),
            "filter_name": band.filter_name,
            "lc_key": encode_lc_key(provider_id, payload),
            "survey": config.GAIA_SURVEY,
            "provider_note": config.PROVIDER_NOTE,
            config.FIELD_SAMPLING: config.SAMPLING_LABELS[sampling],
        }
        # n_points is a rough estimate from vari_summary (see
        # config.N_POINTS_ESTIMATE_COLUMNS): observations selected for the
        # variability analysis, at most the rows issued. Empty without one.
        n_points = _row_value(source_row, config.N_POINTS_ESTIMATE_COLUMNS[(sampling, band_code)])
        if n_points is not None:
            row["n_points"] = int(n_points)
        # phot_g_mean_mag is a G value: on G rows only.
        if mean_mag is not None and band_code == "G":
            row["mag"] = float(mean_mag)
        if object_class is not None and str(object_class).strip():
            row["object_class"] = str(object_class).strip()
        rows.append(row)
    return rows


def map_source_table_to_catalog(source_table: Table, *, provider_id: str) -> Table:
    """Expands each ``gaia_source`` row into its catalogue rows (CCD G; transit G, BP, RP).

    Args:
        source_table (astropy.table.Table): ``gaia_source`` TAP result rows.
        provider_id (str): Registry slug stored in ``lc_key``.

    Returns:
        astropy.table.Table: Validated catalogue table (possibly empty).
    """
    rows: list[dict[str, Any]] = []
    for source_row in source_table:
        rows.extend(_catalog_rows(source_row, provider_id=provider_id))

    if not rows:
        return empty_catalog_table(config.CATALOG_EXTRA_COLUMNS)
    return validate_catalog_table(Table(rows), extra_columns=config.CATALOG_EXTRA_COLUMNS)


def merge_cone_details(
    cone_table: Table,
    *,
    epoch_photometry_ids,
    classifier_table: Table | None,
    vari_summary_table: Table | None,
) -> Table:
    """Joins the per-id lookups onto the cone rows, as one source table.

    Keeps the cone's order (nearest first) and only the sources with epoch
    photometry. A source missing from the classifier or ``vari_summary``
    lookup gets masked values there, as the LEFT JOINs of the id lookup give.

    Args:
        cone_table (astropy.table.Table): ``adql_gaia_source_cone`` rows.
        epoch_photometry_ids (Iterable[int]): Ids with ``has_epoch_photometry``.
        classifier_table (astropy.table.Table, optional): ``source_id`` and the class column.
        vari_summary_table (astropy.table.Table, optional): ``source_id`` and
            the count columns; ``None`` when n_points is switched off (no
            count columns are added).

    Returns:
        astropy.table.Table: Source rows for ``map_source_table_to_catalog``.
    """
    keep_ids = {int(source_id) for source_id in epoch_photometry_ids}
    keep = [int(source_id) in keep_ids for source_id in cone_table["source_id"]]
    sources = Table(cone_table[np.asarray(keep, dtype=bool)], masked=True, copy=True)
    ids = [int(source_id) for source_id in sources["source_id"]]

    def add_columns(lookup: Table | None, columns, dtype) -> None:
        by_id = {}
        if lookup is not None:
            for row in lookup:
                by_id[int(row["source_id"])] = row
        for column in columns:
            values, mask = [], []
            for source_id in ids:
                value = _row_value(by_id[source_id], column) if source_id in by_id else None
                values.append(value if value is not None else dtype())
                mask.append(value is None)
            sources[column] = np.ma.masked_array(np.asarray(values, dtype=dtype), mask=mask)

    add_columns(classifier_table, [config.CLASSIFIER_CLASS_COLUMN], str)
    if vari_summary_table is not None:
        add_columns(vari_summary_table, list(config.N_POINTS_ESTIMATE_COLUMNS.values()), int)
    return sources
