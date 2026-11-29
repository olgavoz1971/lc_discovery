"""Map MAST/Lightkurve search rows onto the shared Discovery catalogue schema."""

from __future__ import annotations

import logging
import re
from typing import Any

import numpy as np
from astropy.table import Table

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.kepler_k2 import config
from lc_discovery.providers.kepler_k2.ids import parse_mast_target_name

logger = logging.getLogger(__name__)

_SEGMENT_PATTERN = re.compile(r"(?:Quarter|Campaign)\s+(\d+)", re.IGNORECASE)


def _cell(row, column: str):
    """Returns one search-table cell when the column exists.

    Args:
        row: Astropy table row.
        column (str): Column name.

    Returns:
        object or None: Cell value.
    """
    if column not in row.colnames:
        return None
    value = row[column]
    if value is None:
        return None
    if isinstance(value, np.ma.core.MaskedConstant) or np.ma.is_masked(value):
        return None
    if hasattr(value, "value") and not isinstance(value, (str, bytes)):
        try:
            value = value.value
        except Exception:
            pass
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and value != value:
        return None
    return value


def _float_or_none(value) -> float | None:
    """Parses a finite float.

    Args:
        value: Raw cell.

    Returns:
        float or None: Parsed value.
    """
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number:
        return None
    return number


def _segment_of(row) -> int | None:
    """Reads the quarter (Kepler) or campaign (K2) number of a search row.

    Kepler rows have no ``sequence_number``; the number is read from the ``mission`` label
    (``Kepler Quarter 04``, ``K2 Campaign 04``).

    Args:
        row: Lightkurve search table row.

    Returns:
        int or None: Quarter or campaign number.
    """
    raw = _cell(row, "sequence_number")
    if raw is not None:
        try:
            return int(raw)
        except (TypeError, ValueError):
            pass
    match = _SEGMENT_PATTERN.search(str(_cell(row, "mission") or ""))
    return int(match.group(1)) if match else None


def map_search_table_to_catalog(
    search_table: Table,
    *,
    provider_id: str,
    centre_ra_deg: float | None = None,
    centre_dec_deg: float | None = None,
) -> Table:
    """Maps a Lightkurve search table to standardised Discovery rows.

    One MAST product file is one catalogue row. Rows whose target is not a KIC or EPIC
    (for example Kepler background products named by Gaia DR3) are omitted and logged.
    For short cadence a quarter has several files; they are told apart by ``Part``.

    Args:
        search_table (astropy.table.Table): ``SearchResult.table``.
        provider_id (str): Mission slug for ``lc_key``.
        centre_ra_deg (float, optional): Cone centre RA for distance.
        centre_dec_deg (float, optional): Cone centre Dec for distance.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty).
    """
    if search_table is None or len(search_table) == 0:
        return empty_catalog_table(extra_columns=config.CATALOG_EXTRA_COLUMNS)

    mapped_rows: list[dict[str, Any]] = []
    seen: set[tuple] = set()
    for row in search_table:
        mapped = map_search_row_to_catalog_row(
            row,
            provider_id=provider_id,
            centre_ra_deg=centre_ra_deg,
            centre_dec_deg=centre_dec_deg,
        )
        if mapped is None:
            continue
        if mapped["_identity"] in seen:
            continue
        seen.add(mapped["_identity"])
        mapped_rows.append(mapped)

    groups: dict[tuple, list[dict[str, Any]]] = {}
    for mapped in mapped_rows:
        groups.setdefault(mapped["_group"], []).append(mapped)
    for members in groups.values():
        members.sort(key=lambda item: item["_file"])
        for index, mapped in enumerate(members, start=1):
            mapped[config.FIELD_PART] = str(index) if len(members) > 1 else ""

    rows = [
        {
            name: mapped[name]
            for name in (
                "distance_arcsec",
                "ra_deg",
                "dec_deg",
                "object_name",
                "filter_name",
                "lc_key",
                "filter_identifier",
                "t_min",
                "t_max",
                config.FIELD_MISSION,
                config.FIELD_SEGMENT,
                config.FIELD_PART,
                config.FIELD_EXP,
                config.FIELD_AUTHOR,
            )
            if name in mapped and mapped[name] is not np.ma.masked
        }
        for mapped in mapped_rows
    ]
    if not rows:
        return empty_catalog_table(extra_columns=config.CATALOG_EXTRA_COLUMNS)
    return validate_catalog_table(Table(rows), extra_columns=config.CATALOG_EXTRA_COLUMNS)


def map_search_row_to_catalog_row(
    row,
    *,
    provider_id: str,
    centre_ra_deg: float | None,
    centre_dec_deg: float | None,
) -> dict[str, Any] | None:
    """Maps one MAST search row to catalogue fields.

    Args:
        row: Lightkurve search table row.
        provider_id (str): Mission slug.
        centre_ra_deg (float, optional): Cone centre RA.
        centre_dec_deg (float, optional): Cone centre Dec.

    Returns:
        dict or None: Catalogue fields plus private uniqueness keys; ``None`` when the row
        cannot be identified (logged).
    """
    author = str(_cell(row, "author") or "").strip()
    target_name = _cell(row, "target_name")
    if not author:
        logger.warning("%s search row %r has no author; omitted.", config.DISPLAY_NAME, target_name)
        return None
    parsed = parse_mast_target_name(None if target_name is None else str(target_name))
    if parsed is None:
        logger.warning(
            "%s search row target %r (author %s) is not a KIC or EPIC; omitted.",
            config.DISPLAY_NAME,
            target_name,
            author,
        )
        return None
    mission, number = parsed
    project = str(_cell(row, "project") or "").strip()
    if project and project != mission:
        logger.warning(
            "%s search row %r has project %r, not %r; omitted.",
            config.DISPLAY_NAME,
            target_name,
            project,
            mission,
        )
        return None

    label = f"{target_name} author {author}"
    segment = _segment_of(row)
    exptime = _float_or_none(_cell(row, "exptime"))
    ra_val = _float_or_none(_cell(row, "s_ra"))
    dec_val = _float_or_none(_cell(row, "s_dec"))
    product_file = _cell(row, "productFilename")
    missing = [
        name
        for name, value in (
            ("quarter/campaign", segment),
            ("exptime", exptime),
            ("coordinates", None if ra_val is None or dec_val is None else True),
            ("productFilename", product_file),
        )
        if value is None
    ]
    if missing:
        logger.warning(
            "%s search row %s lacks %s; omitted.", config.DISPLAY_NAME, label, ", ".join(missing)
        )
        return None

    distance = _float_or_none(_cell(row, "distance"))
    if distance is None and centre_ra_deg is not None and centre_dec_deg is not None:
        from astropy import units as u
        from astropy.coordinates import SkyCoord

        centre = SkyCoord(ra=centre_ra_deg * u.deg, dec=centre_dec_deg * u.deg)
        target = SkyCoord(ra=ra_val * u.deg, dec=dec_val * u.deg)
        distance = float(centre.separation(target).arcsec)
    if distance is None:
        distance = 0.0

    t_min = _float_or_none(_cell(row, "t_min"))
    t_max = _float_or_none(_cell(row, "t_max"))
    payload = {
        "mission": mission,
        "id": int(number),
        "segment": int(segment),
        "author": author,
        "exptime": float(exptime),
        "product_filename": str(product_file),
    }
    return {
        "distance_arcsec": float(distance),
        "ra_deg": float(ra_val),
        "dec_deg": float(dec_val),
        "object_name": config.format_archive_name(mission, number),
        "filter_name": config.KEPLER_FILTER_NAME,
        "lc_key": encode_lc_key(provider_id, payload),
        "filter_identifier": config.KEPLER_FILTER_IDENTIFIER,
        "t_min": np.ma.masked if t_min is None else float(t_min),
        "t_max": np.ma.masked if t_max is None else float(t_max),
        config.FIELD_MISSION: mission,
        config.FIELD_SEGMENT: config.format_segment_cell(mission, int(segment)),
        config.FIELD_EXP: config.format_exp_cell(float(exptime)),
        config.FIELD_AUTHOR: author,
        "_identity": (mission, int(number), int(segment), author, float(exptime), str(product_file)),
        "_group": (mission, int(number), int(segment), author, float(exptime)),
        "_file": str(product_file),
    }
