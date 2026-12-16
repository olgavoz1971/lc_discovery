"""Catalogue rows and ``lc_key`` of the SuperWASP plugin."""

from __future__ import annotations

from typing import Any

from astropy.table import Table
from astropy.time import Time

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.superwasp_dr1 import config
from lc_discovery.providers.superwasp_dr1.search import WaspObject

_FILTER_START_MJD = float(Time(config.FILTER_START, scale="utc").mjd)

BLEND_NOTE = (
    "WASP pixels are 13.7 arcsec wide, so a close neighbour can add its light to this "
    "light curve."
)
SPLIT_NOTE = (
    "This object has {n_points} points in all, from 2004 (no filter) and from later years "
    "(with a filter), issued as two light curves. The archive does not say how many points "
    "each one has."
)


def series_lc_key(name: str, series: config.WaspSeries) -> str:
    """Builds the key of one object and series.

    Args:
        name (str): Archive name of the object.
        series (config.WaspSeries): ``config.UNFILTERED`` or ``config.FILTERED``.

    Returns:
        str: Serialised key.
    """
    return encode_lc_key(config.PROVIDER_ID, {"object": name, "series": series.code})


def read_key_payload(payload: dict) -> tuple[str, config.WaspSeries]:
    """Reads the object and the series from a key.

    Args:
        payload (dict): Decoded ``lc_key`` payload.

    Returns:
        tuple[str, config.WaspSeries]: Archive name and series.

    Raises:
        ValueError: The key is incomplete.
    """
    name = str(payload.get("object") or "")
    series = config.SERIES_BY_CODE.get(payload.get("series"))
    if not name or series is None:
        raise ValueError(f"{config.DISPLAY_NAME}: incomplete light curve key.")
    return name, series


def _object_rows(item: WaspObject) -> list[dict[str, Any]]:
    """Returns one row for each series the dates of an object allow."""
    common = {
        "distance_arcsec": item.distance_arcsec,
        "ra_deg": item.ra_deg,
        "dec_deg": item.dec_deg,
        "object_name": item.name,
        "survey": config.SURVEY,
        "provider_note": BLEND_NOTE,
    }
    if item.mag is not None:
        common["mag"] = item.mag

    def row(series: config.WaspSeries, **extra: Any) -> dict[str, Any]:
        identifier = {"filter_identifier": series.filter_identifier} if series.filter_identifier else {}
        return {
            **common,
            "filter_name": series.filter_name,
            "lc_key": series_lc_key(item.name, series),
            **identifier,
            **extra,
        }

    if item.start_mjd < _FILTER_START_MJD <= item.stop_mjd:
        # Only the outer dates are known here; the inner ones and the two counts are not.
        note = f"{SPLIT_NOTE.format(n_points=item.n_points)} {BLEND_NOTE}"
        return [
            row(config.UNFILTERED, t_min=item.start_mjd, provider_note=note),
            row(config.FILTERED, t_max=item.stop_mjd, provider_note=note),
        ]
    series = config.UNFILTERED if item.stop_mjd < _FILTER_START_MJD else config.FILTERED
    return [row(series, t_min=item.start_mjd, t_max=item.stop_mjd, n_points=item.n_points)]


def catalog_from_objects(objects: list[WaspObject]) -> Table:
    """Turns the found objects into catalogue rows.

    Args:
        objects (list[WaspObject]): Objects sorted by distance.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty).
    """
    rows = [row for item in objects for row in _object_rows(item)]
    if not rows:
        return empty_catalog_table()
    # Table(list of dicts) takes its columns from every row; absent cells are masked.
    return validate_catalog_table(Table(rows))
