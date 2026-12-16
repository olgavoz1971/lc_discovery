"""Catalogue rows and ``lc_key`` of the FRAM plugin: one row for each band and radius."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy.table import Table

from lc_discovery.catalog_schema import (
    CatalogExtraColumn,
    empty_catalog_table,
    validate_catalog_table,
)
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.fram import config
from lc_discovery.providers.fram.measurements import check_radius, clean, of_band

EXTRA_COLUMNS = (CatalogExtraColumn(field="radius", header="Radius", width=72),)


@dataclass(frozen=True)
class FramRequest:
    """What a light curve is made of.

    Attributes:
        ra_deg (float): Right ascension of the centre.
        dec_deg (float): Declination of the centre.
        radius_arcsec (float): Radius.
        band (str): Band of the archive, for example ``V``.
    """

    ra_deg: float
    dec_deg: float
    radius_arcsec: float
    band: str


def read_key_payload(payload: dict) -> FramRequest:
    """Reads the request from a key.

    Args:
        payload (dict): Decoded ``lc_key`` payload.

    Returns:
        FramRequest: Position, radius and band.

    Raises:
        ValueError: The key is incomplete or its radius is not allowed.
    """
    try:
        request = FramRequest(
            ra_deg=float(payload["ra"]),
            dec_deg=float(payload["dec"]),
            radius_arcsec=float(payload["radius"]),
            band=str(payload["band"]),
        )
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"{config.DISPLAY_NAME}: incomplete light curve key.") from exc
    check_radius(request.radius_arcsec)
    return request


def _note(rows: Table, n_archive: int, radius_arcsec: float) -> str:
    """Writes the note of a row."""
    cameras = sorted({f"{site}/{ccd}" for site, ccd in zip(rows["site"], rows["ccd"], strict=True)})
    return (
        f"Measurements within {radius_arcsec:g} arcsec of the searched position; the archive has no star "
        "list, so the position is yours, and the radius is fixed, not the one of the search. "
        f"{len(rows)} of {n_archive} measurements are given: "
        "those that pass the quality cuts of the archive and are probably the star. mag is their median. "
        f"Cameras: {', '.join(cameras)}."
    )


def catalog_from_measurements(tables: dict[float, Table], *, ra_deg: float, dec_deg: float) -> Table:
    """Makes one catalogue row for each band and radius.

    A band without a single clean measurement has no row.

    Args:
        tables (dict[float, astropy.table.Table]): Radius in arcseconds to the result of
            ``fetch_measurements`` with it.
        ra_deg (float): Searched right ascension.
        dec_deg (float): Searched declination.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty), by band, small radius first.
    """
    known = list(config.BANDS)
    bands = {str(value) for table in tables.values() for value in table["filter"]}
    rows = []
    for band in sorted(bands, key=lambda item: (item not in known, item)):
        for radius, table in sorted(tables.items()):
            archive = of_band(table, band)
            part = clean(archive)
            if not len(part):
                continue
            rows.append(
                {
                    "distance_arcsec": 0.0,
                    "ra_deg": ra_deg,
                    "dec_deg": dec_deg,
                    "object_name": f"FRAM {ra_deg:.5f} {dec_deg:+.5f}",
                    "filter_name": band,
                    "filter_identifier": config.BANDS.get(band) or "",
                    "lc_key": encode_lc_key(
                        config.PROVIDER_ID,
                        {"ra": ra_deg, "dec": dec_deg, "radius": radius, "band": band},
                    ),
                    "t_min": float(np.min(part["mjd"])),
                    "t_max": float(np.max(part["mjd"])),
                    "n_points": len(part),
                    "mag": float(np.median(np.asarray(part["mag"]))),
                    "survey": config.SURVEY,
                    "provider_note": _note(part, len(archive), radius),
                    "radius": config.RADII_ARCSEC[radius],
                }
            )
    if not rows:
        return empty_catalog_table(EXTRA_COLUMNS)
    return validate_catalog_table(Table(rows), EXTRA_COLUMNS)
