"""Catalogue rows and ``lc_key`` of the FRAM plugin: one row for each band."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy.table import Table

from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.fram import config
from lc_discovery.providers.fram.measurements import check_radius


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


def _note(rows: Table, radius_arcsec: float) -> str:
    """Writes the note of a band."""
    target = rows["is_target"] == 1
    good = np.ma.filled(rows["good"], False).astype(bool)
    cameras = sorted({f"{site}/{ccd}" for site, ccd in zip(rows["site"], rows["ccd"], strict=True)})
    return (
        f"All measurements within {radius_arcsec:g} arcsec of the searched position; the archive has "
        f"no star list, so the position is yours. {int(target.sum())} of {len(rows)} are probably the "
        f"nearest star (is_target = 1), {int((target & good).sum())} of them pass the quality cuts of "
        f"the archive. mag is the median of the is_target points. Cameras: {', '.join(cameras)}; they "
        "can differ by tenths of a magnitude."
    )


def catalog_from_measurements(
    table: Table, *, ra_deg: float, dec_deg: float, radius_arcsec: float
) -> Table:
    """Makes one catalogue row for each band.

    Args:
        table (astropy.table.Table): Result of ``fetch_measurements``.
        ra_deg (float): Searched right ascension.
        dec_deg (float): Searched declination.
        radius_arcsec (float): Searched radius.

    Returns:
        astropy.table.Table: Validated catalogue (possibly empty).
    """
    bands = np.array([str(value) for value in table["filter"]], dtype=object)
    known = list(config.BANDS)
    rows = []
    for band in sorted(set(bands), key=lambda item: (item not in known, item)):
        part = table[bands == band]
        row = {
            "distance_arcsec": 0.0,
            "ra_deg": ra_deg,
            "dec_deg": dec_deg,
            "object_name": f"FRAM {ra_deg:.5f} {dec_deg:+.5f}",
            "filter_name": band,
            "filter_identifier": config.BANDS.get(band) or "",
            "lc_key": encode_lc_key(
                config.PROVIDER_ID,
                {"ra": ra_deg, "dec": dec_deg, "radius": radius_arcsec, "band": band},
            ),
            "t_min": float(np.min(part["mjd"])),
            "t_max": float(np.max(part["mjd"])),
            "n_points": len(part),
            "survey": config.SURVEY,
            "provider_note": _note(part, radius_arcsec),
        }
        mags = np.ma.filled(part["mag"][part["is_target"] == 1], np.nan).astype(float)
        mags = mags[np.isfinite(mags)]
        row["mag"] = float(np.median(mags)) if len(mags) else np.nan
        rows.append(row)
    if not rows:
        return empty_catalog_table()
    catalog = Table(rows)
    catalog["mag"] = np.ma.masked_invalid(catalog["mag"])
    return validate_catalog_table(catalog)
