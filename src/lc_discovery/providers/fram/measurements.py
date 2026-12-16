"""Reading of the measurements around a position, and the choice of those that are issued."""

from __future__ import annotations

from io import BytesIO

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.providers.fram import config
from lc_discovery.providers.fram.client import download

# The columns of the archive, in its order (2026-12-16).
COLUMNS = (
    "mjd", "time", "site", "ccd", "filter", "mag", "magerr", "ra", "dec", "flags", "fwhm",
    "std", "nstars", "color_term", "image_id", "night", "good",
)  # fmt: skip


def check_radius(radius_arcsec: float) -> float:
    """Checks the radius of a light curve.

    Args:
        radius_arcsec (float): Radius in arcseconds.

    Returns:
        float: The same radius.

    Raises:
        ValueError: It is not one of ``config.RADII_ARCSEC``.
    """
    if radius_arcsec not in config.RADII_ARCSEC:
        known = " or ".join(f"{radius:g}" for radius in config.RADII_ARCSEC)
        raise ValueError(f"{config.DISPLAY_NAME}: the radius must be {known} arcsec.")
    return radius_arcsec


def pixel_scale(site: str, camera: str) -> float:
    """Finds the pixel size of a camera.

    Args:
        site (str): Site of the archive, for example ``cta-n``.
        camera (str): Camera of the archive, for example ``WF0``.

    Returns:
        float: Arcseconds in a pixel; the coarsest known value for an unknown camera.
    """
    letters = "".join(char for char in camera if char.isalpha())
    return config.PIXEL_SCALE_ARCSEC.get((site, letters), config.UNKNOWN_PIXEL_SCALE_ARCSEC)


def _is_target(table: Table) -> np.ndarray:
    """Marks the measurements that are probably the star at the centre.

    Such a measurement is within ``config.MATCH_PIXELS`` pixels of its camera from the centre,
    and no other measurement of the same frame is nearer. The rule is from lcserver.
    """
    distance = np.asarray(table["distance_arcsec"])
    limits = [
        config.MATCH_PIXELS * pixel_scale(str(site), str(camera))
        for site, camera in zip(table["site"], table["ccd"], strict=True)
    ]
    target = distance <= np.array(limits, dtype=float)
    # A measurement whose frame is not known cannot be compared with others.
    frames = np.asarray(np.ma.filled(table["image_id"], -1))
    seen = set()
    for index in np.argsort(distance, kind="stable"):
        if frames[index] < 0:
            continue
        if frames[index] in seen:
            target[index] = False
        seen.add(frames[index])
    return target


def read_measurements(content: bytes, *, ra_deg: float, dec_deg: float, url: str) -> Table:
    """Reads the VOTable of the archive.

    Args:
        content (bytes): VOTable.
        ra_deg (float): Centre of the request.
        dec_deg (float): Centre of the request.
        url (str): Address of the answer, for error messages.

    Returns:
        astropy.table.Table: Every row and column of the archive, unchanged, with two more
        columns: ``distance_arcsec`` and ``is_target`` (0 or 1).

    Raises:
        ProviderResponseFormatError: It is not the expected VOTable.
    """
    try:
        table = Table.read(BytesIO(content), format="votable")
        missing = [name for name in COLUMNS if name not in table.colnames]
        if missing:
            raise ValueError(f"missing columns {missing}")
        if len(table):
            measured = SkyCoord(
                *(np.asarray(np.ma.filled(table[name], np.nan)) for name in ("ra", "dec")), unit=u.deg
            )
            centre = SkyCoord(ra_deg * u.deg, dec_deg * u.deg)
            table["distance_arcsec"] = centre.separation(measured).arcsec
        else:
            table["distance_arcsec"] = np.array([], dtype=float)
    except Exception as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the answer of the archive has an unexpected form ({exc}).",
            url=url,
            cause=exc,
        ) from exc
    table["is_target"] = _is_target(table).astype(np.int16)
    return table


def fetch_measurements(ra_deg: float, dec_deg: float, radius_arcsec: float) -> Table:
    """Downloads every measurement around a position, in all bands.

    Args:
        ra_deg (float): Right ascension of the centre.
        dec_deg (float): Declination of the centre.
        radius_arcsec (float): Radius.

    Returns:
        astropy.table.Table: See ``read_measurements``; possibly empty.

    Raises:
        ValueError: The radius is not allowed, or the archive failed.
    """
    response = download(ra_deg, dec_deg, check_radius(radius_arcsec))
    return read_measurements(response.content, ra_deg=ra_deg, dec_deg=dec_deg, url=response.url)


def clean(table: Table) -> Table:
    """Keeps the measurements that are issued: good ones of the probable star.

    Args:
        table (astropy.table.Table): Result of ``read_measurements``, or a part of it.

    Returns:
        astropy.table.Table: Rows with ``good`` and ``is_target``.
    """
    good = np.asarray(np.ma.filled(table["good"], False)).astype(bool)
    return table[good & (np.asarray(table["is_target"]) == 1)]


def of_band(table: Table, band: str) -> Table:
    """Returns the rows of one band.

    Args:
        table (astropy.table.Table): Result of ``read_measurements``.
        band (str): Band of the archive.

    Returns:
        astropy.table.Table: Rows, possibly none.
    """
    return table[np.array([str(value) == band for value in table["filter"]], dtype=bool)]
