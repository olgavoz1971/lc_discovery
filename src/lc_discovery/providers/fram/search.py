"""Search of the FRAM archive by position."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.providers.fram.catalog import catalog_from_measurements
from lc_discovery.providers.fram.measurements import fetch_measurements


def search_position(ra_deg: float, dec_deg: float, radius_arcsec: float) -> Table:
    """Finds the bands with measurements around a position.

    The archive has no list of stars, so the search reads the measurements themselves.

    Args:
        ra_deg (float): Right ascension of the centre.
        dec_deg (float): Declination of the centre.
        radius_arcsec (float): Radius.

    Returns:
        astropy.table.Table: One catalogue row for each band, possibly none.

    Raises:
        ValueError: The radius is not allowed, or the archive failed.
    """
    table = fetch_measurements(ra_deg, dec_deg, radius_arcsec)
    return catalog_from_measurements(
        table, ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
    )
