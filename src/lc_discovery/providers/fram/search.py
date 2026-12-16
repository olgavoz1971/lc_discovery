"""Search of the FRAM archive by position."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.providers.fram import config
from lc_discovery.providers.fram.catalog import catalog_from_measurements
from lc_discovery.providers.fram.measurements import fetch_measurements


def search_position(ra_deg: float, dec_deg: float) -> Table:
    """Finds the bands with measurements around a position.

    The archive has no list of stars, so the search reads the measurements themselves, once for
    each of the fixed radii. Its quality cuts depend on the request: only a request with the same
    radius gives the same points as the web page of the archive.

    Args:
        ra_deg (float): Right ascension of the centre.
        dec_deg (float): Declination of the centre.

    Returns:
        astropy.table.Table: One catalogue row for each band and radius, possibly none.

    Raises:
        ValueError: The archive failed.
    """
    # The largest first: when it has nothing, the others have nothing either.
    tables = {}
    for radius in sorted(config.RADII_ARCSEC, reverse=True):
        tables[radius] = fetch_measurements(ra_deg, dec_deg, radius)
        if not len(tables[radius]):
            break
    return catalog_from_measurements(tables, ra_deg=ra_deg, dec_deg=dec_deg)
