"""Lightkurve MAST search for Kepler and K2 archive products."""

from __future__ import annotations

import logging

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from lc_discovery.providers.kepler_k2 import config
from lc_discovery.providers.kepler_k2.mast_timeout import call_with_timeout

logger = logging.getLogger(__name__)


def _import_lightkurve():
    """Imports Lightkurve on demand.

    Returns:
        module: The ``lightkurve`` module.

    Raises:
        ImportError: When the optional ``kepler_k2`` extra is not installed.
    """
    try:
        import lightkurve as lk
    except ImportError as exc:
        raise ImportError(
            f"{config.DISPLAY_NAME} requires the optional extra 'kepler_k2' "
            "(pip install 'lc_discovery[kepler_k2]')."
        ) from exc
    return lk


def search_by_id(mission: str, number: int) -> Table:
    """Searches MAST for all light curves of one KIC or EPIC.

    Args:
        mission (str): ``Kepler`` (KIC) or ``K2`` (EPIC).
        number (int): KIC or EPIC number.

    Returns:
        astropy.table.Table: Lightkurve ``SearchResult.table`` (possibly empty).

    Raises:
        ArchiveUnreachableError: When MAST does not answer.
    """
    lk = _import_lightkurve()
    target = config.format_archive_name(mission, number)
    logger.info("%s MAST search target=%s mission=%s", config.DISPLAY_NAME, target, mission)
    result = call_with_timeout(lk.search_lightcurve, target, mission=mission)
    table = result.table if result is not None else Table()
    logger.info("%s MAST returned %s product(s) for %s", config.DISPLAY_NAME, len(table), target)
    return table


def search_cone(ra_deg: float, dec_deg: float, radius_arcsec: float) -> Table:
    """Searches MAST for Kepler and K2 light curves in a cone.

    All products in the cone are returned. The closest target is not selected.

    Args:
        ra_deg (float): ICRS right ascension in degrees.
        dec_deg (float): ICRS declination in degrees.
        radius_arcsec (float): Cone radius in arcseconds.

    Returns:
        astropy.table.Table: Lightkurve ``SearchResult.table`` (possibly empty).

    Raises:
        ArchiveUnreachableError: When MAST does not answer.
    """
    lk = _import_lightkurve()
    coord = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg)
    radius = radius_arcsec * u.arcsec
    logger.info(
        "%s MAST cone ra=%s dec=%s radius_arcsec=%s",
        config.DISPLAY_NAME,
        ra_deg,
        dec_deg,
        radius_arcsec,
    )
    result = call_with_timeout(
        lk.search_lightcurve,
        coord,
        radius=radius,
        mission=(config.MISSION_KEPLER, config.MISSION_K2),
    )
    table = result.table if result is not None else Table()
    logger.info("%s MAST cone returned %s product(s)", config.DISPLAY_NAME, len(table))
    return table
