"""Download one Kepler or K2 archive light curve identified by its MAST product file."""

from __future__ import annotations

import logging

import numpy as np

from lc_discovery.providers.kepler_k2 import archive_cache, config
from lc_discovery.providers.kepler_k2.mast_search import _import_lightkurve
from lc_discovery.providers.kepler_k2.mast_timeout import call_with_timeout

logger = logging.getLogger(__name__)


def _unique_search_result(*, mission: str, number: int, author: str, product_filename: str):
    """Searches MAST for the unique product file with the given identity.

    Args:
        mission (str): ``Kepler`` or ``K2``.
        number (int): KIC or EPIC number.
        author (str): Pipeline author tag.
        product_filename (str): MAST ``productFilename`` of the file.

    Returns:
        lightkurve.SearchResult: One-row result.

    Raises:
        ValueError: When no product or more than one product matches.
        ArchiveUnreachableError: When MAST does not answer.
    """
    lk = _import_lightkurve()
    target = config.format_archive_name(mission, number)
    result = call_with_timeout(lk.search_lightcurve, target, mission=mission, author=author)
    if result is None or len(result) == 0:
        raise ValueError(f"{config.DISPLAY_NAME}: no {author} product for {target}.")
    names = np.asarray([str(name) for name in result.table["productFilename"]])
    hits = np.flatnonzero(names == str(product_filename))
    if len(hits) == 0:
        raise ValueError(
            f"{config.DISPLAY_NAME}: no product file {product_filename} for {target} author {author}."
        )
    if len(hits) > 1:
        raise ValueError(
            f"{config.DISPLAY_NAME}: {len(hits)} products named {product_filename} for {target} "
            f"author {author}; expected one."
        )
    return result[int(hits[0])]


def download_archive_product(
    *, mission: str, number: int, author: str, product_filename: str, search_result=None
):
    """Obtains one readable archive light curve and its FITS pointer.

    The shared Lightkurve cache is used; a truncated cached file is purged and downloaded
    once more.

    Args:
        mission (str): ``Kepler`` or ``K2``.
        number (int): KIC or EPIC number.
        author (str): Pipeline author tag.
        product_filename (str): MAST ``productFilename`` of the file.
        search_result (optional): One-row Lightkurve ``SearchResult`` of this product.
            When omitted, MAST is searched.

    Returns:
        tuple: ``(lightkurve LightCurve, pointer dict)``.

    Raises:
        ValueError: When the product is missing, not unique, or unreadable.
    """
    logger.info(
        "%s fetch %s mission=%s author=%s file=%s",
        config.DISPLAY_NAME,
        config.format_archive_name(mission, number),
        mission,
        author,
        product_filename,
    )
    if search_result is None:
        search_result = _unique_search_result(
            mission=mission, number=number, author=author, product_filename=product_filename
        )
    elif len(search_result) != 1:
        raise ValueError(
            f"{config.DISPLAY_NAME}: expected a one-row search result, got {len(search_result)} rows."
        )
    return archive_cache.read_with_repair(search_result, author=author)


def redownload_archive_product(
    *, mission: str, number: int, author: str, product_filename: str, search_result=None
):
    """Purges the cached FITS of one product and fetches it again from MAST.

    Args:
        mission (str): ``Kepler`` or ``K2``.
        number (int): KIC or EPIC number.
        author (str): Pipeline author tag.
        product_filename (str): MAST ``productFilename`` of the file.
        search_result (optional): One-row Lightkurve ``SearchResult``.

    Returns:
        tuple: ``(was_purged bool, lightkurve LightCurve, pointer dict)``.

    Raises:
        ValueError: As for ``download_archive_product``.
    """
    if search_result is None:
        search_result = _unique_search_result(
            mission=mission, number=number, author=author, product_filename=product_filename
        )
    was_purged = archive_cache.purge(archive_cache.product_pointer(search_result))
    lc, pointer = archive_cache.read_with_repair(search_result, author=author)
    return was_purged, lc, pointer


def purge_archive_product(
    *, mission: str, number: int, author: str, product_filename: str, search_result=None
) -> bool:
    """Deletes the cached FITS of one product without downloading it again.

    Args:
        mission (str): ``Kepler`` or ``K2``.
        number (int): KIC or EPIC number.
        author (str): Pipeline author tag.
        product_filename (str): MAST ``productFilename`` of the file.
        search_result (optional): One-row Lightkurve ``SearchResult``.

    Returns:
        bool: True when a file was deleted, False when none was cached.

    Raises:
        ValueError: When the product is missing or not unique.
    """
    if search_result is None:
        search_result = _unique_search_result(
            mission=mission, number=number, author=author, product_filename=product_filename
        )
    return archive_cache.purge(archive_cache.product_pointer(search_result))
