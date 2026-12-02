"""Gaia Archive DataLink client: discover and download one source's epoch photometry.

Gaia DR4 epoch photometry is served only through the IVOA DataLink protocol,
not through a plain TAP ``SELECT`` (unlike DR3, which some mirrors expose
directly on TAP). The parameter names and base URLs here come from ESA's
published "programmatic access" documentation, which already names Gaia DR4
as the current release; see ``config.py`` for what is confirmed and what is
still TO CONFIRM (notably the exact ``RETRIEVAL_TYPE`` string).
"""

from __future__ import annotations

import io
import logging

import requests
from astropy.io.votable import parse as parse_votable
from astropy.table import Table

from lc_discovery.providers.gaia_dr4 import config

logger = logging.getLogger(__name__)

_DEFAULT_TIMEOUT_SEC = 60


def build_links_url(source_id: int | str) -> str:
    """Builds the DataLink ``links`` discovery URL for one Gaia source.

    Args:
        source_id (int or str): Gaia DR4 source identifier.

    Returns:
        str: Absolute URL requesting the available-products VOTable.
    """
    return (
        f"{config.DATALINK_LINKS_URL}"
        f"?ID=Gaia+DR4+{source_id}"
        f"&RELEASE={config.DATALINK_RELEASE.replace(' ', '+')}"
    )


def fetch_links_table(
    source_id: int | str,
    *,
    timeout_sec: float = _DEFAULT_TIMEOUT_SEC,
) -> Table:
    """Downloads and parses the DataLink ``links`` VOTable for one source.

    Args:
        source_id (int or str): Gaia DR4 source identifier.
        timeout_sec (float): Network read timeout in seconds.

    Returns:
        astropy.table.Table: One row per product DataLink advertises for
        this source (columns such as ``access_url``, ``description``,
        ``semantics``, ``content_type`` per the IVOA DataLink standard).

    Raises:
        ValueError: When the request fails or the response is not a parseable VOTable.
    """
    url = build_links_url(source_id)
    try:
        response = requests.get(url, timeout=timeout_sec)
        response.raise_for_status()
    except requests.RequestException as exc:
        raise ValueError(
            f"{config.DISPLAY_NAME}: DataLink links request failed for source_id "
            f"{source_id}: {exc}"
        ) from exc

    try:
        votable = parse_votable(io.BytesIO(response.content), verify="ignore")
        table = votable.get_first_table().to_table()
    except Exception as exc:
        raise ValueError(
            f"{config.DISPLAY_NAME}: could not parse DataLink links response for "
            f"source_id {source_id} as a VOTable: {exc}"
        ) from exc

    logger.info(
        "%s DataLink links source_id=%s nrows=%s",
        config.DISPLAY_NAME,
        source_id,
        len(table),
    )
    return table


def pick_epoch_photometry_access_url(links_table: Table, *, source_id: int | str) -> str:
    """Selects the FoV-level ``epoch_photometry`` product's ``access_url``.

    Matching is by substring on ``description``/``semantics``/``content_type``
    (case-insensitive), since the exact DataLink vocabulary term Gaia DR4 uses
    for epoch photometry is not yet confirmed (see ``config.py``).

    DR4 advertises at least two different epoch-photometry products per
    source - confirmed 2026-12-02 by downloading both for the same
    ``source_id``: the FoV-level ``epoch_photometry`` (one row per transit,
    G+BP+RP combined, scalar columns) and the CCD-level
    ``epoch_photometry_ccd`` (G only, SM scalar plus AF arrays of up to 9
    per transit - see ``docs/providers/gaia_dr4/todo.md``). A bare substring
    match on ``"epoch_photometry"`` matches both, so this function prefers a
    row whose matching text does **not** also contain ``"ccd"`` - i.e. the
    simpler, three-band FoV-level product, which is the one this provider's
    catalogue shape (one row per band, not per CCD) expects. The CCD-level
    product is not currently reachable through this function; a future
    high-cadence option would need its own picker.

    Args:
        links_table (astropy.table.Table): Result of ``fetch_links_table``.
        source_id (int or str): Gaia DR4 source identifier, for error messages.

    Returns:
        str: Absolute URL of the epoch-photometry product.

    Raises:
        ValueError: When no row looks like an epoch-photometry product, or
            the table has no ``access_url`` column.
    """
    if "access_url" not in links_table.colnames:
        raise ValueError(
            f"{config.DISPLAY_NAME}: DataLink links response for source_id "
            f"{source_id} has no 'access_url' column; response structure "
            "does not match the expected IVOA DataLink format (TO CONFIRM)."
        )

    needle = "epoch_photometry"
    text_columns = [c for c in ("description", "semantics", "content_type") if c in links_table.colnames]
    matches: list[tuple[str, str]] = []
    for row in links_table:
        haystack = " ".join(str(row[c]) for c in text_columns).lower()
        if needle in haystack:
            matches.append((haystack, str(row["access_url"])))

    if not matches:
        raise ValueError(
            f"{config.DISPLAY_NAME}: no epoch-photometry product advertised by DataLink "
            f"for source_id {source_id}. Either this source has none, or the matching "
            "rule here (TO CONFIRM) does not recognise how Gaia DR4 labels it."
        )

    for haystack, access_url in matches:
        if "ccd" not in haystack:
            return access_url
    # Only CCD-level matches were offered; return the first rather than fail,
    # since some sources may genuinely lack the FoV-level product.
    return matches[0][1]


def fetch_product_bytes(
    access_url: str,
    *,
    timeout_sec: float = _DEFAULT_TIMEOUT_SEC,
) -> bytes:
    """Downloads one DataLink product.

    Args:
        access_url (str): Absolute URL from a DataLink links response.
        timeout_sec (float): Network read timeout in seconds.

    Returns:
        bytes: Raw product bytes (expected to be a VOTable), before enrichment.

    Raises:
        ValueError: When the URL is empty or the download fails.
    """
    url = str(access_url or "").strip()
    if not url:
        raise ValueError(f"{config.DISPLAY_NAME}: DataLink access_url is empty.")

    try:
        response = requests.get(url, timeout=timeout_sec)
        response.raise_for_status()
    except requests.RequestException as exc:
        raise ValueError(
            f"{config.DISPLAY_NAME}: failed to download product from access_url: {exc}"
        ) from exc

    logger.info(
        "%s DataLink product download url=%s nbytes=%s",
        config.DISPLAY_NAME,
        url,
        len(response.content),
    )
    return response.content
