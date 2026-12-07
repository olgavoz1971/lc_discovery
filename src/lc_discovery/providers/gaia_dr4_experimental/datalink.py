"""Download one Gaia DR4 data-server product by building its URL directly."""

from __future__ import annotations

import logging

import requests

from lc_discovery.errors import ProviderUnavailableError
from lc_discovery.providers.gaia_dr4_experimental import config

logger = logging.getLogger(__name__)

_DEFAULT_TIMEOUT_SEC = 120


def data_request_params(source_id: int | str, retrieval_type: str) -> dict[str, str]:
    """Returns the data-server query parameters for one source and product.

    Args:
        source_id (int or str): Gaia DR4 source identifier.
        retrieval_type (str): Data-server ``RETRIEVAL_TYPE``.

    Returns:
        dict[str, str]: Query parameters, in the form the ``links`` response advertises.
    """
    return {
        "ID": f"{config.DATA_RELEASE_PREFIX} {int(source_id)}",
        "RETRIEVAL_TYPE": retrieval_type,
        "LINKING_PARAMETER": config.LINKING_PARAMETER,
    }


def fetch_product_bytes(
    source_id: int | str,
    retrieval_type: str,
    *,
    timeout_sec: float = _DEFAULT_TIMEOUT_SEC,
) -> bytes:
    """Downloads one product from the Gaia Archive data server.

    Args:
        source_id (int or str): Gaia DR4 source identifier.
        retrieval_type (str): Data-server ``RETRIEVAL_TYPE``.
        timeout_sec (float): Network read timeout in seconds.

    Returns:
        bytes: Raw product bytes.

    Raises:
        ProviderUnavailableError: No answer, a timeout, or an HTTP 5xx/429.
        ValueError: Any other HTTP error status.
    """
    params = data_request_params(source_id, retrieval_type)
    try:
        response = requests.get(config.DATA_URL, params=params, timeout=timeout_sec)
    except requests.RequestException as exc:
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: data server at {config.DATA_URL} did not answer "
            f"for {retrieval_type} source_id {source_id}: {exc}",
            url=config.DATA_URL,
            cause=exc,
        ) from exc

    status = response.status_code
    if status >= 500 or status == 429:
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: data server answered HTTP {status} for "
            f"{retrieval_type} source_id {source_id} ({response.url}); "
            "a server-side failure, try again later.",
            url=response.url,
        )
    if status >= 400:
        raise ValueError(
            f"{config.DISPLAY_NAME}: data server answered HTTP {status} for "
            f"{retrieval_type} source_id {source_id} ({response.url})."
        )

    logger.info(
        "%s data-server download type=%s source_id=%s nbytes=%s",
        config.DISPLAY_NAME,
        retrieval_type,
        source_id,
        len(response.content),
    )
    return response.content
