"""HTTP access to the ASAS archive of the Warsaw University Observatory.

The archive is a set of web forms without a documented API. A refused request also comes
with HTTP 200; ``search.py`` recognises it.
"""

from __future__ import annotations

import logging

import requests

from lc_discovery.errors import ProviderQueryRejectedError, ProviderUnavailableError
from lc_discovery.providers.asas3 import config

logger = logging.getLogger(__name__)


def get(path: str, query: str) -> requests.Response:
    """Asks for a page of the archive.

    Args:
        path (str): Page below ``config.ASAS_URL``, for example ``asas_cgi_get_data``.
        query (str): Text after the question mark, sent as it is.

    Returns:
        requests.Response: The answer with a status below 400.

    Raises:
        ProviderUnavailableError: No answer, a timeout, HTTP 429 or 5xx.
        ProviderQueryRejectedError: Any other error status.
    """
    return _send("GET", f"{config.ASAS_URL}/{path}?{query}", None)


def post(path: str, data: dict[str, str]) -> requests.Response:
    """Sends a form to the archive.

    Args:
        path (str): Page below ``config.ASAS_URL``, for example ``asas_cat_input``.
        data (dict): Form fields.

    Returns:
        requests.Response: The answer with a status below 400.

    Raises:
        ProviderUnavailableError: No answer, a timeout, HTTP 429 or 5xx.
        ProviderQueryRejectedError: Any other error status.
    """
    return _send("POST", f"{config.ASAS_URL}/{path}", data)


def _send(method: str, url: str, data: dict[str, str] | None) -> requests.Response:
    """Sends a request and classifies its failures."""
    try:
        response = requests.request(
            method, url, data=data, timeout=config.ASAS_TIMEOUT_SECONDS
        )
    except requests.RequestException as exc:
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: the archive did not answer: {exc}", url=url, cause=exc
        ) from exc
    status = response.status_code
    if status >= 400:
        error = (
            ProviderUnavailableError
            if status == 429 or status >= 500
            else ProviderQueryRejectedError
        )
        raise error(f"{config.DISPLAY_NAME}: the archive answered HTTP {status}.", url=url)
    logger.info("%s %s bytes=%s", config.DISPLAY_NAME, url, len(response.content))
    return response
