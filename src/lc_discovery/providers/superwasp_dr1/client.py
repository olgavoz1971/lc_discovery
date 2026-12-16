"""HTTP access to the SuperWASP archive at CERIT-SC.

The archive is a small web site without a documented API. A refused request also comes
with HTTP 200, as the search form with a list of errors; ``search.py`` recognises it.
"""

from __future__ import annotations

import logging

import requests

from lc_discovery.errors import ProviderQueryRejectedError, ProviderUnavailableError
from lc_discovery.providers.superwasp_dr1 import config

logger = logging.getLogger(__name__)


def get(path: str, params: dict[str, str]) -> requests.Response:
    """Sends a GET request to the archive.

    Args:
        path (str): Page below ``config.WASP_URL``, for example ``search``.
        params (dict): Query parameters.

    Returns:
        requests.Response: The answer with a status below 400.

    Raises:
        ProviderUnavailableError: No answer, a timeout, HTTP 429 or 5xx.
        ProviderQueryRejectedError: Any other error status.
    """
    url = f"{config.WASP_URL}/{path}"
    try:
        response = requests.get(url, params=params, timeout=config.WASP_TIMEOUT_SECONDS)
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
        raise error(
            f"{config.DISPLAY_NAME}: the archive answered HTTP {status}.", url=response.url
        )
    logger.info("%s %s bytes=%s", config.DISPLAY_NAME, path, len(response.content))
    return response
