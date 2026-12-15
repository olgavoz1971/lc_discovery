"""HTTP access to ASAS-SN Sky Patrol V3.

The service is a plain HTTP API: ``https://asassn-v3.ifa.hawaii.edu/docs/api.html``.
This module only sends a request, classifies a failure and decodes the answer (JSON or
ECSV). Which endpoints are used, and what their rows mean, is decided by the callers.
A request is repeated once, and only when V3 says that it is busy and gives a short waiting
time (``Retry-After``). Any other failure is reported at once.
"""

from __future__ import annotations

import logging
import time

import requests
from astropy.table import Table

from lc_discovery.errors import (
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.providers.asassn import config

logger = logging.getLogger(__name__)


class SkyPatrolNotFoundError(ProviderQueryRejectedError):
    """Sky Patrol V3 does not hold the star that was asked for (HTTP 404).

    A search turns this into an empty result. A lightcurve download lets it
    through, because the star was found earlier and should exist.
    """


def _error_body(response: requests.Response) -> dict:
    """Reads the JSON body V3 sends with an error.

    Args:
        response (requests.Response): An answer with an error status.

    Returns:
        dict: The body, or an empty dict when it is not a JSON object.
    """
    try:
        body = response.json()
    except ValueError:
        return {}
    return body if isinstance(body, dict) else {}


def _raise_for_error(response: requests.Response) -> None:
    """Raises a classified error for an HTTP status of 400 or above.

    Args:
        response (requests.Response): The answer.

    Raises:
        SkyPatrolNotFoundError: V3 does not hold the star.
        ProviderUnavailableError: HTTP 429 or 5xx.
        ProviderQueryRejectedError: Any other error status.
    """
    status = response.status_code
    if status < 400:
        return
    url = response.url
    body = _error_body(response)
    message = str(body.get("message") or "").strip() or "no explanation given"
    text = f"{config.DISPLAY_NAME}: Sky Patrol V3 answered HTTP {status}: {message}"

    if status == 429 or status >= 500:
        retry_after = (response.headers.get("Retry-After") or "").strip()
        if retry_after:
            # HTTP allows a number of seconds or a date here.
            unit = " seconds" if retry_after.isdigit() else ""
            text += f" (Retry-After: {retry_after}{unit})"
        raise ProviderUnavailableError(text, url=url)

    # A wrong endpoint has the same status and the same error code as an unknown
    # star. Only the answer about a star carries "suggestions" (checked 2026-12-15).
    if status == 404 and body.get("error") == "not_found" and "suggestions" in body:
        raise SkyPatrolNotFoundError(text, url=url)
    raise ProviderQueryRejectedError(text, url=url)


def _waiting_time(response: requests.Response) -> float | None:
    """Reads how long to wait before the request may be repeated.

    Args:
        response (requests.Response): The answer.

    Returns:
        float or None: Seconds; ``None`` when the request must not be repeated: V3 is not
        busy, gives no number of seconds, or asks for a long wait (a used-up daily quota).
    """
    if response.status_code not in (429, 503):
        return None
    retry_after = (response.headers.get("Retry-After") or "").strip()
    if not retry_after.isdigit() or int(retry_after) > config.V3_MAX_WAIT_SECONDS:
        return None
    return float(retry_after)


def _get(path: str, params: dict | None) -> requests.Response:
    """Sends a GET request to V3, and once more when V3 is busy for a short time.

    Args:
        path (str): Endpoint below ``config.V3_URL``, for example ``stars/cone``.
        params (dict, optional): Query parameters.

    Returns:
        requests.Response: The answer with a status below 400.

    Raises:
        ProviderUnavailableError: No answer, a timeout, HTTP 429 or 5xx.
        ProviderQueryRejectedError: V3 refused the request; also its subclass
            ``SkyPatrolNotFoundError``.
    """
    url = f"{config.V3_URL}/{path}"
    try:
        response = requests.get(url, params=params, timeout=config.V3_TIMEOUT_SECONDS)
        wait = _waiting_time(response)
        if wait is not None:
            logger.info("%s V3 %s is busy, repeating in %g s", config.DISPLAY_NAME, path, wait)
            time.sleep(wait)
            response = requests.get(url, params=params, timeout=config.V3_TIMEOUT_SECONDS)
    except requests.RequestException as exc:
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: Sky Patrol V3 did not answer: {exc}",
            url=url,
            cause=exc,
        ) from exc
    _raise_for_error(response)
    logger.info("%s V3 %s bytes=%s", config.DISPLAY_NAME, path, len(response.content))
    return response


def get_json(path: str, params: dict | None = None) -> dict:
    """Asks V3 for a JSON object.

    Args:
        path (str): Endpoint below ``config.V3_URL``, for example ``stars/cone``.
        params (dict, optional): Query parameters.

    Returns:
        dict: The decoded answer.

    Raises:
        SkyPatrolNotFoundError: V3 does not hold the star.
        ProviderUnavailableError: No answer, a timeout, HTTP 429 or 5xx.
        ProviderQueryRejectedError: V3 refused the request.
        ProviderResponseFormatError: The answer is not a JSON object.
    """
    response = _get(path, params)
    try:
        body = response.json()
    except ValueError as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: Sky Patrol V3 sent an answer that is not JSON.",
            url=response.url,
            cause=exc,
        ) from exc
    if not isinstance(body, dict):
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: Sky Patrol V3 sent JSON that is not an object.",
            url=response.url,
        )
    return body


def get_ecsv(path: str, params: dict | None = None) -> Table:
    """Asks V3 for a table in ECSV, with its units, descriptions and metadata.

    Args:
        path (str): Endpoint below ``config.V3_URL``, for example ``stars/1/lc``.
        params (dict, optional): Query parameters; ``format=ecsv`` is added.

    Returns:
        astropy.table.Table: The table as sent, possibly with no rows.

    Raises:
        SkyPatrolNotFoundError: V3 does not hold the star.
        ProviderUnavailableError: No answer, a timeout, HTTP 429 or 5xx.
        ProviderQueryRejectedError: V3 refused the request.
        ProviderResponseFormatError: The answer is not readable ECSV.
    """
    response = _get(path, {**(params or {}), "format": "ecsv"})
    try:
        # A list of lines: a short text could be taken for a file name.
        return Table.read(response.text.splitlines(), format="ascii.ecsv")
    except Exception as exc:  # astropy and PyYAML raise many unrelated types here
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: Sky Patrol V3 sent a table that cannot be read: {exc}",
            url=response.url,
            cause=exc,
        ) from exc
