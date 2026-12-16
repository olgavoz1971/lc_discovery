"""HTTP access to the FRAM photometry archive."""

from __future__ import annotations

import logging

import requests

from lc_discovery.errors import ProviderQueryRejectedError, ProviderUnavailableError
from lc_discovery.providers.fram import config

logger = logging.getLogger(__name__)


def download(ra_deg: float, dec_deg: float, radius_arcsec: float) -> requests.Response:
    """Asks for all measurements in a cone, in all bands.

    The band is never a part of the request: the quality marks of the archive depend on what
    is asked for, so one band alone can have other marks than the same band in the search.

    Args:
        ra_deg (float): Right ascension of the centre.
        dec_deg (float): Declination of the centre.
        radius_arcsec (float): Radius.

    Returns:
        requests.Response: The answer with a status below 400.

    Raises:
        ProviderUnavailableError: No answer, a timeout, HTTP 429 or 5xx.
        ProviderQueryRejectedError: Any other error status.
    """
    params = {
        "ra": f"{ra_deg % 360.0:.7f}",
        "dec": f"{dec_deg:.7f}",
        "sr": f"{radius_arcsec / 3600.0:.7f}",
    }
    response = _get(params)
    if response.status_code in config.PREPARING_STATUS:
        logger.info("%s HTTP %s, asking once more", config.DISPLAY_NAME, response.status_code)
        response = _get(params)
    status = response.status_code
    if status in config.PREPARING_STATUS:
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: the archive is still preparing the data for this position. "
            "Please try again in a minute.",
            url=response.url,
        )
    if status >= 400:
        error = (
            ProviderUnavailableError
            if status == 429 or status >= 500
            else ProviderQueryRejectedError
        )
        raise error(f"{config.DISPLAY_NAME}: the archive answered HTTP {status}.", url=response.url)
    logger.info("%s %s bytes=%s", config.DISPLAY_NAME, response.url, len(response.content))
    return response


def _get(params: dict[str, str]) -> requests.Response:
    """Sends one request."""
    try:
        return requests.get(config.VOTABLE_URL, params=params, timeout=config.TIMEOUT_SECONDS)
    except requests.RequestException as exc:
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: the archive did not answer: {exc}",
            url=config.VOTABLE_URL,
            cause=exc,
        ) from exc
