"""HTTP access to the AAVSO VSX views used by the AAVSO plugin.

Three views of ``https://vsx.aavso.org/index.php``: ``api.object`` (one star),
``api.list`` (stars in a cone) and ``api.delim`` (observations). Requests are sent one at a
time, at least ``MIN_SECONDS_BETWEEN_REQUESTS`` apart, because the server has bot protection.
This module only fetches text; parsing lives in ``observations.py`` and ``vsx.py``.
"""

from __future__ import annotations

import logging
import threading
import time
import xml.etree.ElementTree as ET

import requests

from lc_discovery.errors import ProviderResponseFormatError, ProviderUnavailableError
from lc_discovery.providers.aavso_aid import config
from lc_discovery.vsx import VsxNotResolvedError, VsxObject, parse_vsx_xml

logger = logging.getLogger(__name__)

_REQUEST_LOCK = threading.Lock()
_last_request_monotonic = 0.0


def _get(params: dict, *, timeout: float) -> requests.Response:
    """Sends one GET request to VSX, paced and with errors classified.

    Args:
        params (dict): Query parameters.
        timeout (float): Request timeout in seconds.

    Returns:
        requests.Response: The answer with a 2xx status.

    Raises:
        ProviderUnavailableError: On a connection error, a timeout or an HTTP error status.
    """
    global _last_request_monotonic
    with _REQUEST_LOCK:
        wait = config.MIN_SECONDS_BETWEEN_REQUESTS - (time.monotonic() - _last_request_monotonic)
        if wait > 0:
            time.sleep(wait)
        try:
            response = requests.get(
                config.VSX_URL,
                params=params,
                headers={"User-Agent": config.USER_AGENT},
                timeout=timeout,
            )
        except requests.RequestException as exc:
            raise ProviderUnavailableError(
                f"{config.DISPLAY_NAME}: {config.VSX_URL} did not answer: {exc}",
                url=config.VSX_URL,
                cause=exc,
            ) from exc
        finally:
            _last_request_monotonic = time.monotonic()
    if response.status_code >= 400:
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: {config.VSX_URL} answered HTTP {response.status_code} "
            f"for view={params.get('view')}.",
            url=response.url or config.VSX_URL,
        )
    logger.info(
        "%s VSX view=%s bytes=%s seconds=%.1f",
        config.DISPLAY_NAME,
        params.get("view"),
        len(response.content),
        response.elapsed.total_seconds(),
    )
    return response


def _require_content_type(response: requests.Response, expected: str) -> None:
    """Refuses an answer of another media type (for example an HTML challenge page).

    Args:
        response (requests.Response): The answer.
        expected (str): Media type prefix, for example ``text/xml``.

    Raises:
        ProviderResponseFormatError: When the Content-Type does not start with ``expected``.
    """
    content_type = (response.headers.get("Content-Type") or "").lower()
    if not content_type.startswith(expected):
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: expected {expected} from {response.url}, got "
            f"{content_type or 'no Content-Type'}.",
            url=response.url or config.VSX_URL,
        )


def fetch_object(identifier: str) -> VsxObject | None:
    """Asks VSX for one star by name or AUID.

    Args:
        identifier (str): Any designation VSX knows, or an AUID such as ``000-BCP-220``.

    Returns:
        VsxObject or None: The record, or ``None`` when VSX does not know the name.

    Raises:
        ProviderUnavailableError: When VSX does not answer.
        ProviderResponseFormatError: When the answer is not a VSX record.
    """
    response = _get({"view": "api.object", "ident": identifier}, timeout=config.OBJECT_TIMEOUT_SECONDS)
    _require_content_type(response, "text/xml")
    try:
        return parse_vsx_xml(identifier, response.text)
    except VsxNotResolvedError:
        return None
    except ValueError as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: {exc}", url=response.url or config.VSX_URL, cause=exc
        ) from exc


def parse_vsx_list(xml_text: str) -> list[VsxObject]:
    """Parses the answer of the VSX ``api.list`` view.

    Args:
        xml_text (str): Response body (``<VSXObjects>`` with ``<VSXObject>`` children).

    Returns:
        list[VsxObject]: The records, in the order of the answer.

    Raises:
        ValueError: When the text is not a ``<VSXObjects>`` document or a record is incomplete.
    """
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        raise ValueError(f"VSX list answer is not XML: {exc}") from exc
    if root.tag != "VSXObjects":
        raise ValueError(f"VSX list answer has unexpected root <{root.tag}>")
    return [
        parse_vsx_xml("cone search", ET.tostring(child, encoding="unicode"))
        for child in root
        if child.tag == "VSXObject"
    ]


def fetch_cone(ra_deg: float, dec_deg: float, radius_deg: float) -> list[VsxObject]:
    """Asks VSX for the stars in a cone.

    Args:
        ra_deg (float): Centre right ascension, degrees.
        dec_deg (float): Centre declination, degrees.
        radius_deg (float): Radius, degrees.

    Returns:
        list[VsxObject]: Stars VSX lists in the cone (possibly empty).

    Raises:
        ProviderUnavailableError: When VSX does not answer.
        ProviderResponseFormatError: When the answer is not a VSX list.
    """
    response = _get(
        {"view": "api.list", "ra": repr(float(ra_deg)), "dec": repr(float(dec_deg)),
         "radius": repr(float(radius_deg))},
        timeout=config.OBJECT_TIMEOUT_SECONDS,
    )
    _require_content_type(response, "text/xml")
    try:
        return parse_vsx_list(response.text)
    except ValueError as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: {exc}", url=response.url or config.VSX_URL, cause=exc
        ) from exc


def observation_params(
    auid: str,
    *,
    fromjd: float | None = None,
    tojd: float | None = None,
    band: str | None = None,
) -> dict:
    """Builds the query parameters of one ``api.delim`` request.

    Args:
        auid (str): AAVSO Unique Identifier.
        fromjd (float, optional): First Julian Date; ``None`` = from the beginning.
        tojd (float, optional): Last Julian Date; ``None`` = to the end.
        band (str, optional): AAVSO band short name for the server-side filter.

    Returns:
        dict: Parameters, in a stable order.
    """
    params = {"view": "api.delim", "ident": auid, "delimiter": config.DELIMITER}
    if fromjd is not None:
        params["fromjd"] = repr(float(fromjd))
    if tojd is not None:
        params["tojd"] = repr(float(tojd))
    if band is not None:
        params["band"] = band
    return params


def observation_url(
    auid: str,
    *,
    fromjd: float | None = None,
    tojd: float | None = None,
    band: str | None = None,
) -> str:
    """Returns the full ``api.delim`` URL for the given request (for the issued product).

    Args:
        auid (str): AAVSO Unique Identifier.
        fromjd (float, optional): First Julian Date.
        tojd (float, optional): Last Julian Date.
        band (str, optional): AAVSO band short name.

    Returns:
        str: URL with encoded query.
    """
    params = observation_params(auid, fromjd=fromjd, tojd=tojd, band=band)
    return requests.Request("GET", config.VSX_URL, params=params).prepare().url


def fetch_observations(
    auid: str,
    *,
    fromjd: float | None = None,
    tojd: float | None = None,
    band: str | None = None,
) -> str:
    """Downloads the observations of one star as ``@@@``-delimited text.

    Args:
        auid (str): AAVSO Unique Identifier.
        fromjd (float, optional): First Julian Date; ``None`` = from the beginning.
        tojd (float, optional): Last Julian Date; ``None`` = to the end.
        band (str, optional): AAVSO band short name for the server-side filter.

    Returns:
        str: The answer text (header line, then one line per observation).

    Raises:
        ProviderUnavailableError: When VSX does not answer.
        ProviderResponseFormatError: When the answer is not plain text.
    """
    params = observation_params(auid, fromjd=fromjd, tojd=tojd, band=band)
    response = _get(params, timeout=config.OBSERVATIONS_TIMEOUT_SECONDS)
    _require_content_type(response, "text/plain")
    response.encoding = response.encoding or "utf-8"
    return response.text
