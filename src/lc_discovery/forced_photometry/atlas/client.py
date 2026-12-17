"""HTTP access to the ATLAS forced photometry server.

The server has a queue: a task is sent, asked for, read and deleted by its number. The
address of a task is always built here from the number, and a result is read only from the
host of ATLAS, so the token cannot go anywhere else.
"""

from __future__ import annotations

import logging
import time
from urllib.parse import urlparse

import requests

from lc_discovery.errors import (
    CredentialsRejectedError,
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.forced_photometry.atlas import config

logger = logging.getLogger(__name__)


def _queue_url(task_id: str = "") -> str:
    """Builds the address of the queue or of one task.

    Args:
        task_id (str): Number of the task; empty for the queue itself.

    Returns:
        str: Address at the ATLAS server.

    Raises:
        ValueError: When the task id is not a number.
    """
    if not task_id:
        return f"{config.BASE_URL}/queue/"
    if not (task_id.isascii() and task_id.isdigit()):
        raise ValueError(f"{config.DISPLAY_NAME}: {task_id!r} is not a task number.")
    return f"{config.BASE_URL}/queue/{task_id}/"


def _call(method: str, url: str, token: str, data: dict | None = None) -> requests.Response:
    """Sends one request, and once more when the server says it is busy for a short time.

    Args:
        method (str): HTTP method.
        url (str): Address at the ATLAS server.
        token (str): Token of the caller.
        data (dict, optional): Form fields.

    Returns:
        requests.Response: An answer with a status below 400, or 404.

    Raises:
        CredentialsRejectedError: HTTP 401 or 403.
        ProviderUnavailableError: No answer, HTTP 429 or 5xx.
        ProviderQueryRejectedError: Any other error status.
    """
    headers = {"Authorization": f"Token {token}", "Accept": "application/json"}

    def send() -> requests.Response:
        return requests.request(
            method, url, headers=headers, data=data,
            timeout=config.TIMEOUT_SECONDS, allow_redirects=False,
        )

    try:
        response = send()
        wait = (response.headers.get("Retry-After") or "").strip()
        # 429 means that nothing was accepted, so a task can be sent again without a double.
        if response.status_code == 429 and wait.isdigit() and int(wait) <= config.MAX_WAIT_SECONDS:
            logger.info("%s is busy, repeating in %s s", config.DISPLAY_NAME, wait)
            time.sleep(int(wait))
            response = send()
    except requests.RequestException as exc:
        text = f"{config.DISPLAY_NAME}: the server did not answer ({type(exc).__name__})."
        if method == "POST":
            text += (
                f" The task may have been accepted all the same: look at {_queue_url()} before "
                "you send it again."
            )
        raise ProviderUnavailableError(text, url=url, cause=exc) from exc

    status = response.status_code
    if status < 300 or status == 404:
        return response
    text = f"{config.DISPLAY_NAME}: the server answered HTTP {status}"
    if status in (401, 403):
        raise CredentialsRejectedError(f"{text}: {_explanation(response)}", url=url)
    if status == 429 or status >= 500:
        after = (response.headers.get("Retry-After") or "").strip()
        unit = " seconds" if after.isdigit() else ""
        raise ProviderUnavailableError(
            f"{text}: {_explanation(response)}" + (f" (Retry-After: {after}{unit})" if after else ""),
            url=url,
        )
    raise ProviderQueryRejectedError(f"{text}: {_explanation(response)}", url=url)


def _explanation(response: requests.Response) -> str:
    """Reads what the server says about an error.

    Args:
        response (requests.Response): Answer with an error status.

    Returns:
        str: The JSON text, or a remark that there is none.
    """
    try:
        body = response.json()
    except ValueError:
        return "no explanation given"
    if isinstance(body, dict) and set(body) == {"detail"}:
        body = body["detail"]
    return str(body)[:500]


def _json_object(response: requests.Response) -> dict:
    """Reads a JSON object.

    Args:
        response (requests.Response): The answer.

    Returns:
        dict: The object.

    Raises:
        ProviderResponseFormatError: When the answer is something else, for example
            a maintenance page.
    """
    try:
        body = response.json()
    except ValueError:
        body = None
    if not isinstance(body, dict):
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the server did not answer with the expected JSON.",
            url=response.url,
        )
    return body


def send_task(fields: dict, token: str) -> str:
    """Puts one task into the queue.

    Args:
        fields (dict): Form fields of the request.
        token (str): Token of the caller.

    Returns:
        str: Number of the task.

    Raises:
        LcDiscoveryError: When the server does not accept the task.
    """
    response = _call("POST", _queue_url(), token, data=fields)
    task_id = str(_json_object(response).get("id", ""))
    if response.status_code != 201 or not (task_id.isascii() and task_id.isdigit()):
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the server did not say which task it made "
            f"(HTTP {response.status_code}). Look at {_queue_url()} before you send it again.",
            url=response.url,
        )
    logger.info("%s task %s sent", config.DISPLAY_NAME, task_id)
    return task_id


def read_task(task_id: str, token: str) -> dict | None:
    """Reads the description of one task.

    Args:
        task_id (str): Number of the task.
        token (str): Token of the caller.

    Returns:
        dict or None: The fields of the server; ``None`` when it has no such task.
    """
    response = _call("GET", _queue_url(task_id), token)
    body = _json_object(response)
    return None if response.status_code == 404 else body


def read_result(result_url: str, token: str) -> str:
    """Downloads the text table of a finished task.

    Args:
        result_url (str): Address given by the server.
        token (str): Token of the caller.

    Returns:
        str: The table.

    Raises:
        ProviderResponseFormatError: When the address is not at the ATLAS server.
        ProviderUnavailableError: When the file is not there.
    """
    address = urlparse(result_url)
    if address.scheme != "https" or address.netloc != config.HOST:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the result is not at {config.HOST}.", url=result_url
        )
    response = _call("GET", result_url, token)
    if response.status_code == 404:
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: the server does not have the result file.", url=result_url
        )
    return response.text


def delete_task(task_id: str, token: str) -> None:
    """Deletes one task and its result at the server.

    Args:
        task_id (str): Number of the task.
        token (str): Token of the caller.

    Raises:
        ProviderQueryRejectedError: When the server has no such task.
    """
    url = _queue_url(task_id)
    if _call("DELETE", url, token).status_code == 404:
        raise ProviderQueryRejectedError(
            f"{config.DISPLAY_NAME}: there is no task {task_id}; perhaps it is already deleted.",
            url=url,
        )
