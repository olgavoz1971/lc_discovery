"""HTTP access to the ZTF Forced-Photometry Service (ZFPS).

Three calls (guide, Appendices A and B): send a request, read the list of recent jobs, and
download a result file. The user's e-mail and password go only to the first two, and the
second one carries them in the query of its address. So no address with a query, no
exception of ``requests`` (its text repeats the address) and no answer text is ever put into
a message or a log: the server echoes the password in its answer to a request.

urllib3 logs every request line at DEBUG level, query included. Do not switch on DEBUG
logging for urllib3 while a ZTF login is used.
"""

from __future__ import annotations

import html
import logging
import re

import requests

from lc_discovery.errors import (
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.forced_photometry.ztf import config

logger = logging.getLogger(__name__)

# Columns of the list of jobs, as the server wrote them on 2026-12-25.
JOB_COLUMNS = ("reqId", "ra", "dec", "startJD", "endJD", "created", "started", "ended",
               "machine", "exitcode", "lightcurve")


def _call(method: str, url: str, **kwargs) -> requests.Response:
    """Sends one request with ZTF's shared account.

    Args:
        method (str): ``GET`` or ``POST``.
        url (str): Address without a query; parameters go in ``kwargs``.
        **kwargs: ``params`` or ``data`` for ``requests``.

    Returns:
        requests.Response: An answer with status 200.

    Raises:
        ProviderUnavailableError: No answer, HTTP 429 or 5xx. The cause is not attached.
        ProviderQueryRejectedError: Any other status.
    """
    try:
        response = requests.request(
            method, url, auth=config.SHARED_AUTH, timeout=config.TIMEOUT_SECONDS,
            allow_redirects=False, **kwargs,
        )
    except requests.RequestException as exc:
        name = type(exc).__name__
    else:
        name = None
    if name is not None:
        # Not "from exc": the text of the exception holds the address with its query.
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: the server did not answer ({name}).", url=url
        ) from None
    status = response.status_code
    if status == 200:
        return response
    text = f"{config.DISPLAY_NAME}: the server answered HTTP {status}."
    if status == 429 or status >= 500:
        raise ProviderUnavailableError(text, url=url)
    raise ProviderQueryRejectedError(text, url=url)


def send_request(ra: str, dec: str, jd_start: str, jd_end: str, email: str, password: str) -> None:
    """Sends one position (guide, Appendix A). The server gives no job number.

    Args:
        ra (str): Right ascension in degrees, as sent.
        dec (str): Declination in degrees, as sent.
        jd_start (str): First Julian Date, as sent.
        jd_end (str): Last Julian Date, as sent.
        email (str): E-mail of the account.
        password (str): Password of the account.

    Raises:
        ProviderResponseFormatError: When the answer does not start with ``Got:``.
    """
    payload = {"ra": f"[{ra}]", "dec": f"[{dec}]", "jdstart": jd_start, "jdend": jd_end,
               "email": email, "userpass": password}
    response = _call("POST", config.SUBMIT_URL, data=payload)
    # The answer repeats the e-mail and the password: it is checked, never shown.
    if not response.text.lstrip().startswith("Got:"):
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the server did not confirm the request. It may have been "
            f"accepted all the same: look at the list of your jobs ({config.STATUS_URL}) before "
            "you send it again.",
            url=config.SUBMIT_URL,
        )
    logger.info("%s request sent", config.DISPLAY_NAME)


def read_jobs(email: str, password: str) -> list[dict[str, str]]:
    """Reads the list of recent jobs of the account (guide, Appendix B).

    Args:
        email (str): E-mail of the account.
        password (str): Password of the account.

    Returns:
        list[dict[str, str]]: One dict per job, by the names of ``JOB_COLUMNS``; empty
        cells are empty strings.

    Raises:
        ProviderResponseFormatError: When the answer has no table with these columns, for
            example after a wrong login (the server's text is not shown: it may hold the login).
    """
    params = {"email": email, "userpass": password, "option": "All recent jobs",
              "action": "Query Database"}
    text = _call("GET", config.STATUS_URL, params=params).text
    rows = []
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", text, re.S | re.I):
        cells = re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.S | re.I)
        rows.append([html.unescape(re.sub(r"<[^>]+>", "", cell)).strip() for cell in cells])
    header = next((index for index, cells in enumerate(rows) if tuple(cells) == JOB_COLUMNS), None)
    if header is None:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the list of jobs did not come as a table with the columns "
            f"{', '.join(JOB_COLUMNS)}. A wrong e-mail or password is one possible reason; the "
            "server's text is not shown, because it can hold the login.",
            url=config.STATUS_URL,
        )
    return [dict(zip(JOB_COLUMNS, cells)) for cells in rows[header + 1:] if len(cells) == len(JOB_COLUMNS)]


def read_result(path: str) -> str:
    """Downloads one result file with ZTF's shared account only.

    Args:
        path (str): Path from the list of jobs.

    Returns:
        str: The text of the file.

    Raises:
        ProviderResponseFormatError: When the path is not a result file of ZTF.
    """
    if not re.fullmatch(config.RESULT_PATH_PATTERN, path) or ".." in path:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the list of jobs gives a result file that is not at the "
            "expected place.",
            url=config.STATUS_URL,
        )
    return _call("GET", config.BASE_URL + path).text
