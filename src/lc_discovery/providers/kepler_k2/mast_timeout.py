"""Wall-clock limit for MAST calls.

astroquery applies no HTTP timeout to the MAST portal: ``conf.timeout`` is only
checked between polling replies, so an unreachable archive can block a call
indefinitely. Every MAST call of this provider therefore runs through
``call_with_timeout``.
"""

from __future__ import annotations

import logging
import threading
from typing import Any, Callable

import requests

from lc_discovery.providers.kepler_k2 import config

logger = logging.getLogger(__name__)

MAST_TIMEOUT_SEC = 300.0


class ArchiveUnreachableError(RuntimeError):
    """MAST did not answer in time or the connection failed.

    This is a network failure. It does not mean that the target has no data.
    """


def call_with_timeout(
    func: Callable[..., Any],
    *args: Any,
    timeout_sec: float = MAST_TIMEOUT_SEC,
    **kwargs: Any,
) -> Any:
    """Calls ``func`` and gives up after a wall-clock limit.

    The call runs in a daemon thread. After a timeout the thread is abandoned
    and ends when the underlying request ends; it blocks nobody.

    Args:
        func (Callable): MAST call, for example ``lightkurve.search_lightcurve``.
        *args: Positional arguments for ``func``.
        timeout_sec (float): Limit in seconds.
        **kwargs: Keyword arguments for ``func``.

    Returns:
        Any: The return value of ``func``.

    Raises:
        ArchiveUnreachableError: On the time limit, a connection error or a
            request timeout.
    """
    outcome: dict[str, Any] = {}

    def _run() -> None:
        try:
            outcome["value"] = func(*args, **kwargs)
        except BaseException as exc:  # re-raised in the caller thread
            outcome["error"] = exc

    thread = threading.Thread(target=_run, daemon=True, name="mast-call")
    thread.start()
    thread.join(timeout_sec)
    if thread.is_alive():
        message = f"{config.DISPLAY_NAME}: MAST did not answer within {timeout_sec:g} s."
        logger.error(message)
        raise ArchiveUnreachableError(message)
    error = outcome.get("error")
    if error is None:
        return outcome["value"]
    if isinstance(error, (requests.exceptions.ConnectionError, requests.exceptions.Timeout, TimeoutError)):
        raise ArchiveUnreachableError(f"{config.DISPLAY_NAME}: MAST is unreachable: {error}") from error
    raise error
