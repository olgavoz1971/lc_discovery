"""MAST calls end with ArchiveUnreachableError instead of waiting forever."""

import threading

import pytest
import requests

from lc_discovery.providers.tess.mast_timeout import ArchiveUnreachableError, call_with_timeout


def test_returns_value():
    assert call_with_timeout(lambda a, b=0: a + b, 1, b=2, timeout_sec=5) == 3


def test_hung_call_times_out():
    release = threading.Event()
    with pytest.raises(ArchiveUnreachableError, match="did not answer"):
        call_with_timeout(release.wait, timeout_sec=0.2)
    release.set()


def test_connection_error_is_unreachable():
    def boom():
        raise requests.exceptions.ConnectionError("down")

    with pytest.raises(ArchiveUnreachableError, match="unreachable"):
        call_with_timeout(boom, timeout_sec=5)


def test_other_errors_pass_through():
    def boom():
        raise ValueError("bad")

    with pytest.raises(ValueError):
        call_with_timeout(boom, timeout_sec=5)
