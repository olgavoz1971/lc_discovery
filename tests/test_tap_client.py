"""Tests for TAP sync query error classification in tap/client.py."""

from __future__ import annotations

import pytest
from pyvo.dal.exceptions import DALFormatError, DALQueryError, DALServiceError

from lc_discovery.errors import (
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.tap.client import run_tap_sync_query
from lc_discovery.tap.dialect import TapQueryDialect

TAP_URL = "https://example.invalid/tap"


class _FakeService:
    """Stand-in for ``pyvo.dal.TAPService`` that raises a chosen exception."""

    def __init__(self, exc: Exception):
        self._exc = exc

    def run_sync(self, adql, *, language):
        raise self._exc


def _patch_service(monkeypatch, exc: Exception) -> None:
    import pyvo

    monkeypatch.setattr(pyvo.dal, "TAPService", lambda url: _FakeService(exc))


def test_dal_query_error_becomes_provider_query_rejected(monkeypatch):
    """A rejected query (bad ADQL, missing table/column) raises ProviderQueryRejectedError."""
    _patch_service(monkeypatch, DALQueryError("Unknown table \"gaiadr3.gaia_source\""))

    with pytest.raises(ProviderQueryRejectedError) as excinfo:
        run_tap_sync_query(TAP_URL, "SELECT 1", dialect=TapQueryDialect.ADQL_2_0)

    error = excinfo.value
    assert isinstance(error, ValueError)
    assert error.url == TAP_URL
    assert "gaia_source" in str(error)


def test_dal_format_error_becomes_provider_response_format_error(monkeypatch):
    """A response that isn't a parseable VOTable raises ProviderResponseFormatError."""
    _patch_service(monkeypatch, DALFormatError("not a VOTable"))

    with pytest.raises(ProviderResponseFormatError) as excinfo:
        run_tap_sync_query(TAP_URL, "SELECT 1", dialect=TapQueryDialect.ADQL_2_0)

    error = excinfo.value
    assert isinstance(error, ValueError)
    assert error.url == TAP_URL


def test_dal_service_error_becomes_provider_unavailable_error(monkeypatch):
    """An HTTP-level failure (maintenance page, timeout, rate limit) raises ProviderUnavailableError."""
    _patch_service(
        monkeypatch,
        DALServiceError("405 Client Error: Method Not Allowed", code=405),
    )

    with pytest.raises(ProviderUnavailableError) as excinfo:
        run_tap_sync_query(TAP_URL, "SELECT 1", dialect=TapQueryDialect.ADQL_2_0)

    error = excinfo.value
    assert isinstance(error, ValueError)
    assert error.url == TAP_URL
    assert "405" in str(error)


def test_unexpected_non_dal_error_still_raises_plain_value_error(monkeypatch):
    """A failure that isn't a DAL error at all still raises a plain ValueError."""
    _patch_service(monkeypatch, RuntimeError("something else entirely"))

    with pytest.raises(ValueError) as excinfo:
        run_tap_sync_query(TAP_URL, "SELECT 1", dialect=TapQueryDialect.ADQL_2_0)

    assert not isinstance(excinfo.value, (ProviderQueryRejectedError, ProviderResponseFormatError, ProviderUnavailableError))
    assert TAP_URL in str(excinfo.value)
