"""Tests for the HTTP access to ASAS-SN Sky Patrol V3 (offline).

The error bodies are the answers V3 gave on 2026-12-15, without ``request_id``.
"""

from __future__ import annotations

import json

import pytest
import requests

from lc_discovery.errors import (
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.providers.asassn import config, v3_client

# Three rows of star 24883984 (lean columns shortened); the last is a non-detection.
ECSV = """\
# %ECSV 1.0
# ---
# datatype:
# - {name: bjd, unit: d, datatype: float64, description: BJD_TDB at mid-exposure}
# - {name: mag, unit: mag, datatype: float32}
# - {name: flux, unit: mJy, datatype: float32}
# - {name: detected, datatype: uint8}
# - {name: band, datatype: string}
# meta: {release_id: 85548276addd484b}
# schema: astropy-2.0
bjd mag flux detected band
2457910.0359938457 10.763571 190.0 1 V
2457910.037265222 10.771635 188.6 1 V
2459000.5 16.31729 -0.1248339 0 g
"""


def _answer(status=200, body="", headers=None, url="https://example.org/v3/x"):
    """Builds a real ``requests.Response`` without a network call."""
    response = requests.Response()
    response.status_code = status
    response._content = (body if isinstance(body, str) else json.dumps(body)).encode()
    response.encoding = "utf-8"
    response.headers.update(headers or {})
    response.url = url
    return response


@pytest.fixture
def serve(monkeypatch):
    """Returns a function that sets the next answer and gives the list of calls."""

    def _serve(answer):
        calls = []

        def fake_get(url, **kwargs):
            calls.append((url, kwargs))
            if isinstance(answer, Exception):
                raise answer
            return answer

        monkeypatch.setattr(v3_client.requests, "get", fake_get)
        return calls

    return _serve


def test_get_json_sends_the_request_and_returns_the_object(serve):
    calls = serve(_answer(body={"rows": []}))
    params = {"ra": 1.0, "dec": 2.0, "r": 30.0}
    assert v3_client.get_json("stars/cone", params) == {"rows": []}
    assert calls == [
        (
            "https://asassn-v3.ifa.hawaii.edu/v3/stars/cone",
            {"params": params, "timeout": (10, 180)},
        )
    ]


def test_get_ecsv_keeps_units_types_metadata_and_negative_flux(serve):
    calls = serve(_answer(body=ECSV))
    params = {"cols": "full"}
    table = v3_client.get_ecsv("stars/24883984/lc", params)
    assert calls[0][1]["params"] == {"cols": "full", "format": "ecsv"}
    assert params == {"cols": "full"}
    assert len(table) == 3
    assert table["bjd"][0] == 2457910.0359938457
    assert str(table["flux"].unit) == "mJy"
    assert table["bjd"].description == "BJD_TDB at mid-exposure"
    assert table["flux"][2] < 0
    assert table.meta["release_id"] == "85548276addd484b"


def test_get_ecsv_returns_an_empty_table(serve):
    header_only = "\n".join(ECSV.splitlines()[:-3]) + "\n"
    serve(_answer(body=header_only))
    assert len(v3_client.get_ecsv("stars/1/lc")) == 0


def test_unknown_star_is_not_found(serve):
    serve(
        _answer(
            404,
            {
                "error": "not_found",
                "message": "no V3 star with id 99999999999",
                "suggestions": [],
            },
        )
    )
    with pytest.raises(v3_client.SkyPatrolNotFoundError, match="no V3 star with id"):
        v3_client.get_json("stars/99999999999")


@pytest.mark.parametrize(
    "body",
    [
        {"error": "not_found", "message": "no such endpoint: /v3/nosuch"},
        "<html>Not Found</html>",
    ],
)
def test_wrong_endpoint_is_an_error_and_not_a_missing_star(serve, body):
    serve(_answer(404, body))
    with pytest.raises(ProviderQueryRejectedError, match="HTTP 404") as caught:
        v3_client.get_json("nosuch")
    assert not isinstance(caught.value, v3_client.SkyPatrolNotFoundError)


def test_refused_request_gives_the_message_of_v3(serve):
    message = "r must be <= 60 arcsec for this account"
    serve(_answer(400, {"error": "invalid_parameter", "message": message}))
    with pytest.raises(ProviderQueryRejectedError, match=message):
        v3_client.get_json("stars/cone", {"r": 61})


@pytest.mark.parametrize(
    ("status", "retry_after", "expected"),
    [
        (429, "30", "(Retry-After: 30 seconds)"),
        (
            503,
            "Tue, 15 Dec 2026 12:00:00 GMT",
            "(Retry-After: Tue, 15 Dec 2026 12:00:00 GMT)",
        ),
        (503, None, "HTTP 503: try later"),
    ],
)
def test_long_or_unknown_wait_is_unavailable_and_not_retried(serve, status, retry_after, expected):
    headers = {"Retry-After": retry_after} if retry_after else {}
    calls = serve(_answer(status, {"message": "try later"}, headers))
    with pytest.raises(ProviderUnavailableError) as caught:
        v3_client.get_json("stars/cone")
    assert str(caught.value).endswith(expected)
    assert len(calls) == 1


@pytest.fixture
def sleeps(monkeypatch):
    waited = []
    monkeypatch.setattr(v3_client.time, "sleep", waited.append)
    return waited


@pytest.mark.parametrize("status", [429, 503])
def test_busy_service_is_asked_once_more_after_the_wait(monkeypatch, sleeps, status):
    answers = [_answer(status, {"message": "busy"}, {"Retry-After": "2"}), _answer(body={"a": 1})]
    monkeypatch.setattr(v3_client.requests, "get", lambda url, **kwargs: answers.pop(0))
    assert v3_client.get_json("stars/cone") == {"a": 1}
    assert sleeps == [2.0]


def test_service_that_stays_busy_is_unavailable(serve, sleeps):
    calls = serve(_answer(503, {"message": "busy"}, {"Retry-After": "2"}))
    with pytest.raises(ProviderUnavailableError, match="busy"):
        v3_client.get_json("stars/cone")
    assert len(calls) == 2 and sleeps == [2.0]


def test_no_answer_is_unavailable_and_not_retried(serve):
    calls = serve(requests.ReadTimeout("read timed out"))
    with pytest.raises(ProviderUnavailableError, match="did not answer") as caught:
        v3_client.get_json("stars/cone")
    assert caught.value.url == f"{config.V3_URL}/stars/cone"
    assert len(calls) == 1


@pytest.mark.parametrize("body", ["<html>maintenance</html>", "[1, 2]"])
def test_answer_that_is_not_a_json_object(serve, body):
    serve(_answer(body=body))
    with pytest.raises(ProviderResponseFormatError):
        v3_client.get_json("stars/cone")


def test_answer_that_is_not_ecsv(serve):
    serve(_answer(body="<html>maintenance</html>"))
    with pytest.raises(ProviderResponseFormatError, match="cannot be read"):
        v3_client.get_ecsv("stars/1/lc")
