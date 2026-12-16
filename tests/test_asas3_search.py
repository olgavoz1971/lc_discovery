"""Tests for the ASAS-3 search (offline).

The pages are copies of what the archive sent on 2026-12-16.
"""

from __future__ import annotations

import pytest
import requests

from lc_discovery.errors import (
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.asas3 import client
from lc_discovery.providers.asas3.catalog import catalog_from_stars, read_key_payload
from lc_discovery.providers.asas3.search import designation_position, search_position

RA, DEC = 24.354311, -45.677887  # WASP-18
HEAD = (
    "<HTML>\n<HEAD>\n<TITLE>ASAS Catalog Query></TITLE>\n</HEAD>\n<BODY>\n"
    '<H4>ASAS (asas3) Catalog Query Results (30")</H4>\n'
    "<pre>#     ID        mag   err    Nobs\n"
)
TAIL = "</pre>\n</BODY>\n</HTML>\n"
WASP_18 = [
    ("013725-4540.7", "   9.250 0.000    1"),
    ("013725-4540.7", "   9.256 0.034  108"),
    ("013725-4540.7", "   9.259 0.026  524"),
    ("013727-4541.0", "  10.483 0.000    1"),
    ("013725-4540.7", "   9.227 0.039   66"),
    ("013724-4540.9", "  10.361 0.000    1"),
    ("013725-4540.7", "   9.242 0.015    5"),
    ("013727-4540.5", "   9.648 0.000    1"),
]
UNKNOWN = f"{HEAD}<B>R�td  ()</B> - unknown ID<BR>\n</BODY>\n</HTML>\n"


def link(name, text=None):
    return (
        f"<a href=/cgi-asas/asas_variable/{name},asas3,0,0,500,0,0 "
        f'TARGET="data_plot">{text or name}</a>'
    )


ECHO = f"<B>#{link('013725-4540.7', '1.62362073,-45.6778870')}<pre>\n"
NOTHING = f'{HEAD}{ECHO}<B>Not found (030000+3300.0 N>0, d<30")</B><BR>\n{TAIL}'


def page(rows):
    return HEAD + ECHO + "".join(f"{link(name)}{rest}\n" for name, rest in rows) + TAIL


@pytest.fixture
def archive(monkeypatch):
    """Answers the request with ``state['text']``; records the call."""
    state = {"text": NOTHING, "status": 200}

    def fake_request(method, url, data=None, timeout=None):
        state.update(method=method, url=url, data=data)
        if "error" in state:
            raise state["error"]
        response = requests.Response()
        response.status_code, response.url = state["status"], url
        response._content, response.encoding = state["text"].encode(), "utf-8"
        return response

    monkeypatch.setattr(client.requests, "request", fake_request)
    return state


def search(ra=RA, dec=DEC, radius=30.0):
    return catalog_from_stars(search_position(ra, dec, radius))


def test_fields_of_one_star_are_one_row(archive):
    archive["text"] = page(WASP_18)
    table = search()
    assert list(table["object_name"]) == [
        "ASAS J013725-4540.7",
        "ASAS J013724-4540.9",
        "ASAS J013727-4540.5",
        "ASAS J013727-4541.0",
    ]
    star = table[0]
    assert star["n_points"] == 1 + 108 + 524 + 66 + 5
    assert star["mag"] == 9.259  # of the field with 524 observations
    assert star["filter_identifier"] == "Generic/Johnson.V"
    assert star["distance_arcsec"] < 8.0
    assert star["provider_note"].startswith("5 observed field(s)")
    assert "25 arcsec" in star["provider_note"]
    # The archive gives no dates in the search.
    assert table["t_min"].mask.all() and table["t_max"].mask.all()
    assert read_key_payload(decode_lc_key(star["lc_key"])["payload"]) == "013725-4540.7"


@pytest.mark.parametrize("name, ra, dec", [
    ("013725-4540.7", 24.3541667, -45.6783333),
    ("050035-0010.0", 75.1458333, -0.1666667),  # the sign of "-00"
    ("050035+0000.0", 75.1458333, 0.0),
    ("235960-2950.5", 0.0, -29.8416667),
])
def test_position_from_designation(name, ra, dec):
    assert designation_position(name) == pytest.approx((ra, dec), abs=1e-6)


def test_distance_across_zero_hours(archive):
    archive["text"] = page([("235959-3011.4", "  11.448 0.055   64")])
    assert search(ra=0.004, dec=-30.19, radius=60)["distance_arcsec"][0] == pytest.approx(25.4, abs=0.1)


def test_corners_of_the_square_are_cut_but_rounding_is_allowed(archive):
    archive["text"] = page(WASP_18)  # 1.6, 17.4, 23.1 and 28.4 arcsec from the centre
    assert len(search(radius=21.0)) == 4
    assert len(search(radius=20.0)) == 3
    assert len(search(radius=3.0)) == 1


def test_position_is_sent_in_hours_without_exponent(archive):
    search(ra=-1e-5, dec=-5e-5, radius=1e-3)
    assert archive["data"] == {
        "source": "asas3", "coo": "23.99999933,-0.0000500", "equinox": "2000",
        "nmin": "0", "box": "0.0010", "submit": "Search",
    }


def test_nothing_found_is_an_empty_table(archive):
    assert len(search()) == 0


def test_position_not_understood_is_an_error(archive):
    archive["text"] = UNKNOWN
    with pytest.raises(ProviderQueryRejectedError, match="did not understand"):
        search()


@pytest.mark.parametrize("text", [
    "<html><h1>Maintenance</h1></html>",
    "",
    page([]),
    page(WASP_18).removesuffix(TAIL),
    page([("013725-4540.7", "   9.250 0.000")]),
    page([("013725-4540.7", "   9.250 0.000 many")]),
    page([("WASP-18", "   9.250 0.000    1")]),
])
def test_unknown_page_is_an_error_not_an_empty_result(archive, text):
    archive["text"] = text
    with pytest.raises(ProviderResponseFormatError, match="unexpected form"):
        search()


@pytest.mark.parametrize("status, error", [
    (503, ProviderUnavailableError), (429, ProviderUnavailableError), (404, ProviderQueryRejectedError),
])
def test_http_errors_are_classified(archive, status, error):
    archive["status"] = status
    with pytest.raises(error, match=str(status)):
        search()


def test_no_answer_is_unavailable(archive):
    archive["error"] = requests.ConnectionError("refused")
    with pytest.raises(ProviderUnavailableError, match="did not answer"):
        search()


@pytest.mark.parametrize("payload", [{}, {"designation": "WASP-18"}, {"designation": None}])
def test_incomplete_key_is_refused(payload):
    with pytest.raises(ValueError, match="incomplete"):
        read_key_payload(payload)
