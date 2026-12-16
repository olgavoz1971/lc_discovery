"""Tests for the SuperWASP search (offline).

The pages are shortened copies of what the archive sent on 2026-12-15.
"""

from __future__ import annotations

import pytest
import requests

from lc_discovery.catalog_schema import read_discovery_truncation_meta
from lc_discovery.errors import (
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.superwasp_dr1 import client
from lc_discovery.providers.superwasp_dr1.provider import SuperWaspDr1Provider

RA, DEC = 24.354311, -45.677887  # WASP-18
HEADER = (
    '<tr><th><input type="checkbox"></th><th></th><th>Object name</th><th>NPTS</th>'
    "<th>download</th><th>graph</th><th>Observation start</th><th>Observation stop</th>"
    "<th>R.A.</th><th>Declination</th><th>Magnitude</th><th>Distance in &deg;\n</th></tr>"
)
NOTHING = "<p>Results for ... NPTS &gt; 1, limit=50</p><p>No objects matching specified criteria were found.</p>"
REFUSED = (
    "<p>Please fix the following errors:</p><ul><li>At most 50 nearest objects may be "
    'specified.</li></ul><form>Position: <label for="ra">R.A.</label></form>'
)


def row(name="1SWASP J013725.03-454040.3", start="2006-05-31 02:59:29",
        stop="2007-12-14 22:14:32", ra=24.354308, dec=-45.677886, mag="9.345862"):
    return (
        f'<tr><td><input type="checkbox"></td><td>1</td><td>{name}</td><td>8193</td>'
        f'<td><a href="/download">FITS</a> <a href="/csv">CSV</a></td><td>view1 view2</td>'
        f"<td>{start}</td><td>{stop}</td><td>{ra}</td><td>{dec}</td><td>{mag}</td><td>0.0</td></tr>"
    )


def page(*rows):
    return f'<table class="basic">{HEADER}{"".join(rows)}</table>'


@pytest.fixture
def archive(monkeypatch):
    """Answers the request with ``state['text']``; records the call."""
    state = {"text": NOTHING, "status": 200}

    def fake_get(url, params=None, timeout=None):
        state.update(url=url, params=params)
        if "error" in state:
            raise state["error"]
        response = requests.Response()
        response.status_code, response.url = state["status"], url
        response._content, response.encoding = state["text"].encode(), "utf-8"
        return response

    monkeypatch.setattr(client.requests, "get", fake_get)
    return state


def search(ra=RA, dec=DEC, radius=30.0):
    return SuperWaspDr1Provider().search_catalog(ra_deg=ra, dec_deg=dec, radius_arcsec=radius)


def payloads(table):
    return [decode_lc_key(key)["payload"] for key in table["lc_key"]]


def test_filtered_object_has_one_complete_row(archive):
    archive["text"] = page(row())
    table = search()
    assert len(table) == 1
    found = table[0]
    assert payloads(table) == [{"object": "1SWASP J013725.03-454040.3", "series": "filtered"}]
    assert found["filter_identifier"] == "WASP/SuperWASP.SW"
    assert found["n_points"] == 8193
    assert found["mag"] == pytest.approx(9.345862)
    assert found["t_min"] == pytest.approx(53886.124641, abs=1e-5)
    assert found["t_max"] == pytest.approx(54448.926759, abs=1e-5)
    assert found["distance_arcsec"] < 0.02
    assert "13.7 arcsec" in found["provider_note"]


def test_object_with_2004_and_later_data_has_two_rows(archive):
    archive["text"] = page(row(start="2004-05-03 01:31:01", stop="2008-08-10 01:19:25"))
    table = search()
    assert [p["series"] for p in payloads(table)] == ["filtered", "unfiltered"]
    assert table["filter_identifier"].mask.tolist() == [False, True]
    # Nothing is stated that the archive did not say.
    assert table["n_points"].mask.all()
    assert table["t_min"].mask.tolist() == [True, False]
    assert table["t_max"].mask.tolist() == [False, True]
    assert all("8193 points in all" in note for note in table["provider_note"])


def test_object_with_2004_data_only_is_unfiltered(archive):
    archive["text"] = page(row(start="2004-05-03 01:31:01", stop="2004-09-29 01:00:00"))
    table = search()
    assert [p["series"] for p in payloads(table)] == ["unfiltered"]
    assert table["n_points"][0] == 8193


def test_every_object_is_listed_nearest_first(archive):
    archive["text"] = page(row(name="1SWASP far", dec=DEC + 0.005), row(name="1SWASP near", mag=""))
    table = search()
    assert list(table["object_name"]) == ["1SWASP near", "1SWASP far"]
    assert table["distance_arcsec"][1] == pytest.approx(18.0, abs=0.05)
    assert table["mag"].mask.tolist() == [True, False]


def test_numbers_are_sent_without_exponent(archive):
    search(ra=-1e-5, dec=-5e-5, radius=1e-3)
    params = archive["params"]
    assert (params["ra"], params["dec"], params["radius"]) == ("359.9999900", "-0.0000500", "0.0010")
    assert params["limit"] == "50"


@pytest.mark.parametrize("count, truncated", [(49, False), (50, True)])
def test_full_list_has_a_warning(archive, count, truncated):
    archive["text"] = page(*(row(name=f"1SWASP {i}") for i in range(count)))
    may_be, detail = read_discovery_truncation_meta(search())
    assert may_be is truncated
    assert not truncated or "50 SuperWASP objects" in detail


def test_name_alone_gives_an_empty_table_without_a_request(archive):
    assert len(SuperWaspDr1Provider().search_catalog(object_name="WASP-18")) == 0
    assert "url" not in archive


def test_nothing_found_is_an_empty_table(archive):
    assert len(search()) == 0


def test_refusal_with_http_200_is_an_error(archive):
    archive["text"] = REFUSED
    with pytest.raises(ProviderQueryRejectedError, match="At most 50 nearest objects"):
        search()


@pytest.mark.parametrize("text", [
    "<h1>Maintenance</h1>",
    page(),
    page(row(start="unknown")),
    page(row()).replace("<th>NPTS</th>", "<th>Points</th>"),
    page(row()).replace("<td>1</td>", ""),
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
