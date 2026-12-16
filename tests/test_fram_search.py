"""Tests for the FRAM search (offline).

The head of the table is a copy of what the archive sent on 2026-12-16; the rows are made up.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest
import requests

from lc_discovery.errors import ProviderResponseFormatError, ProviderUnavailableError
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.fram import client
from lc_discovery.providers.fram.catalog import read_key_payload
from lc_discovery.providers.fram.measurements import fetch_measurements, pixel_scale
from lc_discovery.providers.fram.search import search_position

RA, DEC = 24.3543, -45.6778  # WASP-18
FIELDS = [
    ("mjd", 'datatype="double" unit="d"'), ("time", 'datatype="unicodeChar" arraysize="23"'),
    ("site", 'datatype="unicodeChar" arraysize="6"'), ("ccd", 'datatype="unicodeChar" arraysize="3"'),
    ("filter", 'datatype="unicodeChar" arraysize="1"'), ("mag", 'datatype="double" unit="mag"'),
    ("magerr", 'datatype="double" unit="mag"'), ("ra", 'datatype="double" unit="deg"'),
    ("dec", 'datatype="double" unit="deg"'), ("flags", 'datatype="int"'),
    ("fwhm", 'datatype="double" unit="pixel"'), ("std", 'datatype="double" unit="mag"'),
    ("nstars", 'datatype="int"'), ("color_term", 'datatype="double"'), ("image_id", 'datatype="long"'),
    ("night", 'datatype="unicodeChar" arraysize="8"'), ("good", 'datatype="bit"'),
]  # fmt: skip


def row(site, ccd, band, mag, offset, frame, good=1, mjd=59000.0):
    """One measurement ``offset`` arcsec north of the star."""
    values = [mjd, "2020-05-31T00:00:00.000", site, ccd, band, mag, 0.01, RA, DEC + offset / 3600.0,
              0, 2.0, 0.05, 300, 0.01, frame, "20200530", good]  # fmt: skip
    return "<TR>" + "".join(f"<TD>{value}</TD>" for value in values) + "</TR>"


def votable(*rows, fields=FIELDS):
    head = "".join(f'<FIELD ID="{name}" name="{name}" {rest}/>' for name, rest in fields)
    return (
        '<?xml version="1.0" encoding="utf-8"?><VOTABLE version="1.4" '
        'xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE type="results"><TABLE>'
        f"{head}<DATA><TABLEDATA>{''.join(rows)}</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>"
    ).encode()


@pytest.fixture
def archive(monkeypatch):
    """Answers with ``state['answers']`` in turn, the last one for ever; records the requests."""
    state = {"answers": [(200, votable())], "calls": []}

    def fake(url, params, timeout):
        state["calls"].append(params)
        answers = state["answers"]
        status, content = answers.pop(0) if len(answers) > 1 else answers[0]
        return SimpleNamespace(status_code=status, content=content, url=url)

    monkeypatch.setattr(client.requests, "get", fake)
    return state


def test_one_row_for_each_band_and_radius(archive):
    wide = votable(
        row("cta-s1", "WF0", "V", 9.28, 19, 1, mjd=59000.5),
        row("cta-s0", "WF0", "V", 9.30, 5, 2, mjd=59002.5),
        row("cta-s0", "WF0", "V", 5.00, 5, 5, good=0, mjd=59009.5),
        row("auger", "WF8", "U", 9.90, 1, 4),
        row("auger", "WF8", "B", 9.90, 1, 6, good=0),
    )
    narrow = votable(row("cta-s0", "WF0", "V", 9.30, 5, 2, mjd=59002.5))
    archive["answers"] = [(200, wide), (200, narrow)]
    rows = search_position(RA, DEC)
    assert [call["sr"] for call in archive["calls"]] == ["0.0111111", "0.0027778"]
    # B has no clean point; U is a band we do not know, and it is not lost.
    assert list(rows["filter_name"]) == ["V", "V", "U"]
    assert list(rows["radius"]) == ["10 asec", "40 asec", "40 asec"]
    assert list(rows["filter_identifier"]) == ["Generic/Johnson.V"] * 2 + [""]
    visual = rows[1]
    assert (visual["n_points"], visual["t_min"], visual["t_max"]) == (2, 59000.5, 59002.5)
    assert visual["mag"] == pytest.approx(9.29)
    assert (visual["ra_deg"], visual["dec_deg"], visual["distance_arcsec"]) == (RA, DEC, 0.0)
    assert "2 of 3 measurements are given" in visual["provider_note"]
    assert "cta-s0/WF0, cta-s1/WF0" in visual["provider_note"]
    request = read_key_payload(decode_lc_key(visual["lc_key"])["payload"])
    assert (request.ra_deg, request.dec_deg, request.radius_arcsec, request.band) == (RA, DEC, 40.0, "V")


def test_request_has_all_bands_and_degrees(archive):
    search_position(-10.0, DEC)
    assert archive["calls"] == [{"ra": "350.0000000", "dec": "-45.6778000", "sr": "0.0111111"}]


def test_nothing_found_needs_one_request(archive):
    assert len(search_position(RA, DEC)) == 0 and len(archive["calls"]) == 1


def test_target_depends_on_the_camera_and_the_frame(archive):
    archive["answers"] = [(200, votable(
        row("cta-s1", "WF0", "V", 9.28, 35.0, 1),  # limit 35.25 arcsec
        row("cta-s1", "WF0", "V", 9.28, 35.5, 2),
        row("auger", "WF8", "V", 9.28, 14.9, 3),  # limit 15
        row("auger", "WF8", "V", 9.28, 15.1, 4),
        row("auger", "NF4", "V", 9.28, 2.5, 5),  # limit 2.3
        row("cta-s1", "WF0", "V", 12.0, 20.0, 6),  # a neighbour on the same frame
        row("cta-s1", "WF0", "V", 9.28, 4.0, 6),
        row("cta-s1", "WF0", "V", 9.28, 4.0, -1),  # frames that are not known
        row("cta-s1", "WF0", "V", 9.28, 5.0, -1),
    ))]  # fmt: skip
    table = fetch_measurements(RA, DEC, 40.0)
    assert len(table) == 9  # nothing is removed
    assert list(table["is_target"]) == [1, 0, 1, 0, 0, 0, 1, 1, 1]
    assert np.allclose(table["distance_arcsec"][:3], [35.0, 35.5, 14.9], atol=1e-3)


def test_pixel_scale():
    assert pixel_scale("cta-n", "C0") == 1.52 and pixel_scale("auger", "NF3") == 0.92
    assert pixel_scale("moon", "XX1") == 14.1


def test_a_request_that_timed_out_is_repeated_once(archive):
    archive["answers"] = [(502, b""), (200, votable(row("auger", "WF8", "V", 9.28, 1, 1)))]
    assert len(search_position(RA, DEC)) == 2
    assert len(archive["calls"]) == 3 and archive["calls"][0] == archive["calls"][1]


def test_second_timeout_tells_to_wait(archive):
    archive["answers"] = [(502, b"")]
    with pytest.raises(ProviderUnavailableError, match="try again in a minute"):
        search_position(RA, DEC)
    assert len(archive["calls"]) == 2


def test_server_error_is_not_repeated(archive):
    archive["answers"] = [(500, b"")]
    with pytest.raises(ProviderUnavailableError, match="HTTP 500"):
        search_position(RA, DEC)
    assert len(archive["calls"]) == 1


def test_no_connection(monkeypatch):
    def refuse(*_args, **_kwargs):
        raise requests.ConnectionError("no route")

    monkeypatch.setattr(client.requests, "get", refuse)
    with pytest.raises(ProviderUnavailableError, match="did not answer"):
        search_position(RA, DEC)


@pytest.mark.parametrize("content", [
    b"<html><body>maintenance</body></html>", votable(row("a", "WF8", "V", 9.2, 1, 1))[:-80], b"",
    votable(fields=FIELDS[:-1]),
])  # fmt: skip
def test_unexpected_answer_is_an_error_never_an_empty_result(archive, content):
    archive["answers"] = [(200, content)]
    with pytest.raises(ProviderResponseFormatError, match="unexpected form"):
        search_position(RA, DEC)


@pytest.mark.parametrize("radius", [0.0, 20.0, 400.0, float("nan")])
def test_wrong_radius_is_refused_without_a_request(archive, radius):
    with pytest.raises(ValueError, match="10 or 40 arcsec"):
        fetch_measurements(RA, DEC, radius)
    assert archive["calls"] == []


@pytest.mark.parametrize("payload", [
    {}, {"ra": 1, "dec": 2, "radius": 40}, {"ra": "x", "dec": 2, "radius": 40, "band": "V"},
    {"ra": 1, "dec": 2, "radius": 400, "band": "V"},
])  # fmt: skip
def test_wrong_key(payload):
    with pytest.raises(ValueError, match="FRAM"):
        read_key_payload(payload)
