"""Tests for the MMT-9 search (offline).

The two head lines are a copy of what the archive sent on 2026-12-16; the rows are made up.
"""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from lc_discovery.errors import ProviderResponseFormatError, ProviderUnavailableError
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.mmt9 import client
from lc_discovery.providers.mmt9.catalog import catalog_from_stars, read_key_payload
from lc_discovery.providers.mmt9.search import search_position

RA, DEC = 346.34517, 47.67631  # AA And
HEAD = (
    "# MagCalib = Mag + (B-V)*ColorTerm with B-V = 0.2674\n"
    "# Date Time MJD Channel RA Dec Mag Magerr X Y FWHM Flags Cat ColorTerm Crowding FluxRadius "
    "Concentration CentroidOffset Std ZpStd Nstars FinalFrac MagCalib\n"
)


def line(ra=RA, north=0.0, mag=10.8, cat=1, mjd=57000.5, dec=DEC, flags=0, channel=3):
    """One measurement ``north`` arcsec north of the star."""
    return (
        f"2014-12-09 12:00:00.000000 {mjd} {channel} {ra} {dec + north / 3600.0} {mag} 0.02 100.5 200.5 "
        f"2.5 {flags} {cat} 0.1 0.004 1.9 0.4 nan 0.06 0.11 627 0.57 {mag + 0.02674}\n"
    )


@pytest.fixture
def mmt_archive(monkeypatch):
    """Answers with ``state['answers']`` in turn, the last one for ever; records the requests."""
    state = {"answers": [(200, HEAD)], "calls": []}

    def fake(url, params, timeout):
        state["calls"].append((url.rsplit("/", 1)[1], params))
        answers = state["answers"]
        status, text = answers.pop(0) if len(answers) > 1 else answers[0]
        return SimpleNamespace(status_code=status, text=text, content=text.encode(), url=url)

    monkeypatch.setattr(client.requests, "get", fake)
    return state


def answer(state, *lines):
    state["answers"] = [(200, HEAD + "".join(lines))]


def test_one_row_for_each_star(mmt_archive):
    answer(
        mmt_archive,
        line(north=20.0, mag=12.0),
        line(north=0.1, mag=10.7, mjd=57000.5), line(north=0.3, mag=10.9, mjd=58000.5),
        line(north=25.0, cat=0, mag=9.0),
    )  # fmt: skip
    rows = catalog_from_stars(search_position(RA, DEC, 30.0))
    assert list(rows["n_points"]) == [2, 1] and rows["distance_arcsec"][1] == pytest.approx(20.0, abs=0.01)
    assert rows["mag"][0] == pytest.approx(10.8)
    assert (rows["t_min"][0], rows["t_max"][0]) == (57000.5, 58000.5)
    assert set(rows["filter_name"]) == {"Clear"} and set(rows["filter_identifier"]) == {""}
    ra, dec, catalogued = read_key_payload(decode_lc_key(rows["lc_key"][1])["payload"])
    assert (ra, catalogued) == (pytest.approx(RA), True) and dec == pytest.approx(DEC + 20 / 3600, abs=1e-6)
    assert "leaves the aperture" in rows["provider_note"][0]


def test_objects_without_a_catalogue_position_are_one_row(mmt_archive):
    answer(mmt_archive, *(line(north=north, cat=0) for north in (-14.0, 2.0, 9.0, 16.0)))
    rows = catalog_from_stars(search_position(RA, DEC, 5.0))
    assert mmt_archive["calls"] == [("text", {"ra": "346.3451700", "dec": "47.6763100", "sr": "0.0041667"})]
    assert list(rows["n_points"]) == [3] and (rows["ra_deg"][0], rows["dec_deg"][0]) == (RA, DEC)
    assert rows["object_name"][0].startswith("not in catalogue")
    assert "can be different objects" in rows["provider_note"][0]
    assert read_key_payload(decode_lc_key(rows["lc_key"][0])["payload"]) == (RA, DEC, False)


def test_a_star_outside_the_radius_is_not_listed(mmt_archive):
    answer(mmt_archive, line(north=10.0))
    assert search_position(RA, DEC, 5.0) == []


def test_stars_at_right_ascension_zero_and_at_the_pole(mmt_archive):
    answer(mmt_archive, line(ra=359.9999999, dec=0.0), line(ra=0.0000001, dec=0.0))
    (star,) = search_position(0.0, 0.0, 10.0)
    assert star.n_points == 2 and star.distance_arcsec < 0.1
    answer(mmt_archive, line(ra=10.0, dec=89.9999), line(ra=190.0, dec=89.9999))
    assert [star.n_points for star in search_position(10.0, 89.9999, 30.0)] == [2]  # 0.7 arcsec apart


def test_nothing_found(mmt_archive):
    assert len(catalog_from_stars(search_position(RA, DEC, 30.0))) == 0


def test_time_out_is_repeated_once(mmt_archive):
    mmt_archive["answers"] = [(502, ""), (200, HEAD + line())]
    assert len(search_position(RA, DEC, 30.0)) == 1 and len(mmt_archive["calls"]) == 2
    mmt_archive["answers"] = [(502, "")]
    with pytest.raises(ProviderUnavailableError, match="try again in a minute"):
        search_position(RA, DEC, 30.0)


@pytest.mark.parametrize("text", [
    "", "<html>maintenance</html>", HEAD.replace("Cat ", ""), HEAD + line()[:60], HEAD + line().replace("57000.5", "nan"),
])  # fmt: skip
def test_unexpected_answer_is_an_error_never_an_empty_result(mmt_archive, text):
    mmt_archive["answers"] = [(200, text)]
    with pytest.raises(ProviderResponseFormatError, match="unexpected form"):
        search_position(RA, DEC, 30.0)


@pytest.mark.parametrize("payload", [{}, {"ra": 1, "dec": 2}, {"ra": "x", "dec": 2, "catalogued": True},
                                     {"ra": 1, "dec": 2, "catalogued": "yes"}])  # fmt: skip
def test_wrong_key(payload):
    with pytest.raises(ValueError, match="MMT-9"):
        read_key_payload(payload)
