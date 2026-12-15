"""Tests for the search of ASAS-SN Sky Patrol V3 (offline).

The answers are shortened copies of what V3 sent on 2026-12-15.
"""

from __future__ import annotations

import pytest

from lc_discovery.catalog_schema import read_discovery_truncation_meta
from lc_discovery.errors import ProviderResponseFormatError, ProviderUnavailableError
from lc_discovery.lc_key import decode_lc_key, encode_lc_key
from lc_discovery.providers.asassn import v3_search
from lc_discovery.providers.asassn.provider import AsassnProvider

RA, DEC = 9.702325, 40.7691  # AT 2025abao
DOWN = ProviderUnavailableError("the table is down", url="https://example.org")


def star(star_id=5510981, sep=13.637, n_g=4450, n_v=1647, mag=16.2257):
    return {
        "star_id": star_id, "name": f"AV3_{star_id}", "ra": 9.7072928, "dec": 40.7686588,
        "mag": mag, "sep_arcsec": sep, "n_epochs_g": n_g, "n_epochs_V": n_v,
    }


def cone(*rows, truncated=False):
    return {"rows": list(rows), "truncated": truncated}


def table(*rows, total=None):
    columns = ["id", "survey_name", "tns_name", "ra", "dec"]
    return {"columns": columns, "rows": [list(row) for row in rows],
            "total": len(rows) if total is None else total}


ABAO = (9100, "MASTER OT J003848.65+404607.5", "AT 2025abao", RA, DEC)


@pytest.fixture
def v3(monkeypatch):
    """Answers requests from a dict of path -> answer; records the calls."""
    answers, calls = {"stars/cone": cone(), "transients/table": table()}, []

    def fake_get_json(path, params=None):
        calls.append((path, params))
        answer = answers[path]
        if isinstance(answer, Exception):
            raise answer
        return answer

    monkeypatch.setattr(v3_search, "get_json", fake_get_json)
    return answers, calls


def search(**kwargs):
    return AsassnProvider().search_catalog(**kwargs)


def position(radius=30.0):
    return search(ra_deg=RA, dec_deg=DEC, radius_arcsec=radius)


def payloads(rows):
    return [decode_lc_key(key)["payload"] for key in rows["lc_key"]]


def test_position_lists_stars_first_and_then_transients(v3):
    answers, _ = v3
    answers["stars/cone"] = cone(star(2, sep=22.5), star(1, sep=13.6))
    answers["transients/table"] = table(ABAO)
    rows = position()
    assert list(rows["object_name"]) == ["AV3_1"] * 2 + ["AV3_2"] * 2 + ["AT 2025abao"] * 2
    assert payloads(rows)[0] == {"star_id": "1", "band": "g"}
    assert payloads(rows)[4] == {"transient_id": "9100", "band": "g"}
    assert list(rows["n_points"][:2]) == [4450, 1647]
    assert rows["n_points"].mask[4:].all()
    assert rows["mag"][0] == pytest.approx(16.2257)
    assert rows["mag"].mask[1] and rows["mag"].mask[4:].all()
    assert "same object as a listed star" in rows["provider_note"][4]


def test_band_without_points_is_not_listed(v3):
    v3[0]["stars/cone"] = cone(star(n_v=0))
    rows = position()
    assert list(rows["filter_name"]) == ["ASAS-SN g"]


def test_transient_alone_has_no_hint_about_stars(v3):
    v3[0]["transients/table"] = table(ABAO)
    rows = position()
    assert len(rows) == 2
    assert "listed star" not in rows["provider_note"][0]


def test_transient_in_the_box_but_outside_the_cone_is_left_out(v3):
    v3[0]["transients/table"] = table(ABAO, (7, "corner", None, RA, DEC + 31 / 3600))
    assert set(position()["object_name"]) == {"AT 2025abao"}


def test_transient_without_tns_name_gets_the_survey_name(v3):
    v3[0]["transients/table"] = table((495, "VW Hyi", None, RA, DEC))
    assert position()["object_name"][0] == "VW Hyi"


def test_nothing_found_is_an_empty_table(v3):
    assert len(position()) == 0


def test_failed_transient_search_keeps_the_stars_with_a_note(v3):
    v3[0].update({"stars/cone": cone(star()), "transients/table": DOWN})
    rows = position()
    assert len(rows) == 2
    for note in rows["provider_note"]:
        assert note.startswith("Transients could not be checked: the table is down")
    incomplete, detail = read_discovery_truncation_meta(rows)
    assert incomplete
    assert "Transients could not be checked: the table is down" in detail


def test_both_warnings_are_kept(v3):
    stars = [star(star_id=i) for i in range(100)]
    v3[0].update({"stars/cone": cone(*stars, truncated=True), "transients/table": DOWN})
    detail = read_discovery_truncation_meta(position())[1]
    assert "100" in detail
    assert "Transients could not be checked" in detail


def test_complete_search_has_no_warning(v3):
    v3[0].update({"stars/cone": cone(star()), "transients/table": table(ABAO)})
    assert read_discovery_truncation_meta(position()) == (False, None)


@pytest.mark.parametrize("stars", [cone(), cone(star(n_g=0, n_v=0))])
def test_failed_transient_search_without_stars_is_an_error(v3, stars):
    v3[0].update({"stars/cone": stars, "transients/table": DOWN})
    with pytest.raises(ProviderUnavailableError):
        position()


def test_failed_star_search_is_an_error(v3):
    v3[0].update({"stars/cone": DOWN, "transients/table": table(ABAO)})
    with pytest.raises(ProviderUnavailableError):
        position()


def test_ignored_box_limits_are_an_error(v3):
    v3[0]["transients/table"] = table(ABAO, total=177580)
    with pytest.raises(ProviderResponseFormatError, match="177580"):
        position()


def test_changed_star_answer_is_an_error(v3):
    v3[0]["stars/cone"] = {"rows": [{"id": 1}], "truncated": False}
    with pytest.raises(ProviderResponseFormatError, match="star search"):
        position()


def test_truncated_star_list_is_reported(v3):
    answers, calls = v3
    answers["stars/cone"] = cone(*(star(i) for i in range(100)), truncated=True)
    assert read_discovery_truncation_meta(position())[0] is True
    assert calls[0][1]["limit"] == 100
    answers["stars/cone"]["truncated"] = False
    assert read_discovery_truncation_meta(position())[0] is False


def test_radius_above_the_v3_limit_is_refused_without_a_request(v3):
    with pytest.raises(ValueError, match="at most 60 arcsec"):
        position(radius=61)
    assert v3[1] == []
    position(radius=60)


@pytest.mark.parametrize(
    ("ra", "dec", "expected"),
    [
        (10.0, 0.0, [("9.9913889..10.0086111", "-0.0086111..0.0086111")]),
        (10.0, 60.0, [("9.9827778..10.0172222", "59.9913889..60.0086111")]),
        (0.0, 0.0, [("0.0000000..0.0086111", "-0.0086111..0.0086111"),
                    ("359.9913889..360.0000000", "-0.0086111..0.0086111")]),
        (359.999, 0.0, [("359.9903889..360.0000000", "-0.0086111..0.0086111"),
                        ("0.0000000..0.0076111", "-0.0086111..0.0086111")]),
        (10.0, -90.0, [(None, "-90.0000000..-89.9913889")]),
    ],
)
def test_box_limits(ra, dec, expected):
    boxes = v3_search._box_filters(ra, dec, 30.0)
    assert [(box.get("f_ra"), box["f_dec"]) for box in boxes] == expected


def test_box_limits_never_use_an_exponent():
    box, = v3_search._box_filters(10.0, 31 / 3600 - 5e-5, 30.0)
    assert box["f_dec"].startswith("-0.0000500..")


@pytest.mark.parametrize(
    "target",
    [{}, {"object_name": "AT2025abao"}, {"archive_id": "1936512041221649536"},
     {"object_name": "1936512041221649536"}],
)
def test_search_without_a_position_is_empty_and_sends_nothing(v3, target):
    assert len(search(**target)) == 0
    assert v3[1] == []


def test_v2_key_is_refused_with_the_reason():
    key = encode_lc_key("asassn", {"asas_sn_id": "85900701048", "band": "g"})
    with pytest.raises(ValueError, match="search for the object again"):
        AsassnProvider().fetch_lightcurve(key)


@pytest.mark.parametrize(
    "payload",
    [{"band": "g"}, {"star_id": "1"}, {"transient_id": "1"},
     {"star_id": "1", "transient_id": "2", "band": "g"}],
)
def test_incomplete_key_is_refused(payload):
    with pytest.raises(ValueError, match="incomplete"):
        AsassnProvider().fetch_lightcurve(encode_lc_key("asassn", payload))
