"""Tests of lc_discovery.vsx (parsing only; no network)."""

import pytest

from lc_discovery import vsx as vsx_resolve

SAMPLE = (
    '<?xml version="1.0" encoding="UTF-8"?>\n'
    "<VSXObject><Name>TCP J23580961+5502508</Name><AUID>000-BPL-357</AUID>"
    "<RA2000>359.54012</RA2000><Declination2000>55.04742</Declination2000>"
    "<VariabilityType>UGWZ</VariabilityType><Period>0.05940</Period>"
    "<MaxMag>11.7 V</MaxMag><MinMag>20.9 V</MinMag><Category>Variable</Category>"
    "<OID>2344951</OID><Constellation>Cas</Constellation></VSXObject>"
)


def test_parses_a_record():
    star = vsx_resolve.parse_vsx_xml("x", SAMPLE)
    assert star.name == "TCP J23580961+5502508"
    assert (star.ra_deg, star.dec_deg) == (359.54012, 55.04742)
    assert star.period_days == 0.0594 and star.epoch_jd is None
    assert star.detail_url.endswith("view=detail.top&oid=2344951")


def test_empty_record_is_not_resolved():
    with pytest.raises(vsx_resolve.VsxNotResolvedError):
        vsx_resolve.parse_vsx_xml("nope", "<VSXObject/>")


def test_bad_answers_fail_explicitly():
    with pytest.raises(ValueError):
        vsx_resolve.parse_vsx_xml("x", "<html></html>")
    with pytest.raises(ValueError):
        vsx_resolve.parse_vsx_xml("x", "not xml")
    with pytest.raises(ValueError):
        vsx_resolve.parse_vsx_xml("x", "<VSXObject><Name>A</Name></VSXObject>")


# Recorded answers in tests/data/vsx (fetched 2026-12-12 from https://vsx.aavso.org/index.php):
# * vsx_object_aaand.xml: view=api.object, ident=AA And.
# * vsx_list_aaand_cone.xml: view=api.list, ra=346.34517, dec=47.67631, radius=0.01.
# * vsx_object_at2025abao.xml (fetched 2026-12-14): view=api.object, ident=AT2025abao.
from pathlib import Path

import requests

DATA = Path(__file__).parent / "data" / "vsx"
AA_AND_RA, AA_AND_DEC = 346.34517, 47.67631


def test_record_with_period_and_epoch():
    """AA And (eclipsing binary): VSX gives period and epoch as bare numbers."""
    star = vsx_resolve.parse_vsx_xml("AA And", (DATA / "vsx_object_aaand.xml").read_text())
    assert star.name == "AA And" and star.oid == "55"
    assert star.period_days == pytest.approx(0.9350969)
    assert star.epoch_jd == pytest.approx(2452500.73)
    assert star.variability_type == "EB"


def test_list_parses_in_answer_order():
    stars = vsx_resolve.parse_vsx_list((DATA / "vsx_list_aaand_cone.xml").read_text())
    assert [s.name for s in stars] == ["AA And"]
    assert stars[0].epoch_jd == pytest.approx(2452500.73)


def test_list_rejects_other_documents():
    with pytest.raises(ValueError):
        vsx_resolve.parse_vsx_list("<VSXObject/>")
    with pytest.raises(ValueError):
        vsx_resolve.parse_vsx_list("not xml")
    assert vsx_resolve.parse_vsx_list("<VSXObjects/>") == []


def _star(name, ra, dec):
    return vsx_resolve.VsxObject(
        name=name, oid=name, auid=None, ra_deg=ra, dec_deg=dec, variability_type=None,
        period_days=None, epoch_jd=None, max_mag=None, min_mag=None, spectral_type=None,
        constellation=None, detail_url="",
    )


def test_matches_in_cone_filters_and_sorts():
    far = _star("far", AA_AND_RA, AA_AND_DEC + 20 / 3600)
    near = _star("near", AA_AND_RA, AA_AND_DEC + 2 / 3600)
    outside = _star("outside", AA_AND_RA, AA_AND_DEC + 40 / 3600)
    found = vsx_resolve.matches_in_cone([far, outside, near], AA_AND_RA, AA_AND_DEC, 30.0)
    assert [m.star.name for m in found] == ["near", "far"]
    assert found[0].separation_arcsec == pytest.approx(2.0, abs=1e-6)


class _Answer:
    def __init__(self, text, content_type="text/xml; charset=utf-8", status=200):
        self.text, self.content = text, text.encode()
        self.headers = {"Content-Type": content_type}
        self.status_code = status

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"HTTP {self.status_code}")


def test_search_vsx_cone_sends_degrees_and_returns_matches(monkeypatch):
    sent = {}

    def fake_get(url, params, headers, timeout):
        sent.update(params)
        return _Answer((DATA / "vsx_list_aaand_cone.xml").read_text())

    monkeypatch.setattr(vsx_resolve.requests, "get", fake_get)
    found = vsx_resolve.search_vsx_cone(AA_AND_RA, AA_AND_DEC, 36.0)
    assert sent["view"] == "api.list"
    assert float(sent["radius"]) == pytest.approx(0.01)
    assert [m.star.name for m in found] == ["AA And"]
    assert found[0].separation_arcsec == pytest.approx(0.0, abs=1e-6)


def test_search_vsx_cone_refuses_html_and_bad_radius(monkeypatch):
    monkeypatch.setattr(
        vsx_resolve.requests, "get", lambda *a, **k: _Answer("<html/>", "text/html")
    )
    with pytest.raises(ValueError, match="not XML"):
        vsx_resolve.search_vsx_cone(AA_AND_RA, AA_AND_DEC, 10.0)
    with pytest.raises(ValueError, match="positive"):
        vsx_resolve.search_vsx_cone(AA_AND_RA, AA_AND_DEC, 0.0)


def test_uncertain_epoch_is_kept_and_marked():
    """AT2025abao (Nova M31 2025-10a): VSX writes the epoch as ``2460983:`` (uncertain)."""
    star = vsx_resolve.parse_vsx_xml(
        "AT2025abao", (DATA / "vsx_object_at2025abao.xml").read_text()
    )
    assert (star.name, star.auid, star.oid) == ("Nova M31 2025-10a", "000-BQH-778", "10868159")
    assert (star.ra_deg, star.dec_deg) == (9.7025, 40.76894)
    assert star.epoch_jd == 2460983.0 and star.epoch_uncertain
    assert star.epoch_text == "2460983:"
    assert star.period_days is None and not star.period_uncertain and star.period_text is None


def test_certain_values_are_not_marked():
    star = vsx_resolve.parse_vsx_xml("AA And", (DATA / "vsx_object_aaand.xml").read_text())
    assert not star.epoch_uncertain and not star.period_uncertain
    assert star.period_text == "0.9350969"


def test_unreadable_optional_number_does_not_lose_the_star(caplog):
    """An optional field the parser cannot read is left out; the star stays."""
    xml = SAMPLE.replace("<Period>0.05940</Period>", "<Period>0.0594 (2)</Period>")
    star = vsx_resolve.parse_vsx_xml("x", xml)
    assert star.name == "TCP J23580961+5502508" and star.auid == "000-BPL-357"
    assert star.period_days is None and star.period_text == "0.0594 (2)"
    assert "Period '0.0594 (2)' is not a number" in caplog.text


def test_unreadable_coordinates_still_fail():
    with pytest.raises(ValueError, match="unreadable coordinates"):
        vsx_resolve.parse_vsx_xml("x", SAMPLE.replace("359.54012", "23:58:09.6"))
