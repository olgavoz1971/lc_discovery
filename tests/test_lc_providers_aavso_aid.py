"""Tests of the AAVSO International Database plugin (offline, from recorded VSX answers).

Recorded answers in ``tests/data/aavso_aid`` (fetched 2026-12-10 from
``https://vsx.aavso.org/index.php``, see docs/providers/aavso_aid.md):

* ``delim_sscyg_window.txt``: ``view=api.delim``, ``ident=SS Cyg``, ``fromjd=2460300``,
  ``tojd=2460302``, ``delimiter=@@@`` (60 rows: 5 ``Vis.``, 55 ``V``).
* ``delim_unknown.txt``: the same for an unknown name (header only).
* ``vsx_list_sscyg_cone.txt``: ``view=api.list`` at SS Cyg, ``radius=0.05``.
* ``vsx_object_sscyg.xml``, ``vsx_object_unknown.xml``: ``view=api.object``.
* ``bands.txt``: ``view=api.bands``.
"""

from __future__ import annotations

import io
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from astropy.io.votable import parse_single_table
from volightcurve import read_lightcurve

import lc_discovery
from lc_discovery.errors import ProviderResponseFormatError, ProviderUnavailableError
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.aavso_aid import cache, client, config, observations, votable
from lc_discovery.providers.aavso_aid.provider import AavsoAidProvider, parse_auid
from lc_discovery.registry import list_missions
from lc_discovery.vsx import parse_vsx_xml

DATA = Path(__file__).parent / "data" / "aavso_aid"
WINDOW = (DATA / "delim_sscyg_window.txt").read_text(encoding="utf-8")
SSCYG_AUID = "000-BCP-220"


@pytest.fixture
def offline(tmp_path, monkeypatch):
    """Points the cache to a temporary folder and replaces the VSX calls by recorded answers.

    Returns:
        dict: Lists of the calls made (``object``, ``cone``, ``observations``).
    """
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path / "cache")
    calls = {"object": [], "cone": [], "observations": []}

    def fake_object(identifier):
        calls["object"].append(identifier)
        if identifier in ("SS Cyg", SSCYG_AUID):
            return parse_vsx_xml(identifier, (DATA / "vsx_object_sscyg.xml").read_text())
        return None

    def fake_cone(ra, dec, radius_deg):
        calls["cone"].append((ra, dec, radius_deg))
        return client.parse_vsx_list((DATA / "vsx_list_sscyg_cone.txt").read_text())

    def fake_observations(auid, *, fromjd=None, tojd=None, band=None):
        calls["observations"].append((auid, fromjd, tojd, band))
        if auid != SSCYG_AUID:
            return (DATA / "delim_unknown.txt").read_text(encoding="utf-8")
        if band is None:
            return WINDOW
        lines = WINDOW.splitlines()
        return "\n".join([lines[0]] + [line for line in lines[1:] if line.split("@@@")[3] == band])

    monkeypatch.setattr(client, "fetch_object", fake_object)
    monkeypatch.setattr(client, "fetch_cone", fake_cone)
    monkeypatch.setattr(client, "fetch_observations", fake_observations)
    return calls


def _rows_by_filter(table):
    return {row["filter_name"]: row for row in table}


# --- configuration against the recorded answers -------------------------------------------


def test_band_table_matches_api_bands():
    root = ET.parse(DATA / "bands.txt").getroot()
    recorded = {band.findtext("ShortName"): band.findtext("Description") for band in root}
    assert recorded == config.AAVSO_BANDS
    assert len(recorded) == 41
    assert set(config.AAVSO_BAND_FILTER_IDENTIFIER) <= set(recorded)


def test_header_matches_recorded_answer():
    assert tuple(WINDOW.splitlines()[0].split("@@@")) == config.EXPECTED_COLUMNS


def test_starting_band_map_is_the_agreed_one():
    assert config.AAVSO_BAND_FILTER_IDENTIFIER == {
        "U": "Generic/Bessell.U", "B": "Generic/Bessell.B", "V": "Generic/Bessell.V",
        "R": "Generic/Bessell.R", "I": "Generic/Bessell.I", "SU": "SLOAN/SDSS.u",
        "SG": "SLOAN/SDSS.g", "SR": "SLOAN/SDSS.r", "SI": "SLOAN/SDSS.i", "SZ": "SLOAN/SDSS.z",
    }


def test_registered_with_agreed_identity_and_coverage():
    mission = {m.mission_id: m for m in list_missions()}["aavso_aid"]
    assert mission.display_name == "AAVSO"
    assert mission.data_group == "aavso_aid" and not mission.is_subset and not mission.hidden
    assert mission.coverage.spatial == "0/0-11"
    assert mission.coverage.temporal is None
    assert mission.coverage.waveband == ("Optical", "Infrared")
    assert mission.capabilities.provides_catalog_epoch_period is False
    assert AavsoAidProvider().max_discovery_search_radius_deg() == pytest.approx(1 / 60)
    assert AavsoAidProvider().default_search_radius_arcsec() == 10.0
    assert "SS Cyg on 2026-12-10: 941 027 observations, 182 MB, 34 s" in mission.description


# --- parser ----------------------------------------------------------------------------------


def test_summary_per_band():
    summaries = {s.band: s for s in observations.summarise_bands(WINDOW, url="u")}
    assert set(summaries) == {"Vis.", "V"}
    assert summaries["Vis."].n_points == 5 and summaries["V"].n_points == 55
    assert summaries["Vis."].jd_min == 2460300.26667
    assert summaries["V"].jd_min == 2460301.41810
    assert all(s.n_upper_limits == 0 for s in summaries.values())


def test_header_only_answer_gives_no_bands():
    text = (DATA / "delim_unknown.txt").read_text(encoding="utf-8")
    assert observations.summarise_bands(text, url="u") == []


def test_other_header_is_a_format_error():
    with pytest.raises(ProviderResponseFormatError, match="format may have changed"):
        observations.summarise_bands("JD@@@mag\n1@@@2\n", url="u")


def test_line_with_wrong_field_count_is_a_format_error():
    broken = WINDOW.splitlines()
    broken[3] = broken[3] + "@@@extra"
    with pytest.raises(ProviderResponseFormatError, match="line 4 has 28 fields"):
        observations.summarise_bands("\n".join(broken), url="u")


def test_band_rows_keep_comma_in_observer_name():
    rows = observations.band_rows(WINDOW, "Vis.", url="u")
    names = {row[config.EXPECTED_COLUMNS.index("obsName")] for row in rows}
    assert "Ripero, Jose" in names


# --- search ----------------------------------------------------------------------------------


def test_name_search_lists_one_row_per_band_and_caches(offline):
    table = lc_discovery.search("aavso_aid", object_name="SS Cyg")
    rows = _rows_by_filter(table)
    assert set(rows) == {"AAVSO Vis.", "AAVSO V"}
    v = rows["AAVSO V"]
    assert v["n_points"] == 55 and v["filter_identifier"] == "Generic/Bessell.V"
    assert v["t_min"] == pytest.approx(2460301.41810 - 2400000.5)
    assert v["object_name"] == "SS Cyg" and v["object_class"] == "UGSS"
    assert v["distance_arcsec"] == 0.0 and v["survey"] == "AAVSO International Database"
    assert rows["AAVSO Vis."]["filter_identifier"] == ""
    assert table["mag"].mask.all()
    assert table["period"].mask.all() and table["epoch"].mask.all()
    payload = decode_lc_key(v["lc_key"])["payload"]
    assert payload["auid"] == SSCYG_AUID and payload["band"] == "V"
    assert payload["fromjd"] is None and payload["tojd"] is None
    assert offline["observations"] == [(SSCYG_AUID, None, None, None)]
    lc_discovery.search("aavso_aid", object_name="SS Cyg")
    assert len(offline["observations"]) == 1  # second search reads the stored answer


def test_auid_and_window_are_sent(offline):
    table = lc_discovery.search(
        "aavso_aid", archive_id="000-bcp-220", time_start_mjd=60299.5, time_end_mjd=60301.5
    )
    assert offline["object"] == [SSCYG_AUID]
    assert offline["observations"] == [(SSCYG_AUID, 2460300.0, 2460302.0, None)]
    assert all("Counts for the window JD 2460300.0 to JD 2460302.0 only." in note
               for note in table["provider_note"])


def test_unknown_name_gives_empty_table(offline):
    assert len(lc_discovery.search("aavso_aid", object_name="XX Nonexistent 123")) == 0
    assert offline["observations"] == []


def test_cone_downloads_only_stars_with_auid_inside_the_radius(offline):
    table = lc_discovery.search(
        "aavso_aid", ra_deg=325.67833, dec_deg=43.58608, radius_arcsec=60.0
    )
    assert offline["cone"] == [(325.67833, 43.58608, 60.0 / 3600.0)]
    # Within 1 arcmin: SS Cyg (AUID) and Gaia DR3 1972957690592232960 (0.89', no AUID).
    # GSC 03196-01143 has an AUID but is 2.06' away.
    assert offline["observations"] == [(SSCYG_AUID, None, None, None)]
    assert set(table["object_name"]) == {"SS Cyg"}
    assert table["distance_arcsec"].max() < 1.0


def test_cone_wider_than_one_arcmin_is_refused(offline):
    with pytest.raises(ValueError, match="exceeds"):
        lc_discovery.search("aavso_aid", ra_deg=325.67833, dec_deg=43.58608, radius_arcsec=61.0)


def test_reversed_window_is_refused(offline):
    with pytest.raises(ValueError, match="after"):
        lc_discovery.search("aavso_aid", object_name="SS Cyg", time_start_mjd=2.0, time_end_mjd=1.0)


def test_auid_parsing_and_resolve_target():
    assert parse_auid(" 000-bcp-220 ") == SSCYG_AUID
    assert parse_auid("SS Cyg") is None
    match = lc_discovery.resolve_target("aavso_aid", "000-BCP-220")
    assert match.archive_id == SSCYG_AUID and match.match_kind == "aavso_auid"


# --- fetch -----------------------------------------------------------------------------------


def _fetch_band(band: str) -> bytes:
    table = lc_discovery.search("aavso_aid", object_name="SS Cyg")
    return lc_discovery.fetch(_rows_by_filter(table)[f"AAVSO {band}"]["lc_key"])


def test_fetch_reads_the_stored_answer(offline):
    _fetch_band("V")
    assert len(offline["observations"]) == 1


def test_issued_votable_keeps_all_columns_and_states_unknown_time(offline):
    payload = _fetch_band("Vis.")
    table = parse_single_table(io.BytesIO(payload)).to_table()
    assert table.colnames == list(config.EXPECTED_COLUMNS)
    assert len(table) == 5
    assert all(" ".join((table[name].description or "").split()) for name in table.colnames)
    volc = read_lightcurve(io.BytesIO(payload), filename="aavso.vot", strict=True)
    assert (volc.timesys.timescale, volc.timesys.refposition) == ("UNKNOWN", "UNKNOWN")
    assert float(volc.timesys.timeorigin) == 0.0
    times = volc.get_observation_times()  # volightcurve reads UNKNOWN as Astropy 'local'
    assert times.scale == "local" and times.jd[0] == pytest.approx(2460300.26667)
    assert any("declared UNKNOWN" in text for text in volc.time_problems())
    assert volc.get_mag_colnames() == ["mag"]
    [photdm] = volc.calibrations["mag"]
    photcal = photdm.photcal
    assert photcal.photometry_filter.filter_id is None
    assert photcal.photometry_filter.name == "Vis."
    # No zero point is written; the reader shows the PhotDM 1.1 default reference (0 mag) as a default.
    assert photcal.zp_flux is None and photcal.zero_point.reference_is_default
    assert "no zero point" in " ".join(photcal.description.split())
    # 'None' and empty uncert texts become null
    assert volc.table["uncert"].mask.all()
    assert "Ripero, Jose" in list(volc.table["obsName"])
    # One measure group; only mag has a PHOTCAL group.
    assert set(volc.calibrations) == {"mag"}
    [measurement] = volc.measurements
    assert measurement.values() == ["mag"]
    assert measurement.columns("flag") == ["val"]
    assert sorted(measurement.columns("ancillary")) == ["airmass", "fainterThan", "transformed"]
    assert volc.error_link("mag").column == "uncert"


def test_issued_votable_v_band_has_filter_identifier_and_texts(offline):
    payload = _fetch_band("V")
    volc = read_lightcurve(io.BytesIO(payload), filename="aavso.vot", strict=True)
    [photdm] = volc.calibrations["mag"]
    assert photdm.photcal.photometry_filter.filter_id == "Generic/Bessell.V"
    text = payload.decode("utf-8")
    assert 'name="facility_keyword" value="AAVSO (AID)"' in text
    assert "We gratefully acknowledge the contributions of the AAVSO observer community" in text
    assert 'name="auid"' in text and SSCYG_AUID in text
    assert 'name="band_description"' in text and "Johnson V" in text
    table = parse_single_table(io.BytesIO(payload))
    ucds = {field.name: field.ucd for field in table.fields}
    assert ucds["JD"] == "time.epoch" and ucds["mag"] == "phot.mag"
    assert not ucds["cmag"] and not ucds["kmag"]
    assert ucds["fainterThan"] == "meta.code.error;phot.mag"
    params = {param.name: param for param in table.params}
    assert all((param.description or "").strip() for param in params.values())
    assert "period" not in params and "epoch" not in params


def test_fetch_without_stored_star_downloads_only_the_band(offline):
    table = lc_discovery.search("aavso_aid", object_name="SS Cyg")
    key = _rows_by_filter(table)["AAVSO V"]["lc_key"]
    for path in config.CACHE_DIR.iterdir():
        path.unlink()
    payload = lc_discovery.fetch(key)
    assert offline["observations"][-1] == (SSCYG_AUID, None, None, "V")
    assert "band=V" in payload.decode("utf-8")
    lc_discovery.fetch(key)
    assert offline["observations"][-1] == (SSCYG_AUID, None, None, "V")
    assert len(offline["observations"]) == 2  # the band answer was stored


def test_force_refresh_and_purge(offline):
    table = lc_discovery.search("aavso_aid", object_name="SS Cyg")
    key = _rows_by_filter(table)["AAVSO V"]["lc_key"]
    lc_discovery.fetch(key, force_refresh=True)
    assert offline["observations"][-1] == (SSCYG_AUID, None, None, "V")
    assert lc_discovery.purge_cache(key) is True
    assert lc_discovery.purge_cache(key) is False


def test_non_numeric_optional_value_is_issued_as_text():
    rows = observations.band_rows(WINDOW, "V", url="u")
    rows[0][config.EXPECTED_COLUMNS.index("airmass")] = "high"
    table = votable.build_table(rows, url="u")
    assert table["airmass"].dtype.kind == "U"
    assert "Issued as text" in table["airmass"].description


def test_non_numeric_magnitude_is_a_format_error():
    rows = observations.band_rows(WINDOW, "V", url="u")
    rows[0][config.EXPECTED_COLUMNS.index("mag")] = "<12.5"
    with pytest.raises(ProviderResponseFormatError, match="not a number"):
        votable.build_table(rows, url="u")


def test_cache_paths_are_safe_and_distinct(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path)
    whole = cache.path_for(SSCYG_AUID, None, None)
    window = cache.path_for(SSCYG_AUID, 2460300.0, 2460302.0)
    band = cache.path_for(SSCYG_AUID, None, None, "Vis.")
    assert len({whole, window, band}) == 3
    assert cache.path_for(SSCYG_AUID, None, None, "N/A").name.count("/") == 0


# --- transport -------------------------------------------------------------------------------


class _Response:
    def __init__(self, status, content_type, text):
        self.status_code = status
        self.headers = {"Content-Type": content_type}
        self.text = text
        self.content = text.encode()
        self.url = "https://vsx.aavso.org/index.php?view=api.delim"
        self.encoding = "utf-8"

        class _Elapsed:
            @staticmethod
            def total_seconds():
                return 0.0

        self.elapsed = _Elapsed()


def test_challenge_page_is_a_format_error(monkeypatch):
    monkeypatch.setattr(config, "MIN_SECONDS_BETWEEN_REQUESTS", 0.0)
    monkeypatch.setattr(
        client.requests, "get", lambda *a, **k: _Response(200, "text/html", "<html>Just a moment...</html>")
    )
    with pytest.raises(ProviderResponseFormatError, match="expected text/plain"):
        client.fetch_observations(SSCYG_AUID)


def test_http_error_is_unavailable(monkeypatch):
    monkeypatch.setattr(config, "MIN_SECONDS_BETWEEN_REQUESTS", 0.0)
    monkeypatch.setattr(client.requests, "get", lambda *a, **k: _Response(403, "text/html", ""))
    with pytest.raises(ProviderUnavailableError, match="HTTP 403"):
        client.fetch_object("SS Cyg")


def test_unknown_object_answer_gives_none(monkeypatch):
    monkeypatch.setattr(config, "MIN_SECONDS_BETWEEN_REQUESTS", 0.0)
    text = (DATA / "vsx_object_unknown.xml").read_text()
    monkeypatch.setattr(
        client.requests, "get", lambda *a, **k: _Response(200, "text/xml; charset=utf-8", text)
    )
    assert client.fetch_object("XX Nonexistent 123") is None


def test_observation_url_is_the_request():
    url = client.observation_url(SSCYG_AUID, fromjd=2460300.0, band="V")
    assert url == (
        "https://vsx.aavso.org/index.php?view=api.delim&ident=000-BCP-220"
        "&delimiter=%40%40%40&fromjd=2460300.0&band=V"
    )


# --- live ------------------------------------------------------------------------------------


@pytest.mark.integration
def test_live_name_search_and_fetch(tmp_path, monkeypatch):
    """AA And by name: one V row with hundreds of points; fetch issues a readable VOTable."""
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path)
    table = lc_discovery.search("aavso_aid", object_name="AA And")
    rows = _rows_by_filter(table)
    assert "AAVSO V" in rows and rows["AAVSO V"]["n_points"] >= 521
    payload = lc_discovery.fetch(rows["AAVSO V"]["lc_key"])
    volc = read_lightcurve(io.BytesIO(payload), filename="aavso.vot", strict=True)
    assert len(volc.table) == rows["AAVSO V"]["n_points"]
