"""Tests for the NGTS DR2 plugin (offline). The values are from the archive, 2026-12-16."""

from __future__ import annotations

import io

import numpy as np
import pytest
from astropy.io.votable import parse
from astropy.table import MaskedColumn, Table
from volightcurve import VOLightCurve

from lc_discovery.catalog_schema import read_discovery_truncation_meta
from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.ngts_dr2 import archive, config
from lc_discovery.providers.ngts_dr2.provider import NgtsDr2Provider

STAR = "NGTSJ053202.8-361347"
OTHER = "NGTSJ053202.6-361326"


def source(name=STAR, ra=83.0120632853948, dec=-36.22984711264595, mag=14.5957, counts=(0, 1, 1, 1),
           flux=218.46893, n_points=5):
    return (name, ra, dec, mag, flux, n_points, *counts)


def source_table(*rows):
    names = ["SOURCE_ID", "RA_NGTS", "DEC_NGTS", "NGTS_MAG", "FLUX_MEAN", "NPTS_TOTAL",
             "FLAG_CNT_0", "FLAG_CNT_2", "FLAG_CNT_3", "FLAG_CNT_4"]
    return Table(rows=list(rows) or None, names=names,
                 dtype=[str, float, float, float, float, int, int, int, int, int])


def curve_table():
    return Table({
        "hjd": [2457607.856747685, 2457607.8565972224, 2457607.856898148, 2457607.857048611, 2457607.8571990742],
        "sysflux": MaskedColumn(np.array([621.62994, 607.77954, 0.0, 588.8, 597.5], "f4"), mask=[0, 0, 0, 1, 0]),
        "flux_err": MaskedColumn(np.array([12.203605, 12.068288, 11.7, 11.9, 11.99], "f4"), mask=[0, 0, 0, 1, 0]),
        "flag": [0, 0, 8, 0, 20],
    })


@pytest.fixture
def ngts_archive(monkeypatch):
    """Answers the queries with ``state``; records them."""
    state = {"stars": source_table(source()), "curve": curve_table(), "same_counts": source_table(),
             "queries": []}

    def fake(tap_url, adql, *, dialect, maxrec=None):
        state["queries"].append((adql, maxrec))
        if "npts_total = " in adql:
            if isinstance(state["same_counts"], Exception):
                raise state["same_counts"]
            return state["same_counts"].copy()
        return state["curve" if "NGTS_LC_V2" in adql else "stars"].copy()

    monkeypatch.setattr(archive, "run_tap_sync_query", fake)
    return state


def fetch(source_id=STAR):
    return NgtsDr2Provider().fetch_lightcurve(encode_lc_key("ngts_dr2", {"source_id": source_id}))


def search(radius=30.0):
    return NgtsDr2Provider().search_catalog(ra_deg=83.0120632853948, dec_deg=-36.22984711264595, radius_arcsec=radius)


def infos(payload):
    return {info.name: str(info.value) for info in parse(io.BytesIO(payload)).resources[0].infos}


def test_search_lists_the_nearest_first(ngts_archive):
    ngts_archive["stars"] = source_table(source(OTHER, 83.0108543, -36.2239253, 15.3007), source())
    table = search()
    assert list(table["object_name"]) == [STAR, OTHER]
    assert table["distance_arcsec"][1] == pytest.approx(21.6, abs=0.1)
    assert list(table["n_points"]) == [5, 5]
    assert not any("WARNING" in note for note in table["provider_note"])
    adql, maxrec = ngts_archive["queries"][0]
    assert "CIRCLE('', 83.01206329, -36.22984711, 0.00833333)" in adql
    assert maxrec == 1_000_000


def test_only_stars_of_affected_fields_have_a_warning(ngts_archive):
    assert len(config.AFFECTED_FIELDS) == 28
    ngts_archive["stars"] = source_table(source(n_points=208706), source(OTHER, dec=-36.2301, n_points=154754))
    affected, good = search()["provider_note"]
    assert affected.startswith("WARNING") and "NG0532-3633" in affected
    assert "WARNING" not in good and "15 arcsec" in good


def test_nothing_found_and_name_alone_are_empty(ngts_archive):
    ngts_archive["stars"] = source_table()
    assert len(search()) == 0
    count = len(ngts_archive["queries"])
    assert len(NgtsDr2Provider().search_catalog(object_name="NGTS-1")) == 0
    assert len(ngts_archive["queries"]) == count


def test_long_list_is_cut_with_a_warning(ngts_archive):
    ngts_archive["stars"] = source_table(*(source(dec=-36.2 - i / 1000) for i in range(120)))
    table = search(radius=3600)
    may_be, detail = read_discovery_truncation_meta(table)
    assert len(table) == 100 and may_be and "nearest 100" in detail


def test_values_are_unchanged_and_sorted_by_time(ngts_archive):
    table = VOLightCurve(io.BytesIO(fetch())).table
    assert list(table["hjd"]) == sorted(curve_table()["hjd"])
    flux = np.ma.asarray(table["flux"])
    assert np.ma.getmaskarray(flux).tolist() == [False, False, False, True, False]
    assert flux[:3].tolist() == pytest.approx([607.77954, 621.62994, 0.0])
    assert list(table["flag"]) == [0, 0, 8, 0, 20]
    assert ngts_archive["queries"][-1][1] == 1_000_000


def test_fitting_light_curve_says_so(ngts_archive):
    payload = fetch()
    assert infos(payload)["assignment_check"].startswith("OK")
    text = str(parse(io.BytesIO(payload)).get_first_table().description)
    assert text.startswith(f"Light curve of {STAR}")


def check_of(payload):
    return " ".join(infos(payload)["assignment_check"].split())


def test_wrong_light_curve_is_issued_with_a_warning_and_the_star_that_fits(ngts_archive, caplog, monkeypatch):
    monkeypatch.setattr(config, "MIN_GOOD_POINTS", 2)
    ngts_archive["stars"] = source_table(source(counts=(0, 153, 230, 94)))
    ngts_archive["same_counts"] = source_table(source(OTHER, flux=610.0), source("NGTSJ053300.0-360000", flux=90.0))
    payload = fetch()
    check = check_of(payload)
    assert check.startswith(f"WARNING: WRONG LIGHT CURVE. ESO gives it under the name {STAR}")
    assert "(0, 1, 1, 1) in the light curve, (0, 153, 230, 94) in the star list" in check
    assert "614.7 adu/s (median) in the light curve, 218.5 adu/s (mean) in the star list" in check
    assert f"SUGGESTION: it fits {OTHER}" in check and "2 star(s) of the field" in check
    document = parse(io.BytesIO(payload)).get_first_table()
    assert str(document.description).startswith("WARNING: WRONG LIGHT CURVE")
    assert {param.name: param.value for param in document.params}["object_name"] == STAR
    assert len(VOLightCurve(io.BytesIO(payload)).table) == 5
    assert "WRONG LIGHT CURVE" in caplog.text
    assert ngts_archive["queries"][-1][0].endswith(
        "WHERE npts_total = 5 AND flag_cnt_0 = 0 AND flag_cnt_2 = 1 AND flag_cnt_3 = 1 AND flag_cnt_4 = 1"
    )


@pytest.mark.parametrize("same_counts, text", [
    (source_table(), "No star of the field"),
    (source_table(source(OTHER, flux=610.0), source("NGTSJ053300.0-360000", flux=620.0)), "the flux fits 2 of them"),
    (source_table(source(OTHER, flux=90.0)), "the flux fits 0 of them"),
    (ValueError("service failed"), "the query failed"),
])
def test_no_star_is_suggested_without_a_single_fit(ngts_archive, monkeypatch, same_counts, text):
    monkeypatch.setattr(config, "MIN_GOOD_POINTS", 2)
    ngts_archive["stars"] = source_table(source(counts=(0, 153, 230, 94)))
    ngts_archive["same_counts"] = same_counts
    check = check_of(fetch())
    assert "WRONG LIGHT CURVE" in check and text in check and "SUGGESTION" not in check


def test_equal_flags_with_another_flux_are_a_warning(ngts_archive, monkeypatch):
    monkeypatch.setattr(config, "MIN_GOOD_POINTS", 2)
    assert check_of(fetch()).startswith("WARNING: this can be a wrong light curve. The flags fit")
    ngts_archive["stars"] = source_table(source(flux=610.0))
    assert check_of(fetch()).startswith("OK")


def test_time_filter_and_no_zero_point(ngts_archive):
    lightcurve = VOLightCurve(io.BytesIO(fetch()))
    assert (lightcurve.timesys.refposition, lightcurve.timesys.timescale) == ("HELIOCENTER", "UTC")
    [photdm] = lightcurve.calibrations["flux"]
    assert photdm.filter.filter_id == "Paranal/NGTS.NGTS"
    # No zero point is written; the reader shows the PhotDM 1.1 default reference (0 mag) as a default.
    assert photdm.photcal.zp_flux is None and photdm.photcal.zero_point.reference_is_default
    [measurement] = lightcurve.measurements
    assert measurement.columns("time") == ["hjd"] and measurement.columns("flag") == ["flag"]
    assert lightcurve.error_link("flux").column == "flux_err"
    assert str(lightcurve.table["flux"].unit) == "adu / s"


def test_catalogue_magnitude_is_a_parameter(ngts_archive):
    payload = fetch()
    params = {param.name: param for param in parse(io.BytesIO(payload)).get_first_table().params}
    assert params["ngts_mag"].value == pytest.approx(14.5957) and str(params["ngts_mag"].unit) == "mag"
    assert "not a zero point" in params["ngts_mag"].description
    ngts_archive["stars"] = source_table(source(mag=np.nan))
    assert "ngts_mag" not in {param.name for param in parse(io.BytesIO(fetch())).get_first_table().params}


def test_document_explains_itself(ngts_archive):
    document = parse(io.BytesIO(fetch()))
    table = document.get_first_table()
    text = " ".join(str(table.description).split())
    assert "28 of the 72 NGTS fields" in text and "only relative photometry" in text
    assert "relative photometry" in str(document.resources[0].groups[0].description)


@pytest.mark.parametrize("name", ["", "WASP-18", "NGTSJ053202.8-361347' OR '1'='1"])
def test_wrong_name_is_refused_without_a_query(ngts_archive, name):
    with pytest.raises(ValueError, match="not an NGTS source name"):
        fetch(name)
    assert ngts_archive["queries"] == []


def test_incomplete_light_curve_is_an_error(ngts_archive):
    ngts_archive["curve"] = curve_table()[:3]
    with pytest.raises(ProviderResponseFormatError, match="3 rows, the star list says 5"):
        fetch()


def test_unknown_columns_are_an_error(ngts_archive):
    ngts_archive["curve"].rename_column("sysflux", "flux")
    with pytest.raises(ProviderResponseFormatError, match="unexpected columns"):
        fetch()


def test_unknown_star_is_an_error(ngts_archive):
    ngts_archive["stars"] = source_table()
    with pytest.raises(ValueError, match="0 stars with the name"):
        fetch()
