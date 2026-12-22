"""Tests for the issued MMT-9 VOTable and the plugin class (offline)."""

from __future__ import annotations

import io

import numpy as np
import pytest
from astropy.io.votable import parse
from test_mmt9_search import DEC, HEAD, RA, line, mmt_archive  # noqa: F401  (mmt_archive is a fixture)
from volightcurve import VOLightCurve

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.mmt9.provider import Mmt9Provider


def key(catalogued=True):
    return encode_lc_key("mmt9", {"ra": RA, "dec": DEC, "catalogued": catalogued})


def good(*points):
    return "# MJD Mag Magerr\n" + "".join(f"{mjd} {mag + 0.02674} 0.02\n" for mjd, mag in points)


def issue(state, catalogued=True, points=((57000.5, 10.8), (57002.5, 10.9))):
    cat = int(catalogued)
    rows = [line(cat=cat), line(cat=cat, mjd=57001.5, mag=6.6, flags=512),
            line(cat=cat, mjd=57002.5, mag=10.9, channel=5), line(cat=1 - cat, mjd=57003.5, mag=12.0)]  # fmt: skip
    state["answers"] = [(200, HEAD + "".join(rows)), (200, good(*points))]
    return Mmt9Provider().fetch_lightcurve(key(catalogued))


def test_good_rows_are_issued_unchanged(mmt_archive):  # noqa: F811
    table = VOLightCurve(io.BytesIO(issue(mmt_archive))).table
    assert list(table["mjd"]) == [57000.5, 57002.5] and list(table["mag"]) == [10.8, 10.9]
    assert list(table["channel"]) == [3, 5] and list(table["color_term"]) == [0.1, 0.1]
    assert np.ma.getmaskarray(table["centroid_offset"]).all()  # nan in the archive
    assert [(page, params["sr"]) for page, params in mmt_archive["calls"]] == [
        ("text", "0.0008333"), ("mjd", "0.0008333")]  # fmt: skip


def test_two_cameras_at_the_same_time_are_told_apart(mmt_archive):  # noqa: F811
    rows = line(channel=1, mag=10.8) + line(channel=2, mag=9.9)
    mmt_archive["answers"] = [(200, HEAD + rows), (200, good((57000.5, 10.8)))]
    table = VOLightCurve(io.BytesIO(Mmt9Provider().fetch_lightcurve(key()))).table
    assert list(table["channel"]) == [1]


def test_both_magnitudes_have_their_own_calibration(mmt_archive):  # noqa: F811
    curve = VOLightCurve(io.BytesIO(issue(mmt_archive)))
    assert list(curve.table["mag_calib"]) == pytest.approx([10.82674, 10.92674])
    assert list(curve.table["mag_calib_err"]) == list(curve.table["mag_err"])
    assert curve.error_link("mag").column == "mag_err" and curve.error_link("mag_calib").column == "mag_calib_err"
    ([white], [v_band]) = curve.calibrations["mag"], curve.calibrations["mag_calib"]
    assert set(curve.calibrations) == {"mag", "mag_calib"}
    by_value = {m.values()[0]: m for m in curve.measurements}
    assert sorted(by_value) == ["mag", "mag_calib"]
    for measurement in by_value.values():
        assert measurement.columns("flag") == []
        assert "channel" in measurement.columns("ancillary") and "x" not in measurement.columns("ancillary")
    assert white is not v_band and white.filter.name == "Clear"
    assert (white.filter.filter_id or None, white.photcal.zp_flux, white.photcal.mag_sys or None) == (None, None, None)
    assert "not a magnitude in V" in " ".join(white.photcal.description.split())
    assert v_band.filter.filter_id == "Generic/Johnson.V" and v_band.photcal.mag_sys == "Vega"
    assert v_band.photcal.zp_flux.value == 3617.5031467419
    assert "choice of lc_discovery" in " ".join(v_band.photcal.description.split())


def test_the_colour_used_by_the_archive_is_given(mmt_archive):  # noqa: F811
    params = {item.name: item.value for item in parse(io.BytesIO(issue(mmt_archive))).get_first_table().params}
    assert params["b_v_used"] == 0.2674


def test_a_table_without_the_colour_is_an_error(mmt_archive):  # noqa: F811
    mmt_archive["answers"] = [(200, HEAD.split("\n", 1)[1] + line())]
    with pytest.raises(ProviderResponseFormatError, match="B-V"):
        Mmt9Provider().fetch_lightcurve(key())


def test_unknown_time_system_and_the_epoch_of_the_position(mmt_archive):  # noqa: F811
    resource = parse(io.BytesIO(issue(mmt_archive))).resources[0]
    system = resource.time_systems[0]
    assert (float(system.timeorigin), system.timescale, system.refposition) == (2400000.5, "UNKNOWN", "UNKNOWN")
    frame = resource.coordinate_systems[0]
    assert (frame.system, str(frame.epoch)) == ("ICRS", "J2015.5")
    resource = parse(io.BytesIO(issue(mmt_archive, catalogued=False))).resources[0]
    assert len(resource.coordinate_systems) == 0


@pytest.mark.parametrize("catalogued, words", [(True, "same in all years"), (False, "can be different objects")])
def test_the_table_explains_itself(mmt_archive, catalogued, words):  # noqa: F811
    payload = issue(mmt_archive, catalogued)
    document = parse(io.BytesIO(payload))
    text = " ".join(str(document.get_first_table().description).split())
    assert words in text and "2 of the 3 measurements" in text
    infos = {item.name: item.value for item in document.resources[0].infos}
    sr = "0.0008333" if catalogued else "0.0041667"
    assert infos["full_table"].endswith(f"/text?ra=346.3451700&dec=47.6763100&sr={sr}")


def test_tables_that_do_not_agree_are_an_error(mmt_archive):  # noqa: F811
    with pytest.raises(ProviderResponseFormatError, match="do not agree"):
        issue(mmt_archive, points=((59999.5, 10.8),))


def test_star_without_good_points_is_an_error(mmt_archive):  # noqa: F811
    with pytest.raises(ValueError, match="none of the 3 measurements"):
        issue(mmt_archive, points=())


@pytest.mark.parametrize("text", ["", "<html>maintenance</html>", "# MJD Mag Magerr\n57000.5 10.8\n"])
def test_unexpected_table_of_good_points(mmt_archive, text):  # noqa: F811
    mmt_archive["answers"] = [(200, HEAD + line()), (200, text)]
    with pytest.raises(ProviderResponseFormatError, match="good points"):
        Mmt9Provider().fetch_lightcurve(key())


def test_search_by_name_alone_sends_nothing(mmt_archive):  # noqa: F811
    assert len(Mmt9Provider().search_catalog(object_name="AA And")) == 0 and mmt_archive["calls"] == []
