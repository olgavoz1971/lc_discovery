"""Tests for the issued MMT-9 VOTable and the plugin class (offline)."""

from __future__ import annotations

import io
import re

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


def test_calibration(mmt_archive):  # noqa: F811
    photdm = VOLightCurve(io.BytesIO(issue(mmt_archive))).photdms["mag"]
    assert photdm.filter.filter_id == "Generic/Johnson.V" and photdm.photcal.mag_sys == "Vega"
    assert photdm.photcal.zp_flux.value == 3617.5031467419
    assert "choice of lc_discovery" in " ".join(photdm.photcal.description.split())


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
    for part in (words, "2 of the 3 measurements of the archive are given; 1 do not pass", "Not stated by the archive",
                 "mag + (B-V) * color_term"):  # fmt: skip
        assert part in text
    infos = {item.name: item.value for item in document.resources[0].infos}
    sr = "0.0008333" if catalogued else "0.0041667"
    assert infos["full_table"].endswith(f"/text?ra=346.3451700&dec=47.6763100&sr={sr}")
    identifiers = re.findall(rb'\bID="([^"]+)"', payload)
    assert len(identifiers) == len(set(identifiers))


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
