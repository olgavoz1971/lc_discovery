"""Tests for the issued FRAM VOTable and the plugin class (offline)."""

from __future__ import annotations

import io

import numpy as np
import pytest
from astropy.io.votable import parse
from test_fram_search import DEC, RA, archive, row, votable  # noqa: F401  (archive is a fixture)
from volightcurve import VOLightCurve

from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.fram.provider import FramProvider


def key(band="V", radius=40.0):
    return encode_lc_key("fram", {"ra": RA, "dec": DEC, "radius": radius, "band": band})


def issue(state, band="V"):
    state["answers"] = [(200, votable(
        row("cta-s1", "WF0", band, 9.28, 19, 1, mjd=59000.5),
        row("cta-s1", "WF0", band, 12.5, 30, 1, mjd=59000.5),
        row("auger", "WF8", band, 9.31, 2, 2, good=0, mjd=59001.5),
        row("auger", "WF8", "other", 5.0, 2, 3),
    ))]  # fmt: skip
    return FramProvider().fetch_lightcurve(key(band))


def text(payload):
    return " ".join(str(parse(io.BytesIO(payload)).get_first_table().description).split())


def test_clean_rows_are_issued_unchanged(archive):  # noqa: F811
    table = VOLightCurve(io.BytesIO(issue(archive))).table
    assert list(table["mjd"]) == [59000.5] and list(table["mag"]) == [9.28]
    assert list(table["site"]) == ["cta-s1"] and list(table["image_id"]) == [1]
    assert np.allclose(table["distance_arcsec"], [19], atol=1e-3)
    assert "good" not in table.colnames and "is_target" not in table.colnames  # always 1
    assert "filter" not in archive["calls"][0]  # the quality cuts must be those of the search


def test_time_system_names_what_is_unknown(archive):  # noqa: F811
    document = parse(io.BytesIO(issue(archive)))
    system = document.resources[0].time_systems[0]
    assert (float(system.timeorigin), system.timescale, system.refposition) == (2400000.5, "UTC", "UNKNOWN")
    field = {item.name: item for item in document.get_first_table().fields}["mjd"]
    assert field.ref == system.ID and "start or the middle" in " ".join(field.description.split())


def test_calibration_of_a_standard_band(archive):  # noqa: F811
    curve = VOLightCurve(io.BytesIO(issue(archive, "B")))
    [photdm] = curve.calibrations["mag"]
    assert photdm.filter.filter_id == "Generic/Johnson.B" and photdm.filter.name == "B"
    assert photdm.photcal.zp_flux.value == 4323.9083402529 and photdm.photcal.mag_sys == "Vega"
    assert "choice of lc_discovery" in " ".join(photdm.photcal.description.split())
    # One measure group; only mag has a PHOTCAL group; no quality flag.
    assert set(curve.calibrations) == {"mag"}
    [measurement] = curve.measurements
    assert measurement.columns("time") == ["mjd"] and measurement.columns("flag") == []
    assert sorted(measurement.columns("ancillary")) == sorted(
        ["flags", "fwhm", "std", "nstars", "color_term", "distance_arcsec", "ccd"])
    assert curve.error_link("mag").column == "magerr"


@pytest.mark.parametrize("band", ["N", "z", "U"])
def test_nothing_is_invented_for_the_other_bands(archive, band):  # noqa: F811
    [photdm] = VOLightCurve(io.BytesIO(issue(archive, band))).calibrations["mag"]
    assert photdm.photcal.zp_flux is None and photdm.photcal.mag_sys is None
    assert photdm.filter.filter_id is None and photdm.filter.name == band
    assert "unknown" in " ".join(photdm.photcal.description.split())


def test_the_table_explains_itself(archive):  # noqa: F811
    words = text(issue(archive))
    for part in ("1 of the 3 measurements", "1 that do not pass", "1 that are probably another object",
                 "refposition is UNKNOWN"):  # fmt: skip
        assert part in words


def test_band_without_good_points_is_an_error(archive):  # noqa: F811
    archive["answers"] = [(200, votable(row("auger", "WF8", "V", 9.3, 1, 1, good=0)))]
    with pytest.raises(ValueError, match="no good measurements in the band V"):
        FramProvider().fetch_lightcurve(key())


def test_search_by_name_alone_sends_nothing(archive):  # noqa: F811
    assert len(FramProvider().search_catalog(object_name="WASP-18")) == 0 and archive["calls"] == []


def test_search_and_download_send_the_same_request(archive):  # noqa: F811
    archive["answers"] = [(200, votable(row("auger", "WF8", "V", 9.3, 1, 1)))]
    provider = FramProvider()
    rows = provider.search_catalog(ra_deg=RA, dec_deg=DEC, radius_arcsec=40.0)
    provider.fetch_lightcurve(rows["lc_key"][0])
    assert archive["calls"][1] == archive["calls"][2] and archive["calls"][1]["sr"] == "0.0027778"


def test_address_of_the_full_table(archive):  # noqa: F811
    infos = {item.name: item.value for item in parse(io.BytesIO(issue(archive))).resources[0].infos}
    assert infos["full_table"].endswith("votable?ra=24.3543000&dec=-45.6778000&sr=0.0111111")
