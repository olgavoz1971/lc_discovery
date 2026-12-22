"""Tests for the light curve download of ASAS-SN Sky Patrol V3 (offline).

The tables are small ones in the form V3 sent on 2026-12-15.
"""

from __future__ import annotations

import io
import re

import numpy as np
import pytest
from astropy.io.votable import parse
from astropy.table import Table
from volightcurve import VOLightCurve

from lc_discovery.errors import ProviderResponseFormatError, ProviderUnavailableError
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.asassn import v3_lightcurve
from lc_discovery.providers.asassn.provider import AsassnProvider
from lc_discovery.providers.asassn.v3_client import SkyPatrolNotFoundError

NAMES = ["bjd", "camera", "image_num", "field", "band", "flux", "flux_err", "mag", "mag_err",
         "limit", "detected", "quality"]
NAN = float("nan")
META = {
    "object": {"name": "MASTER OT J0", "ra": 9.7, "dec": 40.8,
               "transient_meta": {"tns_name": "AT 2025abao"}},
    "release_id": "rel-1",
    "citation": "Please cite V3",
    "acknowledgement": "Thanks",
}


def table(*rows, names=NAMES, **meta):
    return Table(rows=list(rows), names=names, meta={**META, **meta})


def red(**meta):
    return table(
        (2459002.5, "bB", 2, "F1", "g", 2.0, 0.1, 17.1, 0.05, 18.0, 1, 0),
        (2459001.5, "bB", 1, "F1", "g", 0.2, 0.1, 18.3, 99.999, 18.3, 0, 8),  # a star's limit
        (2459000.5, "bb", 1, "F1", "V", 1.0, 0.1, 17.9, 0.1, 18.1, 1, 0),
        **meta,
    )


def sub(**meta):
    references = [
        {"field": "F1", "camera": "bB", "band": "g", "flux_mjy": 0.5, "flux_err_mjy": 0.04},
        {"field": "F1", "camera": "bb", "band": "V", "flux_mjy": 0.7, "flux_err_mjy": 0.05},
    ]
    return table(
        (2459002.5, "bB", 2, "F1", "g", 1.5, 0.1, 17.4, 0.07, 17.9, 1, 0, 0),
        (2459003.5, "bB", 3, "F1", "g", -0.3, 0.1, NAN, NAN, 17.8, 0, 4, 0),
        names=[*NAMES, "reference_index"],
        **{"reference_fluxes": references, "live": {"images": ["bB000003"]}, **meta},
    )


@pytest.fixture
def v3(monkeypatch):
    """Answers by product, and the requests that were sent."""
    answers = {"red": red(), "sub": sub()}
    requests = []

    def get_ecsv(path, params):
        requests.append((path, params))
        answer = answers[params.get("product", "red")]
        if isinstance(answer, Exception):
            raise answer
        return answer

    monkeypatch.setattr(v3_lightcurve, "get_ecsv", get_ecsv)
    return answers, requests


def fetch(band="g", **key):
    key = key or {"transient_id": "9100"}
    return AsassnProvider().fetch_lightcurve(encode_lc_key("asassn", {**key, "band": band}))


def read(data):
    return parse(io.BytesIO(data)).get_first_table()


def empty(column):
    return list(np.ma.getmaskarray(np.ma.masked_invalid(column)))


def test_two_requests_for_a_transient_and_for_a_star(v3):
    fetch()
    fetch(star_id="77")
    assert v3[1] == [
        ("transients/9100/lc", {"cols": "full", "band": "g", "product": "red"}),
        ("transients/9100/lc", {"cols": "full", "band": "g", "product": "sub"}),
        ("stars/77/lc", {"cols": "full", "band": "g"}),  # V3 refuses product=red for stars
        ("stars/77/lc", {"cols": "full", "band": "g", "product": "sub"}),
    ]


def test_sub_ref_is_sub_plus_the_reference_flux(v3):
    rows = read(fetch()).to_table()
    assert rows["flux_sub_ref"][1] == 1.5 + 0.5
    assert rows["flux_sub_ref"][2] == pytest.approx(-0.3 + 0.5)
    assert list(rows["flux_sub_ref_err"][1:]) == [0.1, 0.1]
    assert list(rows["detected_sub_ref"][1:]) == [1, 0]  # 20 sigma, 2 sigma
    assert rows["mag_sub_ref"][1] == pytest.approx(-2.5 * np.log10(2.0e-3 / 3631.0))
    assert rows["mag_sub_ref_err"][1] == pytest.approx(2.5 / np.log(10) * 0.1 / 2.0)
    assert empty(rows["mag_sub_ref"]) == empty(rows["mag_sub_ref_err"]) == [True, False, True]


def test_image_without_a_reference_has_no_sub_ref(v3):
    v3[0]["sub"]["reference_index"][0] = -1
    rows = read(fetch()).to_table()
    assert rows["flux_sub"][1] == 1.5
    for name in ("flux_sub_ref", "flux_sub_ref_err", "mag_sub_ref", "detected_sub_ref"):
        assert empty(rows[name])[:2] == [True, True], name


@pytest.mark.parametrize("index", [1, 7])  # the V reference; not in the list
def test_wrong_reference_is_an_error(v3, index):
    v3[0]["sub"]["reference_index"][0] = index
    with pytest.raises(ProviderResponseFormatError, match="reference flux of image bB000002"):
        fetch()


def test_every_image_of_any_type_is_one_row(v3):
    rows = read(fetch()).to_table()
    assert list(rows["bjd"]) == [2459001.5, 2459002.5, 2459003.5]
    assert empty(rows["flux"]) == [False, False, True]
    for name in ("flux_sub", "flux_sub_ref", "detected_sub", "quality_sub", "detected_sub_ref"):
        assert empty(rows[name]) == [True, False, False], name
    assert rows["flux"][1] == 2.0 and rows["flux_sub"][1] == 1.5 and rows["flux_sub_ref"][1] == 2.0


def test_non_detection_keeps_the_flux_but_has_no_magnitude(v3):
    rows = read(fetch()).to_table()
    assert rows["flux_sub"][2] == -0.3
    assert rows["flux"][0] == 0.2 and rows["limit"][0] == 18.3
    assert empty(rows["mag"]) == empty(rows["mag_err"]) == [True, False, True]
    assert list(rows["detected"][:2]) == [0, 1]


def test_flagged_rows_are_kept(v3):
    rows = read(fetch()).to_table()
    assert list(rows["quality"][:2]) == [8, 0]
    assert list(rows["quality_sub"][1:]) == [0, 4]


def test_columns(v3):
    fields = read(fetch()).fields
    assert [item.name for item in fields] == [
        "bjd", "camera", "field",
        "flux", "flux_err", "mag", "mag_err", "limit", "detected", "quality",
        "flux_sub", "flux_sub_err", "mag_sub", "mag_sub_err", "limit_sub", "detected_sub",
        "quality_sub",
        "flux_sub_ref", "flux_sub_ref_err", "mag_sub_ref", "mag_sub_ref_err", "detected_sub_ref",
    ]
    assert "describes only the excess" in " ".join(
        next(item for item in fields if item.name == "mag_sub").description.split()
    )


def test_each_type_has_its_own_calibration_and_the_time_is_barycentric(v3):
    lightcurve = VOLightCurve(io.BytesIO(fetch()))
    calibrations = lightcurve.calibrations
    for suffix in ("", "_sub", "_sub_ref"):
        [group] = calibrations[f"flux{suffix}"]
        assert calibrations[f"mag{suffix}"] == [group]
        assert group.photcal.zp_flux.value == 3631.0
    assert len({id(calibrations[f"flux{suffix}"][0]) for suffix in ("", "_sub", "_sub_ref")}) == 3
    # One measurement per type: flux and mag are one value; the limit is ancillary.
    by_flux = {measurement.values()[0]: measurement for measurement in lightcurve.measurements}
    assert sorted(by_flux) == ["flux", "flux_sub", "flux_sub_ref"]
    red = by_flux["flux"]
    assert red.values() == ["flux", "mag"]
    assert red.owner_of("mag_err") == "mag" and red.columns("time") == ["bjd"]
    assert red.role("limit") == "ancillary" and red.columns("flag") == ["quality"]
    assert lightcurve.list_label_candidates()[0] == "camera"
    assert lightcurve.get_flux_colnames() == ["flux", "flux_sub", "flux_sub_ref"]
    timesys = parse(io.BytesIO(fetch())).resources[0].time_systems[0]
    assert (timesys.timescale, timesys.refposition) == ("TDB", "BARYCENTER")


@pytest.mark.parametrize(
    ("band", "zero_point", "identifier", "origin"),
    [
        ("g", "3631", "SLOAN/SDSS.g", "AB system are stated by ASAS-SN"),
        ("V", "3836.3", "Generic/Bessell.V", "identifier and the Vega system are a choice of lc_discovery"),
    ],
)
def test_calibration_says_where_its_values_come_from(v3, band, zero_point, identifier, origin):
    text = fetch(band=band).decode()
    groups = re.findall(r'<GROUP[^>]*name="photcal.*?</GROUP>', text, flags=re.S | re.I)
    assert groups
    for group in groups:
        assert f'value="{zero_point}' in group and f'value="{identifier}"' in group
        assert origin in " ".join(group.split())


def test_description_and_infos(v3):
    votable = parse(io.BytesIO(fetch()))
    text = " ".join(votable.get_first_table().description.split())
    assert "AT 2025abao (transient 9100)" in text
    assert "1 in flux_sub." in text  # one preliminary row
    infos = {info.name: info.value for info in votable.resources[0].infos}
    assert infos["reference_flux"] == "bB F1: 0.5000 +/- 0.0400 mJy"
    assert infos["release_flux"] == "rel-1"
    assert infos["citation_flux"] == "Please cite V3"
    assert "16 NEGATIVE_PIXEL" in infos["quality_bits"]


def test_transient_answer_names_the_preliminary_images_as_pending(v3):
    v3[0]["red"] = red(live={"images": ["bB000001", "bB000002"], "pending": ["bB000002"]})
    assert "1 in flux, 1 in flux_sub." in " ".join(read(fetch()).description.split())


@pytest.mark.parametrize("product", ["red", "sub"])
def test_one_failed_request_fails_the_download(v3, product):
    v3[0][product] = ProviderUnavailableError("busy", url="https://example.org")
    with pytest.raises(ProviderUnavailableError, match="busy"):
        fetch()


def test_object_without_difference_photometry(v3):
    v3[0]["sub"] = SkyPatrolNotFoundError("no data", url="https://example.org")
    result = read(fetch())
    assert "no data in this band for: flux_sub, flux_sub_ref" in " ".join(
        result.description.split()
    )
    assert empty(result.to_table()["flux_sub"]) == [True, True]


def test_band_with_original_images_only(v3):
    result = read(fetch(band="V"))
    assert len(result.to_table()) == 1
    assert "no data in this band for: flux_sub, flux_sub_ref" in " ".join(
        result.description.split()
    )


def test_unknown_object_is_an_error(v3):
    v3[0]["red"] = SkyPatrolNotFoundError("unknown", url="https://example.org")
    with pytest.raises(SkyPatrolNotFoundError):
        fetch()


def test_empty_band_is_an_error(v3):
    for product in v3[0]:
        v3[0][product] = v3[0][product][:0]
    with pytest.raises(ValueError, match="AT 2025abao has no observations in band V"):
        fetch(band="V")


def test_repeated_image_is_an_error(v3):
    v3[0]["red"].add_row(v3[0]["red"][0])
    with pytest.raises(ProviderResponseFormatError, match="bB000002 occurs twice in the red"):
        fetch()


def test_missing_column_is_an_error(v3):
    v3[0]["sub"].remove_column("limit")
    with pytest.raises(ProviderResponseFormatError, match="sub light curve has no column limit"):
        fetch()
