"""Tests for the issued Hipparcos VOTable and the plugin class (offline)."""

from __future__ import annotations

import io
from types import SimpleNamespace

import pytest
import requests
from astropy.io.votable import parse
from test_hipparcos_lightcurve import page
from test_hipparcos_search import BARNARD, POLARIS, star_list, star_table  # noqa: F401  (star_list is a fixture)
from volightcurve import VOLightCurve

from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.hipparcos import lightcurve
from lc_discovery.providers.hipparcos.provider import HipparcosProvider

KEY = {"hip": 11767, "ra": 37.94614689, "dec": 89.26413805}


def issue(monkeypatch, key=KEY, **options):
    response = requests.Response()
    response.status_code = 200
    response._content = page(**options).encode()
    monkeypatch.setattr(lightcurve.requests, "get", lambda *args, **kwargs: response)
    return HipparcosProvider().fetch_lightcurve(encode_lc_key("hipparcos", key))


def description(payload):
    return " ".join(str(parse(io.BytesIO(payload)).get_first_table().description).split())


def test_all_transits_are_issued_unchanged(monkeypatch):
    table = VOLightCurve(io.BytesIO(issue(monkeypatch))).table
    assert list(table["time"][:2]) == [7886.64714, 7941.63805]
    assert list(table["mag"][:2]) == [2.1067, 2.0942] and list(table["mag_err"][:2]) == [0.004, 0.002]
    assert list(table["flag"]) == [1, 0, 264, 256, 9, 17, 2, 64]
    assert list(table["is_accepted"]) == [1, 1, 0, 0, 0, 0, 1, 1]


def test_time_and_epoch_share_one_time_system(monkeypatch):
    payload = issue(monkeypatch)
    document = parse(io.BytesIO(payload))
    table = document.get_first_table()
    epoch = {param.name: param for param in table.params}["epoch"]
    time = {field.name: field for field in table.fields}["time"]
    system = document.resources[0].time_systems[0]
    assert epoch.value == 8501.59 and epoch.ref == time.ref == system.ID
    assert (float(system.timeorigin), system.timescale, system.refposition) == (2440000.0, "TT", "BARYCENTER")
    curve = VOLightCurve(io.BytesIO(payload))
    assert curve.get_epoch_jd() == pytest.approx(2448501.59, abs=1e-9)
    assert curve.table.meta["period"] == 3.9707


def test_calibration_and_labels(monkeypatch):
    curve = VOLightCurve(io.BytesIO(issue(monkeypatch)))
    photdm = curve.photdms["mag"]
    assert photdm.filter.filter_id == "Hipparcos/Hipparcos.Hp"
    assert photdm.photcal.zp_flux.value == pytest.approx(3680.7937462485) and photdm.photcal.mag_sys == "Vega"
    assert curve.error_link("mag").column == "mag_err"
    labels = curve.list_label_candidates()
    assert labels[0] == "is_accepted" and "flag" in labels


def test_position_is_given_for_its_epoch_or_not_at_all(monkeypatch):
    document = parse(io.BytesIO(issue(monkeypatch)))
    system = document.resources[0].coordinate_systems[0]
    params = {param.name: param for param in document.get_first_table().params}
    assert (system.system, system.epoch) == ("ICRS", "J1991.25")
    assert params["ra"].value == 37.94614689 and params["ra"].ref == system.ID
    document = parse(io.BytesIO(issue(monkeypatch, key={"hip": 11767})))
    assert "ra" not in {param.name for param in document.get_first_table().params}


def test_star_without_a_period_has_no_parameter(monkeypatch):
    document = parse(io.BytesIO(issue(monkeypatch, period="")))
    names = {param.name for param in document.get_first_table().params}
    assert "period" not in names and "epoch" in names


def test_document_explains_itself(monkeypatch):
    payload = issue(monkeypatch)
    text = description(payload)
    for part in ("ESA's astrometry satellite", "HIPcatalogueSearch.html", "Section 2.5", "One row is", "4 of 8 rows",
                 "flag bits 3, 4, 5, 7, 8", "first zero phase"):  # fmt: skip
        assert part in text
    assert "WARNING" not in text and "double system" not in text
    document = parse(io.BytesIO(payload))
    links = {info.name: info.value for info in document.resources[0].infos}
    assert links["source"].endswith("HIPcatalogueSearch.pl?hipepId=11767") and links["documentation"].startswith("https")
    # The writer breaks long words, so an address in a description must be short.
    assert "https://hipparcos-tools.cosmos.esa.int/HIPcatalogueSearch.html" in payload.decode()
    assert payload.decode().count("https://www.cosmos.esa.int/web/hipparcos/catalogues") == 2
    assert all(field.description and field.ucd for field in document.get_first_table().fields)
    assert "a choice of lc_discovery" in " ".join(str(document.resources[0].groups[0].description).split())


@pytest.mark.parametrize("options, part", [
    ({"component": "*"}, "combined light of a double system"),
    ({"component": "B", "accepted": 5}, "Bit 4 (possible interfering object) is accepted here"),
    ({"accepted": 7}, "WARNING: the two numbers differ"),
])
def test_warnings_for_special_stars(monkeypatch, options, part):
    assert part in description(issue(monkeypatch, **options))


def test_search_by_name_number_and_position(star_list):  # noqa: F811
    star_list["table"] = star_table(POLARIS)
    provider = HipparcosProvider()
    for option in ({"object_name": "HIP 11767"}, {"archive_id": "11767"}, {"archive_id": "HIP 11767"}):
        assert list(provider.search_catalog(**option)["object_name"]) == ["HIP 11767"]
    assert all(query.endswith("hip = 11767") for query in star_list["queries"])
    star_list["table"] = star_table(BARNARD)
    position = {"ra_deg": 269.4520751, "dec_deg": 4.6933909, "radius_arcsec": 10.0}
    assert len(provider.search_catalog(**position)) == 0
    assert len(provider.search_catalog(**position, centre_epoch=2000.0)) == 1


def test_other_names_go_to_the_resolver(star_list):  # noqa: F811
    provider = HipparcosProvider()
    assert len(provider.search_catalog(object_name="Polaris")) == 0 and star_list["queries"] == []
    assert provider.resolve_target_name("Polaris") is None
    simbad = SimpleNamespace(identifiers=["* alf UMi", "HD 8890", "HIP 11767"])
    assert provider.pick_archive_id_from_simbad(simbad).archive_id == "11767"


def test_incomplete_key_is_refused(monkeypatch):
    with pytest.raises(ValueError, match="incomplete"):
        issue(monkeypatch, key={"star": 1})
