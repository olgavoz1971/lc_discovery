"""Tests for the issued ASAS-3 VOTable and the plugin class (offline)."""

from __future__ import annotations

import io

import numpy as np
import pytest
import test_asas3_search
from astropy.io.votable import parse
from test_asas3_lightcurve import (  # noqa: F401  (asas_archive is a fixture)
    FILE,
    STAR,
    asas_archive,
)
from volightcurve import VOLightCurve

from lc_discovery.catalog_schema import read_discovery_truncation_meta
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.asas3.provider import Asas3Provider

PAIRS = ["mag", *(f"mag_{number}" for number in range(5))]


def fetch(designation=STAR):
    key = encode_lc_key("asas3", {"designation": designation})
    return Asas3Provider().fetch_lightcurve(key)


def read():
    return VOLightCurve(io.BytesIO(fetch()))


def test_all_rows_are_issued_and_marked(asas_archive):  # noqa: F811
    table = read().table
    assert list(table["is_requested"]) == [1, 1, 1, 0]
    assert [str(name) for name in table["designation"]] == [STAR] * 3 + ["013727-4541.0"]
    assert list(table["hjd"]) == [2452521.77412, 2451868.58857, 2455092.79675, 2452521.77412]
    assert list(table["frame"]) == [18454, 60, 327542, 18454]
    assert [str(grade) for grade in table["grade"]] == ["A", "B", "C", "A"]
    assert "flag" not in table.colnames


def test_mag_is_the_aperture_the_archive_chose(asas_archive):  # noqa: F811
    table = read().table
    assert list(table["aperture"]) == [3, 3, 3, 1]
    for row in table:
        chosen = f"mag_{row['aperture']}"
        assert row["mag_err"] == row[f"{chosen}_err"]
        assert row["mag"] is np.ma.masked or row["mag"] == row[chosen]
    assert list(table["mag"][[0, 1, 3]]) == [9.266, 9.248, 9.266]
    assert list(table["mag_err"]) == [0.035, 0.036, 0.034, 0.035]


def test_not_measured_is_empty_and_nothing_else(asas_archive):  # noqa: F811
    table = read().table
    empty = {name: np.ma.getmaskarray(table[name]).tolist() for name in PAIRS}
    only_third = [False, False, True, False]
    assert empty == {
        name: only_third if name in ("mag", "mag_2", "mag_3") else [False] * 4 for name in PAIRS
    }
    document = fetch().decode()
    assert "<TD>29.999" not in document and "<TD>99.999" not in document


def test_calibration_and_time_system(asas_archive):  # noqa: F811
    lightcurve = read()
    assert (lightcurve.timesys.refposition, lightcurve.timesys.timescale) == ("HELIOCENTER", "UTC")
    for name in PAIRS:
        assert lightcurve.error_link(name).column == f"{name}_err"
        [photdm] = lightcurve.calibrations[name]
        assert photdm.filter.filter_id == "Generic/Johnson.V"
        assert photdm.photcal.zp_flux.value == pytest.approx(3617.5031467419)
        assert photdm.photcal.mag_sys == "Vega"
        text = " ".join(photdm.photcal.description.split())
        assert "Tycho" in text and "choice of lc_discovery" in text and "calculated, not measured" in text
    assert set(lightcurve.calibrations) == set(PAIRS)
    by_value = {m.values()[0]: m for m in lightcurve.measurements}
    assert sorted(by_value) == sorted(PAIRS)
    for name, measurement in by_value.items():
        assert measurement.columns("time") == ["hjd"]
        assert measurement.columns("flag") == ["grade"]
        assert measurement.columns("ancillary") == (["aperture"] if name == "mag" else [])


def test_labels_offer_the_star_and_the_field(asas_archive):  # noqa: F811
    labels = read().list_label_candidates()
    assert labels[0] == "is_requested"
    assert {"designation", "field", "grade"} <= set(labels)
    assert "aperture" not in labels


def test_unexplained_flag_is_issued_when_present(asas_archive):  # noqa: F811
    text = FILE.replace("GRADE FRAME\n", "GRADE FRAME FLAG\n")
    for frame in ("A 18454", "B 60", "C 327542"):
        text = text.replace(f"{frame}\n", f"{frame} 0\n")
    asas_archive["text"] = text
    assert list(read().table["flag"]) == [0, 0, 0, 0]


def test_document_explains_itself(asas_archive):  # noqa: F811
    document = parse(io.BytesIO(fetch()))
    table = document.get_first_table()
    text = " ".join(str(table.description).split())
    assert "013725-4540.7: 3 rows, 2 with a value in mag; 013727-4541.0: 1 rows, 1 with a value in mag" in text
    groups = [group for group in document.resources[0].groups if group.name == "PHOTCAL"]
    texts = [" ".join(str(group.description).split()) for group in groups]
    assert len(set(texts)) == 6
    assert all("a choice of lc_discovery" in text for text in texts)


archive = test_asas3_search.archive


@pytest.mark.parametrize("count, truncated", [(99, False), (130, True)])
def test_long_list_is_cut_to_the_nearest_with_a_warning(archive, count, truncated):
    names = [f"0137{i // 60 + 20:02d}-45{i % 60:02d}.0" for i in range(count)]
    archive["text"] = test_asas3_search.page([(name, "   9.250 0.034  108") for name in names])
    table = Asas3Provider().search_catalog(ra_deg=24.354311, dec_deg=-45.5, radius_arcsec=3600)
    assert len(table) == min(count, 100)
    assert np.all(np.diff(table["distance_arcsec"]) >= 0)
    may_be, detail = read_discovery_truncation_meta(table)
    assert may_be is truncated
    assert not truncated or "nearest 100" in detail


def test_name_alone_gives_an_empty_table_without_a_request(archive):
    assert len(Asas3Provider().search_catalog(object_name="WASP-18")) == 0
    assert "url" not in archive


def test_wrong_key_is_refused(asas_archive):  # noqa: F811
    with pytest.raises(ValueError, match="incomplete"):
        fetch("WASP-18")
    assert "url" not in asas_archive
