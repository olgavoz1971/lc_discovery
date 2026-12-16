"""Tests for the search of the Hipparcos plugin (offline). Values from the star list, 2026-12-16."""

from __future__ import annotations

import numpy as np
import pytest
from astropy.table import MaskedColumn, Table

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.hipparcos import search
from lc_discovery.providers.hipparcos.catalog import catalog_from_stars

BARNARD = (87937, 269.45402305, 4.66828815, "17 57 48.97", "+04 40 05.8", -797.84, 10326.93, 9.4901, 71, "", None, "")
POLARIS = (11767, 37.94614689, 89.26413805, "02 31 47.08", "+89 15 50.9", 44.22, -11.74, 2.1077, 102, "", 3.97, "P")
TEXT_ONLY = (96005, None, None, "19 31 14.32", "-02 06 24.8", None, None, 10.4081, 119, "*", None, "D")


def star_table(*rows):
    kinds = [int, float, float, str, str, float, float, "f4", int, str, "f4", str]
    columns = {}
    for name, kind, values in zip(search._COLUMNS, kinds, zip(*rows, strict=True), strict=True):
        mask = [value is None for value in values]
        blank = "" if kind is str else 0
        columns[name] = MaskedColumn([blank if v is None else v for v in values], mask=mask, dtype=kind)
    return Table(columns)


@pytest.fixture
def star_list(monkeypatch):
    state = {"table": star_table(BARNARD, TEXT_ONLY), "queries": []}

    def fake(tap_url, adql, *, dialect, maxrec=None):
        state["queries"].append(adql)
        return state["table"].copy()

    monkeypatch.setattr(search, "run_tap_sync_query", fake)
    return state


def names(found):
    return [star.hip for star, _ in found]


def test_without_an_epoch_nothing_is_moved(star_list):
    found = search.search_position(269.45402305, 4.66828815, 10.0)
    assert names(found) == [87937] and found[0][1] == pytest.approx(0.0, abs=1e-6)
    query = star_list["queries"][0]
    assert "CIRCLE('ICRS', 269.45402305, 4.66828815, 0.00277778)" in query
    assert "hpmag IS NOT NULL" in query and "ra IS NULL" in query


def test_a_fast_star_is_found_at_the_epoch_of_the_position(star_list):
    # Simbad, J2000: 17 57 48.49803 +04 41 36.2072.
    j2000 = (269.4520751, 4.6933909)
    assert search.search_position(*j2000, 10.0) == []
    found = search.search_position(*j2000, 10.0, centre_epoch=2000.0)
    assert names(found) == [87937] and found[0][1] < 0.1
    assert "0.02829861)" in star_list["queries"][-1]  # 10 arcsec + 8.75 yr * 10.5 arcsec/yr


def test_star_with_a_text_position_is_found_and_never_moved(star_list):
    for epoch in (None, 2026.0):
        found = search.search_position(292.80967, -2.10689, 5.0, centre_epoch=epoch)
        assert names(found) == [96005] and found[0][1] < 0.2
    note = catalog_from_stars(found)["provider_note"][0]
    assert "only as text" in note and "double system" in note and "119 photometrically" in note


@pytest.mark.parametrize("epoch", [1899.0, 2101.0, "soon", float("nan")])
def test_wrong_epoch_is_refused_without_a_query(star_list, epoch):
    with pytest.raises(ValueError, match="centre_epoch"):
        search.search_position(10.0, 10.0, 10.0, centre_epoch=epoch)
    assert star_list["queries"] == []


@pytest.mark.parametrize("text, alone, expected", [
    ("HIP 11767", False, 11767), ("hip011767", False, 11767), ("11767", False, None), ("11767", True, 11767),
    ("HIPPARCOS", False, None), ("HIP 0", False, None), ("HIP 1 OR 1=1", True, None), ("WASP-18", True, None),
])
def test_hip_numbers(text, alone, expected):
    assert search.parse_hip(text, number_alone=alone) == expected


def test_search_by_number_and_the_row(star_list):
    star_list["table"] = star_table(POLARIS)
    table = catalog_from_stars([(star, 0.0) for star in search.search_hip(11767)])
    assert star_list["queries"][0].endswith("AND hip = 11767")
    row = table[0]
    assert (row["object_name"], row["filter_name"], row["object_class"]) == ("HIP 11767", "Hp", "periodic variable")
    assert row["mag"] == 2.1077 and row["period"] == 3.97  # no digits of single precision
    assert decode_lc_key(row["lc_key"])["payload"] == {"hip": 11767, "ra": 37.94614689, "dec": 89.26413805}
    assert np.ma.is_masked(row["n_points"]) or not row["n_points"]


def test_nothing_found_is_an_empty_catalogue(star_list):
    assert len(catalog_from_stars(search.search_position(10.0, 10.0, 10.0))) == 0


def test_unknown_columns_are_an_error(star_list):
    star_list["table"].rename_column("hpmag", "mag")
    with pytest.raises(ProviderResponseFormatError, match="unexpected columns"):
        search.search_hip(1)
