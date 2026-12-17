"""Tests for the Gaia DR4 position helper, offline: a small sky in place of the archive.

The fake archive reads the cone, the ids and the epoch from the ADQL, so a wrong query
gives a wrong answer. Barnard's star has the DR4 values of 2026-12-17.
"""

from __future__ import annotations

import importlib.util
import re
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.table import MaskedColumn, Table

from lc_discovery.forced_photometry import gaia_position as gp
from lc_discovery.simbad import SimbadResolveResult
from lc_discovery.vsx import VsxNotResolvedError, VsxObject

BARNARD = 4472832822427129472
# source_id, ra, dec, pmra, pmdec, G (None is empty)
STARS = [
    (1, 100.0, 10.0, -5.0, 3.0, 20.0),
    (2, 100.0, 10.0 + 2 / 3600, 1.0, 1.0, 15.0),
    (3, 100.0, 10.0 + 5.5 / 3600, None, None, None),
    (4, 100.0, 10.0 + 30 / 3600, 0.0, 0.0, 12.0),
    (BARNARD, 269.448167362794, 4.743738144628498, -801.6573345440308, 10364.291640282148, 8.234897),
]
DR3 = {77: [(1, False), (2, True)], 88: [(BARNARD, True)]}
NUMBER = r"(-?\d+(?:\.\d+)?(?:e-?\d+)?)"


def _column(values):
    """Makes a column with the empty values masked."""
    return MaskedColumn([0.0 if v is None else v for v in values], mask=[v is None for v in values])


@pytest.fixture
def archive(monkeypatch):
    """The fake archive; returns the list of queries."""
    queries = []

    def answer(url, adql, *, dialect):
        queries.append(adql)
        ids = re.search(r"dr3_source_id = (\d+)", adql)
        if ids:
            rows = DR3.get(int(ids[1]), [])
            return Table({"source_id": np.array([r[0] for r in rows], dtype="int64"),
                          "probable_match": np.array([r[1] for r in rows], dtype=bool)})
        wanted = re.search(r"source_id (?:=|IN) \(?([\d, ]+)", adql)
        distance = None
        if wanted:
            rows = [s for s in STARS if str(s[0]) in wanted[1].split(", ")]
        else:
            ra, dec, reach = (float(v) for v in re.search(rf"CIRCLE\({NUMBER}, {NUMBER}, {NUMBER}\)", adql).groups())
            rows = [s for s in STARS if gp._separation(ra, dec, s[1], s[2]) <= reach * 3600]
            limit = re.search(rf"<= {NUMBER}$", adql)
            if limit:
                epoch = re.search(rf"ref_epoch, {NUMBER}\)", adql)
                years = float(epoch[1]) - 2017.5 if epoch else 0.0
                moved = [(s[1] + (s[3] or 0) * years / 3.6e6 / np.cos(np.radians(s[2])),
                          s[2] + (s[4] or 0) * years / 3.6e6) for s in rows]
                distance = [float(gp._separation(ra, dec, *place)) for place in moved]
                keep = [d <= float(limit[1]) * 3600 for d in distance]
                rows = [s for s, k in zip(rows, keep, strict=True) if k]
                distance = [d for d, k in zip(distance, keep, strict=True) if k]
        table = Table({"source_id": np.array([s[0] for s in rows], dtype="int64"),
                       "ra": [s[1] for s in rows], "dec": [s[2] for s in rows],
                       "ref_epoch": [2017.5] * len(rows)})
        for index, name in ((3, "pmra"), (4, "pmdec"), (5, "phot_g_mean_mag")):
            table[name] = _column([s[index] for s in rows])
        if distance is not None:
            table["distance_arcsec"] = distance
        return table

    monkeypatch.setattr(gp, "run_tap_sync_query", answer)
    return queries


def _vsx(name="X", ra=100.0, dec=10.0, bright=None, faint=None):
    """Makes a VSX record."""
    return VsxObject(name, "1", None, ra, dec, None, None, None, bright, faint, None, None, "u")


def _simbad(*ids, magnitudes=None):
    """Makes an answer of Simbad at the position of the small sky."""
    return SimbadResolveResult("x", ids[0], ids, 100.0, 10.0, magnitudes or {})


def _notes(table):
    """All notes as one text."""
    return " ".join(table.meta["notes"])


# --- by position -----------------------------------------------------------------


def test_every_star_in_the_radius_nearest_first(archive):
    found = gp.candidates_by_position(100.0, 10.0, 10.0)
    assert list(found["source_id"]) == [1, 2, 3]
    np.testing.assert_allclose(found["distance_arcsec"], [0, 2, 5.5], atol=1e-6)
    assert found["fits_hint"].mask.all()
    assert _notes(found) == "3 Gaia DR4 star(s) within 10 arcsec, without proper motion."


def test_range_of_the_user_removes_and_says_how_many(archive):
    found = gp.candidates_by_position(100.0, 10.0, 10.0, magnitude_range=(14, 16))
    assert list(found["source_id"]) == [2]
    assert "2 of them removed" in _notes(found)


def test_hint_sorts_but_removes_nothing(archive):
    hint = gp.MagnitudeHint(15.5, 15.5, "test")
    found = gp.candidates_by_position(100.0, 10.0, 10.0, hint=hint)
    assert list(found["source_id"]) == [2, 1, 3]
    assert found["fits_hint"].tolist() == [True, False, None]  # the last star has no G
    assert "none is removed" in _notes(found)


def test_neighbours_are_counted_outside_the_radius_and_the_range(archive):
    found = gp.candidates_by_position(100.0, 10.0, 1.0)
    assert (found["source_id"][0], found["neighbours"][0]) == (1, 2)
    assert found["brightest_neighbour_g_mag"][0] == 15.0
    found = gp.candidates_by_position(100.0, 10.0, 10.0, magnitude_range=(14, 16))
    assert (found["neighbours"][0], found["brightest_neighbour_g_mag"][0]) == (2, 20.0)


def test_fast_star_is_found_at_its_old_position_only_with_the_epoch(archive):
    j2000 = (269.452077, 4.693365)
    assert len(gp.candidates_by_position(*j2000, 10.0)) == 0
    found = gp.candidates_by_position(*j2000, 10.0, centre_epoch=2000.0)
    assert list(found["source_id"]) == [BARNARD]
    assert found["distance_arcsec"][0] < 1
    assert found["dec"][0] == 4.743738144628498  # the position of 2017.5, not of 2000


def test_nothing_found_is_an_empty_table(archive):
    found = gp.candidates_by_position(10.0, 10.0, 5.0, magnitude_range=(1, 2))
    assert len(found) == 0
    assert _notes(found).startswith("0 Gaia DR4 star(s)")


@pytest.mark.parametrize(
    "values, text",
    [({"radius_arcsec": 0}, "radius"), ({"radius_arcsec": 61}, "radius"), ({"ra_deg": 400}, "ra_deg"),
     ({"magnitude_range": (16, 14)}, "brightest, faintest"), ({"centre_epoch": 1800}, "centre_epoch")],
)
def test_bad_values(archive, values, text):
    with pytest.raises(ValueError, match=text):
        gp.candidates_by_position(**{"ra_deg": 1, "dec_deg": 1, "radius_arcsec": 5, **values})
    assert archive == []


# --- by id -----------------------------------------------------------------------


def test_dr4_id(archive):
    found = gp.candidates_by_source_id(BARNARD, release=4)
    assert list(found["source_id"]) == [BARNARD]
    assert found["distance_arcsec"].mask.all()
    assert "no source 5" in _notes(gp.candidates_by_source_id(5, release=4))


def test_dr3_id_shows_all_matches_the_probable_one_first(archive):
    found = gp.candidates_by_source_id(77, release=3)
    assert list(found["source_id"]) == [2, 1]
    assert list(found["probable_match"]) == [True, False]
    assert "2 match(es)" in _notes(found)


def test_release_must_be_given(archive):
    with pytest.raises(ValueError, match="3 or 4"):
        gp.candidates_by_source_id(5, release=2)


# --- from Simbad and VSX ---------------------------------------------------------


def test_simbad_with_a_dr3_id(archive):
    found = gp.candidates_for_simbad(_simbad("V* X", "Gaia DR2 1", "Gaia DR3 88"), 5.0)
    assert list(found["source_id"]) == [BARNARD]
    assert "Gaia DR3 id from Simbad" in _notes(found)


def test_dr4_id_goes_before_dr3(archive):
    found = gp.candidates_for_simbad(_simbad("V* X", "Gaia DR3 88", "Gaia DR4 2"), 5.0)
    assert list(found["source_id"]) == [2]


def test_simbad_without_an_id_uses_position_and_magnitude(archive):
    found = gp.candidates_for_simbad(_simbad("V* X", "Gaia DR2 88", magnitudes={"V": 15.4}), 5.0)
    assert list(found["source_id"]) == [2, 1]
    text = _notes(found)
    assert "Simbad gives no Gaia DR3 or DR4 id" in text
    assert "at the epoch 2000" in text
    assert "V = 15.4" in text


def test_id_without_a_match_falls_back_and_says_so(archive):
    found = gp.candidates_for_simbad(_simbad("V* X", "Gaia DR3 99"), 5.0)
    assert list(found["source_id"]) == [1, 2]
    assert "no match for Gaia DR3 99" in _notes(found)
    assert "gives no Gaia" not in _notes(found)


def test_vsx_by_name_or_by_position(archive):
    assert list(gp.candidates_for_vsx(_vsx("Gaia DR3 88"), 5.0)["source_id"]) == [BARNARD]
    found = gp.candidates_for_vsx(_vsx(bright="14.8 V", faint="15.2 V"), 5.0)
    assert list(found["source_id"]) == [2, 1]
    assert "VSX, 14.8 V to 15.2 V" in _notes(found)


@pytest.mark.parametrize(
    "bright, faint, expected",
    [("14.940 CV", "(0.95) CV", (14.94, 15.89)), ("7.7 V", "12.4 V", (7.7, 12.4)),
     ("10.5: p", "<16.0 p", (10.5, None)), (None, "(0.5) V", None), (None, None, None),
     ("8 V", None, (8.0, None)), ("unknown", "12 V", (None, 12.0))],
)
def test_vsx_magnitudes(bright, faint, expected):
    hint = gp.hint_from_vsx(_vsx(bright=bright, faint=faint))
    if expected is None:
        assert hint is None
    else:
        assert (hint.brightest, hint.faintest) == pytest.approx(expected)


def test_simbad_magnitude_prefers_gaia_g_and_ignores_infrared():
    assert gp.hint_from_simbad({"V": 12.0, "g": 12.5, "G": 11.8}).brightest == 11.8
    assert gp.hint_from_simbad({"J": 9.0, "K": 8.0}) is None


# --- the chosen star -------------------------------------------------------------


def test_chosen_star_becomes_the_position_with_all_digits(archive):
    position = gp.forced_position(gp.candidates_by_source_id(BARNARD, release=4)[0], "Barnard's star")
    assert (position.ra_deg, position.dec_deg, position.epoch) == (269.448167362794, 4.743738144628498, 2017.5)
    assert (position.pm_ra_masyr, position.pm_dec_masyr) == (-801.6573345440308, 10364.291640282148)
    assert position.object_name == "Barnard's star"
    assert position.origin == f"Gaia DR4 (gaiadr4.gaia_source), source_id {BARNARD}, epoch 2017.5"


def test_star_without_proper_motion_has_none(archive):
    position = gp.forced_position(gp.candidates_by_source_id(3, release=4)[0])
    assert not position.has_proper_motion


# --- the scripts -----------------------------------------------------------------


@pytest.fixture
def script(monkeypatch):
    """The module scripts/gaia_position.py."""
    folder = Path(__file__).resolve().parents[1] / "scripts"
    monkeypatch.syspath_prepend(str(folder))
    spec = importlib.util.spec_from_file_location("gaia_position_script", folder / "gaia_position.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    yield module
    sys.modules.pop("simbad_resolve", None)


def test_script_asks_vsx_only_when_simbad_does_not_know_the_name(script, archive, monkeypatch):
    def unknown(name):
        raise script.SimbadNotResolvedError(name)

    monkeypatch.setattr(script, "resolve_vsx", lambda name: _vsx())
    monkeypatch.setattr(script, "resolve_simbad_name", unknown)
    assert "Simbad does not know 'X'" in _notes(script.candidates_by_name("X", 5.0))

    def down(name):
        raise ConnectionError("mirror")

    monkeypatch.setattr(script, "resolve_simbad_name", down)
    with pytest.raises(ConnectionError):
        script.candidates_by_name("X", 5.0)
    assert "Simbad was not asked" in _notes(script.candidates_by_name("X", 5.0, vsx_only=True))


def test_script_name_unknown_everywhere(script, archive, monkeypatch):
    def unknown(name):
        raise VsxNotResolvedError(name)

    monkeypatch.setattr(script, "resolve_vsx", unknown)
    with pytest.raises(VsxNotResolvedError):
        script.candidates_by_name("X", 5.0, vsx_only=True)


def test_simbad_script_reads_the_magnitudes(script):
    import simbad_resolve

    class _Tap:
        def query_tap(self, adql):
            assert "id = 'V* Barnard''s'" in adql
            return Table({"filter": ["G ", "V", "U"], "flux": MaskedColumn([8.2, 9.5, 0], mask=[0, 0, 1])})

    assert simbad_resolve._magnitudes(_Tap(), "V* Barnard's") == {"G": 8.2, "V": 9.5}
