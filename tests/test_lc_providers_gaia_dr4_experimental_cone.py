"""Cone search of the experimental Gaia DR4 provider, with and without ``centre_epoch``.

The TAP answers are recorded from the Gaia Archive (2026-12-09), around
Barnard's star at its J2000.0 position (269.452073, 4.693411), radius 10":
- without centre_epoch only 4472832130931075840 (9.33673579694987") is
  inside; Barnard's star (4472832822427129472) is 181.72" away at J2017.5;
- with centre_epoch=2000.0 Barnard's star is at 0.0017762515347592978" and
  the neighbour at 9.40717347437521".
Class and counts are those of 4472807774175847936 (ECL; 510, 59, 55, 52),
attached here to the neighbour to test the merge.
"""

from __future__ import annotations

import inspect

import numpy as np
import pytest
from astropy.table import Table

from lc_discovery.api import search
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.gaia_dr4_experimental import config
from lc_discovery.providers.gaia_dr4_experimental import provider as provider_module
from lc_discovery.providers.gaia_dr4_experimental.provider import GaiaDr4ExperimentalProvider
from lc_discovery.registry import get_provider, list_missions

CENTRE = {"ra_deg": 269.452073, "dec_deg": 4.693411, "radius_arcsec": 10.0}
BARNARD = 4472832822427129472
NEIGHBOUR = 4472832130931075840


def _cone_table() -> Table:
    """Cone answer with centre_epoch=2000.0, nearest first (recorded values)."""
    return Table(
        {
            "source_id": np.array([BARNARD, NEIGHBOUR], dtype=np.int64),
            "ra": [269.448167362794, 269.4547513],
            "dec": [4.743738144628498, 4.6930215],
            "phot_g_mean_mag": np.array([8.234897, 19.154266], dtype=np.float32),
            "distance_arcsec": [0.0017762515347592978, 9.40717347437521],
        }
    )


def _fake_tap(calls: list, *, cone: Table, epoch_ids=(BARNARD, NEIGHBOUR)):
    """Answers the four cone-search queries by their table name."""

    def fake(url, adql, *, dialect):
        calls.append(adql)
        if config.ALL_SOURCE_FLAGS_TABLE in adql:
            return Table({"source_id": np.array(list(epoch_ids), dtype=np.int64)})
        if config.VARI_CLASSIFIER_RESULT_TABLE in adql:
            return Table({"source_id": np.array([NEIGHBOUR], dtype=np.int64), config.CLASSIFIER_CLASS_COLUMN: ["ECL"]})
        if config.VARI_SUMMARY_TABLE in adql:
            counts = dict(zip(config.N_POINTS_ESTIMATE_COLUMNS.values(), ([510], [59], [55], [52])))
            return Table({"source_id": np.array([NEIGHBOUR], dtype=np.int64), **counts})
        return cone

    return fake


def test_cone_adql_without_epoch_is_one_indexed_cone():
    """None: no propagation UDF, no margin; distance at the catalogue positions."""
    adql = config.adql_gaia_source_cone(**CENTRE, row_limit=100)
    assert "ivo_epoch_prop_pos" not in adql
    assert f"CIRCLE(269.452073, 4.693411, {10.0 / 3600.0})" in adql
    assert "DISTANCE(POINT(gs.ra, gs.dec), POINT(269.452073, 4.693411)) * 3600.0 AS distance_arcsec" in adql
    assert adql.startswith("SELECT TOP 100 ") and adql.endswith("ORDER BY distance_arcsec")
    assert config.ALL_SOURCE_FLAGS_TABLE not in adql  # joined in a cone, it timed out


def test_cone_adql_with_epoch_widens_then_filters_propagated_distance():
    """With an epoch: an indexed cone widened by |epoch - 2017.5| x 10.5"/yr, then the exact test."""
    adql = config.adql_gaia_source_cone(**CENTRE, centre_epoch=2000.0, row_limit=100)
    udf = (
        "ivo_epoch_prop_pos(gs.ra, gs.dec, gs.parallax, gs.pmra, gs.pmdec, "
        "gs.radial_velocity, gs.ref_epoch, 2000.0)"
    )
    assert f"1 = CONTAINS(POINT(gs.ra, gs.dec), CIRCLE(269.452073, 4.693411, {(10.0 + 17.5 * 10.5) / 3600.0}))" in adql
    assert f"AND DISTANCE({udf}, POINT(269.452073, 4.693411)) <= {10.0 / 3600.0}" in adql
    assert f"DISTANCE({udf}, POINT(269.452073, 4.693411)) * 3600.0 AS distance_arcsec" in adql


def test_propagation_margin():
    assert config.CONE_PROPAGATION_PM_MAX_ARCSEC_PER_YEAR == 10.5
    assert config.cone_propagation_margin_arcsec(2000.0) == pytest.approx(183.75)
    assert config.cone_propagation_margin_arcsec(2017.5) == 0.0
    assert config.cone_propagation_margin_arcsec(2030.0) == pytest.approx(131.25)


def test_id_list_queries():
    ids = [BARNARD, NEIGHBOUR]
    assert f"source_id IN ({BARNARD}, {NEIGHBOUR}) AND has_epoch_photometry = 'true'" in config.adql_epoch_photometry_flags(ids)
    assert "classifier_name = 'Ovr'" in config.adql_classifier_of_sources(ids)
    for column in config.N_POINTS_ESTIMATE_COLUMNS.values():
        assert column in config.adql_vari_summary_of_sources(ids)
    with pytest.raises(ValueError):
        config.adql_epoch_photometry_flags([])


def test_cone_search_lists_every_source_nearest_first_four_rows_each(monkeypatch):
    calls = []
    monkeypatch.setattr(config, "RETRIEVE_N_POINTS_ESTIMATE", True)
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(calls, cone=_cone_table()))
    catalog = GaiaDr4ExperimentalProvider().search_catalog(**CENTRE, centre_epoch=2000.0)

    assert len(calls) == 4
    assert "ivo_epoch_prop_pos" in calls[0] and "2000.0)" in calls[0]
    assert [config.ALL_SOURCE_FLAGS_TABLE in calls[1], config.VARI_CLASSIFIER_RESULT_TABLE in calls[2],
            config.VARI_SUMMARY_TABLE in calls[3]] == [True, True, True]

    assert len(catalog) == 8
    assert list(catalog["object_name"]) == [f"Gaia DR4 {BARNARD}"] * 4 + [f"Gaia DR4 {NEIGHBOUR}"] * 4
    assert list(catalog["distance_arcsec"][:4]) == [0.0017762515347592978] * 4
    assert list(catalog["distance_arcsec"][4:]) == [9.40717347437521] * 4
    payloads = [decode_lc_key(key)["payload"] for key in catalog["lc_key"]]
    assert {p["source_id"] for p in payloads} == {str(BARNARD), str(NEIGHBOUR)}
    # ra_deg, dec_deg stay the catalogue's (J2017.5), also with a centre epoch.
    assert float(catalog["dec_deg"][0]) == 4.743738144628498

    barnard, neighbour = catalog[:4], catalog[4:]
    assert np.all(np.ma.getmaskarray(barnard["object_class"]) | (np.asarray(barnard["object_class"]) == ""))
    assert np.all(np.ma.getmaskarray(barnard["n_points"]))
    assert list(neighbour["object_class"]) == ["ECL"] * 4
    by_sampling_band = {
        (row[config.FIELD_SAMPLING], row["filter_name"]): int(row["n_points"]) for row in neighbour
    }
    assert by_sampling_band == {("CCD", "Gaia G"): 510, ("transit", "Gaia G"): 59,
                                ("transit", "Gaia BP"): 55, ("transit", "Gaia RP"): 52}


def test_cone_search_skips_vari_summary_by_default(monkeypatch):
    """n_points switched off: three queries, class still merged, n_points empty."""
    calls = []
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(calls, cone=_cone_table()))
    catalog = GaiaDr4ExperimentalProvider().search_catalog(**CENTRE, centre_epoch=2000.0)
    assert len(calls) == 3
    assert not any(config.VARI_SUMMARY_TABLE in adql for adql in calls)
    assert len(catalog) == 8
    assert list(catalog["object_class"][4:]) == ["ECL"] * 4
    assert np.all(np.ma.getmaskarray(catalog["n_points"]))


def test_cone_search_without_epoch_sends_no_propagation(monkeypatch):
    calls = []
    cone = _cone_table()[1:]
    cone["distance_arcsec"] = [9.33673579694987]
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(calls, cone=cone, epoch_ids=(NEIGHBOUR,)))
    catalog = GaiaDr4ExperimentalProvider().search_catalog(**CENTRE)
    assert "ivo_epoch_prop_pos" not in calls[0]
    assert list(catalog["distance_arcsec"]) == [9.33673579694987] * 4


def test_cone_search_drops_sources_without_epoch_photometry(monkeypatch):
    calls = []
    monkeypatch.setattr(config, "RETRIEVE_N_POINTS_ESTIMATE", True)
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(calls, cone=_cone_table(), epoch_ids=(NEIGHBOUR,)))
    catalog = GaiaDr4ExperimentalProvider().search_catalog(**CENTRE, centre_epoch=2000.0)
    assert set(catalog["object_name"]) == {f"Gaia DR4 {NEIGHBOUR}"}
    assert f"IN ({NEIGHBOUR})" in calls[2] and f"IN ({NEIGHBOUR})" in calls[3]


def test_cone_search_stops_when_nothing_has_epoch_photometry(monkeypatch):
    calls = []
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(calls, cone=_cone_table(), epoch_ids=()))
    assert len(GaiaDr4ExperimentalProvider().search_catalog(**CENTRE)) == 0
    assert len(calls) == 2


def test_empty_cone_makes_one_query(monkeypatch):
    calls = []
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(calls, cone=_cone_table()[:0]))
    assert len(GaiaDr4ExperimentalProvider().search_catalog(**CENTRE)) == 0
    assert len(calls) == 1


def test_full_cone_is_marked_possibly_truncated(monkeypatch):
    calls = []
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(calls, cone=_cone_table()))
    monkeypatch.setattr(GaiaDr4ExperimentalProvider, "max_discovery_catalog_rows", lambda self: 2)
    catalog = GaiaDr4ExperimentalProvider().search_catalog(**CENTRE)
    assert "TOP 2 " in calls[0]
    detail = " ".join(str(value) for value in catalog.meta.values())
    assert "2 Gaia DR4 sources" in detail


def test_id_wins_over_cone(monkeypatch):
    calls = []
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(calls, cone=_cone_table()))
    GaiaDr4ExperimentalProvider().search_catalog(**CENTRE, archive_id=str(NEIGHBOUR))
    assert len(calls) == 1 and f"gs.source_id = {NEIGHBOUR}" in calls[0]


@pytest.mark.parametrize("bad", ["J2000", float("nan"), float("inf"), object(), 1899.99, 2100.01, -5000.0])
def test_invalid_centre_epoch_is_refused(bad, monkeypatch):
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap([], cone=_cone_table()))
    with pytest.raises(ValueError, match="centre_epoch"):
        GaiaDr4ExperimentalProvider().search_catalog(**CENTRE, centre_epoch=bad)


@pytest.mark.parametrize("edge", [1900, 2100.0, "2000.0"])
def test_centre_epoch_range_edges_are_accepted(edge, monkeypatch):
    calls = []
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(calls, cone=_cone_table()))
    GaiaDr4ExperimentalProvider().search_catalog(**CENTRE, centre_epoch=edge)
    assert f"gs.ref_epoch, {float(edge)})" in calls[0]


def test_every_plugin_accepts_centre_epoch():
    """Plugins that do not use centre_epoch take it through **mission_options."""
    for mission in list_missions():
        parameters = inspect.signature(get_provider(mission.mission_id).search_catalog).parameters.values()
        assert any(p.name == "centre_epoch" or p.kind is inspect.Parameter.VAR_KEYWORD for p in parameters), (
            mission.mission_id
        )


def test_description_warns_that_centre_epoch_is_slower():
    description = GaiaDr4ExperimentalProvider.description
    assert "centre_epoch" in description and "SLOWER" in description
    assert "No cone search" not in description


@pytest.mark.integration
def test_live_barnards_star_found_only_with_centre_epoch():
    """Barnard's star at its J2000.0 position: inside 10" only when propagated."""
    without = search(config.PROVIDER_ID, **CENTRE)
    assert f"Gaia DR4 {BARNARD}" not in set(without["object_name"])
    with_epoch = search(config.PROVIDER_ID, **CENTRE, centre_epoch=2000.0)
    assert with_epoch["object_name"][0] == f"Gaia DR4 {BARNARD}"
    assert float(with_epoch["distance_arcsec"][0]) < 0.1
