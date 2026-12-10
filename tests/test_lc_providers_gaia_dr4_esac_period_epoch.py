"""Period and epoch of the Gaia DR4 (ESAC) provider, from the archive's gaiadr4.vari_* tables.

Values are recorded from the Gaia Archive (2026-12-10):
- AA And, 1936512041221649536, vari_eclipsing_binary: frequency
  1.0694082782374803, reference_time 2794.818232693547,
  derived_primary_ecl_phase 0.24807417;
- 9475350690324992, vari_rrlyrae: pf 0.5828138636466137, epoch_g
  1706.6258699726775, epoch_bp 1704.8791768233289;
- 180847367597649536, vari_long_period_variable: model_phot_frequency
  [0.0011601235940768807, 0.0023202471881537613], model_reference_time
  2672.166748046875.
"""

from __future__ import annotations

import io
import re

import numpy as np
import pytest
from volightcurve import VOLightCurve

from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.gaia_dr4_esac import config, datalink
from lc_discovery.providers.gaia_dr4_esac import provider as provider_module
from lc_discovery.providers.gaia_dr4_esac.fetch_metadata import issue_transit_band
from lc_discovery.providers.gaia_dr4_esac.period_epoch import pick_period_epoch, period_epoch_params
from lc_discovery.providers.gaia_dr4_esac.provider import GaiaDr4EsacProvider
from test_lc_providers_gaia_dr4_esac import SOURCE_ID, _transit_votable

EB_FREQUENCY = 1.0694082782374803
EB_REFERENCE_TIME = 2794.818232693547


def _row(**values) -> dict:
    """A query row: every flag false and every column empty, except ``values``."""
    row = {source.summary_flag: False for source in config.PERIOD_EPOCH_SOURCES}
    for source in config.PERIOD_EPOCH_SOURCES:
        for column in source.columns():
            row[source.alias(column)] = np.ma.masked
    row.update(values)
    return row


def _aa_and_row() -> dict:
    return _row(
        in_vari_eclipsing_binary=True,
        eb_frequency=EB_FREQUENCY,
        eb_reference_time=EB_REFERENCE_TIME,
        eb_derived_primary_ecl_phase=0.24807417,
    )


def _rr_row(**overrides) -> dict:
    values = dict(
        in_vari_rrlyrae=True,
        rr_pf=0.5828138636466137,
        rr_epoch_g=1706.6258699726775,
        rr_epoch_bp=1704.8791768233289,
        rr_epoch_rp=1705.0,
    )
    values.update(overrides)
    return _row(**values)


def test_switched_off_by_default_and_no_query(monkeypatch):
    assert config.PROVIDE_PERIOD_EPOCH is False

    def no_tap(*args, **kwargs):
        raise AssertionError("no TAP query expected while switched off")

    monkeypatch.setattr(provider_module, "run_tap_sync_query", no_tap)
    assert GaiaDr4EsacProvider()._period_epoch_params(SOURCE_ID, "G") == []


def test_query_joins_every_table_on_source_id():
    adql = config.adql_period_epoch(1936512041221649536)
    assert adql.startswith("SELECT vs.source_id, vs.in_vari_rrlyrae")
    assert "FROM gaiadr4.vari_summary AS vs " in adql
    for source in config.PERIOD_EPOCH_SOURCES:
        assert f"LEFT JOIN {source.table} AS {source.key} ON vs.source_id = {source.key}.source_id" in adql
    assert "eb.frequency AS eb_frequency" in adql and "rr.epoch_bp AS rr_epoch_bp" in adql
    assert adql.endswith("WHERE vs.source_id = 1936512041221649536")


def test_priority_order_is_the_agreed_one():
    assert [source.key for source in config.PERIOD_EPOCH_SOURCES] == ["rr", "cep", "eb", "lpv", "pt", "cc"]


def test_eclipsing_binary_period_epoch_and_primary_phase():
    choice = pick_period_epoch(_aa_and_row(), band_code="BP")
    assert choice.period_days == pytest.approx(0.9350965579283957, rel=1e-15)
    assert choice.epoch == EB_REFERENCE_TIME  # as published, all bands
    params = {p["name"]: p for p in period_epoch_params(choice)}
    assert set(params) == {"period", "epoch", "primary_eclipse_phase"}
    assert params["period"]["unit"] == "d" and params["period"]["ucd"] == "src.var;time.period"
    assert "1 / frequency" in params["period"]["description"]
    assert params["epoch"]["ref"] == "ts" and params["epoch"]["ucd"] == "time.epoch"
    assert "NOT an eclipse time" in params["epoch"]["description"]
    assert float(params["primary_eclipse_phase"]["value"]) == pytest.approx(0.24807417)
    assert all(p.get("description") for p in params.values())


def test_rr_lyrae_epoch_per_band():
    assert pick_period_epoch(_rr_row(), band_code="G").epoch == 1706.6258699726775
    assert pick_period_epoch(_rr_row(), band_code="BP").epoch == 1704.8791768233289
    assert pick_period_epoch(_rr_row(), band_code="G").period_column == "pf"


def test_rr_lyrae_overtone_period_when_pf_is_empty():
    choice = pick_period_epoch(_rr_row(rr_pf=np.ma.masked, rr_p1_o=0.33), band_code="G")
    assert (choice.period_days, choice.period_column) == (0.33, "p1_o")


def test_missing_band_epoch_gives_period_only_never_another_band():
    choice = pick_period_epoch(_rr_row(rr_epoch_rp=np.ma.masked), band_code="RP")
    assert choice.epoch is None
    assert [p["name"] for p in period_epoch_params(choice)] == ["period"]


def test_first_table_with_a_period_wins():
    eb_values = {key: value for key, value in _aa_and_row().items() if key.startswith("eb_") or "eclipsing" in key}
    both = {**_rr_row(), **eb_values}
    assert pick_period_epoch(both, band_code="G").source.key == "rr"
    rr_without_period = {**both, "rr_pf": np.ma.masked}
    assert pick_period_epoch(rr_without_period, band_code="G").source.key == "eb"


def test_long_period_variable_takes_the_first_frequency():
    row = _row(
        in_vari_long_period_variable=True,
        lpv_model_phot_frequency=np.ma.masked_array([0.0011601235940768807, 0.0023202471881537613]),
        lpv_model_reference_time=2672.166748046875,
    )
    choice = pick_period_epoch(row, band_code="G")
    assert choice.period_days == pytest.approx(1 / 0.0011601235940768807)
    assert "FIRST element" in period_epoch_params(choice)[0]["description"]


def test_no_period_gives_nothing():
    assert pick_period_epoch(None, band_code="G") is None
    assert pick_period_epoch(_row(), band_code="G") is None
    assert pick_period_epoch(_row(in_vari_eclipsing_binary=True), band_code="G") is None
    assert period_epoch_params(None) == []


def test_issued_file_carries_period_and_epoch_in_its_time_frame():
    params = period_epoch_params(pick_period_epoch(_aa_and_row(), band_code="G"))
    issued = issue_transit_band(_transit_votable(), source_id=SOURCE_ID, band_code="G", extra_table_params=params)
    assert re.search(rb'<PARAM [^>]*name="epoch"[^>]*ref="ts"', issued)
    lc = VOLightCurve(io.BytesIO(issued), strict=True)
    assert lc.table.meta["period"] == pytest.approx(0.9350965579283957)
    assert lc.get_epoch_jd() == pytest.approx(2455197.5 + EB_REFERENCE_TIME)


def test_fetch_with_switch_on_queries_once_per_fetch(monkeypatch):
    monkeypatch.setattr(config, "PROVIDE_PERIOD_EPOCH", True)
    calls = []

    def fake_tap(url, adql, *, dialect):
        calls.append(adql)
        from astropy.table import Table

        row = _aa_and_row()
        return Table({name: [value] for name, value in row.items()}, masked=True)

    monkeypatch.setattr(provider_module, "run_tap_sync_query", fake_tap)
    monkeypatch.setattr(datalink, "fetch_product_bytes", lambda source_id, kind: _transit_votable())
    key = encode_lc_key(config.PROVIDER_ID, {"source_id": str(SOURCE_ID), "sampling": "transit", "band": "RP"})
    issued = GaiaDr4EsacProvider().fetch_lightcurve(key)
    assert len(calls) == 1 and config.VARI_SUMMARY_TABLE in calls[0]
    assert b'name="period"' in issued and b'name="primary_eclipse_phase"' in issued
