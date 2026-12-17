"""Tests for the Gaia DR3 (AIP) TAP epoch-photometry provider."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table

from lc_discovery.providers.gaia_dr3_aip import config
from lc_discovery.providers.gaia_dr3_aip.catalog import (
    map_prefetched_sources_to_catalog,
    map_source_table_to_catalog,
)
from lc_discovery.providers.gaia_dr3_aip.epoch_photometry import (
    band_time_bounds,
    cache_dict_from_tap_table,
    extract_band_lightcurve,
)
from lc_discovery.providers.gaia_dr3_aip.provider import GaiaDr3AipProvider
from lc_discovery.providers.gaia_dr3_aip.vari_metadata import (
    VARI_SUMMARY_ROUTES,
    periods_from_vari_table,
)
from lc_discovery.tap.dialect import TapQueryDialect

GAIA_AIP_VOT = (
    Path(__file__).resolve().parent / "data" / "gaia_aip.vot"
)
SAMPLE_SOURCE_ID = 10655814178816


@pytest.fixture(scope="module")
def gaia_aip_epoch_table() -> Table:
    """Loads the bundled Gaia@AIP epoch-photometry sample VOTable."""
    return Table.read(GAIA_AIP_VOT, format="votable")


@pytest.fixture(scope="module")
def gaia_aip_epoch_payload(gaia_aip_epoch_table) -> dict:
    """Serialises the sample epoch row for prefetch tests."""
    return cache_dict_from_tap_table(gaia_aip_epoch_table)[SAMPLE_SOURCE_ID]


@pytest.fixture
def prefetch_cache_tmp(tmp_path, monkeypatch):
    """Redirects AIP prefetch storage to a temporary directory."""
    monkeypatch.setattr(config, "PREFETCH_CACHE_DIR", tmp_path)
    return tmp_path


def test_extract_g_band_from_sample(gaia_aip_epoch_payload):
    """Sample epoch row yields 16 valid G-band epochs with MJD times."""
    time_mjd, mag, mag_err = extract_band_lightcurve(gaia_aip_epoch_payload, band_code="G")
    assert len(time_mjd) == 16
    assert len(mag) == 16
    assert np.all(np.isfinite(mag))
    assert np.all(np.isfinite(mag_err))
    assert np.all(mag_err > 0.0)
    t_min, t_max = band_time_bounds(gaia_aip_epoch_payload, band_code="G")
    assert t_min == pytest.approx(float(np.min(time_mjd)))
    assert t_max == pytest.approx(float(np.max(time_mjd)))


def test_vari_ms_oscillator_route_uses_frequency1_column():
    """MS oscillator vari table exposes frequency1 rather than frequency."""
    route = next(
        item
        for item in VARI_SUMMARY_ROUTES
        if item.table_name == "gaiadr3.vari_ms_oscillator"
    )
    assert route.period_column == "frequency1"

    tap_table = Table({"source_id": [123], "frequency1": [2.0]})
    periods = periods_from_vari_table("gaiadr3.vari_ms_oscillator", tap_table)
    assert periods[123] == pytest.approx(0.5)

    adql = config.adql_vari_period_for_source_ids(
        "gaiadr3.vari_ms_oscillator",
        route.period_column,
        [123],
    )
    assert "frequency1" in adql
    assert " frequency " not in adql


def test_aip_search_catalog_runs_gaia_source_query_only(monkeypatch, prefetch_cache_tmp):
    """search_catalog uses a single gaia_source TAP query (no epoch prefetch)."""
    provider = GaiaDr3AipProvider()
    calls: list[str] = []

    def _fake_tap(_url, adql, *, dialect):
        calls.append(adql)
        assert dialect == TapQueryDialect.ADQL_2_0
        if "gaiadr3.gaia_source" in adql:
            return Table(
                {
                    "source_id": [SAMPLE_SOURCE_ID],
                    "ra": [274.587],
                    "dec": [-21.707],
                    "phot_g_mean_mag": [20.45],
                    "best_class_name": ["RR Lyrae Candidatel"],
                }
            )
        raise AssertionError(f"Unexpected TAP query during discovery: {adql[:120]}")

    monkeypatch.setattr(
        "lc_discovery.providers.gaia_dr3_aip.provider.run_tap_sync_query",
        _fake_tap,
    )

    catalog = provider.search_catalog(object_name=str(SAMPLE_SOURCE_ID))
    assert len(catalog) == 3
    assert list(catalog["object_class"]) == ["RR Lyrae Candidatel"] * len(catalog)
    assert any("gaiadr3.gaia_source" in call for call in calls)
    assert all("gaiadr3.epoch_photometry" not in call for call in calls)
    assert not (prefetch_cache_tmp / f"{SAMPLE_SOURCE_ID}.json").is_file()


def test_aip_fetch_lightcurve_queries_epoch_on_cache_miss(
    monkeypatch,
    prefetch_cache_tmp,
    gaia_aip_epoch_table,
):
    """fetch_lightcurve downloads epoch photometry when the prefetch cache is empty."""
    provider = GaiaDr3AipProvider()
    calls: list[str] = []

    def _fake_tap(_url, adql, *, dialect):
        calls.append(adql)
        if "gaiadr3.epoch_photometry" in adql:
            return gaia_aip_epoch_table
        raise AssertionError(f"Unexpected TAP query on load: {adql[:120]}")

    monkeypatch.setattr(
        "lc_discovery.providers.gaia_dr3_aip.provider.run_tap_sync_query",
        _fake_tap,
    )

    source_table = Table(
        {
            "source_id": [SAMPLE_SOURCE_ID],
            "ra": [274.587],
            "dec": [-21.707],
            "phot_g_mean_mag": [20.45],
        }
    )
    catalog = map_source_table_to_catalog(
        source_table,
        provider_id=config.PROVIDER_ID,
    )
    g_row = catalog[catalog["filter_name"] == "Gaia G"][0]
    volc = provider.fetch_lightcurve(g_row["lc_key"])
    assert len(volc) > 0
    assert any("gaiadr3.epoch_photometry" in call for call in calls)
    assert (prefetch_cache_tmp / f"{SAMPLE_SOURCE_ID}.json").is_file()


def test_aip_fetch_lightcurve_from_prefetch(
    monkeypatch,
    prefetch_cache_tmp,
    gaia_aip_epoch_payload,
):
    """fetch_lightcurve builds a magnitude-native curve from prefetched arrays."""
    from lc_discovery.providers.gaia_dr3_aip.prefetch_store import store_epoch_photometry

    provider = GaiaDr3AipProvider()
    store_epoch_photometry(SAMPLE_SOURCE_ID, gaia_aip_epoch_payload)

    source_table = Table(
        {
            "source_id": [SAMPLE_SOURCE_ID],
            "ra": [274.5873003514723],
            "dec": [-21.706522062249086],
            "phot_g_mean_mag": [20.45],
        }
    )
    catalog = map_prefetched_sources_to_catalog(
        source_table,
        {SAMPLE_SOURCE_ID: gaia_aip_epoch_payload},
        provider_id=config.PROVIDER_ID,
    )
    g_row = catalog[catalog["filter_name"] == "Gaia G"][0]
    payload_out = provider.fetch_lightcurve(g_row["lc_key"])

    from issued import load_issued

    volc = load_issued(payload_out)
    assert "transit_mag" in volc.table.colnames
    assert volc.photdms["transit_mag"].filter.filter_id == "GAIA/GAIA3.G"
    assert volc.table.meta.get("period") is None
    assert volc.table.meta.get("object_class") is None
    assert float(volc.photdms["transit_mag"].photcal.zp_flux.value) == pytest.approx(3228.75)
    assert float(volc.photdms["transit_mag"].photcal.zp_mag.value) == pytest.approx(0.0)
