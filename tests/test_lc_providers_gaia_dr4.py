"""Tests for the Gaia DR4 TAP discovery + DataLink epoch-photometry provider.

Updated 2026-12-02 once the archive went live: the discovery ADQL here was
checked against a real TAP query (see docs/providers/gaia_dr4.md), but these
tests still mock every remote call for speed and determinism; they assert
the confirmed query shape, not a live response. The DataLink/fetch side is
still untested against a real response (the data-server host returned 503
when last checked), so those tests still only check the plumbing and the
fail-fast calibration gate.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from astropy.table import Table

from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.gaia_dr4 import config, datalink
from lc_discovery.providers.gaia_dr4.catalog import map_source_table_to_catalog
from lc_discovery.providers.gaia_dr4.fetch_metadata import enrich_epoch_photometry
from lc_discovery.providers.gaia_dr4.provider import GaiaDr4Provider
from lc_discovery.tap.dialect import TapQueryDialect

SAMPLE_SOURCE_ID = 2821795907072

VALID_VOTABLE = (
    Path(__file__).resolve().parent / "data" / "gaia_dr4_epoch_photometry_sample.vot"
)
NO_PHOTCAL_VOTABLE = (
    Path(__file__).resolve().parent / "data" / "gaia_dr4_epoch_photometry_no_photcal.vot"
)


def test_dr4_adql_source_by_id():
    """Direct source lookup joins all_source_flags and the classifier result."""
    adql = config.adql_gaia_source_by_id(SAMPLE_SOURCE_ID)
    assert f"FROM {config.GAIA_SOURCE_TABLE} AS gs" in adql
    assert f"JOIN {config.ALL_SOURCE_FLAGS_TABLE} AS f ON gs.source_id = f.source_id" in adql
    assert f"LEFT JOIN {config.VARI_CLASSIFIER_RESULT_TABLE} AS vcr" in adql
    assert "vcr.classifier_best_class_name" in adql
    assert f"gs.source_id = {SAMPLE_SOURCE_ID}" in adql
    assert "f.has_epoch_photometry = 'true'" in adql


def test_dr4_adql_cone_query():
    """Cone search filters has_epoch_photometry and uses ICRS CONTAINS/CIRCLE geometry."""
    adql = config.adql_gaia_source_cone(ra_deg=274.587, dec_deg=-21.707, radius_arcsec=180.0)
    assert f"FROM {config.GAIA_SOURCE_TABLE} AS gs" in adql
    assert f"JOIN {config.ALL_SOURCE_FLAGS_TABLE} AS f ON gs.source_id = f.source_id" in adql
    assert "f.has_epoch_photometry = 'true'" in adql
    assert "CONTAINS(POINT('ICRS', gs.ra, gs.dec), CIRCLE('ICRS'" in adql
    adql_limited = config.adql_gaia_source_cone(
        ra_deg=346.34517,
        dec_deg=47.67631,
        radius_arcsec=3600.0,
        row_limit=100,
    )
    assert adql_limited.startswith("SELECT TOP 100 ")


def test_dr4_tap_dialect_is_adql_20():
    """Provider declares a dialect for the Gaia Archive TAP service (TO CONFIRM)."""
    assert config.TAP_QUERY_DIALECT == TapQueryDialect.ADQL_2_0


def test_dr4_band_spec_lookup():
    """Band identities and real confirmed zero points are defined for G, BP, RP."""
    assert config.band_spec_for_code("g").filter_name == "Gaia G"
    assert config.band_spec_for_code("BP").filter_identifier == "GAIA/GAIA4.Gbp"
    assert config.band_spec_for_code("RP").effective_wavelength_m == pytest.approx(7.8565e-7)
    assert config.band_spec_for_code("G").zp_flux_jy == pytest.approx(3328.164)
    assert config.band_spec_for_code("BP").zp_flux_jy == pytest.approx(3663.729)
    assert config.band_spec_for_code("RP").zp_flux_jy == pytest.approx(2620.688)
    with pytest.raises(ValueError):
        config.band_spec_for_code("H")


def test_dr4_map_source_table_to_three_bands():
    """Discovery mapper emits three band rows per source."""
    source_table = Table(
        {
            "source_id": [SAMPLE_SOURCE_ID],
            "ra": [274.5873003514723],
            "dec": [-21.706522062249086],
            "phot_g_mean_mag": [20.45],
        }
    )
    catalog = map_source_table_to_catalog(source_table, provider_id=config.PROVIDER_ID)
    assert len(catalog) == 3
    assert set(catalog["filter_name"]) == {"Gaia G", "Gaia BP", "Gaia RP"}
    assert set(catalog["filter_identifier"]) == {
        "GAIA/GAIA4.G",
        "GAIA/GAIA4.Gbp",
        "GAIA/GAIA4.Grp",
    }
    assert catalog["mag"][catalog["filter_name"] == "Gaia G"][0] == pytest.approx(20.45)


def test_dr4_catalog_lc_key_payload():
    """Catalogue rows store source_id, band, and sky position for fetch."""
    source_table = Table(
        {
            "source_id": [SAMPLE_SOURCE_ID],
            "ra": [274.587],
            "dec": [-21.707],
            "phot_g_mean_mag": [20.45],
        }
    )
    catalog = map_source_table_to_catalog(source_table, provider_id=config.PROVIDER_ID)
    payload = decode_lc_key(catalog["lc_key"][0])["payload"]
    assert payload["source_id"] == str(SAMPLE_SOURCE_ID)
    assert payload["band"] == "G"
    assert payload["filter_name"] == "Gaia G"


def test_dr4_search_catalog_runs_gaia_source_query_only(monkeypatch):
    """search_catalog issues a single gaia_source TAP query."""
    provider = GaiaDr4Provider()
    calls: list[str] = []

    def _fake_tap(_url, adql, *, dialect):
        calls.append(adql)
        return Table(
            {
                "source_id": [SAMPLE_SOURCE_ID],
                "ra": [274.587],
                "dec": [-21.707],
                "phot_g_mean_mag": [20.45],
                "classifier_best_class_name": ["ECL"],
            }
        )

    monkeypatch.setattr(
        "lc_discovery.providers.gaia_dr4.provider.run_tap_sync_query",
        _fake_tap,
    )

    catalog = provider.search_catalog(object_name=str(SAMPLE_SOURCE_ID))
    assert len(catalog) == 3
    assert len(calls) == 1
    assert config.GAIA_SOURCE_TABLE in calls[0]
    assert list(catalog["object_class"]) == ["ECL"] * 3


def test_dr4_build_links_url():
    """DataLink links URL encodes the Gaia designation and current release."""
    url = datalink.build_links_url(SAMPLE_SOURCE_ID)
    assert url.startswith(config.DATALINK_LINKS_URL)
    assert f"ID=Gaia+DR4+{SAMPLE_SOURCE_ID}" in url
    assert "RELEASE=Gaia+DR4" in url


def test_dr4_pick_epoch_photometry_access_url_matches_description():
    """Access-url picker matches on description/semantics/content_type substrings."""
    links_table = Table(
        {
            "access_url": ["https://example.invalid/epoch.vot", "https://example.invalid/other"],
            "description": ["Epoch_Photometry time series", "Residual image"],
            "semantics": ["#this", "#this"],
            "content_type": ["application/x-votable+xml", "application/fits"],
        }
    )
    url = datalink.pick_epoch_photometry_access_url(links_table, source_id=SAMPLE_SOURCE_ID)
    assert url == "https://example.invalid/epoch.vot"


def test_dr4_pick_epoch_photometry_access_url_raises_when_absent():
    """Access-url picker raises a clear error when no row matches."""
    links_table = Table(
        {
            "access_url": ["https://example.invalid/other"],
            "description": ["Residual image"],
        }
    )
    with pytest.raises(ValueError, match="no epoch-photometry product"):
        datalink.pick_epoch_photometry_access_url(links_table, source_id=SAMPLE_SOURCE_ID)


def test_dr4_pick_epoch_photometry_access_url_prefers_fov_level_over_ccd():
    """Access-url picker prefers the FoV-level product when both are advertised.

    Confirmed 2026-12-02: a real source advertises both 'epoch_photometry'
    (FoV-level, G+BP+RP scalar) and 'epoch_photometry_ccd' (G-only, SM/AF
    arrays). A bare substring match on 'epoch_photometry' would match both;
    this picker must not silently take whichever row comes first.
    """
    links_table = Table(
        {
            "access_url": [
                "https://example.invalid/epoch_photometry_ccd.vot",
                "https://example.invalid/epoch_photometry.vot",
            ],
            "description": [
                "Epoch_Photometry_Ccd time series",
                "Epoch_Photometry time series",
            ],
        }
    )
    url = datalink.pick_epoch_photometry_access_url(links_table, source_id=SAMPLE_SOURCE_ID)
    assert url == "https://example.invalid/epoch_photometry.vot"


def test_dr4_pick_epoch_photometry_access_url_falls_back_to_ccd_only():
    """Access-url picker falls back to a CCD-level match when that is all there is."""
    links_table = Table(
        {
            "access_url": ["https://example.invalid/epoch_photometry_ccd.vot"],
            "description": ["Epoch_Photometry_Ccd time series"],
        }
    )
    url = datalink.pick_epoch_photometry_access_url(links_table, source_id=SAMPLE_SOURCE_ID)
    assert url == "https://example.invalid/epoch_photometry_ccd.vot"


def test_dr4_enrich_passes_through_when_invariants_present():
    """enrich_epoch_photometry returns the archive bytes unchanged when valid."""
    raw = VALID_VOTABLE.read_bytes()
    out = enrich_epoch_photometry(raw, band_code="G", source_id=SAMPLE_SOURCE_ID)
    assert out == raw


def test_dr4_enrich_raises_when_photcal_missing():
    """enrich_epoch_photometry fails fast instead of inventing a zero point."""
    raw = NO_PHOTCAL_VOTABLE.read_bytes()
    with pytest.raises(ValueError, match="PhotCal"):
        enrich_epoch_photometry(raw, band_code="G", source_id=SAMPLE_SOURCE_ID)


def test_dr4_fetch_lightcurve_wires_datalink_and_enrich(monkeypatch):
    """fetch_lightcurve calls links, downloads the product, then enriches it."""
    provider = GaiaDr4Provider()
    source_table = Table(
        {
            "source_id": [SAMPLE_SOURCE_ID],
            "ra": [274.587],
            "dec": [-21.707],
            "phot_g_mean_mag": [20.45],
        }
    )
    catalog = map_source_table_to_catalog(source_table, provider_id=config.PROVIDER_ID)
    g_row = catalog[catalog["filter_name"] == "Gaia G"][0]

    calls: dict[str, object] = {}

    def _fake_links_table(source_id, **kwargs):
        calls["links_source_id"] = source_id
        return Table({"access_url": ["https://example.invalid/epoch.vot"]})

    def _fake_pick_url(links_table, *, source_id):
        calls["picked"] = True
        return "https://example.invalid/epoch.vot"

    def _fake_product_bytes(access_url, **kwargs):
        calls["download_url"] = access_url
        return VALID_VOTABLE.read_bytes()

    monkeypatch.setattr(
        "lc_discovery.providers.gaia_dr4.provider.datalink.fetch_links_table",
        _fake_links_table,
    )
    monkeypatch.setattr(
        "lc_discovery.providers.gaia_dr4.provider.datalink.pick_epoch_photometry_access_url",
        _fake_pick_url,
    )
    monkeypatch.setattr(
        "lc_discovery.providers.gaia_dr4.provider.datalink.fetch_product_bytes",
        _fake_product_bytes,
    )

    result = provider.fetch_lightcurve(g_row["lc_key"])
    assert result == VALID_VOTABLE.read_bytes()
    assert calls["links_source_id"] == str(SAMPLE_SOURCE_ID)
    assert calls["download_url"] == "https://example.invalid/epoch.vot"
