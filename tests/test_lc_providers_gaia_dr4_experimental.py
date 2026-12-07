"""Tests for the experimental Gaia DR4 provider (CCD-level epoch photometry)."""

from __future__ import annotations

import io

import numpy as np
import pytest
import requests
from astropy.table import Table
from volightcurve import VOLightCurve

from lc_discovery.errors import ProviderUnavailableError
from lc_discovery.lc_key import decode_lc_key, encode_lc_key
from lc_discovery.providers.gaia_dr4_experimental import config, datalink
from lc_discovery.providers.gaia_dr4_experimental import provider as provider_module
from lc_discovery.providers.gaia_dr4_experimental.catalog import map_source_table_to_catalog
from lc_discovery.providers.gaia_dr4_experimental.fetch_metadata import (
    flatten_ccd_product,
)
from lc_discovery.providers.gaia_dr4_experimental.provider import GaiaDr4ExperimentalProvider
from lc_discovery.registry import get_provider, list_missions
from lc_discovery.simbad import SimbadResolveResult

SOURCE_ID = 30343944744320
# Deliberately not Gaia's real G zero point: proves the value is read from the product.
PRODUCT_ZP = "1234.5"

_PHOTCAL_PARAMS = f"""
<PARAM name="filterIdentifier" ucd="meta.id;instr.filter" utype="photDM:PhotometryFilter.identifier" datatype="char" arraysize="*" value="GAIA/GAIA4.G"/>
<PARAM name="zeroPointFlux" ucd="phot.mag;arith.zp" utype="photDM:PhotCal.zeroPoint.flux.value" datatype="float" unit="Jy" value="{PRODUCT_ZP}"/>
<PARAM name="magnitudeSystem" ucd="meta.code" utype="photDM:PhotCal.magnitudeSystem.type" datatype="char" arraysize="*" value="Vega"/>
<PARAM name="effectiveWavelength" ucd="em.wl.effective" utype="photDM:PhotometryFilter.spectralLocation.value" datatype="float" unit="Angstrom" value="6395.0"/>
"""

_AF = "af_obs_time af_flux af_flux_error af_flux_over_error af_mag".split()
_SM = "sm_obs_time sm_flux sm_flux_error sm_flux_over_error sm_mag".split()


def _ccd_votable(
    *,
    photcal_params: str = _PHOTCAL_PARAMS,
    with_group: bool = True,
    archive_zero_point: float = config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG,
) -> bytes:
    """Builds a two-transit product with the layout of a real EPOCH_PHOTOMETRY_CCD file.

    Magnitudes are computed from the fluxes with ``archive_zero_point``, as the
    archive computes them.
    """
    sm_mag = float(archive_zero_point - 2.5 * np.log10(2000.0))
    af_mag = float(archive_zero_point - 2.5 * np.log10(1000.0))
    refs = "".join(f'<FIELDref ref="{name}"/>' for name in _AF + _SM)
    group = (
        f'<GROUP name="PHOTCAL" ID="phot_sys-G" ucd="phot" utype="PhotDM:PhotCal">{refs}{photcal_params}</GROUP>'
        if with_group
        else ""
    )
    af_time_1 = " ".join(str(100.0 + k * 0.0001) for k in range(8)) + " NaN"
    af_time_2 = " ".join(str(200.0 + k * 0.0001) for k in range(9))
    nine = " ".join(["1000.0"] * 9)
    mags = " ".join([repr(af_mag)] * 9)
    rows = []
    for tid, sm_t, af_t in ((11, 99.9999, af_time_1), (22, 199.9999, af_time_2)):
        rows.append(
            f"<TR><TD>{tid}</TD><TD>{sm_t}</TD><TD>2000.0</TD><TD>2.0</TD><TD>1000.0</TD><TD>{sm_mag!r}</TD>"
            f"<TD>{af_t}</TD><TD>{nine}</TD><TD>{nine}</TD><TD>{nine}</TD><TD>{mags}</TD>"
            f"<TD>8512</TD><TD>8756</TD><TD>64 64 64</TD></TR>"
        )
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.4">
<RESOURCE type="results">
<TIMESYS ID="time_frame" refposition="BARYCENTER" timeorigin="2455197.5" timescale="TCB"/>
<TABLE>
<PARAM datatype="long" name="solution_id" ucd="meta.version" value="4545785689505005588"/>
<PARAM datatype="long" name="source_id" ucd="meta.id;meta.main" value="{SOURCE_ID}"/>
<FIELD datatype="long" name="transit_id" ucd="meta.id"><DESCRIPTION>Transit unique identifier</DESCRIPTION></FIELD>
<FIELD ID="sm_obs_time" datatype="double" name="sm_obs_time" ref="time_frame" ucd="time.epoch" unit="d"/>
<FIELD ID="sm_flux" datatype="float" name="sm_flux" ucd="phot.flux;stat.mean" unit="'electron'.s**-1"><DESCRIPTION>SM flux</DESCRIPTION></FIELD>
<FIELD ID="sm_flux_error" datatype="float" name="sm_flux_error" ucd="stat.error;phot.flux;em.opt" unit="'electron'.s**-1"/>
<FIELD ID="sm_flux_over_error" datatype="float" name="sm_flux_over_error" ucd="stat.snr;phot.flux;em.opt"/>
<FIELD ID="sm_mag" datatype="float" name="sm_mag" ucd="phot.mag;em.opt" unit="mag"/>
<FIELD ID="af_obs_time" arraysize="*" datatype="double" name="af_obs_time" ref="time_frame" ucd="time.epoch" unit="d"/>
<FIELD ID="af_flux" arraysize="*" datatype="float" name="af_flux" ucd="phot.flux;stat.mean" unit="'electron'.s**-1"><DESCRIPTION>CCD-level G band fluxes for AF</DESCRIPTION></FIELD>
<FIELD ID="af_flux_error" arraysize="*" datatype="float" name="af_flux_error" ucd="stat.error;phot.flux;em.opt" unit="'electron'.s**-1"/>
<FIELD ID="af_flux_over_error" arraysize="*" datatype="float" name="af_flux_over_error" ucd="stat.snr;phot.flux;em.opt"/>
<FIELD ID="af_mag" arraysize="*" datatype="float" name="af_mag" ucd="phot.mag;em.opt" unit="mag"/>
<FIELD datatype="short" name="transit_acq_flags" ucd="meta.code.qual"/>
<FIELD datatype="short" name="transit_proc_flags" ucd="meta.code.qual"/>
<FIELD arraysize="*" datatype="short" name="ccd_acq_flags" ucd="meta.code.qual"/>
{group}
<DATA><TABLEDATA>{"".join(rows)}</TABLEDATA></DATA>
</TABLE>
</RESOURCE>
</VOTABLE>""".encode()


def _source_table() -> Table:
    return Table(
        {
            "source_id": [SOURCE_ID],
            "ra": [45.1],
            "dec": [0.2],
            "phot_g_mean_mag": [9.8],
            "classifier_best_class_name": ["ECL"],
        }
    )


def test_registered_with_own_data_group_and_gaia_dr4_unchanged():
    """The experimental provider is listed alone in its group; gaia_dr4 keeps its group."""
    by_id = {item.mission_id: item for item in list_missions()}
    experimental = by_id[config.PROVIDER_ID]
    assert experimental.data_group == config.PROVIDER_ID
    assert experimental.group_rank == 1
    assert experimental.capabilities.supports_id_lookup is True
    assert experimental.capabilities.supports_cone_search is False
    assert experimental.capabilities.supports_name_resolve is True
    assert by_id["gaia_dr4"].data_group == "gaia_dr4_epoch_photometry"


def test_data_request_params_match_links_response_form():
    """The URL parameters match those the DataLink links response advertises."""
    params = datalink.data_request_params(SOURCE_ID, "EPOCH_PHOTOMETRY_CCD")
    assert params == {
        "ID": f"Gaia DR4 {SOURCE_ID}",
        "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY_CCD",
        "LINKING_PARAMETER": "SOURCE_ID",
    }


def test_catalog_one_ccd_row_without_filter_identifier():
    """One row per source (Sampling CCD); filter_identifier stays empty at search."""
    catalog = map_source_table_to_catalog(_source_table(), provider_id=config.PROVIDER_ID)
    assert len(catalog) == 1
    samplings = [decode_lc_key(key)["payload"]["sampling"] for key in catalog["lc_key"]]
    assert samplings == [config.SAMPLING_CCD]
    assert list(catalog[config.FIELD_SAMPLING]) == list(config.SAMPLING_LABELS.values())
    assert all(value in (None, "") or value is np.ma.masked for value in catalog["filter_identifier"])
    assert list(catalog["filter_name"]) == ["Gaia G"]
    assert float(catalog["mag"][0]) == pytest.approx(9.8)


def test_search_catalog_id_only(monkeypatch):
    """A source_id runs the TAP lookup; no id gives an empty table without a query."""
    calls = []

    def fake_tap(url, adql, *, dialect):
        calls.append(adql)
        return _source_table()

    monkeypatch.setattr(provider_module, "run_tap_sync_query", fake_tap)
    provider = GaiaDr4ExperimentalProvider()
    assert len(provider.search_catalog(ra_deg=1.0, dec_deg=2.0, radius_arcsec=5.0)) == 0
    assert calls == []
    catalog = provider.search_catalog(archive_id=f"Gaia DR4 {SOURCE_ID}")
    assert len(catalog) == 1
    assert f"gs.source_id = {SOURCE_ID}" in calls[0]


DR3_ID = 1936512041221649536


def _simbad(*identifiers: str) -> SimbadResolveResult:
    return SimbadResolveResult(
        query_name="V* AA And", main_id="V* AA And", identifiers=identifiers, ra_deg=0.0, dec_deg=0.0
    )


def test_by_id_query_takes_one_classifier():
    """vari_classifier_result has one row per classifier; only Ovr is joined."""
    adql = config.adql_gaia_source_by_id(SOURCE_ID)
    assert "vcr.classifier_name = 'Ovr'" in adql
    assert adql.index("classifier_name") < adql.index("WHERE")


def test_simbad_pick_prefers_dr4_then_dr3():
    provider = GaiaDr4ExperimentalProvider()
    both = provider.pick_archive_id_from_simbad(_simbad(f"Gaia DR3 {DR3_ID}", f"Gaia DR4 {SOURCE_ID}"))
    assert (both.archive_id, both.match_kind) == (str(SOURCE_ID), "gaia_source_id")
    dr3 = provider.pick_archive_id_from_simbad(_simbad("HD 218915", f"Gaia DR3 {DR3_ID}"))
    assert (dr3.archive_id, dr3.match_kind) == (f"Gaia DR3 {DR3_ID}", "gaia_dr3_source_id")
    assert provider.pick_archive_id_from_simbad(_simbad("HD 218915", "Gaia DR2 123456789012")) is None


def test_resolve_target_name_bare_digits_are_dr4():
    provider = GaiaDr4ExperimentalProvider()
    assert provider.resolve_target_name(str(DR3_ID)).archive_id == str(DR3_ID)
    assert provider.resolve_target_name(str(DR3_ID)).match_kind == "gaia_source_id"
    assert provider.resolve_target_name(f"Gaia DR3 {DR3_ID}").archive_id == f"Gaia DR3 {DR3_ID}"


def _fake_tap(neighbours: Table, calls: list):
    def fake(url, adql, *, dialect):
        calls.append(adql)
        if config.DR3_NEIGHBOURHOOD_TABLE in adql:
            return neighbours
        return _source_table()

    return fake


def test_dr3_id_takes_probable_match_with_smallest_magnitude_difference(monkeypatch):
    """Of several probable DR4 matches, the smallest |magnitude_difference| is looked up."""
    neighbours = Table(
        {
            "source_id": [111, 222, 333],
            "dr3_source_id": [DR3_ID] * 3,
            "angular_distance": [5.0, 0.2, 9.0],
            "magnitude_difference": [0.3, -0.01, 0.05],
        }
    )
    calls = []
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(neighbours, calls))
    catalog = GaiaDr4ExperimentalProvider().search_catalog(archive_id=f"Gaia DR3 {DR3_ID}")
    assert len(catalog) == 1
    assert f"dr3_source_id = {DR3_ID}" in calls[0] and "probable_match = 'true'" in calls[0]
    assert "gs.source_id = 222" in calls[1]


def test_dr3_id_without_probable_match_gives_empty_table(monkeypatch):
    empty = Table({"source_id": [], "dr3_source_id": [], "angular_distance": [], "magnitude_difference": []})
    calls = []
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(empty, calls))
    assert len(GaiaDr4ExperimentalProvider().search_catalog(archive_id=f"Gaia DR3 {DR3_ID}")) == 0
    assert len(calls) == 1


def test_product_without_photcal_is_refused():
    with pytest.raises(ValueError, match="0 PhotCal GROUPs"):
        flatten_ccd_product(_ccd_votable(with_group=False), source_id=SOURCE_ID)


def test_incomplete_photcal_is_refused_not_filled():
    """A PhotCal without a zero-point flux is refused."""
    params = "\n".join(line for line in _PHOTCAL_PARAMS.splitlines() if "zeroPointFlux" not in line)
    raw = _ccd_votable(photcal_params=params)
    with pytest.raises(ValueError, match="zero-point flux"):
        flatten_ccd_product(raw, source_id=SOURCE_ID)


def test_ccd_sampling_one_row_per_ccd_with_archive_calibration():
    """SM + AF entries become rows; the PhotCal and TIMESYS come from the product."""
    out = flatten_ccd_product(_ccd_votable(), source_id=SOURCE_ID, ra_deg=45.1, dec_deg=0.2)
    volc = VOLightCurve(io.BytesIO(out), strict=True)
    table = volc.table
    # 2 SM + 8 AF (one AF time masked, dropped) + 9 AF
    assert len(table) == 19
    assert list(table["ccd_strip"]).count("SM") == 2
    assert np.all(np.diff(np.asarray(table["obs_time"], dtype=float)) >= 0)
    sm_rows = table[table["ccd_strip"] == "SM"]
    assert np.all(np.ma.getmaskarray(sm_rows["af_position"]))
    af_positions = np.asarray(table[table["ccd_strip"] == "AF"]["af_position"], dtype=int)
    assert af_positions.min() == 1 and af_positions.max() == 9

    timesys = volc.timesys
    assert (timesys.timescale, timesys.refposition) == ("TCB", "BARYCENTER")
    assert float(timesys.timeorigin) == pytest.approx(2455197.5)

    assert set(volc.photdms) == {"flux", "flux_error", "mag"}
    mag_cal = volc.photdms["mag"].photcal
    assert mag_cal.zp_flux.value == pytest.approx(float(PRODUCT_ZP))
    assert str(mag_cal.zp_flux.unit) == "Jy"
    assert mag_cal.zp_mag.value == 0.0
    assert mag_cal.photometry_filter.filter_id == "GAIA/GAIA4.G"
    for name in ("flux", "flux_error"):
        flux_cal = volc.photdms[name].photcal
        assert flux_cal.zp_flux.value == 1.0
        assert str(flux_cal.zp_flux.unit) == str(table["flux"].unit) == "electron / s"
        assert flux_cal.zp_mag.value == pytest.approx(config.GAIA_DR4_G_ZERO_POINT_MAG)
        assert flux_cal.photometry_filter.filter_id == "GAIA/GAIA4.G"
    assert not any(volc.conversion_problems(name) for name in ("flux", "flux_error", "mag"))


def test_zero_point_constants_are_the_two_published_systems():
    """Official v3.5 for the flux PhotCal, processing v3.4 for the archive mag check."""
    assert config.GAIA_DR4_G_ZERO_POINT_MAG == 25.6273
    assert config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG == 25.6237


def test_ccd_sampling_flux_converts_to_official_g():
    """flux -> mag with the issued PhotCal gives the archive mag + 0.0036 (v3.5 - v3.4)."""
    out = flatten_ccd_product(_ccd_votable(), source_id=SOURCE_ID)
    volc = VOLightCurve(io.BytesIO(out), strict=True)
    converted = volc.add_mag_column_from_flux("flux")
    diff = np.asarray(volc.table[converted], float) - np.asarray(volc.table["mag"], float)
    assert diff == pytest.approx(np.full(diff.shape, 0.0036), abs=1e-6)


def test_ccd_sampling_explains_the_two_zero_points_in_the_file():
    """GROUP DESCRIPTIONs, FIELD descriptions and an INFO state both zero points."""
    out = flatten_ccd_product(_ccd_votable(), source_id=SOURCE_ID)
    volc = VOLightCurve(io.BytesIO(out), strict=True)
    for name in ("flux", "mag"):
        text = " ".join(volc.photdms[name].photcal.description.split())
        assert "25.6273" in text and "25.6237" in text and "0.0036" in text
        assert "arXiv:2612.06191" in text
    assert "25.6237" in volc.table["mag"].description
    assert "25.6273" in volc.table["flux"].description
    assert b'name="photometric_system"' in out


def test_ccd_sampling_describes_every_column():
    """Every issued FIELD has a description; archive texts are carried, added columns say so."""
    out = flatten_ccd_product(_ccd_votable(), source_id=SOURCE_ID)
    table = VOLightCurve(io.BytesIO(out), strict=True).table
    assert all(" ".join((table[name].description or "").split()) for name in table.colnames)
    flux_text = " ".join(table["flux"].description.split())
    assert "SM rows (sm_flux): SM flux." in flux_text
    assert "AF rows (af_flux): CCD-level G band fluxes for AF." in flux_text
    assert "Transit unique identifier. Repeated on every row of the transit." in " ".join(table["transit_id"].description.split())
    assert "(none in the archive)" in table["obs_time"].description
    assert b'name="ccd_strip" ucd="meta.id"' in out
    assert table["ccd_strip"].description.startswith("The Gaia focal-plane CCD strip")
    assert table["af_position"].description.startswith("Position (1-9)")
    assert not any("lc_discovery" in table[name].description or "Archive:" in table[name].description
                   for name in table.colnames)


def test_ccd_sampling_refuses_product_with_other_zero_point():
    """Archive magnitudes recomputed with the official 25.6273 no longer match: refused."""
    raw = _ccd_votable(archive_zero_point=25.6273)
    with pytest.raises(ValueError, match="G zero point of 25.6273"):
        flatten_ccd_product(raw, source_id=SOURCE_ID)


def test_ccd_sampling_refuses_non_g_product():
    params = _PHOTCAL_PARAMS.replace("GAIA/GAIA4.G", "GAIA/GAIA4.Gbp")
    with pytest.raises(ValueError, match="GAIA/GAIA4.Gbp"):
        flatten_ccd_product(_ccd_votable(photcal_params=params), source_id=SOURCE_ID)


def test_fetch_lightcurve_dispatches_on_sampling(monkeypatch):
    monkeypatch.setattr(datalink, "fetch_product_bytes", lambda source_id, retrieval_type: _ccd_votable())
    provider = GaiaDr4ExperimentalProvider()

    def key(sampling):
        return encode_lc_key(config.PROVIDER_ID, {"source_id": str(SOURCE_ID), "sampling": sampling})

    assert b'name="photcal"' in provider.fetch_lightcurve(key(config.SAMPLING_CCD))
    with pytest.raises(ValueError, match="unknown sampling"):
        provider.fetch_lightcurve(key("transit"))


def test_server_error_is_provider_unavailable(monkeypatch):
    """The data server's HTTP 500 (seen live for EPOCH_PHOTOMETRY) maps to ProviderUnavailableError."""

    class Response:
        status_code = 500
        url = config.DATA_URL
        content = b"<html>HTTP Status 500</html>"

    monkeypatch.setattr(requests, "get", lambda *args, **kwargs: Response())
    with pytest.raises(ProviderUnavailableError, match="HTTP 500"):
        datalink.fetch_product_bytes(SOURCE_ID, "EPOCH_PHOTOMETRY")


def test_get_provider_returns_experimental():
    assert isinstance(get_provider(config.PROVIDER_ID), GaiaDr4ExperimentalProvider)
