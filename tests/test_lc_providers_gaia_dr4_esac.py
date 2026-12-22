"""Tests for the Gaia DR4 (ESAC) provider (CCD and transit epoch photometry)."""

from __future__ import annotations

import io

import numpy as np
import pytest
import requests
from astropy.table import Table
from volightcurve import PhotCal, PhotDM, VOLightCurve

from lc_discovery.errors import ProviderUnavailableError
from lc_discovery.lc_key import decode_lc_key, encode_lc_key
from lc_discovery.providers.gaia_dr4_esac import config, datalink
from lc_discovery.providers.gaia_dr4_esac import provider as provider_module
from lc_discovery.providers.gaia_dr4_esac.catalog import map_source_table_to_catalog
from lc_discovery.providers.gaia_dr4_esac.fetch_metadata import (
    _add_mag_error,
    flatten_ccd_product,
    issue_transit_band,
)
from lc_discovery.providers.gaia_dr4_esac.provider import GaiaDr4EsacProvider
from lc_discovery.registry import list_missions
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


# Archive PhotCal values of a real EPOCH_PHOTOMETRY file (AA And, Gaia DR4 1936512041221649536).
_TRANSIT_PHOTCALS = {
    "G": ("GAIA/GAIA4.G", "3328.164", "6395.0"),
    "BP": ("GAIA/GAIA4.Gbp", "3663.729", "5202.0"),
    "RP": ("GAIA/GAIA4.Grp", "2620.688", "7856.5"),
}
_TRANSIT_SUFFIXES = "obs_time flux flux_error flux_over_error mag".split()


def _transit_votable(*, bands=("G", "BP", "RP"), bp_processing_zero_point=None) -> bytes:
    """Builds a three-transit file with the layout of a real EPOCH_PHOTOMETRY file.

    G has a time in every transit; BP has none in transit 22 (an empty cell, as
    in the archive); RP has all three. Magnitudes use the processing zero points.
    ``bands`` lists the bands that get a PhotCal GROUP.
    """
    zp = {code: band.processing_zero_point_mag for code, band in config.GAIA_DR4_BANDS.items()}
    if bp_processing_zero_point is not None:
        zp["BP"] = bp_processing_zero_point
    fields = ['<FIELD datatype="long" name="transit_id" ucd="meta.id"><DESCRIPTION>Transit unique identifier</DESCRIPTION></FIELD>',
              '<FIELD ID="g_n_obs" datatype="short" name="g_n_obs" ucd="meta.number"><DESCRIPTION>Number of G CCD observations</DESCRIPTION></FIELD>']
    for prefix in ("g", "bp", "rp"):
        fields += [
            f'<FIELD ID="{prefix}_obs_time" datatype="double" name="{prefix}_obs_time" ref="time_frame" ucd="time.epoch" unit="d"><DESCRIPTION>{prefix} time</DESCRIPTION></FIELD>',
            f'<FIELD ID="{prefix}_flux" datatype="float" name="{prefix}_flux" ucd="phot.flux" unit="\'electron\'.s**-1"><DESCRIPTION>{prefix} flux</DESCRIPTION></FIELD>',
            f'<FIELD ID="{prefix}_flux_error" datatype="float" name="{prefix}_flux_error" ucd="stat.error;phot.flux" unit="\'electron\'.s**-1"><DESCRIPTION>{prefix} flux error</DESCRIPTION></FIELD>',
            f'<FIELD ID="{prefix}_flux_over_error" datatype="float" name="{prefix}_flux_over_error" ucd="stat.snr;phot.flux"><DESCRIPTION>{prefix} snr</DESCRIPTION></FIELD>',
            f'<FIELD ID="{prefix}_mag" datatype="float" name="{prefix}_mag" ucd="phot.mag" unit="mag"><DESCRIPTION>{prefix} mag</DESCRIPTION></FIELD>',
        ]
    fields += ['<FIELD datatype="short" name="transit_acq_flags" ucd="meta.code.qual"><DESCRIPTION>Acquisition flags</DESCRIPTION></FIELD>',
               '<FIELD datatype="short" name="transit_proc_flags" ucd="meta.code.qual"><DESCRIPTION>Processing flags</DESCRIPTION></FIELD>']
    groups = []
    for code in bands:
        band = config.GAIA_DR4_BANDS[code]
        filter_id, zp_flux, wavelength = _TRANSIT_PHOTCALS[code]
        refs = "".join(f'<FIELDref ref="{band.column_prefix}_{suffix}"/>' for suffix in _TRANSIT_SUFFIXES)
        if code == "G":
            refs += '<FIELDref ref="g_n_obs"/>'
        params = (_PHOTCAL_PARAMS.replace("GAIA/GAIA4.G", filter_id)
                  .replace(PRODUCT_ZP, zp_flux).replace("6395.0", wavelength))
        groups.append(f'<GROUP name="PHOTCAL" ID="phot_sys-{code}" ucd="phot" utype="PhotDM:PhotCal">{refs}{params}</GROUP>')

    def cells(code, time, flux):
        if time is None:
            return "<TD></TD>" * 5
        mag = float(zp[code] - 2.5 * np.log10(flux))
        return f"<TD>{time}</TD><TD>{flux}</TD><TD>{flux / 100}</TD><TD>100.0</TD><TD>{mag!r}</TD>"

    rows = []
    for tid, t in ((11, 100.0), (22, 300.0), (33, 200.0)):
        bp_time = None if tid == 22 else t + 0.0003
        rows.append(f"<TR><TD>{tid}</TD><TD>9</TD>{cells('G', t, 1000.0)}{cells('BP', bp_time, 400.0)}"
                    f"{cells('RP', t + 0.0006, 700.0)}<TD>0</TD><TD>{tid}</TD></TR>")
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.4">
<RESOURCE type="results">
<TIMESYS ID="time_frame" refposition="BARYCENTER" timeorigin="2455197.5" timescale="TCB"/>
<TABLE>
<PARAM datatype="long" name="solution_id" ucd="meta.version" value="4545785689505005588"/>
<PARAM datatype="long" name="source_id" ucd="meta.id;meta.main" value="{SOURCE_ID}"/>
{"".join(fields)}
{"".join(groups)}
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
            "num_selected_gccd": [1057],
            "num_selected_g_fov": [124],
            "num_selected_bp": [117],
            "num_selected_rp": [117],
        }
    )


def test_registered_in_the_gaia_dr4_group_and_old_ids_gone():
    """Registered in the Gaia DR4 epoch-photometry group; gaia_dr4 and the old id are gone."""
    by_id = {item.mission_id: item for item in list_missions()}
    esac = by_id["gaia_dr4_esac"]
    assert esac.data_group == "gaia_dr4_epoch_photometry"
    assert esac.group_rank == 1
    assert esac.capabilities.supports_id_lookup is True
    assert esac.capabilities.supports_cone_search is True
    assert esac.capabilities.supports_name_resolve is True
    assert "gaia_dr4" not in by_id and "gaia_dr4_experimental" not in by_id


def test_data_request_params_match_links_response_form():
    """The URL parameters match those the DataLink links response advertises."""
    params = datalink.data_request_params(SOURCE_ID, "EPOCH_PHOTOMETRY_CCD")
    assert params == {
        "ID": f"Gaia DR4 {SOURCE_ID}",
        "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY_CCD",
        "LINKING_PARAMETER": "SOURCE_ID",
    }


def test_catalog_four_rows_ccd_g_then_transit_g_bp_rp():
    """Four rows per source: CCD G, transit G, BP, RP; bands told apart by filter_name.

    filter_identifier stays empty at search; the mean G magnitude is on the G rows only.
    """
    catalog = map_source_table_to_catalog(_source_table(), provider_id=config.PROVIDER_ID)
    assert len(catalog) == 4
    payloads = [decode_lc_key(key)["payload"] for key in catalog["lc_key"]]
    assert [p["sampling"] for p in payloads] == [config.SAMPLING_CCD] + [config.SAMPLING_TRANSIT] * 3
    assert "band" not in payloads[0]
    assert [p["band"] for p in payloads[1:]] == list(config.TRANSIT_BAND_CODES)
    assert list(catalog[config.FIELD_SAMPLING]) == ["CCD", "transit", "transit", "transit"]
    assert list(catalog["filter_name"]) == ["Gaia G", "Gaia G", "Gaia BP", "Gaia RP"]
    assert all(value in (None, "") or value is np.ma.masked for value in catalog["filter_identifier"])
    assert list(catalog["n_points"]) == [1057, 124, 117, 117]
    mags = np.ma.asarray(catalog["mag"], dtype=float)
    assert list(np.ma.getmaskarray(mags)) == [False, False, True, True]
    assert float(mags[0]) == pytest.approx(9.8) and float(mags[1]) == pytest.approx(9.8)


def test_n_points_estimate_empty_without_vari_summary_row():
    """A source missing from vari_summary (masked counts) gets no n_points; no column is added."""
    table = _source_table()
    for column in config.N_POINTS_ESTIMATE_COLUMNS.values():
        table[column] = np.ma.masked_array(table[column], mask=[True])
    catalog = map_source_table_to_catalog(table, provider_id=config.PROVIDER_ID)
    assert len(catalog) == 4
    assert np.all(np.ma.getmaskarray(catalog["n_points"]))
    assert not any(column in catalog.colnames for column in config.N_POINTS_ESTIMATE_COLUMNS.values())


def test_by_id_query_reads_vari_summary_counts_when_switched_on():
    adql = config.adql_gaia_source_by_id(SOURCE_ID, with_n_points=True)
    assert "LEFT JOIN gaiadr4.vari_summary AS vs ON gs.source_id = vs.source_id" in adql
    for column in ("num_selected_gccd", "num_selected_g_fov", "num_selected_bp", "num_selected_rp"):
        assert f"vs.{column}" in adql


def test_n_points_is_switched_off_by_default():
    """vari_summary has no index: by default it is not queried and n_points stays empty."""
    assert config.RETRIEVE_N_POINTS_ESTIMATE is False
    adql = config.adql_gaia_source_by_id(SOURCE_ID)
    assert "vari_summary" not in adql and "num_selected" not in adql
    assert "LEFT JOIN gaiadr4.vari_classifier_result" in adql
    assert GaiaDr4EsacProvider.capabilities.discovery_catalog_includes_n_points is False
    assert "n_points is switched off" in GaiaDr4EsacProvider.description


def test_search_catalog_id_lookup(monkeypatch):
    """A source_id runs the TAP lookup; nothing to search by gives an empty table without a query.

    The cone search is tested in test_lc_providers_gaia_dr4_esac_cone.py.
    """
    calls = []

    def fake_tap(url, adql, *, dialect):
        calls.append(adql)
        return _source_table()

    monkeypatch.setattr(provider_module, "run_tap_sync_query", fake_tap)
    provider = GaiaDr4EsacProvider()
    assert len(provider.search_catalog()) == 0
    assert len(provider.search_catalog(ra_deg=1.0, dec_deg=2.0)) == 0
    assert calls == []
    catalog = provider.search_catalog(archive_id=f"Gaia DR4 {SOURCE_ID}")
    assert len(catalog) == 4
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
    provider = GaiaDr4EsacProvider()
    both = provider.pick_archive_id_from_simbad(_simbad(f"Gaia DR3 {DR3_ID}", f"Gaia DR4 {SOURCE_ID}"))
    assert (both.archive_id, both.match_kind) == (str(SOURCE_ID), "gaia_source_id")
    dr3 = provider.pick_archive_id_from_simbad(_simbad("HD 218915", f"Gaia DR3 {DR3_ID}"))
    assert (dr3.archive_id, dr3.match_kind) == (f"Gaia DR3 {DR3_ID}", "gaia_dr3_source_id")
    assert provider.pick_archive_id_from_simbad(_simbad("HD 218915", "Gaia DR2 123456789012")) is None


def test_resolve_target_name_bare_digits_are_dr4():
    provider = GaiaDr4EsacProvider()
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
    catalog = GaiaDr4EsacProvider().search_catalog(archive_id=f"Gaia DR3 {DR3_ID}")
    assert len(catalog) == 4
    assert f"dr3_source_id = {DR3_ID}" in calls[0] and "probable_match = 'true'" in calls[0]
    assert "gs.source_id = 222" in calls[1]


def test_dr3_id_without_probable_match_gives_empty_table(monkeypatch):
    empty = Table({"source_id": [], "dr3_source_id": [], "angular_distance": [], "magnitude_difference": []})
    calls = []
    monkeypatch.setattr(provider_module, "run_tap_sync_query", _fake_tap(empty, calls))
    assert len(GaiaDr4EsacProvider().search_catalog(archive_id=f"Gaia DR3 {DR3_ID}")) == 0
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


def test_ccd_sampling_leaves_sm_out_by_default():
    """With the hard-coded switch off (the default), only AF entries become rows."""
    assert config.CCD_SAMPLING_INCLUDE_SM is False
    out = flatten_ccd_product(_ccd_votable(), source_id=SOURCE_ID)
    table = VOLightCurve(io.BytesIO(out), strict=True).table
    # 8 AF (one AF time masked, dropped) + 9 AF
    assert len(table) == 17
    assert set(table["ccd_strip"]) == {"AF"}
    assert not np.any(np.ma.getmaskarray(table["af_position"]))
    assert "SM observations are left out" in table["ccd_strip"].description
    assert "sm_flux" not in table["flux"].description
    assert "empty for SM rows" not in table["af_position"].description


def test_ccd_sampling_without_sm_does_not_need_sm_columns():
    """SM left out: a file whose PhotCal does not cover the sm_* columns is still issued."""
    raw = _ccd_votable().replace(b"".join(f'<FIELDref ref="{name}"/>'.encode() for name in _SM), b"")
    assert len(VOLightCurve(io.BytesIO(flatten_ccd_product(raw, source_id=SOURCE_ID)), strict=True).table) == 17


def _flux_calibration(volc, version: str) -> PhotDM:
    """The flux calibration whose photCalIdentifier ends with ``version`` (v3.4, v3.5, Jy)."""
    [photdm] = [p for p in volc.calibrations["flux"] if p.photcal.identifier.endswith(version)]
    return photdm


def _flux_minus_archive_mag(volc, version: str) -> np.ndarray:
    """flux converted with one Pogson calibration, minus the archive mag."""
    mag = _flux_calibration(volc, version).photcal.flux_to_mag(volc.table["flux"])
    return np.asarray(mag.value, float) - np.asarray(volc.table["mag"], float)


def _check_flux_calibrations(volc, filter_id: str, band) -> None:
    """Pogson v3.4, Pogson v3.5 and LinearFlux, in that order, with their identifiers."""
    assert [p.photcal.identifier for p in volc.calibrations["flux"]] == [
        f"{filter_id}/Vega/v3.4", f"{filter_id}/Vega/v3.5", f"{filter_id}/Jy"]
    for version, zero_point in (("v3.4", band.processing_zero_point_mag), ("v3.5", band.zero_point_mag)):
        cal = _flux_calibration(volc, version).photcal
        assert (cal.zp_flux.value, str(cal.zp_flux.unit)) == (1.0, "electron / s")
        assert cal.zp_mag.value == pytest.approx(zero_point)
        assert cal.photometry_filter.filter_id == filter_id
    linear = _flux_calibration(volc, "Jy").photcal
    assert type(linear.zero_point).__name__ == "LinearFluxZeroPoint"
    assert str(linear.zp_flux.unit) == "Jy" and str(linear.zp_mag.unit) == "electron / s"
    assert linear.zp_mag.value == pytest.approx(10 ** (0.4 * band.processing_zero_point_mag), rel=5e-6)  # 6 digits
    assert volc.calibration_problems() == {}
    # meta.main on the official group only (our recommendation, an experiment).
    assert [r["main"] for r in volc.calibrations_of("flux")] == [False, True, False]


def test_ccd_sampling_one_row_per_ccd_with_archive_calibration(monkeypatch):
    """SM switched on: SM + AF entries become rows; the PhotCal and TIMESYS come from the product."""
    monkeypatch.setattr(config, "CCD_SAMPLING_INCLUDE_SM", True)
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

    assert set(volc.calibrations) == {"flux", "mag"}
    [mag_photdm] = volc.calibrations["mag"]
    mag_cal = mag_photdm.photcal
    assert mag_cal.zp_flux.value == pytest.approx(float(PRODUCT_ZP))
    assert str(mag_cal.zp_flux.unit) == "Jy"
    assert mag_cal.zp_mag.value == 0.0
    assert mag_cal.photometry_filter.filter_id == "GAIA/GAIA4.G"
    assert str(table["flux"].unit) == "electron / s"
    _check_flux_calibrations(volc, "GAIA/GAIA4.G", config.GAIA_DR4_BANDS["G"])
    assert _flux_calibration(volc, "Jy").photcal.zp_flux.value == pytest.approx(float(PRODUCT_ZP))
    assert not volc.conversion_problems("mag")


def test_zero_point_constants_are_the_two_published_systems():
    """Official v3.5 for the flux PhotCal, processing v3.4 for the archive mag check."""
    assert config.GAIA_DR4_G_ZERO_POINT_MAG == 25.6273
    assert config.GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG == 25.6237


def test_ccd_sampling_flux_converts_to_both_g_systems():
    """flux -> mag: the v3.4 group gives the archive mag, the v3.5 group mag + 0.0036."""
    out = flatten_ccd_product(_ccd_votable(), source_id=SOURCE_ID)
    volc = VOLightCurve(io.BytesIO(out), strict=True)
    for version, offset in (("v3.4", 0.0), ("v3.5", 0.0036)):
        diff = _flux_minus_archive_mag(volc, version)
        assert diff == pytest.approx(np.full(diff.shape, offset), abs=1e-6)


def test_ccd_sampling_explains_the_two_zero_points_in_the_file():
    """GROUP DESCRIPTIONs, FIELD descriptions and an INFO state both zero points."""
    out = flatten_ccd_product(_ccd_votable(), source_id=SOURCE_ID)
    volc = VOLightCurve(io.BytesIO(out), strict=True)
    def text(photdm):
        return " ".join(photdm.photcal.description.split())

    mag_text = text(volc.calibrations["mag"][0])
    assert "25.6273" in mag_text and "25.6237" in mag_text and "0.0036" in mag_text
    assert "25.6273" in text(_flux_calibration(volc, "v3.5")) and "0.0036" in text(_flux_calibration(volc, "v3.5"))
    assert "25.6237" in text(_flux_calibration(volc, "v3.4"))
    assert all("arXiv:2612.06191" in text(photdm) for photdm in volc.calibrations["flux"][:2] + volc.calibrations["mag"])
    linear = text(_flux_calibration(volc, "Jy"))
    assert "arbitrary choice of lc_discovery" in linear and "3336.45 Jy (v3.4)" in linear
    assert "25.6237" in volc.table["mag"].description
    assert "25.6273" in volc.table["flux"].description
    assert b'name="photometric_system"' in out


def test_ccd_sampling_describes_every_column(monkeypatch):
    """Every issued FIELD has a description; archive texts are carried, added columns say so."""
    monkeypatch.setattr(config, "CCD_SAMPLING_INCLUDE_SM", True)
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


def test_zero_point_check_is_optional(monkeypatch):
    """With the temporary check switched off, the same product is issued."""
    monkeypatch.setattr(config, "CHECK_PROCESSING_ZERO_POINT", False)
    out = flatten_ccd_product(_ccd_votable(archive_zero_point=25.6273), source_id=SOURCE_ID)
    assert len(VOLightCurve(io.BytesIO(out), strict=True).table) == 17


def test_ccd_sampling_refuses_non_g_product():
    params = _PHOTCAL_PARAMS.replace("GAIA/GAIA4.G", "GAIA/GAIA4.Gbp")
    with pytest.raises(ValueError, match="GAIA/GAIA4.Gbp"):
        flatten_ccd_product(_ccd_votable(photcal_params=params), source_id=SOURCE_ID)


def _issue(band_code, raw=None):
    out = issue_transit_band(raw or _transit_votable(), source_id=SOURCE_ID, band_code=band_code)
    return out, VOLightCurve(io.BytesIO(out), strict=True)


def test_transit_sampling_one_band_one_row_per_transit_with_a_time():
    """G and RP keep all three transits; BP drops the transit without a BP time; sorted by time."""
    expected_columns = ["obs_time", "flux", "flux_error", "flux_over_error", "mag", "mag_error",
                        "transit_id", "transit_acq_flags", "transit_proc_flags"]
    for code, n_rows in (("G", 3), ("BP", 2), ("RP", 3)):
        _out, volc = _issue(code)
        table = volc.table
        assert len(table) == n_rows
        assert np.all(np.diff(np.asarray(table["obs_time"], dtype=float)) > 0)
        columns = expected_columns[:6] + (["n_obs"] if code == "G" else []) + expected_columns[6:]
        assert table.colnames == columns
    assert list(_issue("BP")[1].table["transit_id"]) == [11, 33]
    assert list(_issue("G")[1].table["transit_id"]) == [11, 33, 22]


def test_transit_sampling_carries_the_band_photcal():
    """mag has the band's own archive GROUP; flux the two zero points and the linear one."""
    for code, (filter_id, zp_flux, _wl) in _TRANSIT_PHOTCALS.items():
        _out, volc = _issue(code)
        mag_cal = volc.calibrations["mag"][0].photcal
        assert mag_cal.photometry_filter.filter_id == filter_id
        assert mag_cal.zp_flux.value == pytest.approx(float(zp_flux))
        _check_flux_calibrations(volc, filter_id, config.GAIA_DR4_BANDS[code])
        assert _flux_calibration(volc, "Jy").photcal.zp_flux.value == pytest.approx(float(zp_flux))
        assert not volc.conversion_problems("mag")


def test_transit_sampling_flux_converts_with_official_minus_processing_offset():
    """flux -> mag minus archive mag: 0 with v3.4; G 0.0036, BP 0.0060, RP 0.0 with v3.5."""
    for code in ("G", "BP", "RP"):
        band = config.GAIA_DR4_BANDS[code]
        _out, volc = _issue(code)
        offset = band.zero_point_mag - band.processing_zero_point_mag
        for version, expected in (("v3.4", 0.0), ("v3.5", offset)):
            diff = _flux_minus_archive_mag(volc, version)
            assert diff == pytest.approx(np.full(diff.shape, expected), abs=1e-6)


def test_transit_sampling_describes_every_column():
    """Archive descriptions are carried; calibrated columns add the band's zero points."""
    out, volc = _issue("BP")
    table = volc.table
    assert all(" ".join((table[name].description or "").split()) for name in table.colnames)
    assert table["transit_id"].description == "Transit unique identifier."
    mag_text = " ".join(table["mag"].description.split())
    assert mag_text.startswith("bp mag.") and "25.3313" in mag_text
    assert "25.3373" in " ".join(table["flux"].description.split())
    assert b'name="photometric_system"' in out
    assert "Number of G CCD observations." == _issue("G")[1].table["n_obs"].description


def test_mag_error_is_added_and_belongs_to_mag(monkeypatch):
    """Every product issues mag_error = 2.5/ln(10) / flux_over_error, linked to mag by the measure group."""
    for name, out in _issued_variants(monkeypatch).items():
        volc = VOLightCurve(io.BytesIO(out), strict=True)
        table = volc.table
        snr = np.ma.filled(np.ma.asarray(table["flux_over_error"], dtype=float), np.nan)
        error = np.ma.filled(np.ma.asarray(table["mag_error"], dtype=float), np.nan)
        assert np.isfinite(error).any(), name
        np.testing.assert_allclose(error, 1.0857362047581296 / snr, rtol=1e-6, err_msg=name)
        assert str(table["mag_error"].unit) == "mag"
        assert table["mag_error"].info.meta["ucd"] == f"stat.error;{table['mag'].info.meta['ucd']}"
        assert "Not in the Gaia archive" in " ".join(table["mag_error"].description.split())
        [measurement] = volc.measurements
        assert measurement.values() == ["flux", "mag"], name
        assert measurement.owner_of("flux_over_error") == "flux", name
        assert volc.error_link("mag").column == "mag_error"
        assert volc.error_link("flux").column == "flux_error"


def test_mag_error_is_empty_without_a_magnitude_or_a_positive_ratio():
    """No magnitude, or a missing, zero or negative flux_over_error, gives an empty cell."""
    table = Table({"mag": np.ma.array([15.0, 15.0, 15.0, 15.0, 15.0], mask=[0, 1, 0, 0, 0]),
                   "flux_over_error": np.ma.array([100.0, 100.0, 1.0, 0.0, -5.0], mask=[0, 0, 1, 0, 0])})
    _add_mag_error(table, PhotDM(photcal=PhotCal(zp_flux=3328.164, zp_flux_unit="Jy", zp_mag=0.0)))
    assert np.ma.getmaskarray(table["mag_error"]).tolist() == [False, True, True, True, True]
    assert table["mag_error"][0] == pytest.approx(0.010857362)


def test_transit_sampling_refuses_band_without_photcal():
    raw = _transit_votable(bands=("G", "RP"))
    with pytest.raises(ValueError, match="0 PhotCal GROUPs for 'GAIA/GAIA4.Gbp'"):
        issue_transit_band(raw, source_id=SOURCE_ID, band_code="BP")
    assert len(_issue("RP", raw)[1].table) == 3


def test_transit_sampling_zero_point_check_per_band(monkeypatch):
    """BP magnitudes made with the official 25.3373 are refused; the check can be switched off."""
    raw = _transit_votable(bp_processing_zero_point=25.3373)
    with pytest.raises(ValueError, match="BP zero point of 25.3373"):
        issue_transit_band(raw, source_id=SOURCE_ID, band_code="BP")
    monkeypatch.setattr(config, "CHECK_PROCESSING_ZERO_POINT", False)
    assert len(_issue("BP", raw)[1].table) == 2


def _issued_variants(monkeypatch) -> dict[str, bytes]:
    """Every light curve the plugin issues: CCD without and with SM, transit G, BP, RP."""
    issued = {"ccd": flatten_ccd_product(_ccd_votable(), source_id=SOURCE_ID)}
    monkeypatch.setattr(config, "CCD_SAMPLING_INCLUDE_SM", True)
    issued["ccd_with_sm"] = flatten_ccd_product(_ccd_votable(), source_id=SOURCE_ID)
    monkeypatch.setattr(config, "CCD_SAMPLING_INCLUDE_SM", False)
    for code in ("G", "BP", "RP"):
        issued[f"transit_{code}"] = issue_transit_band(_transit_votable(), source_id=SOURCE_ID, band_code=code)
    return issued


def test_zero_point_unit_is_the_flux_columns_own_text(monkeypatch):
    """One spelling per file: the flux columns, the two Pogson zero-point fluxes and the
    LinearFlux reference carry 'electron'.s**-1."""
    for name, out in _issued_variants(monkeypatch).items():
        text = out.decode()
        assert "electron / s" not in text, name
        assert text.count('unit="&apos;electron&apos;.s**-1"') == 5, name


def test_flux_converts_to_the_magnitudes_and_to_the_same_jy(monkeypatch):
    """v3.4 gives the mag column, v3.5 the band's offset; LinearFlux gives the Jy of mag."""
    for name, out in _issued_variants(monkeypatch).items():
        curve = VOLightCurve(io.BytesIO(out), strict=True)
        band = config.GAIA_DR4_BANDS[name.split("_")[1] if name.startswith("transit") else "G"]
        offset = band.zero_point_mag - band.processing_zero_point_mag
        np.testing.assert_allclose(_flux_minus_archive_mag(curve, "v3.4"), 0.0, atol=1e-6, err_msg=name)
        np.testing.assert_allclose(_flux_minus_archive_mag(curve, "v3.5"), offset, atol=1e-6, err_msg=name)
        [linear] = [way for way in curve.ways_to_jy("flux") if way.kind == "linear"]
        np.testing.assert_allclose(curve.to_jy("flux", linear).value.value,
                                   curve.to_jy("mag").value.value, rtol=1e-5, err_msg=name)


def test_fetch_lightcurve_dispatches_on_sampling(monkeypatch):
    """CCD reads EPOCH_PHOTOMETRY_CCD; transit reads EPOCH_PHOTOMETRY and issues one band."""
    requested = []

    def fake_fetch(source_id, retrieval_type):
        requested.append(retrieval_type)
        if retrieval_type == config.RETRIEVAL_TYPE_EPOCH_PHOTOMETRY:
            return _transit_votable()
        return _ccd_votable()

    monkeypatch.setattr(datalink, "fetch_product_bytes", fake_fetch)
    provider = GaiaDr4EsacProvider()

    def key(sampling, **extra):
        return encode_lc_key(config.PROVIDER_ID, {"source_id": str(SOURCE_ID), "sampling": sampling, **extra})

    assert b'name="PHOTCAL"' in provider.fetch_lightcurve(key(config.SAMPLING_CCD))
    bp = VOLightCurve(io.BytesIO(provider.fetch_lightcurve(key(config.SAMPLING_TRANSIT, band="BP"))), strict=True)
    assert bp.calibrations["mag"][0].photcal.photometry_filter.filter_id == "GAIA/GAIA4.Gbp"
    assert requested == ["EPOCH_PHOTOMETRY_CCD", "EPOCH_PHOTOMETRY"]
    with pytest.raises(ValueError, match="unknown band"):
        provider.fetch_lightcurve(key(config.SAMPLING_TRANSIT, band="UV"))
    with pytest.raises(ValueError, match="unknown sampling"):
        provider.fetch_lightcurve(key("fov"))


def test_server_error_is_provider_unavailable(monkeypatch):
    """The data server's HTTP 500 (seen live for EPOCH_PHOTOMETRY) maps to ProviderUnavailableError."""

    class Response:
        status_code = 500
        url = config.DATA_URL
        content = b"<html>HTTP Status 500</html>"

    monkeypatch.setattr(requests, "get", lambda *args, **kwargs: Response())
    with pytest.raises(ProviderUnavailableError, match="HTTP 500"):
        datalink.fetch_product_bytes(SOURCE_ID, "EPOCH_PHOTOMETRY")


def test_coverage_is_the_dr4_observing_period_and_g_band():
    """25 July 2014 to 20 January 2020 (ESA DR4 page), whole days outward; G band as for DR3."""
    from astropy.time import Time

    from lc_discovery.shared.gaia_dr3_coverage import GAIA_DR3_EPOCH_PHOTOMETRY_COVERAGE

    coverage = GaiaDr4EsacProvider.coverage
    ((start, end),) = coverage.temporal
    assert start <= Time("2014-07-25T10:30:00", scale="utc").mjd < start + 1
    assert end - 1 < Time("2020-01-20T22:00:00", scale="utc").mjd <= end
    assert coverage.spectral == GAIA_DR3_EPOCH_PHOTOMETRY_COVERAGE.spectral
    assert "Time coverage: 25 July 2014 to 20 January 2020" in GaiaDr4EsacProvider.description
