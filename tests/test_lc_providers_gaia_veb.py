"""Tests for the Gaia DR3 VEB TAP provider."""

from astropy.table import Table

from lc_discovery.providers.gaia_dr3_veb import config
from lc_discovery.providers.gaia_dr3_veb.provider import GaiaDr3VebProvider
from lc_discovery.providers.gaia_dr3_veb.ssa_catalog import map_ssa_table_to_catalog
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.tap.dialect import TapQueryDialect
from catalogue_numbers import AA_AND


def _sample_ssa_table() -> Table:
    """Builds a TAP SSA table matching the UPJS VEB service shape."""
    return Table(
        {
            "accref": [
                "https://skvo.science.upjs.sk/gaiadr3_rp.vot",
                "https://skvo.science.upjs.sk/gaiadr3_g.vot",
                "https://skvo.science.upjs.sk/gaiadr3_bp.vot",
            ],
            "ssa_bandpass": ["Gaia RP", "Gaia G", "Gaia BP"],
            "ssa_dstitle": [
                "Gaia DR3 RP lightcurve",
                "Gaia DR3 G lightcurve",
                "Gaia DR3 BP lightcurve",
            ],
            "ssa_targname": [
                f"Gaia DR3 {AA_AND.source_id}",
            ]
            * 3,
            "ssa_targclass": ["EB*"] * 3,
            "ssa_location": [
                f"({AA_AND.ra_deg}, {AA_AND.dec_deg})",
            ]
            * 3,
            "ssa_length": [62, 64, 62],
            "ssa_creator": ["GAIA Collaboration"] * 3,
            "ssa_collection": ["Gaia DR3"] * 3,
            "t_min": [56889.6511, 56889.650676, 56889.651],
            "t_max": [57887.5337, 57887.709377, 57887.5336],
            # neutral test values, one per band, the same in every row (one source)
            "phot_g_mean_mag": [10.0] * 3,
            "phot_bp_mean_mag": [11.0] * 3,
            "phot_rp_mean_mag": [9.0] * 3,
        }
    )


def test_map_ssa_table_to_catalog_builds_lc_keys(monkeypatch):
    """SSA rows map to three standard catalogue products with accref lc_key payloads."""
    catalog = map_ssa_table_to_catalog(
        _sample_ssa_table(),
        provider_id=config.PROVIDER_ID,
    )
    assert len(catalog) == 3
    assert set(catalog["filter_name"]) == {"Gaia RP", "Gaia G", "Gaia BP"}
    mags = dict(zip(catalog["filter_name"], catalog["mag"]))
    assert mags == {"Gaia G": 10.0, "Gaia BP": 11.0, "Gaia RP": 9.0}  # each band its own

    lc_key = catalog["lc_key"][0]
    payload = decode_lc_key(lc_key)["payload"]
    assert payload["accref"].startswith("https://skvo.science.upjs.sk/")
    assert payload["filter_name"] in {"Gaia RP", "Gaia G", "Gaia BP"}


def test_veb_adql_source_id_query():
    """Direct source_id ADQL 2.1 uses standard SELECT/WHERE predicates."""
    adql = config.adql_catalog_by_source_id(
        AA_AND.source_id,
        time_start_mjd=56889.0,
        time_end_mjd=60000.0,
    )
    assert (
        "FROM gaiadr3_eb.ts_ssa AS s LEFT OUTER JOIN gaiadr3_eb.gaia_source_lite_eb AS g "
        "ON g.source_id = s.source_id"
    ) in adql
    assert "g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag" in adql
    assert f"s.source_id = {AA_AND.source_id}" in adql
    assert "s.t_max > 56889.0" in adql
    assert "s.t_min < 60000.0" in adql
    assert "accref" in adql
    assert adql.startswith("SELECT ")


def test_veb_adql_cone_query():
    """Cone ADQL 2.1 puts the sky point inside the search circle."""
    adql = config.adql_catalog_cone(
        ra_deg=AA_AND.ra_deg,
        dec_deg=AA_AND.dec_deg,
        radius_arcsec=10.0,
    )
    assert "1 = CONTAINS(s.ssa_location, CIRCLE(" in adql
    assert "'ICRS'" not in adql
    assert f"CIRCLE({AA_AND.ra_deg}, {AA_AND.dec_deg}," in adql


def test_veb_search_catalog_by_source_id(monkeypatch):
    """search_catalog casts Gaia DR3 strings to source_id and maps TAP rows."""
    provider = GaiaDr3VebProvider()
    captured: dict[str, str] = {}

    def _fake_tap(_url, adql, *, dialect):
        captured["dialect"] = dialect
        return _sample_ssa_table()

    monkeypatch.setattr(
        "lc_discovery.providers.gaia_dr3_veb.provider.run_tap_sync_query",
        _fake_tap,
    )

    table = provider.search_catalog(object_name=str(AA_AND.source_id))
    assert len(table) == 3
    assert captured["dialect"] == TapQueryDialect.ADQL_2_1

    prefixed = provider.search_catalog(object_name=f"Gaia DR3 {AA_AND.source_id}")
    assert len(prefixed) == 3


def test_veb_fetch_lightcurve_from_accref(monkeypatch):
    """fetch_lightcurve downloads accref bytes through the provider-specific resolver."""
    provider = GaiaDr3VebProvider()
    catalog = map_ssa_table_to_catalog(
        _sample_ssa_table(),
        provider_id=config.PROVIDER_ID,
    )
    lc_key = catalog["lc_key"][0]

    def _fake_fetch(accref, **kwargs):
        assert accref.startswith("https://")
        return b"<VOTABLE/>"

    monkeypatch.setattr(
        "lc_discovery.providers.gaia_dr3_veb.provider.fetch_votable_bytes",
        _fake_fetch,
    )
    monkeypatch.setattr(
        "lc_discovery.providers.gaia_dr3_veb.provider.enrich_votable",
        lambda payload: payload,
    )
    payload = provider.fetch_lightcurve(lc_key)
    assert payload == b"<VOTABLE/>"


def test_veb_patch_writes_the_proposed_annotation():
    """The recorded BP file: 1 e-/s at referenceMagnitude, PHOTCAL ucd/utype, one measure group."""
    import io
    from pathlib import Path

    from volightcurve import VOLightCurve

    from lc_discovery.providers.gaia_dr3_veb.fetch_metadata import enrich_votable

    raw = (Path(__file__).parent / "data" / "gaia_dr3_veb_g_raw.xml").read_bytes()
    payload = enrich_votable(raw)
    text = payload.decode()
    assert 'name="referenceMagnitude"' in text and "zeroPointReferenceMagnitude" not in text
    assert 'name="photcal" ucd="phot" utype="PhotDM:PhotCal"' in text
    curve = VOLightCurve(io.BytesIO(payload), strict=True)
    [measurement] = curve.measurements
    assert measurement.values() == ["phot"] and measurement.columns("time") == ["obs_time"]
    assert curve.error_link("phot").column == "flux_error"
    assert not curve.calibration_problems()


def test_veb_file_served_annotated_keeps_its_groups():
    """The annotated BP file of the current service: both photcal groups and the measure group as served."""
    import io
    from pathlib import Path

    from volightcurve import VOLightCurve

    from lc_discovery.providers.gaia_dr3_veb.fetch_metadata import enrich_votable

    raw = (Path(__file__).parent / "data" / "gaia_dr3_veb_bp_annotated.xml").read_bytes()
    payload = enrich_votable(raw)
    curve = VOLightCurve(io.BytesIO(payload), strict=True)
    types = [p.photcal.zero_point.type_word for p in curve.calibrations["phot"]]
    assert types == ["Pogson", "LinearFlux"]
    assert [w.kind for w in curve.ways_to_jy("phot")] == ["linear"]
    [measurement] = curve.measurements
    assert measurement.values() == ["phot"] and curve.error_link("phot").column == "flux_error"
    assert not curve.calibration_problems()
    assert (
        'Changed by lc_discovery: facility_name Gaia added; instrument_name Gaia added; '
        'epoch gets ref="ts", the TIMESYS of the time column.</DESCRIPTION>'
    ) in payload.decode()
