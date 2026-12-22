"""Tests for the BGDS DR2 plugin (offline).

``data/bgds_dr2_i_raw.xml`` is the accref file of
BGDS-1825-0623-i-276.1811859-7.3869457 as GAVO served it on 2026-12-18.
"""

import io
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from astropy.io.votable import parse_single_table
from astropy.table import Table

from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.bgds_dr2.fetch_metadata import FILLED_NOTE, enrich_votable
from lc_discovery.providers.bgds_dr2.provider import BgdsDr2Provider

RAW = Path(__file__).parent / "data" / "bgds_dr2_i_raw.xml"
GDR3_ID = 4159943900855578240


def enriched() -> bytes:
    """Returns the sample file patched as the plugin patches it."""
    return enrich_votable(
        RAW.read_bytes(),
        obs_id="BGDS-1825-0623-i-276.1811859-7.3869457",
        gdr3_id=GDR3_ID,
        var=0,
    )


def test_bgds_gaia_id_lookup_goes_through_matched_and_keeps_that_star(monkeypatch):
    """gdr3_id is not indexed in the SSA table: the position comes from bgds2.matched."""
    queries: list[str] = []

    def fake_tap(url, adql, dialect=None):
        queries.append(adql)
        if "FROM bgds2.matched" in adql:
            return Table({"ra": [276.1811845], "dec": [-7.3869745]})
        return Table({
            "obs_id": ["BGDS-1825-0623-i-276.1811859-7.3869457"],
            "accref": ["http://dc.g-vo.org/bgds/l2/tsdl/dlget?ID=BGDS-1825-0623-i-276.1811859-7.3869457"],
            "ssa_bandpass": ["SDSS i'"],
            "ssa_location": [np.array([276.1811859, -7.3869457])],
            "ssa_length": [72],
            "field": ["GDS_1825-0623"],
            "gdr3_id": [GDR3_ID],
            "var": [0],
            "med_mag": [13.93],
            "time_min": [55450.017326],
            "time_max": [58737.99469],
        })

    monkeypatch.setattr("lc_discovery.providers.bgds_dr2.provider.run_tap_sync_query", fake_tap)
    catalog = BgdsDr2Provider().search_catalog(archive_id=str(GDR3_ID))

    assert queries[0] == f"SELECT ra, dec FROM bgds2.matched WHERE gdr3_id = {GDR3_ID}"
    assert "CIRCLE(276.1811845, -7.3869745, " in queries[1]
    assert f"gdr3_id = {GDR3_ID}" in queries[1]
    assert catalog["object_name"][0] == f"Gaia DR3 {GDR3_ID}"
    assert catalog["bgds_field"][0] == "GDS_1825-0623"
    assert decode_lc_key(catalog["lc_key"][0])["payload"]["gdr3_id"] == GDR3_ID


def test_bgds_patch_fills_params_names_the_table_and_adds_our_calibration():
    """gdr3_id and var come from the SSA row; i' gets our SVO id and AB zero point."""
    payload = enriched()
    table = parse_single_table(io.BytesIO(payload))
    params = {param.name: param for param in table.params}
    group = next(e for e in ET.fromstring(payload).iter() if e.get("ID") == "phot_def")
    photcal = {e.get("name"): e.get("value") for e in group if e.tag.endswith("PARAM")}
    group_text = "".join(e.text for e in group if e.tag.endswith("DESCRIPTION"))

    assert params["gdr3_id"].value == GDR3_ID
    assert params["var"].value == 0
    assert params["gdr3_id"].description.endswith(FILLED_NOTE)
    assert table.name == "BGDS-1825-0623-i-276.1811859-7.3869457"
    assert "archive: instance_i" in table.description
    assert "'MJD Topocentric UTC'" in table.description
    assert photcal["filterIdentifier"] == "SLOAN/SDSS.iprime_filter"
    assert photcal["zeroPointFlux"] == "3631.0"
    assert photcal["magnitudeSystem"] == "AB"
    assert photcal["referenceMagnitude"] == "0.0"
    assert (group.get("ucd"), group.get("utype")) == ("phot", "PhotDM:PhotCal")
    assert "not by GAVO" in group_text
    assert len(table.array) == 72
    # The measure group we add: time, value and error; stamp_url is not a member.
    from volightcurve import VOLightCurve

    curve = VOLightCurve(io.BytesIO(payload), strict=True)
    assert curve.measurements_from == "measure_groups"
    [measurement] = curve.measurements
    assert measurement.values() == ["phot"]
    assert measurement.columns("time") == ["obs_time"]
    assert curve.error_link("phot").column == "mag_error"
    [photdm] = curve.calibrations["phot"]
    assert photdm.photcal.zp_flux.value == 3631.0
