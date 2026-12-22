"""Gaia DR2 (GAVO) plugin, offline.

``data/gaia_dr2_gavo_G_raw.xml`` is the accref file of Gaia DR2 1866721434011386240 in G,
http://dc.g-vo.org/getproduct/gaia/q2/1866721434011386240/G, downloaded 2026-12-22
(the accref redirects to http://dc.zah.uni-heidelberg.de/gaia/q2/tsdl/dlget?ID=...&BANDPASS=G).
"""

import io
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table
from volightcurve import VOLightCurve

from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.gaia_dr2_gavo import config
from lc_discovery.providers.gaia_dr2_gavo.fetch_metadata import enrich_votable
from lc_discovery.providers.gaia_dr2_gavo.provider import GaiaDr2GavoProvider

RAW = Path(__file__).parent / "data" / "gaia_dr2_gavo_G_raw.xml"
SOURCE_ID = 1866721434011386240


def enriched() -> bytes:
    """The patched fixture."""
    return enrich_votable(RAW.read_bytes(), source_id=SOURCE_ID)


def test_patch_recalibrates_flux_and_adds_the_measure_group():
    """The flux gets 1 e-/s at 25.6884 mag; phot keeps GAVO's group; one measure group."""
    payload = enriched()
    root = ET.fromstring(payload)
    groups = {g.get("ID"): g for g in root.iter() if g.tag.endswith("GROUP")}
    for group_id in ("phot_def", "phot_def-02"):
        assert (groups[group_id].get("ucd"), groups[group_id].get("utype")) == ("phot", "PhotDM:PhotCal")
    flux = {p.get("name"): p for p in groups["phot_def-02"] if p.tag.endswith("PARAM")}
    assert (flux["zeroPointFlux"].get("value"), flux["zeroPointFlux"].get("unit")) == ("1", "s**-1")
    assert flux["referenceMagnitude"].get("value") == "25.6884"
    phot = {p.get("name"): p.get("value") for p in groups["phot_def"] if p.tag.endswith("PARAM")}
    assert phot["zeroPointFlux"] == "2836.53"  # GAVO's, unchanged

    curve = VOLightCurve(io.BytesIO(payload), strict=True)
    assert curve.table.meta["name"] == "Gaia DR2 1866721434011386240 G"
    assert curve.measurements_from == "measure_groups"
    [measurement] = curve.measurements
    assert sorted(measurement.values()) == ["flux", "phot"]
    assert curve.error_link("flux").column == "flux_error"
    assert not curve.calibration_problems()
    # GAVO's phot is reproduced from flux with the new calibration.
    [photdm] = curve.calibrations["flux"]
    mag = photdm.photcal.zero_point.flux_to_mag(curve.table["flux"].quantity).value
    assert np.allclose(mag, np.asarray(curve.table["phot"]), atol=1e-5)


def test_a_file_of_another_source_is_refused():
    with pytest.raises(ValueError, match="not 123"):
        enrich_votable(RAW.read_bytes(), source_id=123)


def test_id_lookup_uses_the_dr2_name_and_not_a_dr3_id(monkeypatch):
    """A Gaia DR2 id is looked up by ssa_targname; a Gaia DR3 label is not taken for DR2."""
    assert config.parse_dr2_source_id(f"Gaia DR2 {SOURCE_ID}") == SOURCE_ID
    assert config.parse_dr2_source_id(f"Gaia DR3 {SOURCE_ID}") is None
    queries = []

    def fake_tap(_url, adql, **_kwargs):
        queries.append(adql)
        return Table({
            "accref": [f"http://dc.g-vo.org/getproduct/gaia/q2/{SOURCE_ID}/{band}" for band in ("G", "BP")],
            "ssa_bandpass": ["Gaia G", "Gaia BP"],
            "ssa_location": ["(315.018457, 35.301439)"] * 2,
            "ssa_length": [38, 36],
            "ssa_targname": [f"Gaia DR2 {SOURCE_ID}"] * 2,
            "ssa_targclass": ["V*"] * 2,
            "time_min": [56964.1, 56964.1],
            "time_max": [57506.9, 57506.9],
        })

    monkeypatch.setattr("lc_discovery.providers.gaia_dr2_gavo.provider.run_tap_sync_query", fake_tap)
    catalog = GaiaDr2GavoProvider().search_catalog(archive_id=str(SOURCE_ID))
    assert f"ssa_targname = 'Gaia DR2 {SOURCE_ID}'" in queries[0]
    rows = {str(row["filter_name"]): row for row in catalog}
    assert sorted(rows) == ["Gaia BP", "Gaia G"] and int(rows["Gaia G"]["n_points"]) == 38
    payload = decode_lc_key(rows["Gaia G"]["lc_key"])["payload"]
    assert payload["source_id"] == str(SOURCE_ID) and payload["accref"].endswith("/G")
