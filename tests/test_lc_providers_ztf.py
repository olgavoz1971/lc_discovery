"""Tests for the ZTF DR24 lightcurve provider."""

from __future__ import annotations

import pandas as pd
import pytest

from lc_discovery.discovery_fetch_context import DiscoveryFetchContext
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.ztf import config
from lc_discovery.providers.ztf.fetch_metadata import resolve_lookup_name_for_fetch
from lc_discovery.providers.ztf.oid import parse_ztf_oid
from lc_discovery.providers.ztf.provider import ZtfDr24Provider
from lc_discovery.discovery_fetch_context import SEARCH_MODE_SIMBAD_CONE


@pytest.fixture
def provider():
    """Returns a ZTF DR24 provider instance."""
    return ZtfDr24Provider()


def test_parse_ztf_oid_digits_only():
    """Digit-only strings parse as OIDs; names do not."""
    assert parse_ztf_oid("85900701048") == 85900701048
    assert parse_ztf_oid("AA And") is None


def test_effective_lookup_association_arcsec():
    """Association threshold is min(radius, provider cap)."""
    assert config.effective_lookup_association_arcsec(2.0) == pytest.approx(2.0)
    assert config.effective_lookup_association_arcsec(3600.0) == pytest.approx(5.0)


def test_resolve_lookup_name_within_tau():
    """Lookup metadata applies for Simbad cone rows within tau_eff."""
    ctx = DiscoveryFetchContext(
        search_mode=SEARCH_MODE_SIMBAD_CONE,
        user_target="AA And",
        simbad_main_id="AA And",
        radius_arcsec=30.0,
        distance_arcsec=3.0,
    )
    assert resolve_lookup_name_for_fetch(ctx) == "AA And"


def test_resolve_lookup_name_outside_tau():
    """Distant cone rows do not inherit the lookup label."""
    ctx = DiscoveryFetchContext(
        search_mode=SEARCH_MODE_SIMBAD_CONE,
        user_target="AA And",
        simbad_main_id="AA And",
        radius_arcsec=3600.0,
        distance_arcsec=120.0,
    )
    assert resolve_lookup_name_for_fetch(ctx) is None


def test_search_catalog_maps_oid_row(monkeypatch, provider):
    """OID discovery returns one standardised catalogue row."""
    frame = pd.DataFrame(
        [
            {
                "oid": 123456789012,
                "ra": 316.01,
                "dec": 46.52,
                "filtercode": "zr",
                "nobsrel": 42,
                "meanmag": 14.5,
            }
        ]
    )
    monkeypatch.setattr(
        "lc_discovery.providers.ztf.provider.query_objects_by_oid",
        lambda oid: frame,
    )
    catalog = provider.search_catalog(archive_id="123456789012")
    assert len(catalog) == 1
    assert catalog["object_name"][0] == "ZTF OID 123456789012"
    assert catalog["filter_name"][0] == "ZTF r"
    assert catalog["n_points"][0] == 42


def test_search_catalog_excludes_zero_nobsrel(monkeypatch, provider):
    """Discovery omits OIDs with nobsrel zero before building the catalogue."""
    frame = pd.DataFrame(
        [
            {
                "oid": 1001,
                "ra": 316.01,
                "dec": 46.52,
                "filtercode": "zg",
                "nobsrel": 0,
                "meanmag": 12.0,
            },
            {
                "oid": 1002,
                "ra": 316.01,
                "dec": 46.52,
                "filtercode": "zr",
                "nobsrel": 5,
                "meanmag": 13.0,
            },
        ]
    )
    monkeypatch.setattr(
        "lc_discovery.providers.ztf.provider.query_objects_cone",
        lambda **kwargs: frame,
    )
    catalog = provider.search_catalog(ra_deg=316.01, dec_deg=46.52, radius_arcsec=60.0)
    assert len(catalog) == 1
    assert catalog["n_points"][0] == 5


def test_search_catalog_cone_truncates_and_sorts(monkeypatch, provider):
    """Cone discovery caps OID rows and sorts by distance."""
    rows = []
    for idx, dist_factor in enumerate((0.5, 0.1, 0.2)):
        rows.append(
            {
                "oid": 1000 + idx,
                "ra": 316.01 + dist_factor / 3600.0,
                "dec": 46.52,
                "filtercode": "zg",
                "nobsrel": 10,
                "meanmag": 12.0,
            }
        )
    frame = pd.DataFrame(rows)
    monkeypatch.setattr(
        "lc_discovery.providers.ztf.provider.query_objects_cone",
        lambda **kwargs: frame,
    )
    catalog = provider.search_catalog(ra_deg=316.01, dec_deg=46.52, radius_arcsec=60.0)
    assert len(catalog) == 3
    distances = list(catalog["distance_arcsec"])
    assert distances == sorted(distances)


def test_fetch_lightcurve_builds_mag_native_volc(monkeypatch, provider):
    """Fetch path builds a magnitude-native VOLightCurve with OID labels."""
    oid = 123456789012
    lc_key = encode_lc_key(config.PROVIDER_ID, {"oid": str(oid)})
    meta = pd.DataFrame(
        [
            {
                "oid": oid,
                "ra": 316.01,
                "dec": 46.52,
                "filtercode": "zr",
                "nobsrel": 3,
                "meanmag": 14.0,
            }
        ]
    )
    epochs = pd.DataFrame(
        {
            "oid": [oid, oid],
            "hjd": [2458000.1, 2458001.2],
            "mag": [14.1, 14.2],
            "magerr": [0.05, float("nan")],
            "catflags": [0, 0],
            "chi": [1.1, 1.2],
            "sharp": [0.01, 0.02],
            "field": [596, 596],
            "ccdid": [1, 1],
            "qid": [2, 2],
            "limitmag": [20.5, 20.4],
            "exptime": [30.0, 30.0],
            "airmass": [1.2, 1.3],
        }
    )
    epochs.attrs["irsa_fields"] = {
        "hjd": {"datatype": "double", "ucd": "time.epoch", "unit": "d"},
        "mag": {"datatype": "float", "ucd": "phot.mag;em.opt", "unit": "mag"},
        "magerr": {"datatype": "float", "ucd": "stat.error;phot.mag;em.opt", "unit": "mag"},
        "oid": {"datatype": "long", "ucd": "meta.id"},
        "catflags": {"datatype": "int", "ucd": "meta.code"},
        "chi": {"datatype": "float", "ucd": "stat.parameter"},
        "sharp": {"datatype": "float", "ucd": "stat.parameter"},
        "field": {"datatype": "int", "ucd": "meta.id;obs.field"},
        "ccdid": {"datatype": "unsignedByte", "ucd": "meta.id;instr.det"},
        "qid": {"datatype": "unsignedByte", "ucd": "meta.id"},
        "limitmag": {
            "datatype": "float",
            "ucd": "phot.mag;em.opt;stat.max;instr.sensitivity;obs.exposure",
            "unit": "mag",
        },
        "exptime": {"datatype": "float", "ucd": "time.duration;obs.exposure", "unit": "s"},
        "airmass": {"datatype": "float", "ucd": "obs.airMass"},
    }
    monkeypatch.setattr(
        "lc_discovery.providers.ztf.provider.query_objects_by_oid",
        lambda oid_arg: meta,
    )
    monkeypatch.setattr(
        "lc_discovery.providers.ztf.provider.fetch_photometry_by_oid",
        lambda oid_arg, fetch_quality=config.FETCH_QUALITY_RAW: epochs,
    )
    import io

    from issued import load_issued

    payload = provider.fetch_lightcurve(lc_key)
    volc = load_issued(payload)
    assert len(volc) == 2
    assert "hjd" in volc.colnames
    assert "mag_err" in volc.colnames
    assert "catflag" in volc.colnames
    assert list(volc.table["oid"]) == [oid, oid]
    # One measure group; only mag has a PHOTCAL group (proposal 3.3).
    from volightcurve import VOLightCurve

    curve = VOLightCurve(io.BytesIO(payload), strict=True)
    assert set(curve.calibrations) == {"mag"}
    [measurement] = curve.measurements
    assert measurement.values() == ["mag"]
    assert measurement.columns("time") == ["hjd"]
    assert measurement.columns("flag") == ["catflag"]
    assert sorted(measurement.columns("ancillary")) == ["airmass", "chi", "exptime", "limitmag", "sharp"]
    assert curve.error_link("mag").column == "mag_err"
    assert list(volc.table["exptime"]) == [30.0, 30.0]
    assert list(volc.table["airmass"]) == pytest.approx([1.2, 1.3])
    # The XML writer wraps long DESCRIPTION lines, even inside words: compare without spaces.
    description = "".join(volc.table.meta["description"].split())
    for text in (
        "native ZTF photometric system",
        "holds for a source with g - r = 0",
        config.ZTF_RELEASE_NOTES_URL,
    ):
        assert "".join(text.split()) in description


def test_limitmag_is_issued_without_the_photometric_words():
    """``limitmag`` keeps the server UCD words except ``phot.*``; other columns are untouched."""
    from lc_discovery.providers.ztf.fetch_metadata import _issued_ucd

    server = "phot.mag;em.opt;stat.max;instr.sensitivity;obs.exposure"
    assert _issued_ucd("limitmag", server) == "em.opt;stat.max;instr.sensitivity;obs.exposure"
    assert _issued_ucd("mag", "phot.mag;em.opt") == "phot.mag;em.opt"
    assert _issued_ucd("limitmag", None) is None


def test_issued_through_the_core_keeps_hex_cells_and_empty_errors():
    """Hexadecimal integral cells keep their value; a missing magnitude error stays empty."""
    from lc_discovery.providers.ztf.fetch_metadata import votable_from_epochs

    frame = pd.DataFrame(
        {
            "oid": [123456789012, 123456789012],
            "hjd": [2458000.1, 2458001.2],
            "mag": [14.1, 14.2],
            "magerr": [0.05, float("nan")],
            "catflags": [0, 0],
            "chi": [1.1, 1.2],
            "sharp": [0.01, 0.02],
            "field": [596, 596],
            "ccdid": ["0x10", "0x10"],
            "qid": ["0x1", "0x1"],
            "limitmag": [20.5, 20.4],
            "exptime": [30.0, 30.0],
            "airmass": [1.2, 1.3],
        }
    )
    frame.attrs["irsa_fields"] = {
        "hjd": {"datatype": "double", "ucd": "time.epoch", "unit": "d"},
        "mag": {"datatype": "float", "ucd": "phot.mag;em.opt", "unit": "mag"},
        "magerr": {"datatype": "float", "ucd": "stat.error;phot.mag;em.opt", "unit": "mag"},
        "oid": {"datatype": "long", "ucd": "meta.id"},
        "catflags": {"datatype": "int", "ucd": "meta.code"},
        "chi": {"datatype": "float", "ucd": "stat.parameter"},
        "sharp": {"datatype": "float", "ucd": "stat.parameter"},
        "field": {"datatype": "int", "ucd": "meta.id;obs.field"},
        "ccdid": {"datatype": "unsignedByte", "ucd": "meta.id;instr.det"},
        "qid": {"datatype": "unsignedByte", "ucd": "meta.id"},
        "limitmag": {"datatype": "float", "ucd": "phot.mag;stat.max", "unit": "mag"},
        "exptime": {"datatype": "float", "ucd": "time.duration;obs.exposure", "unit": "s"},
        "airmass": {"datatype": "float", "ucd": "obs.airMass"},
    }
    payload = votable_from_epochs(frame, filtercode="zr", ra_deg=10.0, dec_deg=20.0)
    xml = payload.decode("utf-8")
    assert xml.count("<GROUP ") == 2  # the PHOTCAL group of mag and the measure group
    from issued import load_issued

    volc = load_issued(payload)
    assert list(volc.table["ccdid"]) == [16, 16]
    assert list(volc.table["qid"]) == [1, 1]
    assert bool(volc.table["mag_err"].mask[1])


def test_issued_keeps_a_unit_text_that_is_not_vounits_and_text_columns():
    """An archive unit that is not VOUnits is written as sent; a char column keeps its text."""
    from lc_discovery.providers.ztf.fetch_metadata import votable_from_epochs

    frame = pd.DataFrame(
        {
            "oid": [123456789012],
            "hjd": [2458000.1],
            "mag": [14.1],
            "magerr": [0.05],
            "catflags": [0],
            "chi": [1.1],
            "sharp": [0.01],
            "field": [596],
            "ccdid": [1],
            "qid": [2],
            "limitmag": [20.5],
            "exptime": [30.0],
            "airmass": [1.2],
        }
    )
    fields = {
        "hjd": {"datatype": "double", "ucd": "time.epoch", "unit": "d"},
        "mag": {"datatype": "float", "ucd": "phot.mag;em.opt", "unit": "mag"},
        "magerr": {"datatype": "float", "ucd": "stat.error;phot.mag;em.opt", "unit": "mag"},
        "oid": {"datatype": "long", "ucd": "meta.id"},
        "catflags": {"datatype": "int", "ucd": "meta.code"},
        "chi": {"datatype": "float", "ucd": "stat.parameter", "unit": "foo bar/zap"},
        "sharp": {"datatype": "float", "ucd": "stat.parameter"},
        "field": {"datatype": "int", "ucd": "meta.id;obs.field"},
        "ccdid": {"datatype": "unsignedByte", "ucd": "meta.id;instr.det"},
        "qid": {"datatype": "unsignedByte", "ucd": "meta.id"},
        "limitmag": {"datatype": "float", "ucd": "phot.mag;stat.max", "unit": "mag"},
        "exptime": {"datatype": "float", "ucd": "time.duration;obs.exposure", "unit": "s"},
        "airmass": {"datatype": "float", "ucd": "obs.airMass"},
    }
    frame.attrs["irsa_fields"] = fields
    xml = votable_from_epochs(frame, filtercode="zr", ra_deg=None, dec_deg=None).decode("utf-8")
    assert 'unit="foo bar/zap"' in xml
