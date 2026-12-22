"""Tests for the Kepler and K2 archive lightcurve provider (no network)."""

from __future__ import annotations

import io
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.table import Table
from volightcurve import VOLightCurve

from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.kepler_k2 import config
from lc_discovery.providers.kepler_k2.catalog import map_search_table_to_catalog
from lc_discovery.providers.kepler_k2.columns import is_electron_rate_unit
from lc_discovery.providers.kepler_k2.fetch_metadata import votable_from_lightcurve
from lc_discovery.providers.kepler_k2.ids import (
    parse_archive_id,
    parse_mast_target_name,
    pick_archive_id_from_simbad,
)
from lc_discovery.providers.kepler_k2.provider import KeplerK2Provider
from lc_discovery.registry import list_missions
from lc_discovery.simbad import SimbadResolveResult
from tests.issued import load_issued


class _Col:
    """Numeric column with an optional unit, as Lightkurve exposes them."""

    def __init__(self, values, unit=None):
        self.value = np.asarray(values)
        self.unit = unit


class _FakeLC:
    """Minimal Lightkurve-like object for fetch tests."""

    def __init__(self, colnames, data, *, meta=None, units=None, time_format="bkjd"):
        self.colnames = list(colnames)
        self._data = data
        self._units = units or {}
        self.meta = meta or {}
        self.ra = 10.0
        self.dec = -5.0
        self.time = SimpleNamespace(
            value=np.asarray(data["time"], dtype=float), format=time_format, scale="tdb"
        )

    def __getitem__(self, name):
        return _Col(self._data[name], unit=self._units.get(name))


def _kepler_lc():
    """Returns a fake Kepler product with PDCSAP and SAP flux in e-/s."""
    return _FakeLC(
        ["time", "pdcsap_flux", "pdcsap_flux_err", "sap_flux", "sap_flux_err", "sap_bkg"],
        {
            "time": np.array([100.0, 100.1, 100.2]),
            "pdcsap_flux": np.array([1.7e5, 1.6e5, 1.8e5]),
            "pdcsap_flux_err": np.array([10.0, 10.0, 10.0]),
            "sap_flux": np.array([1.5e5, 1.4e5, 1.6e5]),
            "sap_flux_err": np.array([10.0, 10.0, 10.0]),
            "sap_bkg": np.array([50.0, 51.0, 52.0]),
        },
        meta={"KEPMAG": 12.0, "FLUX_ORIGIN": "pdcsap_flux"},
        units={
            name: "electron / s"
            for name in ("pdcsap_flux", "pdcsap_flux_err", "sap_flux", "sap_flux_err", "sap_bkg")
        },
    )


def _issue(lc, *, mission="Kepler", author="Kepler"):
    """Issues a fake product as a VOTable and parses it."""
    payload = votable_from_lightcurve(
        lc,
        mission=mission,
        number=3228863 if mission == "Kepler" else 210437941,
        segment=4,
        author=author,
        exptime=1800.0,
        product_filename="f_llc.fits",
    )
    return payload, load_issued(payload)


def test_prefix_is_required_and_bare_integers_are_not_accepted():
    """Only KIC and EPIC strings parse; a bare number is ambiguous with the TIC."""
    assert parse_archive_id("KIC 11904151") == ("Kepler", 11904151)
    assert parse_archive_id("kic:11904151") == ("Kepler", 11904151)
    assert parse_archive_id("EPIC 210437941") == ("K2", 210437941)
    assert parse_archive_id("11904151") is None
    assert parse_archive_id("TIC 11904151") is None
    assert parse_archive_id("Kepler-10") is None


def test_number_outside_the_lightkurve_range_raises():
    """A prefixed number outside the Lightkurve range is an explicit error."""
    with pytest.raises(ValueError, match="valid range"):
        parse_archive_id("KIC 20000000")
    with pytest.raises(ValueError, match="valid range"):
        parse_archive_id("EPIC 123")
    assert parse_archive_id("KIC 13161029") == ("Kepler", 13161029)
    assert parse_archive_id("EPIC 200000001") == ("K2", 200000001)


def test_mast_target_names():
    """MAST target names map to a mission; Gaia names do not."""
    assert parse_mast_target_name("kplr011904151") == ("Kepler", 11904151)
    assert parse_mast_target_name("ktwo210437941") == ("K2", 210437941)
    assert parse_mast_target_name("Gaia DR3 2132155051458917632") is None


def test_simbad_alias_pick_skips_out_of_range():
    """The first valid KIC or EPIC alias is taken; a bad one is skipped."""
    result = SimbadResolveResult(
        query_name="x", main_id="x", ra_deg=1.0, dec_deg=2.0, identifiers=["V* X", "KIC 99999999999", "KIC 3228863"]
    )
    match = pick_archive_id_from_simbad(result)
    assert match is not None and match.archive_id == "KIC 3228863"
    assert match.match_kind == "kic"


def test_provider_resolves_kic_and_epic_names():
    """The Target field text KIC or EPIC resolves without Simbad."""
    provider = KeplerK2Provider()
    assert provider.resolve_target_name("EPIC 210437941").archive_id == "EPIC 210437941"
    assert provider.resolve_target_name("Kepler-10") is None


def test_electron_rate_units():
    """Electron and count rates are the family that receives the mission zero point."""
    assert is_electron_rate_unit("electron / s")
    assert is_electron_rate_unit("e-/s")
    assert is_electron_rate_unit("ct/s")
    assert not is_electron_rate_unit(None)
    assert not is_electron_rate_unit("ppm")


def _search_table(rows):
    """Builds a Lightkurve-like search table from dict rows."""
    return Table(rows=rows)


def _row(**extra):
    """Returns one MAST-like search row."""
    base = {
        "project": "Kepler",
        "mission": "Kepler Quarter 04",
        "author": "Kepler",
        "exptime": 1800.0,
        "target_name": "kplr003228863",
        "distance": 0.0,
        "t_min": 54953.0,
        "t_max": 56423.0,
        "s_ra": 289.77,
        "s_dec": 38.36,
        "productFilename": "kplr003228863-2010078095331_llc.fits",
    }
    base.update(extra)
    return base


def test_catalogue_rows_and_lc_key():
    """A Kepler row gets its quarter from the mission label and a self-describing key."""
    catalog = map_search_table_to_catalog(_search_table([_row()]), provider_id="kepler_k2")
    assert len(catalog) == 1
    row = catalog[0]
    assert row["object_name"] == "KIC 3228863"
    assert row["filter_identifier"] == "Kepler/Kepler.K"
    assert row[config.FIELD_SEGMENT] == "Q4"
    assert row[config.FIELD_EXP] == "1800s"
    payload = decode_lc_key(row["lc_key"])["payload"]
    assert payload == {
        "mission": "Kepler",
        "id": 3228863,
        "segment": 4,
        "author": "Kepler",
        "exptime": 1800.0,
        "product_filename": "kplr003228863-2010078095331_llc.fits",
    }


def test_k2_row_uses_sequence_number():
    """A K2 row reads the campaign from sequence_number."""
    row = _row(
        project="K2",
        mission="K2 Campaign 04",
        target_name="ktwo210437941",
        sequence_number=4,
        productFilename="ktwo210437941-c04_llc.fits",
        author="K2",
    )
    catalog = map_search_table_to_catalog(_search_table([row]), provider_id="kepler_k2")
    assert catalog[0]["object_name"] == "EPIC 210437941"
    assert catalog[0][config.FIELD_SEGMENT] == "C4"


def test_short_cadence_files_of_a_quarter_are_told_apart_by_part():
    """Three monthly files of one quarter are three rows numbered 1, 2, 3."""
    rows = [
        _row(exptime=60.0, productFilename=f"kplr003228863-20100{n}_slc.fits") for n in (1, 2, 3)
    ]
    catalog = map_search_table_to_catalog(_search_table(rows), provider_id="kepler_k2")
    assert len(catalog) == 3
    assert list(catalog[config.FIELD_PART]) == ["1", "2", "3"]
    keys = {row["lc_key"] for row in catalog}
    assert len(keys) == 3


def test_background_products_named_by_gaia_are_omitted():
    """A product whose target is not a KIC or EPIC is left out."""
    row = _row(target_name="Gaia DR3 2132155051458917632", author="KBONUS-BKG")
    catalog = map_search_table_to_catalog(_search_table([row]), provider_id="kepler_k2")
    assert len(catalog) == 0


def test_kepler_physical_flux_gets_the_approximate_zero_point():
    """PDCSAP and SAP in e-/s carry 1 count/s and the Kepler zero point 25.1."""
    payload, issued = _issue(_kepler_lc())
    text = payload.decode()
    assert 'name="referenceMagnitude"' in text and 'value="25.1"' in text
    assert 'unit="count/s"' in text
    flat = " ".join(text.split())
    assert "approximate" in flat and "arXiv:1504.05199" in flat
    assert issued.photdms["pdcsap_flux"].photcal.zp_mag.value == pytest.approx(25.1)
    assert issued.photdms["pdcsap_flux"].filter.filter_id == "Kepler/Kepler.K"
    assert issued.meta["kepmag"] == pytest.approx(12.0)
    assert issued.meta["kic"] == 3228863
    assert issued.meta["quarter"] == 4
    # One measurement per flux; the background is ancillary in both (as for TESS);
    # errors and background are in no PHOTCAL group.
    curve = VOLightCurve(io.BytesIO(payload), strict=True)
    assert set(curve.calibrations) == {"pdcsap_flux", "sap_flux"}
    by_value = {m.values()[0]: m for m in curve.measurements}
    assert sorted(by_value) == ["pdcsap_flux", "sap_flux"]
    for flux, measurement in by_value.items():
        assert curve.error_link(flux).column == f"{flux}_err"
        assert measurement.columns("ancillary") == ["sap_bkg"]


def test_k2_flux_gets_the_k2_zero_point():
    """The same product shape from K2 carries 25.3."""
    _payload, issued = _issue(_kepler_lc(), mission="K2", author="K2")
    assert issued.photdms["pdcsap_flux"].photcal.zp_mag.value == pytest.approx(25.3)
    assert issued.meta["epic"] == 210437941
    assert issued.meta["campaign"] == 4


def test_time_is_issued_as_mjd_with_declared_origin():
    """BKJD is BJD - 2454833; the issued MJD adds the offset and removes the JD to MJD shift."""
    _payload, issued = _issue(_kepler_lc())
    assert float(issued["time"][0]) == pytest.approx(100.0 + 2454833.0 - 2400000.5)


def test_other_time_format_is_an_explicit_error():
    """A product that is not BKJD is refused."""
    lc = _kepler_lc()
    lc.time.format = "btjd"
    with pytest.raises(ValueError, match="expected BKJD"):
        _issue(lc)


def test_normalised_k2sff_flux_is_anchored_at_kepmag():
    """A unitless K2SFF flux is written dimensionless and anchored at KEPMAG with a warning."""
    lc = _FakeLC(
        ["time", "flux", "flux_err", "fraw", "fcor"],
        {
            "time": np.array([100.0, 100.1, 100.2]),
            "flux": np.array([1.0, 0.9, 1.1]),
            "flux_err": np.array([np.nan, np.nan, np.nan]),
            "fraw": np.array([1.0, 1.0, 1.0]),
            "fcor": np.array([1.0, 0.9, 1.1]),
        },
        meta={"KEPMAG": 12.585, "FLUX_ORIGIN": "fcor"},
    )
    payload, issued = _issue(lc, mission="K2", author="K2SFF")
    text = payload.decode()
    assert 'ucd="phot.flux;arith.ratio"' in text
    flat = " ".join(text.split())
    assert "relative, dimensionless flux" in flat
    assert "magnitude 12.585" in flat
    assert "assumption" in flat
    assert issued.photdms["fcor"].photcal.zp_mag.value == pytest.approx(12.585)
    assert issued.photdms["fcor"].photcal.zp_flux.value == pytest.approx(1.0)


def test_unknown_author_in_electron_rate_gets_the_mission_zero_point():
    """EVEREST-like flux in e-/s (not in the registry) gets the K2 zero point from its unit."""
    lc = _FakeLC(
        ["time", "flux", "flux_err", "fraw"],
        {
            "time": np.array([100.0, 100.1]),
            "flux": np.array([1.2e5, 1.1e5]),
            "flux_err": np.array([10.0, 10.0]),
            "fraw": np.array([1.2e5, 1.1e5]),
        },
        meta={"KEPMAG": 12.585, "FLUX_ORIGIN": "flux"},
        units={"flux": "electron / s", "flux_err": "electron / s", "fraw": "electron / s"},
    )
    _payload, issued = _issue(lc, mission="K2", author="EVEREST")
    assert issued.photdms["flux"].photcal.zp_mag.value == pytest.approx(25.3)
    assert "fraw" in issued.colnames


def test_unknown_author_without_electron_unit_has_passband_only():
    """A flux of unknown scale keeps the passband and no zero point."""
    lc = _FakeLC(
        ["time", "flux"],
        {"time": np.array([100.0, 100.1]), "flux": np.array([1.0, 1.1])},
        meta={"FLUX_ORIGIN": "flux"},
    )
    payload, issued = _issue(lc, mission="K2", author="NEWPIPE")
    assert issued.photdms["flux"].filter.filter_id == "Kepler/Kepler.K"
    assert issued.photdms["flux"].photcal.zp_mag is None
    assert "approximate" not in " ".join(payload.decode().split())


def test_known_author_without_flux_columns_is_an_error():
    """A reviewed author whose product has no registered flux column fails."""
    lc = _FakeLC(["time", "other"], {"time": np.array([1.0]), "other": np.array([2.0])})
    with pytest.raises(ValueError, match="no registered flux columns"):
        _issue(lc)


def test_fetch_rejects_a_key_of_another_mission():
    """A foreign lc_key is refused before any network call."""
    with pytest.raises(ValueError):
        KeplerK2Provider().fetch_lightcurve("not a key")


def test_mast_calls_have_a_wall_clock_limit():
    """The plugin's own wrapper ends a hung MAST call with ArchiveUnreachableError."""
    import threading

    from lc_discovery.providers.kepler_k2.mast_timeout import (
        ArchiveUnreachableError,
        call_with_timeout,
    )

    release = threading.Event()
    with pytest.raises(ArchiveUnreachableError, match="did not answer"):
        call_with_timeout(release.wait, timeout_sec=0.2)
    release.set()


def test_coverage_is_two_time_intervals_and_a_moc():
    """Kepler and K2 are separate intervals; the footprint is one MOC string."""
    descriptor = {m.mission_id: m for m in list_missions()}["kepler_k2"]
    coverage = descriptor.coverage
    assert coverage.temporal == ((54953.0, 56424.0), (56728.0, 58388.0))
    assert coverage.waveband == ("Optical",)
    assert coverage.spatial and coverage.spectral is None


def test_footprint_holds_known_targets_and_not_other_fields():
    """The declared MOC contains Kepler and K2 targets and not M31 or Polaris."""
    mocpy = pytest.importorskip("mocpy")
    import astropy.units as u

    moc = mocpy.MOC.from_string(
        {m.mission_id: m for m in list_missions()}["kepler_k2"].coverage.spatial
    )
    inside = {"KIC 3228863": (289.77477, 38.36681), "EPIC 210437941": (58.016865, 14.287523)}
    for name, (ra, dec) in inside.items():
        assert moc.contains_lonlat(ra * u.deg, dec * u.deg)[0], name
    for name, (ra, dec) in {"M31": (10.68, 41.27), "Polaris": (37.95, 89.26)}.items():
        assert not moc.contains_lonlat(ra * u.deg, dec * u.deg)[0], name
    assert 0.0 < moc.sky_fraction < 0.1
