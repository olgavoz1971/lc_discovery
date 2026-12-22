"""What the recorded light curves declare: time system, filter and zero points.

The products in ``tests/data`` are read by ``volightcurve`` in strict mode, which accepts only what
the VOTable itself says. A change in ``EXPECTED`` is a change of what a plugin issues. Missing or
wrong calibration in general is the subject of ``test_issued_calibration.py``.

Recorded as issued: ``ztf`` (OID 1772316100027697), ``ogle_ocvs`` (OGLE-LMC-RRLYR-13820), ``tess``
(TESS-SPOC, TIC 455790537, sector 17), ``panstarrs1_dr2`` (PS1 165213463504091232). Recorded as the
server sends them and then completed by the plugin: the other ones.
"""

from __future__ import annotations

import io
from pathlib import Path

import pytest
from volightcurve import read_lightcurve

_DATA = Path(__file__).parent / "data"


def _veb_issued() -> bytes:
    """Completes the recorded Gaia DR3 VEB product (G_BP band)."""
    from lc_discovery.providers.gaia_dr3_veb.fetch_metadata import enrich_votable

    return enrich_votable((_DATA / "gaia_dr3_veb_g_raw.xml").read_bytes())


def _ztf_issued() -> bytes:
    """Returns the recorded ZTF product as Discovery issued it."""
    return (_DATA / "ztf_oid_1772316100027697_zi_orig.xml").read_bytes()


def _ogle_issued() -> bytes:
    """Returns the recorded OGLE product (OGLE-LMC-RRLYR-13820) as Discovery issued it."""
    return (_DATA / "ogle_lmc_rrlyr_13820_issued.vot").read_bytes()


def _tess_issued() -> bytes:
    """Returns the recorded TESS-SPOC product (TIC 455790537, sector 17) as Discovery issued it."""
    return (_DATA / "tess_spoc_sector17_orig.vot").read_bytes()


def _gaia_aip_issued() -> bytes:
    """Builds the Gaia@AIP G-band product from the bundled epoch-photometry sample."""
    from astropy.table import Table

    from lc_discovery.providers.gaia_dr3_aip.epoch_photometry import cache_dict_from_tap_table
    from lc_discovery.providers.gaia_dr3_aip.fetch_metadata import votable_from_cached_epoch

    table = Table.read(_DATA / "gaia_aip.vot", format="votable")
    epoch = cache_dict_from_tap_table(table)[10655814178816]
    return votable_from_cached_epoch(epoch, band_code="G")


def _gaia_ari_issued() -> bytes:
    """Enriches the bundled Gaia@ARI time-series download, first table (G band)."""
    from lc_discovery.providers.gaia_dr3_ari.fetch_metadata import enrich_votable as enrich_ari

    return enrich_ari((_DATA / "gaia_ari.vot").read_bytes(), table_id=0)


def _ps1_issued() -> bytes:
    """Returns the recorded Pan-STARRS1 product (PS1 165213463504091232, i) as Discovery issued it."""
    return (_DATA / "panstarrs1_dr2_issued.xml").read_bytes()


def _upjs_issued() -> bytes:
    """Enriches the recorded UPJS time-series product as the TAP service sends it (V band)."""
    from lc_discovery.providers.upjs_ts.fetch_metadata import enrich_votable as enrich_upjs

    return enrich_upjs((_DATA / "upjs_ts_V_raw.xml").read_bytes())


def _personal_issued() -> bytes:
    """Enriches the recorded personal-collections product as the TAP service sends it (V band)."""
    from lc_discovery.providers.personal_ts.fetch_metadata import enrich_votable as enrich_personal

    return enrich_personal((_DATA / "personal_ts_V_raw.xml").read_bytes())


# plugin: (product, (time scale, reference position, time origin),
#          {column: (filter, zero-point magnitude, zero-point flux, its unit, magnitude system)})
EXPECTED = {
    "gaia_dr3_veb": (_veb_issued, ("TCB", "BARYCENTER", 2455197.5), {
        "phot": ("GAIA/GAIA3.Gbp", 25.3385422158, 1.0, "1 / s", "Vega")}),
    "ztf": (_ztf_issued, ("UTC", "HELIOCENTER", 0.0), {
        "mag": ("Palomar/ZTF.i", 0.0, 3631.0, "Jy", "AB")}),
    "tess": (_tess_issued, ("TDB", "BARYCENTER", 2400000.5), {
        "pdcsap_flux": ("TESS/TESS.Red", 20.44, 1.0, "ct / s", "Vega"),
        "sap_flux": ("TESS/TESS.Red", 20.44, 1.0, "ct / s", "Vega")}),
    "ogle_ocvs": (_ogle_issued, ("UTC", "HELIOCENTER", 2400000.5), {
        "phot": ("Generic/Bessell.I", 0.0, 2415.6497711876, "Jy", "Vega")}),
    "gaia_dr3_aip": (_gaia_aip_issued, ("TCB", "BARYCENTER", 2455197.5), {
        "transit_mag": ("GAIA/GAIA3.G", 0.0, 3228.75, "Jy", "Vega")}),
    "gaia_dr3_ari": (_gaia_ari_issued, ("TCB", "barycenter", 2455197.5), {
        "mag": ("GAIADR3.G", 0.0, 3296.2, "Jy", "Vega"),
        "flux": ("GAIADR3.G", 25.6874, 1.0, "1 / s", "Vega")}),
    "panstarrs1_dr2": (_ps1_issued, ("tai", "TOPOCENTER", 2400000.5), {
        "psf_flux": ("PAN-STARRS/PS1.i", 0.0, 3631.0, "Jy", "AB")}),
    "upjs_ts": (_upjs_issued, ("TCB", "BARYCENTER", 2400000.5), {
        "phot": ("Generic/Bessell.V", 0.0, 3630.2172842325, "Jy", "Vega")}),
    "personal_ts": (_personal_issued, ("UTC", "HELIOCENTER", 2400000.5), {
        "phot": ("Generic/Bessell.V", 0.0, 3630.2172842325, "Jy", "Vega")}),
}


@pytest.mark.parametrize("plugin", EXPECTED)
def test_declared_time_system_and_calibration(plugin):
    product, time_system, calibration = EXPECTED[plugin]
    curve = read_lightcurve(io.BytesIO(product()), filename="issued.vot", strict=True)
    system = curve.timesys
    assert (system.timescale, system.refposition, system.timeorigin) == time_system
    assert curve.time_problems() == []
    found = {}
    for name, photdms in curve.calibrations.items():
        [photdm] = photdms  # one calibration per value in these plugins
        cal = photdm.photcal
        assert str(cal.zp_mag.unit) == "mag"
        found[name] = (
            photdm.filter.filter_id, cal.zp_mag.value, cal.zp_flux.value, str(cal.zp_flux.unit), cal.mag_sys
        )
    values = curve.get_mag_colnames() + curve.get_flux_colnames()
    assert {name: found[name] for name in values} == calibration
    assert set(found.values()) == set(calibration.values())
