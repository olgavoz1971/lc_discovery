"""Tests for the issued SuperWASP VOTable (offline)."""

from __future__ import annotations

import io
import logging

import numpy as np
import pytest
from astropy.io.votable import parse
from volightcurve import VOLightCurve

from lc_discovery.lc_key import encode_lc_key
from lc_discovery.providers.superwasp_dr1.provider import SuperWaspDr1Provider
from test_superwasp_lightcurve import (  # noqa: F401  (archive is a fixture)
    NAME,
    ROW_2004,
    ROW_2006,
    ROW_2008,
    archive,
    wasp_file,
)

# Second 2004 row: a negative flux, which has no magnitude.
ROW_NEGATIVE = (10632800, -0.1462892, 0.2044083, -0.1414542, -0.2044099, "103200405280511420", 5, 6, 32)


def fetch(series):
    key = encode_lc_key("superwasp_dr1", {"object": NAME, "series": series})
    return SuperWaspDr1Provider().fetch_lightcurve(key)


def values(table, name):
    return np.ma.filled(np.ma.asarray(table[name], dtype=float), np.nan)


@pytest.fixture
def faint(archive):  # noqa: F811
    archive["content"] = wasp_file(ROW_2004, ROW_NEGATIVE, ROW_2006, ROW_2008)
    return archive


def test_suspicious_values_are_issued_unchanged(faint):
    table = VOLightCurve(io.BytesIO(fetch("unfiltered"))).table
    assert values(table, "flux") == pytest.approx([1.2447932, -0.1414542])
    assert values(table, "flux_err") == pytest.approx([-0.2406343, -0.2044099])
    assert values(table, "flux2") == pytest.approx([-0.8503171, -0.1462892])
    assert values(table, "flux2_err") == pytest.approx([0.2406343, 0.2044083])
    assert list(table["flag"]) == [0, 32]
    assert [str(x) for x in table["exposure_id"]] == [ROW_2004[5], ROW_NEGATIVE[5]]


def test_magnitude_agrees_with_the_archive_csv(faint):
    table = VOLightCurve(io.BytesIO(fetch("unfiltered"))).table
    # The archive's CSV: 2453128.564838,105,14.7623,-0.2099
    assert table["hjd"][0] == pytest.approx(10632700 / 86400 + 2453005.5, abs=1e-8)
    assert values(table, "mag")[0] == pytest.approx(14.7623, abs=6e-5)
    assert values(table, "mag_err")[0] == pytest.approx(0.2099, abs=6e-5)
    assert np.isnan(values(table, "mag")[1]) and np.isnan(values(table, "mag_err")[1])


def test_calibration_with_and_without_filter(faint):
    filtered = VOLightCurve(io.BytesIO(fetch("filtered")))
    unfiltered = VOLightCurve(io.BytesIO(fetch("unfiltered")))
    for lightcurve in (filtered, unfiltered):
        assert set(lightcurve.calibrations) == {"flux", "mag", "flux2"}
        for name in ("flux", "flux2"):
            [photdm] = lightcurve.calibrations[name]
            photcal = photdm.photcal
            assert (photcal.zp_flux.value, photcal.zp_mag.value) == (1.0, 15.0)
            assert photcal.mag_sys == "Vega"
        assert (lightcurve.timesys.refposition, lightcurve.timesys.timescale) == ("HELIOCENTER", "UTC")
    [mag] = filtered.calibrations["mag"]
    assert mag.filter.filter_id == "WASP/SuperWASP.SW"
    assert mag.photcal.zp_flux.value == pytest.approx(3544.07, abs=0.01)
    assert str(mag.photcal.zp_flux.unit) == "Jy"
    assert b"WASP/SuperWASP.SW" not in fetch("unfiltered")
    assert b'unit="Jy"' not in fetch("unfiltered")


def test_each_value_column_has_its_photcal_group_and_measure_group(faint):
    """Photcal groups list one value each; flux and mag are one measurement, flux2 another."""
    for series in ("filtered", "unfiltered"):
        resource = parse(io.BytesIO(fetch(series))).resources[0]
        refs = lambda group: frozenset(  # noqa: E731
            entry.ref for entry in group.entries if hasattr(entry, "ref") and not hasattr(entry, "value"))
        groups = {refs(group): group for group in resource.groups if group.name == "PHOTCAL"}
        assert set(groups) == {frozenset({"flux"}), frozenset({"flux2"}), frozenset({"mag"})}
        measures = {refs(group) for group in resource.groups if group.name == "measure"}
        shared = {"hjd", "flag", "camera"}
        assert measures == {
            frozenset(shared | {"flux", "flux_err", "mag", "mag_err"}),
            frozenset(shared | {"flux2", "flux2_err"}),
        }
        texts = [" ".join(str(group.description).split()) for group in groups.values()]
        assert len(set(texts)) == 3
        flux2 = next(text for text in texts if "(flux2)" in text)
        assert "In both the flux cases the units are given as micro Vegas" in flux2
        assert "-0.24 and +0.32 mag" in flux2


@pytest.mark.parametrize("series", ["filtered", "unfiltered"])
def test_flux_converts_to_the_issued_magnitudes(faint, series):
    curve = VOLightCurve(io.BytesIO(fetch(series)), strict=True)
    converted, issued = (
        np.ma.filled(np.ma.asarray(curve.table[name], dtype=float), np.nan)
        for name in (curve.add_mag_column_from_flux("flux"), "mag")
    )
    np.testing.assert_allclose(converted, issued, atol=1e-6)


def test_document_warns_about_the_data(faint):
    document = parse(io.BytesIO(fetch("unfiltered")))
    table = document.get_first_table()
    infos = {info.name: str(info.value) for info in document.resources[0].infos}
    for text in (infos["data_warnings"], str(table.description)):
        text = " ".join(text.split())
        assert "flag = 0" in text
        assert "flux_err is negative" in text
        assert "negative flux2 but a positive flux" in text
    assert "Butters et al. 2010" in infos["acknowledgement"]
    params = {param.name: param.value for param in table.params}
    assert params["ra"] == pytest.approx(278.708252)


def test_reader_guesses_nothing(faint, caplog):
    with caplog.at_level(logging.WARNING):
        VOLightCurve(io.BytesIO(fetch("filtered")))
    assert "assigned from column names" not in caplog.text


@pytest.mark.parametrize("payload", [{"object": NAME}, {"series": "filtered"}, {"object": NAME, "series": "V"}])
def test_incomplete_key_is_an_error(payload):
    with pytest.raises(ValueError, match="incomplete light curve key"):
        SuperWaspDr1Provider().fetch_lightcurve(encode_lc_key("superwasp_dr1", payload))
