"""Tests for the SuperWASP download (offline), on files shaped like the archive's."""

from __future__ import annotations

import io

import numpy as np
import pytest
import requests
from astropy.io import fits

from lc_discovery.errors import ProviderResponseFormatError, ProviderUnavailableError
from lc_discovery.providers.superwasp_dr1 import client, config
from lc_discovery.providers.superwasp_dr1.lightcurve import fetch_series

NAME = "1SWASP J183449.98+354346.6"
# TMID, FLUX2, FLUX2_ERR, TAMFLUX2, TAMFLUX2_ERR, IMAGEID, CCDX, CCDY, FLAG.
# The fluxes of the first row are real: the archive gives a negative error there.
ROW_2004 = (10632700, -0.8503171, 0.2406343, 1.2447932, -0.2406343, "105200405030131010", 100, 200, 0)
ROW_2006 = (76129081, 186.2, 1.4, 184.8, 1.4, "145200605310259290", 100, 200, 32)
ROW_2008 = (145000000, 187.2, 1.3, 185.8, 1.2, "142200808050137000", 101, 201, 32)
ROW_2005 = (45000000, 1.0, 0.1, 1.0, 0.1, "102200506050101010", 1, 2, 32)


def wasp_file(*rows, name=NAME, npts=None, jd_ref=2453005.5, unit="micro Vega"):
    """Builds a file with the layout of the archive."""
    formats = {"TMID": "1J", "IMAGEID": "18A", "CCDX": "1I", "CCDY": "1I", "FLAG": "1I"}
    names = ("TMID", "FLUX2", "FLUX2_ERR", "TAMFLUX2", "TAMFLUX2_ERR", "IMAGEID", "CCDX", "CCDY", "FLAG")
    columns = [
        fits.Column(name=key, format=formats.get(key, "1E"), array=np.array(values),
                    unit=unit if "FLUX" in key else None)
        for key, values in zip(names, zip(*rows, strict=True), strict=True)
    ]
    primary = fits.PrimaryHDU()
    primary.header["OBJNAME"] = name
    primary.header["NPTS"] = len(rows) if npts is None else npts
    primary.header["JD_REF"] = jd_ref
    primary.header["RA_OBJ"], primary.header["DEC_OBJ"] = "278.708252", "35.729612"
    buffer = io.BytesIO()
    fits.HDUList([primary, fits.BinTableHDU.from_columns(columns, name="PHOTOMETRY")]).writeto(buffer)
    return buffer.getvalue()


@pytest.fixture
def archive(monkeypatch):
    """Answers the download with ``state['content']``; records the call."""
    state = {"content": wasp_file(ROW_2004, ROW_2006, ROW_2008), "status": 200}

    def fake_get(url, params=None, timeout=None):
        state.update(url=url, params=params)
        response = requests.Response()
        response.status_code, response.url, response._content = state["status"], url, state["content"]
        return response

    monkeypatch.setattr(client.requests, "get", fake_get)
    return state


def test_file_is_split_into_two_series(archive):
    unfiltered = fetch_series(NAME, config.UNFILTERED)
    filtered = fetch_series(NAME, config.FILTERED)
    assert archive["url"].endswith("/download") and archive["params"] == {"object": NAME}
    assert list(unfiltered["year"]) == [2004]
    assert list(filtered["year"]) == [2006, 2008]
    assert list(filtered["camera"]) == ["145", "142"]


def test_archive_values_are_not_changed(archive):
    row = fetch_series(NAME, config.UNFILTERED)[0]
    for name, value in zip(
        ("TMID", "FLUX2", "FLUX2_ERR", "TAMFLUX2", "TAMFLUX2_ERR", "IMAGEID", "CCDX", "CCDY", "FLAG"),
        ROW_2004, strict=True,
    ):
        assert row[name] == (value if isinstance(value, (int, str)) else np.float32(value))


def test_series_without_points_is_explained(archive):
    archive["content"] = wasp_file(ROW_2006, ROW_2008)
    with pytest.raises(ValueError, match=r"no points in the series 'WASP unfiltered \(2004\)'.*All its 2"):
        fetch_series(NAME, config.UNFILTERED)


@pytest.mark.parametrize("series", [config.UNFILTERED, config.FILTERED])
def test_points_from_2005_stop_the_download(archive, series):
    archive["content"] = wasp_file(ROW_2004, ROW_2005, ROW_2006)
    with pytest.raises(ValueError, match="1 points taken before 2004 or in 2005"):
        fetch_series(NAME, series)


@pytest.mark.parametrize("content, reason", [
    (b"<html>Maintenance</html>", "OSError"),
    (wasp_file(ROW_2006, name="1SWASP J000000.00+000000.0"), "it holds"),
    (wasp_file(ROW_2006, npts=2), "1 rows, 2 declared"),
    (wasp_file(ROW_2006, jd_ref=2400000.5), "JD_REF"),
    (wasp_file(ROW_2006, unit="Jy"), "the unit of FLUX2 is 'Jy'"),
    (wasp_file((*ROW_2006[:5], "img-1", *ROW_2006[6:])), "unknown IMAGEID"),
    (wasp_file(ROW_2006)[:3000], "unexpected form"),
], ids=["html", "other object", "incomplete", "time zero", "unit", "image id", "cut off"])
@pytest.mark.filterwarnings("ignore::Warning")
def test_unexpected_file_is_an_error(archive, content, reason):
    archive["content"] = content
    with pytest.raises(ProviderResponseFormatError, match=reason):
        fetch_series(NAME, config.FILTERED)


def test_archive_failure_is_unavailable(archive):
    archive["status"] = 500
    with pytest.raises(ProviderUnavailableError, match="500"):
        fetch_series(NAME, config.FILTERED)
