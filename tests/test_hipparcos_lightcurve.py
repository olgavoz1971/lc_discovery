"""Tests for the light curve download of the Hipparcos plugin (offline).

The page is ESA's page of HIP 11767 (2026-12-16), cut to eight transits.
"""

from __future__ import annotations

import pytest
import requests

from lc_discovery.errors import (
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.providers.hipparcos import lightcurve

TRANSITS = [
    "7886.64714| 2.1067|0.004|  1", "7941.63805| 2.0942|0.002|  0", "7941.74126| 2.0937|0.002|264",
    "8002.40745| 2.1467|0.009|256", "8029.34601| 2.0924|0.001|  9", "8029.42060| 2.1055|0.003| 17",
    "8066.82818| 2.1163|0.003|  2", "8066.84249| 2.1154|0.004| 64",
]  # fmt: skip


def page(transits=TRANSITS, hip=11767, total=8, accepted=4, component=" ", period="3.9707000", epoch="8501.5900"):
    return f"""<html><head><TITLE> Hipparcos/Tycho Catalogue Data</TITLE></head>
<H3 align=center>Hipparcos Catalogue Epoch Photometry Data<br> HIP {hip} </H3><p>For information see Volume 1
<pre align=left>
<b>Field       Value                 Field Description </b>
HH1  :    {hip}             HIP number
HH2  : {component}                    Component flag
HH3  :        0.676         V-I (mag)
HH4  :        {total}             Total transits, Ntot
HH5  :        {accepted}             Accepted transits, Nacc
HH6  :        2.1077        Median magnitude,  Hp (mag)
HH7  :        0.0021        sigma Hp (mag)
HH10 :        {period}     Variability period, P (day)
HH11 :     {epoch}        Reference epoch (day)
HH12 : P                    Variability type
TRANSITS
HT1       |HT2    |HT3  |HT4
""" + "\n".join(transits) + "\n</pre></body></html>"


def read(text, hip=11767):
    return lightcurve.read_page(text, hip=hip, url="https://example.org")


def test_values_are_those_of_the_page():
    curve = read(page())
    header = curve.header
    assert (header.hip, header.component, header.n_total, header.n_accepted) == (11767, "", 8, 4)
    assert (header.mag, header.period, header.epoch, header.variability) == (2.1077, 3.9707, 8501.59, "P")
    assert list(curve.table["time"][:2]) == [7886.64714, 7941.63805]
    assert list(curve.table["mag"][:2]) == [2.1067, 2.0942]
    assert list(curve.table["flag"]) == [1, 0, 264, 256, 9, 17, 2, 64]


def test_accepted_transits_follow_the_general_rule():
    curve = read(page())
    assert list(curve.table["is_accepted"]) == [1, 1, 0, 0, 0, 0, 1, 1]
    assert curve.count_agrees and curve.rejected_bits == (3, 4, 5, 7, 8)


def test_bit_4_is_accepted_where_the_number_says_so():
    curve = read(page(accepted=5, component="B"))
    assert curve.header.component == "B"
    assert list(curve.table["is_accepted"]) == [1, 1, 0, 0, 0, 1, 1, 1]
    assert curve.count_agrees and curve.rejected_bits == (3, 5, 7, 8)


def test_another_number_of_accepted_transits_is_reported(caplog):
    curve = read(page(accepted=7))
    assert not curve.count_agrees and curve.rejected_bits == (3, 4, 5, 7, 8)
    assert "4 accepted transits by the flags, the header says 7" in caplog.text


def test_star_without_a_period():
    header = read(page(period="", epoch="")).header
    assert header.period is None and header.epoch is None


def test_star_without_a_light_curve():
    with pytest.raises(ValueError, match="no light curve of HIP 130000"):
        read("<pre>\n130000 not found\n", hip=130000)


@pytest.mark.parametrize("text, message", [
    (page(TRANSITS[:5]), "5 transits, the header says 8"),
    (page(TRANSITS[:7] + ["8066.84249| 2.11"]), "cannot read the line"),
    (page(hip=1), "the page is about HIP 1"),
    ("<html>Maintenance</html>", "no field HH1"),
])
def test_unexpected_page_is_an_error(text, message):
    with pytest.raises(ProviderResponseFormatError, match=message):
        read(text)


@pytest.mark.parametrize("status, error", [(503, ProviderUnavailableError), (404, ProviderQueryRejectedError)])
def test_http_errors(monkeypatch, status, error):
    response = requests.Response()
    response.status_code = status
    monkeypatch.setattr(lightcurve.requests, "get", lambda *args, **kwargs: response)
    with pytest.raises(error, match=f"HTTP {status}"):
        lightcurve.fetch_lightcurve(1)


def test_no_answer(monkeypatch):
    def fail(*args, **kwargs):
        raise requests.ConnectionError("refused")

    monkeypatch.setattr(lightcurve.requests, "get", fail)
    with pytest.raises(ProviderUnavailableError, match="did not answer"):
        lightcurve.fetch_lightcurve(1)
