"""Tests for the ATLAS plugin, offline: a fake server and real rows of three results.

``tests/data/atlas`` holds rows of answers of 2026-12-17: BT Com (an RR Lyrae star, whole
history), AA And (saturated) on reduced and on difference images.
"""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
import requests
from volightcurve import VOLightCurve

from lc_discovery import forced_photometry as fp
from lc_discovery.errors import (
    CredentialsMissingError,
    CredentialsRejectedError,
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.forced_photometry.atlas.table import parse_result, quality_flag
from issued import load_issued

DATA = Path(__file__).parent / "data" / "atlas"
TOKEN = "not-a-real-token"
QUEUE = "https://fallingstar-data.com/forcedphot/queue/"
RESULT = "https://fallingstar-data.com/forcedphot/static/results/job7.txt"
BT_COM = fp.ForcedPosition(
    203.7309715405677, 26.45009241444971, epoch=2017.5, pm_ra_masyr=-5.9534204872068806,
    pm_dec_masyr=-3.7339325393156044, object_name="BT Com",
    origin="Gaia DR4 (gaiadr4.gaia_source), source_id 1448549399286282880",
)
AA_AND = fp.ForcedPosition(346.34517, 47.67631)


def _answer(status=200, body=None, text="", headers=None):
    """Makes an answer of the server."""
    response = requests.Response()
    response.status_code = status
    response._content = text.encode() if body is None else requests.compat.json.dumps(body).encode()
    response.headers.update(headers or {})
    response.url = QUEUE
    return response


class _Server:
    """Fake ATLAS server; tests change ``task``, ``text`` and ``first`` (answers given first)."""

    def __init__(self):
        self.calls, self.first = [], []
        self.task = {"id": 7, "finishtimestamp": "2026-12-17T17:08:09Z", "error_msg": None,
                     "result_url": RESULT, "starttimestamp": "2026-12-17T16:09:15Z", "queuepos": None}
        self.text = (DATA / "bt_com_reduced.txt").read_text()

    def __call__(self, method, url, *, headers, data, timeout, allow_redirects):
        assert url.startswith("https://fallingstar-data.com/")
        assert headers["Authorization"] == f"Token {TOKEN}"
        assert allow_redirects is False
        self.calls.append((method, url, data))
        if self.first:
            answer = self.first.pop(0)
            if isinstance(answer, Exception):
                raise answer
            return answer
        if method == "POST":
            return _answer(201, {"id": 7, "url": f"{QUEUE}7/"})
        if method == "DELETE":
            return _answer(204)
        return _answer(text=self.text) if url == RESULT else _answer(200, self.task)


@pytest.fixture
def server(monkeypatch):
    """The fake server in place of the network, and a token."""
    fake = _Server()
    monkeypatch.setattr(requests, "request", fake)
    monkeypatch.setattr("lc_discovery.forced_photometry.atlas.client.time.sleep", lambda s: None)
    monkeypatch.setenv("ATLAS_TOKEN", TOKEN)
    return fake


def _curves(server, position=BT_COM, name="bt_com_reduced", image_type="reduced"):
    """Light curves of one data file, by filter name."""
    server.text = (DATA / f"{name}.txt").read_text()
    result = fp.result(fp.submit("atlas", position, image_type=image_type))
    return {curve.filter_name: curve for curve in result.light_curves}


# --- the request -----------------------------------------------------------------


def test_request_has_the_position_as_given_and_always_a_start_time(server):
    fp.submit("atlas", BT_COM, image_type="reduced")
    assert server.calls == [("POST", QUEUE, {
        "ra": 203.7309715405677, "dec": 26.45009241444971, "use_reduced": True, "send_email": False,
        "mjd_min": 50000.0, "radec_epoch_year": "2017.5", "propermotion_ra": -5.9534204872068806,
        "propermotion_dec": -3.7339325393156044,
    })]


def test_request_does_not_tell_the_name_and_sends_the_time_limits(server):
    position = fp.ForcedPosition(1.0, -2.0, object_name="my star", origin="my list")
    fp.submit("atlas", position, image_type="difference", time_start_mjd=60000, time_end_mjd=60010)
    assert server.calls[0][2] == {"ra": 1.0, "dec": -2.0, "use_reduced": False, "send_email": False,
                                  "mjd_min": 60000.0, "mjd_max": 60010.0}


def test_epoch_that_atlas_would_round_is_refused(server):
    position = fp.ForcedPosition(1, 2, epoch=1991.25, pm_ra_masyr=1, pm_dec_masyr=1)
    with pytest.raises(ValueError, match="one decimal"):
        fp.submit("atlas", position, image_type="reduced")
    assert server.calls == []


def test_token_is_needed_and_not_shown(server, monkeypatch):
    ticket = fp.submit("atlas", BT_COM, image_type="reduced")
    assert TOKEN not in ticket
    monkeypatch.delenv("ATLAS_TOKEN")
    for call in (fp.status, fp.result, fp.delete):
        with pytest.raises(CredentialsMissingError, match="ATLAS_TOKEN"):
            call(ticket)


# --- answers of the server -------------------------------------------------------


@pytest.mark.parametrize("token", ["two parts", "line\nbreak", "t\u043eken"])
def test_text_that_cannot_be_a_token_is_not_sent_or_shown(server, token):
    with pytest.raises(CredentialsRejectedError) as caught:
        fp.submit("atlas", BT_COM, image_type="reduced", credentials={"token": token})
    assert token not in str(caught.value)
    assert server.calls == []


@pytest.mark.parametrize(
    "answer, error",
    [(_answer(401, {"detail": "Invalid token."}), CredentialsRejectedError),
     (_answer(400, {"ra": ["bad"]}), ProviderQueryRejectedError),
     (_answer(302), ProviderQueryRejectedError),
     (_answer(503, text="<html>"), ProviderUnavailableError),
     (_answer(429, {"detail": "wait"}, headers={"Retry-After": "3600"}), ProviderUnavailableError),
     (_answer(200, text="<html>maintenance"), ProviderResponseFormatError)],
)
def test_refused_request(server, answer, error):
    server.first = [answer]
    with pytest.raises(error) as caught:
        fp.submit("atlas", BT_COM, image_type="reduced")
    assert type(caught.value) is error
    assert TOKEN not in str(caught.value)
    assert len(server.calls) == 1


def test_busy_server_is_asked_once_more(server):
    server.first = [_answer(429, {"detail": "wait"}, headers={"Retry-After": "5"})]
    fp.submit("atlas", BT_COM, image_type="reduced")
    assert [call[0] for call in server.calls] == ["POST", "POST"]


def test_request_without_an_answer_is_not_repeated(server):
    server.first = [requests.ConnectionError("x")]
    with pytest.raises(ProviderUnavailableError, match="may have been accepted"):
        fp.submit("atlas", BT_COM, image_type="reduced")
    assert len(server.calls) == 1


@pytest.mark.parametrize(
    "fields, state, text",
    [({"finishtimestamp": None, "starttimestamp": None, "queuepos": 12}, "waiting", "12"),
     ({"finishtimestamp": None}, "running", "16:09:15"),
     ({}, "finished", "17:08:09"),
     ({"error_msg": "No data returned", "result_url": None}, "finished", "no data"),
     ({"error_msg": "Could not parse the result file", "result_url": None}, "failed", "parse"),
     ({"result_url": None}, "failed", "no result file")],
)
def test_states(server, fields, state, text):
    ticket = fp.submit("atlas", BT_COM, image_type="reduced")
    server.task |= fields
    answer = fp.status(ticket)
    assert answer.state.value == state
    assert text in answer.message


def test_deleted_task_is_unknown(server):
    ticket = fp.submit("atlas", BT_COM, image_type="reduced")
    server.first = [_answer(404, {"detail": "Not found."})]
    assert fp.status(ticket).state is fp.TaskState.UNKNOWN


def test_position_without_images_is_an_empty_result(server):
    ticket = fp.submit("atlas", BT_COM, image_type="reduced")
    server.task |= {"error_msg": "No data returned", "result_url": None}
    result = fp.result(ticket)
    assert result.light_curves == ()
    assert "no data at this position" in result.notes[0]


@pytest.mark.parametrize("url", ["http://fallingstar-data.com/a.txt",
                                 "https://fallingstar-data.com@example.org/a.txt"])
def test_token_is_sent_only_to_atlas(server, url):
    ticket = fp.submit("atlas", BT_COM, image_type="reduced")
    server.task["result_url"] = url
    with pytest.raises(ProviderResponseFormatError, match="not at fallingstar-data.com"):
        fp.result(ticket)


def test_ticket_without_a_number_is_refused(server):
    document = json.loads(fp.submit("atlas", BT_COM, image_type="reduced"))
    ticket = json.dumps(document | {"task_id": None})
    for call in (fp.status, fp.result, fp.delete):
        with pytest.raises(ValueError, match="no task number"):
            call(ticket)
    assert len(server.calls) == 1


def test_delete_is_only_done_when_asked(server):
    ticket = fp.submit("atlas", BT_COM, image_type="reduced")
    fp.result(ticket)
    assert "DELETE" not in {call[0] for call in server.calls}
    fp.delete(ticket)
    assert server.calls[-1][:2] == ("DELETE", f"{QUEUE}7/")
    server.first = [_answer(404, {"detail": "Not found."})]
    with pytest.raises(ProviderQueryRejectedError, match="already deleted"):
        fp.delete(ticket)


# --- the light curves ------------------------------------------------------------


def test_one_file_per_filter_with_every_point(server):
    curves = _curves(server)
    rows = [line.split() for line in (DATA / "bt_com_reduced.txt").read_text().splitlines()[1:]]
    assert list(curves) == ["cyan", "orange", "H-alpha"]
    for letter, name in (("c", "cyan"), ("o", "orange"), ("H", "H-alpha")):
        expected = [row for row in rows if row[5] == letter]
        issued = load_issued(curves[name].votable)
        assert curves[name].n_points == len(issued) == len(expected) > 0
        for column, index in (("mjd", 0), ("flux", 3), ("flux_err", 4), ("chi_n", 7), ("sky", 17)):
            np.testing.assert_array_equal(issued[column].data, [float(row[index]) for row in expected])
        assert list(issued["obs"]) == [row[18] for row in expected]


def test_magnitude_is_empty_only_without_positive_flux(server):
    issued = load_issued(_curves(server)["orange"].votable)
    flux = issued["flux"].data
    assert (flux < 0).any() and (flux == 0).any()
    np.testing.assert_array_equal(np.isnan(issued["mag"].filled(np.nan)), flux <= 0)
    np.testing.assert_array_equal(np.isnan(issued["mag_err"].filled(np.nan)), flux <= 0)


def test_quality_flag_adds_the_failed_checks():
    header = "###MJD m dm uJy duJy F err chi/N RA Dec x y maj min phi apfit mag5sig Sky Obs\n"
    good = "60000 15 0.01 3000 30 o 0 2 1 2 5000 5000 3 2.5 0 -0.4 19 20 a"

    def flag(**changes):
        names = header.lstrip("#").split()
        row = dict(zip(names, good.split(), strict=True)) | {k.replace("chi_N", "chi/N"): v for k, v in changes.items()}
        return int(quality_flag(parse_result(header + " ".join(map(str, row.values())), "u"))[0])

    assert flag() == 0
    assert flag(duJy=10000) == 1
    assert flag(err=1) == 2
    assert flag(x=100) == flag(y=10460) == 4
    assert flag(maj=5) == flag(min=1.6) == 8
    assert flag(apfit=-0.1) == 16
    assert flag(mag5sig=17) == flag(Sky=17) == 32
    assert flag(chi_N=100) == flag(chi_N="nan") == 64
    assert flag(err=1, x=1, chi_N=500) == 2 + 4 + 64


@pytest.mark.parametrize(
    "name, identifier, wavelength",
    [("cyan", "Misc/Atlas.cyan", 5182.4187728719e-10),
     ("orange", "Misc/Atlas.orange", 6629.8207075155e-10), ("H-alpha", None, None)],
)
def test_calibration(server, name, identifier, wavelength):
    payload = _curves(server)[name].votable
    issued = load_issued(payload)
    for column in ("mag", "flux"):
        assert issued.photdms[column].photcal.zp_flux.value == 3631.0
        assert issued.photdms[column].filter.filter_id == identifier
    assert set(issued.photdms) == {"mag", "flux"}  # a photcal group lists values only
    # One measure group: flux and mag are one value; mjd is the start of the exposure.
    import io

    from volightcurve import VOLightCurve

    curve = VOLightCurve(io.BytesIO(payload), strict=True)
    [measurement] = curve.measurements
    assert sorted(measurement.values()) == ["flux", "mag"]
    assert measurement.columns("time") == ["mjd"] and measurement.columns("flag") == ["quality_flag"]
    assert sorted(measurement.columns("ancillary")) == sorted(
        ["err_code", "chi_n", "mag5sig", "sky", "maj", "min", "phi", "apfit"])
    assert b'<FIELDref ref="mjd" ucd="time.start"/>' in payload
    assert curve.error_link("mag").column == "mag_err" and curve.error_link("flux").column == "flux_err"
    assert (b"Misc/" in payload) == (identifier is not None)
    if wavelength:
        assert repr(wavelength).encode() in payload


CASES = {
    "bt_com_reduced": (BT_COM, "reduced"),
    "aa_and_reduced": (AA_AND, "reduced"),
    "aa_and_difference": (AA_AND, "difference"),
}


@pytest.mark.parametrize("name", CASES)
def test_files_can_be_read_back(server, name, tmp_path):
    position, image_type = CASES[name]
    for band, curve in _curves(server, position, name, image_type).items():
        path = tmp_path / f"{band}.vot"
        path.write_bytes(curve.votable)
        read = VOLightCurve(str(path), strict=True)
        assert read.calibration_problems() == {}
        assert read.error_link("mag").column == "mag_err"
        assert read.error_link("flux").column == "flux_err"
        elements = list(ET.fromstring(curve.votable).iter())
        ids = Counter(item.get("ID") for item in elements if item.get("ID"))
        assert max(ids.values()) == 1
        assert {item.get("ref") for item in elements if item.get("ref")} <= set(ids)
        timesys = next(item for item in elements if item.tag.endswith("TIMESYS"))
        assert timesys.get("timescale") == "UNKNOWN"
        assert timesys.get("refposition") == "TOPOCENTER"


def test_file_tells_what_was_asked_for(server):
    meta = load_issued(_curves(server)["cyan"].votable).meta
    assert (meta["object_name"], meta["ra"], meta["dec"]) == ("BT Com", BT_COM.ra_deg, BT_COM.dec_deg)
    assert (meta["pmra"], meta["pmdec"]) == (BT_COM.pm_ra_masyr, BT_COM.pm_dec_masyr)
    assert meta["position_epoch"] == 2017.5
    assert "1448549399286282880" in meta["position_origin"]
    assert meta["image_type"] == "reduced"
    assert "requested_mjd_min" not in meta  # the caller gave no limit
    description = " ".join(meta["description"].split())
    assert "the whole history" in description
    assert "No proper motion" not in description


def test_bare_position_of_a_saturated_star(server):
    meta = load_issued(_curves(server, AA_AND, "aa_and_reduced")["orange"].votable).meta
    assert meta["object_name"] == "ATLAS 346.34517 +47.67631"
    assert meta["position_origin"] == "not given by the user"
    assert "pmra" not in meta and "position_epoch" not in meta
    description = " ".join(meta["description"].split())
    assert "probably too bright for ATLAS" in description
    assert "No proper motion was given" in description


def test_difference_magnitude_is_not_the_star(server):
    curve = _curves(server, AA_AND, "aa_and_difference", "difference")["orange"]
    text = " ".join(curve.votable.decode().split())
    assert "not of the star" in text
    assert "phot.flux;em.opt;arith.diff" in text
    assert "near MJD 58417 and 58882" in text


def test_missing_and_unknown_filters_are_named(server):
    lines = server.text.splitlines()
    rows = [line.split() for line in lines[1:] if line.split()[5] == "o"][:2]
    rows[1][5] = "w"
    server.text = "\n".join([lines[0], *(" ".join(row) for row in rows)])
    result = fp.result(fp.submit("atlas", BT_COM, image_type="reduced"))
    assert [curve.filter_name for curve in result.light_curves] == ["orange", "w"]
    assert result.notes == (
        "No points in the filter cyan.",
        "lc_discovery does not know the ATLAS filter w; its file has no filter identifier.",
    )


@pytest.mark.parametrize("change", [lambda t: t.replace("duJy", "dflux"), lambda t: t + "60000 1 2\n",
                                    lambda t: t.replace("203.73097", "abc"), lambda t: ""])
def test_unreadable_result_is_an_error(server, change):
    server.text = change(server.text)
    with pytest.raises(ProviderResponseFormatError):
        fp.result(fp.submit("atlas", BT_COM, image_type="reduced"))
