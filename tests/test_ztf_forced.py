"""ZTF forced photometry plugin, offline.

``tests/data/ztf_forced/bt_com_5315431_sample.txt`` is the header and 10 rows of the result of
job 5315431 (BT Com, downloaded 2026-12-25). The list of jobs is built here from the columns
and values of that day's answer; its HTML is ours.
"""

from __future__ import annotations

import io
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pytest
import requests
from astropy.io.votable import parse_single_table
from volightcurve import VOLightCurve

from lc_discovery import forced_photometry as fp
from lc_discovery.errors import ProviderUnavailableError
from lc_discovery.forced_photometry.base import ForcedRequest, TaskState, Ticket
from lc_discovery.forced_photometry.ztf import client
from lc_discovery.forced_photometry.ztf.service import ZtfForcedService, plan
from lc_discovery.forced_photometry.ztf.table import parse_result, total_magnitude

DATA = Path(__file__).parent / "data" / "ztf_forced" / "bt_com_5315431_sample.txt"
LOGIN = {"email": "someone@example.org", "password": "not-a-real-password"}
BT_COM = fp.ForcedPosition(
    203.7309715405677, 26.45009241444971, epoch=2017.5, pm_ra_masyr=-5.9534204872068806,
    pm_dec_masyr=-3.7339325393156044, object_name="BT Com",
    origin="Gaia DR4 (gaiadr4.gaia_source), source_id 1448549399286282880",
)
REQUEST = ForcedRequest(BT_COM, 2458194.5 - 2400000.5, 2459797.0 - 2400000.5)
PATH = ("/ztf/ops/forcedphot/lc/batchfp/br029701-029800/29707/1e226c5bb854bf038bcac025eeae74a2/"
        "batchfp_req0005315431_lc.txt")
JOB = ["5315431", "203.7309662", "26.4500894", "2458194.500000", "2459797.000000",
       "2026-12-25 05:56:24.487932", "2026-12-25 07:12:00.799463", "2026-12-25 07:22:53.834966", "40", "56", PATH]


def _ticket(submitted: datetime) -> Ticket:
    return Ticket("ztf", None, submitted.isoformat(timespec="seconds"), REQUEST)


def _jobs_page(*jobs: list[str]) -> str:
    cells = lambda row, tag: "".join(f"<{tag}>{cell}</{tag}>" for cell in row)  # noqa: E731
    rows = [f"<tr>{cells(client.JOB_COLUMNS, 'th')}</tr>"] + [f"<tr>{cells(job, 'td')}</tr>" for job in jobs]
    return "<html><table>" + "".join(rows) + "</table></html>"


class _Answer:
    def __init__(self, text: str, status: int = 200):
        self.text, self.status_code = text, status


def test_the_sent_positions_are_the_given_one_moved_to_the_middle_of_the_time():
    """The two BT Com requests of 2026-12-25, as they were sent."""
    first = plan(REQUEST, datetime(2026, 12, 25, tzinfo=timezone.utc))
    second = plan(ForcedRequest(BT_COM, 2459797.0 - 2400000.5, 2461399.5 - 2400000.5),
                  datetime(2026, 12, 25, tzinfo=timezone.utc))
    assert (first.ra, first.dec) == ("203.7309662", "26.4500894")
    assert (second.ra, second.dec) == ("203.7309581", "26.4500849")


def test_result_gives_one_votable_per_filter_that_reads_strictly(monkeypatch):
    def answer(method, url, **kwargs):
        if url == client.config.STATUS_URL:
            return _Answer(_jobs_page(JOB))
        assert url == client.config.BASE_URL + PATH and "params" not in kwargs  # no login for the file
        return _Answer(DATA.read_text())

    monkeypatch.setattr(client.requests, "request", answer)
    result = ZtfForcedService().task_result(_ticket(datetime(2026, 12, 25, 5, 56, tzinfo=timezone.utc)), LOGIN)
    assert [curve.filter_name for curve in result.light_curves] == ["ZTF g", "ZTF r", "ZTF i"]
    assert any("JD end = 2461399.5" in note for note in result.notes)  # ZTF did not apply our end
    for curve in result.light_curves:
        assert VOLightCurve(io.BytesIO(curve.votable), strict=True).calibration_problems() == {}
    r_band = parse_single_table(io.BytesIO(result.light_curves[1].votable)).to_table()
    no_measurement = r_band["procstatus"] == 55
    assert r_band["forcediffimflux"].mask[no_measurement].all() and r_band["mag"].mask[no_measurement].all()
    assert int(r_band["quality_flag"][no_measurement][0]) & 16
    g_band = parse_single_table(io.BytesIO(result.light_curves[0].votable)).to_table()
    assert np.isclose(g_band["mag"][0], 15.3024, atol=1e-4)  # row 0, worked in docs/providers/ztf_forced_photometry.md


def test_limit_where_mag_is_empty_and_difference_fluxes_in_jansky(monkeypatch):
    """Guide 6.5 item 3 (limit), 6.6 eq. 9 and 10 (one zero point); the sample has no faint row, so one is made."""
    rows = parse_result(DATA.read_text(), "sample").rows
    rows["forcediffimflux"][0] = -10 ** (0.4 * (rows["zpdiff"][0] - rows["nearestrefmag"][0]))  # Flux_tot = 0
    mag, _, mag_limit = total_magnitude(rows)
    usable = rows["procstatus"] != 55
    assert np.isnan(mag[0]) and np.isfinite(mag_limit[0])
    assert (np.isfinite(mag[usable]) ^ np.isfinite(mag_limit[usable])).all() and np.isnan(mag_limit[~usable]).all()

    def answer(method, url, **kwargs):
        return _Answer(_jobs_page(JOB)) if url == client.config.STATUS_URL else _Answer(DATA.read_text())

    monkeypatch.setattr(client.requests, "request", answer)
    result = ZtfForcedService().task_result(_ticket(datetime(2026, 12, 25, 5, 56, tzinfo=timezone.utc)), LOGIN)
    curve = VOLightCurve(io.BytesIO(result.light_curves[0].votable), strict=True)
    assert len(curve.measurements) == 3
    g_band = parse_single_table(io.BytesIO(result.light_curves[0].votable)).to_table()
    scale = 3631 * 10 ** (-0.4 * g_band["zpdiff"][0])
    assert np.isclose(g_band["diff_flux"][0], g_band["forcediffimflux"][0] * scale, rtol=1e-12)
    assert np.isclose(g_band["diff_flux_ap_err"][0], g_band["forcediffimfluxuncap"][0] * scale, rtol=1e-12)
    assert str(g_band["diff_flux"].unit) == "Jy" and g_band["mag_limit"].mask.all()  # BT Com: no faint g row


@pytest.mark.parametrize(
    "age, jobs, state",
    [
        (timedelta(minutes=30), [], TaskState.WAITING),  # the list is remade every hour
        (timedelta(days=3), [], TaskState.UNKNOWN),
        (timedelta(hours=3), [JOB], TaskState.FINISHED),
        (timedelta(hours=3), [JOB[:7] + ["", "40", "", ""]], TaskState.RUNNING),
        (timedelta(hours=3), [JOB[:7] + ["2026-12-25 07:22:53", "40", "64", ""]], TaskState.FAILED),
    ],
)
def test_status_finds_the_job_by_position_and_time(monkeypatch, age, jobs, state):
    monkeypatch.setattr(client.requests, "request", lambda *args, **kwargs: _Answer(_jobs_page(*jobs)))
    ticket = _ticket(datetime.now(timezone.utc) - age)
    assert ZtfForcedService().task_status(ticket, LOGIN).state is state


def test_errors_never_repeat_the_login(monkeypatch):
    def fail(method, url, **kwargs):
        raise requests.ConnectionError(f"{url}?email={LOGIN['email']}&userpass={LOGIN['password']}")

    monkeypatch.setattr(client.requests, "request", fail)
    with pytest.raises(ProviderUnavailableError) as caught:
        client.read_jobs(LOGIN["email"], LOGIN["password"])
    shown = f"{caught.value} {caught.value.url} {caught.value.cause!r} {caught.value.__cause__!r}"
    assert LOGIN["password"] not in shown and LOGIN["email"] not in shown
    monkeypatch.setattr(client.requests, "request", lambda *args, **kwargs: _Answer(f"Wrong {LOGIN['password']}"))
    with pytest.raises(ValueError) as caught:
        client.read_jobs(LOGIN["email"], LOGIN["password"])
    assert LOGIN["password"] not in str(caught.value)
