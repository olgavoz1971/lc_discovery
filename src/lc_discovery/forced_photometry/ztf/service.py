"""Plugin for the ZTF Forced-Photometry Service (ZFPS)."""

from __future__ import annotations

import math
from dataclasses import dataclass
from datetime import datetime, timezone

import numpy as np
from astropy.coordinates import angular_separation
from astropy.time import Time

from lc_discovery.coverage import ONGOING_MJD_END, WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.forced_photometry.base import (
    CredentialField,
    ForcedPhotometryService,
    ForcedRequest,
    ForcedResult,
    TaskState,
    TaskStatus,
    Ticket,
)
from lc_discovery.forced_photometry.ztf import client, config
from lc_discovery.shared import filter_spectral_coverage
from lc_discovery.shared.sky_zones import DEC_ABOVE_MINUS_30_MOC
from lc_discovery.forced_photometry.ztf.table import parse_result
from lc_discovery.forced_photometry.ztf.votable import issue_votable

_J2000_JD = 2451545.0
_JULIAN_YEAR_DAYS = 365.25
_MAS_PER_DEG = 3.6e6


@dataclass(frozen=True)
class SentRequest:
    """What the plugin sends for one request, as text and as numbers.

    Attributes:
        ra (str): Right ascension, degrees, 7 decimals as in the guide's script.
        dec (str): Declination, degrees, 7 decimals.
        jd_start (float): First Julian Date.
        jd_end (float): Last Julian Date.
    """

    ra: str
    dec: str
    jd_start: float
    jd_end: float


def plan(request: ForcedRequest, submitted: datetime) -> SentRequest:
    """Computes what is sent: the time range and the position at its middle.

    ZTF applies no proper motion, so a position with one is moved linearly to the middle of the
    requested time. Without a start the survey start is sent; without an end, the next 0 h UTC
    after the time of the request.

    Args:
        request (ForcedRequest): What the caller asked for.
        submitted (datetime): Time of the request, with a time zone.

    Returns:
        SentRequest: The values to send.
    """
    start = config.SURVEY_START_JD if request.time_start_mjd is None else request.time_start_mjd + config.MJD_ORIGIN
    if request.time_end_mjd is None:
        now = Time(submitted.astimezone(timezone.utc)).jd
        end = math.floor(now - 0.5) + 1.5
    else:
        end = request.time_end_mjd + config.MJD_ORIGIN
    position = request.position
    ra, dec = position.ra_deg, position.dec_deg
    if position.has_proper_motion:
        years = ((start + end) / 2 - (_J2000_JD + (position.epoch - 2000.0) * _JULIAN_YEAR_DAYS)) / _JULIAN_YEAR_DAYS
        dec = position.dec_deg + position.pm_dec_masyr * years / _MAS_PER_DEG
        ra = (position.ra_deg + position.pm_ra_masyr * years / _MAS_PER_DEG
              / math.cos(math.radians(position.dec_deg))) % 360.0
    return SentRequest(f"{ra:.7f}", f"{dec:.7f}", start, end)


class ZtfForcedService(ForcedPhotometryService):
    """ZTF: forced photometry on the difference images at a position."""

    service_id = "ztf"
    display_name = config.DISPLAY_NAME
    description = (
        "Forced PSF photometry on the difference images of ZTF (Zwicky Transient Facility, Palomar) at any "
        "position north of about -30 degrees, since 2018-03-17, in g, r and i. The answer takes hours; ZTF sends "
        "an e-mail when it is ready. Do not send the same position again within 90 days. Reference: Masci et al. "
        "2019, PASP 131, 018003."
    )
    options = ()
    service_url = config.PORTAL_URL
    supports_delete = False
    requires_credentials = True
    credential_fields = (
        CredentialField("email", "E-mail of your ZTF forced photometry account", secret=False, env="ZTF_FP_EMAIL"),
        CredentialField("password", "Password of your ZTF forced photometry account", secret=True,
                        env="ZTF_FP_PASSWORD"),
    )
    # Space: as ZTF DR24 (to confirm; the guide gives no declination limit).
    # Time: from the survey start JD 2458194.5 = MJD 58194, 2018-03-17 (guide, section 3.1), ongoing.
    # Spectrum: as ZTF DR24 (stand-ins SDSS g, r, i).
    coverage = MissionCoverage(
        spatial=DEC_ABOVE_MINUS_30_MOC,
        temporal=((config.SURVEY_START_JD - config.MJD_ORIGIN, ONGOING_MJD_END),),
        spectral=filter_spectral_coverage.ZTF_SPECTRAL,
        waveband=WAVEBAND_OPTICAL,
    )
    credentials_description = (
        "Ask for an account by e-mail to ztf@ipac.caltech.edu; ZTF sends a password for your e-mail address "
        f"(guide, section 3: {config.GUIDE_URL}). It is not the IRSA login. The e-mail is case-sensitive."
    )

    def submit_request(self, request: ForcedRequest, login: dict[str, str]) -> None:
        """Sends one position. ZTF gives no job number: the ticket finds the job later."""
        sent = plan(request, datetime.now(timezone.utc))
        client.send_request(sent.ra, sent.dec, repr(sent.jd_start), repr(sent.jd_end),
                            login["email"], login["password"])
        return None

    def task_status(self, ticket: Ticket, login: dict[str, str]) -> TaskStatus:
        """Finds the job in ZTF's list of recent jobs. See the base class."""
        state, _ = self._find(ticket, login)
        return state

    def task_result(self, ticket: Ticket, login: dict[str, str]) -> ForcedResult:
        """Downloads the result file and writes one VOTable per filter. See the base class."""
        state, job = self._find(ticket, login)
        if state.state is not TaskState.FINISHED:
            raise ValueError(f"{self.display_name}: no result, the task is {state.state.value}.")
        text = client.read_result(job["lightcurve"])
        result = parse_result(text, config.BASE_URL + job["lightcurve"])
        if not len(result.rows):
            return ForcedResult((), (f"ZTF has no epochs at this position and time (job {job['reqId']}).",))
        sent = plan(ticket.request, datetime.fromisoformat(ticket.submitted_utc))
        notes = []
        for key, value in (("JD start", sent.jd_start), ("JD end", sent.jd_end)):
            if key in result.header and abs(result.header[key] - value) > 1e-6:
                notes.append(
                    f"The result file says requested {key} = {result.header[key]}, but {value} was sent; the "
                    "epochs follow the file."
                )
        if "input R.A." not in result.header or "input Dec." not in result.header:
            raise ProviderResponseFormatError(
                f"{self.display_name}: the result file does not say which position was measured.",
                url=config.BASE_URL + job["lightcurve"],
            )
        present = set(result.rows["filter"].tolist())
        unknown = sorted(present - set(config.FILTERS))
        if unknown:
            raise ProviderResponseFormatError(
                f"{self.display_name}: the result file has filter(s) that lc_discovery does not know: "
                f"{', '.join(unknown)}.",
                url=config.BASE_URL + job["lightcurve"],
            )
        curves = tuple(
            issue_votable(code, result, ticket.request, job["reqId"], tuple(notes))
            for code in config.FILTERS if code in present
        )
        missing = [f"No epochs in the filter {code}." for code in config.FILTERS if code not in present]
        return ForcedResult(curves, tuple(notes + missing))

    def _find(self, ticket: Ticket, login: dict[str, str]) -> tuple[TaskStatus, dict[str, str] | None]:
        """Finds the job of a ticket by its position and time range.

        Args:
            ticket (Ticket): The request and its time.
            login (dict[str, str]): Login of the caller.

        Returns:
            tuple[TaskStatus, dict or None]: The state, and the job when there is one.
        """
        submitted = datetime.fromisoformat(ticket.submitted_utc)
        sent = plan(ticket.request, submitted)
        jobs = [job for job in client.read_jobs(login["email"], login["password"]) if _is_ours(job, sent, ticket)]
        age_hours = (datetime.now(timezone.utc) - submitted).total_seconds() / 3600.0
        if not jobs:
            if age_hours < config.LIST_DELAY_HOURS:
                return TaskStatus(TaskState.WAITING, "The request is not yet in ZTF's list of jobs, which is "
                                  "remade at the top of each hour."), None
            if age_hours > config.LIST_DAYS * 24:
                return TaskStatus(TaskState.UNKNOWN, "ZTF's list keeps the jobs of 30 days; this request is older. "
                                  "ZTF keeps the result file, but its address is no longer given."), None
            return TaskStatus(TaskState.UNKNOWN, "ZTF's list of jobs has no job at this position and time."), None
        job = max(jobs, key=lambda item: int(item["reqId"]) if item["reqId"].isdigit() else -1)
        extra = f" ZTF lists {len(jobs)} jobs for this request; the newest is used." if len(jobs) > 1 else ""
        if job["ended"]:
            if job["lightcurve"]:
                return TaskStatus(TaskState.FINISHED, f"Job {job['reqId']} ended at {job['ended']} (exit code "
                                  f"{job['exitcode']}).{extra}"), job
            return TaskStatus(TaskState.FAILED, f"Job {job['reqId']} ended at {job['ended']} without a result file "
                              f"(exit code {job['exitcode']}; see guide Table 1).{extra}"), job
        if job["started"]:
            return TaskStatus(TaskState.RUNNING, f"Job {job['reqId']} started at {job['started']}.{extra}"), job
        return TaskStatus(TaskState.WAITING, f"Job {job['reqId']} is waiting.{extra}"), job


def _is_ours(job: dict[str, str], sent: SentRequest, ticket: Ticket) -> bool:
    """True when a job of the list has the position and the start (and a given end) of the request."""
    try:
        ra, dec = float(job["ra"]), float(job["dec"])
        start, end = float(job["startJD"]), float(job["endJD"])
    except ValueError:
        return False
    separation = np.degrees(angular_separation(*np.radians([ra, dec, float(sent.ra), float(sent.dec)])))
    if separation * 3600.0 > config.MATCH_ARCSEC or abs(start - sent.jd_start) > 1e-6:
        return False
    return ticket.request.time_end_mjd is None or abs(end - sent.jd_end) <= 1e-6
