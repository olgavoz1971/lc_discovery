"""Tests for the forced photometry interface, with a dummy service and no network."""

from __future__ import annotations

import json
from datetime import datetime, timezone

import pytest

from lc_discovery import forced_photometry as fp
from lc_discovery.coverage import MissionCoverage
from lc_discovery.errors import CredentialsMissingError, ResultNotReadyError
from lc_discovery.forced_photometry.base import ForcedPhotometryService
from lc_discovery.forced_photometry.registry import SERVICES

SECRET = "very-secret-token"
POSITION = fp.ForcedPosition(
    203.7309715405677, 26.45009241444971, epoch=2017.5, pm_ra_masyr=-5.95,
    pm_dec_masyr=-3.73, object_name="BT Com", origin="Gaia DR4 1448549399286282880",
)


class _Service(ForcedPhotometryService):
    """Dummy service; tests set ``state`` and ``answer``."""

    service_id = "dummy"
    display_name = "Dummy"
    description = "A dummy service."
    options = (
        fp.ServiceOption("image_type", "Which images.", ("reduced", "difference"), True),
        fp.ServiceOption("extra", "Something else.", ("a",), False),
    )
    service_url = "https://example.org/"
    supports_delete = True
    requires_credentials = True
    credential_fields = (
        fp.CredentialField("token", "Dummy token", True, "DUMMY_TOKEN"),
        fp.CredentialField("email", "E-mail", False, "DUMMY_MAIL"),
    )
    credentials_description = "Get it from the dummy page."
    coverage = MissionCoverage(spatial=None, temporal=None, spectral=None, waveband=None)

    def __init__(self):
        self.state = fp.TaskState.FINISHED
        self.answer = fp.ForcedResult((fp.ForcedLightCurve("cyan", 1, b"<VOTABLE/>"),))
        self.sent, self.deleted, self.logins, self.task_id = [], [], [], "42"

    def submit_request(self, request, login):
        self.logins.append(login)
        self.sent.append(request)
        return self.task_id

    def task_status(self, ticket, login):
        self.logins.append(login)
        self.asked = ticket
        return fp.TaskStatus(self.state, "Place 3 in the queue.")

    def task_result(self, ticket, login):
        self.logins.append(login)
        self.seen = (ticket.task_id, ticket.request)
        return self.answer

    def delete_task(self, ticket, login):
        self.logins.append(login)
        self.deleted.append(ticket.task_id)


@pytest.fixture
def service(monkeypatch):
    """Registers a fresh dummy service for one test."""
    item = _Service()
    monkeypatch.setitem(SERVICES, "dummy", item)
    monkeypatch.setenv("DUMMY_TOKEN", SECRET)
    monkeypatch.setenv("DUMMY_MAIL", "me@example.org")
    return item


def test_ticket_carries_the_whole_request_to_the_result(service):
    ticket = fp.submit("dummy", POSITION, time_start_mjd=57000, image_type="reduced")
    assert fp.result(ticket).light_curves[0].filter_name == "cyan"
    task_id, request = service.seen
    assert task_id == "42"
    assert request == service.sent[0]
    assert request.position == POSITION  # all digits survive
    assert (request.time_start_mjd, request.time_end_mjd) == (57000.0, None)


def test_ticket_holds_no_credential(service):
    ticket = fp.submit("dummy", POSITION, image_type="reduced")
    assert SECRET not in ticket and "me@example.org" not in ticket


def test_service_without_task_numbers_gets_the_request_and_its_time(service):
    service.task_id = None
    ticket = fp.submit("dummy", POSITION, time_start_mjd=58000, image_type="reduced")
    fp.status(ticket)
    assert service.asked.task_id is None
    assert service.asked.request == service.sent[0]
    age = datetime.now(timezone.utc) - datetime.fromisoformat(service.asked.submitted_utc)
    assert age.total_seconds() < 60


def test_time_of_the_request_needs_its_time_zone(service):
    document = json.loads(fp.submit("dummy", POSITION, image_type="reduced"))
    with pytest.raises(ValueError, match="Invalid time"):
        fp.status(json.dumps(document | {"submitted_utc": "2026-12-17T19:26:49"}))


def test_required_option_is_never_chosen_silently(service):
    with pytest.raises(ValueError, match="choose 'image_type' .reduced, difference."):
        fp.submit("dummy", POSITION)
    assert service.sent == []


@pytest.mark.parametrize(
    "options, text",
    [({"image_type": "raw"}, "must be one of"),
     ({"image_type": "reduced", "colour": "c"}, "unknown option")],
)
def test_wrong_options_are_refused(service, options, text):
    with pytest.raises(ValueError, match=text):
        fp.submit("dummy", POSITION, **options)
    assert service.sent == []


@pytest.mark.parametrize("state", [fp.TaskState.WAITING, fp.TaskState.RUNNING])
def test_result_too_early(service, state):
    ticket = fp.submit("dummy", POSITION, image_type="reduced")
    service.state = state
    assert fp.status(ticket).state is state
    with pytest.raises(ResultNotReadyError, match=f"{state.value}. Place 3"):
        fp.result(ticket)


@pytest.mark.parametrize("state", [fp.TaskState.FAILED, fp.TaskState.UNKNOWN])
def test_failed_or_unknown_task_is_not_called_too_early(service, state):
    ticket = fp.submit("dummy", POSITION, image_type="reduced")
    service.state = state
    with pytest.raises(ValueError, match=state.value) as caught:
        fp.result(ticket)
    assert not isinstance(caught.value, ResultNotReadyError)


def test_empty_result_needs_an_explanation(service):
    ticket = fp.submit("dummy", POSITION, image_type="reduced")
    service.answer = fp.ForcedResult(())
    with pytest.raises(ValueError, match="without an explanation"):
        fp.result(ticket)
    service.answer = fp.ForcedResult((), ("No images at this position.",))
    assert fp.result(ticket).notes == ("No images at this position.",)


def test_delete_only_where_supported(service):
    ticket = fp.submit("dummy", POSITION, image_type="reduced")
    fp.result(ticket)
    assert service.deleted == []  # reading the result deletes nothing
    fp.delete(ticket)
    assert service.deleted == ["42"]
    service.supports_delete = False
    with pytest.raises(ValueError, match="cannot be deleted"):
        fp.delete(ticket)


def test_given_login_is_used_in_every_call(service):
    given = {"token": "mine", "email": "a@example.org"}
    ticket = fp.submit("dummy", POSITION, image_type="reduced", credentials=given)
    for call in (fp.status, fp.result, fp.delete):
        call(ticket, credentials=given)
    assert service.logins == [given] * 5  # result() asks for the state first
    assert "mine" not in ticket


@pytest.mark.parametrize("given", [{}, {"token": "mine"}, {"token": None, "email": "a@example.org"}])
def test_incomplete_login_never_falls_back_to_the_environment(service, given):
    with pytest.raises(CredentialsMissingError, match="missing in the given login"):
        fp.submit("dummy", POSITION, image_type="reduced", credentials=given)
    assert service.sent == []


@pytest.mark.parametrize("given, error", [("my-secret", TypeError), ({"my-secret": "x"}, ValueError)])
def test_wrong_login_is_not_repeated_in_the_message(service, given, error):
    with pytest.raises(error) as caught:
        fp.submit("dummy", POSITION, image_type="reduced", credentials=given)
    assert "my-secret" not in str(caught.value)


def test_missing_credentials_name_the_variable(service, monkeypatch):
    monkeypatch.delenv("DUMMY_TOKEN")
    with pytest.raises(CredentialsMissingError, match=r"\(s\) DUMMY_TOKEN. Get it from"):
        fp.submit("dummy", POSITION, image_type="reduced")
    monkeypatch.setenv("DUMMY_MAIL", " ")
    with pytest.raises(CredentialsMissingError, match="DUMMY_TOKEN, DUMMY_MAIL"):
        fp.submit("dummy", POSITION, image_type="reduced")


@pytest.mark.parametrize("task_id", ["https://evil.example/", "../7"])
def test_task_id_cannot_redirect_the_token(service, task_id):
    document = json.loads(fp.submit("dummy", POSITION, image_type="reduced"))
    document["task_id"] = task_id
    with pytest.raises(ValueError, match="Invalid forced photometry task id"):
        fp.status(json.dumps(document))


def test_damaged_or_newer_ticket(service):
    document = json.loads(fp.submit("dummy", POSITION, image_type="reduced"))
    with pytest.raises(ValueError, match="version"):
        fp.status(json.dumps({**document, "v": 2}))
    with pytest.raises(ValueError, match="not a forced photometry ticket"):
        fp.status("{}")
    del document["request"]
    with pytest.raises(ValueError, match="incomplete or damaged"):
        fp.status(json.dumps(document))


@pytest.mark.parametrize(
    "values, text",
    [({"ra_deg": 361}, "ra_deg"), ({"ra_deg": float("nan")}, "finite"),
     ({"pm_ra_masyr": 1, "epoch": 2000}, "both proper motion"),
     ({"pm_ra_masyr": 1, "pm_dec_masyr": 1}, "epoch")],
)
def test_bad_position(values, text):
    with pytest.raises(ValueError, match=text):
        fp.ForcedPosition(**{"ra_deg": 1, "dec_deg": 1, **values})


def test_empty_time_range(service):
    with pytest.raises(ValueError, match="earlier"):
        fp.submit("dummy", POSITION, time_start_mjd=2, time_end_mjd=1, image_type="reduced")


def test_list_services_tells_about_the_account(service):
    described = {item.service_id: item for item in fp.list_services()}["dummy"]
    assert described.requires_credentials
    assert [field.name for field in described.credential_fields] == ["token", "email"]
    service.credentials_description = ""
    with pytest.raises(ValueError, match="credentials_description"):
        fp.list_services()
    service.credentials_description = "Get it from the dummy page."
    service.coverage = None
    with pytest.raises(ValueError, match="coverage"):
        fp.list_services()
