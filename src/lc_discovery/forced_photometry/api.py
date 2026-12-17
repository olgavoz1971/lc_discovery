"""Public calls for forced photometry on request."""

from __future__ import annotations

from collections.abc import Mapping
from datetime import datetime, timezone

from lc_discovery.errors import ResultNotReadyError
from lc_discovery.forced_photometry.base import (
    ForcedPosition,
    ForcedRequest,
    ForcedResult,
    ServiceDescriptor,
    TaskState,
    TaskStatus,
    Ticket,
)
from lc_discovery.forced_photometry.registry import SERVICES, get_service
from lc_discovery.forced_photometry.ticket import decode_ticket, encode_ticket


def list_services() -> list[ServiceDescriptor]:
    """Lists the registered services.

    Returns:
        list[ServiceDescriptor]: Sorted by display name. An application for several
        people asks each of them for ``credential_fields`` and always gives
        ``credentials`` to the other calls.
    """
    descriptors = [service.descriptor() for service in SERVICES.values()]
    return sorted(descriptors, key=lambda item: item.display_name.lower())


def submit(
    service_id: str,
    position: ForcedPosition,
    *,
    time_start_mjd: float | None = None,
    time_end_mjd: float | None = None,
    credentials: Mapping[str, str] | None = None,
    **options: str,
) -> str:
    """Sends one request, for all filters of the service at once.

    Args:
        service_id (str): Service slug.
        position (ForcedPosition): Position to measure.
        time_start_mjd (float, optional): Earliest time, MJD. ``None``: from the
            beginning of the survey.
        time_end_mjd (float, optional): Latest time, MJD. ``None``: up to now.
        credentials (Mapping[str, str], optional): Login, by the names of
            ``ServiceDescriptor.credential_fields``. ``None``: the environment variables are
            read. When it is given they are never read.
        **options: Options of the service, see ``ServiceDescriptor.options``.

    Returns:
        str: Ticket for ``status``, ``result`` and ``delete``. The caller must
        keep it: this package stores nothing. It holds the position and the
        options, but no credential.

    Raises:
        ValueError: When the service or an option is unknown, a required option
            is missing, or the service refuses the request.
        CredentialsMissingError: When the login is missing or incomplete.
    """
    service = get_service(service_id)
    request = ForcedRequest(
        position=position,
        time_start_mjd=time_start_mjd,
        time_end_mjd=time_end_mjd,
        options=service.check_options(options),
    )
    login = service.login(credentials)
    submitted = datetime.now(timezone.utc).isoformat(timespec="seconds")
    task_id = service.submit_request(request, login)
    return encode_ticket(
        Ticket(service_id=service_id, task_id=task_id, submitted_utc=submitted, request=request)
    )


def status(ticket: str, *, credentials: Mapping[str, str] | None = None) -> TaskStatus:
    """Asks for the state of a task. It asks once and does not wait.

    Args:
        ticket (str): Ticket from ``submit``.
        credentials (Mapping[str, str], optional): Login, as for ``submit``.

    Returns:
        TaskStatus: State and message.

    Raises:
        ValueError: When the ticket is not valid or the service does not answer.
    """
    contents = decode_ticket(ticket)
    service = get_service(contents.service_id)
    return service.task_status(contents, service.login(credentials))


def result(ticket: str, *, credentials: Mapping[str, str] | None = None) -> ForcedResult:
    """Downloads the light curves of a finished task.

    Args:
        ticket (str): Ticket from ``submit``.
        credentials (Mapping[str, str], optional): Login, as for ``submit``.

    Returns:
        ForcedResult: One VOTable per filter that has points, and notes.

    Raises:
        ResultNotReadyError: When the task is still waiting or running.
        ValueError: When the ticket is not valid, the task failed, or the
            service does not know it.
    """
    contents = decode_ticket(ticket)
    service = get_service(contents.service_id)
    login = service.login(credentials)
    current = service.task_status(contents, login)
    if current.state is not TaskState.FINISHED:
        detail = f" {current.message}" if current.message else ""
        text = f"{service.display_name}: no result, the task is {current.state.value}.{detail}"
        if current.state in (TaskState.WAITING, TaskState.RUNNING):
            raise ResultNotReadyError(f"{text} Ask again later.")
        raise ValueError(text)
    answer = service.task_result(contents, login)
    if not answer.light_curves and not answer.notes:
        raise ValueError(f"{service.display_name}: empty result without an explanation.")
    return answer


def delete(ticket: str, *, credentials: Mapping[str, str] | None = None) -> None:
    """Deletes the task and its result at the service. Never called by this package.

    Args:
        ticket (str): Ticket from ``submit``.
        credentials (Mapping[str, str], optional): Login, as for ``submit``.

    Raises:
        ValueError: When the ticket is not valid or the service cannot delete.
    """
    contents = decode_ticket(ticket)
    service = get_service(contents.service_id)
    if not service.supports_delete:
        raise ValueError(f"{service.display_name}: tasks cannot be deleted.")
    service.delete_task(contents, service.login(credentials))
