"""Data types and base class of the forced photometry services."""

from __future__ import annotations

import math
import os
import re
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from datetime import datetime
from enum import Enum

from lc_discovery.errors import CredentialsMissingError

_TASK_ID = re.compile(r"[A-Za-z0-9_-]+")


def _finite(name: str, value) -> float:
    """Converts one number and checks that it is finite.

    Args:
        name (str): Name for the error message.
        value: Number from the caller.

    Returns:
        float: The value.

    Raises:
        ValueError: When the value is not a finite number.
    """
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a number, got {value!r}.") from None
    if not math.isfinite(number):
        raise ValueError(f"{name} must be a finite number, got {value!r}.")
    return number


@dataclass(frozen=True)
class ForcedPosition:
    """Position to measure, ICRS. It is sent to the service exactly as given.

    Attributes:
        ra_deg (float): Right ascension in degrees, 0 to 360.
        dec_deg (float): Declination in degrees, -90 to 90.
        epoch (float or None): Epoch of the position, Julian year (2017.5 for
            Gaia DR4). Required together with a proper motion.
        pm_ra_masyr (float or None): Proper motion in right ascension, mas/yr,
            WITH the cos(Dec) factor, as in Gaia.
        pm_dec_masyr (float or None): Proper motion in declination, mas/yr.
        object_name (str): Name of the object, for the issued files.
        origin (str): Where the position comes from (catalogue, data release,
            source id), for the issued files.
    """

    ra_deg: float
    dec_deg: float
    epoch: float | None = None
    pm_ra_masyr: float | None = None
    pm_dec_masyr: float | None = None
    object_name: str = ""
    origin: str = ""

    def __post_init__(self) -> None:
        """Checks the numbers.

        Raises:
            ValueError: When a value is not a number or out of range, only one
                proper motion component is given, or the epoch of a position
                with a proper motion is missing.
        """
        for name in ("ra_deg", "dec_deg", "epoch", "pm_ra_masyr", "pm_dec_masyr"):
            value = getattr(self, name)
            if value is None and name not in ("ra_deg", "dec_deg"):
                continue
            object.__setattr__(self, name, _finite(name, value))
        if not 0.0 <= self.ra_deg <= 360.0:
            raise ValueError(f"ra_deg must be between 0 and 360, got {self.ra_deg}.")
        if not -90.0 <= self.dec_deg <= 90.0:
            raise ValueError(f"dec_deg must be between -90 and 90, got {self.dec_deg}.")
        if (self.pm_ra_masyr is None) != (self.pm_dec_masyr is None):
            raise ValueError("Give both proper motion components or none of them.")
        if self.has_proper_motion and self.epoch is None:
            raise ValueError("A proper motion needs the epoch of the position.")

    @property
    def has_proper_motion(self) -> bool:
        """bool: True when the caller gave a proper motion."""
        return self.pm_ra_masyr is not None


@dataclass(frozen=True)
class ServiceOption:
    """One option that a service accepts in ``submit``.

    Attributes:
        name (str): Keyword of the option.
        description (str): What it means, for a person.
        choices (tuple[str, ...]): Allowed values.
        required (bool): True when the caller must choose. An option that is
            not required and not given is left out of the request; the service
            then says so in its result, nothing is chosen silently.
    """

    name: str
    description: str
    choices: tuple[str, ...]
    required: bool


@dataclass(frozen=True)
class ForcedRequest:
    """What the caller asked for, as the service plugin receives it.

    Attributes:
        position (ForcedPosition): Position to measure.
        time_start_mjd (float or None): Earliest time, MJD. ``None`` means from
            the beginning of the survey.
        time_end_mjd (float or None): Latest time, MJD. ``None`` means up to now.
        options (dict[str, str]): Checked options of the service.
    """

    position: ForcedPosition
    time_start_mjd: float | None = None
    time_end_mjd: float | None = None
    options: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        """Checks the time range.

        Raises:
            ValueError: When a limit is not a number or the range is empty.
        """
        for name in ("time_start_mjd", "time_end_mjd"):
            value = getattr(self, name)
            if value is not None:
                object.__setattr__(self, name, _finite(name, value))
        if (
            self.time_start_mjd is not None
            and self.time_end_mjd is not None
            and self.time_start_mjd >= self.time_end_mjd
        ):
            raise ValueError("time_start_mjd must be earlier than time_end_mjd.")


@dataclass(frozen=True)
class Ticket:
    """Contents of a ticket: everything that is known about one task.

    Attributes:
        service_id (str): Service that has the task.
        task_id (str or None): Task id of that service; ``None`` when the service gives
            none. Its plugin then finds the task by the request.
        submitted_utc (str): Time of the request, ISO 8601 with a time zone.
        request (ForcedRequest): What was asked for.
    """

    service_id: str
    task_id: str | None
    submitted_utc: str
    request: ForcedRequest

    def __post_init__(self) -> None:
        """Checks the task id and the time.

        Raises:
            ValueError: When the task id has characters that could change a URL, or the time
                cannot be read.
        """
        if self.task_id is not None and (
            not isinstance(self.task_id, str) or not _TASK_ID.fullmatch(self.task_id)
        ):
            raise ValueError(f"Invalid forced photometry task id {self.task_id!r}.")
        try:
            known = datetime.fromisoformat(self.submitted_utc).tzinfo is not None
        except (TypeError, ValueError):
            known = False
        if not known:
            raise ValueError(f"Invalid time of a forced photometry request {self.submitted_utc!r}.")


class TaskState(str, Enum):
    """State of a forced photometry task."""

    WAITING = "waiting"  # in the queue of the service
    RUNNING = "running"  # the service is measuring
    FINISHED = "finished"  # result() can be called
    FAILED = "failed"  # the service gave up; the message says why
    UNKNOWN = "unknown"  # the service does not know this task (deleted, or another account)


@dataclass(frozen=True)
class TaskStatus:
    """Answer of ``status``: the state and a text for a person."""

    state: TaskState
    message: str = ""


@dataclass(frozen=True)
class ForcedLightCurve:
    """Light curve in one filter.

    Attributes:
        filter_name (str): Name of the filter.
        n_points (int): Number of points in the file.
        votable (bytes): Calibrated VOTable.
    """

    filter_name: str
    n_points: int
    votable: bytes


@dataclass(frozen=True)
class ForcedResult:
    """Result of one task: one VOTable per filter that has points.

    Attributes:
        light_curves (tuple[ForcedLightCurve, ...]): May be empty.
        notes (tuple[str, ...]): What the caller should know, for example
            which filter has no points. Required when there is no light curve.
    """

    light_curves: tuple[ForcedLightCurve, ...]
    notes: tuple[str, ...] = ()


@dataclass(frozen=True)
class ServiceDescriptor:
    """Description of one service for the caller."""

    service_id: str
    display_name: str
    description: str
    options: tuple[ServiceOption, ...]
    supports_delete: bool
    requires_credentials: bool
    credentials_env: tuple[str, ...]
    credentials_description: str


class ForcedPhotometryService(ABC):
    """Plugin for one forced photometry service.

    The plugin keeps nothing: no cache, no list of tasks. Everything that is
    needed later is in the ticket, which the public calls make and read.
    """

    service_id: str
    display_name: str
    description: str
    options: tuple[ServiceOption, ...]
    service_url: str
    supports_delete: bool
    requires_credentials: bool
    credentials_env: tuple[str, ...] = ()  # environment variables with the caller's own credentials
    credentials_description: str = ""  # how the caller gets them

    @abstractmethod
    def submit_request(self, request: ForcedRequest) -> str | None:
        """Sends one request to the service.

        Args:
            request (ForcedRequest): Checked request. When a time limit is
                ``None`` the plugin must ask for the whole history, also where
                the service has its own shorter default.

        Returns:
            str or None: Task id of the service, ``None`` when it gives none. Letters,
            digits, ``-`` and ``_`` only. Never a URL (the token must not be sent to an address that
            comes from a ticket) and never a credential.
        """

    @abstractmethod
    def task_status(self, ticket: Ticket) -> TaskStatus:
        """Asks the service for the state of one task.

        Args:
            ticket (Ticket): The task and what was asked for.

        Returns:
            TaskStatus: State. ``UNKNOWN`` when the service does not know the
            task; an unreachable service is an error, not ``UNKNOWN``.
        """

    @abstractmethod
    def task_result(self, ticket: Ticket) -> ForcedResult:
        """Downloads the result of a finished task.

        Args:
            ticket (Ticket): The task and what was asked for.

        Returns:
            ForcedResult: One VOTable per filter.
        """

    def delete_task(self, ticket: Ticket) -> None:
        """Deletes one task at the service, if ``supports_delete``.

        Args:
            ticket (Ticket): The task and what was asked for.
        """
        raise NotImplementedError

    def credentials(self) -> dict[str, str]:
        """Reads the caller's credentials from the environment.

        Returns:
            dict[str, str]: Values by the names in ``credentials_env``. Never log
            them or put them in a message. An address that holds one must not be shown
            either.

        Raises:
            CredentialsMissingError: When a variable is not set or empty; all of these
                are named.
        """
        values = {name: os.environ.get(name, "").strip() for name in self.credentials_env}
        missing = [name for name, value in values.items() if not value]
        if missing:
            raise CredentialsMissingError(
                f"{self.display_name}: set the environment variable(s) "
                f"{', '.join(missing)}. {self.credentials_description}",
                url=self.service_url,
            )
        return values

    def check_options(self, options: dict) -> dict[str, str]:
        """Checks the options of the caller against the declared ones.

        Args:
            options (dict): Options as given to ``submit``.

        Returns:
            dict[str, str]: The same options.

        Raises:
            ValueError: When an option is unknown, has a value that is not
                allowed, or a required option is missing.
        """
        known = {item.name: item for item in self.options}
        unknown = sorted(set(options) - set(known))
        if unknown:
            raise ValueError(
                f"{self.display_name}: unknown option(s) {', '.join(unknown)}. "
                f"Known options: {', '.join(known) or '(none)'}."
            )
        for name, item in known.items():
            allowed = ", ".join(item.choices)
            if name not in options:
                if item.required:
                    raise ValueError(
                        f"{self.display_name}: choose '{name}' ({allowed}). {item.description}"
                    )
            elif options[name] not in item.choices:
                raise ValueError(
                    f"{self.display_name}: '{name}' must be one of {allowed}, "
                    f"got {options[name]!r}."
                )
        return dict(options)

    def descriptor(self) -> ServiceDescriptor:
        """Describes the service.

        Returns:
            ServiceDescriptor: Values of the class attributes.

        Raises:
            ValueError: When a service that needs an account does not say
                which variables to set and how to get the credentials.
        """
        if self.requires_credentials and not (
            self.credentials_env and self.credentials_description
        ):
            raise ValueError(
                f"Service '{self.service_id}': 'credentials_env' and "
                "'credentials_description' are required when 'requires_credentials' is True."
            )
        return ServiceDescriptor(
            service_id=self.service_id,
            display_name=self.display_name,
            description=self.description,
            options=self.options,
            supports_delete=self.supports_delete,
            requires_credentials=self.requires_credentials,
            credentials_env=self.credentials_env,
            credentials_description=self.credentials_description,
        )
