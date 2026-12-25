"""Plugin for the ATLAS forced photometry server."""

from __future__ import annotations

from lc_discovery.coverage import ALL_SKY_MOC, ONGOING_MJD_END, WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.errors import CredentialsRejectedError, ProviderResponseFormatError
from lc_discovery.forced_photometry.atlas import client, config
from lc_discovery.forced_photometry.atlas.table import parse_result
from lc_discovery.forced_photometry.atlas.votable import filter_of, issue_votable
from lc_discovery.forced_photometry.base import (
    CredentialField,
    ForcedPhotometryService,
    ForcedRequest,
    ForcedResult,
    ServiceOption,
    TaskState,
    TaskStatus,
    Ticket,
)


class AtlasService(ForcedPhotometryService):
    """ATLAS: forced photometry in all filters at a position."""

    service_id = "atlas"
    display_name = config.DISPLAY_NAME
    description = (
        "Forced photometry on the images of ATLAS (Asteroid Terrestrial-impact Last Alert System) at "
        "any position, since 2015, in the broad filters cyan and orange. The answer takes minutes to "
        "hours. Stars brighter than about magnitude 11 are saturated. Reference: Tonry et al. 2018, "
        "PASP 130, 064505."
    )
    options = (
        ServiceOption(
            name="image_type",
            description="reduced: total flux of the star on the original images, the usual choice for a "
            "variable star. difference: flux on the image minus the flux in the ATLAS all-sky reference "
            "(the \"wallpaper\", rebuilt about once a year), not against comparison stars; it can be "
            "negative and can jump when the wallpaper is replaced. The usual choice for a transient or a "
            "star in a crowded field.",
            choices=("reduced", "difference"),
            required=True,
        ),
    )
    service_url = f"{config.BASE_URL}/"
    supports_delete = True
    requires_credentials = True
    credential_fields = (CredentialField("token", "ATLAS token", secret=True, env="ATLAS_TOKEN"),)
    # Space: "we are robotically surveying the whole sky" (home page, BASE_URL, read 2026-12-25).
    # Time: "ATLAS achieved first light in June 2015" (Tonry et al. 2018, PASP 130, 064505, section 1;
    # arXiv:1802.00879v2); rounded outward to 2015-06-01, MJD 57174; ongoing. The server pages give no
    # start of the archive ("the full history of ATLAS survey").
    coverage = MissionCoverage(
        spatial=ALL_SKY_MOC,
        temporal=((57174.0, ONGOING_MJD_END),),
        spectral=config.SPECTRAL_J,
        waveband=WAVEBAND_OPTICAL,
    )
    credentials_description = (
        f"Register at {config.BASE_URL}/ (one account per person) and copy your token from "
        f"{config.BASE_URL}/apitoken/."
    )

    def submit_request(self, request: ForcedRequest, login: dict[str, str]) -> str:
        """Sends one task. See the base class."""
        position = request.position
        start = request.time_start_mjd
        fields = {
            "ra": position.ra_deg,
            "dec": position.dec_deg,
            "use_reduced": request.options["image_type"] == "reduced",
            "send_email": False,
            "mjd_min": config.WHOLE_HISTORY_MJD if start is None else start,
        }
        if request.time_end_mjd is not None:
            fields["mjd_max"] = request.time_end_mjd
        if position.has_proper_motion:
            if round(position.epoch, 1) != position.epoch:
                raise ValueError(
                    f"{self.display_name}: ATLAS takes the epoch with one decimal, and "
                    f"{position.epoch} would be rounded. Give the position at such an epoch, for example "
                    "2000.0."
                )
            fields["radec_epoch_year"] = f"{position.epoch:.1f}"
            fields["propermotion_ra"] = position.pm_ra_masyr
            fields["propermotion_dec"] = position.pm_dec_masyr
        return client.send_task(fields, _token(login))

    def task_status(self, ticket: Ticket, login: dict[str, str]) -> TaskStatus:
        """Asks for the state of a task. See the base class."""
        return _status(client.read_task(_number(ticket), _token(login)))

    def task_result(self, ticket: Ticket, login: dict[str, str]) -> ForcedResult:
        """Downloads the result and writes one VOTable per filter. See the base class."""
        token, request = _token(login), ticket.request
        task = client.read_task(_number(ticket), token)
        state = _status(task)
        if state.state is not TaskState.FINISHED:
            raise ValueError(f"{self.display_name}: no result, the task is {state.state.value}.")
        if task.get("error_msg"):  # only NO_DATA_MESSAGE gets here
            return ForcedResult((), (state.message,))
        rows = parse_result(client.read_result(task["result_url"], token), task["result_url"])
        if not len(rows):
            raise ProviderResponseFormatError(
                f"{self.display_name}: the result has no rows.", url=task["result_url"]
            )
        present = dict.fromkeys(str(code) for code in rows["F"])
        order = sorted(present, key=lambda code: (list(config.FILTERS) + [code]).index(code))
        notes = [
            f"No points in the filter {filter_of(code).name}."
            for code in config.MAIN_FILTERS
            if code not in present
        ]
        notes += [
            f"lc_discovery does not know the ATLAS filter {code}; its file has no filter identifier."
            for code in order
            if code not in config.FILTERS
        ]
        curves = tuple(issue_votable(code, rows[rows["F"] == code], request) for code in order)
        return ForcedResult(curves, tuple(notes))

    def delete_task(self, ticket: Ticket, login: dict[str, str]) -> None:
        """Deletes a task at the server. See the base class."""
        client.delete_task(_number(ticket), _token(login))


def _token(login: dict[str, str]) -> str:
    """Returns the token of the caller.

    Args:
        login (dict[str, str]): Login of the caller.

    Returns:
        str: The token.

    Raises:
        CredentialsRejectedError: When it has characters that an HTTP header cannot hold. The
            error of ``requests`` would repeat the token.
    """
    token = login["token"]
    if not all("!" <= character <= "~" for character in token):
        raise CredentialsRejectedError(
            f"{config.DISPLAY_NAME}: this is not a token; it has a space or a character that no token has.",
            url=f"{config.BASE_URL}/apitoken/",
        )
    return token


def _number(ticket: Ticket) -> str:
    """Returns the task number, which every task of ATLAS has.

    Args:
        ticket (Ticket): Contents of the ticket.

    Returns:
        str: Number of the task.

    Raises:
        ValueError: When the ticket has none.
    """
    if not ticket.task_id:
        raise ValueError(f"{config.DISPLAY_NAME}: the ticket has no task number.")
    return ticket.task_id


def _status(task: dict | None) -> TaskStatus:
    """Translates the fields of the server.

    Args:
        task (dict or None): Answer of ``client.read_task``.

    Returns:
        TaskStatus: State and message.
    """
    if task is None:
        return TaskStatus(TaskState.UNKNOWN, "ATLAS has no such task; perhaps it was deleted.")
    error = task.get("error_msg")
    if task.get("finishtimestamp"):
        if error == config.NO_DATA_MESSAGE:
            return TaskStatus(
                TaskState.FINISHED, "ATLAS has no data at this position and time (No data returned)."
            )
        if error:
            return TaskStatus(TaskState.FAILED, str(error))
        if not task.get("result_url"):
            return TaskStatus(TaskState.FAILED, "ATLAS finished the task but has no result file.")
        return TaskStatus(TaskState.FINISHED, f"Finished at {task['finishtimestamp']}.")
    if task.get("starttimestamp"):
        return TaskStatus(TaskState.RUNNING, f"Started at {task['starttimestamp']}.")
    place = task.get("queuepos")
    return TaskStatus(
        TaskState.WAITING,
        "" if place is None
        else f"ATLAS gives queue position {place}; this can change quickly and does not tell the "
        "waiting time.",
    )
