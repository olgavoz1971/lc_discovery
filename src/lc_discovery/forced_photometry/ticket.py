"""Ticket of a forced photometry task.

A ticket is a JSON text with the service, the task id of the service, the time
of the request and the request itself. The request is inside because this
package stores nothing, and the issued files must say what was asked for. A
ticket never holds a credential.
"""

from __future__ import annotations

import json
from dataclasses import asdict

from lc_discovery.forced_photometry.base import ForcedPosition, ForcedRequest, Ticket

TICKET_VERSION = 1


def encode_ticket(ticket: Ticket) -> str:
    """Writes a ticket as text.

    Args:
        ticket (Ticket): Contents.

    Returns:
        str: JSON text.
    """
    document = {"ticket": "forced_photometry", "v": TICKET_VERSION, **asdict(ticket)}
    return json.dumps(document, sort_keys=True, separators=(",", ":"))


def decode_ticket(text: str) -> Ticket:
    """Reads a ticket.

    Args:
        text (str): Text from ``submit``.

    Returns:
        Ticket: Contents.

    Raises:
        ValueError: When the text is not a ticket of this version.
    """
    try:
        document = json.loads(text)
    except (TypeError, ValueError) as exc:
        raise ValueError("This is not a forced photometry ticket.") from exc
    if not isinstance(document, dict) or document.pop("ticket", None) != "forced_photometry":
        raise ValueError("This is not a forced photometry ticket.")
    version = document.pop("v", None)
    if version != TICKET_VERSION:
        raise ValueError(f"Unsupported forced photometry ticket version: {version!r}.")
    try:
        request = dict(document.pop("request"))
        position = ForcedPosition(**request.pop("position"))
        return Ticket(request=ForcedRequest(position=position, **request), **document)
    except (KeyError, TypeError) as exc:
        raise ValueError("The forced photometry ticket is incomplete or damaged.") from exc
