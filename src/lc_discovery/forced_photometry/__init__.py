"""Forced photometry on request: send a position, come back later for the light curves.

These services have no catalogue to search. They measure the images at the
position of the caller, which takes minutes to hours. So they are separate
from the archive missions: ``submit`` returns a ticket, ``status`` and
``result`` take that ticket. See docs/forced_photometry.md.
"""

from lc_discovery.forced_photometry.api import (
    delete,
    list_services,
    result,
    status,
    submit,
)
from lc_discovery.forced_photometry.base import (
    CredentialField,
    ForcedLightCurve,
    ForcedPosition,
    ForcedResult,
    ServiceDescriptor,
    ServiceOption,
    TaskState,
    TaskStatus,
)

__all__ = [
    "CredentialField",
    "ForcedLightCurve",
    "ForcedPosition",
    "ForcedResult",
    "ServiceDescriptor",
    "ServiceOption",
    "TaskState",
    "TaskStatus",
    "delete",
    "list_services",
    "result",
    "status",
    "submit",
]
