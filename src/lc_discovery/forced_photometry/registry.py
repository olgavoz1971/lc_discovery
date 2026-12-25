"""Registered forced photometry services, separate from the archive missions."""

from __future__ import annotations

from lc_discovery.forced_photometry.atlas import AtlasService
from lc_discovery.forced_photometry.base import ForcedPhotometryService
from lc_discovery.forced_photometry.ztf import ZtfForcedService

SERVICES: dict[str, ForcedPhotometryService] = {
    AtlasService.service_id: AtlasService(),
    ZtfForcedService.service_id: ZtfForcedService(),
}


def get_service(service_id: str) -> ForcedPhotometryService:
    """Returns a registered service.

    Args:
        service_id (str): Service slug.

    Returns:
        ForcedPhotometryService: The plugin.

    Raises:
        ValueError: When the service is unknown.
    """
    service = SERVICES.get(service_id)
    if service is None:
        known = ", ".join(sorted(SERVICES)) or "(none)"
        raise ValueError(
            f"Unknown forced photometry service '{service_id}'. Registered services: {known}."
        )
    return service
