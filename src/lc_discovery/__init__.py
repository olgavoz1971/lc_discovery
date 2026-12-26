"""Multi-mission lightcurve search and fetch adapters.

Applications import ``list_missions``, ``search``, ``resolve_target``,
``archive_id_from_identifiers``, ``fetch`` and ``purge_cache``. Mission plugins are not
part of this surface.
"""

from importlib.metadata import PackageNotFoundError, version

from lc_discovery._volightcurve_line import check_volightcurve_version

try:
    _volightcurve_version = version("volightcurve")
except PackageNotFoundError:
    _volightcurve_version = None
check_volightcurve_version(_volightcurve_version)

from lc_discovery.api import (  # noqa: E402
    archive_id_from_identifiers,
    fetch,
    purge_cache,
    resolve_target,
    search,
)
from lc_discovery.base import MissionArchiveMatch
from lc_discovery.coverage import MissionCoverage
from lc_discovery.registry import list_missions

__all__ = [
    "MissionArchiveMatch",
    "MissionCoverage",
    "archive_id_from_identifiers",
    "fetch",
    "list_missions",
    "purge_cache",
    "resolve_target",
    "search",
]
