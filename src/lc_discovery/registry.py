"""Mission provider registry for Lightcurve Discovery."""

from __future__ import annotations

import logging

from lc_discovery.base import MissionDescriptor, MissionLightcurveProvider
from lc_discovery.providers.aavso_aid import AavsoAidProvider
from lc_discovery.providers.asas3 import Asas3Provider
from lc_discovery.providers.asassn import AsassnProvider
from lc_discovery.providers.bgds_dr2 import BgdsDr2Provider
from lc_discovery.providers.fram import FramProvider
from lc_discovery.providers.gaia_dr2_gavo import GaiaDr2GavoProvider
from lc_discovery.providers.gaia_dr3_ari import GaiaDr3AriProvider
from lc_discovery.providers.gaia_dr3_aip import GaiaDr3AipProvider
from lc_discovery.providers.gaia_dr3_veb import GaiaDr3VebProvider
from lc_discovery.providers.gaia_dr4_esac import GaiaDr4EsacProvider
from lc_discovery.providers.hipparcos import HipparcosProvider
from lc_discovery.providers.kepler_k2 import KeplerK2Provider
from lc_discovery.providers.mmt9 import Mmt9Provider
from lc_discovery.providers.ngts_dr2 import NgtsDr2Provider
from lc_discovery.providers.ogle_ocvs import OgleOcvsProvider
from lc_discovery.providers.panstarrs1_dr2 import Panstarrs1Dr2Provider
from lc_discovery.providers.personal_ts import PersonalTsProvider
from lc_discovery.providers.superwasp_dr1 import SuperWaspDr1Provider
from lc_discovery.providers.tess import TessProvider
from lc_discovery.providers.upjs_ts import UpjsTsProvider
from lc_discovery.providers.ztf import ZtfDr24Provider

logger = logging.getLogger(__name__)

PROVIDERS: dict[str, MissionLightcurveProvider] = {
    AavsoAidProvider.mission_id: AavsoAidProvider(),
    Asas3Provider.mission_id: Asas3Provider(),
    AsassnProvider.mission_id: AsassnProvider(),
    BgdsDr2Provider.mission_id: BgdsDr2Provider(),
    FramProvider.mission_id: FramProvider(),
    GaiaDr2GavoProvider.mission_id: GaiaDr2GavoProvider(),
    GaiaDr3AriProvider.mission_id: GaiaDr3AriProvider(),
    GaiaDr3AipProvider.mission_id: GaiaDr3AipProvider(),
    GaiaDr3VebProvider.mission_id: GaiaDr3VebProvider(),
    GaiaDr4EsacProvider.mission_id: GaiaDr4EsacProvider(),
    HipparcosProvider.mission_id: HipparcosProvider(),
    KeplerK2Provider.mission_id: KeplerK2Provider(),
    Mmt9Provider.mission_id: Mmt9Provider(),
    NgtsDr2Provider.mission_id: NgtsDr2Provider(),
    OgleOcvsProvider.mission_id: OgleOcvsProvider(),
    PersonalTsProvider.mission_id: PersonalTsProvider(),
    SuperWaspDr1Provider.mission_id: SuperWaspDr1Provider(),
    TessProvider.mission_id: TessProvider(),
    UpjsTsProvider.mission_id: UpjsTsProvider(),
    ZtfDr24Provider.mission_id: ZtfDr24Provider(),
    Panstarrs1Dr2Provider.mission_id: Panstarrs1Dr2Provider(),
}


def get_provider(mission_id: str) -> MissionLightcurveProvider:
    """Returns a registered mission provider instance.

    Args:
        mission_id (str): Mission slug from the caller or catalog ``lc_key``.

    Returns:
        MissionLightcurveProvider: Provider for the requested mission.

    Raises:
        ValueError: If ``mission_id`` is unknown.
    """
    provider = PROVIDERS.get(mission_id)
    if provider is None:
        known = ", ".join(sorted(PROVIDERS)) or "(none)"
        raise ValueError(f"Unknown mission '{mission_id}'. Registered missions: {known}.")
    return provider


def get_visible_provider(mission_id: str) -> MissionLightcurveProvider:
    """Returns a registered mission provider that is not hidden.

    The public search and fetch calls use this, so a hidden mission cannot be
    queried through them. ``get_provider`` still returns hidden missions (for
    tests and maintenance).

    Args:
        mission_id (str): Mission slug from the caller or catalog ``lc_key``.

    Returns:
        MissionLightcurveProvider: Provider for the requested mission.

    Raises:
        ValueError: If ``mission_id`` is unknown or the mission is hidden; the
            message for a hidden mission gives its ``hidden_reason``.
    """
    provider = get_provider(mission_id)
    if provider.hidden:
        raise ValueError(f"Mission '{mission_id}' is hidden. {provider.hidden_reason}")
    return provider


def validate_mission_groups(descriptors: list[MissionDescriptor]) -> None:
    """Checks the data-group declarations of all missions together.

    Rules: within a group the ``group_rank`` of the non-subset members is
    unique, and a subset needs at least one non-subset member in its group.

    Args:
        descriptors (list[MissionDescriptor]): Descriptors of all missions.

    Raises:
        ValueError: When a rule is broken; the message names the group and
            the missions.
    """
    groups: dict[str, list[MissionDescriptor]] = {}
    for item in descriptors:
        groups.setdefault(item.data_group, []).append(item)
    for group, members in groups.items():
        full = [m for m in members if not m.is_subset]
        subsets = [m for m in members if m.is_subset]
        if subsets and not full:
            names = ", ".join(m.mission_id for m in subsets)
            raise ValueError(
                f"Data group '{group}': subset mission(s) {names} have no non-subset "
                "member in the same group."
            )
        seen: dict[int, str] = {}
        for member in full:
            if member.group_rank in seen:
                raise ValueError(
                    f"Data group '{group}': missions '{seen[member.group_rank]}' and "
                    f"'{member.mission_id}' have the same group_rank {member.group_rank}."
                )
            seen[member.group_rank] = member.mission_id


def list_missions(*, include_hidden: bool = False) -> list[MissionDescriptor]:
    """Lists registered missions.

    The data groups are checked over all registered missions, hidden ones
    included, so hiding a mission never breaks a subset's group.

    Args:
        include_hidden (bool): Also list hidden missions (their descriptors
            carry ``hidden=True`` and the ``hidden_reason``). Default False.

    Returns:
        list[MissionDescriptor]: Sorted mission metadata entries.

    Raises:
        ValueError: When a provider misses a mandatory attribute or the data
            groups are inconsistent.
    """
    descriptors = [provider.descriptor() for provider in PROVIDERS.values()]
    validate_mission_groups(descriptors)
    if not include_hidden:
        descriptors = [item for item in descriptors if not item.hidden]
    return sorted(descriptors, key=lambda item: item.display_name.lower())
