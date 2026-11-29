"""KIC and EPIC identifiers for Kepler and K2 archive discovery.

The ``KIC`` or ``EPIC`` prefix is required. A bare integer is not accepted, as Lightkurve
itself advises: the same number may be a KIC, an EPIC or a TIC. The number after the prefix
is checked against the ranges Lightkurve uses.
"""

from __future__ import annotations

import logging
import re

from lc_discovery.base import MissionArchiveMatch
from lc_discovery.providers.kepler_k2 import config
from lc_discovery.simbad import SimbadResolveResult

logger = logging.getLogger(__name__)

_PREFIX_PATTERN = re.compile(r"^\s*(KIC|EPIC)\s*:?\s*(\d+)\s*$", re.IGNORECASE)
_MAST_TARGET_PATTERN = re.compile(r"^\s*(kplr|ktwo)\s*(\d+)\s*$", re.IGNORECASE)


def _check_range(mission: str, number: int) -> None:
    """Checks a KIC or EPIC number against the Lightkurve ranges.

    Args:
        mission (str): ``Kepler`` or ``K2``.
        number (int): KIC or EPIC number.

    Raises:
        ValueError: When the number is outside the valid range of its catalogue.
    """
    if mission == config.MISSION_KEPLER:
        low, high = config.KIC_MIN, config.KIC_MAX
    else:
        low, high = config.EPIC_MIN, config.EPIC_MAX
    if not low <= number <= high:
        raise ValueError(
            f"{config.DISPLAY_NAME}: {config.format_archive_name(mission, number)} is outside the "
            f"valid range {low} to {high} (the range Lightkurve uses)."
        )


def parse_archive_id(text: str | None) -> tuple[str, int] | None:
    """Parses a ``KIC`` or ``EPIC`` identifier.

    Accepts ``KIC 11904151``, ``KIC:11904151``, ``EPIC 210437941`` and the same without
    spaces. A bare integer is not accepted.

    Args:
        text (str, optional): Raw identifier.

    Returns:
        tuple or None: ``(mission, number)`` with mission ``Kepler`` or ``K2``, or ``None``
        when the text is not a KIC or EPIC identifier.

    Raises:
        ValueError: When the prefix is present but the number is outside the valid range.
    """
    if text is None:
        return None
    match = _PREFIX_PATTERN.match(str(text))
    if match is None:
        return None
    mission = (
        config.MISSION_KEPLER if match.group(1).upper() == config.KIC_PREFIX else config.MISSION_K2
    )
    number = int(match.group(2))
    _check_range(mission, number)
    return mission, number


def parse_mast_target_name(text: str | None) -> tuple[str, int] | None:
    """Parses a MAST ``target_name`` such as ``kplr011904151`` or ``ktwo210437941``.

    Args:
        text (str, optional): MAST target name.

    Returns:
        tuple or None: ``(mission, number)``, or ``None`` when the name is neither (for
        example a Gaia DR3 name of a background product).
    """
    if text is None:
        return None
    match = _MAST_TARGET_PATTERN.match(str(text))
    if match is None:
        return None
    mission = (
        config.MISSION_KEPLER
        if match.group(1).lower() == config.MAST_KEPLER_TARGET_PREFIX
        else config.MISSION_K2
    )
    return mission, int(match.group(2))


def mission_archive_match(mission: str, number: int) -> MissionArchiveMatch:
    """Builds a provider archive match for a KIC or EPIC.

    Args:
        mission (str): ``Kepler`` or ``K2``.
        number (int): KIC or EPIC number.

    Returns:
        MissionArchiveMatch: Match payload; ``archive_id`` keeps the prefix.
    """
    label = config.format_archive_name(mission, number)
    return MissionArchiveMatch(
        archive_id=label,
        match_kind="kic" if mission == config.MISSION_KEPLER else "epic",
        matched_label=label,
    )


def pick_archive_id_from_simbad(simbad_result: SimbadResolveResult) -> MissionArchiveMatch | None:
    """Selects a KIC or EPIC from Simbad cross-identifiers.

    An alias with the right prefix but a number outside the valid range is skipped and
    logged as a warning.

    Args:
        simbad_result (SimbadResolveResult): Shared Simbad resolve payload.

    Returns:
        MissionArchiveMatch or None: First valid KIC or EPIC, or ``None``.
    """
    for identifier in simbad_result.identifiers:
        try:
            parsed = parse_archive_id(identifier)
        except ValueError as exc:
            logger.warning("%s Simbad alias skipped: %s", config.DISPLAY_NAME, exc)
            continue
        if parsed is not None:
            return mission_archive_match(*parsed)
    return None
