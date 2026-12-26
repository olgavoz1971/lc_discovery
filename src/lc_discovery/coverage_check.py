"""Which missions may hold data at a sky position and in a time interval.

A rough first look, made from the coverage each mission declares
(``MissionCoverage``): only the position itself is tested against the MOC, not a
search cone, and no archive is asked. "inside" means the mission may have data
there, not that it has the star. "outside" is certain only as far as the declared
coverage is right.

``moc_to_json`` gives the same coverage as JSON for a sky map.

Needs ``mocpy`` (extra ``coverage``): pip install lc_discovery[coverage]
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from lc_discovery.coverage import ONGOING_MJD_END, MissionCoverage

COVERAGE_INSIDE = "inside"
"""The position, and the time interval when given, are inside the declared coverage."""
COVERAGE_OUTSIDE = "outside"
"""The position or the time interval is outside the declared coverage."""
COVERAGE_UNKNOWN = "unknown"
"""Nothing excludes the request, but the mission does not declare a coverage it needs."""


@dataclass(frozen=True)
class CoverageVerdict:
    """The answer for one mission.

    Attributes:
        status (str): ``COVERAGE_INSIDE``, ``COVERAGE_OUTSIDE`` or ``COVERAGE_UNKNOWN``.
        reason (str): One short sentence for a person.
    """

    status: str
    reason: str


def _moc_class():
    """Returns ``mocpy.MOC``.

    Raises:
        ImportError: When ``mocpy`` is not installed.
    """
    try:
        from mocpy import MOC
    except ImportError as exc:
        raise ImportError(
            "The coverage check and the coverage maps need mocpy: pip install lc_discovery[coverage]"
        ) from exc
    return MOC


@lru_cache(maxsize=64)
def _moc(spatial: str):
    """Parses an ASCII MOC once.

    Raises:
        ImportError: When ``mocpy`` is not installed.
    """
    return _moc_class().from_string(spatial)


def moc_to_json(spatial: str) -> dict:
    """Converts a declared spatial coverage to the JSON form of IVOA MOC 2.0, for a sky map.

    Aladin Lite reads this form (``A.MOCFromJSON``).

    Args:
        spatial (str): IVOA MOC in the ASCII serialisation, ICRS
            (``MissionCoverage.spatial``).

    Returns:
        dict: Order (as text) to a list of NESTED HEALPix cell numbers. A new dict
        on every call.

    Raises:
        ImportError: When ``mocpy`` is not installed.
    """
    return _moc_class().from_string(spatial).serialize(format="json")


def _position_in_moc(spatial: str, ra_deg: float, dec_deg: float) -> bool:
    """Tells whether the position falls in a cell of the MOC."""
    import astropy.units as u

    return bool(_moc(spatial).contains_lonlat(lon=ra_deg * u.deg, lat=dec_deg * u.deg)[0])


def _span_text(temporal: tuple[tuple[float, float], ...]) -> str:
    """The whole time span of the mission, for the reason text."""
    start = min(a for a, _ in temporal)
    end = max(b for _, b in temporal)
    end_text = "ongoing" if end >= ONGOING_MJD_END else f"{end:g}"
    return f"MJD {start:g} to {end_text}"


def _time_overlaps(
    temporal: tuple[tuple[float, float], ...], time_start_mjd: float | None, time_end_mjd: float | None
) -> bool:
    """Tells whether the requested interval (open where ``None``) meets one of the intervals."""
    low = float("-inf") if time_start_mjd is None else float(time_start_mjd)
    high = float("inf") if time_end_mjd is None else float(time_end_mjd)
    return any(start <= high and end >= low for start, end in temporal)


def check_coverage(
    coverage: MissionCoverage | None,
    ra_deg: float,
    dec_deg: float,
    time_start_mjd: float | None = None,
    time_end_mjd: float | None = None,
) -> CoverageVerdict:
    """Compares one position and time interval with a mission's declared coverage.

    Any declared dimension that excludes the request gives ``outside``. Otherwise a
    dimension the mission does not declare gives ``unknown``. Without a time interval
    only the sky is compared.

    Args:
        coverage (MissionCoverage, optional): The mission's coverage; ``None`` is unknown.
        ra_deg (float): ICRS right ascension, degrees.
        dec_deg (float): ICRS declination, degrees.
        time_start_mjd (float, optional): Start of the requested interval, MJD.
        time_end_mjd (float, optional): End of the requested interval, MJD.

    Returns:
        CoverageVerdict: Status and reason.

    Raises:
        ImportError: When ``mocpy`` is not installed.
    """
    spatial = None if coverage is None else coverage.spatial
    temporal = None if coverage is None else coverage.temporal
    time_asked = time_start_mjd is not None or time_end_mjd is not None
    excluded, unknown = [], []
    if spatial is None:
        unknown.append("its sky coverage is not given")
    elif not _position_in_moc(spatial, ra_deg, dec_deg):
        excluded.append("the position is outside its sky coverage")
    if time_asked:
        if temporal is None:
            unknown.append("its time coverage is not given")
        elif not _time_overlaps(temporal, time_start_mjd, time_end_mjd):
            excluded.append(f"its data cover {_span_text(temporal)}, not the requested time")
    if excluded:
        return CoverageVerdict(COVERAGE_OUTSIDE, "No data here: " + "; ".join(excluded) + ".")
    if unknown:
        return CoverageVerdict(COVERAGE_UNKNOWN, "Cannot tell: " + "; ".join(unknown) + ".")
    what = "the position and the requested time are" if time_asked else "the position is"
    return CoverageVerdict(
        COVERAGE_INSIDE, f"May have data: {what} inside its coverage (not a check for the star)."
    )


def coverage_at(
    ra_deg: float,
    dec_deg: float,
    time_start_mjd: float | None = None,
    time_end_mjd: float | None = None,
) -> dict[str, CoverageVerdict]:
    """Checks every listed mission against one position and time interval.

    Args:
        ra_deg (float): ICRS right ascension, degrees.
        dec_deg (float): ICRS declination, degrees.
        time_start_mjd (float, optional): Start of the requested interval, MJD.
        time_end_mjd (float, optional): End of the requested interval, MJD.

    Returns:
        dict: ``mission_id`` to ``CoverageVerdict``, in the order of ``list_missions``.

    Raises:
        ImportError: When ``mocpy`` is not installed.
    """
    from lc_discovery.registry import list_missions

    return {
        mission.mission_id: check_coverage(
            mission.coverage, ra_deg, dec_deg, time_start_mjd, time_end_mjd
        )
        for mission in list_missions()
    }
