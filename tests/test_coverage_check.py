"""Tests for the coverage check: the three answers and open time limits."""

from __future__ import annotations

import pytest

pytest.importorskip("mocpy")

from lc_discovery.coverage import ONGOING_MJD_END, MissionCoverage  # noqa: E402
from lc_discovery.coverage_check import (  # noqa: E402
    COVERAGE_INSIDE,
    COVERAGE_OUTSIDE,
    COVERAGE_UNKNOWN,
    check_coverage,
    moc_to_json,
)

# HEALPix order 0, cells 0-3: the northern cap (dec above about +41.8 deg).
NORTH = MissionCoverage(spatial="0/0-3", temporal=((58000.0, ONGOING_MJD_END),), spectral=None, waveband=None)


def test_any_excluding_dimension_wins_then_unknown_then_inside():
    """Sky or time outside gives outside; a missing declaration gives unknown; open time limits."""
    assert check_coverage(NORTH, 10.0, -30.0).status == COVERAGE_OUTSIDE
    assert check_coverage(NORTH, 10.0, 70.0, 50000.0, 51000.0).status == COVERAGE_OUTSIDE
    assert check_coverage(NORTH, 10.0, 70.0, None, 58000.0).status == COVERAGE_INSIDE
    assert check_coverage(NORTH, 10.0, 70.0).status == COVERAGE_INSIDE
    no_time = MissionCoverage(spatial="0/0-3", temporal=None, spectral=None, waveband=None)
    assert check_coverage(no_time, 10.0, 70.0).status == COVERAGE_INSIDE
    assert check_coverage(no_time, 10.0, 70.0, 59000.0, None).status == COVERAGE_UNKNOWN
    assert check_coverage(no_time, 10.0, -30.0, 59000.0, None).status == COVERAGE_OUTSIDE
    assert check_coverage(None, 10.0, 70.0).status == COVERAGE_UNKNOWN


def test_moc_to_json_gives_the_cells_by_order():
    """The JSON form of a MOC: order as text, cell numbers as a list."""
    assert moc_to_json("0/0-3") == {"0": [0, 1, 2, 3]}
