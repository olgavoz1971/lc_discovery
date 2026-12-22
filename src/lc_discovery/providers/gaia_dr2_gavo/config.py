"""Configuration and ADQL 2.1 templates for the Gaia DR2 plugin (GAVO TAP)."""

from __future__ import annotations

import re

from lc_discovery.tap.adql import adql_top_limit_clause
from lc_discovery.tap.dialect import TapQueryDialect

PROVIDER_ID = "gaia_dr2_gavo"
DISPLAY_NAME = "Gaia DR2 (GAVO)"
TAP_URL = "https://dc.g-vo.org/tap"
TAP_QUERY_DIALECT = TapQueryDialect.ADQL_2_1
# One row per source and band (Gaia G, Gaia BP, Gaia RP). ssa_targname is
# "Gaia DR2 <source_id>" and is indexed, as are accref and ssa_location
# (tap_schema.columns, 2026-12-22).
SSA_TABLE = "gaia.dr2_ts_ssa"
DEFAULT_SEARCH_RADIUS_ARCSEC = 5.0

SSA_SELECT_COLUMNS = (
    "accref",
    "ssa_bandpass",
    "ssa_location",
    "ssa_length",
    "ssa_targname",
    "ssa_targclass",
    "time_min",
    "time_max",
)

_DR2_PREFIX = re.compile(r"^\s*(?:Gaia\s*DR\s*2|GAIADR2)\s*([0-9]{10,22})\s*$", re.IGNORECASE)
_DIGITS = re.compile(r"^[0-9]{10,22}$")


def parse_dr2_source_id(text: str | None) -> int | None:
    """Parses a Gaia DR2 ``source_id``: ``Gaia DR2 <digits>`` or the digits alone.

    A ``Gaia DR3`` identifier is not taken: DR2 and DR3 ids of one star can differ.

    Args:
        text (str, optional): Identifier from the caller or Simbad.

    Returns:
        int or None: The DR2 source_id when recognised.
    """
    if text is None:
        return None
    candidate = str(text).strip()
    match = _DR2_PREFIX.match(candidate)
    if match:
        return int(match.group(1))
    compact = candidate.replace(" ", "")
    return int(compact) if _DIGITS.match(compact) else None


def format_dr2_name(source_id: int | str) -> str:
    """Returns ``Gaia DR2 <source_id>``, the ``ssa_targname`` of the archive."""
    return f"Gaia DR2 {source_id}"


def _time_bound_clauses(*, time_start_mjd: float | None, time_end_mjd: float | None) -> list[str]:
    """Builds optional ADQL time-window predicates in MJD (time_min, time_max)."""
    clauses: list[str] = []
    if time_start_mjd is not None:
        clauses.append(f"time_max > {float(time_start_mjd)}")
    if time_end_mjd is not None:
        clauses.append(f"time_min < {float(time_end_mjd)}")
    return clauses


def adql_catalog_cone(
    *,
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float,
    time_start_mjd: float | None = None,
    time_end_mjd: float | None = None,
    row_limit: int | None = None,
) -> str:
    """Builds ADQL 2.1 for a cone search on ``ssa_location``.

    Args:
        ra_deg (float): Cone centre right ascension in degrees.
        dec_deg (float): Cone centre declination in degrees.
        radius_arcsec (float): Cone radius in arcseconds.
        time_start_mjd (float, optional): Lower time bound in MJD.
        time_end_mjd (float, optional): Upper time bound in MJD.
        row_limit (int, optional): Maximum number of rows (``SELECT TOP``).

    Returns:
        str: Complete ADQL query string.
    """
    radius_deg = float(radius_arcsec) / 3600.0
    predicates = [
        f"1 = CONTAINS(ssa_location, CIRCLE({float(ra_deg)}, {float(dec_deg)}, {radius_deg}))",
        *_time_bound_clauses(time_start_mjd=time_start_mjd, time_end_mjd=time_end_mjd),
    ]
    top = adql_top_limit_clause(row_limit)
    return f"SELECT {top}{', '.join(SSA_SELECT_COLUMNS)} FROM {SSA_TABLE} WHERE {' AND '.join(predicates)}"


def adql_by_source_id(
    source_id: int,
    *,
    time_start_mjd: float | None = None,
    time_end_mjd: float | None = None,
) -> str:
    """Builds ADQL 2.1 for the light curves of one Gaia DR2 source (by ``ssa_targname``).

    Args:
        source_id (int): Gaia DR2 source_id.
        time_start_mjd (float, optional): Lower time bound in MJD.
        time_end_mjd (float, optional): Upper time bound in MJD.

    Returns:
        str: Complete ADQL query string.
    """
    predicates = [
        f"ssa_targname = '{format_dr2_name(int(source_id))}'",
        *_time_bound_clauses(time_start_mjd=time_start_mjd, time_end_mjd=time_end_mjd),
    ]
    return f"SELECT {', '.join(SSA_SELECT_COLUMNS)} FROM {SSA_TABLE} WHERE {' AND '.join(predicates)}"


# Reference magnitude of the flux calibration we write, by the archive's filterIdentifier.
# These are the values with which GAVO's phot was calculated from flux: in every row of
# the files checked (source 1866721434011386240, 2026-12-22) phot + 2.5 log10(flux) is
# 25.6884 (G), 25.3514 (BP), 24.7619 (RP). Kept rounded as GAVO has them, the user's
# decision. ESA's values with all digits: GaiaDR2_ZeroPoints.dat (VEGAMAG) in the zip
# "Gaia DR2 passbands and zero points used for the magnitudes published in Gaia DR2",
# https://www.cosmos.esa.int/web/gaia/iow_20180316 (Evans et al. 2018).
ESA_ZERO_POINTS_PAGE = "https://www.cosmos.esa.int/web/gaia/iow_20180316"
REFERENCE_MAGNITUDE = {
    "GAIA/GAIA2.G": ("25.6884", "25.6883657251"),
    "GAIA/GAIA2.Gbp": ("25.3514", "25.3513881707"),
    "GAIA/GAIA2.Grp": ("24.7619", "24.7619199882"),
}
