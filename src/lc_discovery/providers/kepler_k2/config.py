"""Configuration for the Kepler and K2 MAST/Lightkurve archive lightcurve provider."""

from __future__ import annotations

from lc_discovery.catalog_schema import CatalogExtraColumn
from lc_discovery.epoch import JD_TO_MJD

PROVIDER_ID = "kepler_k2"
DISPLAY_NAME = "Kepler/K2 archive"
EXPORT_PROFILE = PROVIDER_ID

MISSION_KEPLER = "Kepler"
MISSION_K2 = "K2"

MAX_DISCOVERY_CATALOG_ROWS = 500
# 10 arcmin.
MAX_DISCOVERY_SEARCH_RADIUS_DEG = 10.0 / 60.0

# Valid number ranges, copied from ``lightkurve.search_lightcurve`` (lightkurve/search.py), which
# reads a bare integer as a KIC below 13161030 and as an EPIC between 200000000 and 252090718.
KIC_MIN = 1
KIC_MAX = 13161029
EPIC_MIN = 200000001
EPIC_MAX = 252090717

KIC_PREFIX = "KIC"
EPIC_PREFIX = "EPIC"
# MAST ``target_name`` prefixes: ``kplr011904151`` (Kepler), ``ktwo210437941`` (K2).
MAST_KEPLER_TARGET_PREFIX = "kplr"
MAST_K2_TARGET_PREFIX = "ktwo"

KEPLER_TIMESCALE = "TDB"
KEPLER_REFPOSITION = "BARYCENTER"
# Lightkurve TIME is BKJD = JD - 2454833 (FITS TUNIT "BJD - 2454833"). Issued time is MJD.
KEPLER_BKJD_OFFSET = 2454833.0
ISSUED_TIMEORIGIN = JD_TO_MJD

FACILITY_NAME = "Kepler"
INSTRUMENT_NAME = "Kepler"

# SVO Filter Profile Service record Kepler/Kepler.K (checked by the maintainer).
KEPLER_FILTER_IDENTIFIER = "Kepler/Kepler.K"
KEPLER_FILTER_NAME = "Kepler"
KEPLER_EFFECTIVE_WAVELENGTH_ANGSTROM = 5978.1376050303
# The SVO record gives the magnitude system Vega. Brown et al. (2011) describe Kp as AB-based and
# not exactly AB (docs/providers/kepler_k2.md, section 3.3). The SVO value is written.
KEPLER_MAG_SYS = "Vega"

# Approximate magnitude zero points for flux in electrons per second (flux zero point 1 e-/s).
# They are NOT a calibration issued by the archive. Basis and uncertainty:
# docs/providers/kepler_k2.md, section 3.2.
KEPLER_ZERO_POINT_REF_MAG = 25.1
K2_ZERO_POINT_REF_MAG = 25.3
ELECTRON_S_ZERO_POINT_FLUX = 1.0
# VOUnits 1.1 has no electron. Electrons per second are issued as "count/s", the same text on the
# columns and on the zero point (as in the TESS provider).
ELECTRON_S_ZERO_POINT_FLUX_UNIT = "count/s"

# Time coverage in whole MJD days, rounded outward (docs/providers/kepler_k2.md, section 5).
# Kepler: first MAST product t_min 54953.04 (2009-05-02); last t_max 56423.50 (2013-05-11, a few
# days after the end of the prime mission quoted on the Kepler data-products page, 2013-05-08).
# K2: campaign 0 t_min 56728.01 (2014-03-08) to campaign 19 t_max 58387.02 (2018-09-26), both from
# MAST. The engineering test of February 2014 has no K2 pipeline product on MAST.
KEPLER_TIME_COVERAGE_MJD = (54953.0, 56424.0)
K2_TIME_COVERAGE_MJD = (56728.0, 58388.0)

FIELD_MISSION = "mission"
FIELD_SEGMENT = "segment"
FIELD_PART = "part"
FIELD_EXP = "exp"
FIELD_AUTHOR = "author"
CATALOG_EXTRA_COLUMNS: tuple[CatalogExtraColumn, ...] = (
    CatalogExtraColumn(field=FIELD_MISSION, header="Mission", width=64),
    CatalogExtraColumn(field=FIELD_SEGMENT, header="Quarter/Campaign", width=96),
    CatalogExtraColumn(field=FIELD_PART, header="Part", width=48),
    CatalogExtraColumn(field=FIELD_EXP, header="Exp", width=56),
    CatalogExtraColumn(field=FIELD_AUTHOR, header="Author", width=76),
)

# Authors of the reviewed registry that are read through the generic unknown-author path are
# not listed here; see columns.py.


def zero_point_ref_mag(mission: str) -> float:
    """Returns the approximate magnitude zero point of a mission.

    Args:
        mission (str): ``Kepler`` or ``K2``.

    Returns:
        float: Zero point magnitude for flux in electrons per second.

    Raises:
        ValueError: When the mission is neither Kepler nor K2.
    """
    if mission == MISSION_KEPLER:
        return KEPLER_ZERO_POINT_REF_MAG
    if mission == MISSION_K2:
        return K2_ZERO_POINT_REF_MAG
    raise ValueError(f"{DISPLAY_NAME}: unknown mission {mission!r}.")


def bkjd_to_mjd(bkjd: float) -> float:
    """Converts Lightkurve BKJD to Modified Julian Date.

    Args:
        bkjd (float): Barycentric Kepler Julian Date (JD - 2454833).

    Returns:
        float: MJD = BKJD + 2454833 - 2400000.5.
    """
    return float(bkjd) + KEPLER_BKJD_OFFSET - ISSUED_TIMEORIGIN


def effective_wavelength_m() -> float:
    """Returns the Kepler passband effective wavelength in metres.

    Returns:
        float: Effective wavelength from the SVO record, in metres.
    """
    return KEPLER_EFFECTIVE_WAVELENGTH_ANGSTROM * 1e-10


def format_archive_name(mission: str, number: int | str) -> str:
    """Returns the catalogue label of a target.

    Args:
        mission (str): ``Kepler`` or ``K2``.
        number (int or str): KIC or EPIC number.

    Returns:
        str: Label such as ``KIC 11904151`` or ``EPIC 210437941``.

    Raises:
        ValueError: When the mission is unknown.
    """
    if mission == MISSION_KEPLER:
        return f"{KIC_PREFIX} {int(number)}"
    if mission == MISSION_K2:
        return f"{EPIC_PREFIX} {int(number)}"
    raise ValueError(f"{DISPLAY_NAME}: unknown mission {mission!r}.")


def format_segment_cell(mission: str, segment: int) -> str:
    """Formats the Quarter/Campaign catalogue cell.

    Args:
        mission (str): ``Kepler`` or ``K2``.
        segment (int): Quarter (Kepler) or campaign (K2) number.

    Returns:
        str: ``Q4`` for Kepler or ``C4`` for K2.
    """
    return f"{'Q' if mission == MISSION_KEPLER else 'C'}{int(segment)}"


def format_exp_cell(exptime: float) -> str:
    """Formats the Exp catalogue cell.

    Args:
        exptime (float): MAST cadence in seconds.

    Returns:
        str: Short cadence such as ``1800s``.
    """
    return f"{float(exptime):g}s"
