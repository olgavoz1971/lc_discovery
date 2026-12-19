"""Configuration and ADQL 2.1 templates for the BGDS DR2 plugin (GAVO TAP)."""

from __future__ import annotations

from lc_discovery.tap.adql import adql_top_limit_clause
from lc_discovery.tap.dialect import TapQueryDialect

PROVIDER_ID = "bgds_dr2"
DISPLAY_NAME = "BGDS DR2"
TAP_URL = "https://dc.g-vo.org/tap"
TAP_QUERY_DIALECT = TapQueryDialect.ADQL_2_1
SSA_TABLE = "bgds2.ssa_time_series"
# Median photometry matched to Gaia DR3; gdr3_id, ra and dec are indexed there,
# while gdr3_id is not indexed in SSA_TABLE (tap_schema.columns, 2026-12-19).
MATCHED_TABLE = "bgds2.matched"
# Cone around the bgds2.matched position for a Gaia DR3 id lookup. Our choice:
# the rows are kept by gdr3_id, so the radius only has to hold them. Offsets of
# 0.0 to 1.09 arcsec were seen for Gaia DR3 4159943900855578240 (2026-12-19).
ID_LOOKUP_RADIUS_ARCSEC = 5.0
DEFAULT_SEARCH_RADIUS_ARCSEC = 5.0
# Null value the data files declare for the gdr3_id and var PARAMs (<VALUES null="-1">).
PARAM_NULL = "-1"

SSA_SELECT_COLUMNS = (
    "obs_id",
    "accref",
    "ssa_bandpass",
    "ssa_location",
    "ssa_length",
    "field",
    "gdr3_id",
    "var",
    "med_mag",
    "time_min",
    "time_max",
)


def _select_clause() -> str:
    """Returns the SSA SELECT column list.

    Returns:
        str: Comma-separated column names.
    """
    return ", ".join(SSA_SELECT_COLUMNS)


def _time_bound_clauses(
    *,
    time_start_mjd: float | None,
    time_end_mjd: float | None,
) -> list[str]:
    """Builds optional ADQL time-window predicates in MJD.

    Args:
        time_start_mjd (float, optional): Lower bound in MJD.
        time_end_mjd (float, optional): Upper bound in MJD.

    Returns:
        list[str]: Zero or more ADQL predicate fragments.
    """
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
    gdr3_id: int | None = None,
    time_start_mjd: float | None = None,
    time_end_mjd: float | None = None,
    row_limit: int | None = None,
) -> str:
    """Builds ADQL 2.1 for a cone search on ``ssa_location``.

    Args:
        ra_deg (float): Cone centre right ascension in degrees.
        dec_deg (float): Cone centre declination in degrees.
        radius_arcsec (float): Cone radius in arcseconds.
        gdr3_id (int, optional): Keep only rows of this Gaia DR3 source_id.
        time_start_mjd (float, optional): Lower time bound in MJD.
        time_end_mjd (float, optional): Upper time bound in MJD.
        row_limit (int, optional): Maximum number of rows (``SELECT TOP``).

    Returns:
        str: Complete ADQL query string.
    """
    radius_deg = float(radius_arcsec) / 3600.0
    predicates = [
        f"1 = CONTAINS(ssa_location, CIRCLE({float(ra_deg)}, {float(dec_deg)}, {radius_deg}))",
    ]
    if gdr3_id is not None:
        predicates.append(f"gdr3_id = {int(gdr3_id)}")
    predicates.extend(
        _time_bound_clauses(time_start_mjd=time_start_mjd, time_end_mjd=time_end_mjd)
    )
    where = " AND ".join(predicates)
    top = adql_top_limit_clause(row_limit)
    return f"SELECT {top}{_select_clause()} FROM {SSA_TABLE} WHERE {where}"


def adql_matched_position(gdr3_id: int) -> str:
    """Builds ADQL 2.1 for the position of a Gaia DR3 source in ``bgds2.matched``.

    Args:
        gdr3_id (int): Gaia DR3 source_id.

    Returns:
        str: Complete ADQL query string.
    """
    return f"SELECT ra, dec FROM {MATCHED_TABLE} WHERE gdr3_id = {int(gdr3_id)}"


# Calibration we add to the photcal group, by the archive's filterIdentifier.
# Our choice, not GAVO's or the BGDS team's; the sources are in the texts below
# and in docs/providers/bgds_dr2.md, section 3. Bands not listed here (U, z',
# narrow bands; not seen so far) are left as the archive serves them.
PAPER_II = "Hackstein et al. 2015 (2015AN....336..590H, arXiv:1508.01701)"
PAPER_III = "Blex et al. 2026 (2026AN....34770087B, arXiv:2603.13539)"
PAPER_IV = "BGDS paper IV (arXiv:2610.38827)"
_BLAME = (
    "Calibration added by lc_discovery, not by GAVO or the BGDS team; "
    "report problems with it to lc_discovery. "
)
_PRIMED = (
    "Filter: the archive gives '{archive}'; we use {svo} (SVO Filter Profile Service) "
    "because the BGDS papers name the band {band} and give a central wavelength of "
    "{c2} nm ({paper2}, Table 1) and {c4} nm ({paper4}, Table 1), closer to the primed "
    "SDSS filter than to SDSS {plain}. {paper3}, section 5.1, says the GDS r' and i' "
    "filters differ from those of SDSS, so no SVO curve is exact. "
    "Zero point: 3631.0 Jy at 0 mag, magnitude system AB: F0 of {band} in {paper2}, "
    "Table 1 (taken there from gemini.edu), which the survey used to turn its fitted "
    "fluxes into {band} magnitudes (section 4)."
)
_LANDOLT = (
    "Filter: the archive gives '{archive}'; we use {svo} (SVO Filter Profile Service) "
    "because the survey's {band} magnitudes are Landolt's Johnson-Cousins standard "
    "magnitudes ({paper2}, section 4), and Bessell's curves are the usual SVO "
    "realisation of that system. "
    "Zero point: {zp} Jy at 0 mag, magnitude system Vega: F0 of {band} in {paper2}, "
    "Table 1 (taken there from gemini.edu). The survey took {band} directly from "
    "Landolt's magnitudes, so this F0 is not part of its calibration; SVO gives "
    "{svo_zp} Jy for {svo} (Vega)."
)
BAND_CALIBRATION = {
    "SDSS/r": {
        "filter_identifier": "SLOAN/SDSS.rprime_filter",
        "zero_point_flux_jy": 3631.0,
        "magnitude_system": "AB",
        "description": _BLAME + _PRIMED.format(
            archive="SDSS/r", svo="SLOAN/SDSS.rprime_filter", band="r'", plain="r",
            c2=623, c4=626, paper2=PAPER_II, paper3=PAPER_III, paper4=PAPER_IV,
        ),
    },
    "SDSS/i": {
        "filter_identifier": "SLOAN/SDSS.iprime_filter",
        "zero_point_flux_jy": 3631.0,
        "magnitude_system": "AB",
        "description": _BLAME + _PRIMED.format(
            archive="SDSS/i", svo="SLOAN/SDSS.iprime_filter", band="i'", plain="i",
            c2=764, c4=767, paper2=PAPER_II, paper3=PAPER_III, paper4=PAPER_IV,
        ),
    },
    "Johnson/B": {
        "filter_identifier": "Generic/Bessell.B",
        "zero_point_flux_jy": 4266.7,
        "magnitude_system": "Vega",
        "description": _BLAME + _LANDOLT.format(
            archive="Johnson/B", svo="Generic/Bessell.B", band="B", zp="4266.7",
            svo_zp="3908.4589846433", paper2=PAPER_II,
        ),
    },
    "Johnson/V": {
        "filter_identifier": "Generic/Bessell.V",
        "zero_point_flux_jy": 3836.3,
        "magnitude_system": "Vega",
        "description": _BLAME + _LANDOLT.format(
            archive="Johnson/V", svo="Generic/Bessell.V", band="V", zp="3836.3",
            svo_zp="3630.2172842325", paper2=PAPER_II,
        ),
    },
}
