"""Configuration for the Gaia DR4 (ESAC) provider.

Holds service locations, the discovery ADQL, catalogue labels, and the
calibration values the archive products do not carry: the G, BP and RP zero
points for fluxes in electron/s. Filter identifier, Jy zero point, magnitude system and
wavelength are read from each downloaded product (see
docs/providers/gaia_dr4_esac.md).
"""

from __future__ import annotations

from dataclasses import dataclass

from lc_discovery.catalog_schema import CatalogExtraColumn
from lc_discovery.tap.adql import adql_top_limit_clause
from lc_discovery.tap.dialect import TapQueryDialect

PROVIDER_ID = "gaia_dr4_esac"
DISPLAY_NAME = "Gaia DR4 (ESAC)"
# The Gaia DR4 epoch-photometry group; another archive serving the same data
# (a mirror) would join it. It was the group of the former gaia_dr4 provider,
# removed 2026-12-09 when this one (then gaia_dr4_experimental) replaced it.
DATA_GROUP = "gaia_dr4_epoch_photometry"

# Time coverage, MJD (TDB), whole days rounded outward (lc_discovery.coverage):
# "Gaia DR4 data is based on data collected between 25 July 2014 (10:30 UTC)
# and 20 January 2020 (22:00 UTC) spanning a period of 66 months"
# (https://www.cosmos.esa.int/web/gaia/dr4, "Background of the data", read
# 2026-12-09); the same dates for the photometric time series in
# arXiv:2612.03525 Sect. 1. MJD 56863.4375 to 58868.9167 -> 56863 to 58869.
# Checked on AA And's EPOCH_PHOTOMETRY: observations 2014-08-20 to 2020-01-09.
COVERAGE_TEMPORAL_MJD = ((56863.0, 58869.0),)
# Spectral coverage, joules: a ROUGH value, the G band range (330.2 to
# 1047.0 nm) taken over from the Gaia DR3 coverage
# (lc_discovery.shared.gaia_dr3_coverage: VO Registry record
# ivo://astro.upjs/gaiadr3_eb/q/ssa). BP and RP lie inside it. Not re-derived
# from the DR4 passbands (agreed 2026-12-09: no precision needed).
COVERAGE_SPECTRAL_J = ((1.897273927221733e-19, 6.015887105726923e-19),)

TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
TAP_QUERY_DIALECT = TapQueryDialect.ADQL_2_0

GAIA_SOURCE_TABLE = "gaiadr4.gaia_source"
ALL_SOURCE_FLAGS_TABLE = "gaiadr4.all_source_flags"
VARI_CLASSIFIER_RESULT_TABLE = "gaiadr4.vari_classifier_result"
CLASSIFIER_CLASS_COLUMN = "classifier_best_class_name"
# gaiadr4.vari_classifier_result has one row per classifier (classifier_name
# 'Ovr' and 'OvrCv' for source_id 1936512041221649536, checked 2026-12-07), so
# an unrestricted join gives one catalogue row per classifier. 'Ovr' is used
# (developer's choice).
CLASSIFIER_NAME = "Ovr"

# Cone search. Catalogue positions (ra, dec) are at ref_epoch J2017.5
# (gaiadr4.gaia_source, checked 2026-12-09 on 4472832822427129472, Barnard's
# star: ref_epoch = 2017.5). With a centre_epoch the positions are moved to
# that epoch on the server by the archive UDF
#   ivo_epoch_prop_pos(ra, dec, parallax, pmra, pmdec, radial_velocity,
#                      ref_epoch, target_epoch) -> POINT (degrees).
# The capabilities document (https://gea.esac.esa.int/tap-server/tap/capabilities)
# lists the UDF without parameters; the argument order was found by test
# (2026-12-09): Barnard's star to 2000.0 gives (269.45207319795094,
# 4.693410547756163), and its distance from that point drops from 181.72" to
# 0.0018". With NULL proper motion or parallax the UDF returns the position
# unchanged (seen on 4472832135230718592).
#
# The spatial index covers the stored ra, dec only, so the query first takes
# an indexed cone widened by the most a star can move between the two
# epochs, then keeps the sources whose propagated position lies within the
# radius. PM_MAX: Barnard's star has the largest known proper motion; its DR4
# total is 10.395 "/yr (pmra -801.657, pmdec 10364.292 mas/yr); the limit is
# rounded up (agreed). The margin is |centre_epoch - 2017.5| * PM_MAX:
# 184" for J2000.0. The propagation makes the query slower (Barnard test,
# r = 10", 2026-12-09: 3.7 s).
GAIA_DR4_REF_EPOCH = 2017.5
CONE_PROPAGATION_PM_MAX_ARCSEC_PER_YEAR = 10.5
# Accepted centre_epoch range, Julian years (agreed 2026-12-09). The margin
# grows with the epoch gap: 1233.75" (0.34 deg) at 1900. Propagation is
# linear, so far-off epochs would also be physically poor.
CENTRE_EPOCH_MIN = 1900.0
CENTRE_EPOCH_MAX = 2100.0

# Gaia DR3 -> DR4 cross-match. Columns per tap_schema.columns (2026-12-07):
# source_id (DR4), dr3_source_id, angular_distance (mas), magnitude_difference
# (mag, G), proper_motion_propagation, probable_match. One DR3 source can have
# several DR4 neighbours (seen: two, one probable_match true, one ~1" away and
# false). Only probable matches are taken; of several, the one with the
# smallest |magnitude_difference| (developer's choice).
DR3_NEIGHBOURHOOD_TABLE = "gaiadr4.dr3_neighbourhood"

# Confirmed 2026-12-07 from a real DataLink links response.
DATA_URL = "https://gea.esac.esa.int/data-server/data"
DATA_RELEASE_PREFIX = "Gaia DR4"
RETRIEVAL_TYPE_EPOCH_PHOTOMETRY_CCD = "EPOCH_PHOTOMETRY_CCD"
# Answered on 2026-12-08 (HTTP 500 on 2026-12-07). Same URL form as the links
# response advertises (spikes/check_datalink_urls.py: MATCH for both types).
RETRIEVAL_TYPE_EPOCH_PHOTOMETRY = "EPOCH_PHOTOMETRY"
LINKING_PARAMETER = "SOURCE_ID"

# G-band zero points for fluxes in electron/s: mag = G0 - 2.5 * log10(flux),
# i.e. the PhotCal pair (1 electron/s, G0 mag). Not in the archive product.
#
# Gaia DR4 publishes TWO G zero points; both are correct for what they describe.
#
# - Processing, passbands v3.4: G0 = 25.6237. Every mag column of the DR4
#   archive was computed with it (checked: gaia_source, sso_observation,
#   EPOCH_PHOTOMETRY_CCD give mag + 2.5*log10(flux) = 25.62372).
# - Official, passbands v3.5: G0 = 25.6273, derived after processing and the
#   value users should adopt. G_v3.5 = G_archive + 0.0036 mag (BP +0.0060,
#   RP +0.0000). Fluxes do not depend on the passband version.
#
# Sources: arXiv:2612.03531 Sect. 2.1 (both sets; "used for all Gaia
# processing for DR4 ... more accurate zeropoints ... are the released
# values"); arXiv:2612.02681 Sect. 2.1, footnote 2 ("preliminary value of
# ZP_G" 25.6237); arXiv:2612.06191 Sect. 7.1, Eq. (2) (the offsets);
# https://www.cosmos.esa.int/web/gaia/dr4-passbands (offsets);
# arXiv:2612.05482 Sect. 2 (prints 25.6273). Details:
# docs/providers/gaia_dr4_esac/gaia_dr4_photometric_calibration.md.
#
# BP and RP the same way: processing (v3.4) BP 25.3313, RP 24.7747; official
# (v3.5) BP 25.3373, RP 24.7747 (same sources; checked on AA And's
# EPOCH_PHOTOMETRY: mag + 2.5*log10(flux) = 25.33134 for BP, 24.77466 for RP).
#
# The flux of every issued light curve has a Pogson PhotCal for each value, none
# preferred (proposal 3.3); the archive's own mag column keeps the processing
# value, so flux -> mag gives mag with v3.4 and mag + offset (G 0.0036, BP 0.0060,
# RP 0.0000) with v3.5. The PhotCal GROUPs say so in their DESCRIPTION.
GAIA_DR4_G_FILTER_IDENTIFIER = "GAIA/GAIA4.G"
GAIA_DR4_G_ZERO_POINT_FLUX = 1.0  # electron/s, all bands
GAIA_DR4_G_ZERO_POINT_MAG = 25.6273  # official, passbands v3.5
GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG = 25.6237  # processing, passbands v3.4
GAIA_DR4_BP_ZERO_POINT_MAG = 25.3373  # official, passbands v3.5
GAIA_DR4_BP_PROCESSING_ZERO_POINT_MAG = 25.3313  # processing, passbands v3.4
GAIA_DR4_RP_ZERO_POINT_MAG = 24.7747  # official, passbands v3.5
GAIA_DR4_RP_PROCESSING_ZERO_POINT_MAG = 24.7747  # processing, passbands v3.4


@dataclass(frozen=True)
class GaiaBand:
    """One Gaia DR4 passband as the transit light curves use it."""

    code: str  # G, BP or RP: lc_key payload and texts
    filter_name: str  # catalogue filter_name, as in the other Gaia plugins
    filter_identifier: str  # the archive PhotCal's filterIdentifier
    column_prefix: str  # EPOCH_PHOTOMETRY columns: <prefix>_obs_time, <prefix>_flux, ...
    zero_point_mag: float  # official (v3.5), for 1 electron/s
    processing_zero_point_mag: float  # processing (v3.4), used for the archive mag


GAIA_DR4_BANDS = {
    "G": GaiaBand("G", "Gaia G", "GAIA/GAIA4.G", "g",
                  GAIA_DR4_G_ZERO_POINT_MAG, GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG),
    "BP": GaiaBand("BP", "Gaia BP", "GAIA/GAIA4.Gbp", "bp",
                   GAIA_DR4_BP_ZERO_POINT_MAG, GAIA_DR4_BP_PROCESSING_ZERO_POINT_MAG),
    "RP": GaiaBand("RP", "Gaia RP", "GAIA/GAIA4.Grp", "rp",
                   GAIA_DR4_RP_ZERO_POINT_MAG, GAIA_DR4_RP_PROCESSING_ZERO_POINT_MAG),
}
# OPTIONAL, TEMPORARY (data-sniffing experiment): check that each downloaded
# file's own mag and flux columns give the band's processing zero point, e.g.
# |mag + 2.5*log10(flux) - 25.6237| <= tolerance for G; otherwise nothing is issued.
# Not needed to retrieve the data. It guards the texts the issued file states
# about the mag column (v3.4, +0.0036 to v3.5), which would be wrong if the
# archive's magnitudes were recomputed. Set False to skip it.
CHECK_PROCESSING_ZERO_POINT = True
ZERO_POINT_CHECK_TOLERANCE_MAG = 1e-4

# Hard-coded switch: include the SM (sky mapper) observations in the CCD
# sampling? Currently False: the CCD light curve holds AF observations only.
# Why: SM and AF fluxes of one transit differ more than AF fluxes do among
# themselves. On AA And (2026-12-08) the archive's transit g_flux / sm_flux
# has median 0.991 (range 0.746 to 1.053), while g_flux / mean AF flux has
# median 0.99999 (0.9948 to 1.0011): the archive builds the transit G flux
# from AF only. Whether SM may be mixed with AF is deferred (TO RESEARCH).
# True issues one SM row per transit as well, marked by ccd_strip = SM.
CCD_SAMPLING_INCLUDE_SM = False

PHOTOMETRIC_SYSTEM_REFERENCES = (
    "arXiv:2612.03531 Sect. 2.1; arXiv:2612.02681 Sect. 2.1 footnote 2; "
    "arXiv:2612.06191 Sect. 7.1 Eq. (2); https://www.cosmos.esa.int/web/gaia/dr4-passbands"
)

GAIA_SURVEY = "Gaia DR4"
# The CCD-level product carries G only (one PhotCal GROUP, GAIA/GAIA4.G).
FILTER_NAME = "Gaia G"

# What one row of the issued light curve is. Bands are told apart by
# filter_name, as in the other Gaia plugins.
# - ccd: one CCD observation, G only, from the EPOCH_PHOTOMETRY_CCD file: one
#   AF measurement, or one SM measurement when CCD_SAMPLING_INCLUDE_SM is True.
# - transit: one field-of-view transit in one band (G, BP or RP), from the
#   EPOCH_PHOTOMETRY file; the file holds all three bands, one is issued.
# An earlier "transit" sampling issued the EPOCH_PHOTOMETRY_CCD file unchanged;
# it was dropped (its rows hold arrays, so it is not a plottable light curve).
SAMPLING_CCD = "ccd"
SAMPLING_TRANSIT = "transit"
SAMPLING_LABELS = {
    SAMPLING_CCD: "CCD",
    SAMPLING_TRANSIT: "transit",
}
TRANSIT_BAND_CODES = ("G", "BP", "RP")

# n_points: a ROUGH ESTIMATE of the issued light curve's rows, given at search
# time. The archive has no exact count before the file is downloaded (checked
# 2026-12-08). gaiadr4.vari_summary counts the observations SELECTED FOR THE
# VARIABILITY ANALYSIS, which is at most the number of rows issued:
#   AA And (1936512041221649536): gccd/g_fov/bp/rp 1057/124/117/117; issued
#     CCD 1197 AF (1334 with SM, see CCD_SAMPLING_INCLUDE_SM),
#     transit G/BP/RP 137/122/122.
#   30343944744320: 998/116/77/72; files hold 1030 AF, 118/77/72 transits.
# A rough count is better than none. Sources without a vari_summary row
# (e.g. 4295806720, which has epoch photometry) get no n_points. No other
# column is added to the catalogue for this.
#
# Hard-coded switch: read the n_points estimate at all? Currently False (agreed
# 2026-12-09): gaiadr4.vari_summary has no indexed column (TAP_SCHEMA: all 132
# columns indexed = 0, checked 2026-12-09), so every lookup scans the table:
# 16 to 22 s for 100 ids, about 9 s for one id joined in the id lookup.
# False: n_points stays empty and vari_summary is not queried. True: the id
# lookup joins it and the cone search reads it by id.
RETRIEVE_N_POINTS_ESTIMATE = False
VARI_SUMMARY_TABLE = "gaiadr4.vari_summary"
N_POINTS_ESTIMATE_COLUMNS = {
    (SAMPLING_CCD, "G"): "num_selected_gccd",
    (SAMPLING_TRANSIT, "G"): "num_selected_g_fov",
    (SAMPLING_TRANSIT, "BP"): "num_selected_bp",
    (SAMPLING_TRANSIT, "RP"): "num_selected_rp",
}

# Period and epoch (period_epoch.py). Only the Gaia DR4 archive's own values:
# the light-curve files carry none, so they come from the gaiadr4.vari_*
# tables of the same archive, written into the issued file as TABLE PARAMs
# period and epoch (epoch with ref to the TIMESYS, as gaia_dr3_veb does).
#
# Hard-coded switch: read them at all? Currently False (agreed 2026-12-10):
# the query is written as if the tables were indexed (one query per source,
# vari_summary LEFT JOIN the tables below), but today source_id is indexed in
# vari_rrlyrae only (TAP_SCHEMA, 2026-12-10), and the query took 53.0 s for
# AA And, a first try 62.5 s without a result (the server's limit is about
# 60 s). Turn on when the archive indexes these tables.
PROVIDE_PERIOD_EPOCH = False
# TIMESYS ID the volightcurve writer gives the issued light curve.
ISSUED_TIMESYS_ID = "ts"


@dataclass(frozen=True)
class PeriodEpochSource:
    """One gaiadr4.vari_* table that gives a period and an epoch.

    Time frames, units and meanings: Gaia DR4 data model
    (https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/,
    read 2026-12-10). Every epoch column there is "Time[Barycentric JD in TCB
    - 2 455 197.5 (day)]", the frame of the light curves' obs_time columns.
    """

    key: str  # column alias prefix in adql_period_epoch
    table: str
    summary_flag: str  # gaiadr4.vari_summary membership flag
    period_columns: tuple[str, ...]  # in days, tried in order
    frequency_column: str | None  # in 1/days, period = 1 / value (first element of an array)
    epoch_columns: tuple[tuple[str, str], ...]  # (band code or "*", column)
    epoch_meaning: str
    period_note: str = ""
    extra_params: tuple[tuple[str, str, str, str], ...] = ()  # (PARAM name, column, ucd, description)

    def alias(self, column: str) -> str:
        """Column alias in the query result."""
        return f"{self.key}_{column}"

    def epoch_column(self, band_code: str) -> str | None:
        """Epoch column for a band (G, BP, RP), or ``None``."""
        by_band = dict(self.epoch_columns)
        return by_band.get(band_code) or by_band.get("*")

    def columns(self) -> tuple[str, ...]:
        """Every archive column the query reads from this table."""
        names = list(self.period_columns)
        if self.frequency_column:
            names.append(self.frequency_column)
        names += [column for _band, column in self.epoch_columns]
        names += [column for _name, column, _ucd, _description in self.extra_params]
        return tuple(dict.fromkeys(names))


# Priority order (agreed 2026-12-10, the order of the Gaia DR3 AIP plugin):
# the first table the source is in, with a period, wins.
PERIOD_EPOCH_SOURCES = (
    PeriodEpochSource(
        "rr", "gaiadr4.vari_rrlyrae", "in_vari_rrlyrae",
        period_columns=("pf", "p1_o"), frequency_column=None,
        epoch_columns=(("G", "epoch_g"), ("BP", "epoch_bp"), ("RP", "epoch_rp")),
        epoch_meaning="time of the maximum of the light-curve model in this band closest to the first observation.",
        period_note="pf: fundamental mode; p1_o: first overtone, used when pf is empty.",
    ),
    PeriodEpochSource(
        "cep", "gaiadr4.vari_cepheid", "in_vari_cepheid",
        period_columns=("pf", "p1_o"), frequency_column=None,
        epoch_columns=(("G", "epoch_g"), ("BP", "epoch_bp"), ("RP", "epoch_rp")),
        epoch_meaning="time of the maximum of the light-curve model in this band closest to the first observation.",
        period_note="pf: fundamental mode; p1_o: first overtone, used when pf is empty.",
    ),
    PeriodEpochSource(
        "eb", "gaiadr4.vari_eclipsing_binary", "in_vari_eclipsing_binary",
        period_columns=(), frequency_column="frequency",
        epoch_columns=(("*", "reference_time"),),
        epoch_meaning=(
            "reference time of the geometric model fit, the time the model phases refer to; "
            "NOT an eclipse time. The primary eclipse is at phase primary_eclipse_phase "
            "from it (PARAM primary_eclipse_phase)."
        ),
        period_note="frequency of the geometric model of the light curve.",
        extra_params=(
            (
                "primary_eclipse_phase", "derived_primary_ecl_phase", "time.phase",
                "Gaia DR4 archive, gaiadr4.vari_eclipsing_binary.derived_primary_ecl_phase: "
                "phase of the geometrically deepest point of the primary eclipse, with respect "
                "to the epoch PARAM (reference_time). Primary minimum = epoch + phase x period.",
            ),
        ),
    ),
    PeriodEpochSource(
        "lpv", "gaiadr4.vari_long_period_variable", "in_vari_long_period_variable",
        period_columns=(), frequency_column="model_phot_frequency",
        epoch_columns=(("*", "model_reference_time"),),
        epoch_meaning="reference time of the Fourier series models (phases refer to it); not a maximum.",
        period_note=(
            "model_phot_frequency is an array (the Fourier components, including "
            "harmonics); its FIRST element is used (agreed 2026-12-10)."
        ),
    ),
    PeriodEpochSource(
        "pt", "gaiadr4.vari_planetary_transit", "in_vari_planetary_transit",
        period_columns=("transit_period",), frequency_column=None,
        epoch_columns=(("*", "transit_reference_time"),),
        epoch_meaning="a mid-transit time, chosen near the mean of the observing epochs.",
    ),
    PeriodEpochSource(
        "cc", "gaiadr4.vari_compact_companion", "in_vari_compact_companion",
        period_columns=("period",), frequency_column=None,
        epoch_columns=(("G", "t0_g"), ("BP", "t0_bp"), ("RP", "t0_rp")),
        epoch_meaning="reference time of the light-curve model in this band.",
        period_note="orbital period.",
    ),
)

FIELD_SAMPLING = "sampling"
CATALOG_EXTRA_COLUMNS = (CatalogExtraColumn(field=FIELD_SAMPLING, header="Sampling", width=90),)

PROVIDER_NOTE = (
    "Epoch photometry from the archive's EPOCH_PHOTOMETRY_CCD "
    "(sampling CCD) or EPOCH_PHOTOMETRY (sampling transit) file, fetched when "
    "a row is loaded. Calibration is taken from the file's own PhotCal, plus "
    "the official electron/s zero point."
)


def adql_gaia_source_by_id(source_id: int | str, *, with_n_points: bool | None = None) -> str:
    """Builds ADQL for direct ``gaia_source`` lookup by ``source_id``.

    Also reads the ``Ovr`` class and, when switched on, the ``vari_summary``
    counts used as the rough ``n_points`` estimate
    (``N_POINTS_ESTIMATE_COLUMNS``); both are LEFT JOINs, so a source missing
    from either table still gives a row.

    Args:
        source_id (int or str): Gaia DR4 source identifier.
        with_n_points (bool, optional): Join ``vari_summary``; ``None`` takes
            ``RETRIEVE_N_POINTS_ESTIMATE``.

    Returns:
        str: Complete ADQL query string.
    """
    sid = int(source_id)
    if with_n_points is None:
        with_n_points = RETRIEVE_N_POINTS_ESTIMATE
    counts = (
        "".join(f", vs.{column}" for column in N_POINTS_ESTIMATE_COLUMNS.values()) if with_n_points else ""
    )
    counts_join = (
        f"LEFT JOIN {VARI_SUMMARY_TABLE} AS vs ON gs.source_id = vs.source_id " if with_n_points else ""
    )
    return (
        "SELECT gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, "
        f"vcr.{CLASSIFIER_CLASS_COLUMN}{counts} "
        f"FROM {GAIA_SOURCE_TABLE} AS gs "
        f"JOIN {ALL_SOURCE_FLAGS_TABLE} AS f ON gs.source_id = f.source_id "
        f"LEFT JOIN {VARI_CLASSIFIER_RESULT_TABLE} AS vcr ON gs.source_id = vcr.source_id "
        f"AND vcr.classifier_name = '{CLASSIFIER_NAME}' "
        f"{counts_join}"
        f"WHERE gs.source_id = {sid} AND f.has_epoch_photometry = 'true'"
    )


def cone_propagation_margin_arcsec(centre_epoch: float) -> float:
    """Returns how far any star can move between J2017.5 and ``centre_epoch``.

    Args:
        centre_epoch (float): Epoch of the cone centre, Julian year.

    Returns:
        float: ``|centre_epoch - 2017.5| * PM_MAX`` in arcseconds.
    """
    return abs(float(centre_epoch) - GAIA_DR4_REF_EPOCH) * CONE_PROPAGATION_PM_MAX_ARCSEC_PER_YEAR


def adql_gaia_source_cone(
    *,
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float,
    centre_epoch: float | None = None,
    row_limit: int | None = None,
) -> str:
    """Builds ADQL for a ``gaia_source`` cone search, nearest sources first.

    Without ``centre_epoch``: one indexed cone on the catalogue positions
    (J2017.5); ``distance_arcsec`` is measured at J2017.5.

    With ``centre_epoch``: an indexed cone widened by
    ``cone_propagation_margin_arcsec``, then only sources whose position
    propagated to ``centre_epoch`` (``ivo_epoch_prop_pos``) lies within
    ``radius_arcsec``; ``distance_arcsec`` is that propagated distance.

    ``gaia_source`` only. Joining ``all_source_flags`` in the cone timed out
    (HTTP 408 after about 62 s, also as an ``IN`` subquery), and the two
    variability LEFT JOINs made a 10" cone take 41 s instead of 3 to 5 s
    (2026-12-09, around Barnard's star). Flags, class and counts are read
    afterwards by id (``adql_epoch_photometry_flags``,
    ``adql_classifier_of_sources``, ``adql_vari_summary_of_sources``), so
    ``row_limit`` counts ``gaia_source`` rows, with or without epoch photometry.

    Args:
        ra_deg (float): Cone centre right ascension in degrees.
        dec_deg (float): Cone centre declination in degrees.
        radius_arcsec (float): Cone radius in arcseconds.
        centre_epoch (float, optional): Epoch of the centre, Julian year;
            ``None`` means no propagation.
        row_limit (int, optional): Maximum number of sources (``SELECT TOP``).

    Returns:
        str: Complete ADQL query string.
    """
    ra = float(ra_deg)
    dec = float(dec_deg)
    radius_deg = float(radius_arcsec) / 3600.0
    centre = f"POINT({ra}, {dec})"
    if centre_epoch is None:
        position = "POINT(gs.ra, gs.dec)"
        search_radius_deg = radius_deg
    else:
        position = (
            "ivo_epoch_prop_pos(gs.ra, gs.dec, gs.parallax, gs.pmra, gs.pmdec, "
            f"gs.radial_velocity, gs.ref_epoch, {float(centre_epoch)})"
        )
        search_radius_deg = (float(radius_arcsec) + cone_propagation_margin_arcsec(centre_epoch)) / 3600.0
    where = f"1 = CONTAINS(POINT(gs.ra, gs.dec), CIRCLE({ra}, {dec}, {search_radius_deg}))"
    if centre_epoch is not None:
        where += f" AND DISTANCE({position}, {centre}) <= {radius_deg}"
    return (
        f"SELECT {adql_top_limit_clause(row_limit)}gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, "
        f"DISTANCE({position}, {centre}) * 3600.0 AS distance_arcsec "
        f"FROM {GAIA_SOURCE_TABLE} AS gs WHERE {where} ORDER BY distance_arcsec"
    )


def _id_list(source_ids) -> str:
    """Formats source ids for an ADQL ``IN`` list.

    Args:
        source_ids (Iterable[int]): Gaia DR4 source identifiers.

    Returns:
        str: Comma-separated integers.

    Raises:
        ValueError: When no source id is given.
    """
    ids = ", ".join(str(int(source_id)) for source_id in source_ids)
    if not ids:
        raise ValueError("An ADQL id list needs at least one source_id.")
    return ids


def adql_epoch_photometry_flags(source_ids) -> str:
    """Builds ADQL for the sources, of those given, that have epoch photometry.

    ``all_source_flags.source_id`` is indexed (TAP_SCHEMA): 100 ids in 3.5 s
    (2026-12-09).

    Args:
        source_ids (Iterable[int]): Gaia DR4 source identifiers (not empty).

    Returns:
        str: Complete ADQL query string.
    """
    return (
        f"SELECT source_id FROM {ALL_SOURCE_FLAGS_TABLE} "
        f"WHERE source_id IN ({_id_list(source_ids)}) AND has_epoch_photometry = 'true'"
    )


def adql_classifier_of_sources(source_ids) -> str:
    """Builds ADQL for the ``Ovr`` class of the given sources.

    ``vari_classifier_result.source_id`` is indexed (TAP_SCHEMA): 100 ids in
    3.3 s (2026-12-09). Sources without a row have no class.

    Args:
        source_ids (Iterable[int]): Gaia DR4 source identifiers (not empty).

    Returns:
        str: Complete ADQL query string.
    """
    return (
        f"SELECT source_id, {CLASSIFIER_CLASS_COLUMN} FROM {VARI_CLASSIFIER_RESULT_TABLE} "
        f"WHERE source_id IN ({_id_list(source_ids)}) AND classifier_name = '{CLASSIFIER_NAME}'"
    )


def adql_vari_summary_of_sources(source_ids) -> str:
    """Builds ADQL for the ``vari_summary`` counts (``n_points`` estimate) of the given sources.

    ``vari_summary`` has no indexed column (TAP_SCHEMA ``indexed = 0``,
    2026-12-09): 100 ids took 16 to 22 s. This is the slowest step of a cone
    search; it runs only with ``RETRIEVE_N_POINTS_ESTIMATE``. Sources without
    a row get no ``n_points``.

    Args:
        source_ids (Iterable[int]): Gaia DR4 source identifiers (not empty).

    Returns:
        str: Complete ADQL query string.
    """
    columns = ", ".join(N_POINTS_ESTIMATE_COLUMNS.values())
    return f"SELECT source_id, {columns} FROM {VARI_SUMMARY_TABLE} WHERE source_id IN ({_id_list(source_ids)})"


def adql_period_epoch(source_id: int | str) -> str:
    """Builds ADQL for every period and epoch the archive has for one source.

    ``vari_summary`` LEFT JOIN each table of ``PERIOD_EPOCH_SOURCES`` on
    ``source_id``; columns are aliased ``<key>_<column>``. Written as if the
    tables were indexed; see ``PROVIDE_PERIOD_EPOCH`` for today's speed.

    Args:
        source_id (int or str): Gaia DR4 source identifier.

    Returns:
        str: Complete ADQL query string.
    """
    sid = int(source_id)
    selected = ["vs.source_id"] + [f"vs.{source.summary_flag}" for source in PERIOD_EPOCH_SOURCES]
    joins = []
    for source in PERIOD_EPOCH_SOURCES:
        selected += [f"{source.key}.{column} AS {source.alias(column)}" for column in source.columns()]
        joins.append(f"LEFT JOIN {source.table} AS {source.key} ON vs.source_id = {source.key}.source_id")
    return (
        f"SELECT {', '.join(selected)} FROM {VARI_SUMMARY_TABLE} AS vs "
        + " ".join(joins)
        + f" WHERE vs.source_id = {sid}"
    )


def adql_dr4_matches_of_dr3_source(dr3_source_id: int | str) -> str:
    """Builds ADQL for the probable Gaia DR4 matches of one Gaia DR3 source.

    A single join of this table with ``gaia_source`` timed out on the server
    (2026-12-07), so the DR4 source is looked up afterwards, by id.

    Args:
        dr3_source_id (int or str): Gaia DR3 source identifier.

    Returns:
        str: Complete ADQL query string.
    """
    sid = int(dr3_source_id)
    return (
        "SELECT source_id, dr3_source_id, angular_distance, magnitude_difference "
        f"FROM {DR3_NEIGHBOURHOOD_TABLE} "
        f"WHERE dr3_source_id = {sid} AND probable_match = 'true'"
    )
