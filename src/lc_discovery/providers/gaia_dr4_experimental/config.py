"""Configuration for the experimental Gaia DR4 provider.

Holds service locations, the discovery ADQL, catalogue labels, and the
calibration values the archive products do not carry: the G, BP and RP zero
points for fluxes in electron/s. Filter identifier, Jy zero point, magnitude system and
wavelength are read from each downloaded product (see
docs/providers/gaia_dr4_experimental.md).
"""

from __future__ import annotations

from dataclasses import dataclass

from lc_discovery.catalog_schema import CatalogExtraColumn
from lc_discovery.tap.dialect import TapQueryDialect

PROVIDER_ID = "gaia_dr4_experimental"
DISPLAY_NAME = "Gaia DR4 (experimental)"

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
# docs/providers/gaia_dr4_experimental/gaia_dr4_photometric_calibration.md.
#
# BP and RP the same way: processing (v3.4) BP 25.3313, RP 24.7747; official
# (v3.5) BP 25.3373, RP 24.7747 (same sources; checked on AA And's
# EPOCH_PHOTOMETRY: mag + 2.5*log10(flux) = 25.33134 for BP, 24.77466 for RP).
#
# The flux PhotCal of every issued light curve uses the official value; the
# archive's own mag column keeps the processing value, so flux -> mag with the
# issued PhotCal gives mag + offset (G 0.0036, BP 0.0060, RP 0.0000), not mag.
# Both PhotCal GROUPs say so in their DESCRIPTION.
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
VARI_SUMMARY_TABLE = "gaiadr4.vari_summary"
N_POINTS_ESTIMATE_COLUMNS = {
    (SAMPLING_CCD, "G"): "num_selected_gccd",
    (SAMPLING_TRANSIT, "G"): "num_selected_g_fov",
    (SAMPLING_TRANSIT, "BP"): "num_selected_bp",
    (SAMPLING_TRANSIT, "RP"): "num_selected_rp",
}

FIELD_SAMPLING = "sampling"
CATALOG_EXTRA_COLUMNS = (CatalogExtraColumn(field=FIELD_SAMPLING, header="Sampling", width=90),)

PROVIDER_NOTE = (
    "Experimental. Epoch photometry from the archive's EPOCH_PHOTOMETRY_CCD "
    "(sampling CCD) or EPOCH_PHOTOMETRY (sampling transit) file, fetched when "
    "a row is loaded. Calibration is taken from the file's own PhotCal, plus "
    "the official electron/s zero point."
)


def adql_gaia_source_by_id(source_id: int | str) -> str:
    """Builds ADQL for direct ``gaia_source`` lookup by ``source_id``.

    Also reads the ``Ovr`` class and the ``vari_summary`` counts used as the
    rough ``n_points`` estimate (``N_POINTS_ESTIMATE_COLUMNS``); both are
    LEFT JOINs, so a source missing from either table still gives a row.

    Args:
        source_id (int or str): Gaia DR4 source identifier.

    Returns:
        str: Complete ADQL query string.
    """
    sid = int(source_id)
    return (
        "SELECT gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, "
        f"vcr.{CLASSIFIER_CLASS_COLUMN}, "
        + ", ".join(f"vs.{column}" for column in N_POINTS_ESTIMATE_COLUMNS.values())
        + " "
        f"FROM {GAIA_SOURCE_TABLE} AS gs "
        f"JOIN {ALL_SOURCE_FLAGS_TABLE} AS f ON gs.source_id = f.source_id "
        f"LEFT JOIN {VARI_CLASSIFIER_RESULT_TABLE} AS vcr ON gs.source_id = vcr.source_id "
        f"AND vcr.classifier_name = '{CLASSIFIER_NAME}' "
        f"LEFT JOIN {VARI_SUMMARY_TABLE} AS vs ON gs.source_id = vs.source_id "
        f"WHERE gs.source_id = {sid} AND f.has_epoch_photometry = 'true'"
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
