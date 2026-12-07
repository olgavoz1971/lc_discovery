"""Configuration for the experimental Gaia DR4 provider.

Holds service locations, the discovery ADQL, catalogue labels, and the
calibration values the archive product does not carry: the G zero points for
fluxes in electron/s. Filter identifier, Jy zero point, magnitude system and
wavelength are read from each downloaded product (see
docs/providers/gaia_dr4_experimental.md).
"""

from __future__ import annotations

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
# The flux PhotCal of the CCD sampling uses the official value; the archive's
# own mag column keeps the processing value, so flux -> mag with the issued
# PhotCal gives mag + 0.0036, not mag. Both PhotCal GROUPs say so in their
# DESCRIPTION.
GAIA_DR4_G_FILTER_IDENTIFIER = "GAIA/GAIA4.G"
GAIA_DR4_G_ZERO_POINT_FLUX = 1.0
GAIA_DR4_G_ZERO_POINT_MAG = 25.6273  # official, passbands v3.5
GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG = 25.6237  # processing, passbands v3.4
# fetch_metadata refuses a product whose own mag and flux columns disagree
# with the processing G0 by more than this (it would mean the archive's
# magnitudes were recomputed, and the texts below would be wrong).
ZERO_POINT_CHECK_TOLERANCE_MAG = 1e-4

PHOTOMETRIC_SYSTEM_REFERENCES = (
    "arXiv:2612.03531 Sect. 2.1; arXiv:2612.02681 Sect. 2.1 footnote 2; "
    "arXiv:2612.06191 Sect. 7.1 Eq. (2); https://www.cosmos.esa.int/web/gaia/dr4-passbands"
)

GAIA_SURVEY = "Gaia DR4"
# The CCD-level product carries G only (one PhotCal GROUP, GAIA/GAIA4.G).
FILTER_NAME = "Gaia G"

# What one row of the issued light curve is.
# - ccd: one CCD observation (one SM or one AF measurement), from the
#   EPOCH_PHOTOMETRY_CCD file.
# "transit" is reserved for the archive's per-transit EPOCH_PHOTOMETRY (G, BP,
# RP), once the data server delivers it (HTTP 500 on 2026-12-07). The
# EPOCH_PHOTOMETRY_CCD file unchanged was offered as "transit" and dropped: its
# rows hold arrays, so it is not a plottable light curve.
SAMPLING_CCD = "ccd"
SAMPLING_LABELS = {
    SAMPLING_CCD: "CCD",
}

FIELD_SAMPLING = "sampling"
CATALOG_EXTRA_COLUMNS = (CatalogExtraColumn(field=FIELD_SAMPLING, header="Sampling", width=90),)

PROVIDER_NOTE = (
    "Experimental. Epoch photometry is the archive's CCD-level product "
    "(EPOCH_PHOTOMETRY_CCD), fetched when a row is loaded. Calibration is "
    "taken from the product's own PhotCal, not from this provider."
)


def adql_gaia_source_by_id(source_id: int | str) -> str:
    """Builds ADQL for direct ``gaia_source`` lookup by ``source_id``.

    Args:
        source_id (int or str): Gaia DR4 source identifier.

    Returns:
        str: Complete ADQL query string.
    """
    sid = int(source_id)
    return (
        "SELECT gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, "
        f"vcr.{CLASSIFIER_CLASS_COLUMN} "
        f"FROM {GAIA_SOURCE_TABLE} AS gs "
        f"JOIN {ALL_SOURCE_FLAGS_TABLE} AS f ON gs.source_id = f.source_id "
        f"LEFT JOIN {VARI_CLASSIFIER_RESULT_TABLE} AS vcr ON gs.source_id = vcr.source_id "
        f"AND vcr.classifier_name = '{CLASSIFIER_NAME}' "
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
