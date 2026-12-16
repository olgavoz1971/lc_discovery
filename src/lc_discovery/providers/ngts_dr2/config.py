"""Configuration for the NGTS DR2 plugin."""

from __future__ import annotations

PROVIDER_ID = "ngts_dr2"
DISPLAY_NAME = "NGTS"
EXPORT_PROFILE = PROVIDER_ID
SURVEY = "NGTS"

TAP_URL = "https://archive.eso.org/tap_cat"
SOURCE_TABLE = "safcat.NGTS_SOURCE_CAT_V2"
LIGHTCURVE_TABLE = "safcat.NGTS_LC_V2"
# The service returns only 20 000 rows unless more are asked for; its hard limit is
# 15 000 000 (https://archive.eso.org/tap_cat/capabilities, 2026-12-16). The longest light
# curve has 247 841 rows; one degree in the densest field has about 9000 stars.
MAX_ROWS = 1_000_000

RELEASE_URL = "https://eso.org/rm/api/v1/public/releaseDescriptions/154"
REFPOSITION = "HELIOCENTER"
TIMESCALE = "UTC"  # release description, section 3.4: "converted into HJD (UTC)"

FILTER_NAME = "NGTS"
FILTER_IDENTIFIER = "Paranal/NGTS.NGTS"
FILTER_EFFECTIVE_WAVELENGTH_M = 6714.7791036104e-10  # SVO, 2026-12-16

# Bits of FLAG that the source table counts (release description, Table 3). It has no
# counts for bit 1 (cosmic): "FLAG CNT 1 ... no information".
COUNTED_FLAG_BITS = (0, 2, 3, 4)

ACKNOWLEDGEMENT = (
    "Based on data collected under the NGTS Project at the ESO La Silla Paranal Observatory. "
    "This research has made use of the services of the ESO Science Archive Facility."
)
