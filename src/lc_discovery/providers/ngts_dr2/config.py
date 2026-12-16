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

# Fields where light curves have the names of other stars (docs/providers/ngts_dr2.md, section 4).
# The key is NPTS_TOTAL, which is the same for all stars of a field and different in all 72 fields.
AFFECTED_FIELDS = {
    203103: "NG0445-3056",
    204154: "NG0450-3633",
    196732: "NG0456-3345",
    213549: "NG0458-3056",
    190537: "NG0502-3922",
    196794: "NG0504-3633",
    206441: "NG0509-3345",
    202465: "NG0511-3056",
    213358: "NG0518-3633",
    213490: "NG0524-3056",
    194551: "NG0531-0826",
    208706: "NG0532-3633",
    208124: "NG0537-3056",
    201733: "NG0603-3345",
    220912: "NG0612-2518",
    234264: "NG0618-6441",
    199285: "NG1416-3056",
    189631: "NG1421-3345",
    108397: "NG1428-2518",
    173805: "NG1429-3056",
    193303: "NG1431-2807",
    202815: "NG1442-3056",
    202981: "NG1444-2807",
    205199: "NG1455-3056",
    161245: "NG2004-1028",
    169520: "NG2058-0248",
    92856: "NG2145-3345",
    209995: "NG2158-3345",
}

# Comparison of a light curve with the star list. With fewer good points the flux is not used.
FLUX_TOLERANCE = 0.10
MIN_GOOD_POINTS = 1000

ACKNOWLEDGEMENT = (
    "Based on data collected under the NGTS Project at the ESO La Silla Paranal Observatory. "
    "This research has made use of the services of the ESO Science Archive Facility."
)
