"""Configuration of the AAVSO International Database (AID) plugin.

Sources of the values below (checked on 2026-12-10, see docs/providers/aavso_aid.md):

* Endpoints: ``https://vsx.aavso.org/index.php`` with ``view=api.object``, ``api.list``,
  ``api.delim``. The same views on ``www.aavso.org`` answer HTTP 403 (Cloudflare challenge).
* Band list: ``view=api.bands`` (41 bands).
* Acknowledgement and facility keyword: AAVSO Data Usage Guidelines, dated 2025-10-01,
  page 2, row "AAVSO International Database (AID)".
"""

from __future__ import annotations

import os
from pathlib import Path

PROVIDER_ID = "aavso_aid"
DISPLAY_NAME = "AAVSO International Database"
SURVEY = "AAVSO International Database"
FILTER_NAME_PREFIX = "AAVSO"

VSX_URL = "https://vsx.aavso.org/index.php"
USER_AGENT = "lc_discovery"  # no contact address is sent (as in lc_discovery/vsx.py)
OBJECT_TIMEOUT_SECONDS = 30
OBSERVATIONS_TIMEOUT_SECONDS = 300  # SS Cyg's whole history: 34 s, 182 MB (2026-12-10)
MIN_SECONDS_BETWEEN_REQUESTS = 1.0  # the server has bot protection: one request at a time

DELIMITER = "@@@"  # accepted by api.delim; commas occur inside observer names

# Cone search: very narrow, in practice one star (agreed 2026-12-10).
MAX_DISCOVERY_SEARCH_RADIUS_DEG = 1.0 / 60.0
DEFAULT_SEARCH_RADIUS_ARCSEC = 10.0

# Only VSX stars with an AAVSO Unique Identifier (AUID) are downloaded. On 2026-12-10 a star
# without an AUID (Gaia DR3 1972957690592232960) gave a header-only answer. One sample is not
# a proof; this choice may be revisited (docs/providers/aavso_aid.md, section 1).
REQUIRE_AUID = True

JD_MINUS_MJD = 2400000.5

# Header of every api.delim answer (27 names, this order). Another header means the format
# changed; the plugin then raises ProviderResponseFormatError.
EXPECTED_COLUMNS = (
    "JD", "mag", "uncert", "band", "by", "comCode", "compStar1", "compStar2", "charts",
    "comment", "transformed", "airmass", "val", "cmag", "kmag", "starName", "obsAffil",
    "mtype", "adsRef", "digitizer", "credit", "obsID", "fainterThan", "obsType", "software",
    "obsName", "obsCountry",
)

# AAVSO band short name -> description, from view=api.bands (2026-12-10).
AAVSO_BANDS = {
    "Vis.": "Visual", "N/A": "Unknown", "RJ": "Johnson R", "IJ": "Johnson I",
    "HA": "Halpha", "HAC": "Halpha-continuum", "V": "Johnson V", "Blue-Vis.": "Blue",
    "Green-Vis.": "Green", "Red-Vis.": "Red", "Yellow-Vis.": "Yellow",
    "K": "K NIR 2.2micron", "H": "H NIR 1.6micron", "J": "J NIR 1.2micron",
    "SZ": "Sloan z", "B": "Johnson B", "STU": "Stromgren u", "STV": "Stromgren v",
    "STB": "Stromgren b", "STY": "Stromgren y", "STHBW": "Stromgren Hbw",
    "STHBN": "Stromgren Hbn", "R": "Cousins R", "SU": "Sloan u", "SG": "Sloan g",
    "SR": "Sloan r", "SI": "Sloan i", "ZS": "PanSTARRS Z-short", "Y": "PanSTARRS Y",
    "I": "Cousins I", "TB": "Tri-Color Blue", "TG": "Tri-Color Green", "TR": "Tri-Color Red",
    "MA": "Optec Wing A", "MB": "Optec Wing B", "MI": "Optec Wing C", "GG": "GAIA G",
    "Orange": "Orange (Liller)", "U": "Johnson U", "CV": "Unfiltered with V Zeropoint",
    "CR": "Unfiltered with R Zeropoint",
}

# AAVSO band short name -> filter identifier (photDM:PhotometryFilter.identifier).
# Hardcoded and reviewed by hand (agreed 2026-12-10). The starting map holds only ids found
# both in the SVO Filter Profile Service and in the UPJS filter table filters.main
# (ivo://astro.upjs/filters/q/main), and follows the package's Generic/Bessell.* for UBVRI.
# A band that is not listed gets no filter identifier. Candidates for the review are listed
# in docs/providers/aavso_aid.md, section 3.
AAVSO_BAND_FILTER_IDENTIFIER = {
    "U": "Generic/Bessell.U",
    "B": "Generic/Bessell.B",
    "V": "Generic/Bessell.V",
    "R": "Generic/Bessell.R",
    "I": "Generic/Bessell.I",
    "SU": "SLOAN/SDSS.u",
    "SG": "SLOAN/SDSS.g",
    "SR": "SLOAN/SDSS.r",
    "SI": "SLOAN/SDSS.i",
    "SZ": "SLOAN/SDSS.z",
}

# AAVSO Data Usage Guidelines, 2025-10-01, page 2, AID row. "[photometric, spectroscopic,
# solar, exoplanet]" is reduced to "photometric" for this database.
ACKNOWLEDGEMENT = (
    "We gratefully acknowledge the contributions of the AAVSO observer community, whose "
    "photometric data and metadata resources were used in this study and made available "
    "through the AAVSO's scientific archives."
)
FACILITY_KEYWORD = "AAVSO (AID)"
DATA_USAGE = (
    "AAVSO Data Usage Guidelines (2025-10-01): acknowledge the individual observers (when the "
    "data are critical to the research, include the relevant observers as co-authors; their "
    "observer codes are in column 'by', contact aavso@aavso.org); acknowledge the AAVSO in the "
    "publication; use the facility keyword 'AAVSO (AID)'; notify aavso@aavso.org of any "
    "publication using AAVSO data."
)

CACHE_DIR = Path(
    os.environ.get(
        "AAVSO_AID_CACHE_DIR",
        str(Path(__file__).resolve().parents[3] / "cache" / "lc_providers" / "aavso_aid"),
    )
)


def band_filter_name(band: str) -> str:
    """Returns the catalogue filter label of an AAVSO band.

    Args:
        band (str): AAVSO band short name (for example ``V`` or ``Vis.``).

    Returns:
        str: ``AAVSO <band>``.
    """
    return f"{FILTER_NAME_PREFIX} {band}"
