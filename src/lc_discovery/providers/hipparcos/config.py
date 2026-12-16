"""Configuration for the Hipparcos plugin."""

from __future__ import annotations

PROVIDER_ID = "hipparcos"
DISPLAY_NAME = "Hipparcos"
EXPORT_PROFILE = PROVIDER_ID
SURVEY = "Hipparcos"

# ESA (1997), The Hipparcos and Tycho Catalogues, SP-1200, Volume 1.
VOLUME_1_URL = (
    "https://www.cosmos.esa.int/documents/532822/552851/vol1_all.pdf/"
    "99adf6e3-6893-4824-8fc2-8d3c9cbba2b5"
)
# For descriptions in the file: the VOTable writer breaks words longer than its lines.
CATALOGUE_PAGE_URL = "https://www.cosmos.esa.int/web/hipparcos/catalogues"
SEARCH_PAGE_URL = "https://hipparcos-tools.cosmos.esa.int/HIPcatalogueSearch.html"

# Star list: the main catalogue, in ESA's Gaia archive.
TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
STAR_TABLE = "public.hipparcos"

FILTER_NAME = "Hp"
FILTER_IDENTIFIER = "Hipparcos/Hipparcos.Hp"
# SVO Filter Profile Service, 2026-12-16.
FILTER_ZP_FLUX_JY = 3680.7937462485
FILTER_EFFECTIVE_WAVELENGTH_M = 4901.702943868e-10
MAG_SYS = "Vega"

# Field HT1: "BJD(TT), (barycentric) Julian Date (TT)-2 440 000.0 (days)". HH11 is the same.
TIMEORIGIN = 2440000.0
TIMESCALE = "TT"
REFPOSITION = "BARYCENTER"

# Positions and proper motions are given for this epoch (Volume 1, Fields H8-9 and H12-13).
CATALOGUE_EPOCH = 1991.25
# The fastest star, HIP 87937, has 10.358 arcsec/yr in the star list (2026-12-16).
MAX_PROPER_MOTION_ARCSEC_PER_YEAR = 10.5
CENTRE_EPOCH_RANGE = (1900.0, 2100.0)  # as in gaia_dr4_esac

# Type of variability, Volume 1, Field H52 (shortened).
VARIABILITY_TYPES = {
    "C": "not detected as variable",
    "D": "duplicity-induced variability",
    "M": "possible micro-variable",
    "P": "periodic variable",
    "R": "revised colour index",
    "U": "unsolved variable",
}
# What the photometry refers to, Volume 1, Field H48; letters are components.
COMBINED_PHOTOMETRY = {
    "*": "The photometry is the combined light of a double system.",
    "-": "The photometry is the combined light of a multiple system.",
}

# Light curves: the Hipparcos Epoch Photometry Annex, one page for each star.
LIGHTCURVE_URL = "https://hipparcos-tools.cosmos.esa.int/cgi-bin/HIPcatalogueSearch.pl"
LIGHTCURVE_TIMEOUT_SECONDS = 60

# Transits with one of these bits are in general not photometrically accepted (Volume 1, Field
# HH5): "if any of bits 3-5 or 7-8 in Field HT4 were set". For some double stars, transits with
# bit 4 were accepted too.
REJECTED_FLAG_BITS = (3, 4, 5, 7, 8)
DOUBLE_STAR_FLAG_BIT = 4
