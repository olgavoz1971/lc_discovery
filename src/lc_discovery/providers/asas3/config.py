"""Configuration for the ASAS-3 plugin."""

from __future__ import annotations

PROVIDER_ID = "asas3"
DISPLAY_NAME = "ASAS-3"
EXPORT_PROFILE = PROVIDER_ID
SURVEY = "ASAS-3"

ASAS_URL = "https://www.astrouw.edu.pl/cgi-asas"
ASAS_TIMEOUT_SECONDS = (10, 120)  # to connect, to read
ASAS_SOURCE = "asas3"

FILTER_NAME = "V"
FILTER_IDENTIFIER = "Generic/Johnson.V"

# A light curve request returns every entry this close to the position
# (https://www.astrouw.edu.pl/asas/explanations.html).
LIGHTCURVE_RADIUS_ARCSEC = 25.0

# Largest error of a position read from a designation "hhmmss+ddmm.m": half a second of
# right ascension at the equator (7.5) and 0.05 arcmin of declination (3) give 8.08.
DESIGNATION_ROUNDING_ARCSEC = 8.1

HJD_OFFSET = 2450000.0  # "HJD-2450000" in the header of every file
# 29.999 is "not measured" in the header of every file. 99.999 is explained nowhere and
# looks the same.
NOT_MEASURED = (29.999, 99.999)

ASAS_REFPOSITION = "HELIOCENTER"
# Our own result, the archive does not state it (2026-12-16): 12 variable stars compared with
# SuperWASP. See docs/providers/asas3.md, section 3.
ASAS_TIMESCALE = "UTC"

# Why Johnson: "converted to Johnson's V using V=v+const calibration only (no color correction)"; the
# constant comes from Tycho stars, "using V=VT-0.09 BT calibration"
# (https://www.astrouw.edu.pl/asas/explanations.html, 2026-12-17). No filter curve is named.
# The numbers are from the SVO Filter Profile Service, with all its digits; SVO calculates the zero
# point. Our choice: the archive gives none.
# https://svo2.cab.inta-csic.es/theory/fps/fps.php?PhotCalID=Generic/Johnson.V/Vega
MAG_SYS = "Vega"
FILTER_ZP_FLUX_JY = 3617.5031467419
FILTER_EFFECTIVE_WAVELENGTH_M = 5467.5739972259e-10
