"""Configuration for the ASAS-3 plugin."""

from __future__ import annotations

PROVIDER_ID = "asas3"
DISPLAY_NAME = "ASAS-3"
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
