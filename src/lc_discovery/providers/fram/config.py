"""Configuration for the FRAM plugin."""

from __future__ import annotations

PROVIDER_ID = "fram"
DISPLAY_NAME = "FRAM"
SURVEY = "FRAM"

# "plain GET endpoints, which scripts may query directly, with no login needed"
# (http://fram.fzu.cz/archive/search/photometry/, 2026-12-16)
VOTABLE_URL = "http://fram.fzu.cz/archive/photometry/votable"
TIMEOUT_SECONDS = (10, 120)  # to connect, to read
# The proxy of the archive gives up after 60 s, but the archive goes on and keeps its answer for
# ten minutes: the same request worked when it was repeated (2026-12-16).
PREPARING_STATUS = (502, 504)

# The archive has no star list. A light curve is every measurement this close to the position.
# At 10 arcsec 79 % of the rows of WASP-18 were lost (3176 of 14898 left, 2026-12-16).
DEFAULT_RADIUS_ARCSEC = 40.0
MAX_RADIUS_ARCSEC = 60.0

# Arcseconds in a pixel, by site and by the letters of the camera name. From the telescope
# descriptions at http://fram.fzu.cz/; the assignment of the names is from lcserver
# (https://github.com/karpov-sv/lcserver, lcserver/processing/fram.py).
PIXEL_SCALE_ARCSEC = {
    ("auger", "NF"): 0.92,
    ("auger", "WF"): 6.0,
    ("auger2", "WF"): 6.0,
    ("cta-n", "C"): 1.52,
    ("cta-n", "WF"): 14.1,
    ("cta-s0", "WF"): 14.1,
    ("cta-s1", "WF"): 14.1,
}
# A camera we do not know is treated as the coarsest one, as in lcserver.
UNKNOWN_PIXEL_SCALE_ARCSEC = 14.1
# How far from the position a measurement of the star can be, in pixels of its camera (lcserver).
MATCH_PIXELS = 2.5

# Band of the archive: SVO identifier. "N" is unfiltered and the system of "z" is not known.
# Bands that are not listed here are given to the user too, without an identifier.
BANDS = {
    "B": "Generic/Johnson.B",
    "V": "Generic/Johnson.V",
    "R": "Generic/Cousins.R",
    "I": "Generic/Cousins.I",
    "z": None,
    "N": None,
}
