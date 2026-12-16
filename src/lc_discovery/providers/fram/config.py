"""Configuration for the FRAM plugin."""

from __future__ import annotations

PROVIDER_ID = "fram"
DISPLAY_NAME = "FRAM"
SURVEY = "FRAM"
EXPORT_PROFILE = PROVIDER_ID

# "plain GET endpoints, which scripts may query directly, with no login needed"
# (http://fram.fzu.cz/archive/search/photometry/, 2026-12-16)
VOTABLE_URL = "http://fram.fzu.cz/archive/photometry/votable"
TIMEOUT_SECONDS = (10, 120)  # to connect, to read
# The proxy of the archive gives up after 60 s, but the archive goes on and keeps its answer for
# ten minutes: the same request worked when it was repeated (2026-12-16).
PREPARING_STATUS = (502, 504)

# The archive has no star list. A light curve is every measurement this close to the position, and
# the measured positions on the wide-field cameras move by tens of arcseconds. Each band is given
# twice, so that the user can choose: radius in arcseconds and the text of the result table.
# V band of three stars, clean points at 3, 10 and 40 arcsec (2026-12-16): AA And 213, 397, 909;
# WASP-18 199, 573, 2924; RR Lyr 32, 693, 1177.
RADII_ARCSEC = {
    10.0: "10 asec",
    40.0: "40 asec",
}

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
# SVO Filter Profile Service, Vega system (2026-12-16): ZeroPoint in Jy and WavelengthEff in
# metres. Our choice: the archive gives neither a zero point nor a magnitude system.
MAG_SYS = "Vega"
CALIBRATION = {
    "B": (4323.9083402529, 4369.5312126406e-10),
    "V": (3617.5031467419, 5467.5739972259e-10),
    "R": (3072.8287108195, 6357.3538564366e-10),
    "I": (2452.0236969678, 7828.6503589813e-10),
}
BAND_UCD = {"B": "em.opt.B", "V": "em.opt.V", "R": "em.opt.R", "I": "em.opt.I"}

MJD_ORIGIN = 2400000.5
# The column "time" of the archive is "UTC date and time of the exposure" and equals "mjd".
TIMESCALE = "UTC"
# Not stated by the archive: refposition is written as UNKNOWN.
REFPOSITION = None
