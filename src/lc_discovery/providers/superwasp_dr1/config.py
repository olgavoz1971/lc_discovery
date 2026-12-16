"""Configuration for the SuperWASP DR1 plugin."""

from __future__ import annotations

from dataclasses import dataclass

PROVIDER_ID = "superwasp_dr1"
DISPLAY_NAME = "SuperWASP"
EXPORT_PROFILE = PROVIDER_ID
SURVEY = "SuperWASP"

WASP_URL = "https://wasp.cerit-sc.cz"
WASP_TIMEOUT_SECONDS = (10, 120)  # to connect, to read
WASP_MAX_OBJECTS = 50  # "At most 50 nearest objects may be specified."
WASP_MAX_RADIUS_DEG = 4.0  # "Radius value is out of the allowed range of 0 and 4 arc degrees"


@dataclass(frozen=True)
class WaspSeries:
    """One of the two light curves an object can have.

    Attributes:
        code (str): Value in the ``lc_key``.
        filter_name (str): Name shown in the search results.
        filter_identifier (str): SVO filter id, or empty when there is no filter.
    """

    code: str
    filter_name: str
    filter_identifier: str


# Butters et al. 2010 (arXiv:1009.5306): "In 2004 the light was unfiltered"; "From 2006
# onwards a broadband filter was installed with a passband from 400 to 700 nm". The paper
# does not mention 2005.
FILTER_START = "2005-01-01"
UNFILTERED = WaspSeries("unfiltered", "WASP unfiltered (2004)", "")
FILTERED = WaspSeries("filtered", "WASP 400-700 nm", "WASP/SuperWASP.SW")
SERIES_BY_CODE = {series.code: series for series in (UNFILTERED, FILTERED)}

WASP_REFPOSITION = "HELIOCENTER"
# Our own result, the archive does not state it: TMID without the heliocentric correction is
# 14.0 s after the UTC exposure start in IMAGEID (five stars, 2004 to 2008), the middle of a
# 30 s exposure. In TT it would be about 79 s.
WASP_TIMESCALE = "UTC"

# Butters et al. 2010, Eq. 2: mag = 15 - 2.5 log10(flux in micro Vega).
ZP_FLUX_MICRO_VEGA = 1.0
ZP_MAG = 15.0
MAG_SYS = "Vega"
# SVO Filter Profile Service, WASP/SuperWASP.SW (2026-12-15).
FILTER_ZP_FLUX_JY = 3544.0722307773
FILTER_EFFECTIVE_WAVELENGTH_M = 5451.7492670695e-10

ACKNOWLEDGEMENT = (
    "This paper makes use of data from the DR1 of the WASP data (Butters et al. 2010) as "
    "provided by the WASP consortium, and computational resources supplied by the project "
    '"e-Infrastruktura CZ" (e-INFRA CZ LM2018140) supported by the Ministry of Education, '
    "Youth and Sports of the Czech Republic."
)

TMID_JD_REF = 2453005.5  # zero of TMID: 2004-01-01T00:00:00 (Butters et al. 2010; FITS JD_REF)
