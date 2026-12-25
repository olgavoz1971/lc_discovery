"""Constants of the ATLAS forced photometry plugin, with their sources."""

from __future__ import annotations

from dataclasses import dataclass

DISPLAY_NAME = "ATLAS forced photometry"
HOST = "fallingstar-data.com"
BASE_URL = f"https://{HOST}/forcedphot"
RESULT_PAGE = f"{BASE_URL}/resultdesc/"
FAQ_PAGE = f"{BASE_URL}/faq/"
TIMEOUT_SECONDS = 60.0
# A longer Retry-After is reported to the caller instead of waited for.
MAX_WAIT_SECONDS = 60

# Without mjd_min the server takes the last 30 days (get_mjd_min_default in
# https://github.com/lukeshingles/atlasserver, atlasserver/forcephot/models.py), so the
# plugin always sends one. This is 1995, before ATLAS.
WHOLE_HISTORY_MJD = 50000.0

# The text of the server for a position without images (result_file_problem in
# atlasserver/taskrunner/main.py). It is an answer, not a failure.
NO_DATA_MESSAGE = "No data returned"

MJD_ORIGIN = 2400000.5


@dataclass(frozen=True)
class AtlasFilter:
    """One filter of ATLAS.

    Attributes:
        name (str): Name in the issued file.
        identifier (str or None): Identifier of the SVO Filter Profile Service.
        wavelength_m (float or None): Effective wavelength of the same service, all digits.
    """

    name: str
    identifier: str | None = None
    wavelength_m: float | None = None


# https://svo2.cab.inta-csic.es/theory/fps/index.php?id=Misc/Atlas.cyan (and Misc/Atlas.orange),
# WavelengthEff, read 2026-12-17.
FILTERS = {
    "c": AtlasFilter("cyan", "Misc/Atlas.cyan", 5182.4187728719e-10),
    "o": AtlasFilter("orange", "Misc/Atlas.orange", 6629.8207075155e-10),
    "H": AtlasFilter("H-alpha"),
}
# Union of WavelengthMin of Misc/Atlas.cyan (4157.3333333333 angstrom) and WavelengthMax of
# Misc/Atlas.orange (8249.1777777778 angstrom), same SVO pages, read 2026-12-25; in joules with
# astropy.units.spectral. The filter H has no profile and is left out.
SPECTRAL_J = ((2.408053154703675e-19, 4.778173165047171e-19),)
MAIN_FILTERS = ("c", "o")  # the result says so when one of these has no points

# m = -2.5 log10(uJy) + 23.9 (RESULT_PAGE): magnitude 0 is 3631 Jy.
ZERO_POINT_JY = 3631.0
MAG_SYS = "AB"
