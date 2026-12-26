"""Constants of the ZTF forced photometry plugin, with their sources.

"The guide" is Masci, Laher et al., *The ZTF Forced-Photometry Service* (draft 2023-05-30),
https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_zfps_userguide.pdf.
"""

from __future__ import annotations

DISPLAY_NAME = "ZTF forced photometry"
HOST = "ztfweb.ipac.caltech.edu"
BASE_URL = f"https://{HOST}"
PORTAL_URL = f"{BASE_URL}/batchfp.html"  # guide, section 3.1
GUIDE_URL = "https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_zfps_userguide.pdf"
SUBMIT_URL = f"{BASE_URL}/cgi-bin/batchfp.py/submit"  # guide, Appendix A
# The user's e-mail and password travel in the query of this address (guide, Appendix B):
# it must never be shown, logged or put into an error.
STATUS_URL = f"{BASE_URL}/cgi-bin/getBatchForcedPhotometryRequests.cgi"
# ZTF's shared account for all users, printed in the guide (section 3.1); not a secret of
# the user. The user's own login is the e-mail and the password ("userpass").
SHARED_AUTH = ("ztffps", "dontgocrazy!")
TIMEOUT_SECONDS = 120.0  # the guide: status queries "can take several minutes"

# Result files are below this path, at HOST (guide, Appendix B).
RESULT_PATH_PATTERN = r"/ztf/ops/forcedphot/lc/[A-Za-z0-9_/.-]+_lc\.txt"

# "the official ZTF-survey start date is 2018-03-17 00:00:00.0 UT (JD = 2458194.5 days)"
# (guide, section 3.1): the start sent when the caller gives none.
SURVEY_START_JD = 2458194.5
MJD_ORIGIN = 2400000.5

# The list of jobs "is remade at the top of each hour" and keeps "a 30-day sliding-window
# history" (guide, section 3.2).
LIST_DELAY_HOURS = 2.0
LIST_DAYS = 30

# A job of the list is ours when its position is within this distance of the position we
# would send now (the guide's script rounds to 7 decimals, 0.36 mas in Dec).
MATCH_ARCSEC = 0.1

# Filters of the result file and of the ZTF DR24 light curves (providers/ztf/config.py).
FILTERS = ("ZTF_g", "ZTF_r", "ZTF_i")

NO_VALUE = -99999.0  # written where there is no measurement (procstatus 55, our result)
SNT = 3.0  # guide, section 6.4: below it the guide gives an upper limit
SNU = 5.0  # guide, section 6.4: "We recommend SNT = 3 and SNU = 5"; the limit is SNU sigma
REFERENCE_MAX_ARCSEC = 1.0  # guide, section 6.5: dnearestrefsrc < 1 arcsec
CITATION = (
    "Masci et al. 2019, PASP 131, 018003; Masci et al. 2023, arXiv:2305.16279 "
    "(ZTF Forced-Photometry Service)"
)
