"""Configuration for the MMT-9 plugin."""

from __future__ import annotations

PROVIDER_ID = "mmt9"
DISPLAY_NAME = "MMT-9"
SURVEY = "MMT-9"
EXPORT_PROFILE = PROVIDER_ID

# Pages and help text: http://survey.favor2.info/favor2/search/photometry (2026-12-16)
ARCHIVE_URL = "http://survey.favor2.info/favor2/photometry"
TIMEOUT_SECONDS = (10, 150)  # to connect, to read; a first answer took 65 s
# A proxy that gave up while the archive was still working; asked once more.
PREPARING_STATUS = (502, 504)

DEFAULT_RADIUS_ARCSEC = 30.0
MAX_RADIUS_ARCSEC = 180.0

# The archive measures the stars of Gaia DR2 brighter than G = 14 at fixed positions, equal in
# all years (epoch J2015.5). Within one star the positions agree to a fraction of an arcsecond; a
# pixel has 16 arcsec, so two stars of the list this close are one object for the camera.
SAME_STAR_ARCSEC = 2.0
# Objects that are not in that list are detected on the images and their positions scatter. They
# are collected around the searched position; 15 arcsec is the default radius of the archive.
UNCATALOGUED_RADIUS_ARCSEC = 15.0

# The archive has two magnitudes. "The stored magnitude has the zero point applied but not the color
# term": Mag is in white light (the archive calls it the Clear filter), not in V. MagCalib has the
# colour term too: "The resulting magnitudes are in the Johnson V system, as the Clear band is
# closest to it." Which V curve is meant is asked in the letter to the author.
CLEAR_NAME = "Clear"
FILTER_NAME = "V"
FILTER_IDENTIFIER = "Generic/Johnson.V"
# SVO Filter Profile Service, Generic/Johnson.V (2026-12-16). Our choice: the archive gives no
# zero point in Jy.
MAG_SYS = "Vega"
FILTER_ZP_FLUX_JY = 3617.5031467419
FILTER_EFFECTIVE_WAVELENGTH_M = 5467.5739972259e-10

# A star of the catalogue is asked for with this radius, so that no other star of it gets in.
STAR_RADIUS_ARCSEC = 3.0

MJD_ORIGIN = 2400000.5
# The archive states neither; both are written as UNKNOWN. Local time is excluded: the eclipses of
# AA And come 60 +- 66 s from those in the UTC times of FRAM (2026-12-16). TT is not excluded.
TIMESCALE = None
REFPOSITION = None
