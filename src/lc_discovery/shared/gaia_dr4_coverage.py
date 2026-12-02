"""Coverage for the Gaia DR4 epoch-photometry mission.

TO CONFIRM: the DR4 archive and its Registry record were not yet live when
this was written (release day 2 December 2026); temporal and spectral limits
are left unknown rather than carried over from DR3. Settle with the
maintainer once a Registry record or the data release documentation gives
the observing window and the DR4 passband definitions.
"""

from __future__ import annotations

from lc_discovery.coverage import ALL_SKY_MOC, WAVEBAND_OPTICAL, MissionCoverage

# Space: Gaia is an all-sky mission. Time and spectrum: TO CONFIRM (see module
# docstring); DR4 covers a longer observing baseline than DR3, so the DR3
# interval must not be reused here.
GAIA_DR4_EPOCH_PHOTOMETRY_COVERAGE = MissionCoverage(
    spatial=ALL_SKY_MOC,
    temporal=None,
    spectral=None,
    waveband=WAVEBAND_OPTICAL,
)
