"""NGTS DR2 lightcurve plugin."""

from __future__ import annotations

import logging

from astropy.table import Table

from lc_discovery.base import MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.ngts_dr2 import config
from lc_discovery.providers.ngts_dr2.archive import (
    fetch_star,
    find_stars_with_counts,
    search_position,
)
from lc_discovery.providers.ngts_dr2.votable import (
    assignment_check,
    catalog_from_stars,
    issue_votable,
    summarise,
)
from lc_discovery.shared.sky_zones import NGTS_DR2_MOC


logger = logging.getLogger(__name__)


class NgtsDr2Provider(MissionLightcurveProvider):
    """NGTS DR2 photometry from the ESO catalogue TAP service (no provider-side cache)."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.EXPORT_PROFILE
    summary = "NGTS (Next Generation Transit Survey), data release 2: twelve 20 cm telescopes at Paranal, Chile, that look for small transiting planets of bright stars."
    description = (
        "NGTS (Next Generation Transit Survey), data release 2: twelve 20 cm telescopes at "
        "Paranal, Chile, that look for small transiting planets of bright stars.\n"
        "WARNING: some light curves do not fit their star in the star list of the same release, and "
        "may belong to another star. In a test on 2026-12-16, 28 of the 72 fields were affected. In "
        "the one original file that was checked, the light curves have the names of other stars. "
        "Search rows of these fields have a warning (provider_note). Every downloaded light curve is "
        "compared with the star list; a wrong one has a warning at the start of the table description "
        "and in the INFO assignment_check, with the star that fits, if there is exactly one. The "
        "light curve is issued in any case, and its name is not changed.\n"
        "Where from: the ESO catalogue service (https://archive.eso.org/tap_cat).\n"
        "Bands: one broad band, 520 to 890 nm. Only relative photometry: flux in adu/s without a "
        "zero point, so there are no magnitudes.\n"
        "Time coverage: September 2015 to April 2018, each field for 4 to 15 months. One 10 s "
        "exposure every 13 s; times are HJD in UTC, the middle of the exposure.\n"
        "Sky: 72 separate fields of 2.8 x 2.8 degrees between declination -66 and +10.\n"
        "Objects: 628 268 stars brighter than 16 mag. The aperture has a radius of 15 arcsec, so "
        "close neighbours add their light.\n"
        "Size: a light curve has 63 000 to 248 000 points; download and display take longer than "
        "for other plugins.\n"
        "Search: position only, radius at most 1 degree; the nearest 100 stars are listed. Find the "
        "position of a name first, for example with Simbad.\n"
        "Reference: Wheatley et al. (2018), MNRAS 475, 4476 (2018MNRAS.475.4476W)."
        "\nSearch row columns: distance_arcsec, ra_deg, dec_deg, object_name, filter_name, "
        "filter_identifier, n_points, mag, survey, provider_note and lc_key are always filled. mag is "
        "ESO's catalogue magnitude in the NGTS band, not a mean of the light curve. Empty: t_min, "
        "t_max, object_class, period, epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Release description (config.RELEASE_URL): "21-Sep-2015 to 01-Apr-2018"; the fields are in
    # its Table 2. Spectrum: the limits of Paranal/NGTS.NGTS at SVO, 5125.7 to 8972.6 angstrom.
    coverage = MissionCoverage(
        spatial=NGTS_DR2_MOC,
        temporal=((57286.0, 58210.0),),
        spectral=((2.2139e-19, 3.8755e-19),),
        waveband=WAVEBAND_OPTICAL,
    )
    capabilities = MissionCapabilities(
        supports_cone_search=True,
        supports_name_resolve=False,
        supports_id_lookup=False,
        supports_force_refresh=True,
        provides_catalog_epoch_period=False,
        supports_discovery_time_filter=False,
        discovery_catalog_includes_n_points=True,
    )
    is_mock = False

    def default_search_radius_arcsec(self) -> float:
        """Returns the default cone radius, the radius of the aperture.

        Returns:
            float: Radius in arcseconds.
        """
        return 15.0

    def discovery_cone_limit_entity_label(self) -> str:
        """Returns wording for cone truncation notices.

        Returns:
            str: Entity label for the row cap.
        """
        return "NGTS stars; only the nearest 100 are listed"

    def search_catalog(
        self,
        *,
        ra_deg: float | None = None,
        dec_deg: float | None = None,
        radius_arcsec: float | None = None,
        object_name: str | None = None,
        archive_id: str | None = None,
        time_start_mjd: float | None = None,
        time_end_mjd: float | None = None,
        **mission_options,
    ) -> Table:
        """Searches the star list by position.

        A search by name or archive id alone gives an empty table, so the caller goes on
        to its own name resolver.

        Args:
            ra_deg (float, optional): ICRS right ascension in degrees.
            dec_deg (float, optional): ICRS declination in degrees.
            radius_arcsec (float, optional): Radius in arcseconds.
            object_name (str, optional): Ignored.
            archive_id (str, optional): Ignored.
            time_start_mjd (float, optional): Ignored; time filtering is unsupported.
            time_end_mjd (float, optional): Ignored; time filtering is unsupported.
            **mission_options: Reserved for future provider options.

        Returns:
            astropy.table.Table: The nearest stars by distance (possibly empty).

        Raises:
            ValueError: The radius is too large, or the service failed.
        """
        if ra_deg is None or dec_deg is None or radius_arcsec is None:
            return empty_catalog_table()
        stars = search_position(
            *self._require_cone_search(
                ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
            )
        )
        return self.finalize_discovery_catalog(
            catalog_from_stars(stars[: self.max_discovery_catalog_rows()]),
            cone_query_row_count=len(stars),
        )

    def fetch_lightcurve(
        self,
        lc_key: str,
        *,
        force_refresh: bool = False,
        discovery_context=None,
    ) -> bytes:
        """Downloads the light curve of one star.

        Args:
            lc_key (str): Serialised fetch handle from a catalogue row.
            force_refresh (bool): Accepted for API compatibility; nothing is cached.
            discovery_context: Accepted for API compatibility; not used.

        Returns:
            bytes: VOTable; a light curve that does not fit its star has a warning.

        Raises:
            ValueError: The key is invalid, or the service failed.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        source_id = str(decode_lc_key(lc_key)["payload"].get("source_id") or "")
        star, rows = fetch_star(source_id)
        curve = summarise(rows)
        same_counts = None
        if curve.flag_counts != star.flag_counts:
            try:
                same_counts = find_stars_with_counts(star.n_points, curve.flag_counts)
            except ValueError as exc:  # only a suggestion: the light curve is issued without it
                logger.warning("%s: no search for the star that fits: %s", self.display_name, exc)
        return issue_votable(star, rows, *assignment_check(star, curve, same_counts))
