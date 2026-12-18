"""MMT-9 (Mini-MegaTORTORA) lightcurve plugin."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.base import MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import ONGOING_MJD_END, WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.mmt9 import config
from lc_discovery.providers.mmt9.catalog import catalog_from_stars, read_key_payload
from lc_discovery.providers.mmt9.measurements import fetch_light_curve
from lc_discovery.providers.mmt9.search import search_position
from lc_discovery.providers.mmt9.votable import issue_votable
from lc_discovery.shared.sky_zones import MMT9_MOC


class Mmt9Provider(MissionLightcurveProvider):
    """White-light photometry of the MMT-9 sky survey (no provider-side cache)."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.EXPORT_PROFILE
    summary = "MMT-9 (Mini-MegaTORTORA): nine wide-field cameras in the Caucasus, Russia (Kazan Federal University); its sky survey with exposures of mostly 20 to 60 seconds."
    description = (
        "MMT-9 (Mini-MegaTORTORA): nine wide-field cameras in the Caucasus, Russia, owned by the Kazan "
        "Federal University. This is its sky survey with exposures of mostly 20 to 60 seconds.\n"
        "Where from: the MMT-9 Sky Survey archive (http://survey.favor2.info/favor2/).\n"
        "Bands: white light. Two magnitudes: mag in white light with a zero point set by V, and mag_calib "
        "corrected by the archive to Johnson V. Only mag_calib has a zero point in Jy (SVO "
        "Generic/Johnson.V, our choice).\n"
        "Time coverage: from June 2014, still observing. Times are MJD. The archive names neither the "
        "time scale nor the moment of the exposure, nor a heliocentric or barycentric correction.\n"
        "Sky: north of declination about -30 to -39 degrees, in one place to -44.\n"
        "Objects: stars of Gaia DR2 brighter than G = 14. Other objects that were detected on the images "
        "near the position are given together in one row, \"not in catalogue\".\n"
        "Please check the data before use. Only measurements that pass the quality cuts of the archive "
        "are given; the VOTable says how many were left out and has the address of the full table. "
        "Expect a scatter of about 0.05 mag at 11 mag, twice the stated errors. The pixels have 16 "
        "arcsec, so close neighbours add their light. Stars are measured at their position of 2015.5 in "
        "all years: a star with a large proper motion seems to fade. A row with few measurements can be "
        "false. The archive corrects mag_calib with a B-V that it fits to the light curve; it can be wrong, so "
        "compare it with the known B-V of the star.\n"
        "Search: position only, radius at most 180 arcsec. The first search of a position can take some "
        "minutes. Find the position of a name first, for example with Simbad.\n"
        "Reference: Karpov et al. (2018), Astronomische Nachrichten 339, 375 (10.1002/asna.201813509)."
        "\nSearch row columns: one row for each star. distance_arcsec, ra_deg, dec_deg (epoch 2015.5; the "
        "searched position for \"not in catalogue\"), object_name (made of the position), filter_name, "
        "n_points and mag (number and median of all measurements, also those that "
        "the light curve leaves out), t_min, t_max, survey, provider_note and lc_key are always filled. "
        "Empty: filter_identifier, object_class, period, epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Time: "Archive covers nights from 2014_06_04" (first page, 2026-12-16). Spectrum: the response
    # in white light is not given.
    coverage = MissionCoverage(
        spatial=MMT9_MOC,
        temporal=((56812.0, ONGOING_MJD_END),),
        spectral=None,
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
        """Returns the default cone radius.

        Returns:
            float: Radius in arcseconds.
        """
        return config.DEFAULT_RADIUS_ARCSEC

    def max_discovery_search_radius_deg(self) -> float:
        """Returns the largest cone radius; the search downloads all measurements inside.

        Returns:
            float: Upper bound in degrees.
        """
        return config.MAX_RADIUS_ARCSEC / 3600.0

    def discovery_cone_limit_entity_label(self) -> str:
        """Returns wording for cone truncation notices.

        Returns:
            str: Entity label for the row cap.
        """
        return "MMT-9 stars; only the nearest 100 are listed"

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
        """Searches the archive by position.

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
            astropy.table.Table: One row for each star (possibly empty).

        Raises:
            ValueError: The radius is too large, or the archive failed.
        """
        if ra_deg is None or dec_deg is None or radius_arcsec is None:
            return empty_catalog_table()
        stars = search_position(
            *self._require_cone_search(ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec)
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
            bytes: VOTable with the measurements that pass the quality cuts of the archive.

        Raises:
            ValueError: The key is invalid, the archive failed or has no good measurement.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        ra, dec, catalogued = read_key_payload(decode_lc_key(lc_key)["payload"])
        archive = fetch_light_curve(ra, dec, catalogued=catalogued)
        if not archive["good"].any():
            raise ValueError(
                f"{self.display_name}: none of the {len(archive)} measurements of this star passes the "
                "quality cuts of the archive."
            )
        return issue_votable(archive, ra_deg=ra, dec_deg=dec, catalogued=catalogued)
