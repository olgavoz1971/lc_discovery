"""ASAS-3 lightcurve plugin."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.base import MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.asas3 import config
from lc_discovery.providers.asas3.catalog import catalog_from_stars, read_key_payload
from lc_discovery.providers.asas3.lightcurve import fetch_star
from lc_discovery.providers.asas3.search import search_position
from lc_discovery.providers.asas3.votable import issue_votable
from lc_discovery.shared.sky_zones import ASAS3_MOC


class Asas3Provider(MissionLightcurveProvider):
    """ASAS-3 V-band photometry from the Warsaw archive (no provider-side cache)."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.EXPORT_PROFILE
    summary = "ASAS-3 (All Sky Automated Survey, third stage): small wide-field cameras at Las Campanas, Chile, that watched the whole southern sky for bright variable stars, 2000 to 2009."
    description = (
        "ASAS-3 (All Sky Automated Survey, third stage): small wide-field cameras at Las Campanas, "
        "Chile, that watched the whole southern sky for bright variable stars.\n"
        "Where from: the ASAS-3 Photometric V-band Catalogue of the Warsaw University Observatory "
        "(https://www.astrouw.edu.pl/asas/).\n"
        "Bands: V, calibrated with Tycho stars to Johnson V. The archive: \"no color correction\", accurate "
        "on average to about 0.05 mag; a star of unusual colour can have an offset. "
        "The zero point in Jy (SVO Generic/Johnson.V) is our choice.\n"
        "Time coverage: November 2000 to December 2009. Times are HJD of the start of the 180 s "
        "exposure. The archive does not name the time scale; UTC was found by this package.\n"
        "Sky: south of declination +28 degrees.\n"
        "Objects: about 15 million light curves of stars between about 8 (saturation) and 14 mag. "
        "The pixels are 15 arcsec wide, so a close neighbour can add its light.\n"
        "Please check the data before use. A light curve contains every entry of the archive "
        "within 25 arcsec, also other stars: the column is_requested is 1 for the star you asked "
        "for and 0 for the others; use it to remove rows. In crowded fields most rows can belong "
        "to other stars. The errors are averages for the whole frame, not for the star: too large "
        "for bright stars and too small for faint ones. The same star can have an offset of 0.1 "
        "to 0.2 mag between two fields (column field). Rows without a measurement are kept, with "
        "empty magnitudes. The column mag has the aperture the archive chose; mag_0 to mag_4 have "
        "all five.\n"
        "Search: position only, radius at most 1 degree; the nearest 100 stars are listed. Find "
        "the position of a name first, for example with Simbad.\n"
        "Reference: Pojmanski (1997), AcA 47, 467 (1997AcA....47..467P); Pojmanski (2002), "
        "AcA 52, 397 (2002AcA....52..397P)."
        "\nSearch row columns: distance_arcsec, ra_deg, dec_deg, object_name, filter_name, "
        "filter_identifier, n_points, mag, survey, provider_note and lc_key are always filled. "
        "The position comes from the rounded name of the star and can be 8 arcsec off. n_points is "
        "the archive's approximate number of measurements; many stars have only 1. Empty: t_min, "
        "t_max, object_class, period, epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Time: 20 November 2000 is the first date seen in the files; the archive's pages name
    # December 2009 (main page) and December 2010 (page "catalogues") as the last month, and
    # the later one is used. Sky: 512 fields with centres up to +24 degrees
    # (https://www.astrouw.edu.pl/asas/fields.html), "south of +28". Spectrum: the limits of
    # Generic/Johnson.V at SVO, 4698 to 7204 angstrom.
    coverage = MissionCoverage(
        spatial=ASAS3_MOC,
        temporal=((51868.0, 55562.0),),
        spectral=((2.7574e-19, 4.2283e-19),),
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
        """Returns the default cone radius, two ASAS pixels.

        Returns:
            float: Radius in arcseconds.
        """
        return 30.0

    def discovery_cone_limit_entity_label(self) -> str:
        """Returns wording for cone truncation notices.

        Returns:
            str: Entity label for the row cap.
        """
        return "ASAS-3 stars; only the nearest 100 are listed"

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
            astropy.table.Table: The nearest stars by distance (possibly empty).

        Raises:
            ValueError: The radius is too large, or the archive failed.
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
            bytes: VOTable with every row the archive gives.

        Raises:
            ValueError: The key is invalid, or the archive failed.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        designation = read_key_payload(decode_lc_key(lc_key)["payload"])
        return issue_votable(fetch_star(designation), designation=designation)
