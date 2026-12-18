"""SuperWASP DR1 lightcurve plugin."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.base import MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.superwasp_dr1 import config
from lc_discovery.providers.superwasp_dr1.catalog import catalog_from_objects, read_key_payload
from lc_discovery.providers.superwasp_dr1.lightcurve import fetch_series
from lc_discovery.providers.superwasp_dr1.search import search_position
from lc_discovery.providers.superwasp_dr1.votable import issue_votable
from lc_discovery.shared.sky_zones import SUPERWASP_DR1_MOC


class SuperWaspDr1Provider(MissionLightcurveProvider):
    """SuperWASP DR1 photometry from the CERIT-SC archive (no provider-side cache)."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.EXPORT_PROFILE
    summary = "SuperWASP (Wide Angle Search for Planets): wide-field cameras on La Palma and in South Africa that looked for transiting planets of bright stars."
    description = (
        "SuperWASP (Wide Angle Search for Planets): wide-field cameras on La Palma and in South "
        "Africa that looked for transiting planets of bright stars.\n"
        "Where from: the public archive of WASP DR1 at CERIT-SC (https://wasp.cerit-sc.cz).\n"
        "Bands: one broad band, 400 to 700 nm. In 2004 there was no filter; these points are a "
        "separate light curve without a filter identifier.\n"
        "Time coverage: 2004 to 2008. Times are HJD; the archive does not name the time scale, "
        "and UTC was found by this package.\n"
        "Sky: declination +20 to +66 and -20 to almost -90 degrees; crowded fields near the "
        "Galactic plane were mostly avoided. Not every field inside these limits was observed, "
        "so a search there can be empty.\n"
        "Objects: about 18 million. The pixels are 13.7 arcsec wide, so a close neighbour can "
        "add its light.\n"
        "Please check the data before use. The archive's values are issued unchanged, and some "
        "are wrong. Where flag is 0, the correction between cameras and years was not made, and "
        "the corrected flux is normally a copy of the uncorrected one; such points can be "
        "offset. The uncorrected flux has a different offset for each camera and year. Faint "
        "stars can have negative flux errors, and points with a negative "
        "uncorrected flux (flux2) but a positive corrected one (flux). For this reason the "
        "light curve also has flux2, flag, camera, exposure_id, ccdx and ccdy: use them to check "
        "and correct it.\n"
        "Search: position only; the archive gives at most 50 objects. Find the position of a "
        "name first, for example with Simbad.\n"
        "Reference: Butters et al. (2010), A&A 520, L10 (2010A&A...520L..10B)."
        "\nSearch row columns: distance_arcsec, ra_deg, dec_deg, object_name, filter_name, "
        "survey, provider_note and lc_key are always filled; mag (the archive's magnitude) when "
        "given. One object has one row, or two when it was observed both in 2004 and later. A "
        "single row has t_min, t_max (MJD) and n_points. Of two rows, the 2004 one has only "
        "t_min and the later one only t_max, and the note gives the total number of points. "
        "filter_identifier is empty for 2004. Empty: object_class, period, epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Time: 2 May 2004 (Butters et al. 2010, section 3) to the night of 9 August 2008.
    # Sky: the declination limits of the paper (section 3), +20 to +66 and -20 to the pole.
    # Not every field inside them was observed; an empty search there is normal.
    # Spectrum: the limits of
    # WASP/SuperWASP.SW at SVO, 4012.5 to 7502.5 angstrom; the 2004 data reach further.
    coverage = MissionCoverage(
        spatial=SUPERWASP_DR1_MOC,
        temporal=((53127.0, 54689.0),),
        spectral=((2.6477e-19, 4.9507e-19),),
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
        """Returns the default cone radius, about two WASP pixels.

        Returns:
            float: Radius in arcseconds.
        """
        return 30.0

    def discovery_cone_query_row_limit(self) -> int:
        """Returns the archive's own limit of objects in one search.

        Returns:
            int: Largest number of objects.
        """
        return config.WASP_MAX_OBJECTS

    def discovery_cone_limit_entity_label(self) -> str:
        """Returns wording for cone truncation notices.

        Returns:
            str: Entity label for the row cap.
        """
        return "SuperWASP objects"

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
            astropy.table.Table: Rows by distance (possibly empty).

        Raises:
            ValueError: The radius is too large, or the archive failed.
        """
        if ra_deg is None or dec_deg is None or radius_arcsec is None:
            return empty_catalog_table()
        objects = search_position(
            *self._require_cone_search(
                ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
            )
        )
        return self.finalize_discovery_catalog(
            catalog_from_objects(objects), cone_query_row_count=len(objects)
        )

    def fetch_lightcurve(
        self,
        lc_key: str,
        *,
        force_refresh: bool = False,
        discovery_context=None,
    ) -> bytes:
        """Downloads one series of an object.

        Args:
            lc_key (str): Serialised fetch handle from a catalogue row.
            force_refresh (bool): Accepted for API compatibility; nothing is cached.
            discovery_context: Accepted for API compatibility; not used.

        Returns:
            bytes: VOTable with the archive's values.

        Raises:
            ValueError: The key is invalid, the series has no points, or the archive failed.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        name, series = read_key_payload(decode_lc_key(lc_key)["payload"])
        return issue_votable(fetch_series(name, series), name=name, series=series)
