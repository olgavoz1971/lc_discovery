"""Hipparcos lightcurve plugin."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.base import MissionArchiveMatch, MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import ALL_SKY_MOC, WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.hipparcos import config, lightcurve
from lc_discovery.providers.hipparcos.catalog import catalog_from_stars, read_key_payload
from lc_discovery.providers.hipparcos.search import parse_hip, search_hip, search_position
from lc_discovery.providers.hipparcos.votable import issue_votable


class HipparcosProvider(MissionLightcurveProvider):
    """Hipparcos epoch photometry from ESA (no provider-side cache)."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.EXPORT_PROFILE
    summary = "Hipparcos: ESA's satellite that measured positions and distances of bright stars, and their brightness at every transit."
    description = (
        "Hipparcos: ESA's satellite that measured positions and distances of bright stars, and "
        "their brightness at every transit.\n"
        "Where from: the Hipparcos Epoch Photometry Annex at ESA "
        "(https://hipparcos-tools.cosmos.esa.int/HIPcatalogueSearch.html); the star list is the "
        "table public.hipparcos of ESA's Gaia archive.\n"
        "Bands: one broad optical band, Hp. The zero point in Jy (SVO Hipparcos/Hipparcos.Hp) is "
        "our choice.\n"
        "Time coverage: November 1989 to March 1993. Times are barycentric Julian Dates in TT.\n"
        "Sky: the whole sky.\n"
        "Objects: 118 204 stars, most of them brighter than 12 mag. A light curve has about 100 "
        "points, at most a few hundred.\n"
        "Please check the data before use. Suspicious transits are kept: the column is_accepted is "
        "1 for photometrically accepted transits and 0 for the others, the column flag says why. "
        "For double stars the light can be combined.\n"
        "Search: by HIP number (for example HIP 11767) or by position, radius at most 1 degree; "
        "the nearest 100 stars are listed. The catalogue positions are for the epoch J1991.25. "
        "Optional centre_epoch (Julian year, 1900 to 2100, default None): the epoch of the search "
        "position, for example 2000.0 for a position from Simbad; the stars are moved to it by "
        "their proper motions. None: nothing is moved, and stars with a large proper motion can be "
        "missed.\n"
        "Reference: ESA (1997), The Hipparcos and Tycho Catalogues, SP-1200 (1997ESASP1200.....E)."
        "\nSearch row columns: distance_arcsec (at J1991.25 or at centre_epoch; 0 for a search by "
        "number), ra_deg and dec_deg (always J1991.25), object_name, filter_name, "
        "filter_identifier, mag (median Hp), survey, provider_note and lc_key are always filled. "
        "object_class is the type of variability, where the catalogue gives it. period is cut to 2 "
        "decimals by the catalogue; the light curve file has the better value. Empty: t_min, t_max, "
        "n_points (the list gives only the accepted transits, see provider_note), epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Volume 1: "High-quality scientific data were acquired between November 1989 and March
    # 1993". Spectrum: the limits of Hipparcos/Hipparcos.Hp at SVO, 3411.8 to 8750 angstrom.
    coverage = MissionCoverage(
        spatial=ALL_SKY_MOC,
        temporal=((47831.0, 49078.0),),
        spectral=((2.2702e-19, 5.8224e-19),),
        waveband=WAVEBAND_OPTICAL,
    )
    capabilities = MissionCapabilities(
        supports_cone_search=True,
        supports_name_resolve=True,
        supports_id_lookup=True,
        supports_force_refresh=True,
        provides_catalog_epoch_period=False,
        supports_discovery_time_filter=False,
        discovery_catalog_includes_object_class=True,
        discovery_catalog_includes_n_points=False,
    )
    is_mock = False

    def discovery_cone_limit_entity_label(self) -> str:
        """Returns wording for cone truncation notices.

        Returns:
            str: Entity label for the row cap.
        """
        return "Hipparcos stars; only the nearest 100 are listed"

    def resolve_target_name(self, name: str) -> MissionArchiveMatch | None:
        """Reads a HIP number from the text the user typed.

        Args:
            name (str): For example ``HIP 11767``.

        Returns:
            MissionArchiveMatch or None: HIP number when recognised.
        """
        return self._match(name)

    def pick_archive_id_from_simbad(self, simbad_result) -> MissionArchiveMatch | None:
        """Picks the HIP number from Simbad's identifiers.

        Args:
            simbad_result (SimbadResolveResult): Shared Simbad resolve payload.

        Returns:
            MissionArchiveMatch or None: HIP number when Simbad lists one.
        """
        matches = (self._match(identifier) for identifier in simbad_result.identifiers)
        return next((match for match in matches if match is not None), None)

    @staticmethod
    def _match(text: str) -> MissionArchiveMatch | None:
        hip = parse_hip(str(text))
        if hip is None:
            return None
        return MissionArchiveMatch(archive_id=str(hip), match_kind="hip", matched_label=f"HIP {hip}")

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
        centre_epoch: float | None = None,
        **mission_options,
    ) -> Table:
        """Searches the star list by HIP number or by position.

        A HIP number, when given, wins over the position. Another name alone gives an empty
        table, so the caller goes on to its own name resolver.

        Args:
            ra_deg (float, optional): ICRS right ascension in degrees.
            dec_deg (float, optional): ICRS declination in degrees.
            radius_arcsec (float, optional): Radius in arcseconds.
            object_name (str, optional): ``HIP <number>``.
            archive_id (str, optional): HIP number, with or without ``HIP``.
            time_start_mjd (float, optional): Ignored; time filtering is unsupported.
            time_end_mjd (float, optional): Ignored; time filtering is unsupported.
            centre_epoch (float, optional): Epoch of the search position, Julian year. None:
                the catalogue positions (J1991.25) are used.
            **mission_options: Reserved for future provider options.

        Returns:
            astropy.table.Table: The nearest stars by distance (possibly empty).

        Raises:
            ValueError: Invalid radius or ``centre_epoch``, or the service failed.
        """
        hip = parse_hip(str(archive_id), number_alone=True) if archive_id is not None else None
        if hip is None and object_name is not None:
            hip = parse_hip(str(object_name))
        if hip is not None:
            return self.finalize_discovery_catalog(
                catalog_from_stars([(star, 0.0) for star in search_hip(hip)])
            )
        if ra_deg is None or dec_deg is None or radius_arcsec is None:
            return empty_catalog_table()
        stars = search_position(
            *self._require_cone_search(
                ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
            ),
            centre_epoch=centre_epoch,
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
            bytes: VOTable with all transits.

        Raises:
            ValueError: The key is invalid, there is no light curve, or the archive failed.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        hip, position = read_key_payload(decode_lc_key(lc_key)["payload"])
        return issue_votable(lightcurve.fetch_lightcurve(hip), position)
