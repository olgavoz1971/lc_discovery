"""ASAS-SN Sky Patrol lightcurve provider."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.providers.asassn import config
from lc_discovery.providers.asassn.v3_catalog import catalog_from_result, read_key_payload
from lc_discovery.providers.asassn.v3_lightcurve import fetch_band
from lc_discovery.providers.asassn.v3_search import search_position
from lc_discovery.providers.asassn.v3_votable import issue_votable
from lc_discovery.base import (
    MissionCapabilities,
    MissionLightcurveProvider,
)
from lc_discovery.catalog_schema import (
    DISCOVERY_META_MAY_BE_TRUNCATED,
    DISCOVERY_META_TRUNCATION_DETAIL,
    empty_catalog_table,
)
from lc_discovery.shared import filter_spectral_coverage
from lc_discovery.coverage import ALL_SKY_MOC, ONGOING_MJD_END, WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key


class AsassnProvider(MissionLightcurveProvider):
    """ASAS-SN epoch photometry from Sky Patrol V3 (no provider-side cache)."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.EXPORT_PROFILE
    summary = "ASAS-SN (All-Sky Automated Survey for Supernovae): small robotic telescopes monitoring the whole visible sky, mainly for bright transients and variable stars."
    description = (
        "ASAS-SN (All-Sky Automated Survey for Supernovae): a network of small robotic "
        "telescopes monitoring the whole visible sky, mainly for bright transients "
        "and variable stars.\n"
        "Where from: ASAS-SN Sky Patrol V3 (https://asassn-v3.ifa.hawaii.edu).\n"
        "Bands: V and g. "
        "Time coverage: V band from 2013 to about 2018, g band from 2018 to the present "
        "(ongoing). Sources observed in both phases have a longer combined baseline.\n"
        "Sky: all sky, with a cadence of a few days at best; depth reaches roughly "
        "g ≈ 18 mag, so only relatively bright stars are covered.\n"
        "Objects: stars (g < 18) and, in a separate list, transients. Both are searched "
        "and listed, stars first.\n"
        "Search: position only, radius up to 60 arcsec. Find the position of a name or a "
        "Gaia id first, for example with Simbad.\n"
        "Reference: Shappee et al. (2014), ApJ 788, 48; Kochanek et al. (2017), "
        "PASP 129, 104502."
        "\nLight curve: one row per image, with the flux and magnitude on the original image, "
        "the flux change on the difference image (_sub), and that change plus the reference "
        "flux (_sub_ref)."
        "\nSearch row columns: distance_arcsec, ra_deg, dec_deg, object_name, filter_name, "
        "survey, provider_note and lc_key are always filled. A star has a row only for a "
        "band with points, with n_points (approximate) and, on the g row, mag (reference g "
        "magnitude of the catalogue). A transient has two candidate rows (g and V) without "
        "n_points and mag. Empty: t_min, t_max, filter_identifier, object_class, period, "
        "epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Time: from 1 January 2013 (MJD 56293, maintainer-confirmed), ongoing.
    coverage = MissionCoverage(
        spatial=ALL_SKY_MOC,
        temporal=((56293.0, ONGOING_MJD_END),),
        spectral=filter_spectral_coverage.ASASSN_SPECTRAL,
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
        """Returns the default cone radius for sky searches.

        Returns:
            float: Default search radius in arcseconds.
        """
        return 30.0

    def max_discovery_search_radius_deg(self) -> float:
        """Returns the maximum cone search radius Sky Patrol V3 allows.

        Returns:
            float: Upper bound in degrees.
        """
        return config.V3_MAX_RADIUS_ARCSEC / 3600.0

    def discovery_cone_limit_entity_label(self) -> str:
        """Returns wording for cone truncation notices.

        Returns:
            str: Entity label for the discovery row cap.
        """
        return "ASAS-SN sources"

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
        """Searches the stars and the transients of Sky Patrol V3.

        The search is by position only. A search by name or archive id alone gives an
        empty table, so the caller goes on to its own name resolver.

        Args:
            ra_deg (float, optional): ICRS right ascension in degrees.
            dec_deg (float, optional): ICRS declination in degrees.
            radius_arcsec (float, optional): Radius in arcseconds, at most 60.
            object_name (str, optional): Ignored.
            archive_id (str, optional): Ignored.
            time_start_mjd (float, optional): Ignored; time filtering is unsupported.
            time_end_mjd (float, optional): Ignored; time filtering is unsupported.
            **mission_options: Reserved for future provider options.

        Returns:
            astropy.table.Table: Stars first, then transients, each by distance
            (possibly empty).

        Raises:
            ValueError: The radius is too large, or V3 failed. When only the
                transient search failed, the stars are returned with a note and a warning.
        """
        if ra_deg is None or dec_deg is None or radius_arcsec is None:
            return empty_catalog_table()
        ra, dec, radius = self._require_cone_search(
            ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
        )
        limit = self.discovery_cone_query_row_limit()
        result = search_position(ra, dec, radius, limit=limit)
        # Not finalize_discovery_catalog(): it would mix stars and transients by distance.
        table = self.annotate_discovery_truncation(
            catalog_from_result(result),
            cone_query_row_count=len(result.stars) if result.stars_truncated else None,
        )
        if result.transients_error:
            warning = (
                "ASAS-SN: the list may be incomplete. Transients could not be checked: "
                f"{result.transients_error}"
            )
            stars_warning = table.meta.get(DISCOVERY_META_TRUNCATION_DETAIL)
            table.meta[DISCOVERY_META_MAY_BE_TRUNCATED] = True
            table.meta[DISCOVERY_META_TRUNCATION_DETAIL] = (
                f"{stars_warning} {warning}" if stars_warning else warning
            )
        return table

    def _require_cone_search(self, *, ra_deg, dec_deg, radius_arcsec):
        """Checks a cone, with the V3 radius limit explained in arcseconds.

        Args:
            ra_deg (float): ICRS right ascension in degrees.
            dec_deg (float): ICRS declination in degrees.
            radius_arcsec (float): Radius in arcseconds.

        Returns:
            tuple[float, float, float]: RA, Dec and radius.

        Raises:
            ValueError: A value is missing or wrong, or the radius is too large.
        """
        limit = config.V3_MAX_RADIUS_ARCSEC
        if isinstance(radius_arcsec, (int, float)) and radius_arcsec > limit:
            raise ValueError(
                f"{self.display_name}: search radius {radius_arcsec:g} arcsec is too large. "
                f"Sky Patrol V3 allows at most {limit:g} arcsec."
            )
        return super()._require_cone_search(
            ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
        )

    def fetch_lightcurve(
        self,
        lc_key: str,
        *,
        force_refresh: bool = False,
        discovery_context=None,
    ) -> bytes:
        """Downloads one band with all three types of V3 photometry.

        Args:
            lc_key (str): Serialised fetch handle from a catalogue row.
            force_refresh (bool): Accepted for API compatibility; nothing is cached.
            discovery_context: Accepted for API compatibility; not used.

        Returns:
            bytes: VOTable, one row per image.

        Raises:
            ValueError: The key is invalid or comes from V2, the band has no
                observations, or V3 failed. Nothing partial is returned.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        kind, object_id, band = read_key_payload(decode_lc_key(lc_key)["payload"])
        return issue_votable(fetch_band(kind, object_id, band))
