"""Gaia DR4 TAP discovery + DataLink epoch-photometry lightcurve provider.

First version (see AGENTS.md, docs/providers/gaia_dr4.md,
docs/providers/gaia_dr4/todo.md). Discovery, the DataLink plumbing, and the
G/BP/RP photometric calibration are now confirmed against the live archive
and real downloaded products. ``fetch_lightcurve`` still fails loudly rather
than issuing an uncalibrated product if a future product does not carry its
own PhotCal - that check stays even though it currently always passes. The
genuinely open part is shape, not calibration: the CCD-level product is one
row per transit with array-valued columns, not a flat per-band series, and
is not yet reshaped. Do not relax the invariant checks in
``fetch_metadata.enrich_epoch_photometry`` without confirming the real Gaia
DR4 product layout with the maintainer first.
"""

from __future__ import annotations

import logging

from astropy.table import Table

from lc_discovery.base import (
    MissionArchiveMatch,
    MissionCapabilities,
    MissionLightcurveProvider,
)
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.gaia_dr4 import config, datalink
from lc_discovery.providers.gaia_dr4.catalog import map_source_table_to_catalog
from lc_discovery.providers.gaia_dr4.fetch_metadata import enrich_epoch_photometry
from lc_discovery.shared.gaia_dr4_coverage import GAIA_DR4_EPOCH_PHOTOMETRY_COVERAGE
from lc_discovery.shared.gaia_dr4_source_id import (
    format_gaia_source_name,
    parse_gaia_source_id,
    pick_gaia_archive_id_from_simbad,
)
from lc_discovery.simbad import SimbadResolveResult
from lc_discovery.tap.client import run_tap_sync_query

logger = logging.getLogger(__name__)


class GaiaDr4Provider(MissionLightcurveProvider):
    """Gaia DR4 epoch photometry via Gaia Archive TAP discovery and DataLink fetch."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.PROVIDER_ID
    description = (
        "Gaia DR4 epoch photometry: time series for Gaia sources with released "
        "epoch data, covering the mission's first 5.5 years.\n"
        "Where from: the Gaia Archive (gea.esac.esa.int); discovery by TAP, "
        "epoch photometry by the DataLink service.\n"
        "Bands: G, BP and RP.\n"
        "Time coverage: TO CONFIRM; DR4 covers roughly 2014 to 2020 (the "
        "mission's first 66 months), longer than DR3's window, but the exact "
        "limits have not been confirmed against the archive or its Registry "
        "record.\n"
        "Sky: all sky; discovery joins gaiadr4.all_source_flags and filters "
        "on has_epoch_photometry (confirmed live 2026-12-02; DR3's flag of "
        "the same name lived directly on gaia_source, DR4 moved it to this "
        "table).\n"
        "Id lookup: Gaia DR4 source_id (digits only); from Simbad take the "
        "identifier that starts with \"Gaia DR4 \", if Simbad lists one yet - "
        "TO CONFIRM, Simbad's cross-identification may lag the archive "
        "release.\n"
        "Reference: TO CONFIRM; the DR4 release papers were not published "
        "when this provider was written.\n"
        "Search row columns: distance_arcsec, ra_deg, dec_deg, object_name, "
        "filter_name and lc_key are always filled. Three rows per source (G, "
        "BP, RP). Also filled: filter_identifier (GAIA/GAIA4.G, .Gbp, .Grp - "
        "confirmed 2026-12-02 against a real archive product, see config.py), "
        "survey, provider_note, mag (mean G magnitude, on the G row only, "
        "when the archive returns it), object_class (Gaia variability "
        "classifier's best class, from gaiadr4.vari_classifier_result, when "
        "present). Empty: t_min, t_max, n_points, period, epoch; this "
        "mission does not yet read those at discovery. fetch_lightcurve "
        "fetches the FoV-level epoch_photometry product (G+BP+RP, one row "
        "per transit); the finer CCD-level product's SM/AF split is not "
        "yet reachable through this mission - see "
        "docs/providers/gaia_dr4/todo.md."
    )
    data_group = "gaia_dr4_epoch_photometry"
    is_subset = False
    subset_description = ""
    group_rank = 1
    coverage = GAIA_DR4_EPOCH_PHOTOMETRY_COVERAGE
    capabilities = MissionCapabilities(
        supports_cone_search=True,
        supports_name_resolve=True,
        supports_id_lookup=True,
        supports_force_refresh=False,
        supports_cache_purge=False,
        provides_catalog_epoch_period=False,
        supports_discovery_time_filter=False,
        discovery_catalog_includes_object_class=True,
        discovery_catalog_includes_n_points=False,
    )
    is_mock = False

    def default_search_radius_arcsec(self) -> float:
        """Returns the default cone radius for sky searches.

        Returns:
            float: Default search radius in arcseconds.
        """
        return 5.0

    def max_discovery_search_radius_deg(self) -> float:
        """Returns the maximum cone search radius for Gaia Archive TAP queries.

        Returns:
            float: Upper bound in degrees.
        """
        return config.MAX_DISCOVERY_SEARCH_RADIUS_DEG

    def discovery_cone_limit_entity_label(self) -> str:
        """Returns wording for the Gaia Archive cone ``TOP`` limit.

        Returns:
            str: Entity label for truncation notices.
        """
        return "Gaia sources"

    def pick_archive_id_from_simbad(
        self,
        simbad_result: SimbadResolveResult,
    ) -> MissionArchiveMatch | None:
        """Selects a Gaia DR4 ``source_id`` from Simbad cross-identifiers.

        Args:
            simbad_result (SimbadResolveResult): Shared Simbad resolve payload.

        Returns:
            MissionArchiveMatch or None: Gaia archive match when recognised.
        """
        return pick_gaia_archive_id_from_simbad(simbad_result)

    def resolve_target_name(self, name: str) -> MissionArchiveMatch | None:
        """Parses Gaia DR4 ``source_id`` strings before Simbad name resolution.

        Args:
            name (str): Raw Target field text from the caller.

        Returns:
            MissionArchiveMatch or None: Gaia archive match when recognised.
        """
        source_id = parse_gaia_source_id(name)
        if source_id is None:
            return None
        label = format_gaia_source_name(source_id)
        return MissionArchiveMatch(
            archive_id=str(source_id),
            match_kind="gaia_source_id",
            matched_label=label,
        )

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
        """Queries the Gaia Archive ``gaia_source`` table for discovery rows.

        Args:
            ra_deg (float, optional): ICRS right ascension in degrees.
            dec_deg (float, optional): ICRS declination in degrees.
            radius_arcsec (float, optional): Cone radius in arcseconds.
            object_name (str, optional): Gaia ``source_id`` string from the caller.
            archive_id (str, optional): Gaia ``source_id`` for direct lookup.
            time_start_mjd (float, optional): Ignored; time filtering is unsupported.
            time_end_mjd (float, optional): Ignored; time filtering is unsupported.
            **mission_options: Reserved for future provider options.

        Returns:
            astropy.table.Table: Standardised catalogue table (possibly empty).
        """
        centre_ra = ra_deg
        centre_dec = dec_deg
        cone_query_row_count: int | None = None

        source_id = self._resolve_source_id(archive_id=archive_id, object_name=object_name)
        if source_id is not None:
            source_table = self._query_gaia_source_by_id(source_id)
        elif ra_deg is not None and dec_deg is not None and radius_arcsec is not None:
            ra, dec, radius = self._require_cone_search(
                ra_deg=ra_deg,
                dec_deg=dec_deg,
                radius_arcsec=radius_arcsec,
            )
            centre_ra, centre_dec = ra, dec
            source_table = self._query_gaia_source_cone(
                ra_deg=ra,
                dec_deg=dec,
                radius_arcsec=radius,
            )
            cone_query_row_count = len(source_table)
        else:
            return empty_catalog_table()

        if len(source_table) == 0:
            return empty_catalog_table()

        catalog = map_source_table_to_catalog(
            source_table,
            provider_id=self.mission_id,
            centre_ra_deg=centre_ra,
            centre_dec_deg=centre_dec,
        )
        return self.finalize_discovery_catalog(
            catalog,
            cone_query_row_count=cone_query_row_count,
        )

    def fetch_lightcurve(
        self,
        lc_key: str,
        *,
        force_refresh: bool = False,
        discovery_context=None,
    ) -> bytes:
        """Fetches epoch photometry via DataLink and returns one band as a VOTable.

        Args:
            lc_key (str): Serialised fetch handle from a catalog row.
            force_refresh (bool): Ignored; this mission keeps no local cache.
            discovery_context: Unused; see base class.

        Returns:
            bytes: Calibrated VOTable.

        Raises:
            ValueError: When the key is invalid, DataLink has no matching
                product, or (see ``fetch_metadata.py``) this release's
                photometric calibration is not yet confirmed.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")

        payload = decode_lc_key(lc_key)["payload"]
        source_id = payload.get("source_id")
        band = payload.get("band")
        if source_id is None:
            raise ValueError(f"{self.display_name}: lc_key payload missing source_id.")
        if not band:
            raise ValueError(f"{self.display_name}: lc_key payload missing band.")

        logger.info(
            "%s fetch source_id=%s band=%s",
            self.display_name,
            source_id,
            band,
        )
        links_table = datalink.fetch_links_table(source_id)
        access_url = datalink.pick_epoch_photometry_access_url(links_table, source_id=source_id)
        raw_bytes = datalink.fetch_product_bytes(access_url)
        return enrich_epoch_photometry(raw_bytes, band_code=str(band), source_id=source_id)

    def _query_gaia_source_by_id(self, source_id: int) -> Table:
        """Runs the Gaia source lookup ADQL query.

        Args:
            source_id (int): Gaia DR4 source identifier.

        Returns:
            astropy.table.Table: ``gaia_source`` result table.
        """
        adql = config.adql_gaia_source_by_id(source_id)
        return run_tap_sync_query(config.TAP_URL, adql, dialect=config.TAP_QUERY_DIALECT)

    def _query_gaia_source_cone(
        self,
        *,
        ra_deg: float,
        dec_deg: float,
        radius_arcsec: float,
    ) -> Table:
        """Runs the Gaia source cone-search ADQL query.

        Args:
            ra_deg (float): Cone centre right ascension in degrees.
            dec_deg (float): Cone centre declination in degrees.
            radius_arcsec (float): Cone radius in arcseconds.

        Returns:
            astropy.table.Table: ``gaia_source`` result table.
        """
        adql = config.adql_gaia_source_cone(
            ra_deg=ra_deg,
            dec_deg=dec_deg,
            radius_arcsec=radius_arcsec,
            row_limit=self.max_discovery_catalog_rows(),
        )
        return run_tap_sync_query(config.TAP_URL, adql, dialect=config.TAP_QUERY_DIALECT)

    @staticmethod
    def _resolve_source_id(
        *,
        archive_id: str | None,
        object_name: str | None,
    ) -> int | None:
        """Casts archive or caller text to a Gaia ``source_id`` when possible.

        Args:
            archive_id (str, optional): Mission-native archive id string.
            object_name (str, optional): Target field text.

        Returns:
            int or None: Parsed Gaia source id.
        """
        for candidate in (archive_id, object_name):
            if candidate is None:
                continue
            source_id = parse_gaia_source_id(str(candidate))
            if source_id is not None:
                return source_id
        return None
