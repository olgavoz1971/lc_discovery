"""Bochum Galactic Disk Survey DR2 light curves from the GAVO Data Center."""

from __future__ import annotations

import logging

from astropy.table import Table

from lc_discovery.base import (
    MissionArchiveMatch,
    MissionCapabilities,
    MissionLightcurveProvider,
)
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.bgds_dr2 import config, registry_coverage
from lc_discovery.providers.bgds_dr2.fetch_metadata import enrich_votable
from lc_discovery.providers.bgds_dr2.ssa_catalog import EXTRA_COLUMNS, map_ssa_table_to_catalog
from lc_discovery.providers.ogle_ocvs.fetch_accref import fetch_votable_bytes
from lc_discovery.shared.gaia_dr3_source_id import (
    parse_gaia_source_id,
    pick_gaia_archive_id_from_simbad,
)
from lc_discovery.shared.tap_ssa_row import row_value
from lc_discovery.simbad import SimbadResolveResult
from lc_discovery.tap.client import run_tap_sync_query

logger = logging.getLogger(__name__)


class BgdsDr2Provider(MissionLightcurveProvider):
    """BGDS DR2 via the SSA table ``bgds2.ssa_time_series`` and its ``accref`` files."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.PROVIDER_ID
    summary = (
        "Bochum Galactic Disk Survey: nightly r and i light curves of the southern "
        "Galactic plane, 2010 to 2019, from the GAVO Data Center."
    )
    description = (
        "Light curves of the Bochum Galactic Disk Survey, second data release: a 6 degree "
        "wide stripe along the Galactic plane observed from Cerro Armazones (Chile) with "
        "the Robotic Bochum Twin Telescope.\n"
        "Where from: the GAVO Data Center TAP service (dc.g-vo.org), table "
        "bgds2.ssa_time_series; each light curve is downloaded from its accref.\n"
        "Bands: SDSS r' and i' (up to nightly); Johnson U, B, V, SDSS z' and narrow bands "
        "only now and then. For r', i', B and V lc_discovery (not GAVO) adds SVO filter "
        "ids and zero points from the survey paper 2015AN....336..590H, Table 1 (AB for "
        "r' and i', Vega for B and V); other bands get none.\n"
        "Time coverage: September 2010 to September 2019. The time frame is uncertain: "
        "the files say barycentric TCB, the SSA table says topocentric UTC.\n"
        "Sky: the BGDS fields along the Galactic plane. One row per star, band and field; "
        "a star in two overlapping fields has two light curves per band.\n"
        "Id lookup: Gaia DR3 source_id (digits only); from Simbad take the identifier "
        "that starts with \"Gaia DR3 \". The position comes from bgds2.matched.\n"
        "Reference: 2026AN....34770087B (the citation the files ask for); the SSA table "
        "gives 2015AN....336..590H.\n"
        "Search row columns: distance_arcsec, ra_deg, dec_deg, object_name (Gaia DR3 id, "
        "or the BGDS obs_id when the row has none), filter_name and lc_key are always "
        "filled. Also filled: survey, Field (BGDS field). Filled when the archive row has "
        "them: t_min and t_max (MJD, as the SSA table gives them), n_points, mag (median "
        "magnitude), Var (1 if classified variable, r and i only). Empty: "
        "filter_identifier, object_class, period, epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Stored once from the VO Registry record, see registry_coverage.py.
    coverage = MissionCoverage(
        spatial=registry_coverage.REGISTRY_SPATIAL_MOC,
        temporal=registry_coverage.REGISTRY_TEMPORAL,
        spectral=registry_coverage.REGISTRY_SPECTRAL,
        waveband=WAVEBAND_OPTICAL,
    )
    capabilities = MissionCapabilities(
        supports_cone_search=True,
        supports_name_resolve=True,
        supports_id_lookup=True,
        supports_force_refresh=True,
        discovery_catalog_includes_n_points=True,
        catalog_extra_columns=EXTRA_COLUMNS,
    )
    is_mock = False

    def default_search_radius_arcsec(self) -> float:
        """Returns the default cone radius for sky searches.

        Returns:
            float: Default search radius in arcseconds.
        """
        return config.DEFAULT_SEARCH_RADIUS_ARCSEC

    def pick_archive_id_from_simbad(
        self,
        simbad_result: SimbadResolveResult,
    ) -> MissionArchiveMatch | None:
        """Selects the Gaia DR3 source_id from Simbad cross-identifiers.

        Args:
            simbad_result (SimbadResolveResult): Shared Simbad resolve payload.

        Returns:
            MissionArchiveMatch or None: Gaia DR3 source_id when Simbad lists one.
        """
        return pick_gaia_archive_id_from_simbad(simbad_result)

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
        """Queries ``bgds2.ssa_time_series`` for light curves.

        A Gaia DR3 source_id (as ``archive_id`` or ``object_name``) is looked up in
        ``bgds2.matched`` for its position; a small cone there, kept to rows with
        that ``gdr3_id``, gives its light curves. Otherwise a cone search is run.

        Args:
            ra_deg (float, optional): ICRS right ascension in degrees.
            dec_deg (float, optional): ICRS declination in degrees.
            radius_arcsec (float, optional): Cone radius in arcseconds.
            object_name (str, optional): Gaia DR3 label from the caller.
            archive_id (str, optional): Gaia DR3 source_id.
            time_start_mjd (float, optional): Lower time limit in MJD.
            time_end_mjd (float, optional): Upper time limit in MJD.
            **mission_options: Reserved for future options.

        Returns:
            astropy.table.Table: Standardised catalogue (possibly empty).
        """
        for candidate in (archive_id, object_name):
            gdr3_id = parse_gaia_source_id(candidate) if candidate is not None else None
            if gdr3_id is not None:
                return self._catalog_by_gdr3_id(
                    gdr3_id,
                    time_start_mjd=time_start_mjd,
                    time_end_mjd=time_end_mjd,
                )

        if ra_deg is None or dec_deg is None or radius_arcsec is None:
            return empty_catalog_table(EXTRA_COLUMNS)
        ra, dec, radius = self._require_cone_search(
            ra_deg=ra_deg,
            dec_deg=dec_deg,
            radius_arcsec=radius_arcsec,
        )
        adql = config.adql_catalog_cone(
            ra_deg=ra,
            dec_deg=dec,
            radius_arcsec=radius,
            time_start_mjd=time_start_mjd,
            time_end_mjd=time_end_mjd,
            row_limit=self.max_discovery_catalog_rows(),
        )
        tap_table = run_tap_sync_query(config.TAP_URL, adql, dialect=config.TAP_QUERY_DIALECT)
        catalog = map_ssa_table_to_catalog(tap_table, centre_ra_deg=ra, centre_dec_deg=dec)
        return self.finalize_discovery_catalog(catalog, cone_query_row_count=len(tap_table))

    def fetch_lightcurve(
        self,
        lc_key: str,
        *,
        force_refresh: bool = False,
        discovery_context=None,
    ) -> bytes:
        """Downloads one light curve and returns the patched VOTable.

        Args:
            lc_key (str): Serialised fetch handle from a catalogue row.
            force_refresh (bool): Accepted for API compatibility; no cache.
            discovery_context: Unused.

        Returns:
            bytes: Patched VOTable.

        Raises:
            ValueError: When the key is invalid or the download fails.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        payload = decode_lc_key(lc_key)["payload"]
        accref = payload.get("accref")
        if not accref:
            raise ValueError(f"{self.display_name}: lc_key payload missing accref.")
        logger.info("%s fetch obs_id=%s", self.display_name, payload.get("obs_id"))
        return enrich_votable(
            fetch_votable_bytes(str(accref)),
            obs_id=str(payload.get("obs_id") or ""),
            gdr3_id=payload.get("gdr3_id"),
            var=payload.get("var"),
        )

    def _catalog_by_gdr3_id(
        self,
        gdr3_id: int,
        *,
        time_start_mjd: float | None,
        time_end_mjd: float | None,
    ) -> Table:
        """Finds the light curves of one Gaia DR3 source.

        Args:
            gdr3_id (int): Gaia DR3 source_id.
            time_start_mjd (float, optional): Lower time limit in MJD.
            time_end_mjd (float, optional): Upper time limit in MJD.

        Returns:
            astropy.table.Table: Standardised catalogue (possibly empty).
        """
        matched = run_tap_sync_query(
            config.TAP_URL,
            config.adql_matched_position(gdr3_id),
            dialect=config.TAP_QUERY_DIALECT,
        )
        if len(matched) == 0:
            logger.info("%s: Gaia DR3 %s is not in %s", self.display_name, gdr3_id, config.MATCHED_TABLE)
            return empty_catalog_table(EXTRA_COLUMNS)
        ra = float(row_value(matched[0], "ra"))
        dec = float(row_value(matched[0], "dec"))
        adql = config.adql_catalog_cone(
            ra_deg=ra,
            dec_deg=dec,
            radius_arcsec=config.ID_LOOKUP_RADIUS_ARCSEC,
            gdr3_id=gdr3_id,
            time_start_mjd=time_start_mjd,
            time_end_mjd=time_end_mjd,
        )
        tap_table = run_tap_sync_query(config.TAP_URL, adql, dialect=config.TAP_QUERY_DIALECT)
        catalog = map_ssa_table_to_catalog(tap_table, centre_ra_deg=ra, centre_dec_deg=dec)
        return self.finalize_discovery_catalog(catalog)
