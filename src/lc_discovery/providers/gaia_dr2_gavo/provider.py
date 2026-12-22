"""Gaia DR2 epoch photometry of variable stars from the GAVO Data Center."""

from __future__ import annotations

import logging

from astropy.table import Table

from lc_discovery.base import MissionArchiveMatch, MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.gaia_dr2_gavo import config, registry_coverage
from lc_discovery.providers.gaia_dr2_gavo.fetch_metadata import enrich_votable
from lc_discovery.providers.gaia_dr2_gavo.ssa_catalog import map_ssa_table_to_catalog
from lc_discovery.providers.ogle_ocvs.fetch_accref import fetch_votable_bytes
from lc_discovery.shared.tap_ssa_row import parse_ssa_location, row_value
from lc_discovery.simbad import SimbadResolveResult
from lc_discovery.tap.client import run_tap_sync_query

logger = logging.getLogger(__name__)


class GaiaDr2GavoProvider(MissionLightcurveProvider):
    """Gaia DR2 via the SSA table ``gaia.dr2_ts_ssa`` and its ``accref`` files."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.PROVIDER_ID
    summary = (
        "Gaia DR2 epoch photometry (G, BP, RP) of the stars that DR2 found variable, "
        "2014 to 2016, from the GAVO Data Center."
    )
    description = (
        "Light curves of Gaia Data Release 2: the epoch photometry that the Gaia DPAC "
        "released for objects considered variable, in G, BP and RP, re-published by GAVO "
        "with invalid points removed.\n"
        "Where from: the GAVO Data Center TAP service (dc.g-vo.org), table gaia.dr2_ts_ssa; "
        "each light curve is downloaded from its accref.\n"
        "Bands: Gaia DR2 G, BP and RP (GAIA/GAIA2.G, GAIA/GAIA2.Gbp, GAIA/GAIA2.Grp). The "
        "magnitude keeps GAVO's calibration (SVO zero point, Vega). The flux is in electrons "
        "per second; lc_discovery (not GAVO) gives it the zero point with which GAVO "
        "calculated the magnitude.\n"
        "Time: barycentric TCB, as the files declare.\n"
        "Id lookup: Gaia DR2 source_id (digits, or \"Gaia DR2 <digits>\"); from Simbad take "
        "the identifier that starts with \"Gaia DR2 \". A Gaia DR3 id is not used: it can differ.\n"
        "Reference: Gaia Collaboration 2018 (2018gdr2.reptE...5B, as the SSA table gives).\n"
        "Search row columns: distance_arcsec, ra_deg, dec_deg, object_name (Gaia DR2 "
        "source_id), filter_name, lc_key and survey are always filled. Filled when the archive "
        "row has them: t_min and t_max (MJD, barycentric TCB, as the SSA table gives them), "
        "n_points, object_class. Empty: filter_identifier, mag, period, epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Sky and spectral range from the VO Registry record, see registry_coverage.py. The
    # temporal coverage of that record (2026-12-22) is one day, MJD 57174, while the SSA rows
    # seen span MJD 56964 to 57507, so it would wrongly exclude this mission from most time
    # windows. It is not used: the time coverage is unknown here.
    coverage = MissionCoverage(
        spatial=registry_coverage.REGISTRY_SPATIAL_MOC,
        temporal=None,
        spectral=registry_coverage.REGISTRY_SPECTRAL,
        waveband=WAVEBAND_OPTICAL,
    )
    capabilities = MissionCapabilities(
        supports_cone_search=True,
        supports_name_resolve=True,
        supports_id_lookup=True,
        supports_force_refresh=True,
        discovery_catalog_includes_n_points=True,
    )
    is_mock = False

    def default_search_radius_arcsec(self) -> float:
        """Returns the default cone radius for sky searches."""
        return config.DEFAULT_SEARCH_RADIUS_ARCSEC

    def pick_archive_id_from_simbad(self, simbad_result: SimbadResolveResult) -> MissionArchiveMatch | None:
        """Selects the Gaia DR2 source_id from Simbad cross-identifiers.

        Args:
            simbad_result (SimbadResolveResult): Shared Simbad resolve payload.

        Returns:
            MissionArchiveMatch or None: The id of the identifier ``Gaia DR2 <digits>``.
        """
        for identifier in simbad_result.identifiers:
            text = str(identifier).strip()
            if not text.upper().replace(" ", "").startswith("GAIADR2"):
                continue
            source_id = config.parse_dr2_source_id(text)
            if source_id is not None:
                return MissionArchiveMatch(
                    archive_id=str(source_id),
                    match_kind="gaia_dr2_source_id",
                    matched_label=config.format_dr2_name(source_id),
                )
        return None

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
        """Queries ``gaia.dr2_ts_ssa`` for light curves.

        A Gaia DR2 source_id (as ``archive_id`` or ``object_name``) is looked up by
        ``ssa_targname``. Otherwise a cone search is run.

        Args:
            ra_deg (float, optional): ICRS right ascension in degrees.
            dec_deg (float, optional): ICRS declination in degrees.
            radius_arcsec (float, optional): Cone radius in arcseconds.
            object_name (str, optional): Gaia DR2 label from the caller.
            archive_id (str, optional): Gaia DR2 source_id.
            time_start_mjd (float, optional): Lower time limit in MJD.
            time_end_mjd (float, optional): Upper time limit in MJD.
            **mission_options: Reserved for future options.

        Returns:
            astropy.table.Table: Standardised catalogue (possibly empty).
        """
        for candidate in (archive_id, object_name):
            source_id = config.parse_dr2_source_id(candidate) if candidate is not None else None
            if source_id is not None:
                adql = config.adql_by_source_id(
                    source_id, time_start_mjd=time_start_mjd, time_end_mjd=time_end_mjd
                )
                tap_table = run_tap_sync_query(config.TAP_URL, adql, dialect=config.TAP_QUERY_DIALECT)
                if len(tap_table) == 0:
                    logger.info("%s: Gaia DR2 %s has no light curve", self.display_name, source_id)
                    return empty_catalog_table()
                # Distances are from the star itself: all rows of one source share its position.
                locations = [parse_ssa_location(row_value(row, "ssa_location")) for row in tap_table]
                centre = next((location for location in locations if location is not None), None)
                if centre is None:
                    logger.warning("%s: Gaia DR2 %s rows have no position", self.display_name, source_id)
                    return empty_catalog_table()
                catalog = map_ssa_table_to_catalog(tap_table, centre_ra_deg=centre[0], centre_dec_deg=centre[1])
                return self.finalize_discovery_catalog(catalog)

        if ra_deg is None or dec_deg is None or radius_arcsec is None:
            return empty_catalog_table()
        ra, dec, radius = self._require_cone_search(ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec)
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

    def fetch_lightcurve(self, lc_key: str, *, force_refresh: bool = False, discovery_context=None) -> bytes:
        """Downloads one light curve and returns the patched VOTable.

        The ``accref`` answers with a redirect to GAVO's datalink service, which the
        download follows.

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
        accref, source_id = payload.get("accref"), payload.get("source_id")
        if not accref or not source_id:
            raise ValueError(f"{self.display_name}: lc_key payload missing accref or source_id.")
        logger.info("%s fetch source_id=%s band=%s", self.display_name, source_id, payload.get("band"))
        return enrich_votable(fetch_votable_bytes(str(accref)), source_id=str(source_id))
