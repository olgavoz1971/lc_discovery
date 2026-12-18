"""Kepler and K2 archive lightcurve provider (MAST / Lightkurve products)."""

from __future__ import annotations

import logging

import numpy as np
from astropy.table import Table

from lc_discovery.base import (
    MissionArchiveMatch,
    MissionCapabilities,
    MissionLightcurveProvider,
)
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.kepler_k2 import config, coverage_data
from lc_discovery.providers.kepler_k2.catalog import map_search_table_to_catalog
from lc_discovery.providers.kepler_k2.fetch_metadata import votable_from_lightcurve
from lc_discovery.providers.kepler_k2.ids import (
    mission_archive_match,
    parse_archive_id,
    pick_archive_id_from_simbad,
)
from lc_discovery.providers.kepler_k2.kepler_fetch import (
    download_archive_product,
    purge_archive_product,
    redownload_archive_product,
)
from lc_discovery.providers.kepler_k2.mast_search import search_by_id, search_cone
from lc_discovery.simbad import SimbadResolveResult

logger = logging.getLogger(__name__)


class KeplerK2Provider(MissionLightcurveProvider):
    """Kepler and K2 pipeline light curves via Lightkurve MAST search and download."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.EXPORT_PROFILE
    summary = "Kepler and K2: NASA space photometry of one field in Cygnus and Lyra (2009 to 2013) and of fields along the ecliptic (2014 to 2018); archive pipeline light curves from MAST."
    description = (
        "Kepler and K2: the NASA space photometry missions of the Kepler spacecraft. Kepler "
        "stared at one field in Cygnus and Lyra from 2009 to 2013 in quarters of about 90 "
        "days; K2 observed fields along the ecliptic in campaigns of about 80 days from 2014 "
        "to 2018. The light curves are the archive pipeline products (Kepler, K2 and community "
        "authors such as K2SFF and EVEREST), read through Lightkurve from MAST. Pixel products "
        "are not included.\n"
        "Where from: MAST. Each product is retrieved on first use and kept as a FITS file in "
        "the shared Lightkurve cache.\n"
        "Bands: one broad optical band, Kepler (Kp, about 420 to 900 nm).\n"
        "Time coverage: Kepler from 2 May 2009 to 11 May 2013, K2 from 8 March 2014 to 26 "
        "September 2018, with a gap of about 300 days between them; both are declared as "
        "separate intervals. A star is in one of the two missions, not both.\n"
        "Sky: the Kepler field and the K2 campaign fields only (about 2000 deg2 at full "
        "resolution; the declared footprint is a coarser, slightly larger map, 2500 deg2).\n"
        "Cadence is 30 minutes (long) or 1 minute (short); a short-cadence quarter has several files, told apart by Part.\n"
        "Calibration: flux in electrons per second gets APPROXIMATE magnitude zero points, "
        "25.1 (Kepler) and 25.3 (K2). They are not issued by the archive and are uncertain by "
        "roughly 0.1 to 0.2 mag. A normalised flux (K2SFF) is anchored at the catalogue Kp "
        "(KEPMAG) of the product, under the assumption that it is normalised to the star's "
        "typical level. The catalogue Kp is kept in the issued table as kepmag.\n"
        "Id lookup: \"KIC 11904151\" (Kepler) or \"EPIC 210437941\" (K2). The prefix is "
        "required; a bare number is ambiguous with the TIC and is not accepted. From Simbad "
        "take the identifier that starts with \"KIC \" or \"EPIC \"; not every star has one.\n"
        "References: Borucki et al. (2010), Science 327, 977; Howell et al. (2014), PASP 126, "
        "398."
        "\nSearch row columns: distance_arcsec, ra_deg, dec_deg, object_name, filter_name and "
        "lc_key are always filled. One row per product file. Also filled: t_min and t_max "
        "(MJD, as MAST gives them; for Kepler they span the whole mission, not the quarter), "
        "filter_identifier, and the extra columns mission, quarter or campaign, part "
        "(short cadence only), exp (exposure) and author (pipeline). Empty: n_points, mag, "
        "object_class, survey, provider_note, period, epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Time: two intervals, Kepler and K2 (a gap of about 300 days lies between them).
    # Space: union of the Kepler field and the K2 campaign fields (tools/build_kepler_k2_coverage.py).
    # Spectral coverage is not declared yet.
    coverage = MissionCoverage(
        spatial=coverage_data.KEPLER_K2_SPATIAL_MOC,
        temporal=(config.KEPLER_TIME_COVERAGE_MJD, config.K2_TIME_COVERAGE_MJD),
        spectral=None,
        waveband=WAVEBAND_OPTICAL,
    )
    capabilities = MissionCapabilities(
        supports_cone_search=True,
        supports_name_resolve=True,
        supports_id_lookup=True,
        supports_force_refresh=True,
        supports_cache_purge=True,
        provides_catalog_epoch_period=False,
        supports_discovery_time_filter=True,
        discovery_catalog_includes_n_points=False,
        catalog_extra_columns=config.CATALOG_EXTRA_COLUMNS,
    )
    is_mock = False

    def default_search_radius_arcsec(self) -> float:
        """Returns the default cone radius for sky searches.

        Returns:
            float: Default search radius in arcseconds.
        """
        return 21.0

    def max_discovery_catalog_rows(self) -> int:
        """Returns the cone-search catalogue row cap.

        Returns:
            int: Maximum catalogue rows after mapping a cone search.
        """
        return config.MAX_DISCOVERY_CATALOG_ROWS

    def max_discovery_search_radius_deg(self) -> float:
        """Returns the maximum cone search radius.

        Returns:
            float: Upper bound in degrees (10 arcmin).
        """
        return config.MAX_DISCOVERY_SEARCH_RADIUS_DEG

    def discovery_cone_limit_entity_label(self) -> str:
        """Returns wording for cone truncation notices.

        Returns:
            str: Entity label for the discovery row cap.
        """
        return "Kepler/K2 archive products"

    def pick_archive_id_from_simbad(
        self,
        simbad_result: SimbadResolveResult,
    ) -> MissionArchiveMatch | None:
        """Selects a KIC or EPIC from Simbad cross-identifiers.

        Args:
            simbad_result (SimbadResolveResult): Shared Simbad resolve payload.

        Returns:
            MissionArchiveMatch or None: KIC or EPIC match when recognised.
        """
        return pick_archive_id_from_simbad(simbad_result)

    def resolve_target_name(self, name: str) -> MissionArchiveMatch | None:
        """Parses KIC and EPIC strings before Simbad name resolution.

        Args:
            name (str): Raw Target field text from the caller.

        Returns:
            MissionArchiveMatch or None: Match when the text is a KIC or EPIC.

        Raises:
            ValueError: When the prefix is present but the number is out of range.
        """
        parsed = parse_archive_id(name)
        if parsed is None:
            return None
        return mission_archive_match(*parsed)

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
        """Queries MAST for Kepler and K2 archive products.

        Direct lookup uses a KIC or EPIC (from ``archive_id`` or ``object_name``). Cone search
        keeps every product in the cone, not only the closest target.

        Args:
            ra_deg (float, optional): ICRS right ascension in degrees.
            dec_deg (float, optional): ICRS declination in degrees.
            radius_arcsec (float, optional): Cone radius in arcseconds.
            object_name (str, optional): KIC or EPIC string from the Target field.
            archive_id (str, optional): KIC or EPIC for direct lookup.
            time_start_mjd (float, optional): Lower time limit in MJD.
            time_end_mjd (float, optional): Upper time limit in MJD.
            **mission_options: Reserved for future provider options.

        Returns:
            astropy.table.Table: Standardised catalogue table (possibly empty).

        Raises:
            ValueError: When a KIC or EPIC is outside the valid range.
        """
        parsed = self._resolve_archive_id(archive_id=archive_id, object_name=object_name)
        if parsed is not None:
            search_table = search_by_id(*parsed)
            catalog = map_search_table_to_catalog(search_table, provider_id=self.mission_id)
            return self._apply_time_window(
                catalog, time_start_mjd=time_start_mjd, time_end_mjd=time_end_mjd
            )

        if ra_deg is not None and dec_deg is not None and radius_arcsec is not None:
            ra, dec, radius = self._require_cone_search(
                ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
            )
            search_table = search_cone(ra, dec, radius)
            catalog = map_search_table_to_catalog(
                search_table,
                provider_id=self.mission_id,
                centre_ra_deg=ra,
                centre_dec_deg=dec,
            )
            catalog = self._apply_time_window(
                catalog, time_start_mjd=time_start_mjd, time_end_mjd=time_end_mjd
            )
            limited = catalog[: self.max_discovery_catalog_rows()]
            return self.finalize_discovery_catalog(limited, cone_query_row_count=len(catalog))

        return empty_catalog_table(extra_columns=config.CATALOG_EXTRA_COLUMNS)

    def fetch_lightcurve(
        self,
        lc_key: str,
        *,
        force_refresh: bool = False,
        discovery_context=None,
    ) -> bytes:
        """Downloads one MAST product and issues a multi-column VOTable.

        Args:
            lc_key (str): Opaque fetch handle from a catalogue row.
            force_refresh (bool): When True, delete the cached FITS and download it from MAST
                again.
            discovery_context: Unused; reserved for host lookup labels.

        Returns:
            bytes: Calibrated VOTable.

        Raises:
            ValueError: When the key is invalid or the download is not unique.
        """
        payload = self._payload(lc_key)
        if force_refresh:
            _purged, lc, pointer = redownload_archive_product(**payload["identity"])
        else:
            lc, pointer = download_archive_product(**payload["identity"])
        return votable_from_lightcurve(
            lc,
            mission=payload["identity"]["mission"],
            number=payload["identity"]["number"],
            segment=payload["segment"],
            author=payload["identity"]["author"],
            exptime=payload["exptime"],
            product_filename=payload["identity"]["product_filename"],
            mast_pointer=pointer,
        )

    def purge_cached_product(self, lc_key: str) -> bool:
        """Deletes the cached FITS file of one Kepler or K2 product.

        Args:
            lc_key (str): Opaque fetch handle from a catalogue row.

        Returns:
            bool: True when a file was deleted, False when none was cached.

        Raises:
            ValueError: When the key is invalid or MAST finds no unique product.
        """
        return purge_archive_product(**self._payload(lc_key)["identity"])

    def _payload(self, lc_key: str) -> dict:
        """Decodes a fetch key into the arguments of the fetch helpers.

        Args:
            lc_key (str): Opaque fetch handle from a catalogue row.

        Returns:
            dict: ``identity`` (arguments for the fetch helpers), ``segment`` and ``exptime``.

        Raises:
            ValueError: When the key is invalid or incomplete.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        payload = decode_lc_key(lc_key)["payload"]
        try:
            return {
                "identity": {
                    "mission": str(payload["mission"]),
                    "number": int(payload["id"]),
                    "author": str(payload["author"]),
                    "product_filename": str(payload["product_filename"]),
                },
                "segment": int(payload["segment"]),
                "exptime": float(payload["exptime"]),
            }
        except KeyError as exc:
            raise ValueError(f"{self.display_name}: lightcurve key lacks {exc}.") from exc

    def _resolve_archive_id(
        self,
        *,
        archive_id: str | None,
        object_name: str | None,
    ) -> tuple[str, int] | None:
        """Resolves a KIC or EPIC from archive id or object name.

        Args:
            archive_id (str, optional): Direct KIC or EPIC string.
            object_name (str, optional): Target field text.

        Returns:
            tuple or None: ``(mission, number)`` when recognised.
        """
        for candidate in (archive_id, object_name):
            parsed = parse_archive_id(candidate)
            if parsed is not None:
                return parsed
        return None

    def _apply_time_window(
        self,
        catalog: Table,
        *,
        time_start_mjd: float | None,
        time_end_mjd: float | None,
    ) -> Table:
        """Keeps catalogue rows whose MAST coverage overlaps the MJD window.

        Args:
            catalog (astropy.table.Table): Mapped catalogue.
            time_start_mjd (float, optional): Lower bound.
            time_end_mjd (float, optional): Upper bound.

        Returns:
            astropy.table.Table: Filtered catalogue.
        """
        if time_start_mjd is None and time_end_mjd is None:
            return catalog
        if len(catalog) == 0:
            return catalog
        keep = []
        for row in catalog:
            t_min = row["t_min"]
            t_max = row["t_max"]
            if t_min is np.ma.masked or t_max is np.ma.masked:
                keep.append(False)
                continue
            start = float(t_min)
            end = float(t_max)
            if time_start_mjd is not None and end < float(time_start_mjd):
                keep.append(False)
                continue
            if time_end_mjd is not None and start > float(time_end_mjd):
                keep.append(False)
                continue
            keep.append(True)
        return catalog[np.array(keep, dtype=bool)]
