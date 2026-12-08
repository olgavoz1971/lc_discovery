"""Experimental Gaia DR4 provider: id and name lookup, CCD-level epoch photometry.

See docs/providers/gaia_dr4_experimental.md. Independent of the production
``gaia_dr4`` provider; shares no code with it.
"""

from __future__ import annotations

import logging

import numpy as np
from astropy.table import Table

from lc_discovery.base import MissionArchiveMatch, MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import ALL_SKY_MOC, WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.gaia_dr4_experimental import config, datalink
from lc_discovery.providers.gaia_dr4_experimental.catalog import map_source_table_to_catalog
from lc_discovery.providers.gaia_dr4_experimental.fetch_metadata import flatten_ccd_product, issue_transit_band
from lc_discovery.shared import gaia_dr3_source_id as dr3_ids
from lc_discovery.shared.gaia_dr4_source_id import format_gaia_source_name, parse_gaia_source_id
from lc_discovery.simbad import SimbadResolveResult
from lc_discovery.tap.client import run_tap_sync_query

logger = logging.getLogger(__name__)


class GaiaDr4ExperimentalProvider(MissionLightcurveProvider):
    """Gaia DR4 CCD-level epoch photometry by source_id, for experiments."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.PROVIDER_ID
    description = (
        "EXPERIMENTAL. Gaia DR4 epoch photometry, for trying retrieval and "
        "layout before they reach the Gaia DR4 mission. Two samplings: CCD "
        "(G only; one row per sky-mapper or astrometric-field CCD observation) "
        "and transit (G, BP or RP; one row per field-of-view transit).\n"
        "Where from: the Gaia Archive (gea.esac.esa.int); discovery by TAP, "
        "the file from the data server (RETRIEVAL_TYPE=EPOCH_PHOTOMETRY_CCD "
        "or EPOCH_PHOTOMETRY), by URL, without the slow DataLink links call.\n"
        "Bands: G (CCD and transit), BP and RP (transit).\n"
        "Time coverage: TO CONFIRM.\n"
        "Sky: all sky; only sources with has_epoch_photometry.\n"
        "Id lookup: Gaia DR4 source_id (digits, or \"Gaia DR4 <digits>\"), or "
        "\"Gaia DR3 <digits>\", translated through gaiadr4.dr3_neighbourhood "
        "(probable matches only; of several, the smallest |magnitude_difference|).\n"
        "Name lookup: from Simbad's identifiers, a \"Gaia DR4 \" one if listed, "
        "else the \"Gaia DR3 \" one, translated as above. No cone search.\n"
        "Calibration: filter, Jy zero point and magnitude system from each "
        "downloaded file's own PhotCal. Each light curve adds the official "
        "DR4 zero point for electron/s fluxes (passbands v3.5: G 25.6273, BP "
        "25.3373, RP 24.7747 mag). Its mag column stays the archive's, computed "
        "with the processing zero points (v3.4: G 25.6237, BP 25.3313, RP "
        "24.7747), so flux converted to magnitude is mag + 0.0036 (G), + 0.0060 "
        "(BP), + 0 (RP); the issued file says so - see "
        "docs/providers/gaia_dr4_experimental/gaia_dr4_photometric_calibration.md.\n"
        "Reference: TO CONFIRM.\n"
        "Search row columns: distance_arcsec (0), ra_deg, dec_deg, object_name, "
        "filter_name (Gaia G, BP or RP), lc_key, survey, provider_note and "
        "Sampling are always filled; mag (mean G, on G rows only) and "
        "object_class when the archive has them. Empty: filter_identifier "
        "(known only from the file), t_min, t_max, period, epoch. n_points is a "
        "rough estimate (at most the rows issued) from gaiadr4.vari_summary "
        "num_selected_gccd (CCD), num_selected_g_fov / _bp / _rp (transit), "
        "empty for sources not in vari_summary. "
        "Four rows per source: Sampling CCD (Gaia G), and Sampling transit "
        "for Gaia G, BP and RP. Each band downloads the whole three-band file "
        "again (no cache)."
    )
    data_group = config.PROVIDER_ID
    is_subset = False
    subset_description = ""
    group_rank = 1
    coverage = MissionCoverage(
        spatial=ALL_SKY_MOC,
        temporal=None,
        spectral=None,
        waveband=WAVEBAND_OPTICAL,
    )
    capabilities = MissionCapabilities(
        supports_cone_search=False,
        supports_name_resolve=True,
        supports_id_lookup=True,
        supports_force_refresh=False,
        supports_cache_purge=False,
        provides_catalog_epoch_period=False,
        supports_discovery_time_filter=False,
        discovery_catalog_includes_object_class=True,
        discovery_catalog_includes_n_points=True,
        catalog_extra_columns=config.CATALOG_EXTRA_COLUMNS,
    )
    is_mock = False

    def resolve_target_name(self, name: str) -> MissionArchiveMatch | None:
        """Parses a Gaia DR4 ``source_id``, or a prefixed Gaia DR3 one, from the caller's text.

        Bare digits are a DR4 id. A DR3 id needs its prefix (``Gaia DR3 <digits>``)
        and is passed on as such; ``search_catalog`` translates it.

        Args:
            name (str): Raw Target field text.

        Returns:
            MissionArchiveMatch or None: Match when the text is a source_id.
        """
        return _match_dr4(parse_gaia_source_id(name)) or _match_dr3(_parse_prefixed_dr3(name))

    def pick_archive_id_from_simbad(
        self,
        simbad_result: SimbadResolveResult,
    ) -> MissionArchiveMatch | None:
        """Picks a Gaia id from Simbad's identifiers: ``Gaia DR4`` first, else ``Gaia DR3``.

        Args:
            simbad_result (SimbadResolveResult): Shared Simbad resolve payload.

        Returns:
            MissionArchiveMatch or None: DR4 id, or a ``Gaia DR3 <id>`` archive id
            for ``search_catalog`` to translate; ``None`` when Simbad lists neither.
        """
        identifiers = simbad_result.identifiers
        for identifier in identifiers:
            match = _match_dr4(_parse_prefixed_dr4(identifier))
            if match is not None:
                return match
        for identifier in identifiers:
            match = _match_dr3(_parse_prefixed_dr3(identifier))
            if match is not None:
                return match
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
        """Looks up one Gaia DR4 source by DR4 ``source_id`` or by ``Gaia DR3 <id>``.

        Args:
            ra_deg (float, optional): Ignored; no cone search.
            dec_deg (float, optional): Ignored; no cone search.
            radius_arcsec (float, optional): Ignored; no cone search.
            object_name (str, optional): Gaia DR4 ``source_id`` text, or ``Gaia DR3 <id>``.
            archive_id (str, optional): Gaia DR4 ``source_id``, or ``Gaia DR3 <id>``.
            time_start_mjd (float, optional): Ignored.
            time_end_mjd (float, optional): Ignored.
            **mission_options: Unused.

        Returns:
            astropy.table.Table: Catalogue rows (empty when no id is given, a DR3
            id has no probable DR4 match, or the source has no epoch photometry).
        """
        source_id = None
        for candidate in (archive_id, object_name):
            if candidate is None:
                continue
            source_id = parse_gaia_source_id(str(candidate))
            if source_id is None:
                dr3_source_id = _parse_prefixed_dr3(str(candidate))
                if dr3_source_id is not None:
                    source_id = self._dr4_source_id_of_dr3(dr3_source_id)
            if source_id is not None:
                break
        if source_id is None:
            return empty_catalog_table(config.CATALOG_EXTRA_COLUMNS)

        adql = config.adql_gaia_source_by_id(source_id)
        source_table = run_tap_sync_query(config.TAP_URL, adql, dialect=config.TAP_QUERY_DIALECT)
        if len(source_table) == 0:
            return empty_catalog_table(config.CATALOG_EXTRA_COLUMNS)
        catalog = map_source_table_to_catalog(source_table, provider_id=self.mission_id)
        return self.finalize_discovery_catalog(catalog)

    def fetch_lightcurve(
        self,
        lc_key: str,
        *,
        force_refresh: bool = False,
        discovery_context=None,
    ) -> bytes:
        """Downloads the archive file and issues the sampling (and band) the key names.

        Args:
            lc_key (str): Serialised fetch handle from a catalogue row.
            force_refresh (bool): Ignored; no local cache.
            discovery_context: Unused.

        Returns:
            bytes: VOTable, one row per CCD observation (CCD) or per transit in one band (transit).

        Raises:
            ValueError: Invalid key, unknown sampling, an unusable file, or
                a failed download (``ProviderUnavailableError`` when the server
                is at fault).
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        payload = decode_lc_key(lc_key)["payload"]
        source_id = payload.get("source_id")
        sampling = payload.get("sampling")
        if source_id is None:
            raise ValueError(f"{self.display_name}: lc_key payload missing source_id.")
        if sampling not in config.SAMPLING_LABELS:
            raise ValueError(f"{self.display_name}: unknown sampling {sampling!r} in lc_key.")

        ra_deg, dec_deg = payload.get("ra_deg"), payload.get("dec_deg")
        if sampling == config.SAMPLING_TRANSIT:
            band_code = payload.get("band")
            if band_code not in config.TRANSIT_BAND_CODES:
                raise ValueError(f"{self.display_name}: unknown band {band_code!r} in lc_key.")
            logger.info("%s fetch source_id=%s sampling=%s band=%s", self.display_name, source_id, sampling, band_code)
            raw_bytes = datalink.fetch_product_bytes(source_id, config.RETRIEVAL_TYPE_EPOCH_PHOTOMETRY)
            return issue_transit_band(
                raw_bytes, source_id=source_id, band_code=band_code, ra_deg=ra_deg, dec_deg=dec_deg
            )

        logger.info("%s fetch source_id=%s sampling=%s", self.display_name, source_id, sampling)
        raw_bytes = datalink.fetch_product_bytes(source_id, config.RETRIEVAL_TYPE_EPOCH_PHOTOMETRY_CCD)
        return flatten_ccd_product(
            raw_bytes,
            source_id=source_id,
            ra_deg=ra_deg,
            dec_deg=dec_deg,
        )

    def _dr4_source_id_of_dr3(self, dr3_source_id: int) -> int | None:
        """Returns the Gaia DR4 source that probably is this Gaia DR3 source.

        Of several probable matches, the one with the smallest
        ``|magnitude_difference|`` (config.py).

        Args:
            dr3_source_id (int): Gaia DR3 source identifier.

        Returns:
            int or None: DR4 ``source_id``; ``None`` when there is no probable match.

        Raises:
            ValueError: When several probable matches exist and none has a
                magnitude difference to choose by.
        """
        adql = config.adql_dr4_matches_of_dr3_source(dr3_source_id)
        matches = run_tap_sync_query(config.TAP_URL, adql, dialect=config.TAP_QUERY_DIALECT)
        if len(matches) == 0:
            logger.info("%s no probable DR4 match for Gaia DR3 %s", self.display_name, dr3_source_id)
            return None
        if len(matches) == 1:
            chosen = matches[0]
        else:
            difference = np.abs(np.ma.filled(np.ma.asarray(matches["magnitude_difference"], dtype=float), np.nan))
            if not np.isfinite(difference).any():
                raise ValueError(
                    f"{self.display_name}: Gaia DR3 {dr3_source_id} has {len(matches)} probable DR4 "
                    "matches and none has a magnitude_difference to choose by."
                )
            chosen = matches[int(np.nanargmin(difference))]
        source_id = int(chosen["source_id"])
        logger.info(
            "%s Gaia DR3 %s -> Gaia DR4 %s (%s probable matches; angular_distance=%s mas, "
            "magnitude_difference=%s mag)",
            self.display_name,
            dr3_source_id,
            source_id,
            len(matches),
            chosen["angular_distance"],
            chosen["magnitude_difference"],
        )
        return source_id


def _parse_prefixed_dr4(text: str | None) -> int | None:
    """Parses ``Gaia DR4 <digits>`` only (not bare digits).

    Args:
        text (str, optional): Identifier string.

    Returns:
        int or None: DR4 source id.
    """
    if text is None or not str(text).strip().lower().replace(" ", "").startswith("gaiadr4"):
        return None
    return parse_gaia_source_id(text)


def _parse_prefixed_dr3(text: str | None) -> int | None:
    """Parses ``Gaia DR3 <digits>`` only; bare digits are a DR4 id in this provider.

    Args:
        text (str, optional): Identifier string.

    Returns:
        int or None: DR3 source id.
    """
    if text is None or not str(text).strip().lower().replace(" ", "").startswith("gaiadr3"):
        return None
    return dr3_ids.parse_gaia_source_id(text)


def _match_dr4(source_id: int | None) -> MissionArchiveMatch | None:
    """Wraps a DR4 source id as an archive match.

    Args:
        source_id (int, optional): Gaia DR4 source id.

    Returns:
        MissionArchiveMatch or None: Match, or ``None`` without an id.
    """
    if source_id is None:
        return None
    return MissionArchiveMatch(
        archive_id=str(source_id),
        match_kind="gaia_source_id",
        matched_label=format_gaia_source_name(source_id),
    )


def _match_dr3(dr3_source_id: int | None) -> MissionArchiveMatch | None:
    """Wraps a DR3 source id as an archive match that ``search_catalog`` translates.

    Args:
        dr3_source_id (int, optional): Gaia DR3 source id.

    Returns:
        MissionArchiveMatch or None: Match with archive id ``Gaia DR3 <id>``.
    """
    if dr3_source_id is None:
        return None
    label = dr3_ids.format_gaia_source_name(dr3_source_id)
    return MissionArchiveMatch(archive_id=label, match_kind="gaia_dr3_source_id", matched_label=label)
