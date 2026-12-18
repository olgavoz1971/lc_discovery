"""Gaia DR4 provider (ESAC Gaia Archive): id, name and cone lookup; CCD and transit epoch photometry.

See docs/providers/gaia_dr4_esac.md.
"""

from __future__ import annotations

import logging
import math

import numpy as np
from astropy.table import Table

from lc_discovery.base import MissionArchiveMatch, MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import ALL_SKY_MOC, WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.gaia_dr4_esac import config, datalink
from lc_discovery.providers.gaia_dr4_esac.catalog import map_source_table_to_catalog, merge_cone_details
from lc_discovery.providers.gaia_dr4_esac.fetch_metadata import flatten_ccd_product, issue_transit_band
from lc_discovery.providers.gaia_dr4_esac.period_epoch import pick_period_epoch, period_epoch_params
from lc_discovery.shared import gaia_dr3_source_id as dr3_ids
from lc_discovery.shared.gaia_dr4_source_id import format_gaia_source_name, parse_gaia_source_id
from lc_discovery.simbad import SimbadResolveResult
from lc_discovery.tap.client import run_tap_sync_query

logger = logging.getLogger(__name__)

if config.RETRIEVE_N_POINTS_ESTIMATE:
    _N_POINTS_TEXT = (
        "n_points is a rough estimate (at most the rows issued) from gaiadr4.vari_summary "
        "num_selected_gccd (CCD), num_selected_g_fov / _bp / _rp (transit), "
        "empty for sources not in vari_summary; that table has no index, so "
        "the lookup takes about 10 to 20 s. "
    )
    _EMPTY_N_POINTS = ""
else:
    _N_POINTS_TEXT = (
        "n_points is switched off (config.RETRIEVE_N_POINTS_ESTIMATE): its "
        "only source, gaiadr4.vari_summary, has no index and takes about 10 "
        "to 20 s. "
    )
    _EMPTY_N_POINTS = ", n_points"


class GaiaDr4EsacProvider(MissionLightcurveProvider):
    """Gaia DR4 CCD-level epoch photometry by source_id, for experiments."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.PROVIDER_ID
    summary = "Gaia DR4 epoch photometry from the ESA Gaia Archive (2014 to 2020): G for every CCD, and G, BP, RP for every transit."
    description = (
        "Gaia DR4 epoch photometry from the ESAC Gaia Archive. Two samplings: CCD "
        "(G only; one row per sky-mapper or astrometric-field CCD observation) "
        "and transit (G, BP or RP; one row per field-of-view transit).\n"
        "Where from: the Gaia Archive (gea.esac.esa.int); discovery by TAP, "
        "the file from the data server (RETRIEVAL_TYPE=EPOCH_PHOTOMETRY_CCD "
        "or EPOCH_PHOTOMETRY), by URL, without the slow DataLink links call.\n"
        "Bands: G (CCD and transit), BP and RP (transit).\n"
        "Time coverage: 25 July 2014 to 20 January 2020 (the DR4 observing "
        "period, 66 months; https://www.cosmos.esa.int/web/gaia/dr4). No time "
        "window in the search.\n"
        "Sky: all sky; only sources with has_epoch_photometry.\n"
        "Id lookup: Gaia DR4 source_id (digits, or \"Gaia DR4 <digits>\"), or "
        "\"Gaia DR3 <digits>\", translated through gaiadr4.dr3_neighbourhood "
        "(probable matches only; of several, the smallest |magnitude_difference|).\n"
        "Name lookup: from Simbad's identifiers, a \"Gaia DR4 \" one if listed, "
        "else the \"Gaia DR3 \" one, translated as above.\n"
        "Cone search: every source with epoch photometry in the cone, nearest "
        "first, four rows each; none is picked. Positions are the catalogue's, "
        "at epoch J2017.5. Optional centre_epoch (Julian year, default None): "
        "the epoch of the cone centre (e.g. 2000.0 for a Simbad position). "
        "With it, the Gaia positions are moved to that epoch on the server "
        "(ivo_epoch_prop_pos) before the radius and distance_arcsec are "
        "applied, so a high proper-motion star is found where the centre "
        "catalogue put it; the search cone is first widened by "
        "|centre_epoch - 2017.5| x 10.5\"/yr (184\" for 2000.0), which makes the "
        "query SLOWER. centre_epoch must lie in 1900 to 2100. None: no "
        "propagation, distance at J2017.5. The cone takes up to 100 Gaia "
        "sources (with or without epoch photometry), then reads the epoch "
        "photometry flags and the class by id.\n"
        "Calibration: filter, Jy zero point and magnitude system from each "
        "downloaded file's own PhotCal. Each light curve adds the official "
        "DR4 zero point for electron/s fluxes (passbands v3.5: G 25.6273, BP "
        "25.3373, RP 24.7747 mag). Its mag column stays the archive's, computed "
        "with the processing zero points (v3.4: G 25.6237, BP 25.3313, RP "
        "24.7747), so flux converted to magnitude is mag + 0.0036 (G), + 0.0060 "
        "(BP), + 0 (RP); the issued file says so - see "
        "docs/providers/gaia_dr4_esac/gaia_dr4_photometric_calibration.md.\n"
        "Period and epoch: only from this archive's own variability tables "
        "(gaiadr4.vari_rrlyrae, vari_cepheid, vari_eclipsing_binary, "
        "vari_long_period_variable, vari_planetary_transit, "
        "vari_compact_companion, in that priority), written at fetch as "
        "TABLE PARAMs period and epoch (epoch in the time column's frame, per "
        "band where the archive has one; eclipsing binaries also get "
        "primary_eclipse_phase). "
        + ("Switched ON. " if config.PROVIDE_PERIOD_EPOCH else
           "Currently SWITCHED OFF (config.PROVIDE_PERIOD_EPOCH): the tables "
           "are not indexed yet and the query takes about a minute. ")
        + "Never taken from another catalogue.\n"
        "Reference: TO CONFIRM.\n"
        "Search row columns: distance_arcsec (0 for an id or name lookup; "
        "in a cone, at J2017.5 or at centre_epoch), ra_deg and dec_deg (J2017.5), object_name, "
        "filter_name (Gaia G, BP or RP), lc_key, survey, provider_note and "
        "Sampling are always filled; mag (mean G, on G rows only) and "
        "object_class when the archive has them. Empty: filter_identifier "
        f"(known only from the file), t_min, t_max, period, epoch{_EMPTY_N_POINTS}. "
        + _N_POINTS_TEXT
        + "Four rows per source: Sampling CCD (Gaia G), and Sampling transit "
        "for Gaia G, BP and RP. Each band downloads the whole three-band file "
        "again (no cache)."
    )
    data_group = config.DATA_GROUP
    is_subset = False
    subset_description = ""
    group_rank = 1
    coverage = MissionCoverage(
        spatial=ALL_SKY_MOC,
        temporal=config.COVERAGE_TEMPORAL_MJD,
        spectral=config.COVERAGE_SPECTRAL_J,
        waveband=WAVEBAND_OPTICAL,
    )
    capabilities = MissionCapabilities(
        supports_cone_search=True,
        supports_name_resolve=True,
        supports_id_lookup=True,
        supports_force_refresh=False,
        supports_cache_purge=False,
        provides_catalog_epoch_period=False,
        supports_discovery_time_filter=False,
        discovery_catalog_includes_object_class=True,
        discovery_catalog_includes_n_points=config.RETRIEVE_N_POINTS_ESTIMATE,
        catalog_extra_columns=config.CATALOG_EXTRA_COLUMNS,
    )
    is_mock = False

    def discovery_cone_limit_entity_label(self) -> str:
        """Says what the cone ``TOP`` limit counts.

        Returns:
            str: ``Gaia DR4 sources`` (``gaia_source`` rows, before the epoch
            photometry check).
        """
        return "Gaia DR4 sources"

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
        centre_epoch: float | None = None,
        **mission_options,
    ) -> Table:
        """Looks up Gaia DR4 sources by id (DR4, or ``Gaia DR3 <id>``) or by cone.

        An id or name, when given, wins over the cone.

        Args:
            ra_deg (float, optional): Cone centre right ascension in degrees.
            dec_deg (float, optional): Cone centre declination in degrees.
            radius_arcsec (float, optional): Cone radius in arcseconds.
            object_name (str, optional): Gaia DR4 ``source_id`` text, or ``Gaia DR3 <id>``.
            archive_id (str, optional): Gaia DR4 ``source_id``, or ``Gaia DR3 <id>``.
            time_start_mjd (float, optional): Ignored.
            time_end_mjd (float, optional): Ignored.
            centre_epoch (float, optional): Epoch of the cone centre, Julian
                year. ``None`` (default): no propagation, distances at J2017.5.
                Given: positions are propagated to it; the query is slower.
            **mission_options: Unused.

        Returns:
            astropy.table.Table: Catalogue rows (empty when nothing is found,
            a DR3 id has no probable DR4 match, or no source has epoch
            photometry).

        Raises:
            ValueError: Invalid cone arguments or ``centre_epoch``.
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
            if ra_deg is not None and dec_deg is not None and radius_arcsec is not None:
                return self._cone_search(
                    ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec, centre_epoch=centre_epoch
                )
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
                raw_bytes,
                source_id=source_id,
                band_code=band_code,
                ra_deg=ra_deg,
                dec_deg=dec_deg,
                extra_table_params=self._period_epoch_params(source_id, band_code),
            )

        logger.info("%s fetch source_id=%s sampling=%s", self.display_name, source_id, sampling)
        raw_bytes = datalink.fetch_product_bytes(source_id, config.RETRIEVAL_TYPE_EPOCH_PHOTOMETRY_CCD)
        return flatten_ccd_product(
            raw_bytes,
            source_id=source_id,
            ra_deg=ra_deg,
            dec_deg=dec_deg,
            extra_table_params=self._period_epoch_params(source_id, "G"),
        )

    def _period_epoch_params(self, source_id, band_code: str) -> list[dict]:
        """Reads the archive's period and epoch for one band, when switched on.

        Only with ``config.PROVIDE_PERIOD_EPOCH`` (hard-coded, currently False:
        the tables are not indexed yet and the query takes about a minute).

        Args:
            source_id: Gaia DR4 source identifier.
            band_code (str): ``G``, ``BP`` or ``RP`` (``G`` for the CCD sampling).

        Returns:
            list[dict]: TABLE PARAMs ``period``, ``epoch`` and any extra; empty
            when switched off or when the archive has no period for the source.
        """
        if not config.PROVIDE_PERIOD_EPOCH:
            return []
        rows = run_tap_sync_query(
            config.TAP_URL, config.adql_period_epoch(source_id), dialect=config.TAP_QUERY_DIALECT
        )
        choice = pick_period_epoch(rows[0] if len(rows) else None, band_code=band_code)
        if choice is None:
            logger.info("%s source_id=%s: the archive has no period", self.display_name, source_id)
        else:
            logger.info(
                "%s source_id=%s band=%s period=%s d (%s.%s) epoch=%s (%s)",
                self.display_name, source_id, band_code, choice.period_days, choice.source.table,
                choice.period_column, choice.epoch, choice.epoch_column,
            )
        return period_epoch_params(choice)

    def _cone_search(
        self,
        *,
        ra_deg: float,
        dec_deg: float,
        radius_arcsec: float,
        centre_epoch: float | None,
    ) -> Table:
        """Lists every source with epoch photometry in the cone, nearest first.

        Four queries (config.py): the cone on ``gaia_source``, then by id the
        epoch photometry flags, the class and, with
        ``config.RETRIEVE_N_POINTS_ESTIMATE``, the ``vari_summary`` counts.

        Args:
            ra_deg (float): Cone centre right ascension in degrees.
            dec_deg (float): Cone centre declination in degrees.
            radius_arcsec (float): Cone radius in arcseconds.
            centre_epoch (float, optional): Epoch of the centre, Julian year.

        Returns:
            astropy.table.Table: Catalogue rows, four per source.

        Raises:
            ValueError: Invalid cone arguments or ``centre_epoch``.
        """
        ra, dec, radius = self._require_cone_search(ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec)
        epoch = _centre_epoch(centre_epoch, self.display_name)
        adql = config.adql_gaia_source_cone(
            ra_deg=ra,
            dec_deg=dec,
            radius_arcsec=radius,
            centre_epoch=epoch,
            row_limit=self.max_discovery_catalog_rows(),
        )
        cone_table = run_tap_sync_query(config.TAP_URL, adql, dialect=config.TAP_QUERY_DIALECT)
        logger.info(
            "%s cone ra=%s dec=%s radius=%s\" centre_epoch=%s: %s Gaia sources",
            self.display_name, ra, dec, radius, epoch, len(cone_table),
        )
        if len(cone_table) == 0:
            return empty_catalog_table(config.CATALOG_EXTRA_COLUMNS)

        cone_ids = [int(source_id) for source_id in cone_table["source_id"]]
        flags = run_tap_sync_query(
            config.TAP_URL, config.adql_epoch_photometry_flags(cone_ids), dialect=config.TAP_QUERY_DIALECT
        )
        epoch_ids = [int(source_id) for source_id in flags["source_id"]]
        logger.info("%s %s of %s cone sources have epoch photometry", self.display_name, len(epoch_ids), len(cone_ids))
        if not epoch_ids:
            catalog = empty_catalog_table(config.CATALOG_EXTRA_COLUMNS)
            return self.annotate_discovery_truncation(catalog, cone_query_row_count=len(cone_table))

        classes = run_tap_sync_query(
            config.TAP_URL, config.adql_classifier_of_sources(epoch_ids), dialect=config.TAP_QUERY_DIALECT
        )
        counts = None
        if config.RETRIEVE_N_POINTS_ESTIMATE:
            counts = run_tap_sync_query(
                config.TAP_URL, config.adql_vari_summary_of_sources(epoch_ids), dialect=config.TAP_QUERY_DIALECT
            )
        sources = merge_cone_details(
            cone_table, epoch_photometry_ids=epoch_ids, classifier_table=classes, vari_summary_table=counts
        )
        catalog = map_source_table_to_catalog(sources, provider_id=self.mission_id)
        return self.finalize_discovery_catalog(catalog, cone_query_row_count=len(cone_table))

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


def _centre_epoch(value, display_name: str) -> float | None:
    """Validates ``centre_epoch``.

    Args:
        value: ``None``, or the epoch of the cone centre as a Julian year.
        display_name (str): Provider name for the error message.

    Returns:
        float or None: The epoch, or ``None`` (no propagation).

    Raises:
        ValueError: When the value is not a finite number.
    """
    if value is None:
        return None
    try:
        epoch = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{display_name}: centre_epoch must be a Julian year (e.g. 2000.0), got {value!r}.") from exc
    if not math.isfinite(epoch) or not config.CENTRE_EPOCH_MIN <= epoch <= config.CENTRE_EPOCH_MAX:
        raise ValueError(
            f"{display_name}: centre_epoch must be a Julian year from {config.CENTRE_EPOCH_MIN:g} "
            f"to {config.CENTRE_EPOCH_MAX:g}, got {value!r}."
        )
    return epoch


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
