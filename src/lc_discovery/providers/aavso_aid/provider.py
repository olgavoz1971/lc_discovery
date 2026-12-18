"""AAVSO International Database (AID) light-curve plugin.

Search finds the star in VSX (name, AUID or a narrow cone), downloads its observations once
(``api.delim``), stores the answer and returns one catalogue row per AAVSO band. Fetch issues
one band as a VOTable from the stored answer. See docs/providers/aavso_aid.md.
"""

from __future__ import annotations

import logging
import re
from datetime import datetime, timezone

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from lc_discovery.base import MissionArchiveMatch, MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table, validate_catalog_table
from lc_discovery.coverage import MissionCoverage
from lc_discovery.lc_key import decode_lc_key, encode_lc_key
from lc_discovery.providers.aavso_aid import cache, client, config, observations, votable
from lc_discovery.shared import filter_spectral_coverage
from lc_discovery.vsx import VsxObject

logger = logging.getLogger(__name__)

AUID_PATTERN = re.compile(r"^\s*(\d{3}-[A-Z]{3}-\d{3})\s*$")


def parse_auid(text: str | None) -> str | None:
    """Returns the AUID when the text is one (for example ``000-BCP-220``).

    Args:
        text (str, optional): Caller text.

    Returns:
        str or None: The AUID, or ``None``.
    """
    if text is None:
        return None
    match = AUID_PATTERN.match(str(text).upper())
    return match.group(1) if match else None


class AavsoAidProvider(MissionLightcurveProvider):
    """AAVSO International Database observations via the VSX views on vsx.aavso.org."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.PROVIDER_ID
    summary = "AAVSO International Database: observations of variable stars by amateur and professional observers worldwide (visual, CCD, DSLR, photoelectric), one light curve per AAVSO band."
    description = (
        "AAVSO International Database (AID): observations of variable stars contributed by "
        "amateur and professional observers worldwide, served by the AAVSO through VSX "
        "(https://vsx.aavso.org). One pooled table per star mixes visual, CCD, DSLR and "
        "photoelectric observations; this plugin issues one light curve per AAVSO band.\n"
        "Bands: whatever the observers used (41 AAVSO bands, for example Vis., V, B, R, I, "
        "Sloan, unfiltered CV and CR). Filter identifiers come from a hand-made map and only "
        "for UBVRI (Bessell) and Sloan ugriz; other bands have none.\n"
        "Time: Julian Dates as submitted by the observers. AAVSO states no time scale and no "
        "reference position (issued as TIMESYS UNKNOWN); a heliocentric JD from one observer "
        "is not marked. Not converted.\n"
        "Time coverage: depends on the star; observations go back to the 19th century for "
        "some stars (SS Cyg from 1889). Unknown for the database as a whole.\n"
        "Sky: all sky, only stars that AAVSO observers observed.\n"
        "Cost: search downloads all observations of a star to list its bands. For heavily "
        "observed stars this takes tens of seconds and can be hundreds of MB (SS Cyg on "
        "2026-12-10: 941 027 observations, 182 MB, 34 s). Pass a time window to limit it; the "
        "rows then describe that window only.\n"
        "Cone search: limited to 1 arcmin (in practice one star). Only VSX stars with an AAVSO "
        "Unique Identifier (AUID) are downloaded; stars without one are skipped (they showed "
        "no observations).\n"
        "Id lookup: the archive id is the AUID (for example 000-BCP-220), from VSX; Simbad "
        "does not list it. Names are resolved by VSX.\n"
        "No period or epoch is given: VSX is a catalogue compiled from the literature, not "
        "derived from these observations.\n"
        "Data usage: AAVSO Data Usage Guidelines (2025-10-01): acknowledge the observers and "
        "the AAVSO, facility keyword 'AAVSO (AID)'; the issued file carries the texts.\n"
        "Search row columns: distance_arcsec (0 for a name or id search), ra_deg, dec_deg "
        "(VSX J2000 position), object_name (VSX name), filter_name ('AAVSO <band>') and lc_key "
        "are always filled. One row per AAVSO band of the star. Also filled: n_points "
        "(observations of the band, upper limits included), t_min and t_max (first and last "
        "JD minus 2400000.5, time frame unknown), object_class (VSX variability type), survey, "
        "provider_note (number of upper limits, and the window when one was given), "
        "filter_identifier (only for mapped bands). Empty: mag, period, epoch."
    )
    data_group = config.PROVIDER_ID
    is_subset = False
    subset_description = ""
    group_rank = 1
    coverage = MissionCoverage(
        spatial="0/0-11",
        temporal=None,
        spectral=filter_spectral_coverage.AAVSO_AID_SPECTRAL,
        waveband=("Optical", "Infrared"),
    )
    capabilities = MissionCapabilities(
        supports_cone_search=True,
        supports_name_resolve=True,
        supports_id_lookup=True,
        supports_force_refresh=True,
        supports_cache_purge=True,
        provides_catalog_epoch_period=False,
        supports_discovery_time_filter=True,
        discovery_catalog_includes_object_class=True,
        discovery_catalog_includes_n_points=True,
    )
    is_mock = False

    def default_search_radius_arcsec(self) -> float:
        """Returns the default cone radius.

        Returns:
            float: 10 arcsec.
        """
        return config.DEFAULT_SEARCH_RADIUS_ARCSEC

    def max_discovery_search_radius_deg(self) -> float:
        """Returns the maximum cone radius.

        Returns:
            float: 1 arcmin in degrees.
        """
        return config.MAX_DISCOVERY_SEARCH_RADIUS_DEG

    def discovery_cone_limit_entity_label(self) -> str:
        """Returns the wording for the cone limit.

        Returns:
            str: ``VSX stars``.
        """
        return "VSX stars"

    def resolve_target_name(self, name: str) -> MissionArchiveMatch | None:
        """Recognises an AUID typed by the caller.

        Args:
            name (str): Caller text.

        Returns:
            MissionArchiveMatch or None: The AUID, when the text is one.
        """
        auid = parse_auid(name)
        if auid is None:
            return None
        return MissionArchiveMatch(archive_id=auid, match_kind="aavso_auid", matched_label=auid)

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
        """Finds the star(s), downloads their observations and lists one row per band.

        Args:
            ra_deg (float, optional): Cone centre RA (ICRS), degrees.
            dec_deg (float, optional): Cone centre Dec (ICRS), degrees.
            radius_arcsec (float, optional): Cone radius, at most 60 arcsec.
            object_name (str, optional): Star name (resolved by VSX) or AUID.
            archive_id (str, optional): AUID.
            time_start_mjd (float, optional): Start of the window, MJD; sent as JD.
            time_end_mjd (float, optional): End of the window, MJD; sent as JD.
            **mission_options: Ignored (``centre_epoch`` is not supported).

        Returns:
            astropy.table.Table: Catalogue rows (possibly empty).

        Raises:
            ValueError: On a bad cone or window.
            ProviderUnavailableError: When VSX does not answer.
            ProviderResponseFormatError: When an answer cannot be read.
        """
        fromjd = None if time_start_mjd is None else float(time_start_mjd) + config.JD_MINUS_MJD
        tojd = None if time_end_mjd is None else float(time_end_mjd) + config.JD_MINUS_MJD
        if fromjd is not None and tojd is not None and fromjd > tojd:
            raise ValueError(f"{self.display_name}: time_start_mjd is after time_end_mjd.")

        centre: tuple[float, float] | None = None
        cone_count: int | None = None
        identifier = archive_id if archive_id else object_name
        if identifier:
            star = client.fetch_object(parse_auid(identifier) or str(identifier).strip())
            stars = [star] if star is not None else []
            if not stars:
                logger.info("%s VSX does not know %r", self.display_name, identifier)
        elif ra_deg is not None or dec_deg is not None or radius_arcsec is not None:
            ra, dec, radius = self._require_cone_search(
                ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
            )
            centre = (ra, dec)
            stars = client.fetch_cone(ra, dec, radius / 3600.0)
            stars = [s for s in stars if self._separation_arcsec(centre, s) <= radius]
            cone_count = len(stars)
        else:
            return empty_catalog_table()

        rows: list[dict] = []
        for star in sorted(stars, key=lambda s: self._separation_arcsec(centre, s)):
            if config.REQUIRE_AUID and not star.auid:
                logger.info("%s skipping %s: no AUID in VSX", self.display_name, star.name)
                continue
            rows.extend(self._rows_for_star(star, centre=centre, fromjd=fromjd, tojd=tojd))

        if not rows:
            return empty_catalog_table()
        catalog = validate_catalog_table(Table(rows=rows))
        return self.finalize_discovery_catalog(catalog, cone_query_row_count=cone_count)

    def _rows_for_star(
        self,
        star: VsxObject,
        *,
        centre: tuple[float, float] | None,
        fromjd: float | None,
        tojd: float | None,
    ) -> list[dict]:
        """Downloads (or reads) one star's observations and builds its band rows.

        Args:
            star (VsxObject): VSX record with an AUID.
            centre (tuple, optional): Cone centre (RA, Dec) in degrees.
            fromjd (float, optional): First Julian Date.
            tojd (float, optional): Last Julian Date.

        Returns:
            list[dict]: Catalogue rows, one per band (the catalogue is later sorted by
            distance, object name and filter name).
        """
        text, url = self._star_observations(star.auid, fromjd=fromjd, tojd=tojd)
        summaries = observations.summarise_bands(text, url=url)
        distance = self._separation_arcsec(centre, star)
        window_note = (
            f" Counts for the window {votable._window_text(fromjd, tojd)} only."
            if fromjd is not None or tojd is not None
            else ""
        )
        rows = []
        for item in summaries:
            key = encode_lc_key(
                self.mission_id,
                {
                    "auid": star.auid,
                    "band": item.band,
                    "fromjd": fromjd,
                    "tojd": tojd,
                    "object_name": star.name,
                    "ra_deg": star.ra_deg,
                    "dec_deg": star.dec_deg,
                },
            )
            rows.append(
                {
                    "distance_arcsec": distance,
                    "ra_deg": star.ra_deg,
                    "dec_deg": star.dec_deg,
                    "object_name": star.name,
                    "filter_name": config.band_filter_name(item.band),
                    "lc_key": key,
                    "filter_identifier": config.AAVSO_BAND_FILTER_IDENTIFIER.get(item.band, ""),
                    "n_points": item.n_points,
                    "t_min": item.jd_min - config.JD_MINUS_MJD,
                    "t_max": item.jd_max - config.JD_MINUS_MJD,
                    "object_class": star.variability_type or "",
                    "survey": config.SURVEY,
                    "provider_note": f"{item.n_upper_limits} upper limits (fainterThan = 1).{window_note}",
                }
            )
        return rows

    def _star_observations(
        self, auid: str, *, fromjd: float | None, tojd: float | None
    ) -> tuple[str, str]:
        """Returns the stored answer for a star and window, downloading it when missing.

        Args:
            auid (str): AAVSO Unique Identifier.
            fromjd (float, optional): First Julian Date.
            tojd (float, optional): Last Julian Date.

        Returns:
            tuple[str, str]: Answer text and its request URL.
        """
        url = client.observation_url(auid, fromjd=fromjd, tojd=tojd)
        path = cache.path_for(auid, fromjd, tojd)
        text = cache.load(path)
        if text is None:
            text = client.fetch_observations(auid, fromjd=fromjd, tojd=tojd)
            observations.check_header([line for line in text.splitlines() if line.strip()][:1], url=url)
            cache.store(path, text)
        return text, url

    @staticmethod
    def _separation_arcsec(centre: tuple[float, float] | None, star: VsxObject) -> float:
        """Separation of a star from the cone centre.

        Args:
            centre (tuple, optional): (RA, Dec) in degrees; ``None`` for a name search.
            star (VsxObject): VSX record.

        Returns:
            float: Arcseconds; 0.0 without a centre.
        """
        if centre is None:
            return 0.0
        a = SkyCoord(centre[0] * u.deg, centre[1] * u.deg)
        b = SkyCoord(star.ra_deg * u.deg, star.dec_deg * u.deg)
        return float(a.separation(b).arcsec)

    def _key_payload(self, lc_key: str) -> dict:
        """Decodes and checks an lc_key of this plugin.

        Args:
            lc_key (str): Opaque key.

        Returns:
            dict: Payload.

        Raises:
            ValueError: When the key is not valid for this plugin.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        payload = decode_lc_key(lc_key)["payload"]
        for name in ("auid", "band", "object_name", "ra_deg", "dec_deg"):
            if payload.get(name) in (None, ""):
                raise ValueError(f"{self.display_name}: lc_key payload missing {name}.")
        return payload

    def fetch_lightcurve(
        self,
        lc_key: str,
        *,
        force_refresh: bool = False,
        discovery_context=None,
    ) -> bytes:
        """Issues the light curve of one band.

        Reads the answer stored by search; without it, downloads only this band (server-side
        filter) and stores that answer.

        Args:
            lc_key (str): Opaque key from a catalogue row.
            force_refresh (bool): Delete the stored answers of this key and download the band
                again.
            discovery_context: Unused.

        Returns:
            bytes: VOTable.
        """
        payload = self._key_payload(lc_key)
        auid, band = str(payload["auid"]), str(payload["band"])
        fromjd, tojd = payload.get("fromjd"), payload.get("tojd")
        star_path = cache.path_for(auid, fromjd, tojd)
        band_path = cache.path_for(auid, fromjd, tojd, band)
        if force_refresh:
            cache.remove(star_path, band_path)

        text = cache.load(star_path)
        path, url = star_path, client.observation_url(auid, fromjd=fromjd, tojd=tojd)
        if text is None:
            path, url = band_path, client.observation_url(auid, fromjd=fromjd, tojd=tojd, band=band)
            text = cache.load(band_path)
            if text is None:
                text = client.fetch_observations(auid, fromjd=fromjd, tojd=tojd, band=band)
                rows = observations.band_rows(text, band, url=url)
                cache.store(band_path, text)
            else:
                rows = observations.band_rows(text, band, url=url)
        else:
            rows = observations.band_rows(text, band, url=url)

        retrieved = None
        if path.is_file():
            retrieved = datetime.fromtimestamp(path.stat().st_mtime, tz=timezone.utc).strftime(
                "%Y-%m-%dT%H:%M:%SZ"
            )
        context = votable.IssueContext(
            auid=auid,
            object_name=str(payload["object_name"]),
            ra_deg=float(payload["ra_deg"]),
            dec_deg=float(payload["dec_deg"]),
            band=band,
            fromjd=fromjd,
            tojd=tojd,
            source_url=url,
            retrieved_utc=retrieved,
        )
        return votable.issue_votable(rows, context)

    def purge_cached_product(self, lc_key: str) -> bool:
        """Deletes the stored answers behind one key.

        The star answer holds all bands of the star and window, so the other bands of that
        star are downloaded again too.

        Args:
            lc_key (str): Opaque key from a catalogue row.

        Returns:
            bool: True when a stored answer was deleted.
        """
        payload = self._key_payload(lc_key)
        auid, band = str(payload["auid"]), str(payload["band"])
        fromjd, tojd = payload.get("fromjd"), payload.get("tojd")
        return cache.remove(
            cache.path_for(auid, fromjd, tojd), cache.path_for(auid, fromjd, tojd, band)
        )
