"""FRAM lightcurve plugin."""

from __future__ import annotations

from astropy.table import Table

from lc_discovery.base import MissionCapabilities, MissionLightcurveProvider
from lc_discovery.catalog_schema import empty_catalog_table
from lc_discovery.coverage import ONGOING_MJD_END, WAVEBAND_OPTICAL, MissionCoverage
from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.fram import config
from lc_discovery.providers.fram.catalog import EXTRA_COLUMNS, read_key_payload
from lc_discovery.providers.fram.measurements import clean, fetch_measurements, of_band
from lc_discovery.providers.fram.search import search_position
from lc_discovery.providers.fram.votable import issue_votable


class FramProvider(MissionLightcurveProvider):
    """Photometry of the FRAM robotic telescopes (no provider-side cache)."""

    mission_id = config.PROVIDER_ID
    display_name = config.DISPLAY_NAME
    export_profile = config.EXPORT_PROFILE
    summary = "FRAM: small robotic telescopes that watch the atmosphere at the Pierre Auger Observatory (Argentina), La Palma and Paranal; their images also give photometry of stars."
    description = (
        "FRAM: small robotic telescopes of the Institute of Physics of the Czech Academy of Sciences "
        "that watch the atmosphere at the Pierre Auger Observatory (Argentina), La Palma (Spain) and "
        "Paranal (Chile). Their images also give photometry of stars.\n"
        "Where from: the FRAM archive (http://fram.fzu.cz/).\n"
        "Bands: B, V, R, I, z and N (without a filter); z and N are rare. The zero points in Jy for B, "
        "V, R and I (SVO, Vega system) are our choice; z and N have none.\n"
        "Time coverage: from January 2014, still observing. Times are MJD in UTC. The archive does not "
        "say whether it is the start or the middle of the exposure, nor whether a heliocentric or "
        "barycentric correction is applied.\n"
        "Sky: the archive gives no map, so the coverage is unknown.\n"
        "Two light curves for each band: the archive has no list of stars, so a light curve is made of "
        "the measurements around the position. Take 10 arcsec in a crowded field and 40 arcsec for an "
        "isolated star, which gives more points. Only measurements that pass the quality cuts of the "
        "archive and are probably the star are given; the VOTable says how many were left out and has "
        "the address of the full table.\n"
        "Please check the data before use. Expect a scatter of about 0.05 mag at 11 mag. The archive "
        "does not describe the aperture. The wide-field pixels are 6 or 14 arcsec, so a close neighbour "
        "can add its light, also with the small radius. The cameras can differ by tenths of a magnitude "
        "(columns site and ccd).\n"
        "Search: position only. The radius of the search is not used: the radii of the light curves are "
        "fixed. The first search of a position can take some minutes. Find the position of a name first, "
        "for example with Simbad.\n"
        "References: Janecek et al. (2019), EPJ Web of Conferences 197, 02008; Prouza et al. (2010), "
        "Advances in Astronomy, 849382."
        "\nSearch row columns: one row for each band and radius. distance_arcsec (always 0), ra_deg, dec_deg (the "
        "searched position), object_name (made of it), filter_name, radius, n_points, mag "
        "(median), t_min, t_max, survey, provider_note and lc_key are always filled. filter_identifier is given for B, V, R and I. Empty: object_class, period, "
        "epoch."
    )
    data_group = mission_id
    is_subset = False
    subset_description = ""
    group_rank = 1
    # Time: "First Night: 20140101" at http://fram.fzu.cz/ (2026-12-16). Sky: no map. Spectrum:
    # the response of the channel without a filter and of z is not known.
    coverage = MissionCoverage(
        spatial=None,
        temporal=((56658.0, ONGOING_MJD_END),),
        spectral=None,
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
        catalog_extra_columns=EXTRA_COLUMNS,
    )
    is_mock = False

    def default_search_radius_arcsec(self) -> float:
        """Returns the largest radius of a light curve; the search itself does not use it.

        Returns:
            float: Radius in arcseconds.
        """
        return max(config.RADII_ARCSEC)

    def max_discovery_search_radius_deg(self) -> float:
        """Returns the largest cone radius: one position is one star, not a field of stars.

        Returns:
            float: Upper bound in degrees.
        """
        return 60.0 / 3600.0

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
            radius_arcsec (float, optional): Checked, but not used: the radii are fixed.
            object_name (str, optional): Ignored.
            archive_id (str, optional): Ignored.
            time_start_mjd (float, optional): Ignored; time filtering is unsupported.
            time_end_mjd (float, optional): Ignored; time filtering is unsupported.
            **mission_options: Reserved for future provider options.

        Returns:
            astropy.table.Table: One row for each band and radius (possibly empty).

        Raises:
            ValueError: The radius is too large, or the archive failed.
        """
        if ra_deg is None or dec_deg is None or radius_arcsec is None:
            return empty_catalog_table(EXTRA_COLUMNS)
        ra, dec, _radius = self._require_cone_search(
            ra_deg=ra_deg, dec_deg=dec_deg, radius_arcsec=radius_arcsec
        )
        return search_position(ra, dec)

    def fetch_lightcurve(
        self,
        lc_key: str,
        *,
        force_refresh: bool = False,
        discovery_context=None,
    ) -> bytes:
        """Downloads the light curve of one band.

        Args:
            lc_key (str): Serialised fetch handle from a catalogue row.
            force_refresh (bool): Accepted for API compatibility; nothing is cached.
            discovery_context: Accepted for API compatibility; not used.

        Returns:
            bytes: VOTable with the clean measurements in this band.

        Raises:
            ValueError: The key is invalid, the archive failed or has nothing in this band.
        """
        if not self.validate_lc_key(lc_key):
            raise ValueError(f"{self.display_name}: invalid lightcurve key.")
        request = read_key_payload(decode_lc_key(lc_key)["payload"])
        table = fetch_measurements(request.ra_deg, request.dec_deg, request.radius_arcsec)
        archive = of_band(table, request.band)
        if not len(clean(archive)):
            raise ValueError(
                f"{self.display_name}: the archive has no good measurements in the band {request.band} "
                "at this position."
            )
        return issue_votable(archive, request)
