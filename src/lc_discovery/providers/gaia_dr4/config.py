"""Configuration and ADQL templates for the Gaia DR4 TAP + DataLink provider.

Updated 2026-12-02 against the live archive, once ``gea.esac.esa.int``
switched over on DR4's release day. The TAP-facing constants below are now
confirmed by a real query (``tap-server/tap/tables`` metadata plus a live
``run_sync`` call), not guessed:

- ``gaiadr4.gaia_source`` exists, with ``source_id``, ``ra``, ``dec``,
  ``phot_g_mean_mag`` as expected.
- The DR3 ``has_epoch_photometry`` flag moved, as a third-party draft-model
  note had anticipated: it now lives on ``gaiadr4.all_source_flags``
  (``source_id``, ``has_epoch_photometry``), not on ``gaia_source`` itself.
- ``gaiadr4.vari_classifier_result`` exists, but its class-name column is
  ``classifier_best_class_name`` (DR3: ``best_class_name``).
- The TAP service's ``capabilities`` document lists ADQL 2.0 and ADQL 2.1.

Still unconfirmed: the DataLink ``data-server`` host answered every request
with ``503 Service Unavailable`` when last checked (same release day,
shortly after the TAP service came up), so the ``links`` discovery step and
the download step are untested against a real response. The parameter names
themselves come from ESA's published "programmatic access" documentation,
which already names Gaia DR4 explicitly, so they are not guesses - only
whether the service matches that documentation yet is unconfirmed. The exact
``RETRIEVAL_TYPE`` string for epoch photometry is also still unconfirmed
(inferred from the naming of the sibling ``EPOCH_ASTROMETRY`` type); this
provider does not rely on it (see ``datalink.py``: it follows the
``access_url`` DataLink itself advertises, once that service responds).
"""

from __future__ import annotations

from dataclasses import dataclass

from lc_discovery.tap.adql import adql_top_limit_clause
from lc_discovery.tap.dialect import TapQueryDialect

PROVIDER_ID = "gaia_dr4"
DISPLAY_NAME = "Gaia DR4"

# Confirmed live 2026-12-02: the official ESA archive TAP endpoint.
TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
# Confirmed live: the capabilities document lists ADQL 2.0 and ADQL 2.1;
# 2.0 is kept for consistency with the sibling Gaia DR3 providers.
TAP_QUERY_DIALECT = TapQueryDialect.ADQL_2_0
MAX_DISCOVERY_SEARCH_RADIUS_DEG = 1.0

# Confirmed live against tap-server/tap/tables and a real run_sync call.
GAIA_SOURCE_TABLE = "gaiadr4.gaia_source"
ALL_SOURCE_FLAGS_TABLE = "gaiadr4.all_source_flags"
VARI_CLASSIFIER_RESULT_TABLE = "gaiadr4.vari_classifier_result"
# Confirmed live: the class-name column was renamed from DR3's
# best_class_name.
CLASSIFIER_CLASS_COLUMN = "classifier_best_class_name"
GAIA_SURVEY = "Gaia DR4"

FACILITY_NAME = "Gaia"
INSTRUMENT_NAME = "Gaia"

SOURCE_SELECT_COLUMNS = (
    "gs.source_id",
    "gs.ra",
    "gs.dec",
    "gs.phot_g_mean_mag",
    "vcr.classifier_best_class_name",
)

# --- DataLink (fetch step) --------------------------------------------------
# Parameter names and base URLs confirmed from ESA's Gaia archive
# "programmatic access" documentation, which already documents Gaia DR4 as
# the default RELEASE. The data-server host itself answered with 503
# Service Unavailable when last checked (2026-12-02, shortly after the TAP
# service came up on the same release day) - still unconfirmed live.
DATALINK_LINKS_URL = "https://gea.esac.esa.int/data-server/datalink/links"
DATALINK_DATA_URL = "https://gea.esac.esa.int/data-server/data"
DATALINK_RELEASE = "Gaia DR4"
# TO CONFIRM: inferred retrieval-type string; not seen in a documented
# example, and the data-server host returned 503 before this could be
# checked against a real `links` response. Not currently used by this
# provider (see datalink.py); kept for reference.
DATALINK_RETRIEVAL_TYPE_EPOCH_PHOTOMETRY = "EPOCH_PHOTOMETRY"

N_POINTS_PROVIDER_NOTE = (
    "Epoch photometry is fetched from the Gaia Archive DataLink service when "
    "a row is loaded, not at catalogue search. Filter identifiers, zero "
    "points and effective wavelengths below are confirmed against a real "
    "DR4 archive product (source_id 2206764401530805248, inspected "
    "2026-12-02; see docs/providers/gaia_dr4/todo.md), but this provider "
    "still does not build its own PhotCal - it passes through the "
    "archive's own, which already carries these same values."
)


@dataclass(frozen=True)
class GaiaDr4BandSpec:
    """One Gaia DR4 epoch-photometry passband.

    ``filter_identifier``, ``zp_flux_jy``, and ``effective_wavelength_m`` are
    confirmed, not guessed: read directly off the ``PHOTCAL`` ``GROUP`` of a
    real downloaded Gaia DR4 ``epoch_photometry`` (FoV-level) product for one
    source (``source_id`` 2206764401530805248, 2026-12-02; see
    ``docs/providers/gaia_dr4/todo.md``). They superseded an earlier
    maintainer assumption that carried the Gaia DR3 (AIP) values over
    unchanged - that assumption turned out close but wrong (the real G
    effective wavelength is 639.5 nm, not the DR3-carried 582 nm).

    This provider still does not use these values to *build* a PhotCal
    itself: the archive's own product already carries one, and
    ``fetch_metadata.enrich_epoch_photometry`` passes it through unchanged.
    They are recorded here for catalogue display (``filter_identifier`` on
    search rows), for sanity-checking a future product against what this
    one source showed, and for the planned SM/AF reshaping (any new FIELD
    this provider creates there needs to reference a filter's zero point
    and wavelength itself).
    """

    band_code: str
    filter_name: str
    filter_identifier: str
    zp_flux_jy: float
    magnitude_system: str
    effective_wavelength_m: float


GAIA_DR4_BANDS: tuple[GaiaDr4BandSpec, ...] = (
    GaiaDr4BandSpec(
        band_code="G",
        filter_name="Gaia G",
        filter_identifier="GAIA/GAIA4.G",
        zp_flux_jy=3328.164,
        magnitude_system="Vega",
        effective_wavelength_m=6.395e-7,
    ),
    GaiaDr4BandSpec(
        band_code="BP",
        filter_name="Gaia BP",
        filter_identifier="GAIA/GAIA4.Gbp",
        zp_flux_jy=3663.729,
        magnitude_system="Vega",
        effective_wavelength_m=5.202e-7,
    ),
    GaiaDr4BandSpec(
        band_code="RP",
        filter_name="Gaia RP",
        filter_identifier="GAIA/GAIA4.Grp",
        zp_flux_jy=2620.688,
        magnitude_system="Vega",
        effective_wavelength_m=7.8565e-7,
    ),
)

_BAND_BY_CODE = {band.band_code: band for band in GAIA_DR4_BANDS}


def band_spec_for_code(band_code: str) -> GaiaDr4BandSpec:
    """Returns the configured band identity for a Gaia passband code.

    Args:
        band_code (str): Gaia band code (``G``, ``BP``, or ``RP``).

    Returns:
        GaiaDr4BandSpec: Band identity (no calibration values yet).

    Raises:
        ValueError: When ``band_code`` is not supported.
    """
    normalised = str(band_code).strip().upper()
    spec = _BAND_BY_CODE.get(normalised)
    if spec is None:
        supported = ", ".join(sorted(_BAND_BY_CODE))
        raise ValueError(f"Unsupported Gaia DR4 band '{band_code}'. Supported: {supported}.")
    return spec


def _select_clause(columns: tuple[str, ...]) -> str:
    """Returns a comma-separated SELECT column list.

    Args:
        columns (tuple[str, ...]): ADQL column names.

    Returns:
        str: SELECT list fragment.
    """
    return ", ".join(columns)


def adql_gaia_source_by_id(source_id: int | str) -> str:
    """Builds ADQL for direct ``gaia_source`` lookup by ``source_id``.

    Joins ``all_source_flags`` to filter on ``has_epoch_photometry`` (the
    DR3 flag lived directly on ``gaia_source``; DR4 moved it, confirmed live
    2026-12-02) and ``vari_classifier_result`` for a variability class, the
    same split the Gaia DR3 (AIP/ARI) providers use.

    Args:
        source_id (int or str): Gaia DR4 source identifier.

    Returns:
        str: Complete ADQL query string.
    """
    sid = int(source_id)
    select_cols = _select_clause(SOURCE_SELECT_COLUMNS)
    return (
        f"SELECT {select_cols} "
        f"FROM {GAIA_SOURCE_TABLE} AS gs "
        f"JOIN {ALL_SOURCE_FLAGS_TABLE} AS f ON gs.source_id = f.source_id "
        f"LEFT JOIN {VARI_CLASSIFIER_RESULT_TABLE} AS vcr ON gs.source_id = vcr.source_id "
        f"WHERE gs.source_id = {sid} AND f.has_epoch_photometry = 'true'"
    )


def adql_gaia_source_cone(
    *,
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float,
    row_limit: int | None = None,
) -> str:
    """Builds ADQL cone search on ``gaia_source``, filtered to epoch photometry.

    See ``adql_gaia_source_by_id`` for the join rationale.

    Args:
        ra_deg (float): Cone centre right ascension in degrees.
        dec_deg (float): Cone centre declination in degrees.
        radius_arcsec (float): Cone radius in arcseconds.
        row_limit (int, optional): Maximum number of source rows (``SELECT TOP``).

    Returns:
        str: Complete ADQL query string.
    """
    radius_deg = float(radius_arcsec) / 3600.0
    ra = float(ra_deg)
    dec = float(dec_deg)
    top = adql_top_limit_clause(row_limit)
    select_cols = _select_clause(SOURCE_SELECT_COLUMNS)
    return (
        f"SELECT {top}{select_cols} "
        f"FROM {GAIA_SOURCE_TABLE} AS gs "
        f"JOIN {ALL_SOURCE_FLAGS_TABLE} AS f ON gs.source_id = f.source_id "
        f"LEFT JOIN {VARI_CLASSIFIER_RESULT_TABLE} AS vcr ON gs.source_id = vcr.source_id "
        f"WHERE f.has_epoch_photometry = 'true' "
        f"AND 1 = CONTAINS(POINT('ICRS', gs.ra, gs.dec), "
        f"CIRCLE('ICRS', {ra}, {dec}, {radius_deg}))"
    )
