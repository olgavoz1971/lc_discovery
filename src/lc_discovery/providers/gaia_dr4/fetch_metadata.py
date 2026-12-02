"""Validate and (where already adequate) pass through a Gaia DR4 epoch-photometry VOTable.

This is deliberately the incomplete part of the first version of this
provider (see AGENTS.md: "no invented filter identifiers or zero points").
The real DR4 epoch-photometry product's internal layout (one table per
source with all bands, or one table per band; which FIELDs carry which UCD;
whether it already ships a PhotCal GROUP) is not known, because the archive
was not reachable while this was written. Rather than guess that layout,
this module checks the minimum invariants ``docs/mission_lightcurve_providers.md``
section 5.1 requires (a time FIELD with ``TIMESYS``, a photometry FIELD with a
PhotCal GROUP) and fails with a clear message when they are not met, instead
of fabricating them.

Per ``docs/schema.md`` ("Enrich"): keep the original calibration wherever the
archive's own product already meets the VO product; this module does not
invent a zero point the archive did not already publish.
"""

from __future__ import annotations

import io
import logging

from astropy.io.votable import parse as parse_votable

from lc_discovery.providers.gaia_dr4 import config

logger = logging.getLogger(__name__)

_TIME_UCD = "time.epoch"
_PHOTOMETRY_UCDS = ("phot.flux", "phot.mag")


def enrich_epoch_photometry(raw_bytes: bytes, *, band_code: str, source_id: int | str) -> bytes:
    """Checks a downloaded Gaia DR4 epoch-photometry VOTable and returns it unchanged.

    Args:
        raw_bytes (bytes): Product bytes from ``datalink.fetch_product_bytes``.
        band_code (str): Requested passband (``G``, ``BP``, or ``RP``); used
            only for error messages in this first version, since the archive's
            own band layout is not yet confirmed.
        source_id (int or str): Gaia DR4 source identifier, for error messages.

    Returns:
        bytes: The same bytes, once the minimum VO invariants are confirmed
        present. This provider does not yet reshape the document (picking one
        band, renaming columns) because the real layout is unconfirmed.

    Raises:
        ValueError: When the product cannot be parsed as a VOTable, or does
            not already carry a time FIELD with ``TIMESYS``, a photometry
            FIELD, and a PhotCal GROUP for it. This is the calibration gap
            this first version leaves open; see the module docstring.
    """
    try:
        votable = parse_votable(io.BytesIO(raw_bytes), verify="ignore")
        table = votable.get_first_table()
    except Exception as exc:
        raise ValueError(
            f"{config.DISPLAY_NAME}: epoch-photometry product for source_id "
            f"{source_id} band {band_code} could not be parsed as a VOTable: {exc}"
        ) from exc

    fields_by_ucd: dict[str, list] = {}
    for field in table.fields:
        ucd = (field.ucd or "").lower()
        fields_by_ucd.setdefault(ucd, []).append(field)

    has_time_field = any(_TIME_UCD in ucd for ucd in fields_by_ucd)
    if not has_time_field:
        raise ValueError(
            f"{config.DISPLAY_NAME}: epoch-photometry product for source_id "
            f"{source_id} band {band_code} has no FIELD with UCD '{_TIME_UCD}'. "
            "The real DR4 product layout is not yet confirmed; TO CONFIRM with "
            "the maintainer before enrichment can proceed."
        )

    has_timesys = bool(list(votable.iter_timesys()))
    if not has_timesys:
        raise ValueError(
            f"{config.DISPLAY_NAME}: epoch-photometry product for source_id "
            f"{source_id} band {band_code} has no TIMESYS. Cannot issue a "
            "calibrated light curve without a declared time origin."
        )

    has_photometry_field = any(
        any(term in ucd for term in _PHOTOMETRY_UCDS) for ucd in fields_by_ucd
    )
    if not has_photometry_field:
        raise ValueError(
            f"{config.DISPLAY_NAME}: epoch-photometry product for source_id "
            f"{source_id} band {band_code} has no FIELD with UCD "
            f"{_PHOTOMETRY_UCDS!r}. TO CONFIRM the real column layout before "
            "enrichment can proceed."
        )

    has_photcal_group = any(
        "photcal" in (getattr(group, "utype", "") or "").lower()
        or "photcal" in (getattr(group, "name", "") or "").lower()
        for group in getattr(table, "groups", [])
    )
    if not has_photcal_group:
        raise ValueError(
            f"{config.DISPLAY_NAME}: epoch-photometry product for source_id "
            f"{source_id} band {band_code} carries no PhotCal GROUP. This "
            "provider does not invent filter identifiers or zero points "
            "(see AGENTS.md); the maintainer must confirm Gaia DR4's "
            "photometric calibration before this mission can issue a "
            "calibrated light curve."
        )

    logger.info(
        "%s epoch-photometry product for source_id=%s band=%s passed minimum "
        "VO invariants; issued without reshaping (TO CONFIRM band layout).",
        config.DISPLAY_NAME,
        source_id,
        band_code,
    )
    return raw_bytes
