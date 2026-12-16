"""Search of the Hipparcos star list by position or HIP number."""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.providers.hipparcos import config
from lc_discovery.tap.client import run_tap_sync_query
from lc_discovery.tap.dialect import TapQueryDialect

_COLUMNS = (
    "hip", "ra", "de", "rahms", "dedms", "pmra", "pmde", "hpmag", "o_hpmag", "m_hpmag",
    "period", "hvartype",
)  # fmt: skip
_HIP_NAME = re.compile(r"\s*HIP\s*0*([1-9]\d{0,5})\s*", re.IGNORECASE)
_HIP_NUMBER = re.compile(r"\s*0*([1-9]\d{0,5})\s*")


@dataclass(frozen=True)
class HipStar:
    """One star of the Hipparcos Catalogue.

    Attributes:
        hip (int): HIP number.
        ra_deg (float): Right ascension at ``config.CATALOGUE_EPOCH``.
        dec_deg (float): Declination at ``config.CATALOGUE_EPOCH``.
        pm_ra (float or None): Proper motion in right ascension, with cos(dec), mas/yr.
        pm_dec (float or None): Proper motion in declination, mas/yr.
        mag (float): Median Hp magnitude.
        n_accepted (int or None): Number of photometrically accepted transits.
        component (str): Field H48, what the photometry refers to; often empty.
        period (float or None): Period of variability, days.
        variability (str): Field H52, type of variability; can be empty.
        text_position (bool): The position is from the text columns, because the star has no
            astrometric solution in the list. Its proper motion is not known.
    """

    hip: int
    ra_deg: float
    dec_deg: float
    pm_ra: float | None
    pm_dec: float | None
    mag: float
    n_accepted: int | None
    component: str
    period: float | None
    variability: str
    text_position: bool


def parse_hip(text: str, *, number_alone: bool = False) -> int | None:
    """Reads a HIP number.

    Args:
        text (str): For example ``HIP 11767``.
        number_alone (bool): Accept the number without ``HIP`` too.

    Returns:
        int or None: HIP number; None when the text is something else.
    """
    match = _HIP_NAME.fullmatch(text) or (_HIP_NUMBER.fullmatch(text) if number_alone else None)
    return int(match.group(1)) if match else None


def check_centre_epoch(value: float | None) -> float | None:
    """Checks the epoch of the search position.

    Args:
        value (float, optional): Julian year.

    Returns:
        float or None: The same epoch; None means that nothing is moved.

    Raises:
        ValueError: It is not a number or out of range.
    """
    if value is None:
        return None
    low, high = config.CENTRE_EPOCH_RANGE
    try:
        epoch = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{config.DISPLAY_NAME}: centre_epoch must be a Julian year.") from exc
    if not low <= epoch <= high:
        raise ValueError(
            f"{config.DISPLAY_NAME}: centre_epoch {value} is not between {low:g} and {high:g}."
        )
    return epoch


def _query(where: str) -> list[HipStar]:
    """Reads the stars with an Hp magnitude that fulfil a condition."""
    # The two stars tried without an Hp magnitude had no light curve (2026-12-16).
    table = run_tap_sync_query(
        config.TAP_URL,
        f"SELECT {', '.join(_COLUMNS)} FROM {config.STAR_TABLE} WHERE hpmag IS NOT NULL AND {where}",
        dialect=TapQueryDialect.ADQL_2_0,
    )
    if tuple(table.colnames) != _COLUMNS:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: unexpected columns {table.colnames}.", url=config.TAP_URL
        )
    return _stars(table)


def _stars(table: Table) -> list[HipStar]:
    """Turns rows of the star list into stars."""

    def number(value) -> float | None:
        # str() first: 2.1077 arrives in single precision, and float() would give 2.10770009.
        return None if np.ma.is_masked(value) or not np.isfinite(value) else float(str(value))

    def text(value) -> str:
        return "" if np.ma.is_masked(value) else str(value).strip()

    stars = []
    for row in table:
        ra, dec = number(row["ra"]), number(row["de"])
        from_text = ra is None or dec is None
        if from_text:
            position = SkyCoord(text(row["rahms"]), text(row["dedms"]), unit=(u.hourangle, u.deg))
            ra, dec = float(position.ra.deg), float(position.dec.deg)
        n_accepted = number(row["o_hpmag"])
        stars.append(
            HipStar(
                hip=int(row["hip"]),
                ra_deg=ra,
                dec_deg=dec,
                pm_ra=number(row["pmra"]),
                pm_dec=number(row["pmde"]),
                mag=number(row["hpmag"]),
                n_accepted=None if n_accepted is None else int(n_accepted),
                component=text(row["m_hpmag"]),
                period=number(row["period"]),
                variability=text(row["hvartype"]),
                text_position=from_text,
            )
        )
    return stars


def position_at(star: HipStar, epoch: float | None) -> SkyCoord:
    """Moves a star along its proper motion.

    Args:
        star (HipStar): Star.
        epoch (float, optional): Julian year; None keeps the catalogue position.

    Returns:
        SkyCoord: Position; the catalogue position when the proper motion is not known.
    """
    position = SkyCoord(star.ra_deg * u.deg, star.dec_deg * u.deg)
    if epoch is None or star.pm_ra is None or star.pm_dec is None:
        return position
    years = epoch - config.CATALOGUE_EPOCH
    return position.directional_offset_by(
        np.arctan2(star.pm_ra, star.pm_dec) * u.rad,
        np.hypot(star.pm_ra, star.pm_dec) * years * u.mas,
    )


def search_position(
    ra_deg: float, dec_deg: float, radius_arcsec: float, centre_epoch: float | None = None
) -> list[tuple[HipStar, float]]:
    """Finds the stars in a cone.

    Args:
        ra_deg (float): Centre right ascension.
        dec_deg (float): Centre declination.
        radius_arcsec (float): Radius.
        centre_epoch (float, optional): Epoch of the centre, Julian year. The stars are moved
            to it. None: the catalogue positions (J1991.25) are used.

    Returns:
        list[tuple[HipStar, float]]: Stars with their distance in arcseconds, nearest first.

    Raises:
        ValueError: ``centre_epoch`` is not valid, or the service failed.
    """
    epoch = check_centre_epoch(centre_epoch)
    margin = (
        0.0
        if epoch is None
        else abs(epoch - config.CATALOGUE_EPOCH) * config.MAX_PROPER_MOTION_ARCSEC_PER_YEAR
    )
    circle = (
        f"CIRCLE('ICRS', {ra_deg % 360.0:.8f}, {dec_deg:.8f}, {(radius_arcsec + margin) / 3600.0:.8f})"
    )
    # 249 stars with a light curve have a position only as text; they are always read.
    stars = _query(f"(1 = CONTAINS(POINT('ICRS', ra, de), {circle}) OR ra IS NULL)")
    centre = SkyCoord(ra_deg * u.deg, dec_deg * u.deg)
    found = [(star, float(centre.separation(position_at(star, epoch)).arcsec)) for star in stars]
    return sorted((item for item in found if item[1] <= radius_arcsec), key=lambda item: item[1])


def search_hip(hip: int) -> list[HipStar]:
    """Finds a star by its HIP number.

    Args:
        hip (int): HIP number.

    Returns:
        list[HipStar]: The star, or nothing.
    """
    return _query(f"hip = {int(hip)}")
