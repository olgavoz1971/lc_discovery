"""Download and reading of one light curve of the Hipparcos Epoch Photometry Annex.

ESA's page has a header with the fields HH1 to HH14 and one line for each transit with the
fields HT1 to HT4 (Volume 1, Section 2.5). The header says how many transits there are and how
many of them are accepted, so the reading can be checked. Values are not changed.
"""

from __future__ import annotations

import html
import logging
import re
from dataclasses import dataclass

import numpy as np
import requests
from astropy.table import Table

from lc_discovery.errors import (
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.providers.hipparcos import config

logger = logging.getLogger(__name__)

# The values have no fixed place, and a value can be empty, so each one ends at its description.
_HEADER_FIELDS = {
    "HH1": "HIP number",
    "HH2": "Component flag",
    "HH3": "V-I (mag)",
    "HH4": "Total transits, Ntot",
    "HH5": "Accepted transits, Nacc",
    "HH6": "Median magnitude, Hp (mag)",
    "HH10": "Variability period, P (day)",
    "HH11": "Reference epoch (day)",
    "HH12": "Variability type",
}
_TRANSIT = re.compile(r"\s*(\d+\.\d+)\s*\|\s*(-?\d+\.\d+)\s*\|\s*(\d+\.\d+)\s*\|\s*(\d+)\s*")


@dataclass(frozen=True)
class HipHeader:
    """Header of a light curve.

    Attributes:
        hip (int): HIP number.
        component (str): What the photometry refers to (Field HH2); often empty.
        v_i (float or None): V-I colour index used for the reduction.
        n_total (int): Number of transits.
        n_accepted (int): Number of photometrically accepted transits.
        mag (float or None): Median Hp of the accepted transits.
        period (float or None): Period of variability, days.
        epoch (float or None): Reference epoch, BJD(TT) - 2 440 000.0.
        variability (str): Type of variability (Field HH12); can be empty.
    """

    hip: int
    component: str
    v_i: float | None
    n_total: int
    n_accepted: int
    mag: float | None
    period: float | None
    epoch: float | None
    variability: str


@dataclass(frozen=True)
class HipLightcurve:
    """One light curve.

    Attributes:
        header (HipHeader): Header.
        table (astropy.table.Table): All transits: ``time`` (HT1, BJD(TT) - 2 440 000.0),
            ``mag`` (HT2), ``mag_err`` (HT3), ``flag`` (HT4) and ``is_accepted`` (1 or 0).
        rejected_bits (tuple[int, ...]): Flag bits that make ``is_accepted`` 0.
        count_agrees (bool): Whether ``is_accepted`` gives the number of accepted transits of
            the header.
    """

    header: HipHeader
    table: Table
    rejected_bits: tuple[int, ...]
    count_agrees: bool


def _read_header(text: str) -> HipHeader:
    """Reads the header fields.

    Raises:
        ValueError: A field is missing or cannot be read.
    """
    values = {}
    for name, description in _HEADER_FIELDS.items():
        pattern = rf"^{name}\s*:[ \t]*(.*?)[ \t]*" + r"\s+".join(map(re.escape, description.split()))
        match = re.search(pattern + r"\s*$", text, re.MULTILINE)
        if match is None:
            raise ValueError(f"no field {name}")
        values[name] = match.group(1)

    def number(name: str) -> float | None:
        return float(values[name]) if values[name] else None

    return HipHeader(
        hip=int(values["HH1"]),
        component=values["HH2"],
        v_i=number("HH3"),
        n_total=int(values["HH4"]),
        n_accepted=int(values["HH5"]),
        mag=number("HH6"),
        period=number("HH10"),
        epoch=number("HH11"),
        variability=values["HH12"],
    )


def _accepted(flag: np.ndarray, n_accepted: int) -> tuple[np.ndarray, tuple[int, ...], bool]:
    """Finds the photometrically accepted transits.

    The page does not mark them, it only gives their number. The general rule is used, and the
    rule for double stars (bit 4 is accepted) only when the number agrees with it alone.

    Args:
        flag (np.ndarray): Field HT4.
        n_accepted (int): Field HH5.

    Returns:
        tuple[np.ndarray, tuple[int, ...], bool]: 1 or 0 for each transit, the bits that
        reject a transit, and whether the number agrees.
    """
    general = config.REJECTED_FLAG_BITS
    double = tuple(bit for bit in general if bit != config.DOUBLE_STAR_FLAG_BIT)
    for bits in (general, double):
        accepted = (flag & sum(1 << bit for bit in bits)) == 0
        if np.count_nonzero(accepted) == n_accepted:
            return accepted.astype(np.int16), bits, True
    accepted = (flag & sum(1 << bit for bit in general)) == 0
    return accepted.astype(np.int16), general, False


def read_page(page: str, *, hip: int, url: str) -> HipLightcurve:
    """Reads the page of one star.

    Args:
        page (str): HTML of the page.
        hip (int): HIP number that was asked for.
        url (str): Address of the page, for error messages.

    Returns:
        HipLightcurve: All transits in the order of the archive.

    Raises:
        ValueError: The archive has no light curve of this star.
        ProviderResponseFormatError: The page has an unexpected form or is not complete.
    """
    text = html.unescape(re.sub(r"<[^>]*>", "", page))
    if re.search(rf"^\s*{hip} not found\s*$", text, re.MULTILINE):
        raise ValueError(f"{config.DISPLAY_NAME}: the archive has no light curve of HIP {hip}.")
    try:
        header = _read_header(text)
        if header.hip != hip:
            raise ValueError(f"the page is about HIP {header.hip}")
        _, title, lines = text.partition("HT1")
        if not title:
            raise ValueError("no table of transits")
        rows = []
        for line in lines.splitlines()[1:]:
            if line.strip():
                match = _TRANSIT.fullmatch(line)
                if match is None:
                    raise ValueError(f"cannot read the line {line!r}")
                rows.append(match.groups())
        if not rows or len(rows) != header.n_total:
            raise ValueError(f"{len(rows)} transits, the header says {header.n_total}")
    except ValueError as exc:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the page of HIP {hip} has an unexpected form ({exc}).",
            url=url,
            cause=exc,
        ) from exc
    time, mag, mag_err, flag = zip(*rows, strict=True)
    flags = np.array(flag, dtype=np.int16)
    accepted, bits, agrees = _accepted(flags, header.n_accepted)
    if not agrees:
        logger.warning(
            "%s HIP %s: %s accepted transits by the flags, the header says %s.",
            config.DISPLAY_NAME, hip, int(accepted.sum()), header.n_accepted,
        )  # fmt: skip
    table = Table({
        "time": np.array(time, dtype=float),
        "mag": np.array(mag, dtype=float),
        "mag_err": np.array(mag_err, dtype=float),
        "flag": flags,
        "is_accepted": accepted,
    })
    return HipLightcurve(header, table, bits, agrees)


def fetch_lightcurve(hip: int) -> HipLightcurve:
    """Downloads the light curve of one star.

    Args:
        hip (int): HIP number.

    Returns:
        HipLightcurve: Header and transits.

    Raises:
        ValueError: The archive has no light curve of this star.
        ProviderUnavailableError: No answer, a timeout, HTTP 429 or 5xx.
        ProviderQueryRejectedError: Any other error status.
        ProviderResponseFormatError: The page has an unexpected form.
    """
    url = config.LIGHTCURVE_URL
    try:
        response = requests.get(
            url, params={"hipepId": int(hip)}, timeout=config.LIGHTCURVE_TIMEOUT_SECONDS
        )
    except requests.RequestException as exc:
        raise ProviderUnavailableError(
            f"{config.DISPLAY_NAME}: the archive did not answer: {exc}", url=url, cause=exc
        ) from exc
    status = response.status_code
    if status >= 400:
        temporary = status == 429 or status >= 500
        raise (ProviderUnavailableError if temporary else ProviderQueryRejectedError)(
            f"{config.DISPLAY_NAME}: the archive answered HTTP {status}.", url=response.url
        )
    logger.info("%s HIP %s bytes=%s", config.DISPLAY_NAME, hip, len(response.content))
    return read_page(response.text, hip=int(hip), url=response.url)
