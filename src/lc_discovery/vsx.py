"""Finds variable stars in the AAVSO VSX index, by name or by position.

VSX gives the position and basic variability data of an object (type, period, epoch,
magnitude range). It gives no list of other names: those exist only on the HTML detail page
and are not read here. Use ``resolve_vsx`` when Simbad cannot resolve a name (for example
``TCP J23580961+5502508``) or is unreachable; use ``search_vsx_cone`` when only a position is
known, or to check that a name gave the expected star.

Notes:
    * Endpoints: ``https://vsx.aavso.org/index.php?view=api.object&ident=<name>`` (one
      object) and ``view=api.list&ra=<deg>&dec=<deg>&radius=<deg>`` (objects in a cone; the
      radius is in degrees). Both answer with XML (JSON is unreliable). An unknown name gives
      an empty ``<VSXObject/>``; an empty cone gives an empty ``<VSXObjects>``.
    * The server has bot protection: send one request at a time and do not loop over long
      lists. No contact address is sent.
    * A trailing colon marks an uncertain value: "A colon ( : ) after the variability type
      -or any other field- means the value/classification is uncertain." (AAVSO manual for
      submitting data on VSX, Gonzalez Carballo et al., last modified 2018-11-05, list of
      variability-type conventions, https://vsx.aavso.org/_images/Manual.pdf). VSX sends it
      in the API too (AT2025abao, Nova M31 2025-10a, on 2026-12-14:
      ``<Epoch>2460983:</Epoch>``). The number is kept, with ``epoch_uncertain`` or
      ``period_uncertain`` set, and the text as VSX wrote it.
    * Only the name, OID and coordinates are required. An optional number that cannot be
      read (period, epoch) is ``None``, with its text kept and a warning logged: many stars
      are not periodic, and a field the parser does not understand must not lose the star.
    * The epoch carries no time-system label in these answers. The VSX detail page labels
      it HJD (AA And, OID 55, on 2026-12-12: "Epoch 14 Aug 2002 (HJD 2452500.73)"; the API
      gave ``<Epoch>2452500.73</Epoch>``). The value is passed on unchanged.
"""

from __future__ import annotations

import logging
import xml.etree.ElementTree as ET
from dataclasses import dataclass

import astropy.units as u
import requests
from astropy.coordinates import SkyCoord

logger = logging.getLogger(__name__)

VSX_URL = "https://vsx.aavso.org/index.php"
USER_AGENT = "lc_discovery"
TIMEOUT_SECONDS = 20


class VsxNotResolvedError(ValueError):
    """Raised when VSX does not know the requested name."""


@dataclass(frozen=True)
class VsxObject:
    """One VSX record.

    Attributes:
        name: VSX designation.
        oid: VSX object id.
        auid: AAVSO unique id, if present.
        ra_deg: Right ascension, J2000, degrees.
        dec_deg: Declination, J2000, degrees.
        variability_type: VSX variability type, if present.
        period_days: Period in days, if present.
        epoch_jd: Epoch of maximum or minimum as a Julian Date number, if
            present. VSX documents it as HJD, but old entries may be JD or BJD
            and the API gives no time-system label.
        max_mag: Brightest magnitude text (with band), if present.
        min_mag: Faintest magnitude text (with band), if present.
        spectral_type: Spectral type, if present.
        constellation: Constellation abbreviation, if present.
        detail_url: VSX detail page of the object.
        period_text: The period exactly as VSX wrote it, if present.
        epoch_text: The epoch exactly as VSX wrote it, if present.
        period_uncertain: VSX marked the period uncertain (trailing colon).
        epoch_uncertain: VSX marked the epoch uncertain (trailing colon).
    """

    name: str
    oid: str
    auid: str | None
    ra_deg: float
    dec_deg: float
    variability_type: str | None
    period_days: float | None
    epoch_jd: float | None
    max_mag: str | None
    min_mag: str | None
    spectral_type: str | None
    constellation: str | None
    detail_url: str
    period_text: str | None = None
    epoch_text: str | None = None
    period_uncertain: bool = False
    epoch_uncertain: bool = False


def parse_vsx_xml(identifier: str, xml_text: str) -> VsxObject:
    """Parses the answer of the VSX ``api.object`` view.

    Args:
        identifier: The name that was requested (for the error message).
        xml_text: Response body.

    Returns:
        The parsed record.

    Raises:
        VsxNotResolvedError: If VSX returned an empty record.
        ValueError: If the XML is not a VSX record or has no OID or coordinates.
    """
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as error:
        raise ValueError(f"VSX answer for {identifier!r} is not XML: {error}") from error
    if root.tag != "VSXObject":
        raise ValueError(f"VSX answer for {identifier!r} has unexpected root <{root.tag}>")
    if len(root) == 0:
        raise VsxNotResolvedError(f"{identifier!r} is not resolved in VSX")

    def text(tag: str) -> str | None:
        element = root.find(tag)
        if element is None or element.text is None or not element.text.strip():
            return None
        return element.text.strip()

    def number(tag: str) -> float | None:
        value = text(tag)
        return None if value is None else float(value)

    def optional_number(tag: str) -> tuple[float | None, bool]:
        """Reads an optional number; a trailing colon marks it uncertain (module notes)."""
        value = text(tag)
        if value is None:
            return None, False
        uncertain = value.endswith(":")
        try:
            return float(value.rstrip(":").strip()), uncertain
        except ValueError:
            logger.warning(
                "VSX record for %r: %s %r is not a number; it is left out", identifier, tag, value
            )
            return None, uncertain

    try:
        ra, dec = number("RA2000"), number("Declination2000")
    except ValueError as error:
        raise ValueError(f"VSX record for {identifier!r} has unreadable coordinates: {error}") from error
    oid, name = text("OID"), text("Name")
    if oid is None or ra is None or dec is None or name is None:
        raise ValueError(f"VSX record for {identifier!r} lacks name, OID or coordinates")
    period, period_uncertain = optional_number("Period")
    epoch, epoch_uncertain = optional_number("Epoch")
    return VsxObject(
        name=name,
        oid=oid,
        auid=text("AUID"),
        ra_deg=ra,
        dec_deg=dec,
        variability_type=text("VariabilityType"),
        period_days=period,
        epoch_jd=epoch,
        max_mag=text("MaxMag"),
        min_mag=text("MinMag"),
        spectral_type=text("SpectralType"),
        constellation=text("Constellation"),
        detail_url=f"{VSX_URL}?view=detail.top&oid={oid}",
        period_text=text("Period"),
        epoch_text=text("Epoch"),
        period_uncertain=period_uncertain,
        epoch_uncertain=epoch_uncertain,
    )


def resolve_vsx(identifier: str) -> VsxObject:
    """Asks VSX for one variable star.

    Args:
        identifier: Any designation known to VSX, including transient names such as
            ``TCP J23580961+5502508``.

    Returns:
        The VSX record with the J2000 position.

    Raises:
        VsxNotResolvedError: If VSX does not know the name.
        requests.HTTPError: If the server answers with an error status.
        ValueError: If the answer cannot be read.
    """
    response = requests.get(
        VSX_URL,
        params={"view": "api.object", "ident": identifier},
        headers={"User-Agent": USER_AGENT},
        timeout=TIMEOUT_SECONDS,
    )
    response.raise_for_status()
    logger.debug("VSX answered %d bytes for %r", len(response.content), identifier)
    return parse_vsx_xml(identifier, response.text)


def parse_vsx_list(xml_text: str) -> list[VsxObject]:
    """Parses the answer of the VSX ``api.list`` view.

    Args:
        xml_text: Response body (``<VSXObjects>`` with ``<VSXObject>`` children).

    Returns:
        The records, in the order of the answer (not sorted by distance).

    Raises:
        ValueError: If the text is not a ``<VSXObjects>`` document or a record is incomplete.
    """
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as error:
        raise ValueError(f"VSX list answer is not XML: {error}") from error
    if root.tag != "VSXObjects":
        raise ValueError(f"VSX list answer has unexpected root <{root.tag}>")
    return [
        parse_vsx_xml("cone search", ET.tostring(child, encoding="unicode"))
        for child in root
        if child.tag == "VSXObject"
    ]


@dataclass(frozen=True)
class VsxConeMatch:
    """One VSX object found by ``search_vsx_cone``.

    Attributes:
        star: The VSX record.
        separation_arcsec: Distance of its VSX J2000 position from the cone centre, arcsec.
    """

    star: VsxObject
    separation_arcsec: float


def vsx_separation_arcsec(ra_deg: float, dec_deg: float, star: VsxObject) -> float:
    """Distance of a VSX object from a position.

    Both positions are taken as ICRS; VSX gives J2000 positions (``RA2000``,
    ``Declination2000``). Proper motion is not applied.

    Args:
        ra_deg: Right ascension, degrees.
        dec_deg: Declination, degrees.
        star: VSX record.

    Returns:
        Angular separation in arcseconds.
    """
    centre = SkyCoord(float(ra_deg) * u.deg, float(dec_deg) * u.deg)
    other = SkyCoord(star.ra_deg * u.deg, star.dec_deg * u.deg)
    return float(centre.separation(other).arcsec)


def matches_in_cone(
    stars: list[VsxObject], ra_deg: float, dec_deg: float, radius_arcsec: float
) -> list[VsxConeMatch]:
    """Keeps the VSX objects inside a cone, nearest first.

    ``api.list`` may list objects a little outside the radius it was given, and does not
    sort them; this does both.

    Args:
        stars: Records, for example from ``parse_vsx_list``.
        ra_deg: Cone centre right ascension, degrees.
        dec_deg: Cone centre declination, degrees.
        radius_arcsec: Cone radius, arcseconds.

    Returns:
        The records within ``radius_arcsec``, nearest first.
    """
    found = [
        VsxConeMatch(star=star, separation_arcsec=vsx_separation_arcsec(ra_deg, dec_deg, star))
        for star in stars
    ]
    inside = [match for match in found if match.separation_arcsec <= radius_arcsec]
    return sorted(inside, key=lambda match: match.separation_arcsec)


def search_vsx_cone(ra_deg: float, dec_deg: float, radius_arcsec: float) -> list[VsxConeMatch]:
    """Asks VSX for the variable stars in a cone.

    One ``api.list`` request. Ask for a small cone (arcseconds to a few arcminutes): the
    server has bot protection.

    Args:
        ra_deg: Cone centre right ascension (ICRS / J2000), degrees.
        dec_deg: Cone centre declination, degrees.
        radius_arcsec: Cone radius, arcseconds; must be positive.

    Returns:
        The VSX objects within the radius, nearest first (possibly empty).

    Raises:
        ValueError: If the radius is not positive, or the answer cannot be read (for
            example an HTML page instead of XML).
        requests.HTTPError: If the server answers with an error status.
        requests.RequestException: If the server does not answer.
    """
    radius = float(radius_arcsec)
    if not radius > 0:
        raise ValueError(f"VSX cone radius must be positive, got {radius_arcsec!r} arcsec")
    response = requests.get(
        VSX_URL,
        params={
            "view": "api.list",
            "ra": repr(float(ra_deg)),
            "dec": repr(float(dec_deg)),
            "radius": repr(radius / 3600.0),
        },
        headers={"User-Agent": USER_AGENT},
        timeout=TIMEOUT_SECONDS,
    )
    response.raise_for_status()
    content_type = (response.headers.get("Content-Type") or "").lower()
    if not content_type.startswith("text/xml"):
        raise ValueError(
            f"VSX cone answer is not XML (Content-Type {content_type or 'missing'})"
        )
    logger.debug("VSX answered %d bytes for a cone at (%s, %s)", len(response.content), ra_deg, dec_deg)
    return matches_in_cone(parse_vsx_list(response.text), ra_deg, dec_deg, radius)
