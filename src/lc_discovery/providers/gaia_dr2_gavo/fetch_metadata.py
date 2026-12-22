"""Patches a Gaia DR2 light curve downloaded from its ``accref`` (GAVO DaCHS).

The points, units and TIMESYS are issued as GAVO serves them. What we change
(docs/providers/gaia_dr2_gavo.md, 3):

- the TABLE is named ``Gaia DR2 <source_id> <band>`` instead of ``instance_<band>``;
- both photcal groups get ``ucd="phot"`` and ``utype="PhotDM:PhotCal"`` (proposal 3.1);
- the photcal group of ``flux`` is recalibrated: GAVO gives it the zero point in Jy of the
  magnitude, but the flux is in electrons per second. It gets ``zeroPointFlux`` = 1 in the
  unit of the column, ``referenceMagnitude`` = the zero point with which GAVO calculated
  ``phot``, and ``zeroPointType`` Pogson (proposal 3.3 and 5.1);
- a measure group (proposal 3.2): time ``obs_time``, ``phot`` and ``flux`` as one value,
  ``flux_error``;
- the TABLE DESCRIPTION gets a text that lists these changes, after GAVO's.

The MIVOT block of GAVO is kept unchanged.
"""

from __future__ import annotations

import logging
import xml.etree.ElementTree as ET

from lc_discovery.providers.gaia_dr2_gavo import config

logger = logging.getLogger(__name__)

_VOTABLE_NS = "http://www.ivoa.net/xml/VOTable/v1.3"
_NAMESPACES = {
    "": _VOTABLE_NS,
    "xsi": "http://www.w3.org/2001/XMLSchema-instance",
    "mivot": "http://www.ivoa.net/xml/mivot",
}
_PHOTCAL_ATTRIBUTES = {"ucd": "phot", "utype": "PhotDM:PhotCal"}
_UT_IDENTIFIER = "photdm:photometryfilter.identifier"
_UT_ZP_FLUX = "photdm:photcal.zeropoint.flux.value"
_UT_REFERENCE = "photdm:photcal.zeropoint.referencemagnitude.value"
_UT_ZP_TYPE = "photdm:photcal.zeropoint.type"
# Measure group (proposal 3.2): archive FIELD ID to role.
MEASURE_ROLES = {
    "obs_time": "time.epoch",
    "phot": "phot.mag",
    "flux": "phot.flux",
    "flux_error": "stat.error;phot.flux",
}
MEASURE_NOTE = (
    "Measure group added by lc_discovery (the archive file has none): phot and flux are one "
    "value, phot being calculated by GAVO from flux; flux_error is the error of flux. phot has "
    "no error in the file."
)


def _local(tag: str) -> str:
    """Returns an XML tag without its namespace."""
    return tag.rsplit("}", 1)[-1]


def _tag(parent: ET.Element, local: str) -> str:
    """Returns a child tag in the parent's namespace when the parent has one."""
    return f"{{{_VOTABLE_NS}}}{local}" if parent.tag.startswith("{") else local


def _description(element: ET.Element) -> ET.Element:
    """Returns the DESCRIPTION child, created as the first child when missing."""
    description = next((c for c in element if _local(c.tag) == "DESCRIPTION"), None)
    if description is None:
        description = ET.Element(_tag(element, "DESCRIPTION"))
        element.insert(0, description)
    return description


def _params_by_utype(group: ET.Element) -> dict[str, ET.Element]:
    """Returns the PARAMs of a group by lower-case utype."""
    return {(p.get("utype") or "").lower(): p for p in group if _local(p.tag) == "PARAM"}


def _add_param(group: ET.Element, **attributes: str) -> None:
    """Appends a PARAM with these attributes to a GROUP."""
    ET.SubElement(group, _tag(group, "PARAM"), attributes)


def _photcal_groups(root: ET.Element) -> dict[str, tuple[ET.Element, ET.Element]]:
    """Finds the photcal groups and their parent, by the FIELD they reference.

    Raises:
        ValueError: When there are not exactly two, one for ``phot`` and one for ``flux``.
    """
    found: dict[str, tuple[ET.Element, ET.Element]] = {}
    for parent in root.iter():
        for group in parent:
            if _local(group.tag) != "GROUP" or (group.get("name") or "").lower() != "photcal":
                continue
            refs = [c.get("ref") for c in group if _local(c.tag) == "FIELDref"]
            if len(refs) != 1 or refs[0] in found:
                raise ValueError(f"{config.DISPLAY_NAME}: unexpected photcal group {refs}; review the plugin.")
            found[refs[0]] = (parent, group)
    if set(found) != {"phot", "flux"}:
        raise ValueError(
            f"{config.DISPLAY_NAME}: expected photcal groups of phot and flux, found {sorted(found)}."
        )
    return found


def _mark_photcal(group: ET.Element) -> None:
    """Adds the proposal's ``ucd`` and ``utype`` to an archive photcal group.

    Raises:
        ValueError: When the group already has another ``ucd`` or ``utype``.
    """
    for key, value in _PHOTCAL_ATTRIBUTES.items():
        if group.get(key) not in (None, value):
            raise ValueError(
                f"{config.DISPLAY_NAME}: the archive photcal group now has {key}="
                f"{group.get(key)!r}; the plugin's annotation must be reviewed."
            )
        group.set(key, value)


def _recalibrate_flux(group: ET.Element, unit: str) -> str:
    """Turns GAVO's photcal group of ``flux`` into a calibration in the unit of the flux.

    Args:
        group (xml.etree.ElementTree.Element): The photcal group of ``flux``.
        unit (str): Unit of the ``flux`` FIELD, as served.

    Returns:
        str: The filter identifier of the group.

    Raises:
        ValueError: When the group is not as expected (no identifier, an unknown band, a
            reference magnitude or zero-point type already there, no zero-point flux).
    """
    params = _params_by_utype(group)
    identifier = (params.get(_UT_IDENTIFIER, ET.Element("x")).get("value") or "").strip()
    if identifier not in config.REFERENCE_MAGNITUDE:
        raise ValueError(f"{config.DISPLAY_NAME}: unknown filter identifier {identifier!r}.")
    if _UT_REFERENCE in params or _UT_ZP_TYPE in params:
        raise ValueError(
            f"{config.DISPLAY_NAME}: the archive now gives a reference magnitude or zero-point "
            "type for flux; the plugin's calibration must be reviewed."
        )
    zero_point = params.get(_UT_ZP_FLUX)
    if zero_point is None:
        raise ValueError(f"{config.DISPLAY_NAME}: the photcal group of flux has no zero-point flux.")
    archive_text = f"{zero_point.get('value')} {zero_point.get('unit') or ''}".strip()
    reference, esa = config.REFERENCE_MAGNITUDE[identifier]
    zero_point.set("value", "1")
    zero_point.set("unit", unit)
    zero_point.set("ucd", "phot.flux")
    _add_param(group, name="referenceMagnitude", datatype="double", value=reference, unit="mag",
               utype="photDM:PhotCal.zeroPoint.referenceMagnitude.value", ucd="phot.mag")
    _add_param(group, name="zeroPointType", datatype="char", arraysize="*", value="Pogson",
               utype="photDM:PhotCal.zeroPoint.type", ucd="meta.code")
    text = _description(group)
    text.text = (
        f"{(text.text or '').strip()} Calibration of flux, changed by lc_discovery, not by GAVO. "
        f"GAVO gave this group the zero point of the magnitude ({archive_text}), but flux is in "
        f"electrons per second (unit {unit}), so that zero point cannot be applied to it. Here "
        f"zeroPointFlux is 1 {unit} and referenceMagnitude is {reference} mag: in the file, "
        f"phot = {reference} - 2.5 log10(flux), so this is the zero point GAVO used. ESA gives "
        f"{esa} (Vega; GaiaDR2_ZeroPoints.dat, {config.ESA_ZERO_POINTS_PAGE}). The MIVOT block "
        "of the file still has GAVO's values."
    ).strip()
    return identifier


def _add_measure_group(root: ET.Element, table: ET.Element, after: tuple[ET.Element, ET.Element]) -> None:
    """Adds the measure group after the given photcal group, in the same parent.

    Raises:
        ValueError: When a FIELD of ``MEASURE_ROLES`` is missing, or the file already has a
            measure group.
    """
    if any(_local(g.tag) == "GROUP" and g.get("name") == "measure" for g in root.iter()):
        raise ValueError(f"{config.DISPLAY_NAME}: the archive now gives a measure group; review the plugin.")
    ids = {f.get("ID") for f in table if _local(f.tag) == "FIELD"}
    missing = [name for name in MEASURE_ROLES if name not in ids]
    if missing:
        raise ValueError(f"{config.DISPLAY_NAME}: retrieved lightcurve has no FIELD {', '.join(missing)}.")
    parent, photcal = after
    group = ET.Element(_tag(parent, "GROUP"), {"ID": "measure_flux", "name": "measure"})
    ET.SubElement(group, _tag(parent, "DESCRIPTION")).text = MEASURE_NOTE
    for ref, ucd in MEASURE_ROLES.items():
        ET.SubElement(group, _tag(parent, "FIELDref"), {"ref": ref, "ucd": ucd})
    parent.insert(list(parent).index(photcal) + 1, group)


def table_description(name: str, archive_name: str, reference: str) -> str:
    """Returns the text we add to the TABLE DESCRIPTION."""
    return (
        f"Gaia DR2 light curve {name}, from the GAVO Data Center (ivo://org.gavo.dc/gaia/q2/ssa). "
        f"Changed by lc_discovery: the table name (archive: {archive_name}); ucd and utype of "
        "both photcal groups; the calibration of flux, which GAVO gave the zero point in Jy of "
        f"the magnitude although flux is in electrons per second (now 1 e-/s at {reference} mag, "
        "see the description of its photcal group); a measure group (obs_time, phot, flux, "
        "flux_error). The MIVOT block is GAVO's, unchanged, so its PhotCal of flux still has "
        "the zero point in Jy."
    )


def enrich_votable(payload: bytes, *, source_id: int | str) -> bytes:
    """Applies the documented Gaia DR2 changes to a downloaded VOTable.

    Args:
        payload (bytes): VOTable from the SSA ``accref``.
        source_id (int or str): Gaia DR2 source_id of the SSA row.

    Returns:
        bytes: Patched VOTable.

    Raises:
        ValueError: When the document is not XML, has no TABLE, its source_id PARAM differs
            from the row's, or its groups are not as expected.
    """
    try:
        root = ET.fromstring(payload)
    except ET.ParseError as exc:
        raise ValueError(f"{config.DISPLAY_NAME}: downloaded accref is not XML: {exc}") from exc
    table = next((e for e in root.iter() if _local(e.tag) == "TABLE"), None)
    if table is None:
        raise ValueError(f"{config.DISPLAY_NAME}: retrieved lightcurve has no TABLE.")
    file_id = next(
        (p.get("value") for p in table if _local(p.tag) == "PARAM" and p.get("name") == "source_id"), None
    )
    if str(file_id or "").strip() != str(source_id):
        raise ValueError(f"{config.DISPLAY_NAME}: the file is of source_id {file_id}, not {source_id}.")
    flux_field = next((f for f in table if _local(f.tag) == "FIELD" and f.get("ID") == "flux"), None)
    if flux_field is None or not flux_field.get("unit"):
        raise ValueError(f"{config.DISPLAY_NAME}: retrieved lightcurve has no flux FIELD with a unit.")

    groups = _photcal_groups(root)
    for _parent, group in groups.values():
        _mark_photcal(group)
    identifier = _recalibrate_flux(groups["flux"][1], flux_field.get("unit"))
    _add_measure_group(root, table, groups["flux"])

    band = identifier.rsplit(".", 1)[-1]
    name = f"{config.format_dr2_name(source_id)} {band}"
    archive_name = table.get("name") or ""
    table.set("name", name)
    description = _description(table)
    reference = config.REFERENCE_MAGNITUDE[identifier][0]
    description.text = (
        f"{(description.text or '').strip()} {table_description(name, archive_name, reference)}"
    ).strip()
    logger.info("%s patched %s (archive table %s)", config.DISPLAY_NAME, name, archive_name)

    for prefix, uri in _NAMESPACES.items():
        ET.register_namespace(prefix, uri)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)
