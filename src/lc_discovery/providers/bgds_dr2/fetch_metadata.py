"""Patches a BGDS DR2 light curve downloaded from its ``accref`` (GAVO DaCHS).

The points, units and TIMESYS are issued as GAVO serves them. What we change
(docs/providers/bgds_dr2.md, 3):

- the TABLE is named by its ``obs_id`` instead of the archive's ``instance_<band>``;
- the ``gdr3_id`` and ``var`` PARAMs, which the files leave empty, are filled
  from the SSA row of the same ``obs_id``, with a note in their DESCRIPTION;
- for the bands in ``config.BAND_CALIBRATION`` the photcal group gets an SVO
  filter identifier, a zero point and a magnitude system, with a description of
  where they come from (our calibration, not GAVO's);
- the photcal group gets ``ucd="phot"`` and ``utype="PhotDM:PhotCal"`` (proposal 3.1),
  and a measure group (proposal 3.2) follows it: time ``obs_time``, value ``phot``,
  error ``mag_error``;
- the TABLE gets a DESCRIPTION (the files have none) that lists these changes and
  what is uncertain; an archive description would be kept before it.
"""

from __future__ import annotations

import logging
import xml.etree.ElementTree as ET

from lc_discovery.providers.bgds_dr2 import config

logger = logging.getLogger(__name__)

_VOTABLE_NS = "http://www.ivoa.net/xml/VOTable/v1.3"
_NAMESPACES = {
    "": _VOTABLE_NS,
    "xsi": "http://www.w3.org/2001/XMLSchema-instance",
    "mivot": "http://www.ivoa.net/xml/mivot",
}
# Measure group (proposal 3.2): archive FIELD ID to role. stamp_url is not a member.
MEASURE_ROLES = {"obs_time": "time.epoch", "phot": "phot.mag", "mag_error": "stat.error;phot.mag"}
MEASURE_NOTE = (
    "Measure group added by lc_discovery (the archive file has none): time obs_time, "
    "value phot, error mag_error."
)
_PHOTCAL_ATTRIBUTES = {"ucd": "phot", "utype": "PhotDM:PhotCal"}
FILLED_NOTE = (
    "Value taken from the BGDS SSA table (bgds2.ssa_time_series) for this obs_id; "
    "the data file left it empty."
)


def table_description(obs_id: str, archive_name: str, calibrated: bool) -> str:
    """Returns the DESCRIPTION we give the light curve's TABLE.

    Args:
        obs_id (str): BGDS observation id.
        archive_name (str): TABLE name in the archive file.
        calibrated (bool): Whether we added the band's calibration.

    Returns:
        str: Description text.
    """
    if calibrated:
        photometry = (
            "Photometry: filter identifier, zero point and magnitude system were added "
            "by lc_discovery, not by GAVO; the photcal group's description says where "
            "they come from. "
        )
    else:
        photometry = (
            "Photometry: the archive gives no zero point and no magnitude system for "
            "this band and lc_discovery adds none, so the magnitudes cannot be converted "
            "to flux; the filter identifier is the archive's own, not an SVO Filter "
            "Profile Service identifier. "
        )
    return (
        f"BGDS DR2 light curve {obs_id}, from the GAVO Data Center "
        "(ivo://org.gavo.dc/bgds/l2/ssa). Changed by lc_discovery: the table name "
        f"(archive: {archive_name}), the gdr3_id and var PARAMs (see their "
        "descriptions), the photcal group, and a measure group (obs_time, phot, mag_error). "
        + photometry
        + "Time: this file declares obs_time as TCB at the barycentre (TIMESYS), but the "
        "SSA table bgds2.ssa_time_series describes the same values (time_min, time_max) "
        "as 'MJD Topocentric UTC'; which of the two is right is not confirmed."
    )


def _add_param(
    group: ET.Element,
    name: str,
    value: str,
    datatype: str,
    utype: str,
    ucd: str,
    unit: str | None = None,
) -> None:
    """Appends a PARAM to a GROUP.

    Args:
        group (xml.etree.ElementTree.Element): photcal GROUP.
        name (str): PARAM name.
        value (str): PARAM value.
        datatype (str): VOTable datatype.
        utype (str): PhotDM utype.
        ucd (str): UCD.
        unit (str, optional): Unit.
    """
    param = ET.SubElement(group, _tag(group, "PARAM"))
    param.set("name", name)
    param.set("datatype", datatype)
    if datatype == "char":
        param.set("arraysize", "*")
    param.set("value", value)
    if unit:
        param.set("unit", unit)
    param.set("utype", utype)
    param.set("ucd", ucd)


def _calibrate_photcal(root: ET.Element) -> bool:
    """Adds our filter identifier, zero point and magnitude system to the photcal group.

    Args:
        root (xml.etree.ElementTree.Element): VOTable root.

    Returns:
        bool: ``True`` when the band is in ``config.BAND_CALIBRATION``.

    Raises:
        ValueError: When there is not exactly one photcal group with a filter
            identifier, or the group already has a zero point or magnitude system.
    """
    groups = [g for g in root.iter() if _local(g.tag) == "GROUP" and g.get("name") == "photcal"]
    if len(groups) != 1:
        raise ValueError(f"{config.DISPLAY_NAME}: expected one photcal group, found {len(groups)}.")
    group = groups[0]
    for key, value in _PHOTCAL_ATTRIBUTES.items():
        if group.get(key) not in (None, value):
            raise ValueError(
                f"{config.DISPLAY_NAME}: the archive photcal group now has {key}="
                f"{group.get(key)!r}; the plugin's annotation must be reviewed."
            )
        group.set(key, value)
    params = [c for c in group if _local(c.tag) == "PARAM"]
    utypes = {(p.get("utype") or "").lower(): p for p in params}
    identifier = utypes.get("photdm:photometryfilter.identifier")
    if identifier is None:
        raise ValueError(f"{config.DISPLAY_NAME}: photcal group has no filter identifier.")
    if any("zeropoint" in u or "magnitudesystem" in u for u in utypes):
        raise ValueError(
            f"{config.DISPLAY_NAME}: the archive now gives a zero point or magnitude system; "
            "the plugin's calibration must be reviewed."
        )
    archive_id = (identifier.get("value") or "").strip()
    calibration = config.BAND_CALIBRATION.get(archive_id)
    if calibration is None:
        logger.info("%s left photcal unchanged filter=%s", config.DISPLAY_NAME, archive_id)
        return False

    identifier.set("value", calibration["filter_identifier"])
    _add_param(group, "zeroPointFlux", repr(calibration["zero_point_flux_jy"]), "double",
               "photDM:PhotCal.zeroPoint.flux.value", "phot.flux.density;arith.zp", unit="Jy")
    _add_param(group, "referenceMagnitude", "0.0", "double",
               "photDM:PhotCal.zeroPoint.referenceMagnitude.value", "phot.mag", unit="mag")
    _add_param(group, "magnitudeSystem", calibration["magnitude_system"], "char",
               "photDM:PhotCal.magnitudeSystem.type", "meta.code")
    description = next((c for c in group if _local(c.tag) == "DESCRIPTION"), None)
    if description is None:
        description = ET.Element(_tag(group, "DESCRIPTION"))
        group.insert(0, description)
    description.text = f"{(description.text or '').strip()} {calibration['description']}".strip()
    logger.info(
        "%s calibrated filter=%s as %s zp=%s Jy %s",
        config.DISPLAY_NAME, archive_id, calibration["filter_identifier"],
        calibration["zero_point_flux_jy"], calibration["magnitude_system"],
    )
    return True


def _add_measure_group(root: ET.Element, table: ET.Element) -> None:
    """Adds the measure group after the photcal group, in the same parent.

    Args:
        root (xml.etree.ElementTree.Element): VOTable root.
        table (xml.etree.ElementTree.Element): TABLE element.

    Raises:
        ValueError: When a FIELD of ``MEASURE_ROLES`` is missing, or the file
            already has a measure group.
    """
    if any(_local(g.tag) == "GROUP" and g.get("name") == "measure" for g in root.iter()):
        raise ValueError(f"{config.DISPLAY_NAME}: the archive now gives a measure group; review the plugin.")
    ids = {f.get("ID") for f in table if _local(f.tag) == "FIELD"}
    missing = [name for name in MEASURE_ROLES if name not in ids]
    if missing:
        raise ValueError(f"{config.DISPLAY_NAME}: retrieved lightcurve has no FIELD {', '.join(missing)}.")
    parent, photcal = next(
        (p, g) for p in root.iter() for g in p
        if _local(g.tag) == "GROUP" and g.get("name") == "photcal"
    )
    group = ET.Element(_tag(parent, "GROUP"), {"ID": "measure_phot", "name": "measure"})
    description = ET.SubElement(group, _tag(parent, "DESCRIPTION"))
    description.text = MEASURE_NOTE
    for ref, ucd in MEASURE_ROLES.items():
        ET.SubElement(group, _tag(parent, "FIELDref"), {"ref": ref, "ucd": ucd})
    parent.insert(list(parent).index(photcal) + 1, group)


def _local(tag: str) -> str:
    """Returns an XML tag without its namespace.

    Args:
        tag (str): Element tag.

    Returns:
        str: Local name.
    """
    return tag.rsplit("}", 1)[-1]


def _tag(parent: ET.Element, local: str) -> str:
    """Returns a child tag in the parent's namespace when the parent has one.

    Args:
        parent (xml.etree.ElementTree.Element): Parent element.
        local (str): Local name.

    Returns:
        str: Tag to pass to ElementTree.
    """
    if parent.tag.startswith("{"):
        return f"{{{_VOTABLE_NS}}}{local}"
    return local


def _fill_param(table: ET.Element, name: str, value: int | None) -> None:
    """Fills an empty PARAM of the TABLE and adds the note to its description.

    A PARAM that already has a value is left as it is.

    Args:
        table (xml.etree.ElementTree.Element): TABLE element.
        name (str): PARAM name.
        value (int, optional): Value from the SSA row; ``None`` writes the
            declared null.

    Raises:
        ValueError: When the TABLE has no such PARAM.
    """
    for param in table:
        if _local(param.tag) != "PARAM" or param.get("name") != name:
            continue
        if (param.get("value") or "").strip():
            logger.info("%s kept %s=%s from the file", config.DISPLAY_NAME, name, param.get("value"))
            return
        param.set("value", config.PARAM_NULL if value is None else str(int(value)))
        description = next((c for c in param if _local(c.tag) == "DESCRIPTION"), None)
        if description is None:
            description = ET.Element(_tag(param, "DESCRIPTION"))
            param.insert(0, description)
        text = (description.text or "").strip()
        description.text = f"{text} {FILLED_NOTE}".strip()
        return
    raise ValueError(f"{config.DISPLAY_NAME}: retrieved lightcurve has no {name} PARAM.")


def enrich_votable(
    payload: bytes,
    *,
    obs_id: str,
    gdr3_id: int | None,
    var: int | None,
) -> bytes:
    """Applies the documented BGDS DR2 changes to a downloaded VOTable.

    Args:
        payload (bytes): VOTable from the SSA ``accref``.
        obs_id (str): ``obs_id`` of the SSA row.
        gdr3_id (int, optional): ``gdr3_id`` of the SSA row.
        var (int, optional): ``var`` of the SSA row.

    Returns:
        bytes: Patched VOTable.

    Raises:
        ValueError: When the document is not XML, has no TABLE, lacks the
            ``gdr3_id`` or ``var`` PARAM, or its photcal group is not as expected.
    """
    try:
        root = ET.fromstring(payload)
    except ET.ParseError as exc:
        raise ValueError(f"{config.DISPLAY_NAME}: downloaded accref is not XML: {exc}") from exc

    table = next((element for element in root.iter() if _local(element.tag) == "TABLE"), None)
    if table is None:
        raise ValueError(f"{config.DISPLAY_NAME}: retrieved lightcurve has no TABLE.")

    if not obs_id:
        raise ValueError(f"{config.DISPLAY_NAME}: obs_id is needed to name the table.")
    _fill_param(table, "gdr3_id", gdr3_id)
    _fill_param(table, "var", var)
    calibrated = _calibrate_photcal(root)
    _add_measure_group(root, table)
    archive_name = table.get("name") or ""
    table.set("name", obs_id)
    description = next((c for c in table if _local(c.tag) == "DESCRIPTION"), None)
    if description is None:
        description = ET.Element(_tag(table, "DESCRIPTION"))
        table.insert(0, description)
    archive_text = (description.text or "").strip()
    description.text = f"{archive_text} {table_description(obs_id, archive_name, calibrated)}".strip()

    for prefix, uri in _NAMESPACES.items():
        ET.register_namespace(prefix, uri)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)
