"""Patches a BGDS DR2 light curve downloaded from its ``accref`` (GAVO DaCHS).

The points, units, TIMESYS and photcal group are issued as GAVO serves them.
What we change (docs/providers/bgds_dr2.md, 3):

- the ``gdr3_id`` and ``var`` PARAMs, which the files leave empty, are filled
  from the SSA row of the same ``obs_id``, with a note in their DESCRIPTION;
- the TABLE gets a DESCRIPTION (the files have none) that says what is known
  to be missing or uncertain; an archive description would be kept before it.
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
FILLED_NOTE = (
    "Value taken from the BGDS SSA table (bgds2.ssa_time_series) for this obs_id; "
    "the data file left it empty."
)


def table_description(obs_id: str) -> str:
    """Returns the DESCRIPTION we give the light curve's TABLE.

    Args:
        obs_id (str): BGDS observation id.

    Returns:
        str: Description text.
    """
    return (
        f"BGDS DR2 light curve {obs_id}, from the GAVO Data Center "
        "(ivo://org.gavo.dc/bgds/l2/ssa), issued unchanged except for the gdr3_id and "
        "var PARAMs (see their descriptions). "
        "Time: this file declares obs_time as TCB at the barycentre (TIMESYS), but the "
        "SSA table bgds2.ssa_time_series describes the same values (time_min, time_max) "
        "as 'MJD Topocentric UTC'; which of the two is right is not confirmed. "
        "Magnitudes: the archive gives no zero point and no magnitude system, so they "
        "cannot be converted to flux. The filter identifier is the archive's own "
        "(for example SDSS/r), not an SVO Filter Profile Service identifier."
    )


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
        ValueError: When the document is not XML, has no TABLE, or lacks the
            ``gdr3_id`` or ``var`` PARAM.
    """
    try:
        root = ET.fromstring(payload)
    except ET.ParseError as exc:
        raise ValueError(f"{config.DISPLAY_NAME}: downloaded accref is not XML: {exc}") from exc

    table = next((element for element in root.iter() if _local(element.tag) == "TABLE"), None)
    if table is None:
        raise ValueError(f"{config.DISPLAY_NAME}: retrieved lightcurve has no TABLE.")

    _fill_param(table, "gdr3_id", gdr3_id)
    _fill_param(table, "var", var)
    description = next((c for c in table if _local(c.tag) == "DESCRIPTION"), None)
    if description is None:
        description = ET.Element(_tag(table, "DESCRIPTION"))
        table.insert(0, description)
    archive_text = (description.text or "").strip()
    description.text = f"{archive_text} {table_description(obs_id)}".strip()

    for prefix, uri in _NAMESPACES.items():
        ET.register_namespace(prefix, uri)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)
