"""Provider-specific metadata enrichment for Gaia DR3 VEB fetched lightcurves."""

from __future__ import annotations

import logging
import xml.etree.ElementTree as ET

from lc_discovery.providers.gaia_dr3_veb import config

logger = logging.getLogger(__name__)

_VOTABLE_NS = "http://www.ivoa.net/xml/VOTable/v1.3"


def _local(tag: str) -> str:
    """Returns an XML tag without its namespace.

    Args:
        tag (str): Element tag.

    Returns:
        str: Local name.
    """
    return tag.rsplit("}", 1)[-1]


def _param(parent: ET.Element, name: str) -> ET.Element | None:
    """Finds a direct child PARAM by name.

    Args:
        parent (xml.etree.ElementTree.Element): Parent element.
        name (str): PARAM ``name``.

    Returns:
        xml.etree.ElementTree.Element or None: Matching PARAM.
    """
    for child in list(parent):
        if _local(child.tag) == "PARAM" and child.get("name") == name:
            return child
    return None


def _ensure_param(parent: ET.Element, name: str, value: str) -> None:
    """Adds a char PARAM to a parent when absent; a PARAM the archive gives is kept.

    Args:
        parent (xml.etree.ElementTree.Element): Parent element.
        name (str): PARAM ``name``.
        value (str): PARAM ``value``.
    """
    found = _param(parent, name)
    if found is None:
        tag = f"{{{_VOTABLE_NS}}}PARAM" if parent.tag.startswith("{") else "PARAM"
        found = ET.Element(tag)
        found.set("name", name)
        found.set("datatype", "char")
        found.set("arraysize", "*")
        found.set("value", value)
        parent.insert(0, found)


_PHOTCAL_ATTRIBUTES = {"ucd": "phot", "utype": "PhotDM:PhotCal"}
_MEASURE_NOTE = (
    "Measure group added by lc_discovery (the archive file has none): the time, the flux "
    "phot (in electrons per second) and its error."
)


def _archive_zero_point(table: ET.Element) -> str:
    """Returns the file's own magnitude zero point, as the archive wrote it.

    Args:
        table (xml.etree.ElementTree.Element): The light-curve TABLE.

    Returns:
        str: The ``zero_point_vegamag`` PARAM value, unchanged.

    Raises:
        ValueError: If the PARAM is missing, empty or not in ``mag``.
    """
    param = _param(table, config.GAIA_DR3_ZP_MAG_PARAM)
    if param is None:
        raise ValueError(f"{config.DISPLAY_NAME}: the file has no {config.GAIA_DR3_ZP_MAG_PARAM} PARAM.")
    value = str(param.get("value") or "").strip()
    unit = str(param.get("unit") or "").strip()
    if not value or unit != config.GAIA_DR3_ZP_MAG_UNIT:
        raise ValueError(
            f"{config.DISPLAY_NAME}: {config.GAIA_DR3_ZP_MAG_PARAM} is value={value!r} unit={unit!r};"
            f" expected a value in {config.GAIA_DR3_ZP_MAG_UNIT}."
        )
    return value


def _tag(parent: ET.Element, local: str) -> str:
    """Returns a child tag in the parent's namespace when the parent has one."""
    return f"{{{_VOTABLE_NS}}}{local}" if parent.tag.startswith("{") else local


def _one(fields: list[ET.Element], what: str) -> ET.Element:
    """Returns the only FIELD of a list.

    Raises:
        ValueError: When there is none or more than one.
    """
    if len(fields) != 1:
        raise ValueError(f"{config.DISPLAY_NAME}: expected one {what} column, found {[f.get('name') for f in fields]}.")
    return fields[0]


def _first_ucd_word(field: ET.Element) -> str:
    """Returns the first word of the UCD of a FIELD."""
    return (field.get("ucd") or "").split(";")[0].strip()


def _annotate(table: ET.Element, parent: ET.Element, group: ET.Element) -> None:
    """Adds the proposal's photcal attributes and a measure group (proposal 3.1, 3.2).

    The value is the FIELD the photcal group references (a flux); the time is the FIELD
    with UCD ``time.epoch``; the error, when there is one, is the FIELD whose UCD starts
    with ``stat.error;phot.flux``. Other columns are not members.

    Raises:
        ValueError: When the group already has another ``ucd`` or ``utype``, the file has a
            measure group, or the members are not as described.
    """
    for key, value in _PHOTCAL_ATTRIBUTES.items():
        if group.get(key) not in (None, value):
            raise ValueError(
                f"{config.DISPLAY_NAME}: the archive photcal group now has {key}="
                f"{group.get(key)!r}; the plugin's annotation must be reviewed."
            )
        group.set(key, value)
    if any(_local(g.tag) == "GROUP" and g.get("name") == "measure" for g in parent.iter()):
        raise ValueError(f"{config.DISPLAY_NAME}: the archive now gives a measure group; review the plugin.")
    fields = [f for f in table if _local(f.tag) == "FIELD"]
    refs = [c.get("ref") for c in group if _local(c.tag) == "FIELDref"]
    value = _one([f for f in fields if f.get("ID") in refs], "photcal value")
    if _first_ucd_word(value) != "phot.flux":
        raise ValueError(f"{config.DISPLAY_NAME}: the photcal value {value.get('name')} is not a flux.")
    time = _one([f for f in fields if _first_ucd_word(f) == "time.epoch"], "time")
    errors = [f for f in fields if (f.get("ucd") or "").startswith("stat.error;phot.flux")]
    error = _one(errors, "error") if errors else None
    members = [(time, "time.epoch"), (value, "phot.flux")]
    if error is not None:
        members.append((error, "stat.error;phot.flux"))
    measure = ET.Element(_tag(parent, "GROUP"), {"ID": "measure", "name": "measure"})
    ET.SubElement(measure, _tag(parent, "DESCRIPTION")).text = _MEASURE_NOTE
    for field, ucd in members:
        if not field.get("ID"):
            raise ValueError(f"{config.DISPLAY_NAME}: column {field.get('name')} has no ID.")
        ET.SubElement(measure, _tag(parent, "FIELDref"), {"ref": field.get("ID"), "ucd": ucd})
    parent.insert(list(parent).index(group) + 1, measure)


def _served_annotated(groups: list[ET.Element], root: ET.Element) -> bool:
    """Tells whether the archive file already carries the proposal's annotation.

    Such a file has a ``zeroPointType`` in a photcal group or a ``measure`` group;
    a file of the earlier service has neither.

    Args:
        groups (list): The photcal GROUP elements of the file.
        root (xml.etree.ElementTree.Element): The VOTABLE element.

    Returns:
        bool: True for a file in the proposal's style.
    """
    if any(_param(group, "zeroPointType") is not None for group in groups):
        return True
    return any(
        _local(g.tag) == "GROUP" and (g.get("name") or "").lower() == "measure" for g in root.iter()
    )


def _check_served_annotation(table: ET.Element, groups: list[ET.Element], root: ET.Element) -> None:
    """Checks what the host relies on in a file the archive already annotates.

    Every photcal group has a Gaia DR3 filter identifier, a ``zeroPointType`` and
    the proposal's ``ucd`` and ``utype``; the file has a measure group; every
    FIELDref of the photcal and measure groups names a FIELD of the table.

    Raises:
        ValueError: When one of these does not hold; the plugin must then be reviewed.
    """
    field_ids = {f.get("ID") for f in table if _local(f.tag) == "FIELD" and f.get("ID")}
    for group in groups:
        filter_param = _param(group, "filterIdentifier")
        filter_id = str(filter_param.get("value") or "").strip() if filter_param is not None else ""
        if filter_id not in config.GAIA_DR3_FILTER_IDENTIFIERS:
            raise ValueError(f"{config.DISPLAY_NAME}: photcal group with filter {filter_id!r}; review the plugin.")
        if _param(group, "zeroPointType") is None:
            raise ValueError(f"{config.DISPLAY_NAME}: a photcal group of {filter_id} has no zeroPointType.")
        for key, value in _PHOTCAL_ATTRIBUTES.items():
            if group.get(key) != value:
                raise ValueError(
                    f"{config.DISPLAY_NAME}: a photcal group of {filter_id} has {key}={group.get(key)!r},"
                    f" expected {value!r}."
                )
    measures = [
        g for g in root.iter() if _local(g.tag) == "GROUP" and (g.get("name") or "").lower() == "measure"
    ]
    if not measures:
        raise ValueError(f"{config.DISPLAY_NAME}: the annotated file has no measure group.")
    for group in [*groups, *measures]:
        for ref in [c.get("ref") for c in group if _local(c.tag) == "FIELDref"]:
            if ref not in field_ids:
                raise ValueError(f"{config.DISPLAY_NAME}: a group names {ref!r}, which is no FIELD of the table.")


EDITS_NOTE = "Changed by lc_discovery: "


def _table_edits(table: ET.Element) -> list[str]:
    """Lists the table edits ``enrich_votable`` is about to make, for the description.

    What the archive gives is kept, so only additions are listed: none when the archive
    already gives the facility, the instrument and the ``ref`` of ``epoch``.

    Args:
        table (xml.etree.ElementTree.Element): The light-curve TABLE, before the edits.

    Returns:
        list[str]: One phrase per edit.
    """
    edits = []
    for name, value in (("facility_name", config.FACILITY_NAME), ("instrument_name", config.INSTRUMENT_NAME)):
        found = _param(table, name)
        if found is None:
            edits.append(f"{name} {value} added")
    epoch = _param(table, "epoch")
    if epoch is not None and not epoch.get("ref"):
        edits.append('epoch gets ref="ts", the TIMESYS of the time column')
    return edits


def enrich_votable(payload: bytes) -> bytes:
    """Applies the documented Gaia DR3 VEB corrections to a VOTable.

    The archive table name, description, and column names are kept. Facility and
    instrument are added as ``Gaia`` when the file has none; the ``epoch`` PARAM gets
    ``ref="ts"`` when it has no ``ref``. Values the archive gives are kept.

    A file the archive already annotates in the proposal's style (a ``zeroPointType``
    or a ``measure`` group) keeps its photcal and measure groups as served; they are
    only checked (``_check_served_annotation``). A file of the earlier service gets the
    corrections of that service: the flux zero point and its unit are replaced for the
    three Gaia filters, 1 e-/s (UCD ``phot.flux``) at the ``referenceMagnitude`` of the
    filter, and with one photcal group, the group gets the proposal's ``ucd`` and
    ``utype`` and a measure group is added.

    Args:
        payload (bytes): Downloaded ``accref`` VOTable.

    Returns:
        bytes: Enriched VOTable.

    Raises:
        ValueError: When the document has no TABLE description, or is not XML.
    """
    try:
        root = ET.fromstring(payload)
    except ET.ParseError as exc:
        raise ValueError(f"{config.DISPLAY_NAME}: downloaded accref is not XML: {exc}") from exc

    tables = [element for element in root.iter() if _local(element.tag) == "TABLE"]
    if not tables:
        raise ValueError(f"{config.DISPLAY_NAME}: retrieved lightcurve has no TABLE.")
    table = tables[0]
    description = ""
    for child in list(table):
        if _local(child.tag) == "DESCRIPTION" and child.text:
            description = child.text.strip()
            break
    if not description:
        raise ValueError(
            f"{config.DISPLAY_NAME}: retrieved lightcurve is missing TABLE description metadata."
        )

    edits = _table_edits(table)
    _ensure_param(table, "facility_name", config.FACILITY_NAME)
    _ensure_param(table, "instrument_name", config.INSTRUMENT_NAME)

    photcal_groups: list[tuple[ET.Element, ET.Element]] = []
    for parent in root.iter():
        for group in parent:
            if _local(group.tag) == "GROUP" and group.get("name") == "photcal":
                photcal_groups.append((parent, group))
    groups = [group for _parent, group in photcal_groups]
    if _served_annotated(groups, root):
        _check_served_annotation(table, groups, root)
        logger.info("%s: the archive file is annotated; its groups are kept as served", config.DISPLAY_NAME)
        photcal_groups = []  # nothing below changes the served groups
        if edits:
            table_description = next(c for c in table if _local(c.tag) == "DESCRIPTION")
            table_description.text = (
                table_description.text.rstrip() + "\n\n" + EDITS_NOTE + "; ".join(edits) + "."
            )
    for _parent, group in photcal_groups:
        filter_param = _param(group, "filterIdentifier")
        if filter_param is None:
            continue
        filter_id = str(filter_param.get("value") or "").strip()
        if filter_id not in config.GAIA_DR3_FILTER_IDENTIFIERS:
            continue
        zp_mag = _archive_zero_point(table)
        flux = _param(group, "zeroPointFlux")
        if flux is None:
            tag = f"{{{_VOTABLE_NS}}}PARAM" if group.tag.startswith("{") else "PARAM"
            flux = ET.SubElement(group, tag)
            flux.set("name", "zeroPointFlux")
            flux.set("datatype", "double")
        flux.set("value", str(config.GAIA_DR3_ZP_FLUX))
        flux.set("unit", config.GAIA_DR3_ZP_FLUX_UNIT)
        flux.set("ucd", "phot.flux")  # a flux in e-/s, not the archive's phot.mag;arith.zp
        mag = _param(group, "zeroPointReferenceMagnitude") or _param(group, "referenceMagnitude")
        if mag is None:
            tag = f"{{{_VOTABLE_NS}}}PARAM" if group.tag.startswith("{") else "PARAM"
            mag = ET.SubElement(group, tag)
            mag.set("datatype", "double")
        mag.set("name", "referenceMagnitude")
        mag.set("ucd", "phot.mag")
        mag.set("value", zp_mag)
        mag.set("unit", config.GAIA_DR3_ZP_MAG_UNIT)
        mag.set("utype", "photDM:PhotCal.zeroPoint.referenceMagnitude.value")
        logger.info(
            "%s replaced zero points filter=%s zp_flux=%s %s zp_mag=%s %s (from %s)",
            config.DISPLAY_NAME,
            filter_id,
            config.GAIA_DR3_ZP_FLUX,
            config.GAIA_DR3_ZP_FLUX_UNIT,
            zp_mag,
            config.GAIA_DR3_ZP_MAG_UNIT,
            config.GAIA_DR3_ZP_MAG_PARAM,
        )

    if len(photcal_groups) == 1:
        parent, group = photcal_groups[0]
        _annotate(table, parent, group)

    epoch = _param(table, "epoch")
    if epoch is not None:
        if not epoch.get("ref"):
            epoch.set("ref", "ts")
        timesys_ids = {e.get("ID") for e in root.iter() if _local(e.tag) == "TIMESYS"}
        if epoch.get("ref") not in timesys_ids:
            raise ValueError(
                f"{config.DISPLAY_NAME}: epoch has ref={epoch.get('ref')!r}, which names no TIMESYS of the file."
            )

    if root.tag.startswith("{"):
        ET.register_namespace("", _VOTABLE_NS)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)
