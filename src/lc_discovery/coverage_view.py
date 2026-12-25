"""Shows the spatial coverage of a mission in Aladin Lite (optional, semi-internal).

The forced photometry services (``atlas``, ``ztf``) are drawn the same way, by their
service id.

``MissionCoverage.spatial`` is an IVOA MOC string (ICRS). This module turns it
into one self-contained HTML page that draws the MOC over a HiPS sky survey with
Aladin Lite (CDS), the viewer the MOC standard was designed for.

Optional: needs ``mocpy`` (extra ``coverage``) to convert the MOC to JSON, and
internet access to view the page (Aladin Lite and the survey tiles are loaded
from the CDS servers). Importing this module does not import ``mocpy``.
Not exported from ``lc_discovery``; the interface may change.

Command line::

    python -m lc_discovery.coverage_view kepler_k2 --out-dir maps
    python -m lc_discovery.coverage_view --all --out-dir maps
"""

from __future__ import annotations

import argparse
import html
import json
import logging
from pathlib import Path

from lc_discovery.coverage import MissionCoverage
from lc_discovery.forced_photometry import list_services
from lc_discovery.registry import list_missions

logger = logging.getLogger(__name__)

ALADIN_LITE_URL = "https://aladin.cds.unistra.fr/AladinLite/api/v3/latest/aladin.js"
DEFAULT_SURVEY = "P/DSS2/color"
FOOTPRINT_COLOUR = "#ffcc00"

_PAGE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{title}</title>
<style>
  html, body {{ margin: 0; height: 100%; background: #000; }}
  #aladin-lite-div {{ width: 100%; height: 100%; }}
  #moc-title {{
    position: absolute; top: 10px; left: 50%; transform: translateX(-50%); z-index: 10;
    padding: 4px 10px; pointer-events: none;
    color: #fff; background: rgba(0, 0, 0, 0.55); font: 14px sans-serif;
  }}
</style>
</head>
<body>
<div id="moc-title">{title}</div>
<div id="aladin-lite-div"></div>
<script src="{aladin_url}" charset="utf-8"></script>
<script>
const mocJson = {moc_json};
A.init.then(() => {{
  const aladin = A.aladin("#aladin-lite-div", {{
    survey: {survey},
    projection: "AIT",
    fov: 360,
    target: "0 +0",
    cooFrame: "equatorial",
    showCooGrid: true,
    showFullscreenControl: false,
  }});
  aladin.addMOC(A.MOCFromJSON(mocJson, {{
    name: {name},
    color: "{colour}",
    fillColor: "{colour}",
    fill: true,
    perimeter: true,
    opacity: 0.5,
    lineWidth: 2,
  }}));
}});
</script>
</body>
</html>
"""


def _script_json(value: object) -> str:
    """Serialises a value as JSON that is safe inside an HTML script element.

    Args:
        value (object): JSON-serialisable value.

    Returns:
        str: JSON text with ``<``, ``>`` and ``&`` escaped.
    """
    text = json.dumps(value)
    return text.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")


def _moc_to_json(spatial: str) -> dict:
    """Converts an ASCII MOC to the JSON form Aladin Lite reads.

    Args:
        spatial (str): IVOA MOC in ASCII serialisation, ICRS.

    Returns:
        dict: Order (as text) to a list of HEALPix cell numbers.

    Raises:
        ImportError: When ``mocpy`` is not installed.
    """
    try:
        from mocpy import MOC
    except ImportError as exc:
        raise ImportError(
            "Showing a coverage map needs mocpy: pip install lc_discovery[coverage]"
        ) from exc
    return MOC.from_string(spatial).serialize(format="json")


def coverage_page_html(spatial: str, *, title: str, survey: str = DEFAULT_SURVEY) -> str:
    """Builds an Aladin Lite page that draws one MOC over a sky survey.

    Args:
        spatial (str): IVOA MOC in ASCII serialisation, ICRS.
        title (str): Page title and MOC layer name.
        survey (str): Aladin Lite HiPS survey identifier for the background.

    Returns:
        str: The HTML document.

    Raises:
        ValueError: When ``spatial`` is empty.
        ImportError: When ``mocpy`` is not installed.
    """
    text = str(spatial).strip()
    if not text:
        raise ValueError("spatial coverage is empty; the helper does not invent a footprint.")
    return _PAGE.format(
        title=html.escape(title),
        aladin_url=ALADIN_LITE_URL,
        moc_json=_script_json(_moc_to_json(text)),
        survey=_script_json(survey),
        name=_script_json(title),
        colour=FOOTPRINT_COLOUR,
    )


def _drawable() -> dict[str, tuple[str, MissionCoverage]]:
    """Returns the missions, then the forced photometry services, by id.

    Returns:
        dict[str, tuple[str, MissionCoverage]]: Display name and coverage of each id.

    Raises:
        ValueError: When a service has the id of a mission.
    """
    items = {item.mission_id: (item.display_name, item.coverage) for item in list_missions()}
    for service in list_services():
        if service.service_id in items:
            raise ValueError(f"Forced photometry service '{service.service_id}' has the id of a mission.")
        items[service.service_id] = (service.display_name, service.coverage)
    return items


def mission_coverage_page_html(mission_id: str, *, survey: str = DEFAULT_SURVEY) -> str:
    """Builds the Aladin Lite page for one registered mission or forced photometry service.

    Args:
        mission_id (str): Registered mission slug or forced photometry service id.
        survey (str): Aladin Lite HiPS survey identifier for the background.

    Returns:
        str: The HTML document.

    Raises:
        ValueError: When the mission is unknown or its spatial coverage is None.
        ImportError: When ``mocpy`` is not installed.
    """
    items = _drawable()
    if mission_id not in items:
        known = ", ".join(sorted(items)) or "(none)"
        raise ValueError(
            f"Unknown mission '{mission_id}'. Registered missions and forced photometry services: {known}."
        )
    display_name, coverage = items[mission_id]
    spatial = coverage.spatial
    if spatial is None:
        raise ValueError(
            f"Mission '{mission_id}' has no spatial coverage declared (coverage.spatial is None)."
        )
    title = f"{display_name} ({mission_id})"
    return coverage_page_html(spatial, title=title, survey=survey)


def write_mission_coverage_page(
    mission_id: str, path: Path, *, survey: str = DEFAULT_SURVEY
) -> Path:
    """Writes the Aladin Lite page for one registered mission or forced photometry service.

    Args:
        mission_id (str): Registered mission slug or forced photometry service id.
        path (Path): Output HTML path.
        survey (str): Aladin Lite HiPS survey identifier for the background.

    Returns:
        Path: The written file.

    Raises:
        ValueError: When the mission is unknown or its spatial coverage is None.
        ImportError: When ``mocpy`` is not installed.
    """
    page = mission_coverage_page_html(mission_id, survey=survey)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(page, encoding="utf-8")
    logger.info("wrote %s", path)
    return path


def _missions_to_draw(requested: list[str], *, all_missions: bool) -> list[str]:
    """Returns the mission ids to draw.

    Args:
        requested (list[str]): Mission slugs from the command line.
        all_missions (bool): When True, every registered mission and every forced
            photometry service is listed.

    Returns:
        list[str]: Ids, in registry order (missions, then services) when ``all_missions`` is True.

    Raises:
        ValueError: When neither a mission nor ``--all`` is given.
    """
    if all_missions:
        return list(_drawable())
    if not requested:
        raise ValueError("Give one or more mission ids, or --all.")
    return requested


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point.

    Args:
        argv (list[str], optional): Arguments without the program name.

    Returns:
        int: 0 on success.

    Raises:
        ValueError: When a requested mission has no spatial coverage.
    """
    parser = argparse.ArgumentParser(
        description="Write Aladin Lite pages showing the spatial coverage (MOC) of missions "
        "and forced photometry services."
    )
    parser.add_argument(
        "mission_id", nargs="*", help="Registered mission slug or forced photometry service id."
    )
    parser.add_argument(
        "--all",
        action="store_true",
        help="Draw every registered mission and forced photometry service that declares a spatial MOC.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("."),
        help="Directory for the HTML files (default: current directory).",
    )
    parser.add_argument(
        "--survey",
        default=DEFAULT_SURVEY,
        help=f"Aladin Lite HiPS background survey (default: {DEFAULT_SURVEY}).",
    )
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(message)s")

    for mission_id in _missions_to_draw(args.mission_id, all_missions=args.all):
        out = args.out_dir / f"{mission_id}.html"
        try:
            write_mission_coverage_page(mission_id, out, survey=args.survey)
        except ValueError as exc:
            if args.all and "no spatial coverage" in str(exc):
                logger.warning("%s", exc)
                continue
            raise
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
