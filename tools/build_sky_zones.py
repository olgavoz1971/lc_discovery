"""Developer tool: builds the survey sky zones used for spatial coverage (MOC strings).

Not part of the public API and not imported by the package. It writes
``src/lc_discovery/shared/sky_zones.py``, which keeps the zones as IVOA MOC ASCII strings so
that the package itself does not need MOCpy. Used by the ZTF and Pan-STARRS1 providers
(declination above -30 deg), by SuperWASP (two bands), by ASAS-3, MMT-9 and NGTS (fields). Run from the package
root::

    python tools/build_sky_zones.py

Needs ``mocpy`` (not a dependency of the package). Each zone is built with
``MOC.from_zone`` at order 6 (about 1 degree), so a zone reaches a little beyond its nominal
edge. That is the safe direction for a rule that skips a mission only when the target is
explicitly outside the coverage.

Reference: https://www.ivoa.net/documents/MOC/index.html
"""

from __future__ import annotations

import argparse
import logging
import textwrap
from dataclasses import dataclass
from pathlib import Path

from astropy import units as u
from astropy.coordinates import SkyCoord
from mocpy import MOC

logger = logging.getLogger(__name__)

OUTPUT_PATH = (
    Path(__file__).resolve().parents[1] / "src" / "lc_discovery" / "shared" / "sky_zones.py"
)
MOC_ORDER = 6


@dataclass(frozen=True)
class DeclinationZone:
    """One or more bands of the sky between two declinations, all right ascensions.

    Attributes:
        constant: Name of the constant in ``sky_zones.py``.
        bands: Lower and upper declination limit of each band in degrees.
        used_by: Short text naming the surveys, for the comment in the module.
    """

    constant: str
    bands: tuple[tuple[float, float], ...]
    used_by: str


ZONES = (
    DeclinationZone("DEC_ABOVE_MINUS_30_MOC", ((-30.0, 90.0),), "ZTF DR24 and Pan-STARRS1 DR2"),
    # Butters et al. 2010 (arXiv:1009.5306), section 3: north "north of +20 deg and south of
    # +66 deg"; south "south of -20 deg almost to the pole" (Table 1: to -89.07), here to the pole.
    DeclinationZone("SUPERWASP_DR1_MOC", ((-90.0, -20.0), (20.0, 66.0)), "SuperWASP DR1"),
    # https://www.astrouw.edu.pl/asas/fields.html: 512 fields, centres from -88 to +24 deg.
    DeclinationZone("ASAS3_MOC", ((-90.0, 28.0),), "ASAS-3"),
    # Read from the picture http://survey.favor2.info/favor2/static/survey_coverage.jpg
    # (2026-12-16): the uneven edge is mostly between -30 and -39, one patch reaches about -44.
    DeclinationZone("MMT9_MOC", ((-45.0, 90.0),), "MMT-9"),
)


@dataclass(frozen=True)
class FieldZone:
    """Separate fields, each covered by a circle.

    Attributes:
        constant: Name of the constant in ``sky_zones.py``.
        centres: Field centres as ``hhmm+ddmm``, separated by spaces.
        radius_deg: Radius of the circle.
        used_by: Short text naming the surveys, for the comment in the module.
    """

    constant: str
    centres: str
    radius_deg: float
    used_by: str


# Table 2 of the NGTS DR2 release description
# (https://eso.org/rm/api/v1/public/releaseDescriptions/154); the centre is in the field name.
NGTS_DR2_FIELDS = (
    "0004-2950 0353-3056 0442-3345 0445-3056 0448-3922 0450-3633 0456-3345 0458-3056 "
    "0502-3922 0504-3633 0509-3345 0511-3056 0518-3633 0522-2518 0524-3056 0531-0826 "
    "0532-3633 0535-0523 0537-3056 0549-3345 0603-3056 0603-3345 0612-2518 0613-3633 "
    "0616-3345 0618-6441 0914-1652 0931-1941 1135-2518 1213-3633 1315-2807 1318-4500 "
    "1340-3345 1403-3056 1407-3345 1416-2518 1416-3056 1421+0000 1421-3345 1428-2518 "
    "1429-3056 1431-2807 1442-3056 1444+0537 1444-2807 1455-3056 1518-2518 1615+0000 "
    "1637+0000 2004-1028 2025-1941 2028-2518 2047-0248 2058-0248 2121-5148 2126-1652 "
    "2131-0826 2132+0248 2137-3056 2141-3633 2142+0826 2143-0537 2145-3345 2150-3922 "
    "2152-1403 2158-3345 2201-1941 2206-2807 2251+0000 2251+0248 2331-3922 2346-3633"
)
# 2.8 x 2.8 degrees: the corner is 1.98 degrees from the centre; the names are rounded.
FIELD_ZONES = (FieldZone("NGTS_DR2_MOC", NGTS_DR2_FIELDS, 2.1, "NGTS DR2"),)


def build_field_moc(zone: FieldZone) -> str:
    """Builds the MOC string of separate fields.

    Args:
        zone: The fields.

    Returns:
        MOC in IVOA ASCII serialisation at ``MOC_ORDER``.
    """
    moc = MOC.new_empty(MOC_ORDER)
    for name in zone.centres.split():
        ra = 15.0 * (int(name[:2]) + int(name[2:4]) / 60.0)
        dec = (-1.0 if name[4] == "-" else 1.0) * (int(name[5:7]) + int(name[7:9]) / 60.0)
        cone = MOC.from_cone(ra * u.deg, dec * u.deg, radius=zone.radius_deg * u.deg, max_depth=MOC_ORDER)
        moc = moc.union(cone)
    return moc.serialize(format="str")


def build_zone_moc(zone: DeclinationZone) -> str:
    """Builds the MOC string of the declination bands.

    Args:
        zone: The band definition.

    Returns:
        MOC in IVOA ASCII serialisation at ``MOC_ORDER``.
    """
    moc = MOC.new_empty(MOC_ORDER)
    for dec_min, dec_max in zone.bands:
        corners = SkyCoord([[0.0, dec_min], [360.0, dec_max]], unit="deg")
        moc = moc.union(MOC.from_zone(corners, max_depth=MOC_ORDER))
    return moc.serialize(format="str")


def _constant_body(moc: str) -> str:
    """Returns a MOC string as indented Python string lines."""
    lines = textwrap.wrap(moc, width=86)
    return "\n".join(
        f'    "{line} "' if i < len(lines) - 1 else f'    "{line}"' for i, line in enumerate(lines)
    )


def render_module(zones: tuple[DeclinationZone, ...], field_zones: tuple[FieldZone, ...]) -> str:
    """Renders the content of ``sky_zones.py``.

    Args:
        zones: Declination bands to include.
        field_zones: Sets of fields to include.

    Returns:
        Python source text of the module.
    """
    parts = [
        '"""Sky zones of survey footprints as IVOA MOC strings (ICRS).\n\n'
        "Generated by tools/build_sky_zones.py with MOCpy (``MOC.from_zone``); the package does\n"
        "not import MOCpy. They are the Registry form of spatial coverage (IVOA VODataService\n"
        '1.2, section 3.2; MOC 2.0).\n"""\n'
    ]
    for zone in zones:
        body = _constant_body(build_zone_moc(zone))
        limits = " and ".join(f"{dec_min:g} to {dec_max:g}" for dec_min, dec_max in zone.bands)
        parts.append(
            f"\n# Declination {limits} deg, all right ascensions, "
            f"order {MOC_ORDER}.\n# Used by {zone.used_by}. The boundary cells make the zone "
            "reach a little beyond its edge.\n"
            f"{zone.constant} = (\n{body}\n)\n"
        )
    for zone in field_zones:
        parts.append(
            f"\n# {len(zone.centres.split())} fields, circles of {zone.radius_deg:g} deg, order "
            f"{MOC_ORDER}.\n# Used by {zone.used_by}.\n"
            f"{zone.constant} = (\n{_constant_body(build_field_moc(zone))}\n)\n"
        )
    return "".join(parts)


def main() -> None:
    """Command line entry point: builds the zones and writes the module."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    args.output.write_text(render_module(ZONES, FIELD_ZONES), encoding="utf-8")
    logger.info("Wrote %s (%d zones)", args.output, len(ZONES) + len(FIELD_ZONES))


if __name__ == "__main__":
    main()
