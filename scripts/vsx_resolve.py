"""Agent helper: finds a variable star in the AAVSO VSX index, by name or by position.

Thin command line over :mod:`lc_discovery.vsx` (``resolve_vsx`` and ``search_vsx_cone``).
Use it when Simbad cannot resolve the name of a variable star (for example
``TCP J23580961+5502508``), or to find the VSX record (period, epoch) at a known position.
VSX gives the position; a Simbad cone search at that position then gives a Simbad name and
identifiers (see ``.cursor/skills/lc-discovery/SKILL.md``, section "Variable stars that
Simbad does not know").

Run from the package root::

    python scripts/vsx_resolve.py "TCP J23580961+5502508"
    python scripts/vsx_resolve.py --ra 346.34517 --dec 47.67631 --radius 10
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from dataclasses import asdict

from lc_discovery.vsx import resolve_vsx, search_vsx_cone


def main() -> None:
    """Command line entry point: writes one VSX record, or the cone matches, as JSON."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("identifier", nargs="?", help="variable star name known to VSX")
    parser.add_argument("--ra", type=float, help="cone centre right ascension, degrees")
    parser.add_argument("--dec", type=float, help="cone centre declination, degrees")
    parser.add_argument("--radius", type=float, help="cone radius, arcseconds")
    args = parser.parse_args()
    cone = (args.ra, args.dec, args.radius)
    if args.identifier and any(v is not None for v in cone):
        parser.error("give a name or --ra/--dec/--radius, not both")
    if not args.identifier and any(v is None for v in cone):
        parser.error("give a name, or all of --ra, --dec and --radius")
    logging.basicConfig(level=logging.INFO)
    if args.identifier:
        result = asdict(resolve_vsx(args.identifier))
    else:
        result = [asdict(match) for match in search_vsx_cone(*cone)]
    sys.stdout.write(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
