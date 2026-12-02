"""Agent helper: finds a variable star in the AAVSO VSX index and returns its position.

Thin command line over :mod:`lc_discovery.vsx`. Use it when Simbad cannot resolve the name of
a variable star (for example ``TCP J23580961+5502508``). VSX gives the position; a Simbad
cone search at that position then gives a Simbad name and identifiers (see
``.cursor/skills/lc-discovery/SKILL.md``, section "Variable stars that Simbad does not know").

Run from the package root::

    python scripts/vsx_resolve.py "TCP J23580961+5502508"
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from dataclasses import asdict

from lc_discovery.vsx import resolve_vsx


def main() -> None:
    """Command line entry point: resolves one name and writes the record as JSON."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("identifier", help="variable star name known to VSX")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    sys.stdout.write(json.dumps(asdict(resolve_vsx(args.identifier)), indent=2) + "\n")


if __name__ == "__main__":
    main()
