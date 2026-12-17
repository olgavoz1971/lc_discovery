"""Agent helper: finds the Gaia DR4 position and proper motion of a star for forced photometry.

Not part of the public API. It asks Simbad, then VSX, then Gaia, and writes the candidates as
a table. It chooses nothing. Needs ``astroquery`` (extra ``scripts``). Run from the package root::

    python scripts/gaia_position.py --server simbad.idia.ac.za name "BT Com"
    python scripts/gaia_position.py position 270.89 -30.03 --radius-arcsec 5 --mag 14 16

Behaviour:
    * A name that Simbad does not know is looked up in VSX, and the notes say so.
    * A Simbad mirror that does not answer is an error, not "unknown": give another
      ``--server``, or ``--vsx-only``.
    * A name that neither knows is an error.
"""

from __future__ import annotations

import argparse
import sys

from astropy.table import Table
from simbad_resolve import EXTRA_MIRRORS, SimbadNotResolvedError, resolve_simbad_name

from lc_discovery.forced_photometry.gaia_position import (
    candidates_by_position,
    candidates_for_simbad,
    candidates_for_vsx,
)
from lc_discovery.vsx import resolve_vsx

DEFAULT_RADIUS_ARCSEC = 10.0


def candidates_by_name(name: str, radius_arcsec: float, *, vsx_only: bool = False) -> Table:
    """Finds a star by name: Simbad first, VSX when Simbad does not know the name.

    Args:
        name: Name of the star.
        radius_arcsec: Radius around the position, used when there is no Gaia id.
        vsx_only: Do not ask Simbad.

    Returns:
        Candidates of ``lc_discovery.forced_photometry.gaia_position``.

    Raises:
        VsxNotResolvedError: When neither service knows the name.
    """
    note = "Simbad was not asked."
    if not vsx_only:
        try:
            return candidates_for_simbad(resolve_simbad_name(name), radius_arcsec)
        except SimbadNotResolvedError:
            note = f"Simbad does not know {name!r}."
    found = candidates_for_vsx(resolve_vsx(name), radius_arcsec)
    found.meta["notes"].insert(0, note)
    return found


def main(argv: list[str] | None = None) -> int:
    """Command line entry point.

    Args:
        argv: Arguments without the program name; ``None`` reads ``sys.argv``.

    Returns:
        Exit code 0.
    """
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--server", help="Simbad mirror, see simbad_resolve.py")
    parser.add_argument("--vsx-only", action="store_true", help="do not ask Simbad")
    sub = parser.add_subparsers(dest="command", required=True)
    by_name = sub.add_parser("name", help="find a star by name")
    by_name.add_argument("name")
    by_position = sub.add_parser("position", help="list the stars around a position")
    by_position.add_argument("ra_deg", type=float)
    by_position.add_argument("dec_deg", type=float)
    by_position.add_argument("--epoch", type=float, help="epoch of the position, for example 2000")
    by_position.add_argument("--mag", type=float, nargs=2, metavar=("BRIGHT", "FAINT"),
                             help="keep only this range of G")
    for command in (by_name, by_position):
        command.add_argument("--radius-arcsec", type=float, default=DEFAULT_RADIUS_ARCSEC)
    args = parser.parse_args(argv)
    if args.server:
        from astroquery.simbad import Simbad, conf

        if args.server in EXTRA_MIRRORS and args.server not in conf.servers_list:
            conf.servers_list = [*conf.servers_list, args.server]
        Simbad.server = args.server
    if args.command == "name":
        found = candidates_by_name(args.name, args.radius_arcsec, vsx_only=args.vsx_only)
    else:
        found = candidates_by_position(
            args.ra_deg, args.dec_deg, args.radius_arcsec, centre_epoch=args.epoch,
            magnitude_range=tuple(args.mag) if args.mag else None,
        )
    for note in found.meta["notes"]:
        sys.stdout.write(f"# {note}\n")
    sys.stdout.write("\n".join(found.pformat(max_lines=-1, max_width=-1)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
