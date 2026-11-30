# Agent rules for lc_discovery

Read [README.md](README.md) before changing this package.
Then [docs/schema.md](docs/schema.md). Calibration changes go only in
the matching file under [docs/providers/](docs/providers/).

Use the project skills:

- `.cursor/skills/lc-discovery/SKILL.md` when calling the package or
  changing `api.py`, tests, or public behaviour.
- `.cursor/skills/lc-discovery-provider/SKILL.md` when adding or editing
  a mission plugin.

Do not implement code until the developer asks. Fail fast: no silent
defaults, no invented filter identifiers or zero points.
Do not commit or push unless the developer asks.

## Installing

Install this package alone: `pip install ".[tess]"` (swap `tess` for
whichever extra you need) from this repository's root. `volightcurve`
is already pinned here via a git URL and installs automatically.

Do not also pass a local path to `volightcurve` in the same `pip
install` command (e.g. `pip install ./volightcurve "./lc_discovery[tess]"`).
That gives pip two conflicting sources for the same package — a local
path and this package's pinned git URL — and pip will refuse to
resolve the install (`ResolutionImpossible`).
