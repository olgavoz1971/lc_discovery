"""The volightcurve line that this lc_discovery line needs.

lc_discovery 0.1.x writes the Proposal annotation, which only volightcurve 0.2.x
provides. The Note annotation is the frozen line lc_discovery v0.0.4 with
volightcurve v0.1.1. A wrong mix stops at import with this message, instead of
an unclear ImportError deeper in a plugin.
"""

REQUIRED_LINE = "0.2."
INSTALL = "pip install 'volightcurve @ git+https://github.com/olgavoz1971/volightcurve.git@v0.2.0'"


def check_volightcurve_version(found: str | None) -> None:
    """Raise ImportError unless ``found`` is a volightcurve 0.2.x version."""
    if found is not None and found.startswith(REQUIRED_LINE):
        return
    what = "volightcurve is not installed" if found is None else f"found volightcurve {found}"
    raise ImportError(
        f"lc_discovery 0.1.x (Proposal annotation) needs volightcurve 0.2.x; {what}. "
        f"Install it with: {INSTALL}. "
        "For the Note annotation use lc_discovery v0.0.4 with volightcurve v0.1.1. "
        "An editable volightcurve reports the version it had when it was installed: "
        "reinstall it after a version change."
    )
