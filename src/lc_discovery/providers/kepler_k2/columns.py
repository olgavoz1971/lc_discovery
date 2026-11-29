"""Kepler and K2 archive flux and background columns issued in Discovery VOTables.

Column roles for the reviewed pipelines. A caller may import this module as plain data.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

CALIBRATION_PHYSICAL = "physical"
CALIBRATION_NORMALIZED_CATALOG = "normalized_catalog"

ZP_MAG_KEPMAG = "KEPMAG"


@dataclass(frozen=True)
class FluxColumnSpec:
    """Photometry flux and flux-error pair of one pipeline."""

    flux_col: str
    flux_err_col: Optional[str]
    calibration: str
    zp_mag_source: Optional[str]
    notes: str = ""


@dataclass(frozen=True)
class BackgroundColumnSpec:
    """Per-cadence background column delivered with a pipeline product."""

    bkg_col: str
    bkg_err_col: Optional[str]
    unit_type: str
    notes: str = ""


FLUX_COLUMN_REGISTRY: dict[str, list[FluxColumnSpec]] = {
    "Kepler": [
        FluxColumnSpec(
            flux_col="PDCSAP_FLUX",
            flux_err_col="PDCSAP_FLUX_ERR",
            calibration=CALIBRATION_PHYSICAL,
            zp_mag_source=None,
            notes="Presearch Data Conditioning aperture photometry, e-/s.",
        ),
        FluxColumnSpec(
            flux_col="SAP_FLUX",
            flux_err_col="SAP_FLUX_ERR",
            calibration=CALIBRATION_PHYSICAL,
            zp_mag_source=None,
            notes="Simple aperture photometry, e-/s.",
        ),
    ],
    "K2": [
        FluxColumnSpec(
            flux_col="PDCSAP_FLUX",
            flux_err_col="PDCSAP_FLUX_ERR",
            calibration=CALIBRATION_PHYSICAL,
            zp_mag_source=None,
            notes="Presearch Data Conditioning aperture photometry, e-/s.",
        ),
        FluxColumnSpec(
            flux_col="SAP_FLUX",
            flux_err_col="SAP_FLUX_ERR",
            calibration=CALIBRATION_PHYSICAL,
            zp_mag_source=None,
            notes="Simple aperture photometry, e-/s.",
        ),
    ],
    "K2SFF": [
        FluxColumnSpec(
            flux_col="FCOR",
            flux_err_col=None,
            calibration=CALIBRATION_NORMALIZED_CATALOG,
            zp_mag_source=ZP_MAG_KEPMAG,
            notes="Self-flat-fielded flux, dimensionless (median near 1); no error column.",
        ),
        FluxColumnSpec(
            flux_col="FRAW",
            flux_err_col=None,
            calibration=CALIBRATION_NORMALIZED_CATALOG,
            zp_mag_source=ZP_MAG_KEPMAG,
            notes="Raw aperture flux of the best aperture, dimensionless (median near 1).",
        ),
    ],
}

BACKGROUND_COLUMN_REGISTRY: dict[str, BackgroundColumnSpec] = {
    "Kepler": BackgroundColumnSpec(
        bkg_col="SAP_BKG",
        bkg_err_col="SAP_BKG_ERR",
        unit_type=CALIBRATION_PHYSICAL,
        notes="Background in the aperture, e-/s.",
    ),
    "K2": BackgroundColumnSpec(
        bkg_col="SAP_BKG",
        bkg_err_col="SAP_BKG_ERR",
        unit_type=CALIBRATION_PHYSICAL,
        notes="Background in the aperture, e-/s.",
    ),
}

ROLE_TIME = "time"
ROLE_FLUX = "flux"
ROLE_ERROR = "error"
ROLE_BACKGROUND = "background"
ROLE_BACKGROUND_ERROR = "background_error"


def normalize_lc_column(name: str) -> str:
    """Normalises a column name to lowercase Lightkurve convention.

    Args:
        name (str): Registry or FITS column name.

    Returns:
        str: Lowercase column name.
    """
    return str(name).strip().lower()


def is_known_author(author: str) -> bool:
    """Returns whether ``author`` is in the reviewed flux registry.

    Args:
        author (str): Pipeline author tag.

    Returns:
        bool: True when photometry specs exist for this author.
    """
    return str(author).strip() in FLUX_COLUMN_REGISTRY


def list_present_photometry_specs(author: str, colnames: Sequence[str]) -> list[FluxColumnSpec]:
    """Lists photometry specs whose flux column is present in the product.

    Args:
        author (str): Pipeline author tag.
        colnames (Sequence[str]): Column names on the downloaded light curve.

    Returns:
        list[FluxColumnSpec]: Specs whose flux column exists, in declaration order.

    Raises:
        KeyError: When ``author`` is absent from the registry.
    """
    present = {normalize_lc_column(name) for name in colnames}
    return [
        spec
        for spec in FLUX_COLUMN_REGISTRY[author]
        if normalize_lc_column(spec.flux_col) in present
    ]


def get_background_spec(author: str) -> BackgroundColumnSpec | None:
    """Returns the background column spec for a pipeline, if any.

    Args:
        author (str): Pipeline author tag.

    Returns:
        BackgroundColumnSpec or None: Background metadata when registered.
    """
    return BACKGROUND_COLUMN_REGISTRY.get(author)


def background_role_for_name(name: str) -> str | None:
    """Classifies a column name as background or background error.

    Only background is recognised by name. Flux and error roles of unknown authors come
    from Lightkurve's own ``flux`` and ``flux_err`` declaration.

    Args:
        name (str): Column name from the downloaded product.

    Returns:
        str or None: ``ROLE_BACKGROUND``, ``ROLE_BACKGROUND_ERROR``, or ``None``.
    """
    key = normalize_lc_column(name)
    for spec in BACKGROUND_COLUMN_REGISTRY.values():
        if key == normalize_lc_column(spec.bkg_col):
            return ROLE_BACKGROUND
        if spec.bkg_err_col and key == normalize_lc_column(spec.bkg_err_col):
            return ROLE_BACKGROUND_ERROR
    return None


def is_electron_rate_unit(unit) -> bool:
    """Returns whether a unit is electrons per second or counts per second.

    Kepler and K2 pipelines store photoelectrons per second (``electron / s``, ``e-/s``).

    Args:
        unit: Lightkurve/Astropy unit or unit string.

    Returns:
        bool: True when the zero point of the mission may be attached to a flux-role column.
    """
    if unit is None:
        return False
    compact = str(unit).lower().replace(" ", "").replace("⁻", "-")
    if "electron" in compact and ("s-1" in compact or "/s" in compact):
        return True
    if any(token in compact for token in ("e-/s", "e/s", "es-1")):
        return True
    if ("count" in compact or compact.startswith("ct")) and ("s-1" in compact or "/s" in compact):
        return True
    return False
