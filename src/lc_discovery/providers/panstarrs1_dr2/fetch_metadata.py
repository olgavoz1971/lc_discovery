"""Pan-STARRS1 DR2 detection table written as one calibrated VOTable."""

from __future__ import annotations

import io
import logging

import numpy as np
from astropy import units as u
from astropy.table import Table
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.providers.panstarrs1_dr2 import config
from lc_discovery.providers.panstarrs1_dr2.mean_object_epoch import (
    coosys_epoch_year_from_detection_table,
)
from lc_discovery.providers.panstarrs1_dr2.ps1_names import format_ps1_object_name

logger = logging.getLogger(__name__)


def votable_from_detections(
    detection_table: Table,
    *,
    obj_id: int,
    filter_name: str,
    ra_deg: float,
    dec_deg: float,
) -> bytes:
    """Writes one Pan-STARRS1 filter as a calibrated VOTable, through ``volightcurve``.

    Three fluxes are issued, each with its error, its own photcal group (listing the flux
    only) and its own measure group (time ``obs_time``, the flux, its error):
    ``psf_flux``, ``ap_flux`` and ``kron_flux`` (``config.DETECTION_FLUXES``), in Jy as
    downloaded. Each flux has its own cut: it must not be missing (empty, or the PS1
    default ``config.MISSING_VALUE``, -999), and the PSF flux also needs
    ``psfQfPerfect`` at least ``config.MIN_PSF_QF_PERFECT``. A negative flux is a
    measurement and is kept. A flux that fails its cut is an empty cell, and so is its
    error. A row is removed only when the time is missing or every flux is empty, so an
    epoch with an aperture flux but no usable PSF flux is kept. A missing error (empty
    or -999) is an empty cell. The provider hands the core the table, the time system, the coordinate
    system and the calibrations; the core writes the XML.

    Args:
        detection_table (astropy.table.Table): TAP detection rows for one filter.
        obj_id (int): Pan-STARRS mean object identifier.
        filter_name (str): ``g``, ``r``, ``i``, ``z``, or ``y``.
        ra_deg (float): Mean-object right ascension in degrees.
        dec_deg (float): Mean-object declination in degrees.

    Returns:
        bytes: Calibrated VOTable.

    Raises:
        ValueError: When the table has no usable rows or required columns.
    """
    if detection_table is None or len(detection_table) == 0:
        raise ValueError(
            f"{config.DISPLAY_NAME}: no detection epochs for objID={obj_id} "
            f"filter={filter_name!r} after quality cuts."
        )
    band = config.band_spec_for_filter_name(filter_name)
    columns = {str(name).lower(): str(name) for name in detection_table.colnames}
    required = ["obsTime", "psfQfPerfect"]
    for _out, flux, error in config.DETECTION_FLUXES:
        required += [flux, error]
    for logical in required:
        if logical.lower() not in columns:
            raise ValueError(f"{config.DISPLAY_NAME}: detection table missing column {logical}.")
    coosys_epoch = coosys_epoch_year_from_detection_table(detection_table, column_map=columns)

    def column(row, name):
        return row[columns[name.lower()]]

    kept: list[tuple[float, dict[str, tuple[float, float]]]] = []
    for row in detection_table:
        time_value = _value(column(row, "obsTime"))
        if time_value is None:
            continue
        psf_quality = _value(column(row, "psfQfPerfect"))
        cells: dict[str, tuple[float, float]] = {}
        for out_name, flux, error in config.DETECTION_FLUXES:
            flux_value = _value(column(row, flux))
            passes = flux_value is not None and flux_value != config.MISSING_VALUE
            if passes and flux == "psfFlux":
                passes = psf_quality is not None and psf_quality >= config.MIN_PSF_QF_PERFECT
            if not passes:
                cells[out_name] = (np.nan, np.nan)
                continue
            error_value = _value(column(row, error))
            if error_value is None or error_value == config.MISSING_VALUE:
                error_value = np.nan
            cells[out_name] = (flux_value, error_value)
        if any(np.isfinite(flux_value) for flux_value, _err in cells.values()):
            kept.append((time_value, cells))
    if not kept:
        raise ValueError(
            f"{config.DISPLAY_NAME}: no epochs with time and flux for objID={obj_id} "
            f"filter={filter_name!r}."
        )

    label = format_ps1_object_name(obj_id)
    description = config.detection_lightcurve_description(
        obj_id=obj_id,
        filter_name=band.filter_name,
    )
    out = Table()
    out["obs_time"] = np.array([time_value for time_value, _cells in kept], dtype=float)
    out["obs_time"].unit = "d"
    out["obs_time"].info.meta = {"ucd": "time.epoch"}
    calibrations = {}
    measurements = []
    for out_name, _flux, _error in config.DETECTION_FLUXES:
        error_name = f"{out_name}_error"
        out[out_name] = np.ma.masked_invalid(
            np.array([cells[out_name][0] for _t, cells in kept], dtype=float)
        )
        out[out_name].unit = "Jy"
        out[out_name].info.meta = {"ucd": "phot.flux;em.opt"}
        out[error_name] = np.ma.masked_invalid(
            np.array([cells[out_name][1] for _t, cells in kept], dtype=float)
        )
        out[error_name].unit = "Jy"
        out[error_name].info.meta = {"ucd": "stat.error;phot.flux"}
        calibrations[out_name] = [_calibration(band)]  # one photcal group per flux
        measurements.append(Measurement(
            {"obs_time": "time.epoch", out_name: "phot.flux", error_name: "stat.error;phot.flux"}
        ))

    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        out,
        f"{label} {band.filter_name}",
        refposition=config.REFPOSITION,
        timescale=config.TIMESCALE,
        timeorigin=config.TIMEORIGIN_MJD,
        table_description=description,
        ra=float(ra_deg),
        dec=float(dec_deg),
        binary=False,
        coosys_system=config.COOSYS_SYSTEM,
        coosys_epoch=coosys_epoch,
        publication_id=config.PUBLICATION_BIBCODE,
        facility_name=config.FACILITY_NAME,
        instrument_name=config.INSTRUMENT_NAME,
        calibrations=calibrations,
        measurements=measurements,
    )
    logger.info(
        "%s issued obj_id=%s filter=%s n_rows=%s",
        config.DISPLAY_NAME,
        obj_id,
        band.filter_name,
        len(kept),
    )
    return buffer.getvalue()


def _calibration(band: config.Ps1BandSpec) -> PhotDM:
    """Builds the AB calibration of one PS1 band (``config.AB_REFERENCE_FLUX_JY``).

    Args:
        band (config.Ps1BandSpec): Band specification.

    Returns:
        PhotDM: Filter and photcal for one flux.
    """
    photometry_filter = PhotometryFilter(
        filter_id=band.filter_identifier,
        name=band.filter_name,
        spectral_location=(band.effective_wavelength_angstrom * u.AA).to(u.m),
    )
    return PhotDM(
        photcal=PhotCal(
            zp_flux=config.AB_REFERENCE_FLUX_JY,
            zp_flux_unit="Jy",
            zp_mag=0.0,
            zp_mag_unit="mag",
            mag_sys=config.MAG_SYSTEM,
        ),
        photometry_filter=photometry_filter,
    )


def _value(value) -> float | None:
    """Returns one finite table cell as a float, or ``None`` when it is missing.

    Args:
        value: Table cell.

    Returns:
        float or None: The number, or ``None`` for an empty, masked or non-finite cell.
    """
    text = _number(value)
    return float(text) if text else None


def _number(value) -> str:
    """Formats one finite number, or an empty cell when it is missing.

    Args:
        value: Table cell.

    Returns:
        str: Decimal text, or an empty string.
    """
    if value is None or (isinstance(value, float) and value != value):
        return ""
    if isinstance(value, np.ma.core.MaskedConstant) or np.ma.is_masked(value):
        return ""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return ""
    if number != number:
        return ""
    return repr(number)
