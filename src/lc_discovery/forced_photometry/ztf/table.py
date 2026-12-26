"""Reads a ZFPS result file and computes the total magnitude and our quality flag."""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np
from astropy.table import Table

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.forced_photometry.ztf import config

TEXT_COLUMNS = ("filter",)
INTEGER_COLUMNS = ("sindex", "field", "ccdid", "qid", "pid", "infobitssci", "ncalmatches",
                   "programid", "rfid", "diffimgstatus", "procstatus")
# Columns the plugin computes with; every other column of the file is kept as well.
REQUIRED = ("field", "ccdid", "qid", "filter", "infobitssci", "sciinpseeing", "scisigpix",
            "exptime", "zpdiff", "jd", "rfid", "forcediffimflux", "forcediffimfluxunc",
            "dnearestrefsrc", "nearestrefmag", "nearestrefmagunc", "procstatus")
# ZFPS writes NO_VALUE into these columns where there is no measurement (procstatus 55).
MEASURED = ("forcediffimflux", "forcediffimfluxunc", "forcediffimsnr", "forcediffimchisq",
            "forcediffimfluxap", "forcediffimfluxuncap", "forcediffimsnrap", "aperturecorr")

# quality_flag is a decision of lc_discovery, not a ZTF product: (value, rule).
CHECKS = (
    (1, "infobitssci >= 33554432 (bad photometric calibration; guide 6.1)"),
    (2, "scisigpix > 25 DN (guide 6.1)"),
    (4, "sciinpseeing > 4 (guide 6.1 says 4 arcsec; the file gives pixels of about 1 arcsec)"),
    (8, "procstatus 56, measurement impacted by bad or blank pixels (guide Table 1)"),
    (16, "procstatus other than 0 and 56: no measurement (guide Table 1)"),
    (32, "no mag: SNR_tot <= 3, or no reference-image source within 1 arcsec (guide 6.4, 6.5)"),
)


@dataclass(frozen=True)
class ZfpsResult:
    """One result file.

    Attributes:
        header (dict[str, float]): The ``Requested ...`` lines, for example ``input R.A.``
            and ``JD start``.
        descriptions (dict[str, str]): Column name to its text in the file header.
        rows (astropy.table.Table): All rows, in the order of the file.
    """

    header: dict[str, float]
    descriptions: dict[str, str]
    rows: Table


def parse_result(text: str, url: str) -> ZfpsResult:
    """Reads a result file (guide, section 6).

    Args:
        text (str): The file.
        url (str): Where it comes from, for an error.

    Returns:
        ZfpsResult: Header, column texts and rows. No row is skipped; ``NO_VALUE`` stays.

    Raises:
        ProviderResponseFormatError: When the column line, a required column or a value is
            missing or wrong.
    """
    lines = text.splitlines()
    header, descriptions, names, start = {}, {}, None, None
    for index, line in enumerate(lines):
        requested = re.match(r"#\s*Requested (.+?) = (\S+)", line)
        if requested:
            try:
                header[requested.group(1)] = float(requested.group(2))
            except ValueError:
                pass
            continue
        if line.startswith("# Order of columns") and index + 1 < len(lines):
            names = lines[index + 1].replace(",", " ").split()
            start = index + 2
            break
        column = re.match(r"#\s*(\w+) = (.+)$", line)
        if column:
            descriptions[column.group(1)] = column.group(2).strip()
    if names is None:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the result file has no line with the order of its columns.", url=url
        )
    missing = [name for name in REQUIRED if name not in names]
    if missing:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the result file has no column(s) {', '.join(missing)}.", url=url
        )
    rows = [line.split() for line in lines[start:] if line.strip() and not line.startswith("#")]
    for number, row in enumerate(rows, start=1):
        if len(row) != len(names):
            raise ProviderResponseFormatError(
                f"{config.DISPLAY_NAME}: data row {number} has {len(row)} values instead of "
                f"{len(names)}.",
                url=url,
            )
    table = Table()
    for position, name in enumerate(names):
        values = [row[position] for row in rows]
        dtype = str if name in TEXT_COLUMNS else np.int64 if name in INTEGER_COLUMNS else float
        try:
            table[name] = np.array(values, dtype=dtype)
        except ValueError as exc:
            raise ProviderResponseFormatError(
                f"{config.DISPLAY_NAME}: the column {name} has a value that is not a number.",
                url=url,
                cause=exc,
            ) from exc
    return ZfpsResult(header, descriptions, table)


def total_flux(rows: Table) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Computes the total flux of guide section 6.5, items 1 and 2, in DN with the zero point zpdiff.

    Args:
        rows (astropy.table.Table): Rows of ``parse_result``.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]: ``Flux_tot``, ``Fluxunc_tot`` and
        a mask, True where the flux can be used: a measurement with a reference-image source
        within 1 arcsec.
    """
    zp = np.asarray(rows["zpdiff"], dtype=float)
    flux = np.asarray(rows["forcediffimflux"], dtype=float)
    flux_unc = np.asarray(rows["forcediffimfluxunc"], dtype=float)
    reference = 10 ** (0.4 * (zp - np.asarray(rows["nearestrefmag"], dtype=float)))
    reference_unc = np.asarray(rows["nearestrefmagunc"], dtype=float) * reference / 1.0857
    variance = flux_unc**2 - reference_unc**2
    # guide 6.5: "If ... the argument in the square-root is <= 0 ... we suggest adding the variances"
    variance = np.where(variance > 0, variance, flux_unc**2 + reference_unc**2)
    usable = measured(rows) & (np.asarray(rows["dnearestrefsrc"], dtype=float) < config.REFERENCE_MAX_ARCSEC)
    return flux + reference, np.sqrt(variance), usable


def total_magnitude(rows: Table) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Computes the total magnitude of guide section 6.5 with the PSF-fit difference flux.

    Args:
        rows (astropy.table.Table): Rows of ``parse_result``.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]: ``mag``, ``mag_err`` (1.0857 /
        SNR_tot) and ``mag_limit`` (the SNU-sigma upper limit of guide 6.5, item 3). ``mag`` and
        ``mag_err`` are NaN where SNR_tot <= 3, where there is no measurement, or where no
        reference-image source is within 1 arcsec; ``mag_limit`` is given only where SNR_tot <= 3
        in a measurement with a reference-image source, so exactly one of ``mag`` and
        ``mag_limit`` is given in such a row.
    """
    zp = np.asarray(rows["zpdiff"], dtype=float)
    total, total_unc, usable = total_flux(rows)
    with np.errstate(invalid="ignore", divide="ignore"):
        snr = total / total_unc
        detected = usable & (snr > config.SNT)
        limited = usable & ~(snr > config.SNT)
        mag = np.where(detected, zp - 2.5 * np.log10(np.where(detected, total, 1.0)), np.nan)
        mag_err = np.where(detected, 1.0857 / snr, np.nan)
        mag_limit = np.where(limited, zp - 2.5 * np.log10(np.where(limited, config.SNU * total_unc, 1.0)), np.nan)
    return mag, mag_err, mag_limit


def difference_flux_jy(rows: Table, flux_column: str, error_column: str,
                       zp_flux_jy: float) -> tuple[np.ndarray, np.ndarray]:
    """Puts a difference flux and its error on one zero point, in Jy (guide 6.6, eq. 9 and 10).

    ``F = flux * zp_flux_jy * 10**(-0.4 * zpdiff)``: the guide's rescaling to the fiducial zero
    point ZP = 2.5 log10(zp_flux_jy / 1 Jy), so that the AB zero point of ``mag`` (3631 Jy at
    0 mag) calibrates every row.

    Args:
        rows (astropy.table.Table): Rows of ``parse_result``.
        flux_column (str): ``forcediffimflux`` or ``forcediffimfluxap``, in DN.
        error_column (str): Its error column, in DN.
        zp_flux_jy (float): Flux of magnitude 0 of the band, in Jy.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: Flux and error in Jy, NaN where ZFPS wrote
        ``NO_VALUE``.
    """
    scale = zp_flux_jy * 10 ** (-0.4 * np.asarray(rows["zpdiff"], dtype=float))
    out = []
    for name in (flux_column, error_column):
        values = np.asarray(rows[name], dtype=float)
        out.append(np.where(values == config.NO_VALUE, np.nan, values * scale))
    return out[0], out[1]


def measured(rows: Table) -> np.ndarray:
    """numpy.ndarray: True where ZFPS gives a measurement (procstatus 0 or 56, a flux)."""
    status = np.asarray(rows["procstatus"])
    return np.isin(status, (0, 56)) & (np.asarray(rows["forcediffimflux"], dtype=float) != config.NO_VALUE)


def quality_flag(rows: Table, mag: np.ndarray) -> np.ndarray:
    """Computes the flag: 0, or the sum of the values of the failed checks (``CHECKS``).

    Args:
        rows (astropy.table.Table): Rows of ``parse_result``.
        mag (numpy.ndarray): Magnitudes of ``total_magnitude``.

    Returns:
        numpy.ndarray: One 16-bit integer per row.
    """
    status = np.asarray(rows["procstatus"])
    flag = np.zeros(len(rows), dtype="int16")
    flag += np.where(np.asarray(rows["infobitssci"]) >= 33554432, 1, 0).astype("int16")
    flag += np.where(np.asarray(rows["scisigpix"], dtype=float) > 25, 2, 0).astype("int16")
    flag += np.where(np.asarray(rows["sciinpseeing"], dtype=float) > 4, 4, 0).astype("int16")
    flag += np.where(status == 56, 8, 0).astype("int16")
    flag += np.where(~np.isin(status, (0, 56)), 16, 0).astype("int16")
    flag += np.where(np.isfinite(mag), 0, 32).astype("int16")
    return flag
