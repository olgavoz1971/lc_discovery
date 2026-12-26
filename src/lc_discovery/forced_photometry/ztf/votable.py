"""VOTable of one ZTF forced photometry light curve: one filter of one result file.

All rows and all columns of ZTF are issued with their values. Changed: ``NO_VALUE`` becomes
an empty cell, and some UCDs are ours (ZTF gives none). Added: ``hjd``, ``mag``, ``mag_err``,
``mag_limit``, ``diff_flux``, ``diff_flux_err``, ``diff_flux_ap``, ``diff_flux_ap_err`` and
``quality_flag``.
"""

from __future__ import annotations

import io
import re
from collections import Counter

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.table import MaskedColumn, Table
from astropy.time import Time
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, TimeSys, write_vo_lightcurve

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.forced_photometry.base import ForcedLightCurve, ForcedRequest
from lc_discovery.forced_photometry.ztf import config
from lc_discovery.forced_photometry.ztf.table import (
    CHECKS,
    MEASURED,
    ZfpsResult,
    difference_flux_jy,
    quality_flag,
    total_magnitude,
)
from lc_discovery.providers.ztf.config import ZTF_BANDS

# UCDs of the columns of the result file (ZTF gives none). A zero point is phot.calib, not
# phot.mag, so that no reader takes it for a magnitude value.
UCDS = {
    "sindex": "meta.number", "field": "meta.id;obs.field", "ccdid": "meta.id;instr.det",
    "qid": "meta.id;instr.det", "pid": "meta.id;obs.image",
    "infobitssci": "meta.code.qual", "sciinpseeing": "instr.obsty.seeing",
    "scibckgnd": "instr.skyLevel", "scisigpix": "stat.stdev;instr.skyLevel",
    "zpmaginpsci": "phot.calib;phot.mag", "zpmaginpsciunc": "stat.error;phot.calib",
    "zpmaginpscirms": "stat.stdev;phot.calib", "clrcoeff": "arith.factor;phot.color",
    "clrcoeffunc": "stat.error;arith.factor", "ncalmatches": "meta.number",
    "exptime": "time.duration;obs.exposure", "adpctdif1": "stat.stdev;pos.eq.ra",
    "adpctdif2": "stat.stdev;pos.eq.dec", "diffmaglim": "instr.sensitivity;phot.mag",
    "zpdiff": "phot.calib;phot.mag", "programid": "meta.code",
    "rfid": "meta.id;obs.image", "diffimgstatus": "meta.code.qual",
    "forcediffimflux": "phot.flux;arith.diff;em.opt", "forcediffimfluxunc": "stat.error;phot.flux",
    "forcediffimsnr": "stat.snr", "forcediffimchisq": "stat.fit.chi2",
    "forcediffimfluxap": "phot.flux;arith.diff;em.opt", "forcediffimfluxuncap": "stat.error;phot.flux",
    "forcediffimsnrap": "stat.snr", "aperturecorr": "arith.factor",
    "dnearestrefsrc": "pos.angDistance", "nearestrefmag": "phot.mag;em.opt",
    "nearestrefmagunc": "stat.error;phot.mag", "nearestrefchi": "stat.fit.chi2",
    "nearestrefsharp": "stat.parameter", "refjdstart": "time.start", "refjdend": "time.end",
    "procstatus": "meta.code.error",
}
# Units in brackets in the file header. DN has no VOUnit (Astropy refuses the quoted 'DN'),
# so "[DN]" stays in the description.
UNITS = {"pixels": "pix", "mag": "mag", "sec": "s", "arcsec": "arcsec", "days": "d"}
# Members of the measure group besides times, value, error and flags: their role is their UCD.
ANCILLARY = ("ccdid", "zpdiff", "clrcoeff", "diffmaglim", "sciinpseeing", "scisigpix", "scibckgnd",
             "forcediffimchisq")
FLAGS = ("infobitssci", "diffimgstatus", "procstatus")
# The upper limit is the SNU-sigma detection threshold at the source: an ancillary member of the
# mag group, with the UCD of ZTF's own limit diffmaglim (UCD1+ "detection threshold"; stat.max may
# not come first, and phot.mag first would make it a second value of the group).
LIMIT_UCD = "instr.sensitivity;phot.mag"
# The two difference fluxes in Jy: (column, error, ZTF flux column, ZTF error column, what it is).
DIFFERENCE_FLUXES = (
    ("diff_flux", "diff_flux_err", "forcediffimflux", "forcediffimfluxunc", "PSF fit"),
    ("diff_flux_ap", "diff_flux_ap_err", "forcediffimfluxap", "forcediffimfluxuncap", "aperture"),
)
_BANDS = dict(zip(config.FILTERS, ZTF_BANDS))
_PALOMAR = "palomar"


def _unit_and_text(text: str) -> tuple[str | None, str]:
    """Splits ``Description [unit]`` of the file header into a VOUnit and the text."""
    found = re.search(r"\s*\[([^\]]+)\]\s*$", text)
    if not found or found.group(1) not in UNITS:
        return None, text
    return UNITS[found.group(1)], text[: found.start()]


def _hjd(rows: Table, ra_deg: float, dec_deg: float) -> np.ndarray:
    """Heliocentric Julian Date (UTC) of the middle of each exposure, as hjd of ZTF DR24."""
    middle = Time(np.asarray(rows["jd"], dtype=float) + np.asarray(rows["exptime"], dtype=float) / 2 / 86400.0,
                  format="jd", scale="utc", location=EarthLocation.of_site(_PALOMAR))
    star = SkyCoord(ra_deg * u.deg, dec_deg * u.deg)
    return (middle.utc + middle.light_travel_time(star, kind="heliocentric")).jd


_SOURCES = (
    "Each image is calibrated against Pan-STARRS1 DR1 stars of its CCD quadrant (Masci et al. 2019, PASP 131, "
    "018003, section 3.5.2); Pan-STARRS1 magnitudes are AB (Tonry et al. 2012, ApJ 750, 99, sections 1.1 and "
    "1.2). Filter identifier and effective wavelength from the SVO Filter Profile Service, as for the ZTF DR24 "
    "light curves."
)


def _difference_calibration(code: str, column: str, ztf_column: str, kind: str) -> PhotDM:
    """The calibration of a difference flux in Jy: the AB zero point of ``mag``."""
    text = (
        f"Calibration of {column}, {ztf_column} (the {kind} flux on the difference image, science minus "
        f"reference image) in Jy: {ztf_column} * 3631 Jy * 10**(-0.4*zpdiff), the rescaling of guide section "
        f"6.6, equations 9 and 10 ({config.GUIDE_URL}), to one zero point for all rows. A magnitude of it is the "
        "difference magnitude of guide 6.4, zpdiff - 2.5*log10(" + ztf_column + "), for a transient; it does not "
        "exist where the flux is negative. " + _SOURCES
    )
    if kind == "aperture":
        text += (" The guide does not say that zpdiff applies to the aperture flux; ZTF applied the curve-of-growth "
                 "correction aperturecorr to it (column description). Not confirmed.")
    return _photdm(code, text)


def _photdm(code: str, text: str) -> PhotDM:
    """AB, 3631 Jy at 0 mag, and the filter of the band."""
    band = _BANDS[code]
    return PhotDM(
        photcal=PhotCal(zp_flux=band.zp_flux_jy, zp_flux_unit="Jy", zp_mag=0.0, zp_mag_unit="mag",
                        mag_sys=band.mag_sys, description=text),
        photometry_filter=PhotometryFilter(
            filter_id=band.filter_identifier, name=band.filter_name,
            spectral_location=(band.effective_wavelength_angstrom * u.AA).to(u.m)),
    )


def _calibration(code: str) -> PhotDM:
    """The calibration of ``mag``: as the ZTF DR24 light curves, with its sources."""
    text = (
        f"Calibration of mag, the total magnitude of guide section 6.5 ({config.GUIDE_URL}). Each image is "
        "calibrated against Pan-STARRS1 DR1 stars of its CCD quadrant (Masci et al. 2019, PASP 131, 018003, "
        "section 3.5.2); Pan-STARRS1 magnitudes are AB (Tonry et al. 2012, ApJ 750, 99, sections 1.1 and 1.2). "
        "The magnitude assumes zero colour in the Pan-STARRS1 system (guide 6.5); with a known colour add "
        "clrcoeff*(g-r) for g and r, clrcoeff*(r-i) for i. Filter identifier and effective wavelength from the "
        "SVO Filter Profile Service, as for the ZTF DR24 light curves."
    )
    return _photdm(code, text)


def _build_table(code: str, result: ZfpsResult, rows: Table) -> Table:
    """Builds the issued columns: ours first, then every column of ZTF in its order."""
    unknown = [name for name in rows.colnames if name not in UCDS and name not in ("jd", "filter")]
    if unknown:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the result file has column(s) that lc_discovery does not know: "
            f"{', '.join(unknown)}.",
            url=config.STATUS_URL,
        )
    table = Table()
    mag, mag_err, mag_limit = total_magnitude(rows)

    def add(name, values, ucd, unit, description, mask=None):
        table[name] = MaskedColumn(np.asarray(values), mask=mask, unit=unit, description=description,
                                   meta={"ucd": ucd})

    ra, dec = result.header["input R.A."], result.header["input Dec."]
    add("hjd", _hjd(rows, ra, dec), "time.epoch", "d",
        "Mid-exposure time, heliocentric. Added by lc_discovery: Heliocentric Julian Date of the MIDDLE of the exposure, UTC: jd + exptime/2 + "
        "the light travel time to the Sun's centre, computed with Astropy for Palomar and the position sent "
        "(ra, dec). The same definition as hjd of the ZTF DR24 light curves")
    add("jd", rows["jd"], "time.epoch", "d",
        "ZFPS: Julian Date of the START of the exposure, UTC. Not corrected for the light travel time "
        "(topocentric): ZTF does not say so, but for BT Com it matched the DR24 hjd of the same exposures "
        "within 0.012 s once exptime/2 and the heliocentric correction were added")
    add("mag", mag, "phot.mag;em.opt", "mag",
        "Magnitude of the star, AB. Added by lc_discovery: total magnitude of guide section 6.5, zpdiff - 2.5*log10(forcediffimflux + "
        "10**(0.4*(zpdiff - nearestrefmag))), with the PSF-fit difference flux. Empty where SNR_tot <= 3 (the "
        "guide gives an upper limit there), where there is no measurement, or where no reference-image source "
        "is within 1 arcsec", ~np.isfinite(mag))
    add("mag_err", mag_err, "stat.error;phot.mag;em.opt", "mag",
        "Error of mag. Added by lc_discovery: 1.0857 / SNR_tot (guide 6.5); empty where mag is empty", ~np.isfinite(mag_err))
    add("mag_limit", mag_limit, LIMIT_UCD, "mag",
        f"Limiting magnitude where the star is too faint, AB. Added by lc_discovery: upper limit of guide section 6.5, item 3, zpdiff - 2.5*log10(SNU * Fluxunc_tot) "
        f"with SNU = {config.SNU:g} (guide 6.4): the star is fainter than this. Given only where SNR_tot <= "
        f"{config.SNT:g} in a measurement with a reference-image source within 1 arcsec, so exactly where mag is "
        "empty for that reason; AB, as mag", ~np.isfinite(mag_limit))
    for column, error, ztf_column, ztf_error, kind in DIFFERENCE_FLUXES:
        flux, flux_err = difference_flux_jy(rows, ztf_column, ztf_error, _BANDS[code].zp_flux_jy)
        add(column, flux, "phot.flux;arith.diff;em.opt", "Jy",
            f"Flux change since the reference image, {kind}. Added by lc_discovery: {ztf_column} * 3631 Jy * 10**(-0.4*zpdiff), the {kind} difference flux on "
            "one zero point (guide 6.6, eq. 9); empty where there is no measurement", ~np.isfinite(flux))
        add(error, flux_err, "stat.error;phot.flux", "Jy",
            f"Error of {column}. Added by lc_discovery: {ztf_error} * 3631 Jy * 10**(-0.4*zpdiff) (guide 6.6, eq. 10); empty where "
            "there is no measurement", ~np.isfinite(flux_err))
    add("quality_flag", quality_flag(rows, mag), "meta.code.qual", None,
        "Quality flag, 0 = good. Added by lc_discovery, not by ZTF: 0 = all checks passed, otherwise the sum of: "
        + "; ".join(f"{value} {rule}" for value, rule in CHECKS))
    for name in rows.colnames:
        if name in ("jd", "filter"):
            continue
        unit, text = _unit_and_text(result.descriptions.get(name, name))
        values = np.asarray(rows[name])
        mask = None
        if name in MEASURED:
            mask = values == config.NO_VALUE
            if mask.any():
                text += f". Empty where ZFPS wrote {config.NO_VALUE:.0f} (no measurement)"
        add(name, values, UCDS[name], unit, f"ZFPS: {text}", mask)
    return table


def _parameters(request: ForcedRequest, result: ZfpsResult, name: str) -> list[dict]:
    """Writes the request as PARAMs: what ZTF says it measured, and what the caller gave."""
    position = request.position

    def number(name_, value, ucd, unit, description):
        entry = {"name": name_, "value": value, "datatype": "double", "unit": unit, "description": description}
        return entry | ({"ucd": ucd} if ucd else {})

    moved = (" It is the given position moved by its proper motion to the middle of the requested time, "
             "because ZTF applies no proper motion." if position.has_proper_motion else "")
    params = [
        {"name": "object_name", "value": name, "ucd": "meta.id;meta.main",
         "description": "Name given by the user." if position.object_name
         else "Made of the position; the user gave no name."},
        number("ra", result.header["input R.A."], "pos.eq.ra;meta.main", "deg",
               "Right ascension that ZTF measured (header of the result file)." + moved),
        number("dec", result.header["input Dec."], "pos.eq.dec;meta.main", "deg",
               "Declination that ZTF measured (header of the result file)."),
        number("given_ra", position.ra_deg, "pos.eq.ra", "deg", "Right ascension given by the user."),
        number("given_dec", position.dec_deg, "pos.eq.dec", "deg", "Declination given by the user."),
    ]
    if position.has_proper_motion:
        params += [
            number("pmra", position.pm_ra_masyr, "pos.pm;pos.eq.ra", "mas/yr",
                   "Proper motion in RA given by the user, with the cos(Dec) factor."),
            number("pmdec", position.pm_dec_masyr, "pos.pm;pos.eq.dec", "mas/yr",
                   "Proper motion in Dec given by the user."),
        ]
    if position.epoch is not None:
        params.append(number("position_epoch", position.epoch, None, "yr",
                             "Epoch of given_ra and given_dec, Julian year."))
    params.append({"name": "position_origin", "value": position.origin or "not given by the user",
                   "ucd": "meta.note", "description": "Where the given position and proper motion come from."})
    for key, param, ucd in (("JD start", "ztf_requested_jd_start", "time.start"),
                            ("JD end", "ztf_requested_jd_end", "time.end")):
        if key in result.header:
            params.append(number(param, result.header[key], ucd, "d",
                                 f"Requested {key} as the header of the result file gives it."))
    if request.time_start_mjd is not None:
        params.append(number("requested_mjd_min", request.time_start_mjd, "time.start", "d",
                             "Earliest MJD asked for by the user."))
    if request.time_end_mjd is not None:
        params.append(number("requested_mjd_max", request.time_end_mjd, "time.end", "d",
                             "Latest MJD asked for by the user."))
    return params


def _description(code: str, rows: Table, table: Table, name: str, request_id: str) -> str:
    """Writes the warnings and the explanation of the table."""
    total = len(rows)
    passed = int(np.count_nonzero(table["quality_flag"] == 0))
    text = (
        f"WARNING: all {total} epochs are kept; check quality_flag before use (0 = passed all checks: {passed} of "
        f"{total}). It is a decision of lc_discovery, not a ZTF product. "
    )
    combos = Counter(zip(rows["field"].tolist(), rows["ccdid"].tolist(), rows["qid"].tolist(), rows["rfid"].tolist()))
    if len(combos) > 1:
        text += (
            f"WARNING: the epochs come from {len(combos)} combinations of field, CCD quadrant and reference image ("
            + "; ".join(f"{f}/{c}/{q}/{r}: {k}" for (f, c, q, r), k in combos.most_common())
            + "). Each has its own reference image and baseline, so the light curve can jump between them (guide "
            "section 6). Use field, ccdid, qid and rfid. "
        )
    text += (
        f"ZTF {_BANDS[code].filter_name[-1]} light curve of {name}: ZTF forced photometry on difference images at "
        f"the given position, job {request_id} of the ZTF Forced-Photometry Service ({config.PORTAL_URL}). "
        "forcediffimflux is the flux on the difference image (science minus reference image), in DN with the zero "
        "point zpdiff of each row; it has no PHOTCAL group, because its zero point changes from row to row. "
        "diff_flux and diff_flux_ap are forcediffimflux and forcediffimfluxap in Jy on one zero point, each with "
        "a PHOTCAL group. mag adds the flux of the star in the reference image (nearestrefmag); where it is too "
        "faint, mag_limit gives the upper limit instead. The PSF-fit and aperture difference fluxes "
        "differ by a few percent, depending on the filter; which one is on the scale of nearestrefmag is not "
        "documented."
    )
    return text


def issue_votable(code: str, result: ZfpsResult, request: ForcedRequest, request_id: str,
                  notes: tuple[str, ...] = ()) -> ForcedLightCurve:
    """Writes the light curve of one filter.

    Args:
        code (str): Filter of the file (``ZTF_g``, ``ZTF_r`` or ``ZTF_i``).
        result (ZfpsResult): The whole result file.
        request (ForcedRequest): What was asked for.
        request_id (str): Job number of ZTF.
        notes (tuple[str, ...]): Sentences for the end of the table description.

    Returns:
        ForcedLightCurve: Filter name, number of points and VOTable.
    """
    rows = result.rows[result.rows["filter"] == code]
    position = request.position
    name = position.object_name or f"ZTF {position.ra_deg:.5f} {position.dec_deg:+.5f}"
    table = _build_table(code, result, rows)
    measurement = Measurement(
        {"hjd": "time.epoch;meta.main", "jd": "time.start", "mag": "phot.mag", "mag_err": "stat.error;phot.mag",
         "quality_flag": "meta.code.qual", **{flag: "meta.code.qual" for flag in FLAGS},
         "mag_limit": LIMIT_UCD, **{column: UCDS[column] for column in ANCILLARY}},
        description="One value, mag. hjd (the main time) is the heliocentric middle of the exposure, jd its "
        "topocentric start. Flags: quality_flag (a decision of lc_discovery), " + ", ".join(FLAGS)
        + " (of ZTF). Ancillary, not values: mag_limit (the upper limit where mag is empty), "
        + ", ".join(ANCILLARY) + ".",
    )
    differences = [
        Measurement(
            {"hjd": "time.epoch;meta.main", "jd": "time.start", column: "phot.flux", error: "stat.error;phot.flux",
             "quality_flag": "meta.code.qual", **{flag: "meta.code.qual" for flag in FLAGS},
             **({"aperturecorr": UCDS["aperturecorr"]} if kind == "aperture" else {})},
            description=f"One value, {column}, the {kind} difference flux in Jy. Times and flags as for mag."
            + (" Ancillary: aperturecorr." if kind == "aperture" else ""),
        )
        for column, error, _, _, kind in DIFFERENCE_FLUXES
    ]
    description = _description(code, rows, table, name, request_id)
    if notes:
        description += " " + " ".join(notes)
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer, table, f"{name} ZTF forced photometry {_BANDS[code].filter_name}",
        refposition="HELIOCENTER", timescale="UTC", timeorigin=0.0, binary=False,
        time_systems={"jd": TimeSys(refposition="TOPOCENTER", timeorigin=0.0, timescale="UTC")},
        calibrations={"mag": [_calibration(code)],
                      **{column: [_difference_calibration(code, column, ztf_column, kind)]
                         for column, _, ztf_column, _, kind in DIFFERENCE_FLUXES}},
        measurements=[measurement, *differences],
        infos=[
            {"name": "quality_flag", "value": "; ".join(f"{value}: {rule}" for value, rule in CHECKS),
             "content": "A decision of lc_discovery, not a ZTF product; no epoch is removed. Values 1 to 4 are the "
             "quality filtering of guide section 6.1, values 8 and 16 the procstatus codes of guide Table 1."},
            {"name": "citation", "value": config.CITATION},
        ],
        table_params=_parameters(request, result, name),
        table_description=description,
    )
    return ForcedLightCurve(filter_name=_BANDS[code].filter_name, n_points=len(rows), votable=buffer.getvalue())
