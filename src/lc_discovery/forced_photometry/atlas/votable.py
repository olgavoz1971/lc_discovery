"""VOTable of one ATLAS light curve: one filter of one task.

All points and all values of ATLAS are issued. Changed: some column names, and the magnitude
is empty where the flux is not positive. Added: ``quality_flag``.
"""

from __future__ import annotations

import io

import numpy as np
from astropy.table import MaskedColumn, Table
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.forced_photometry.atlas import config
from lc_discovery.forced_photometry.atlas.table import CHECKS, quality_flag
from lc_discovery.forced_photometry.base import ForcedLightCurve, ForcedRequest

_CITATION = (
    "Tonry et al. 2018, PASP 130, 064505; Heinze et al. 2018, AJ 156, 241 (variable stars); "
    "Smith et al. 2020, PASP 132, 085002 (transients); Shingles et al. 2021, TNSAN 2021-7 "
    "(this service)"
)


# The measure group (proposal 3.2): flux and mag are one value (m = -2.5 log10(uJy) + 23.9).
# mjd is the start of the exposure: its role is time.start, its column UCD stays time.epoch
# (the column that the TIMESYS refers to). quality_flag (ours) is the flag; the other
# members are ancillary. ra, dec, x, y and obs are not members.
_ANCILLARY = ("err_code", "chi_n", "mag5sig", "sky", "maj", "min", "phi", "apfit")
_MEASUREMENT_NOTE = (
    "One value, given as flux and as mag. mjd is the start of the exposure. quality_flag is a "
    "decision of lc_discovery. err_code, chi_n, mag5sig, sky, maj, min, phi and apfit are "
    "ancillary, not values."
)


def _measurement(table: Table) -> Measurement:
    """Builds the one measure group of the issued table."""
    members = {"mjd": "time.start", "flux": "phot.flux", "flux_err": "stat.error;phot.flux",
               "mag": "phot.mag", "mag_err": "stat.error;phot.mag", "quality_flag": "meta.code.qual"}
    members.update({name: table[name].meta["ucd"] for name in _ANCILLARY})
    return Measurement(members, description=_MEASUREMENT_NOTE)


def filter_of(code: str) -> config.AtlasFilter:
    """Returns what is known about a filter.

    Args:
        code (str): Letter in the column ``F`` of ATLAS.

    Returns:
        AtlasFilter: Without an identifier when this package does not know the letter.
    """
    return config.FILTERS.get(code) or config.AtlasFilter(code)


def _is_difference(request: ForcedRequest) -> bool:
    """bool: True when the photometry is on difference images."""
    return request.options["image_type"] == "difference"


def _calibration(code: str, difference: bool) -> PhotDM:
    """Builds the calibration shared by the magnitude and the flux (values only).

    Args:
        code (str): Filter letter of ATLAS.
        difference (bool): Photometry on difference images.

    Returns:
        PhotDM: AB, 3631 Jy; identifier and wavelength only where SVO has the filter.
    """
    band = filter_of(code)
    text = (
        "Photometry on the difference image: flux on the image minus the flux in the ATLAS all-sky "
        "reference (the wallpaper), not against comparison stars. "
        if difference
        else "Photometry on the original (reduced) image: total flux. "
    )
    text += (
        f"ATLAS states AB magnitudes and m = -2.5*log10(uJy) + 23.9 ({config.RESULT_PAGE}), which is "
        "3631 Jy for magnitude 0 within 0.0001 mag. The zero point of each image comes from stars of "
        "ATLAS Refcat2 (Tonry et al. 2018, ApJ 867, 105). "
    )
    if band.identifier:
        text += (
            "The filter identifier and the effective wavelength are from the SVO Filter Profile "
            "Service, which has the ATLAS filters."
        )
    elif code == "H":
        text += (
            "No filter identifier and no wavelength: ATLAS only calls it a narrow band H-alpha filter "
            f"({config.FAQ_PAGE}), and the SVO service does not have it."
        )
    else:
        text += f"No filter identifier and no wavelength: lc_discovery does not know the ATLAS filter {code}."
    return PhotDM(
        photcal=PhotCal(
            zp_flux=config.ZERO_POINT_JY,
            zp_flux_unit="Jy",
            zp_mag=0.0,
            zp_mag_unit="mag",
            mag_sys=config.MAG_SYS,
            description=text,
        ),
        photometry_filter=PhotometryFilter(
            filter_id=band.identifier,
            name=f"ATLAS {band.name}",
            spectral_location=band.wavelength_m,
            spectral_location_unit="m" if band.wavelength_m else None,
        ),
    )


def _build_table(rows: Table, difference: bool) -> Table:
    """Builds the issued columns with UCDs and descriptions.

    Args:
        rows (astropy.table.Table): Rows of one filter from ``parse_result``.
        difference (bool): Photometry on difference images.

    Returns:
        astropy.table.Table: The same rows in the same order.
    """
    table = Table()
    no_magnitude = ~(np.asarray(rows["uJy"]) > 0)
    kind = ";arith.diff" if difference else ""

    def add(name, values, ucd, description, unit=None, mask=None):
        table[name] = MaskedColumn(
            np.asarray(values), mask=mask, unit=unit, description=description, meta={"ucd": ucd}
        )

    add("mjd", rows["MJD"], "time.epoch",
        "Modified Julian Date of the START of the 30 s exposure; the middle is 15 s later. Not corrected "
        "to the Solar System barycentre", "d")
    add("mag", rows["m"], f"phot.mag;em.opt{kind}",
        ("AB magnitude of the positive excess flux above the wallpaper reference, not of the star"
         if difference else "AB magnitude")
        + ". Empty where flux is zero or negative: ATLAS writes the magnitude of the absolute flux there "
        "with a minus sign. Not meaningful where flux is below about 3 flux_err", "mag", no_magnitude)
    add("mag_err", rows["dm"], "stat.error;phot.mag;em.opt", "Error of mag; empty where mag is empty",
        "mag", no_magnitude)
    add("flux", rows["uJy"], f"phot.flux;em.opt{kind}",
        "Forced PSF photometry: "
        + ("flux on the image minus the flux in the wallpaper reference; can be negative" if difference
           else "total flux on the original image"), "uJy")
    add("flux_err", rows["duJy"], "stat.error;phot.flux;em.opt", "Error of flux", "uJy")
    add("chi_n", rows["chi/N"], "stat.fit.chi2",
        "Reduced chi^2 of the PSF fit (chi/N). Large values mean a failed fit, for example of a "
        "saturated star")
    add("err_code", rows["err"].astype(int), "meta.code.error",
        "Error code of the photometry program tphot (ATLAS column err); normally 0")
    add("quality_flag", quality_flag(rows), "meta.code.qual",
        "Added by lc_discovery, not by ATLAS: 0 = all checks passed, otherwise the sum of the failed "
        "checks: 1 large flux_err, 2 err_code not 0, 4 near the detector edge, 8 unusual PSF size, 16 "
        "unusual aperture correction, 32 shallow image or bright sky, 64 failed PSF fit. The exact rules "
        "are in the INFO quality_flag")
    add("mag5sig", rows["mag5sig"], "instr.sensitivity;phot.mag",
        "5-sigma limiting magnitude of the image (the detection threshold, not a value)", "mag")
    add("sky", rows["Sky"], "instr.skyLevel", "Sky brightness, magnitude in 1 square arcsec", "mag")
    add("ra", rows["RA"], "pos.eq.ra", "Right ascension at which ATLAS measured this image", "deg")
    add("dec", rows["Dec"], "pos.eq.dec", "Declination at which ATLAS measured this image", "deg")
    add("x", rows["x"], "pos.cartesian.x;instr.det", "Detector x of the position", "pix")
    add("y", rows["y"], "pos.cartesian.y;instr.det", "Detector y of the position", "pix")
    add("maj", rows["maj"], "instr.det.psf;phys.angSize.smajAxis",
        "PSF major axis, pixels of 1.86 arcsec", "pix")
    add("min", rows["min"], "instr.det.psf;phys.angSize.sminAxis",
        "PSF minor axis, pixels of 1.86 arcsec", "pix")
    add("phi", rows["phi"], "pos.posAng;instr.det.psf",
        "Orientation of the PSF, counter-clockwise from the CCD x axis", "deg")
    add("apfit", rows["apfit"], "arith.factor", "Aperture correction required by tphot", "mag")
    add("obs", rows["Obs"], "meta.id;obs", "ATLAS image that was measured")
    return table


def _warnings(code: str, rows: Table, table: Table, request: ForcedRequest) -> tuple[str, str]:
    """Writes what the user has to know before using the data.

    Args:
        code (str): Filter letter.
        rows (astropy.table.Table): Rows of ATLAS.
        table (astropy.table.Table): The issued table.
        request (ForcedRequest): What was asked for.

    Returns:
        tuple[str, str]: Text for the beginning of the description, and text for its end.
    """
    total = len(rows)
    passed = int(np.count_nonzero(table["quality_flag"] == 0))
    failed_fits = int(np.count_nonzero(~(np.asarray(rows["chi/N"]) < 100)))
    no_magnitude = int(np.count_nonzero(table["mag"].mask))
    first = (
        f"WARNING: all {total} points are kept, including bad ones; check quality_flag before use. It is "
        "a decision of lc_discovery, not an ATLAS product: 0 = passed all checks "
        f"({passed} of {total} points). "
    )
    if failed_fits * 2 > total:
        first += (
            f"WARNING: the PSF fit fails (chi_n not below 100) for {failed_fits} of {total} points. The "
            "star is probably too bright for ATLAS (saturated); its magnitudes and errors are not "
            "reliable. "
        )
    if code == "H":
        first += (
            "The check for shallow images (32) was made for the broad filters and can reject good "
            "H-alpha points. "
        )
    rest = [f"Points with zero or negative flux, without a magnitude: {no_magnitude}."]
    if 0 < failed_fits * 2 <= total:
        rest.append(f"The PSF fit fails (chi_n not below 100) for {failed_fits} points.")
    if not request.position.has_proper_motion:
        rest.append(
            "No proper motion was given: ATLAS measured the same fixed position in every image. A star "
            "that moves fast leaves it slowly, which can look like fading."
        )
    rest.append(
        "Times are not barycentric; the correction is up to about 8 minutes and matters for short periods."
    )
    if _is_difference(request):
        rest.append(
            "The wallpaper reference is rebuilt about once a year; the ATLAS FAQ names changes near "
            "MJD 58417 and 58882 and a c and o replacement on 2026-12-17 19:45 UTC. The flux can jump there."
        )
    return first, " ".join(rest)


def _parameters(request: ForcedRequest, name: str) -> list[dict]:
    """Writes the request as PARAMs.

    Args:
        request (ForcedRequest): What was asked for.
        name (str): Name of the object in the file.

    Returns:
        list[dict]: PARAMs of the table. What the caller did not give is named or left out.
    """
    position = request.position

    def number(name_, value, ucd, unit, description):
        entry = {"name": name_, "value": value, "datatype": "double", "unit": unit,
                 "description": description}
        return entry | ({"ucd": ucd} if ucd else {})

    params = [
        {"name": "object_name", "value": name, "ucd": "meta.id;meta.main",
         "description": "Name given by the user." if position.object_name
         else "Made of the position; the user gave no name."},
        number("ra", position.ra_deg, "pos.eq.ra;meta.main", "deg", "Right ascension sent to ATLAS."),
        number("dec", position.dec_deg, "pos.eq.dec;meta.main", "deg", "Declination sent to ATLAS."),
    ]
    if position.has_proper_motion:
        params += [
            number("pmra", position.pm_ra_masyr, "pos.pm;pos.eq.ra", "mas/yr",
                   "Proper motion in RA sent to ATLAS, with the cos(Dec) factor."),
            number("pmdec", position.pm_dec_masyr, "pos.pm;pos.eq.dec", "mas/yr",
                   "Proper motion in Dec sent to ATLAS."),
        ]
    if position.epoch is not None:
        params.append(number("position_epoch", position.epoch, None, "yr",
                             "Epoch of ra and dec, Julian year."))
    params += [
        {"name": "position_origin", "value": position.origin or "not given by the user",
         "ucd": "meta.note", "description": "Where the position and proper motion come from."},
        {"name": "image_type", "value": request.options["image_type"], "ucd": "meta.code",
         "description": "Images chosen for the photometry."},
    ]
    if request.time_start_mjd is not None:
        params.append(number("requested_mjd_min", request.time_start_mjd, "time.start", "d",
                             "Earliest MJD asked for."))
    if request.time_end_mjd is not None:
        params.append(number("requested_mjd_max", request.time_end_mjd, "time.end", "d",
                             "Latest MJD asked for."))
    return params


def issue_votable(code: str, rows: Table, request: ForcedRequest) -> ForcedLightCurve:
    """Writes the light curve of one filter.

    Args:
        code (str): Filter letter of ATLAS.
        rows (astropy.table.Table): The rows of this filter from ``parse_result``.
        request (ForcedRequest): What was asked for.

    Returns:
        ForcedLightCurve: Filter name, number of points and VOTable.
    """
    difference = _is_difference(request)
    position = request.position
    name = position.object_name or f"ATLAS {position.ra_deg:.5f} {position.dec_deg:+.5f}"
    band = filter_of(code).name
    table = _build_table(rows, difference)
    calibration = _calibration(code, difference)
    first, rest = _warnings(code, rows, table, request)
    period = "the whole history" if request.time_start_mjd is None else "the requested time"
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        table,
        f"{name} ATLAS {band}",
        refposition="TOPOCENTER",
        timescale=None,
        timeorigin=config.MJD_ORIGIN,
        binary=False,
        calibrations={"mag": [calibration], "flux": [calibration]},
        measurements=[_measurement(table)],
        infos=[
            {"name": "quality_flag", "value": "; ".join(f"{bit}: not ({rule})" for bit, rule, _ in CHECKS),
             "content": "A decision of lc_discovery, not an ATLAS product: two published rules are combined "
             "in one flag, and no point is removed. Values 1 to 32 are the parts of the cleaning recipe "
             f"recommended by ATLAS ({config.FAQ_PAGE}). Value 64 is the limit that lcserver "
             "(https://github.com/karpov-sv/lcserver) uses to drop failed fits of saturated stars. Zero or "
             "negative flux is not flagged: it can be a real measurement of a faint star."},
            {"name": "time_scale", "value": "unknown",
             "content": "ATLAS does not name the time scale of MJD."},
            {"name": "citation", "value": _CITATION},
        ],
        table_params=_parameters(request, name),
        table_description=(
            f"{first}ATLAS {band} light curve of {name}, {period}: ATLAS forced photometry on "
            f"{'difference' if difference else 'original (reduced)'} images, which measures the given "
            f"position in every image. Source: {config.BASE_URL}/. {rest}"
        ),
    )
    return ForcedLightCurve(filter_name=band, n_points=len(rows), votable=buffer.getvalue())
