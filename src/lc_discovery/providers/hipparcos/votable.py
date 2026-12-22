"""VOTable of one Hipparcos light curve.

The values and the number of rows are those of the archive. Added here: ``is_accepted``,
calculated from the flag.
"""

from __future__ import annotations

import io
import logging

import numpy as np
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.providers.hipparcos import config
from lc_discovery.providers.hipparcos.lightcurve import HipLightcurve

logger = logging.getLogger(__name__)

_COOSYS_ID = "system"
# The measure group (proposal 3.2). flag is the archive's quality flag (HT4); is_accepted,
# derived by lc_discovery from flag, is a second flag (proposal 3.2 allows several).
_MEASUREMENT = Measurement(
    {"time": "time.epoch", "mag": "phot.mag", "mag_err": "stat.error;phot.mag",
     "flag": "meta.code.qual", "is_accepted": "meta.code.qual"},
    description=(
        "Two quality flags: flag is the archive's (HT4); is_accepted is calculated by "
        "lc_discovery from flag."
    ),
)


def _calibration() -> PhotDM:
    """Builds the calibration of ``mag`` (a PHOTCAL group lists values only)."""
    return PhotDM(
        photcal=PhotCal(
            zp_flux=config.FILTER_ZP_FLUX_JY,
            zp_flux_unit="Jy",
            zp_mag=0.0,
            zp_mag_unit="mag",
            mag_sys=config.MAG_SYS,
            description=(
                "Calibration of mag. The zero point in Jy is a choice of lc_discovery, "
                "the archive gives none: filter Hipparcos/Hipparcos.Hp of the SVO Filter Profile "
                "Service, Vega system. The Hipparcos Catalogue, Volume 1, Section 1.3, defines the "
                f"magnitudes by: Hp = 0 for V = 0 and B-V = 0 ({config.CATALOGUE_PAGE_URL} )."
            ),
        ),
        photometry_filter=PhotometryFilter(
            filter_id=config.FILTER_IDENTIFIER,
            name=config.FILTER_NAME,
            spectral_location=config.FILTER_EFFECTIVE_WAVELENGTH_M,
            spectral_location_unit="m",
        ),
    )


def data_warnings(curve: HipLightcurve) -> str:
    """Writes the warnings for one light curve.

    Args:
        curve (HipLightcurve): Light curve.

    Returns:
        str: Text for the file.
    """
    header = curve.header
    accepted = int(np.count_nonzero(curve.table["is_accepted"]))
    bits = ", ".join(map(str, curve.rejected_bits))
    parts = [
        "Please check the data before use.",
        f"Suspicious transits: no row was removed. is_accepted is 1 for {accepted} of "
        f"{header.n_total} rows. The archive gives only the number of accepted transits "
        f"({header.n_accepted}); lc_discovery marks them by its rule: none of the flag bits {bits} "
        "is set (Volume 1, Section 2.5, Field HH5).",
    ]
    if config.DOUBLE_STAR_FLAG_BIT not in curve.rejected_bits:
        parts.append(
            "Bit 4 (possible interfering object) is accepted here, as for some double stars in the "
            "catalogue, because only then the number agrees. The companion can disturb these rows."
        )
    if not curve.count_agrees:
        parts.append(
            "WARNING: the two numbers differ, so is_accepted is not the archive's own selection."
        )
    parts.append(
        "Bit 6 (flag 64) marks disturbed transits too. The catalogue accepted them, although "
        "ideally they should have been excluded (same section)."
    )
    if header.component in config.COMBINED_PHOTOMETRY:
        parts.append(config.COMBINED_PHOTOMETRY[header.component])
    elif header.component:
        parts.append(
            f"The photometry is of component {header.component} of a double or multiple system."
        )
    if header.variability == "R":
        parts.append(
            "The V-I colour index used for the reduction was found to be wrong, so the magnitudes "
            "can have a false trend with time. The archive did not correct it."
        )
    return " ".join(parts)


def _set_column(table, name: str, ucd: str, description: str, unit: str | None = None) -> None:
    """Declares one column."""
    column = table[name]
    column.unit = unit
    column.description = description
    column.meta["ucd"] = ucd


def issue_votable(curve: HipLightcurve, position: tuple[float, float] | None) -> bytes:
    """Writes the light curve as a VOTable.

    Args:
        curve (HipLightcurve): Light curve from ``lightcurve.fetch_lightcurve``.
        position (tuple[float, float], optional): Right ascension and declination, J1991.25.

    Returns:
        bytes: VOTable document.
    """
    header = curve.header
    name = f"HIP {header.hip}"
    table = curve.table["time", "mag", "mag_err", "is_accepted", "flag"]
    _set_column(table, "time", "time.epoch",
                "Time of the transit (archive field HT1): barycentric Julian Date in Terrestrial "
                "Time, minus 2 440 000.0. The TIMESYS element declares this offset", "d")
    _set_column(table, "mag", "phot.mag;em.opt",
                "Calibrated Hp magnitude of the transit (HT2), from the unmodulated part of the "
                "signal", "mag")
    _set_column(table, "mag_err", "stat.error;phot.mag;em.opt",
                "Estimated standard error of mag (HT3)", "mag")
    _set_column(table, "is_accepted", "meta.code",
                "1 = photometrically accepted transit, 0 = suspicious. Calculated by lc_discovery "
                f"from flag: 0 when any of the bits {', '.join(map(str, curve.rejected_bits))} is set")
    _set_column(table, "flag", "meta.code.qual",
                "Quality flag (HT4), a sum of: 1 = data of the NDAC consortium only; 2 = data of "
                "the FAST consortium only; 4 = not used; 8 = very high background (the data may be "
                "reliable for stars brighter than 10 mag); 16 = possible interfering object in "
                "either field of view; 32 = FAST quality flag set; 64 = perturbed for other "
                "identified reasons; 128 = observed during Sun-pointing; 256 = significant "
                "difference between FAST and NDAC data. 0 = considered reliable "
                "(Volume 1, Table 2.5.2)")

    warnings = data_warnings(curve)
    params = [
        {"name": "object_name", "value": name, "ucd": "meta.id;meta.main",
         "description": "Number of the star in the Hipparcos Catalogue."},
    ]  # fmt: skip
    if position is not None:
        params += [
            {"name": key, "value": value, "datatype": "double", "unit": "deg", "ucd": ucd,
             "ref": _COOSYS_ID, "description": f"{text} (ICRS) at the epoch J1991.25."}
            for key, value, ucd, text in (
                ("ra", position[0], "pos.eq.ra;meta.main", "Right ascension"),
                ("dec", position[1], "pos.eq.dec;meta.main", "Declination"),
            )
        ]  # fmt: skip
    if header.mag is not None:
        params.append(
            {"name": "hp_median", "value": header.mag, "datatype": "double", "unit": "mag",
             "ucd": "phot.mag;em.opt;stat.median",
             "description": "Median Hp magnitude of the accepted transits, from the archive (HH6)."}
        )  # fmt: skip
    if header.v_i is not None:
        params.append(
            {"name": "v_i", "value": header.v_i, "datatype": "double", "unit": "mag",
             "ucd": "phot.color;em.opt.V;em.opt.I",
             "description": "V-I colour index used for the photometric reduction (HH3). It is not "
                            "necessarily the best value for the star."}
        )  # fmt: skip
    if header.component:
        params.append(
            {"name": "component", "value": header.component, "ucd": "meta.code.multip",
             "description": "What the photometry refers to (HH2): A, B, ... = this component of a "
                            "double or multiple system; * = combined light of a double system; "
                            "- = combined light of a multiple system."}
        )  # fmt: skip
    if header.variability:
        params.append(
            {"name": "variability_type", "value": header.variability, "ucd": "meta.code.class;src.var",
             "description": "Type of variability (HH12): "
                            + "; ".join(f"{key} = {text}" for key, text in config.VARIABILITY_TYPES.items())
                            + ". D does not necessarily mean a variable star."}
        )  # fmt: skip
    folding = ""
    if header.period is not None or header.epoch is not None:
        folding = (
            "The parameters period and epoch are from the archive (HH10, HH11), where it gives them. "
            "epoch is in general the first zero phase after JD(TT) 2 448 500.0: the maximum of light, "
            "but the primary minimum for eclipsing binaries and RV Tau stars (Volume 1, Field P13). It "
            "is in the same time system as the column time, also minus 2 440 000.0. "
        )
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        table,
        f"{name} {config.FILTER_NAME}",
        refposition=config.REFPOSITION,
        timescale=config.TIMESCALE,
        timeorigin=config.TIMEORIGIN,
        binary=False,
        period=header.period,
        epoch=header.epoch,
        coosys_id=_COOSYS_ID,
        coosys_system="ICRS" if position is not None else None,
        coosys_epoch="J1991.25" if position is not None else None,
        calibrations={"mag": [_calibration()]},
        measurements=[_MEASUREMENT],
        infos=[
            {"name": "data_warnings", "value": warnings},
            {"name": "source", "value": f"{config.LIGHTCURVE_URL}?hipepId={header.hip}", "ucd": "meta.ref.url",
             "content": "Page of the archive with this light curve"},
            {"name": "documentation", "value": config.VOLUME_1_URL, "ucd": "meta.ref.url",
             "content": "The Hipparcos and Tycho Catalogues, Volume 1; the light curves: Section 2.5"},
            {"name": "citation", "value": "1997ESASP1200.....E",
             "content": "ESA 1997, The Hipparcos and Tycho Catalogues, SP-1200"},
        ],
        table_params=params,
        table_description=(
            f"Light curve of {name} from Hipparcos, ESA's astrometry satellite, in its broad optical "
            "band Hp, November 1989 to March 1993. Source: the Hipparcos Epoch Photometry Annex, "
            f"{config.SEARCH_PAGE_URL} , described in The Hipparcos and Tycho "
            f"Catalogues (ESA SP-1200), Volume 1, Section 2.5, {config.CATALOGUE_PAGE_URL} . "
            "One row is the photometry of one transit of the star across the field of view. The main "
            f"columns are mag and mag_err. {folding}{warnings}"
        ),
    )  # fmt: skip
    logger.info("%s issued %s rows=%s", config.DISPLAY_NAME, name, len(table))
    return buffer.getvalue()
