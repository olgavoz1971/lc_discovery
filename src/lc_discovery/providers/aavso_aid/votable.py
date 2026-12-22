"""Issues one AAVSO band light curve as a VOTable, through ``volightcurve``.

All 27 columns of the ``api.delim`` answer are kept, with the archive names and order.
Nothing is converted: ``JD`` stays the submitted Julian Date (TIMESYS timescale and
refposition ``UNKNOWN``), magnitudes stay as reported, and no row is dropped. The texts of
the column descriptions are in ``COLUMN_SPECS``; see docs/providers/aavso_aid.md, section 3.
"""

from __future__ import annotations

import io
import logging
from dataclasses import dataclass
from datetime import datetime, timezone

import numpy as np
from astropy.table import MaskedColumn, Table
from volightcurve import Measurement, PhotCal, PhotDM, PhotometryFilter, write_vo_lightcurve

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.providers.aavso_aid import config

logger = logging.getLogger(__name__)

_MISSING_NUMBER_TEXTS = {"", "None"}  # both occur in api.delim answers for a missing value


@dataclass(frozen=True)
class ColumnSpec:
    """How one archive column is issued.

    Attributes:
        kind: ``double``, ``short`` or ``text``.
        description: FIELD description.
        ucd: UCD, or ``""`` for none.
        unit: Unit, or ``""`` for none.
        required: For numeric columns: a value that is not a number is a format error. When
            False, such a column is issued as text instead and its description says why.
    """

    kind: str
    description: str
    ucd: str = ""
    unit: str = ""
    required: bool = False


TIME_DESCRIPTION = (
    "Julian Date as submitted by the observer. AAVSO states no time scale and no reference "
    "position, and an observer may have submitted a heliocentric JD without any mark in the "
    "data, so times from different observers may differ by up to about 8.3 min. Not converted."
)

COLUMN_SPECS: dict[str, ColumnSpec] = {
    "JD": ColumnSpec("double", TIME_DESCRIPTION, "time.epoch", "d", required=True),
    "mag": ColumnSpec(
        "double",
        "Magnitude as reported by the observer. When fainterThan is 1 the star was fainter "
        "than this value (an upper limit).",
        "phot.mag",
        "mag",
        required=True,
    ),
    "uncert": ColumnSpec(
        "double",
        "Uncertainty of mag as reported by the observer; empty when not given.",
        "stat.error;phot.mag",
        "mag",
    ),
    "band": ColumnSpec("text", "AAVSO band short name (see PARAM band_description).", "instr.filter"),
    "by": ColumnSpec(
        "text",
        "AAVSO observer code. The AAVSO Data Usage Guidelines ask to acknowledge the observers; "
        "contact aavso@aavso.org with these codes.",
        "meta.id",
    ),
    "comCode": ColumnSpec("text", "AAVSO comment code(s) of the observation (TO CONFIRM)."),
    "compStar1": ColumnSpec("text", "Comparison star (label or AUID) as submitted."),
    "compStar2": ColumnSpec("text", "Second comparison star or check star as submitted (TO CONFIRM)."),
    "charts": ColumnSpec("text", "Chart identifier used by the observer."),
    "comment": ColumnSpec("text", "Free-text comment of the observer."),
    "transformed": ColumnSpec(
        "short",
        "1 when the magnitude was transformed to the standard system, 0 when not; empty when "
        "not given.",
        "meta.code",
    ),
    "airmass": ColumnSpec("double", "Airmass as reported; empty when not given.", "obs.airMass"),
    "val": ColumnSpec(
        "text",
        "AAVSO validation flag of the observation (values seen: V, Z, T; meanings TO CONFIRM).",
        "meta.code.qual",
    ),
    "cmag": ColumnSpec(
        "double",
        "Magnitude of the comparison star as submitted (instrumental or standard: TO CONFIRM). "
        "Not the target's photometry.",
        "",
        "mag",
    ),
    "kmag": ColumnSpec(
        "double",
        "Magnitude of the check star as submitted (instrumental or standard: TO CONFIRM). "
        "Not the target's photometry.",
        "",
        "mag",
    ),
    "starName": ColumnSpec("text", "Star name as submitted by the observer (spelling varies)."),
    "obsAffil": ColumnSpec("text", "Organisation the observation came through (for example AAVSO, BAA-VSS)."),
    "mtype": ColumnSpec("text", "Magnitude type as submitted (for example STD; meanings TO CONFIRM)."),
    "adsRef": ColumnSpec("text", "Bibliographic reference of the observation, when given (TO CONFIRM)."),
    "digitizer": ColumnSpec("text", "Who digitised the observation, for archival data (TO CONFIRM)."),
    "credit": ColumnSpec("text", "Organisation credited for the observation, when given (TO CONFIRM)."),
    "obsID": ColumnSpec("text", "AAVSO identifier of the observation.", "meta.id"),
    "fainterThan": ColumnSpec(
        "short",
        "1 when mag is an upper limit (the star was fainter), 0 otherwise. UCD "
        "meta.code.error;phot.mag (limit flag of a magnitude, UCD list 1.6), a choice of lc_discovery.",
        "meta.code.error;phot.mag",
    ),
    "obsType": ColumnSpec(
        "text", "Observation type (values seen: CCD, Visual, DSLR, PTG, PEP, VISDIG).", "meta.code"
    ),
    "software": ColumnSpec("text", "Software used by the observer, when given."),
    "obsName": ColumnSpec("text", "Observer name as published by AAVSO."),
    "obsCountry": ColumnSpec("text", "Observer country code as published by AAVSO."),
}

assert tuple(COLUMN_SPECS) == config.EXPECTED_COLUMNS

# Members of the measure group (proposal 3.2). The roles are those of COLUMN_SPECS, so they
# stay when a column is issued as text without its UCD. val is the quality flag;
# fainterThan, transformed and airmass are ancillary. obsType, cmag, kmag and the ids are
# not members.
MEASURE_MEMBERS = ("JD", "mag", "uncert", "val", "fainterThan", "transformed", "airmass")
_MEASUREMENT_NOTE = (
    "val is the AAVSO validation flag of mag. fainterThan, transformed and airmass are "
    "ancillary, not values: when fainterThan is 1, mag is an upper limit."
)


@dataclass(frozen=True)
class IssueContext:
    """Star and request facts written into the product.

    Attributes:
        auid: AAVSO Unique Identifier.
        object_name: VSX name.
        ra_deg: VSX RA2000, degrees.
        dec_deg: VSX Declination2000, degrees.
        band: AAVSO band short name.
        fromjd: First Julian Date of the request, or ``None``.
        tojd: Last Julian Date of the request, or ``None``.
        source_url: The ``api.delim`` URL the rows came from.
        retrieved_utc: When that answer was downloaded (ISO 8601, UTC), or ``None`` if unknown.
    """

    auid: str
    object_name: str
    ra_deg: float
    dec_deg: float
    band: str
    fromjd: float | None
    tojd: float | None
    source_url: str
    retrieved_utc: str | None


def _numeric_column(name: str, spec: ColumnSpec, texts: list[str], *, url: str):
    """Builds a numeric column; missing values are masked.

    Args:
        name (str): Column name.
        spec (ColumnSpec): Column spec (``double`` or ``short``).
        texts (list[str]): Field texts.
        url (str): Source URL, for errors.

    Returns:
        MaskedColumn or None: The column, or ``None`` when a value is not a number and the
        column is not required (the caller then issues it as text).

    Raises:
        ProviderResponseFormatError: When a value of a required column is not a number.
    """
    caster = float if spec.kind == "double" else int
    values, mask = [], []
    for text in texts:
        stripped = text.strip()
        if stripped in _MISSING_NUMBER_TEXTS:
            values.append(0)
            mask.append(True)
            continue
        try:
            values.append(caster(stripped))
        except ValueError:
            if spec.required:
                raise ProviderResponseFormatError(
                    f"{config.DISPLAY_NAME}: column {name} has the value {stripped!r}, not a number.",
                    url=url,
                ) from None
            logger.warning("%s column %s value %r is not a number; issued as text", config.DISPLAY_NAME, name, stripped)
            return None
        mask.append(False)
    dtype = np.float64 if spec.kind == "double" else np.int16
    return MaskedColumn(np.array(values, dtype=dtype), name=name, mask=mask)


def _text_column(name: str, texts: list[str]) -> MaskedColumn:
    """Builds a text column (kept as given; empty stays empty).

    Args:
        name (str): Column name.
        texts (list[str]): Field texts.

    Returns:
        MaskedColumn: Unicode column.
    """
    return MaskedColumn(np.array(texts, dtype=str), name=name)


def build_table(rows: list[list[str]], *, url: str) -> Table:
    """Builds the issued table from the observation rows of one band.

    Args:
        rows (list[list[str]]): Field texts, 27 per row, in ``config.EXPECTED_COLUMNS`` order.
        url (str): Source URL, for errors.

    Returns:
        astropy.table.Table: Table with UCDs, units and descriptions set.
    """
    table = Table()
    for index, name in enumerate(config.EXPECTED_COLUMNS):
        spec = COLUMN_SPECS[name]
        texts = [row[index] for row in rows]
        column = None
        description = spec.description
        ucd, unit = spec.ucd, spec.unit
        if spec.kind in ("double", "short"):
            column = _numeric_column(name, spec, texts, url=url)
            if column is None:
                description = (
                    f"{spec.description} Issued as text: at least one value is not a number."
                )
                ucd, unit = "", ""
        if column is None:
            column = _text_column(name, texts)
        if unit:
            column.unit = unit
        column.description = description
        column.info.meta = {"ucd": ucd} if ucd else {}
        table[name] = column
    return table


def _window_text(fromjd: float | None, tojd: float | None) -> str:
    """Describes the request window.

    Args:
        fromjd (float, optional): First Julian Date.
        tojd (float, optional): Last Julian Date.

    Returns:
        str: For example ``whole history`` or ``JD 2459945.5 to 2460310.5``.
    """
    if fromjd is None and tojd is None:
        return "whole history"
    first = "beginning" if fromjd is None else f"JD {float(fromjd)!r}"
    last = "end" if tojd is None else f"JD {float(tojd)!r}"
    return f"{first} to {last}"


def issue_votable(rows: list[list[str]], context: IssueContext) -> bytes:
    """Writes the light curve of one band.

    Args:
        rows (list[list[str]]): Observation rows of the band.
        context (IssueContext): Star and request facts.

    Returns:
        bytes: VOTable document.

    Raises:
        ProviderResponseFormatError: When a required value is not a number.
        ValueError: When there are no rows.
    """
    if not rows:
        raise ValueError(
            f"{config.DISPLAY_NAME}: no observations of band {context.band!r} for "
            f"{context.object_name} ({context.auid}) in the {_window_text(context.fromjd, context.tojd)}."
        )
    table = build_table(rows, url=context.source_url)
    filter_id = config.AAVSO_BAND_FILTER_IDENTIFIER.get(context.band)
    calibration = PhotDM(
        photcal=PhotCal(
            description=(
                "Magnitudes as reported by AAVSO observers. AAVSO publishes no zero point; none "
                "is written. "
                + (
                    f"Filter identifier {filter_id} from this plugin's band map (AAVSO band "
                    f"{context.band})."
                    if filter_id
                    else f"AAVSO band {context.band} has no filter identifier in this plugin's band map."
                )
            )
        ),
        photometry_filter=PhotometryFilter(filter_id=filter_id, name=context.band),
    )
    band_description = config.AAVSO_BANDS.get(context.band)
    params = [
        {"name": "ra", "value": float(context.ra_deg), "datatype": "double", "unit": "deg",
         "ucd": "pos.eq.ra;meta.main",
         "description": "VSX right ascension of the star (RA2000, J2000), degrees."},
        {"name": "dec", "value": float(context.dec_deg), "datatype": "double", "unit": "deg",
         "ucd": "pos.eq.dec;meta.main",
         "description": "VSX declination of the star (Declination2000, J2000), degrees."},
        {"name": "object_name", "value": context.object_name, "ucd": "meta.id;meta.main",
         "description": "VSX name of the star."},
        {"name": "auid", "value": context.auid, "ucd": "meta.id",
         "description": "AAVSO Unique Identifier (AUID) of the star."},
        {"name": "band", "value": context.band, "ucd": "instr.filter",
         "description": "AAVSO band short name of this light curve."},
    ]
    if band_description:
        params.append(
            {"name": "band_description", "value": band_description, "ucd": "meta.note;instr.filter",
             "description": "AAVSO description of the band (view=api.bands)."}
        )
    params.append(
        {"name": "time_window", "value": _window_text(context.fromjd, context.tojd),
         "ucd": "time.interval",
         "description": "Time window of the download (Julian Dates as submitted)."}
    )
    infos = [
        {"name": "acknowledgement", "value": config.ACKNOWLEDGEMENT,
         "content": "Acknowledgement text recommended by the AAVSO Data Usage Guidelines (2025-10-01) for the AID."},
        {"name": "facility_keyword", "value": config.FACILITY_KEYWORD,
         "content": "AAS facility keyword recommended by the AAVSO Data Usage Guidelines (2025-10-01) for the AID."},
        {"name": "data_usage", "value": config.DATA_USAGE,
         "content": "Requests of the AAVSO Data Usage Guidelines (2025-10-01), short form."},
        {"name": "source_url", "value": context.source_url,
         "content": "VSX api.delim request the observations came from."},
    ]
    if context.retrieved_utc:
        infos.append(
            {"name": "retrieved", "value": context.retrieved_utc,
             "content": "When the observations were downloaded (UTC)."}
        )
    buffer = io.BytesIO()
    write_vo_lightcurve(
        buffer,
        table,
        f"AAVSO {context.object_name} {context.band}",
        refposition="UNKNOWN",
        timescale="UNKNOWN",
        timeorigin=0.0,
        binary=False,
        calibrations={"mag": [calibration]},
        measurements=[
            Measurement({name: COLUMN_SPECS[name].ucd for name in MEASURE_MEMBERS},
                        description=_MEASUREMENT_NOTE)
        ],
        infos=infos,
        table_params=params,
        table_description=(
            f"AAVSO International Database observations of {context.object_name} "
            f"({context.auid}) in AAVSO band {context.band}, {_window_text(context.fromjd, context.tojd)}. "
            "All rows and columns of the VSX api.delim answer for this band, unchanged."
        ),
    )
    logger.info(
        "%s issued auid=%s band=%s rows=%s filter_id=%s",
        config.DISPLAY_NAME,
        context.auid,
        context.band,
        len(rows),
        filter_id,
    )
    return buffer.getvalue()


def utc_now_iso() -> str:
    """Returns the current UTC time in ISO 8601 (seconds).

    Returns:
        str: For example ``2026-12-10T15:28:00Z``.
    """
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
