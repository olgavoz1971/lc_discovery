"""Period and epoch of a Gaia DR4 source, from the archive's own variability tables.

Only values published by the Gaia DR4 archive are used (never another
catalogue). The archive's light-curve files carry none, so they are read from
the ``gaiadr4.vari_*`` tables, one query per source
(``config.adql_period_epoch``), and written into the issued light curve as
TABLE PARAMs ``period`` and ``epoch``. Switched by
``config.PROVIDE_PERIOD_EPOCH``. See docs/providers/gaia_dr4_esac.md,
"Period and epoch".
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from lc_discovery.providers.gaia_dr4_esac import config


@dataclass(frozen=True)
class PeriodEpoch:
    """Period and epoch chosen for one source and band.

    Attributes:
        source (config.PeriodEpochSource): The table they come from.
        period_days (float): Period in days.
        period_column (str): Archive column the period comes from.
        epoch (float or None): Epoch in the time column's frame (BJD(TCB) -
            2455197.5, days); ``None`` when the table has none for the band.
        epoch_column (str or None): Archive column the epoch comes from.
        extra_params (list[dict]): Further PARAMs (e.g. the eclipsing-binary
            primary eclipse phase).
    """

    source: config.PeriodEpochSource
    period_days: float
    period_column: str
    epoch: float | None
    epoch_column: str | None
    extra_params: list[dict] = field(default_factory=list)


def _value(row, column: str):
    """Returns a finite float from a TAP row, the first element of an array, or ``None``.

    Args:
        row: Astropy table row (or mapping).
        column (str): Column name.

    Returns:
        float or None: Value; ``None`` when absent, masked, empty or not finite.
    """
    try:
        value = row[column]
    except (KeyError, IndexError):
        return None
    if value is None or value is np.ma.masked:
        return None
    array = np.ma.ravel(np.ma.asarray(value, dtype=float))
    if array.size == 0 or np.ma.getmaskarray(array)[0]:
        return None
    first = float(array[0])
    return first if math.isfinite(first) else None


def _flag(row, column: str) -> bool:
    """Interprets an ``in_vari_*`` flag (bool, number or text) from a TAP row.

    Args:
        row: Astropy table row (or mapping).
        column (str): Column name.

    Returns:
        bool: True when the flag is set.
    """
    try:
        value = row[column]
    except (KeyError, IndexError):
        return False
    if value is None or value is np.ma.masked:
        return False
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, str):
        return value.strip().lower() in {"true", "t", "1"}
    return bool(value)


def pick_period_epoch(row, *, band_code: str) -> PeriodEpoch | None:
    """Chooses period and epoch for one band from an ``adql_period_epoch`` row.

    The first table in ``config.PERIOD_EPOCH_SOURCES`` (priority order) whose
    ``vari_summary`` flag is set and which has a period wins. Its epoch for the
    band (G for the CCD sampling) is taken when the table has one; a missing
    epoch leaves the period alone, it is never filled from another band.

    Args:
        row: The query's row (``None`` when the source is not in ``vari_summary``).
        band_code (str): ``G``, ``BP`` or ``RP``.

    Returns:
        PeriodEpoch or None: The choice, or ``None`` when no table gives a period.
    """
    if row is None:
        return None
    for source in config.PERIOD_EPOCH_SOURCES:
        if not _flag(row, source.summary_flag):
            continue
        period, period_column = None, None
        for column in source.period_columns:
            period = _value(row, source.alias(column))
            if period is not None and period > 0:
                period_column = column
                break
            period = None
        if period is None and source.frequency_column:
            frequency = _value(row, source.alias(source.frequency_column))
            if frequency is not None and frequency > 0:
                period, period_column = 1.0 / frequency, source.frequency_column
        if period is None:
            continue
        epoch_column = source.epoch_column(band_code)
        epoch = _value(row, source.alias(epoch_column)) if epoch_column else None
        extra = []
        for name, column, ucd, description in source.extra_params:
            value = _value(row, source.alias(column))
            if value is not None:
                extra.append(
                    {"name": name, "value": repr(value), "datatype": "double", "ucd": ucd, "description": description}
                )
        return PeriodEpoch(
            source=source,
            period_days=period,
            period_column=period_column,
            epoch=epoch,
            epoch_column=epoch_column if epoch is not None else None,
            extra_params=extra,
        )
    return None


def period_epoch_params(choice: PeriodEpoch | None) -> list[dict]:
    """Builds the TABLE PARAMs ``period`` and ``epoch`` (and any extra) for the writer.

    Args:
        choice (PeriodEpoch, optional): From ``pick_period_epoch``.

    Returns:
        list[dict]: ``write_vo_lightcurve`` ``table_params`` entries (empty without a choice).
    """
    if choice is None:
        return []
    source = choice.source
    how = (
        f"1 / {choice.period_column}"
        if choice.period_column == source.frequency_column
        else choice.period_column
    )
    period_note = f" {source.period_note}" if source.period_note else ""
    params = [
        {
            "name": "period",
            "value": repr(choice.period_days),
            "datatype": "double",
            "unit": "d",
            "ucd": "src.var;time.period",
            "description": (
                f"Period from the Gaia DR4 archive, {source.table}: {how}.{period_note}"
            ),
        }
    ]
    if choice.epoch is not None:
        params.append(
            {
                "name": "epoch",
                "value": repr(choice.epoch),
                "datatype": "double",
                "unit": "d",
                "ucd": "time.epoch",
                "ref": config.ISSUED_TIMESYS_ID,
                "description": (
                    f"Epoch from the Gaia DR4 archive, {source.table}.{choice.epoch_column}: "
                    f"{source.epoch_meaning} In the time column's frame, BJD(TCB) - 2455197.5 (days)."
                ),
            }
        )
    params.extend(choice.extra_params)
    return params
