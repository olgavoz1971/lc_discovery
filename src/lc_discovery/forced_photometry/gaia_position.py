"""Precise position and proper motion from Gaia DR4, for a forced photometry request.

The functions return candidates. They never choose a star: the caller takes one row and
gives it to ``forced_position``. See docs/forced_photometry.md, "The position from Gaia DR4".
"""

from __future__ import annotations

import logging
import math
import re
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from astropy.table import MaskedColumn, Table

from lc_discovery.forced_photometry.base import ForcedPosition
from lc_discovery.providers.gaia_dr4_esac import config as gaia
from lc_discovery.simbad import SimbadResolveResult
from lc_discovery.tap import run_tap_sync_query
from lc_discovery.vsx import VsxObject

logger = logging.getLogger(__name__)

MAX_RADIUS_ARCSEC = 60.0
# Stars this close can add light to the measurement: ATLAS pixels are 1.86 arcsec, and the
# point spread function of its images is several pixels wide.
NEIGHBOUR_RADIUS_ARCSEC = 6.0
# A hint is in another band or of another time than G, so a star fits with this margin.
HINT_MARGIN_MAG = 1.0
# Simbad filters that can stand for G, best first. Case matters: G is Gaia, g is SDSS.
SIMBAD_FILTERS = ("G", "V", "r", "g", "R", "B", "i", "I")
# Simbad and VSX give J2000 positions.
CATALOGUE_EPOCH = 2000.0

_COLUMNS = "source_id, ra, dec, ref_epoch, pmra, pmdec, phot_g_mean_mag"
_GAIA_NAME = re.compile(r"\s*gaia\s*dr\s*([34])\s+(\d{1,19})\s*", re.IGNORECASE)
_VSX_MAGNITUDE = re.compile(r"([<>]?)\s*(\(?)\s*(\d+(?:\.\d+)?)\s*:?\s*(\)?)\s*:?\s*(.*)")


@dataclass(frozen=True)
class MagnitudeHint:
    """Approximate brightness of the star that is meant. It marks and sorts, it removes nothing.

    Attributes:
        brightest (float or None): Brightest magnitude; ``None`` is unknown.
        faintest (float or None): Faintest magnitude; ``None`` is unknown.
        origin (str): Where it comes from, with the band.
    """

    brightest: float | None
    faintest: float | None
    origin: str

    def fits(self, magnitude: np.ndarray) -> np.ndarray:
        """Tells which G magnitudes fit within ``HINT_MARGIN_MAG``.

        Args:
            magnitude (numpy.ndarray): G magnitudes without NaN.

        Returns:
            numpy.ndarray: True where the star fits.
        """
        low = -math.inf if self.brightest is None else self.brightest - HINT_MARGIN_MAG
        high = math.inf if self.faintest is None else self.faintest + HINT_MARGIN_MAG
        return (magnitude >= low) & (magnitude <= high)


def hint_from_simbad(magnitudes: Mapping[str, float]) -> MagnitudeHint | None:
    """Makes a hint from the magnitudes of Simbad.

    Args:
        magnitudes (Mapping[str, float]): Filter name of Simbad to magnitude.

    Returns:
        MagnitudeHint or None: From the filter nearest to G; ``None`` when only filters far
        from G are there.
    """
    for name in SIMBAD_FILTERS:
        if name in magnitudes:
            value = float(magnitudes[name])
            return MagnitudeHint(value, value, f"Simbad, {name} = {value:g}")
    return None


def hint_from_vsx(star: VsxObject) -> MagnitudeHint | None:
    """Makes a hint from the magnitude range of VSX.

    Args:
        star (VsxObject): Record of VSX. A faintest magnitude in parentheses is an amplitude.

    Returns:
        MagnitudeHint or None: ``None`` when VSX has no magnitude that can be read.
    """

    def read(text: str | None) -> tuple[str, bool, float] | None:
        match = _VSX_MAGNITUDE.fullmatch(text.strip()) if text else None
        return (match[1], bool(match[2]), float(match[3])) if match else None

    maximum, minimum = read(star.max_mag), read(star.min_mag)
    # ">" or "<" is a limit, not a measurement: that side stays open.
    brightest = maximum[2] if maximum and not maximum[0] and not maximum[1] else None
    faintest = None
    if minimum and not minimum[0]:
        if not minimum[1]:
            faintest = minimum[2]
        elif brightest is not None:
            faintest = brightest + minimum[2]
    if brightest is None and faintest is None:
        return None
    return MagnitudeHint(brightest, faintest, f"VSX, {star.max_mag or '?'} to {star.min_mag or '?'}")


def candidates_for_simbad(target: SimbadResolveResult, radius_arcsec: float) -> Table:
    """Finds the star that Simbad knows: by its Gaia id, otherwise around its position.

    Args:
        target (SimbadResolveResult): Answer of Simbad, made by the caller.
        radius_arcsec (float): Radius for the search around the position.

    Returns:
        astropy.table.Table: Candidates, see ``candidates_by_position``.
    """
    return _candidates_for_target(
        target.identifiers, target.ra_deg, target.dec_deg, radius_arcsec,
        hint_from_simbad(target.magnitudes), "Simbad",
    )


def candidates_for_vsx(star: VsxObject, radius_arcsec: float) -> Table:
    """Finds the star that VSX knows: by a Gaia id in its name, otherwise around its position.

    Args:
        star (VsxObject): Record of VSX.
        radius_arcsec (float): Radius for the search around the position.

    Returns:
        astropy.table.Table: Candidates, see ``candidates_by_position``.
    """
    return _candidates_for_target(
        (star.name,), star.ra_deg, star.dec_deg, radius_arcsec, hint_from_vsx(star), "VSX"
    )


def _candidates_for_target(identifiers, ra_deg, dec_deg, radius_arcsec, hint, origin) -> Table:
    """Uses a Gaia DR4 id, a Gaia DR3 id, or the position, in this order.

    Args:
        identifiers (Iterable[str]): Names of the star.
        ra_deg (float): Right ascension, J2000.
        dec_deg (float): Declination, J2000.
        radius_arcsec (float): Radius around the position.
        hint (MagnitudeHint or None): Approximate brightness.
        origin (str): Name of the service, for the notes.

    Returns:
        astropy.table.Table: Candidates.
    """
    ids = {}
    for text in identifiers:
        match = _GAIA_NAME.fullmatch(str(text))
        if match:
            ids.setdefault(int(match[1]), int(match[2]))
    notes = []
    for release in (4, 3):
        if release not in ids:
            continue
        found = candidates_by_source_id(ids[release], release=release)
        if len(found):
            found.meta["notes"].insert(0, f"Gaia DR{release} id from {origin}.")
            return found
        notes += found.meta["notes"]
    if not ids:
        notes.append(f"{origin} gives no Gaia DR3 or DR4 id.")
    found = candidates_by_position(
        ra_deg, dec_deg, radius_arcsec, centre_epoch=CATALOGUE_EPOCH, hint=hint
    )
    found.meta["notes"] = [*notes, f"Searched around the J2000 position of {origin}.", *found.meta["notes"]]
    return found


def candidates_by_source_id(source_id: int, *, release: int) -> Table:
    """Reads one star by its Gaia id.

    Args:
        source_id (int): Gaia ``source_id``.
        release (int): 4, or 3 for an id of Gaia DR3, which is translated with
            ``gaiadr4.dr3_neighbourhood``.

    Returns:
        astropy.table.Table: Candidates, see ``candidates_by_position``. One DR3 id can give
        several; ``probable_match`` (only there) is the opinion of Gaia. Empty, with a note,
        when there is none.

    Raises:
        ValueError: When ``release`` is not 3 or 4, or the archive does not answer.
    """
    if release not in (3, 4):
        raise ValueError(f"Gaia release must be 3 or 4, got {release!r}.")
    number = int(source_id)
    if release == 4:
        rows = _query(f"SELECT {_COLUMNS} FROM {gaia.GAIA_SOURCE_TABLE} WHERE source_id = {number}")
        notes = [] if len(rows) else [f"Gaia DR4 has no source {number}."]
        return _table(rows, None, None, notes)
    matches = _query(
        "SELECT source_id, probable_match FROM "
        f"{gaia.DR3_NEIGHBOURHOOD_TABLE} WHERE dr3_source_id = {number}"
    )
    if not len(matches):
        return _table(None, None, None, [f"Gaia DR4 has no match for Gaia DR3 {number}."])
    probable = {
        int(row["source_id"]): str(row["probable_match"]).strip().lower() in ("true", "t", "1")
        for row in matches
    }
    rows = _query(
        f"SELECT {_COLUMNS} FROM {gaia.GAIA_SOURCE_TABLE} "
        f"WHERE source_id IN ({', '.join(map(str, sorted(probable)))})"
    )
    notes = [f"Gaia DR3 {number} has {len(rows)} match(es) in Gaia DR4 ({gaia.DR3_NEIGHBOURHOOD_TABLE})."]
    table = _table(rows, None, None, notes)
    flags = np.array([probable[int(value)] for value in table["source_id"]], dtype=bool)
    table["probable_match"] = MaskedColumn(
        flags, description="Gaia says that this is probably the DR3 source"
    )
    return table[np.argsort(~flags, kind="stable")]


def candidates_by_position(
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float,
    *,
    centre_epoch: float | None = None,
    magnitude_range: tuple[float, float] | None = None,
    hint: MagnitudeHint | None = None,
) -> Table:
    """Lists the Gaia DR4 stars around a position.

    Args:
        ra_deg (float): ICRS right ascension in degrees.
        dec_deg (float): ICRS declination in degrees.
        radius_arcsec (float): Radius, at most ``MAX_RADIUS_ARCSEC``.
        centre_epoch (float, optional): Epoch of the given position, Julian year (2000.0 for
            Simbad). The stars are moved to it before the radius is applied. ``None``: no
            motion, the position is compared with Gaia at 2017.5.
        magnitude_range (tuple[float, float], optional): Brightest and faintest G magnitude
            of the user. Other stars are removed, and a note says how many.
        hint (MagnitudeHint, optional): Approximate brightness. It removes nothing: stars that
            fit come first.

    Returns:
        astropy.table.Table: One row per star, the nearest first (with a hint: those that fit
        first). Columns: ``source_id``, ``distance_arcsec`` (empty for a search by id), ``ra``,
        ``dec``, ``ref_epoch``, ``pmra``, ``pmdec``, ``g_mag``, ``fits_hint`` (empty without a
        hint), ``neighbours``, ``brightest_neighbour_g_mag``. ``meta["notes"]`` says how the
        stars were found.

    Raises:
        ValueError: When a value is out of range or the archive does not answer.
    """
    centre = ForcedPosition(ra_deg, dec_deg)  # checks the numbers
    radius = float(radius_arcsec)
    if not 0 < radius <= MAX_RADIUS_ARCSEC:
        raise ValueError(f"The radius must be between 0 and {MAX_RADIUS_ARCSEC:g} arcsec.")
    if magnitude_range is not None:
        bright, faint = (float(value) for value in magnitude_range)
        if not bright <= faint:
            raise ValueError("The magnitude range must be (brightest, faintest), for example (14, 16).")
    place = f"{centre.ra_deg!r}, {centre.dec_deg!r}"
    position, margin = "POINT(ra, dec)", 0.0
    if centre_epoch is not None:
        epoch = float(centre_epoch)
        if not gaia.CENTRE_EPOCH_MIN <= epoch <= gaia.CENTRE_EPOCH_MAX:
            raise ValueError(
                f"centre_epoch must be between {gaia.CENTRE_EPOCH_MIN:g} and {gaia.CENTRE_EPOCH_MAX:g}."
            )
        position = (
            "ivo_epoch_prop_pos(ra, dec, parallax, pmra, pmdec, radial_velocity, ref_epoch, "
            f"{epoch!r})"
        )
        margin = gaia.cone_propagation_margin_arcsec(epoch)
    distance = f"DISTANCE(POINT({place}), {position})"
    rows = _query(
        f"SELECT {_COLUMNS}, {distance} * 3600 AS distance_arcsec FROM {gaia.GAIA_SOURCE_TABLE} "
        f"WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({place}, {(radius + margin) / 3600!r})) "
        f"AND {distance} <= {radius / 3600!r}"
    )
    notes = [
        f"{len(rows)} Gaia DR4 star(s) within {radius:g} arcsec, "
        + ("without proper motion." if centre_epoch is None else f"at the epoch {epoch:g}.")
    ]
    if magnitude_range is not None and len(rows):
        magnitude = _numbers(rows["phot_g_mean_mag"])
        keep = (magnitude >= bright) & (magnitude <= faint)
        notes.append(
            f"{int((~keep).sum())} of them removed: G is not between {bright:g} and {faint:g}, or unknown."
        )
        rows = rows[keep]
    return _table(rows, _numbers(rows["distance_arcsec"]) if len(rows) else None, hint, notes)


def forced_position(candidate, object_name: str = "") -> ForcedPosition:
    """Turns the chosen star into the position of a request.

    Args:
        candidate (astropy.table.Row): One row of a candidate table.
        object_name (str): Name for the issued files; empty when there is none.

    Returns:
        ForcedPosition: Position, epoch, proper motion and their origin. Without a proper
        motion when Gaia has none.
    """
    motion = [candidate["pmra"], candidate["pmdec"]]
    known = not any(np.ma.is_masked(value) for value in motion)
    epoch = float(candidate["ref_epoch"])
    return ForcedPosition(
        ra_deg=float(candidate["ra"]),
        dec_deg=float(candidate["dec"]),
        epoch=epoch,
        pm_ra_masyr=float(motion[0]) if known else None,
        pm_dec_masyr=float(motion[1]) if known else None,
        object_name=object_name,
        origin=(
            f"Gaia DR4 ({gaia.GAIA_SOURCE_TABLE}), source_id {int(candidate['source_id'])}, epoch {epoch:g}"
        ),
    )


def _query(adql: str) -> Table:
    """Asks the Gaia archive at ESAC.

    Args:
        adql (str): Query.

    Returns:
        astropy.table.Table: The answer.
    """
    return run_tap_sync_query(gaia.TAP_URL, adql, dialect=gaia.TAP_QUERY_DIALECT)


def _numbers(column) -> np.ndarray:
    """Returns a column as doubles, with NaN for empty values."""
    return np.ma.filled(np.ma.asarray(column).astype(float), np.nan)


def _table(rows: Table | None, distance, hint: MagnitudeHint | None, notes: list[str]) -> Table:
    """Builds the candidate table, with the neighbours of every star.

    Args:
        rows (astropy.table.Table or None): Stars from ``gaia_source``.
        distance (numpy.ndarray or None): Distance from the searched position.
        hint (MagnitudeHint or None): Approximate brightness.
        notes (list[str]): How the stars were found.

    Returns:
        astropy.table.Table: Sorted candidates.
    """
    size = 0 if rows is None else len(rows)

    def column(name):
        return _numbers(rows[name]) if size else np.empty(0)

    magnitude = column("phot_g_mean_mag")
    count, brightest = _neighbours(rows) if size else (np.empty(0, int), np.empty(0))
    table = Table()

    def add(name, values, description, unit=None, mask=None):
        values = np.asarray(values)
        if mask is None:
            mask = np.isnan(values) if values.dtype.kind == "f" else np.zeros(size, bool)
        table[name] = MaskedColumn(values, mask=mask, unit=unit, description=description)

    add("source_id", np.asarray(rows["source_id"], dtype="int64") if size else np.empty(0, "int64"),
        "Gaia DR4 source_id")
    add("distance_arcsec", np.full(size, np.nan) if distance is None else distance,
        "Distance from the searched position", "arcsec")
    add("ra", column("ra"), "Right ascension at ref_epoch, ICRS", "deg")
    add("dec", column("dec"), "Declination at ref_epoch, ICRS", "deg")
    add("ref_epoch", column("ref_epoch"), "Epoch of ra and dec, Julian year", "yr")
    add("pmra", column("pmra"), "Proper motion in right ascension, with cos(Dec)", "mas/yr")
    add("pmdec", column("pmdec"), "Proper motion in declination", "mas/yr")
    add("g_mag", magnitude, "Mean G magnitude of Gaia DR4", "mag")
    if hint is None:
        fits, unknown = np.zeros(size, bool), np.ones(size, bool)
    else:
        unknown = np.isnan(magnitude)
        fits = hint.fits(np.where(unknown, 0.0, magnitude)) & ~unknown
        notes = [
            *notes,
            f"Magnitude hint: {hint.origin}. {int(fits.sum())} star(s) fit within {HINT_MARGIN_MAG:g} mag "
            "in G and come first; none is removed.",
        ]
    add("fits_hint", fits, "G fits the magnitude hint", mask=unknown)
    add("neighbours", count,
        f"Other Gaia DR4 stars within {NEIGHBOUR_RADIUS_ARCSEC:g} arcsec (at 2017.5); their light can be mixed in")
    add("brightest_neighbour_g_mag", brightest, "G magnitude of the brightest of them", "mag")
    order = np.lexsort((np.zeros(size) if distance is None else distance, ~fits))
    table = table[order]
    table.meta["notes"] = notes
    return table


def _neighbours(stars: Table) -> tuple[np.ndarray, np.ndarray]:
    """Counts the Gaia DR4 stars close to each star, of any magnitude.

    Args:
        stars (astropy.table.Table): Candidates, not empty.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: Number of neighbours, and G of the brightest
        (NaN without one).
    """
    ids = np.asarray(stars["source_id"], dtype="int64")
    ra, dec = _numbers(stars["ra"]), _numbers(stars["dec"])
    count, brightest = np.zeros(len(stars), int), np.full(len(stars), np.nan)
    todo = np.arange(len(stars))
    while todo.size:
        # One query for the stars that are together; a fast star that Gaia has far away from
        # the others gets its own, so that no large field is read.
        first = todo[0]
        gap = _separation(ra[first], dec[first], ra[todo], dec[todo])
        group = todo[gap <= 2 * MAX_RADIUS_ARCSEC + 1]
        todo = todo[gap > 2 * MAX_RADIUS_ARCSEC + 1]
        reach = float(_separation(ra[first], dec[first], ra[group], dec[group]).max()) + NEIGHBOUR_RADIUS_ARCSEC
        field = _query(
            f"SELECT source_id, ra, dec, phot_g_mean_mag FROM {gaia.GAIA_SOURCE_TABLE} WHERE 1 = "
            f"CONTAINS(POINT(ra, dec), CIRCLE({float(ra[first])!r}, {float(dec[first])!r}, {reach / 3600!r}))"
        )
        field_id = np.asarray(field["source_id"], dtype="int64")
        field_ra, field_dec = _numbers(field["ra"]), _numbers(field["dec"])
        field_mag = _numbers(field["phot_g_mean_mag"])
        for index in group:
            near = _separation(ra[index], dec[index], field_ra, field_dec) <= NEIGHBOUR_RADIUS_ARCSEC
            near &= field_id != ids[index]
            count[index] = int(near.sum())
            magnitudes = field_mag[near & ~np.isnan(field_mag)]
            if magnitudes.size:
                brightest[index] = magnitudes.min()
    return count, brightest


def _separation(ra1, dec1, ra2, dec2) -> np.ndarray:
    """Returns the angular distance in arcseconds (haversine formula, degrees in)."""
    ra1, dec1, ra2, dec2 = (np.radians(value) for value in (ra1, dec1, ra2, dec2))
    half = np.sin((dec2 - dec1) / 2) ** 2 + np.cos(dec1) * np.cos(dec2) * np.sin((ra2 - ra1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(half, 0, 1)))) * 3600
