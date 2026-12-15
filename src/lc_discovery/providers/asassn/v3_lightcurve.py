"""Light curve of one object and band from ASAS-SN Sky Patrol V3.

V3 has up to three types of photometry for an image, one for each request:

* ``red``: total flux on the original (reduced) image;
* ``sub``: flux change since the reference image, on the difference image;
* ``sub_ref``: the flux change plus the flux in the reference image.

``red`` and ``sub`` are downloaded and joined by image (camera and image number), so every
image is one row. ``sub_ref`` is calculated here from ``sub`` and the reference fluxes in its
header, which saves a request. It was compared with the ``sub_ref`` of V3 on 2026-12-15 for
three objects: the same within rounding.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np
from astropy import units as u
from astropy.table import Table
from volightcurve import PhotCal

from lc_discovery.errors import ProviderResponseFormatError
from lc_discovery.providers.asassn import config
from lc_discovery.providers.asassn.v3_client import SkyPatrolNotFoundError, get_ecsv

logger = logging.getLogger(__name__)

DOWNLOADED = ("red", "sub")
PRODUCTS = (*DOWNLOADED, "sub_ref")
DETECTION_SIGMA = 5.0  # V3: "1 = detected (> 5 sigma)"
# V3 column names copied for each product.
_VALUES = ("flux", "flux_err", "mag", "mag_err", "limit")
_FLAGS = ("detected", "quality")
_REQUIRED = ("bjd", "camera", "field", "image_num", "band", *_VALUES, *_FLAGS)


@dataclass
class V3Lightcurve:
    """One object in one band, all photometry types.

    Attributes:
        kind (str): ``star`` or ``transient``.
        object_id (str): V3 star or transient id.
        name (str): Name V3 gives the object.
        ra_deg (float or None): Right ascension in degrees.
        dec_deg (float or None): Declination in degrees.
        band_code (str): ``g`` or ``V``.
        bjd (numpy.ndarray): Time of each image, sorted.
        camera (list[str]): Camera of each image.
        sky_field (list[str]): Sky field of each image.
        values (dict): Product to column to values; not measured is NaN (numbers) or
            masked (flags).
        metas (dict): Downloaded product to the header V3 sent.
        preliminary (dict): Product to the number of preliminary rows.
        missing (list[str]): Products without any row in this band.
    """

    kind: str
    object_id: str
    name: str
    ra_deg: float | None
    dec_deg: float | None
    band_code: str
    bjd: np.ndarray
    camera: list[str]
    sky_field: list[str]
    values: dict[str, dict[str, np.ma.MaskedArray]]
    metas: dict[str, dict]
    preliminary: dict[str, int] = field(default_factory=dict)
    missing: list[str] = field(default_factory=list)


def band_photcal(band: config.AsassnBandSpec, description: str | None = None) -> PhotCal:
    """Builds the calibration of one band with the zero points V3 uses.

    Args:
        band (config.AsassnBandSpec): Band.
        description (str, optional): Text for the calibration group.

    Returns:
        PhotCal: A new object for each call.
    """
    return PhotCal(
        zp_flux=band.zp_flux_jy,
        zp_flux_unit="Jy",
        zp_mag=0.0,
        zp_mag_unit="mag",
        mag_sys=band.mag_sys,
        description=description,
    )


def _download(kind: str, object_id: str, product: str, band_code: str) -> Table:
    """Downloads one photometry type of one band.

    Args:
        kind (str): ``star`` or ``transient``.
        object_id (str): V3 id.
        product (str): One of ``DOWNLOADED``.
        band_code (str): ``g`` or ``V``.

    Returns:
        astropy.table.Table: The table as sent.

    Raises:
        ProviderResponseFormatError: A needed column is missing.
    """
    params = {"cols": "full", "band": band_code}
    # The star endpoint refuses product=red; it means "no product given" there.
    if not (kind == "star" and product == "red"):
        params["product"] = product
    path = f"{kind}s/{object_id}/lc"
    table = get_ecsv(path, params)
    required = _REQUIRED if product == "red" else (*_REQUIRED, "reference_index")
    absent = [name for name in required if name not in table.colnames]
    if absent:
        raise ProviderResponseFormatError(
            f"{config.DISPLAY_NAME}: the {product} light curve has no column "
            f"{', '.join(absent)}.",
            url=f"{config.V3_URL}/{path}",
        )
    return table


def _rows_by_image(
    table: Table, band_code: str, product: str, path: str
) -> dict[tuple[str, int], int]:
    """Finds the row of each image of one band.

    Args:
        table (astropy.table.Table): One photometry type.
        band_code (str): ``g`` or ``V``.
        product (str): Photometry type, for the error text.
        path (str): Endpoint the table came from, for the error.

    Returns:
        dict: ``(camera, image number)`` to row number.

    Raises:
        ProviderResponseFormatError: An image occurs twice, so the join is ambiguous.
    """
    rows: dict[tuple[str, int], int] = {}
    for index, (band, camera, number) in enumerate(
        zip(table["band"], table["camera"], table["image_num"])
    ):
        if str(band) != band_code:
            continue
        image = (str(camera), int(number))
        if image in rows:
            raise ProviderResponseFormatError(
                f"{config.DISPLAY_NAME}: image {image[0]}{image[1]:06d} occurs twice in the "
                f"{product} light curve.",
                url=f"{config.V3_URL}/{path}",
            )
        rows[image] = index
    return rows


def _columns(table: Table | None, rows: dict, images: list) -> dict[str, np.ma.MaskedArray]:
    """Puts the columns of one photometry type in the order of the joined images.

    A magnitude of a non-detection is left out: for stars V3 writes the 5-sigma limit
    there, with the error 99.999. The limit has its own column.

    Args:
        table (astropy.table.Table or None): One photometry type.
        rows (dict): Image to row number.
        images (list): All images, in the order of the result.

    Returns:
        dict: Column name to values.
    """
    index = np.array([rows.get(image, -1) for image in images], dtype=int)
    have = index >= 0
    out: dict[str, np.ma.MaskedArray] = {}
    for name in _VALUES:
        values = np.full(len(images), np.nan)
        if have.any():
            column = np.ma.filled(np.ma.asarray(table[name]).astype(float), np.nan)
            values[have] = column[index[have]]
        out[name] = np.ma.masked_invalid(values)
    for name in _FLAGS:
        values = np.zeros(len(images), dtype=np.int32)
        if have.any():
            values[have] = np.asarray(table[name])[index[have]]
        out[name] = np.ma.MaskedArray(values, mask=~have)
    seen = np.ma.filled(out["detected"], 0) == 1
    for name in ("mag", "mag_err"):
        out[name] = np.ma.masked_where(~seen, out[name])
    return out


def _reference_fluxes(table: Table | None, rows: dict, images: list, path: str) -> np.ndarray:
    """Finds the reference flux that belongs to each image.

    Args:
        table (astropy.table.Table or None): The ``sub`` table.
        rows (dict): Image to row number.
        images (list): All images, in the order of the result.
        path (str): Endpoint the table came from, for the error.

    Returns:
        numpy.ndarray: Flux in mJy; NaN without a difference measurement or reference.

    Raises:
        ProviderResponseFormatError: A row points to a reference that is not in the header
            or belongs to another camera, field or band.
    """
    fluxes = np.full(len(images), np.nan)
    references = (table.meta.get("reference_fluxes") or []) if table is not None else []
    for position, image in enumerate(images):
        if image not in rows:
            continue
        row = table[rows[image]]
        index = int(row["reference_index"])
        if index < 0:  # V3: "-1 when no calibrated reference is available"
            continue
        item = references[index] if index < len(references) else {}
        if any(str(item.get(key)) != str(row[key]) for key in ("camera", "field", "band")):
            raise ProviderResponseFormatError(
                f"{config.DISPLAY_NAME}: the reference flux of image {image[0]}{image[1]:06d} "
                "cannot be found in the answer.",
                url=f"{config.V3_URL}/{path}",
            )
        if item.get("flux_mjy") is not None:
            fluxes[position] = float(item["flux_mjy"])
    return fluxes


def _add_reference(
    sub: dict[str, np.ma.MaskedArray], references: np.ndarray, photcal: PhotCal
) -> dict[str, np.ma.MaskedArray]:
    """Calculates ``sub_ref`` from ``sub``, as V3 does.

    The flux error, limit and quality of ``sub_ref`` are those of ``sub``.

    Args:
        sub (dict): Columns of ``sub``.
        references (numpy.ndarray): Reference flux of each image in mJy, NaN if none.
        photcal (PhotCal): Calibration of the band.

    Returns:
        dict: Columns of ``sub_ref``; empty where there is no reference flux.
    """
    flux = np.ma.filled(sub["flux"], np.nan) + references
    error = np.where(np.isfinite(flux), np.ma.filled(sub["flux_err"], np.nan), np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        seen = flux / error > DETECTION_SIGMA
    mag, mag_err = np.full(len(flux), np.nan), np.full(len(flux), np.nan)
    if seen.any():
        good_flux, good_error = flux[seen] * u.mJy, error[seen] * u.mJy
        mag[seen] = photcal.flux_to_mag(good_flux).to_value(u.mag)
        mag_err[seen] = photcal.flux_err_to_mag_err(good_flux, good_error).to_value(u.mag)
    return {
        "flux": np.ma.masked_invalid(flux),
        "flux_err": np.ma.masked_invalid(error),
        "mag": np.ma.masked_invalid(mag),
        "mag_err": np.ma.masked_invalid(mag_err),
        "detected": np.ma.MaskedArray(seen.astype(np.int32), mask=~np.isfinite(flux)),
    }


def _count_preliminary(meta: dict, images) -> int:
    """Counts the images V3 calls preliminary.

    The answer for transients on original images lists them as ``live.pending``; the
    other answers list them as ``live.images``.

    Args:
        meta (dict): Header of one photometry type.
        images: Images of the band with a row of this type.

    Returns:
        int: Number of preliminary rows.
    """
    live = meta.get("live") or {}
    names = set(live["pending"] if "pending" in live else live.get("images") or [])
    return sum(f"{camera}{number:06d}" in names for camera, number in images)


def _identity(metas: dict[str, dict], kind: str, object_id: str):
    """Reads name and position from the headers.

    Args:
        metas (dict): Product to header.
        kind (str): ``star`` or ``transient``.
        object_id (str): V3 id, used when there is no name.

    Returns:
        tuple: Name, right ascension and declination (``None`` when absent).
    """
    objects = [meta.get("object") or {} for meta in metas.values()]
    names = [(item.get("transient_meta") or {}).get("tns_name") for item in objects]
    names += [item.get("name") for item in objects]
    name = next((str(item) for item in names if item), f"{kind} {object_id}")
    for item in objects:
        if item.get("ra") is not None and item.get("dec") is not None:
            return name, float(item["ra"]), float(item["dec"])
    return name, None, None


def fetch_band(kind: str, object_id: str, band_code: str) -> V3Lightcurve:
    """Downloads one band and joins the photometry types by image.

    Args:
        kind (str): ``star`` or ``transient``.
        object_id (str): V3 id.
        band_code (str): ``g`` or ``V``.

    Returns:
        V3Lightcurve: One row per image that any of the types has.

    Raises:
        SkyPatrolNotFoundError: V3 does not hold the object.
        ProviderUnavailableError: One of the requests got no answer; no partial light
            curve is returned.
        ProviderQueryRejectedError: V3 refused a request.
        ProviderResponseFormatError: An answer cannot be used.
        ValueError: The object has no observations in this band.
    """
    band = config.band_spec_for_code(band_code)
    band_code = band.band_code
    tables: dict[str, Table] = {}
    not_found: SkyPatrolNotFoundError | None = None
    for product in DOWNLOADED:
        try:
            tables[product] = _download(kind, object_id, product, band_code)
        except SkyPatrolNotFoundError as exc:
            if product == "red":
                raise
            not_found = exc
            logger.info("%s %s %s: no %s data", config.DISPLAY_NAME, kind, object_id, product)

    path = f"{kind}s/{object_id}/lc"
    rows = {
        product: (
            _rows_by_image(tables[product], band_code, product, path) if product in tables else {}
        )
        for product in DOWNLOADED
    }
    times: dict[tuple[str, int], tuple[float, str]] = {}
    for product, table in tables.items():
        for image, index in rows[product].items():
            times.setdefault(image, (float(table["bjd"][index]), str(table["field"][index])))
    metas = {product: dict(table.meta) for product, table in tables.items()}
    name, ra_deg, dec_deg = _identity(metas, kind, object_id)
    if not times:
        raise ValueError(
            f"{config.DISPLAY_NAME}: {name} has no observations in band {band_code}."
        ) from not_found

    images = sorted(times, key=lambda image: (times[image][0], image))
    values = {
        product: _columns(tables.get(product), rows[product], images) for product in DOWNLOADED
    }
    references = _reference_fluxes(tables.get("sub"), rows["sub"], images, path)
    values["sub_ref"] = _add_reference(values["sub"], references, band_photcal(band))
    preliminary = {
        product: _count_preliminary(metas[product], rows[product]) for product in metas
    }
    return V3Lightcurve(
        kind=kind,
        object_id=object_id,
        name=name,
        ra_deg=ra_deg,
        dec_deg=dec_deg,
        band_code=band_code,
        bjd=np.array([times[image][0] for image in images]),
        camera=[image[0] for image in images],
        sky_field=[times[image][1] for image in images],
        values=values,
        metas=metas,
        preliminary=preliminary,
        missing=[product for product in PRODUCTS if not values[product]["flux"].count()],
    )
