"""Configuration for the ASAS-SN Sky Patrol lightcurve provider."""

from __future__ import annotations

from dataclasses import dataclass

PROVIDER_ID = "asassn"
DISPLAY_NAME = "ASAS-SN"
EXPORT_PROFILE = PROVIDER_ID

V3_URL = "https://asassn-v3.ifa.hawaii.edu/v3"
V3_TIMEOUT_SECONDS = (10, 180)  # to connect, to read
V3_MAX_WAIT_SECONDS = 10.0  # the longest Retry-After that is waited for, once
V3_MAX_RADIUS_ARCSEC = 60.0  # V3's own limit without an account
V3_TRANSIENT_TABLE_ROWS = 500  # the most rows V3 gives in one answer
V3_TIMESCALE = "TDB"  # V3 column bjd: "BJD_TDB at mid-exposure"
V3_REFPOSITION = "BARYCENTER"
# From https://asassn-v3.ifa.hawaii.edu/v3/flags ("stars", quality_version Q5, 2026-12-15).
V3_QUALITY_BITS = (
    "1 BAD_PIXEL_APERTURE: a bad pixel overlaps the aperture; "
    "2 SATURATED_APERTURE: a saturated pixel overlaps the aperture; "
    "4 IMAGE_NOT_GOOD: the image is not explicitly marked good; "
    "8 SUBTRACTION_FAILED: no successful subtracted image exists for this exposure; "
    "16 NEGATIVE_PIXEL: an aperture pixel lies more than 5 sigma below the sky; "
    "32 SKY_FALLBACK: the sky value fell back to the plain median; "
    "64 NEAR_CHIP_EDGE: within 25 px of the detector edge; "
    "128 NEAR_CHIP_CORNER: within 50 px of a detector corner; "
    "256 POOR_FWHM, 512 POOR_WCS, 1024 POOR_ZP_FIT, 2048 POOR_THROUGHPUT, 4096 POOR_DEPTH: "
    "in the worst 10 percent of this light curve for the image FWHM, the astrometric residual, "
    "the scatter of the zero-point fit, the zero point or the limiting magnitude"
)

ASASSN_SURVEY = "ASAS-SN"

ASASSN_G_FILTER_IDENTIFIER = "SLOAN/SDSS.g"
ASASSN_G_EFFECTIVE_WAVELENGTH_M = 467.2e-9
ASASSN_G_FILTER_NAME = "ASAS-SN g"
ASASSN_G_MAG_SYS = "AB"

ASASSN_V_FILTER_IDENTIFIER = "Generic/Johnson.V"
ASASSN_V_EFFECTIVE_WAVELENGTH_M = 546.8e-9
ASASSN_V_FILTER_NAME = "ASAS-SN V"
ASASSN_V_MAG_SYS = "Vega"

# Jy for magnitude 0, from the magnitudes and fluxes of V3 (docs/providers/asassn.md, section 4).
ASASSN_G_ZP_FLUX = 3631.0
ASASSN_V_ZP_FLUX = 3836.3


@dataclass(frozen=True)
class AsassnBandSpec:
    """One ASAS-SN Sky Patrol photometric band."""

    band_code: str
    filter_name: str
    filter_identifier: str
    mag_sys: str
    zp_flux_jy: float
    effective_wavelength_m: float


ASASSN_BANDS: tuple[AsassnBandSpec, ...] = (
    AsassnBandSpec(
        band_code="g",
        filter_name=ASASSN_G_FILTER_NAME,
        filter_identifier=ASASSN_G_FILTER_IDENTIFIER,
        mag_sys=ASASSN_G_MAG_SYS,
        zp_flux_jy=ASASSN_G_ZP_FLUX,
        effective_wavelength_m=ASASSN_G_EFFECTIVE_WAVELENGTH_M,
    ),
    AsassnBandSpec(
        band_code="V",
        filter_name=ASASSN_V_FILTER_NAME,
        filter_identifier=ASASSN_V_FILTER_IDENTIFIER,
        mag_sys=ASASSN_V_MAG_SYS,
        zp_flux_jy=ASASSN_V_ZP_FLUX,
        effective_wavelength_m=ASASSN_V_EFFECTIVE_WAVELENGTH_M,
    ),
)

_BAND_BY_CODE = {band.band_code: band for band in ASASSN_BANDS}


def band_spec_for_code(band_code: str) -> AsassnBandSpec:
    """Returns band metadata for an ASAS-SN band code.

    Args:
        band_code (str): ``g`` or ``V``.

    Returns:
        AsassnBandSpec: Band specification.

    Raises:
        ValueError: When the band code is not supported.
    """
    key = str(band_code).strip()
    if key == "g":
        lookup = "g"
    elif key.upper() == "V":
        lookup = "V"
    else:
        lookup = key
    spec = _BAND_BY_CODE.get(lookup)
    if spec is None:
        supported = ", ".join(sorted(_BAND_BY_CODE))
        raise ValueError(f"Unsupported ASAS-SN band {band_code!r}. Expected: {supported}.")
    return spec
