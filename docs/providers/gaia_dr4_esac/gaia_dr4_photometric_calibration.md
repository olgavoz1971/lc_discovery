# Gaia DR4 Photometric Calibration — Flux/Magnitude Conversion

Status: 2026-12-07, ~5 days post-release.

## TL;DR

DR4 has **two legitimate, documented zero-point systems**. Do not mix them.

| System | G | GBP | GRP | Use for |
|---|---|---|---|---|
| **Processing / archive** | 25.6237 | 25.3313 | 24.7747 | Reproducing or inverting any `mag` column already stored in the DR4 archive (`gaia_source`, `sso_observation`, `epoch_photometry`, `epoch_photometry_ccd`, ...). Flux zero point F0 = 1 e-/s, same convention as DR3. |
| **Official / v3.5** | 25.6273 | 25.3373 | 24.7747 | Synthetic photometry, passband-level work, comparison with external calibrated photometry. **Not** what the archive's stored `mag` columns were computed with. |

Offset: official = archive + (0.0036, 0.0060, 0.0000) mag for (G, BP, RP).

This was confirmed empirically (archive flux/mag pairs across `gaia_source`,
`sso_observation`, and `EPOCH_PHOTOMETRY_CCD`, all independently recovering
25.6237/25.3313/24.7747 to <1e-5 mag) and independently in the literature
(below) — it is not a typo in either source.

## Formulas

Standard Pogson convention, same as DR1-DR3:

    mag  = -2.5 * log10(flux) + zp
    flux = 10^(-0.4 * (mag - zp))

Flux is in e-/s (electrons per second), flux zero point F0 = 1 e-/s (same
as DR3 -- confirmed by reproducing the known DR3 zero points G=25.6874,
BP=25.3385, RP=24.7479 from `gaiadr3.gaia_source` flux/mag pairs the same
way).

## Error propagation (flux -> magnitude)

    mag_error ~= (2.5 / ln(10)) * (flux_error / flux)
              ~= 1.086 * flux_error / flux

Reference: *The Variable Sources in the Gaia archive*, arXiv:2412.02744.
States this linearized approximation (1.086 = 2.5/ln(10)) is standard
practice for Gaia photometry.

## Why two zero-point systems exist

DR4's photometric pipeline (PhotPipe) used a preliminary zero point during
the actual processing run that produced the archive's magnitudes. After
processing completed, a refined passband/zero-point solution (v3.5) was
derived and published as the "official" DR4 photometric system -- but the
archive's own stored `mag` columns were NOT recomputed with it.

> "These were 25.6237, 25.3313 and 24.7747 on the Vega scale for G, GBP
> and GRP respectively. These were the zeropoints used for all Gaia
> processing for DR4. Following the completion of the processing, more
> accurate zeropoints (and passbands) were derived and are the released
> values for DR4. These are the values that should be used by users
> post-release. The differences range from 0 to 6 mmag."
>
> -- *Gaia Data Release 4: Classical pulsating stars, a gold mine for
> exploring the Milky Way in Space and Time*, arXiv:2612.03531
> (https://arxiv.org/abs/2612.03531)

Independent confirmation that 25.6237 is the preliminary/processing value:

> "ZP_G~=25.6237 is the Vega zero point for the G band. We note that we
> used a preliminary value of ZP_G."
>
> -- *Gaia Data Release 4: The second Gaia catalogue of variable active
> galactic nuclei*, arXiv:2612.02681 (https://arxiv.org/abs/2612.02681)

The exact correction offset, matching the above to the decimal:

> "magnitude offsets for the v3.5 passbands: G_true = G_archive + 0.0036,
> GBP_true = GBP_archive + 0.0060, GRP_true = GRP_archive + 0.0000"
>
> -- *Gaia Data Release 4: Content and Properties* (DR4 summary paper),
> arXiv:2612.06191 (https://arxiv.org/abs/2612.06191), Section 7

The official/v3.5 zero points (25.6273 / 25.3373 / 24.7747) are also
the ones quoted, attributed to Evans et al. (2026), "Gaia Data Release 4:
Photometric calibrations and catalogue" (the DR4 CU5 photometric
calibration paper -- no arXiv number found yet as of this writing), in:

> "For Gaia DR4, G0 = 25.6273, Gbpz = 25.3373 mag and Grpz = 24.7747 mag."
>
> -- *Gaia Data Release 4: Physical properties of small Solar System
> bodies from G, BP, and RP photometry*, arXiv:2612.05482
> (https://arxiv.org/abs/2612.05482)

25.6237 + 0.0036 = 25.6273; 25.3313 + 0.0060 = 25.3373; 24.7747 + 0.0000
= 24.7747 -- exact match in all three bands.

## Empirical verification (archive round-trip)

Verified against `gaia_source` (mean photometry), `sso_observation`, and
`EPOCH_PHOTOMETRY_CCD` (G-band CCD-transit level) by recovering
`ZP = mag + 2.5*log10(flux)` for many rows in each table:

- All three tables independently recover ZP = 25.6237 (G), 25.3313 (BP),
  24.7747 (RP) to within float32 rounding (~1e-6 mag scatter).
- Using the "official" SSO-paper value (25.6273) as ZP against the same
  archive flux/mag pairs gives a residual of ~-0.0036 mag -- i.e. exactly
  the documented G offset, confirming these are not noise or typos but
  two deliberately different, both-published zero-point sets.

## epoch_photometry vs epoch_photometry_ccd -- magnitude columns

`EPOCH_PHOTOMETRY_CCD` (G band only, CCD-transit level) ships both flux
(`sm_flux`, `af_flux`, units e-/s) and precomputed Vega magnitude
(`sm_mag`, `af_mag`) columns directly -- confirmed empirically, and both
round-trip exactly to the archive/processing zero point 25.6237 above.
Whether the broken `EPOCH_PHOTOMETRY` (FoV-transit level, G+BP+RP)
product also carries precomputed mag columns is not yet confirmed (can't
currently retrieve it -- see known issue below).

## Known server-side issue (as of 2026-12-07)

`RETRIEVAL_TYPE=EPOCH_PHOTOMETRY` (per-FoV-transit, G+BP+RP) returns a
server-side HTTP 500 (`IllegalStateException: getOutputStream() has
already been called for this response`) -- reproduced on multiple
source_ids, including confirmed `has_epoch_photometry=True` sources, and
independent of URL form (RELEASE= form vs. server's own generated
access_url with LINKING_PARAMETER=SOURCE_ID).

`RETRIEVAL_TYPE=EPOCH_PHOTOMETRY_CCD` (CCD-transit level, G band only)
works reliably. Until ESA fixes the FoV-transit endpoint, this is the
only working epoch-photometry path, and it means BP/RP epoch data is
currently unobtainable via DataLink.

## References

1. *Gaia Data Release 4: Classical pulsating stars, a gold mine for
   exploring the Milky Way in Space and Time*, arXiv:2612.03531.
   https://arxiv.org/abs/2612.03531
2. *Gaia Data Release 4: The second Gaia catalogue of variable active
   galactic nuclei*, arXiv:2612.02681. https://arxiv.org/abs/2612.02681
3. *Gaia Data Release 4: Content and Properties* (DR4 summary paper),
   arXiv:2612.06191, Section 7 (Photometric data products).
   https://arxiv.org/abs/2612.06191
4. *Gaia Data Release 4: Physical properties of small Solar System
   bodies from G, BP, and RP photometry*, arXiv:2612.05482.
   https://arxiv.org/abs/2612.05482
5. Evans, D.W., et al. 2026, *Gaia Data Release 4: Photometric
   calibrations and catalogue*, A&A, in prep. (cited by refs 3 and 4;
   not yet found with its own arXiv number)
6. *The Variable Sources in the Gaia archive*, arXiv:2412.02744 (error
   propagation formula). https://arxiv.org/abs/2412.02744
7. Gaia DR2 Archive Documentation, Chapter 14.7.2 `epoch_photometry`
   (flux units, precomputed mag columns convention).
   https://gea.esac.esa.int/archive/documentation/GDR2/Gaia_archive/chap_datamodel/sec_dm_datalink_tables/ssec_dm_epoch_photometry.html
8. ESA DR4 passbands page (v3.4 passband download, v3.5 offset values).
   https://www.cosmos.esa.int/web/gaia/dr4-passbands
