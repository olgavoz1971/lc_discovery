# Gaia DR4 photometric zero points: the published values disagree with the archive

Checked 2026-12-07. Every number below can be reproduced from the queries,
URLs and files given; the raw values are copied as the services returned
them.

> **Resolved, same day.** The difference is not a typo. Gaia DR4 publishes
> two zero-point systems: 25.6237 / 25.3313 / 24.7747 (passbands v3.4, used
> to compute every archive magnitude) and 25.6273 / 25.3373 / 24.7747
> (passbands v3.5, the official released values). Sources: arXiv:2612.03531
> Sect. 2.1; arXiv:2612.02681 Sect. 2.1, footnote 2; arXiv:2612.06191
> Sect. 7.1, Eq. (2); https://www.cosmos.esa.int/web/gaia/dr4-passbands.
> Details: [gaia_dr4_photometric_calibration.md](gaia_dr4_photometric_calibration.md).
> The archive measurements below stay valid; the explanations in section 7
> and the choice in section 9 are superseded. What the provider does now:
> [../gaia_dr4_experimental.md](../gaia_dr4_experimental.md), section 4.

## Summary

The Gaia DR4 paper on Solar System object photometry (arXiv:2612.05482)
states the zero points `G0 = 25.6273`, `Gbpz = 25.3373`, `Grpz = 24.7747`
mag. The magnitudes published in the Gaia DR4 archive, including the table
that paper names as holding its own photometry, were computed with
`G0 = 25.62372`, `Gbpz = 25.33134`, `Grpz = 24.77466` mag (flux in
`electron/s`, flux zero point 1). RP agrees with the paper; G differs by
+0.0036 mag and BP by +0.0060 mag.

The most likely explanation is two typos in the paper's text:
`25.6237 -> 25.6273` (last two digits swapped) and
`25.3313 -> 25.3373` (one digit). See section 6 for the alternatives.

## 1. Method

Each table checked holds, for the same observation, a flux in `electron/s`
and a magnitude. If the archive computed

```
mag = ZP - 2.5 * log10(flux)
```

then `mag + 2.5 * log10(flux)` returns ZP for every row. In TOPCAT: add a
column with the expression `g_mag + 2.5*log10(g_flux)` (and the same for
the other bands and tables).

Within each table the recovered ZP is constant to the float32 rounding
limit (scatter below 1e-6 mag; the float32 step at magnitude 10 is
9.5e-7).

## 2. The paper

- arXiv:2612.05482, "Gaia Data Release 4: Physical properties of small
  Solar System bodies from G, BP, and RP photometry". Submitted 3 Dec 2026;
  versions v1 and v2 listed on https://arxiv.org/abs/2612.05482.
- HTML read: https://arxiv.org/html/2612.05482, Section 2 "SSO photometric
  data", the sentence after Eqs. (3)-(5), verbatim:

  > "For Gaia DR4, G0 = 25.6273, Gbpz = 25.3373 mag and Grpz = 24.7747 mag."

- Eq. (3): `G = -2.5 log Φ + G0`; Eq. (4): `GBP = -2.5 log bp_flux + Gbpz`;
  Eq. (5): `GRP = -2.5 log rp_flux + Grpz`. Φ is the weighted average of the
  AF1-AF9 CCD fluxes (Eqs. 1-2).
- The zero points are described as "computed by PhotPipe", citing Evans et
  al. (2026), D.W. Evans, M. Riello, P. Burgess, F. De Angeli, "Gaia Data
  Release 4: Photometric calibrations and catalogue", *submitted*.
- Last sentence of Section 2, verbatim:

  > "The values of the G, BP, RP photometry are available in the table
  > gaiadr4.sso_observation."

- The strings `25.6237` and `25.3313` do not occur in the HTML page.

## 3. `gaiadr4.sso_observation` (the table the paper names)

TAP service: `https://gea.esac.esa.int/tap-server/tap`

Units declared in `tap_schema.columns`: `g_flux`, `bp_flux`, `rp_flux`
`'electron'.s**-1`; `g_mag`, `bp_mag`, `rp_mag` `mag`.

```sql
SELECT observation_id, source_id, g_flux, g_mag, bp_flux, bp_mag, rp_flux, rp_mag
FROM gaiadr4.sso_observation
WHERE observation_id IN (600159236379242625, 611395466548109838, 511761800844344656)
```

| observation_id | band | flux | mag | mag + 2.5·log10(flux) |
|---|---|---|---|---|
| 600159236379242625 | G | 304.0399942238287 | 19.41638841142335 | 25.62372 |
| | BP | 661.1456909179688 | 18.280595779418945 | 25.33134 |
| | RP | 1445.0140380859375 | 16.874977111816406 | 24.77466 |
| 611395466548109838 | G | 442.43676430415957 | 19.009087181655197 | 25.62372 |
| | BP | 570.9935302734375 | 18.439760208129883 | 25.33134 |
| | RP | 910.9480590820312 | 17.37592315673828 | 24.77466 |
| 511761800844344656 | G | 109.62864876564501 | 20.523905047398973 | 25.62372 |
| | BP | 652.8466186523438 | 18.2943115234375 | 25.33134 |
| | RP | 926.3776245117188 | 17.35768699645996 | 24.77466 |

(A further 500 rows from `SELECT TOP 500 g_flux, g_mag, bp_flux, bp_mag,
rp_flux, rp_mag FROM gaiadr4.sso_observation WHERE g_flux > 0 AND g_mag IS
NOT NULL` gave the same three values, min = max to 5 decimals. That query
has no ORDER BY, so its rows are not reproducible; the three rows above
are.)

## 4. `gaiadr4.gaia_source` (mean photometry)

Units declared in `tap_schema.columns`: `phot_*_mean_flux`
`'electron'.s**-1`; `phot_*_mean_mag` `mag`.

```sql
SELECT source_id, phot_g_mean_flux, phot_g_mean_mag, phot_bp_mean_flux, phot_bp_mean_mag,
       phot_rp_mean_flux, phot_rp_mean_mag
FROM gaiadr4.gaia_source WHERE source_id IN (4295806720, 30343944744320)
```

| source_id | band | flux | mag | mag + 2.5·log10(flux) |
|---|---|---|---|---|
| 30343944744320 | G | 1926812.1541538606 | 9.911616325378418 | 25.62371 |
| | BP | 1508347.5179564797 | 9.885085105895996 | 25.33134 |
| | RP | 868931.0093532368 | 9.927193641662598 | 24.77466 |
| 4295806720 | G | 1541.2223803749482 | 17.654052734375 | 25.62372 |
| | BP | 803.5069243243114 | 18.068864822387695 | 25.33134 |
| | RP | 1218.7125403052153 | 17.059904098510742 | 24.77466 |

Source 2206763856068736384 gives the same three values.

## 5. Epoch photometry, CCD level (`EPOCH_PHOTOMETRY_CCD`)

Downloaded from the Gaia Archive data server:

```
https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+<source_id>&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY_CCD&LINKING_PARAMETER=SOURCE_ID
```

Units declared in the files: `sm_flux`, `af_flux` `'electron'.s**-1`;
`sm_mag`, `af_mag` `mag`. Columns are G band only.

| source_id | transit_id (first row) | column | flux | mag | mag + 2.5·log10(flux) |
|---|---|---|---|---|---|
| 30343944744320 | 108900372806125283 | `sm` | 2253586.75 | 9.74152946472168 | 25.62372 |
| | | `af[0]` | 1918092.125 | 9.91654109954834 | 25.62371 |
| 4295806720 | 119150004526036016 | `sm` | 1602.937744140625 | 17.61142349243164 | 25.62372 |
| | | `af[0]` | 1543.88330078125 | 17.652179718017578 | 25.62372 |

All observations in both files (source 30343944744320: 118 SM + 1030 AF
with values; source 4295806720: 95 SM + 839 AF) give a mean of
25.6237152 with standard deviation 2.8e-7 and 5.5e-7.

Residuals `mag - (ZP - 2.5·log10(flux))` over all those observations:

| ZP used | mean residual | max abs residual |
|---|---|---|
| 25.6237 | +0.000015 | 0.000016 |
| 25.62372 | -0.000005 | 0.000006 |
| 25.6273 (paper) | -0.003585 | 0.003586 |

## 6. Is the flux zero point 1?

From flux-magnitude pairs only the combination
`ZP = M0 + 2.5·log10(F0)` is determined, where the pair (F0, M0) means
"flux F0 has magnitude M0". The paper's M0 values would match the archive
if F0 were not 1:

| Band | archive ZP | paper M0 | F0 needed = 10^(-0.4·(paper - archive)) |
|---|---|---|---|
| G | 25.62372 | 25.6273 | 0.99671 electron/s |
| BP | 25.33134 | 25.3373 | 0.99453 electron/s |
| RP | 24.77466 | 24.7747 | 0.99996 electron/s |

**Gaia DR3 uses F0 = 1.** Same service:

```sql
SELECT source_id, phot_g_mean_flux, phot_g_mean_mag, phot_bp_mean_flux, phot_bp_mean_mag,
       phot_rp_mean_flux, phot_rp_mean_mag
FROM gaiadr3.gaia_source WHERE source_id IN (1936512041221649536, 1916588203329221632)
```

| source_id | G flux, mag -> ZP | BP flux, mag -> ZP | RP flux, mag -> ZP |
|---|---|---|---|
| 1936512041221649536 | 891989.686209429, 10.811467170715332 -> 25.68737 | 590630.2752852006, 10.910252571105957 -> 25.33854 | 453606.49858021433, 10.606197357177734 -> 24.74790 |
| 1916588203329221632 | 2452598.305254666, 9.713300704956055 -> 25.68737 | 1177471.994666206, 10.161166191101074 -> 25.33854 | 1858975.8977081368, 9.074710845947266 -> 24.74790 |

These equal the published Gaia (E)DR3 Vega zero points G 25.6874,
BP 25.3385, RP 24.7479 with F0 = 1 electron/s. **Not re-read for this
note:** the published values are quoted from memory of Riello et al. 2021,
A&A 649, A3, "Gaia Early Data Release 3: Photometric content and
validation"; check them there before citing.

## 7. Explanations

1. **Typos in the paper, F0 = 1 electron/s** (most likely). G: 25.62**37**
   printed as 25.62**73**; BP: 25.33**1**3 printed as 25.33**7**3; RP
   correct. Consistent with the DR3 convention and with every DR4 table
   checked, including the paper's own `gaiadr4.sso_observation`.
2. **The paper is right and DR4 uses F0 ≠ 1.** Needs F0 = 0.9967 (G),
   0.9945 (BP), 1.0000 (RP) electron/s: different per band and a break from
   DR3. Conversions give the same numbers as explanation 1.
3. **The paper is right and the archive magnitudes are wrong.** Then G
   magnitudes in `gaia_source`, `sso_observation` and the epoch products
   would all be 3.6 mmag too bright, BP 6.0 mmag. Not excluded by the data.

Settled only by DPAC: Evans et al. (2026), or the Gaia DR4 archive
documentation if it states the zero points (not searched yet).

## 8. Side observation

In `tap_schema.columns`, `gaiadr4.sso_observation.g_flux` has UCD
`phot.mag;stat.mean`, although its unit is `'electron'.s**-1` and its
description is "Average calibrated G flux for the transit". `bp_flux` and
`rp_flux` have `phot.flux;...`. Likely a metadata error.

## 9. What `gaia_dr4_experimental` does

It adopts explanation 1: G0 = 25.6237 mag for a flux of 1 electron/s, and
checks that this reproduces every downloaded product's own magnitudes
(within 1e-4 mag) before issuing a light curve. See
[../gaia_dr4_experimental.md](../gaia_dr4_experimental.md), section 4.
