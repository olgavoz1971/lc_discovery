# Gaia DR4, experimental (`gaia_dr4_experimental`)

Expands [schema.md](../schema.md). A sandbox for trying ways to retrieve and
shape Gaia DR4 epoch photometry, separate from the production
[`gaia_dr4`](gaia_dr4.md) provider. It shares no code with `gaia_dr4`, so it
can be changed or removed without affecting that provider. To remove it:
delete `src/lc_discovery/providers/gaia_dr4_experimental/`, this note (and
`docs/providers/gaia_dr4_experimental/`, after moving any finding still open),
`tests/test_lc_providers_gaia_dr4_experimental.py`, and its two lines in
`src/lc_discovery/registry.py`.

Own data group (`data_group = mission_id`, rank 1): it serves a different
product shape from `gaia_dr4`, so a host lists it separately.

## 1. Discovery

Id and name lookup; no cone search.

- **Gaia DR4 id:** `source_id` as digits or `Gaia DR4 <digits>`. Bare digits
  always mean a DR4 id.
- **Gaia DR3 id:** `Gaia DR3 <digits>` (the prefix is required), translated
  to DR4 as below.
- **Name (Simbad):** from Simbad's identifiers, a `Gaia DR4 <id>` if Simbad
  lists one, otherwise the `Gaia DR3 <id>`, passed on as archive id
  `Gaia DR3 <id>` and translated as below.

**DR3 → DR4** (`gaiadr4.dr3_neighbourhood`, checked live 2026-12-07):

```sql
SELECT source_id, dr3_source_id, angular_distance, magnitude_difference
FROM gaiadr4.dr3_neighbourhood
WHERE dr3_source_id = <dr3_source_id> AND probable_match = 'true'
```

One DR3 source can have several DR4 neighbours. For DR3
1936518397773279104 the table lists DR4 1936518397773279104 (0.0066 mas,
Δmag 0.027, `probable_match` true) and DR4 1936518397769758208 (1157.5 mas,
Δmag 1.707, false); both have epoch photometry. Only probable matches are
taken. Of several, the one with the smallest |`magnitude_difference`| is
used. None gives an empty table. A single query joining this table with
`gaia_source` timed out on the server, so the DR4 source is then looked up
by id with the query below.

**By DR4 id** (confirmed live 2026-12-07 against
`https://gea.esac.esa.int/tap-server/tap`):

```sql
SELECT gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, vcr.classifier_best_class_name
FROM gaiadr4.gaia_source AS gs
JOIN gaiadr4.all_source_flags AS f ON gs.source_id = f.source_id
LEFT JOIN gaiadr4.vari_classifier_result AS vcr ON gs.source_id = vcr.source_id
  AND vcr.classifier_name = 'Ovr'
WHERE gs.source_id = <source_id> AND f.has_epoch_photometry = 'true'
```

`gaiadr4.vari_classifier_result` has one row per classifier: for
1936512041221649536 (AA And) `classifier_name` `Ovr` and `OvrCv`, both
`ECL`. Without the `classifier_name` condition each source gave one row per
classifier. `Ovr` is used.

Each source gives **one** catalogue row. The extra column `Sampling` (field
`sampling`) says what one row of the issued light curve is: `CCD`, one CCD
observation (section 4). `transit` is reserved for the archive's per-transit
`EPOCH_PHOTOMETRY` (G, BP, RP) once the data server delivers it. The row has
`filter_name` `Gaia G`: the CCD-level product carries G only.

An earlier `transit` sampling issued the `EPOCH_PHOTOMETRY_CCD` file
unchanged. It was dropped on 2026-12-07: its rows hold `af_*` arrays, so it is
not a plottable light curve (`volightcurve` fails on its array `meta.code`
columns, and the host on its array photometry), and every value it could plot
is in the `CCD` sampling.

`filter_identifier` is **left empty** in search rows. The calibration is
known only once the archive product is downloaded; the search does not
repeat it from configuration.

## 2. Retrieval

Confirmed 2026-12-07 from a real DataLink `links` response
(`source_id` 4295806720): every product the archive advertises has the form

```
https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+<source_id>&RETRIEVAL_TYPE=<TYPE>&LINKING_PARAMETER=SOURCE_ID
```

with, among others, `RETRIEVAL_TYPE` values `EPOCH_PHOTOMETRY` and
`EPOCH_PHOTOMETRY_CCD`. This provider builds that URL directly for
`EPOCH_PHOTOMETRY_CCD` and does not call `links` (which is slow).

Not used, and why:

- `EPOCH_PHOTOMETRY` (FoV-level, G/BP/RP): on 2026-12-07 the data server
  answers HTTP 500 for both GET and POST (astroquery) requests, for two
  different sources. The error page shows the server's own error handler
  failing (`DataRetrievalController.dumpException`:
  `getOutputStream() has already been called`). A server-side fault; retry
  later.
- `links` matching by text: the `links` response labels the products
  `Epoch photometry, ...` and `Epoch photometry CCDs, ...` in `description`
  (with a space), and `semantics` is `#this` for all of them.

## 3. The archive product (`EPOCH_PHOTOMETRY_CCD`)

Inspected 2026-12-07 (`source_id` 30343944744320, 118 transits):

- One row per transit. `sm_obs_time`, `sm_flux`, `sm_flux_error`,
  `sm_flux_over_error`, `sm_mag`: one value each (the sky-mapper CCD).
  `af_obs_time`, `af_flux`, `af_flux_error`, `af_flux_over_error`,
  `af_mag`: arrays of 9 (astrometric-field CCDs); missing entries are
  masked.
- Time: `TIMESYS` `timescale=TCB`, `refposition=BARYCENTER`,
  `timeorigin=2455197.5`; times in days from that origin.
- Flux unit `'electron'.s**-1`.
- One `GROUP name="PHOTCAL" utype="PhotDM:PhotCal"`, `FIELDref`s to every
  `sm_*` and `af_*` column, with PARAMs `filterIdentifier` `GAIA/GAIA4.G`,
  `zeroPointFlux` `3328.164 Jy`, `magnitudeSystem` `Vega`,
  `effectiveWavelength` `6395.0 Angstrom`. No reference magnitude.
- Per-CCD flag arrays (`ccd_acq_flags` 10, `ccd_proc_flags` 20,
  `phot_ccd_proc_flags` 12, `ccd_proc_geom` 1 or 10 entries) do not line up
  one to one with the 1 + 9 observations. Their layout is `TO CONFIRM`.
- The position in the `af_*` arrays is not a fixed AF strip: in one transit
  the first entry is 11.9 s after the SM time, in the next 7.1 s.
- The product can hold two transits with different `transit_id` and
  `transit_acq_flags` but identical SM time and flux (seen once in the 118).
  Both are issued as delivered; their meaning is `TO CONFIRM`.

`volightcurve` (the reader hosts use) does not see this PhotCal: it matches a
GROUP named exactly `photcal` (lower case) and links only the last `FIELDref`
of a GROUP. These are open `volightcurve` issues, described with the other
findings in [gaia_dr4_experimental/findings.md](gaia_dr4_experimental/findings.md).

## 4. What we change

Calibration rule: the filter identifier, Jy zero point, magnitude system and
effective wavelength come **only** from the downloaded product's PhotCal
GROUP. A product without that GROUP, or with an incomplete one (no filter
identifier, no zero-point flux with unit, no magnitude system), is refused
with `ValueError`. Two values the product does not carry are added in
the `CCD` sampling, each explained below: a reference magnitude of 0 for the Jy zero
point, and the G zero point G0 for fluxes in electron/s.

One sampling (`Sampling`; `sampling` in the `lc_key` payload):

**`CCD`** (`ccd` in `lc_key`) - one row per CCD observation (SM or AF),
sorted by time:

| Column | From | Unit, UCD |
|---|---|---|
| `obs_time` | `sm_obs_time` / `af_obs_time[i]` | `d`, `time.epoch` |
| `flux` | `sm_flux` / `af_flux[i]` | archive unit, archive UCD |
| `flux_error` | `sm_flux_error` / `af_flux_error[i]` | archive unit, archive UCD |
| `flux_over_error` | `sm_flux_over_error` / `af_flux_over_error[i]` | archive UCD |
| `mag` | `sm_mag` / `af_mag[i]` | `mag`, archive UCD |
| `ccd_strip` | added: `SM` or `AF`, the focal-plane strip that took the observation | `meta.id` |
| `af_position` | added: `i + 1` for AF, masked for SM (array position, not a strip number) | - |
| `transit_id`, `transit_acq_flags`, `transit_proc_flags` | the transit row, repeated on each of its rows | archive UCD |

**Every issued column has a DESCRIPTION.** A column taken from the archive
carries the archive's own FIELD description; a merged column carries both,
e.g. `flux`: "SM rows (sm_flux): SM flux. AF rows (af_flux): CCD-level G
band fluxes for AF." Explanations follow the archive text without a prefix
(calibration notes on `flux`, `flux_error`, `mag`; "Repeated on every row of
the transit." on the transit columns). Where the archive has no description
the text says `(none in the archive)`. The two added columns, `ccd_strip` and
`af_position`, describe what they hold. Columns
that are not taken from the archive are agreed with the developer before
they are issued.

`ccd_strip` has UCD `meta.id`, so `volightcurve` uses it as the per-epoch
label and a host can tell SM from AF points. Whether SM and AF fluxes agree
is `TO RESEARCH` (deferred).

An AF entry whose time is masked is dropped; other masked values stay masked.
No magnitude error is derived. The per-CCD flag arrays are not carried
(section 3). `TIMESYS` is copied from the product.
`source_id` and `solution_id` are kept as table PARAMs. The file is written
by `volightcurve.write_vo_lightcurve` as TABLEDATA (lower-case `photcal`
GROUPs, which `volightcurve` reads).

The `CCD` sampling issues **two PhotCals**, one per kind of column:

| GROUP | Columns | zeroPointFlux | zeroPointReferenceMagnitude | Converts to |
|---|---|---|---|---|
| `photcal_flux` | `flux`, `flux_error` | `1 electron / s` | **G0 = 25.6273** (official, v3.5) | Gaia G magnitude, official DR4 system |
| `photcal_mag` | `mag` | `3328.164 Jy` (product) | **0** | flux density in Jy |

Both carry the product's `filterIdentifier` (`GAIA/GAIA4.G`),
`magnitudeSystem` (`Vega`) and `effectiveWavelength` (`6395 Angstrom`), and a
`DESCRIPTION` explaining where their values come from (below).

**Reference magnitude 0 (Jy group).** The product declares the zero-point
flux but not the magnitude it belongs to. A Vega zero-point flux is the flux
of a magnitude-0 source, so 0 is used. This is our reading, not an archive
declaration. A reference magnitude declared by a future product is used
instead.

**G0 = 25.6273 (electron/s group): the official DR4 value.** The product
does not carry a zero point for electron/s fluxes. Gaia DR4 publishes two,
both correct for what they describe (flux zero point 1 electron/s, the DR3
convention):

| System | G | BP | RP | Used for |
|---|---|---|---|---|
| Processing, passbands v3.4 | 25.6237 | 25.3313 | 24.7747 | every `mag` column in the DR4 archive |
| Official, passbands v3.5 | 25.6273 | 25.3373 | 24.7747 | the released values; what users should adopt |

G_v3.5 = G_archive + 0.0036, BP + 0.0060, RP + 0.0000. Fluxes do not depend
on the passband version. Sources: arXiv:2612.03531 Sect. 2.1 (both sets;
"These were the zeropoints used for all Gaia processing for DR4 ... more
accurate zeropoints (and passbands) were derived and are the released values
for DR4"); arXiv:2612.02681 Sect. 2.1, footnote 2 ("preliminary value of
ZP_G", 25.6237); arXiv:2612.06191 Sect. 7.1, Eq. (2) (the offsets);
https://www.cosmos.esa.int/web/gaia/dr4-passbands (the offsets);
arXiv:2612.05482 Sect. 2 (prints 25.6273). Quotes and the archive checks:
[gaia_dr4_experimental/gaia_dr4_photometric_calibration.md](gaia_dr4_experimental/gaia_dr4_photometric_calibration.md).

The flux group uses the official value; the `mag` column stays the archive's
(v3.4). **So converting `flux` with `photcal_flux` gives `mag` + 0.0036, not
`mag`.** This is deliberate and is stated in the issued file itself: in the
`DESCRIPTION` of both photcal GROUPs, in the FIELD descriptions of `flux` and
`mag`, and in an `INFO name="photometric_system"` on the RESOURCE, each with
the values and sources. The constants are `GAIA_DR4_G_ZERO_POINT_MAG`
(25.6273) and `GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG` (25.6237) in `config.py`.
(An earlier version of this provider read 25.6273 as a typo for 25.6237; that
was wrong. The evidence it collected is kept in
[gaia_dr4_experimental/gaia_dr4_zero_points_doubts.md](gaia_dr4_experimental/gaia_dr4_zero_points_doubts.md).)

**Checks before issuing.** The product's PhotCal must be for
`GAIA/GAIA4.G`. Its own `mag` and `flux` must give the processing G0: for
every observation with both, `|mag + 2.5·log10(flux) − 25.6237| ≤ 1e-4` mag.
Otherwise nothing is issued (`ValueError` naming the zero point the product
implies): recomputed archive magnitudes would make the texts above wrong. On
`source_id` 30343944744320 (1148 observations, 2026-12-07), `flux` converted
with `photcal_flux` minus `mag` is 0.003584 to 0.003585 mag.

The zero-point unit is written as `electron / s` (astropy generic text), not
the column's VOUnit text `'electron'.s**-1`: `volightcurve` rejects the
VOUnit form as a zero-point unit (its `docs/known_issues.md`, issue 4).

## Cache and refresh

None (`supports_force_refresh=False`, `supports_cache_purge=False`).
