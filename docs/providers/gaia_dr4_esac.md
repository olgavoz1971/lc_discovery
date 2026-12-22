# Gaia DR4 (ESAC) (`gaia_dr4_esac`)

Expands [schema.md](../schema.md). Gaia DR4 epoch photometry from the ESAC
Gaia Archive (`gea.esac.esa.int`).

History: built as `gaia_dr4_experimental`, a sandbox beside the first
`gaia_dr4` provider. On 2026-12-09 `gaia_dr4` was removed and this provider
renamed `gaia_dr4_esac`. The open items of `gaia_dr4` are kept under "Open
items" below. Catalogue rows (`lc_key`) made under either old id no longer
load; search again.

Data group `gaia_dr4_epoch_photometry` (rank 1), formerly `gaia_dr4`'s.

**Coverage.** Sky: all sky. Time: 25 July 2014 (10:30 UTC) to 20 January
2020 (22:00 UTC), 66 months: "Gaia DR4 data is based on data collected
between 25 July 2014 (10:30 UTC) and 20 January 2020 (22:00 UTC) spanning a
period of 66 months of data collection"
([ESA, Gaia DR4 content](https://www.cosmos.esa.int/web/gaia/dr4),
"Background of the data", read 2026-12-09); the same dates for the
photometric time series in arXiv:2612.03525, Sect. 1. In MJD 56863.4375 to
58868.9167, given as `((56863.0, 58869.0),)` (whole days, rounded
outward). AA And's `EPOCH_PHOTOMETRY` file lies inside it (2014-08-20 to
2020-01-09). Spectrum: a rough value, the G band range 330.2 to 1047.0 nm
taken over from the Gaia DR3 coverage (VO Registry record
`ivo://astro.upjs/gaiadr3_eb/q/ssa`); not re-derived from the DR4 passbands.

## 1. Discovery

Id, name and cone lookup. An id or a name, when given, wins over the cone.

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

With `RETRIEVE_N_POINTS_ESTIMATE` switched on (`config.py`; **off** by
default, see `n_points` below) the query also has
`LEFT JOIN gaiadr4.vari_summary AS vs ON gs.source_id = vs.source_id` and
`vs.num_selected_gccd, vs.num_selected_g_fov, vs.num_selected_bp,
vs.num_selected_rp` in the `SELECT` list. Both forms are written out in
section 5, step 2. AA And, 2026-12-09: 4.5 s without, 10.9 s with
`vari_summary`.

`gaiadr4.vari_classifier_result` has one row per classifier: for
1936512041221649536 (AA And) `classifier_name` `Ovr` and `OvrCv`, both
`ECL`. Without the `classifier_name` condition each source gave one row per
classifier. `Ovr` is used.

Each source gives **four** catalogue rows, in this order:

| `Sampling` | `filter_name` | `mag` | Archive file | `lc_key` payload |
|---|---|---|---|---|
| `CCD` | `Gaia G` | `phot_g_mean_mag` | `EPOCH_PHOTOMETRY_CCD` | `sampling` `ccd` |
| `transit` | `Gaia G` | `phot_g_mean_mag` | `EPOCH_PHOTOMETRY` | `sampling` `transit`, `band` `G` |
| `transit` | `Gaia BP` | empty | `EPOCH_PHOTOMETRY` | `sampling` `transit`, `band` `BP` |
| `transit` | `Gaia RP` | empty | `EPOCH_PHOTOMETRY` | `sampling` `transit`, `band` `RP` |

The extra column `Sampling` (field `sampling`) says what one row of the
issued light curve is: `CCD`, one CCD observation; `transit`, one transit
(one field-of-view crossing) in one band (section 4). Bands are told apart
by `filter_name`, as in the other Gaia plugins. `mag` is the mean G
magnitude from `gaia_source`, so it is given on the G rows only.

**`n_points` is switched off by default** (`RETRIEVE_N_POINTS_ESTIMATE =
False` in `config.py`, agreed 2026-12-09): its only source,
`gaiadr4.vari_summary`, has **no indexed column** (TAP_SCHEMA: all 132
columns `indexed = 0`, checked 2026-12-09), so every lookup scans the table
(one id: about 6 s more; 100 ids: 16 to 22 s). Switched off, `n_points` is
empty and `vari_summary` is not queried. The rest of this paragraph describes
it switched on.

**`n_points` is a rough estimate, not the row count.** The exact number of
rows is known only after download; the archive has no exact count before it
(checked 2026-12-08). A rough estimate is better than none, so `n_points`
takes the `gaiadr4.vari_summary` count of observations **selected for the
variability analysis**:

| Catalogue row | `n_points` from | AA And: estimate / issued rows | 30343944744320: estimate / file |
|---|---|---|---|
| `CCD`, Gaia G | `num_selected_gccd` | 1057 / 1197 AF (1334 with SM) | 998 / 1030 AF (1148 with SM) |
| `transit`, Gaia G | `num_selected_g_fov` | 124 / 137 | 116 / 118 |
| `transit`, Gaia BP | `num_selected_bp` | 117 / 122 | 77 / 77 |
| `transit`, Gaia RP | `num_selected_rp` | 117 / 122 | 72 / 72 |

The estimate is at most the number issued, sometimes equal. For the `CCD`
sampling it is furthest off (AA And: 1057 against 1197 AF rows), and more
so if SM is switched on (section 4), since the light curve then also has
one SM row per transit. A source with epoch photometry but no `vari_summary` row gets an
empty `n_points` (e.g. `source_id` 4295806720, checked 2026-12-08). No
other column is added to the catalogue for this. The mapping is
`N_POINTS_ESTIMATE_COLUMNS` in `config.py`, explained there.

Not used: `gaia_source.phot_g_n_obs`/`phot_bp_n_obs`/`phot_rp_n_obs` count
the observations used for the mean photometry, unrelated to the file (AA
And: 731/105/101, while the files hold 1197 AF, 122 BP and 122 RP values).

An earlier `transit` sampling issued the `EPOCH_PHOTOMETRY_CCD` file
unchanged. It was dropped on 2026-12-07: its rows hold `af_*` arrays, so it is
not a plottable light curve (`volightcurve` fails on its array `meta.code`
columns, and the host on its array photometry), and every value it could plot
is in the `CCD` sampling. The present `transit` sampling reads the
archive's own per-transit file instead.

### Cone search

Every source with epoch photometry inside the cone is listed, nearest first,
four rows each (table above). **None is picked**: a cone at a position can
hold neighbours, and the nearest is not always the object wanted.
`distance_arcsec` is the distance from the centre; `ra_deg` and `dec_deg`
are always the catalogue position at epoch **J2017.5** (`ref_epoch`; checked
2026-12-09 on Barnard's star, 4472832822427129472).

**`centre_epoch`** (optional, Julian year, default `None`): the epoch of the
cone centre. Catalogues give positions at different epochs (Simbad at
J2000.0, Gaia DR4 at J2017.5). A star with a high proper motion can then lie
far from the centre at J2017.5. Barnard's star is 181.72" from its J2000.0
position.

- `None`: **no propagation**. The radius and `distance_arcsec` use the
  J2017.5 positions. This is the default; with a wide radius, propagation
  changes little and only costs time.
- An epoch: the Gaia positions are moved to it on the server, then the
  radius and `distance_arcsec` are applied to the moved positions. Barnard's
  star at its J2000.0 position with radius 10": found at 0.0018" with
  `centre_epoch=2000.0`, not found without it.

**`centre_epoch` makes the search slower.** The spatial index covers only the
stored `ra`, `dec`, so the query cannot select on the moved positions
directly. It takes an indexed cone widened by the most a star can move
between the two epochs, `|centre_epoch - 2017.5| x 10.5"/yr` (184" for
2000.0), and propagates every source in it:

```sql
SELECT TOP 100 gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag,
  DISTANCE(ivo_epoch_prop_pos(gs.ra, gs.dec, gs.parallax, gs.pmra, gs.pmdec,
           gs.radial_velocity, gs.ref_epoch, <epoch>), POINT(<ra>, <dec>)) * 3600.0 AS distance_arcsec
FROM gaiadr4.gaia_source AS gs
WHERE 1 = CONTAINS(POINT(gs.ra, gs.dec), CIRCLE(<ra>, <dec>, (<r> + |<epoch> - 2017.5| * 10.5) / 3600))
  AND DISTANCE(ivo_epoch_prop_pos(...same...), POINT(<ra>, <dec>)) <= <r> / 3600
ORDER BY distance_arcsec
```

Without an epoch: `POINT(gs.ra, gs.dec)` instead of `ivo_epoch_prop_pos(...)`,
radius `<r>`, no second condition.

- 10.5"/yr: Barnard's star has the largest known proper motion; its DR4
  total is 10.395"/yr (`pmra` -801.657, `pmdec` 10364.292 mas/yr), rounded
  up (agreed 2026-12-09). Parallax and radial velocity also move a star, by
  far less than the 1.8" of slack this leaves over 17.5 years.
- `ivo_epoch_prop_pos(ra, dec, parallax, pmra, pmdec, radial_velocity,
  ref_epoch, target_epoch) -> POINT` (degrees). The archive's capabilities
  (`https://gea.esac.esa.int/tap-server/tap/capabilities`) list it without
  parameters; the order was found by test on 2026-12-09. With `NULL`
  proper motion or parallax it returns the position unchanged
  (4472832135230718592: 10.2403" before and after). `esdc_epoch_prop_pos`
  takes the same arguments but returns a string in radians; not used.

**Up to four queries.** The cone reads `gaia_source` only. Joining
`all_source_flags` in the cone timed out (HTTP 408 after about 62 s, also as
an `IN` subquery), and the two variability LEFT JOINs made a 10" cone take
41 s instead of 3 to 5 s (2026-12-09). So, for the ids the cone returns:

1. `all_source_flags WHERE source_id IN (...) AND has_epoch_photometry = 'true'`
   (indexed; 100 ids in 3.5 s);
2. `vari_classifier_result WHERE source_id IN (...) AND classifier_name = 'Ovr'`
   (indexed; 3.3 s);
3. only with `RETRIEVE_N_POINTS_ESTIMATE` (off by default):
   `vari_summary WHERE source_id IN (...)`, for `n_points`. The table has
   **no indexed column**: 16 to 22 s for 100 ids, the slowest step.

Steps 2 and 3 run only for sources with epoch photometry. Whole cone search
with `n_points` switched on, measured through `api.search` on 2026-12-09:
10" around Barnard's star, 16.5 s without `centre_epoch`, 34.8 s with
2000.0; 3" around 4472807774175847936, 13.9 s (the same class and
`n_points` as its id lookup). Every query, for AA And, ready for TOPCAT:
section 5, step 2b.

`centre_epoch` must lie in **1900 to 2100** (agreed 2026-12-09); outside,
or not a number, the search raises `ValueError`. At 1900 the margin is
1233.75" (0.34 deg).

`TOP 100` (`max_discovery_catalog_rows`) counts `gaia_source` rows, with or
without epoch photometry. A full cone is marked "may be truncated" ("Gaia DR4
sources").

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
`EPOCH_PHOTOMETRY_CCD`. This plugin builds that URL directly for both
(`CCD` sampling: `EPOCH_PHOTOMETRY_CCD`; `transit`: `EPOCH_PHOTOMETRY`) and
does not call `links`.

`links` is the proper route but slow. On 2026-12-08, for AA And,
`https://gea.esac.esa.int/data-server/datalink/links?ID=Gaia+DR4+1936512041221649536&RELEASE=Gaia+DR4`
took 328 s (456 s without `RELEASE`) and returned 9 products (7455 bytes).
Its `access_url` for `EPOCH_PHOTOMETRY` and `EPOCH_PHOTOMETRY_CCD` equals
the URL this plugin builds (spike `spikes/check_datalink_urls.py`, outside
the package; exit code 0 = match).

`EPOCH_PHOTOMETRY` answered HTTP 500 on 2026-12-07 (a server-side fault:
`DataRetrievalController.dumpException`, `getOutputStream() has already been
called`) and works since 2026-12-08.

Each transit row downloads the whole `EPOCH_PHOTOMETRY` file (G, BP and RP
together) and issues one band; there is no cache, so fetching G, BP and RP
downloads it three times. This is how the Gaia DR3 ARI plugin works too
(`gaia_dr3_ari`: one file per source, one band table kept, no cache).

Not used, and why:

- `links` matching by text: the `links` response labels the products
  `Epoch photometry, ...` and `Epoch photometry CCDs, ...` in `description`
  (with a space), and `semantics` is `#this` for all of them.

## 3. The archive files

### `EPOCH_PHOTOMETRY_CCD` (CCD sampling)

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

### `EPOCH_PHOTOMETRY` (transit sampling)

Inspected 2026-12-08 (AA And, Gaia DR4 1936512041221649536; file 32544
bytes, `BINARY2`, 137 rows; also `source_id` 30343944744320, 118 rows):

- One row per transit, the same `transit_id`s as `EPOCH_PHOTOMETRY_CCD`.
- Per band, one value per transit: `g_obs_time`, `g_flux`, `g_flux_error`,
  `g_flux_over_error`, `g_mag`, `g_n_obs`; `bp_*` and `rp_*` the same
  without `n_obs`. A band without a measurement in a transit has an empty
  time (AA And: G 137, BP 122, RP 122 transits with a time).
- `transit_acq_flags`, `transit_proc_flags` per row; arrays
  `phot_ccd_proc_flags` (12) and `xp_ccd_info_flags` (2).
- Same `TIMESYS` and flux unit as the CCD file.
- Three `GROUP name="PHOTCAL"`, one per band, each with `FIELDref`s to its
  band's columns (G also to `g_n_obs`), `magnitudeSystem` `Vega`, no
  reference magnitude:

  | `filterIdentifier` | `zeroPointFlux` | `effectiveWavelength` |
  |---|---|---|
  | `GAIA/GAIA4.G` | 3328.164 Jy | 6395.0 Angstrom |
  | `GAIA/GAIA4.Gbp` | 3663.729 Jy | 5202.0 Angstrom |
  | `GAIA/GAIA4.Grp` | 2620.688 Jy | 7856.5 Angstrom |

- `<band>_mag + 2.5·log10(<band>_flux)` is the processing zero point:
  G 25.62371–25.62372, BP 25.33134, RP 24.77466.
- On AA And, `g_n_obs` equals the number of AF entries with a time in the
  CCD file for every transit, and `g_obs_time` their mean time.
  `g_flux` / mean AF flux: median 0.99999 (0.9948 to 1.0011); `g_flux` /
  `sm_flux`: median 0.991 (0.746 to 1.053). So the transit G flux is built
  from AF only. Part of the deferred SM-versus-AF question (`TO RESEARCH`).

`volightcurve` (the reader hosts use) does not see these PhotCals: it matches a
GROUP named exactly `photcal` (lower case) and links only the last `FIELDref`
of a GROUP. These are open `volightcurve` issues, described with the other
findings in [gaia_dr4_esac/findings.md](gaia_dr4_esac/findings.md).

## 4. What we change

Calibration rule: the filter identifier, Jy zero point, magnitude system and
effective wavelength come **only** from the downloaded product's PhotCal
GROUP. A product without that GROUP, or with an incomplete one (no filter
identifier, no zero-point flux with unit, no magnitude system), is refused
with `ValueError`. Values the product does not carry are added in both
samplings, each explained below: a reference magnitude of 0 for the Jy zero
point, the band's two zero points (v3.4 and v3.5) for fluxes in electron/s, and
a LinearFlux calibration of the flux to Jy.

Two samplings (`Sampling`; `sampling` in the `lc_key` payload):

**`CCD`** (`ccd` in `lc_key`) - one row per CCD observation, sorted by
time. **SM is left out by default:** each AF entry is a row; the SM
observation of each transit is a row only when the hard-coded switch
`CCD_SAMPLING_INCLUDE_SM` in `config.py` is True (currently **False**, set
2026-12-08). Reason: the SM flux of a transit differs from its AF fluxes
more than the AF fluxes differ among themselves. On AA And the archive's
transit `g_flux` / `sm_flux` has median 0.991 (0.746 to 1.053), while
`g_flux` / mean AF flux has median 0.99999 (0.9948 to 1.0011): the archive
builds the transit G flux from AF only (section 3). Whether SM may be mixed
with AF is `TO RESEARCH` (deferred). With SM left out the `sm_*` columns are
neither required nor read.

The columns are the same either way (the `sm_*` sources apply only with SM
switched on):

| Column | From | Unit, UCD |
|---|---|---|
| `obs_time` | `sm_obs_time` / `af_obs_time[i]` | `d`, `time.epoch` |
| `flux` | `sm_flux` / `af_flux[i]` | archive unit, archive UCD |
| `flux_error` | `sm_flux_error` / `af_flux_error[i]` | archive unit, archive UCD |
| `flux_over_error` | `sm_flux_over_error` / `af_flux_over_error[i]` | archive UCD |
| `mag` | `sm_mag` / `af_mag[i]` | `mag`, archive UCD |
| `mag_error` | added: calculated from `flux_over_error` (below) | `mag`, `stat.error;` + UCD of `mag` |
| `ccd_strip` | added: `SM` or `AF`, the focal-plane strip that took the observation (`AF` on every row with SM left out) | `meta.id` |
| `af_position` | added: `i + 1` for AF, masked for SM (array position, not a strip number) | - |
| `transit_id`, `transit_acq_flags`, `transit_proc_flags` | the transit row, repeated on each of its rows | archive UCD |

**Every issued column has a DESCRIPTION.** A column taken from the archive
carries the archive's own FIELD description, e.g. `flux`: "AF rows
(af_flux): CCD-level G band fluxes for AF."; with SM switched on, both:
"SM rows (sm_flux): SM flux. AF rows (af_flux): ...". With SM left out,
`ccd_strip` adds "This light curve holds AF observations only; SM
observations are left out." and `af_position` drops "empty for SM rows".
Explanations follow the archive text without a prefix
(calibration notes on `flux`, `flux_error`, `mag`; "Repeated on every row of
the transit." on the transit columns). Where the archive has no description
the text says `(none in the archive)`. The added columns, `mag_error`,
`ccd_strip` and `af_position`, describe what they hold. Columns
that are not taken from the archive are agreed with the developer before
they are issued.

`ccd_strip` has UCD `meta.id`, so `volightcurve` uses it as the per-epoch
label (also when every row is `AF`) and, with SM switched on, a host can
tell SM from AF points. Whether SM and AF fluxes agree
is `TO RESEARCH` (deferred).

**`transit`** (`transit` in `lc_key`, with `band` `G`, `BP` or `RP`) - one
band of `EPOCH_PHOTOMETRY`, one row per transit that has a time in that
band, sorted by time:

| Column | From | Unit, UCD |
|---|---|---|
| `obs_time` | `<band>_obs_time` | `d`, archive UCD |
| `flux` | `<band>_flux` | archive unit, archive UCD |
| `flux_error` | `<band>_flux_error` | archive unit, archive UCD |
| `flux_over_error` | `<band>_flux_over_error` | archive UCD |
| `mag` | `<band>_mag` | `mag`, archive UCD |
| `mag_error` | added: calculated from `flux_over_error` (below) | `mag`, `stat.error;` + UCD of `mag` |
| `n_obs` | `g_n_obs` (G only) | archive UCD |
| `transit_id`, `transit_acq_flags`, `transit_proc_flags` | the transit row | archive UCD |

`<band>` is `g`, `bp` or `rp`. Every column carries the archive's own
description; `flux`, `flux_error` and `mag` add the calibration note of
their band. Only `mag_error` is added. The flag arrays `phot_ccd_proc_flags` and
`xp_ccd_info_flags` are not carried (layout unknown). The PhotCal used is
the file's GROUP whose `filterIdentifier` is the band's (`GAIA/GAIA4.G`,
`GAIA/GAIA4.Gbp`, `GAIA/GAIA4.Grp`); none, or more than one, is refused.
`volightcurve` takes `transit_acq_flags` as the per-epoch label (the
leftmost `meta.code` column not unique per row; `transit_id` is unique).

AA And (2026-12-08): G 137 rows, BP 122, RP 122.

An AF entry whose time is masked is dropped; other masked values stay masked.
The per-CCD flag arrays are not carried (section 3). `TIMESYS` is copied from the product.
`source_id` and `solution_id` are kept as table PARAMs. The file is written
by `volightcurve.write_vo_lightcurve` as TABLEDATA (lower-case `photcal`
GROUPs, which `volightcurve` reads).

**`mag_error` is not an archive column.** The archive gives no magnitude error,
but it lists `flux_over_error` in the same PhotCal GROUP as the magnitude, so
the error can be calculated from the archive file. The plugin adds the column:
`mag_error = 2.5/ln(10) / flux_over_error`, calculated by `volightcurve`
(`snr_to_mag_err`). It is first-order error propagation, without the
uncertainty of the zero point, and it means little at a signal-to-noise ratio
of a few or less. The cell is empty where `mag` is empty, or where
`flux_over_error` is empty, zero or negative. The FIELD description says how
the column is calculated and where it fails.

**Annotation (proposed light-curve annotation, `lightcurve-annotation`,
commit `8d67746`, sections 3.2 and 3.3, example 5.1).** Each issued light curve
is one measurement, one `GROUP name="measure"`: `flux` and `mag` are one value,
with `flux_error`, `flux_over_error` (`stat.snr;phot.flux`), `mag_error`,
`obs_time`, and the flags `transit_acq_flags` and `transit_proc_flags`
(`meta.code.qual`). The `PHOTCAL` GROUPs list values only (values for G; BP
and RP below):

| GROUP | Value | `zeroPointType` | zeroPointFlux | referenceMagnitude | `photCalIdentifier` |
|---|---|---|---|---|---|
| processing | `flux` | `Pogson` | `1 'electron'.s**-1` | **25.6237 mag** (v3.4) | `GAIA/GAIA4.G/Vega/v3.4` |
| official | `flux` | `Pogson` | `1 'electron'.s**-1` | **25.6273 mag** (v3.5) | `GAIA/GAIA4.G/Vega/v3.5` |
| linear | `flux` | `LinearFlux` | `3328.164 Jy` (product) | `1.77615e10 'electron'.s**-1` | `GAIA/GAIA4.G/Jy` |
| `photcal_mag` | `mag` | `Pogson` | `3328.164 Jy` (product) | **0** | none |

The proposal marks no group as preferred (3.3, "Refined calibrations"; a
client chooses by `photCalIdentifier`) and keeps such a mark an open issue. As
an experiment (volightcurve conventions, rule 5.18), the official v3.5 group is
written with `ucd="phot;meta.main"`: the calibration lc_discovery recommends.
Its DESCRIPTION says so. The host application converts with it and warns that
the flux has other calibrations. The identifiers are ours; each
DESCRIPTION says so. All groups carry the product's `filterIdentifier`,
`magnitudeSystem` (`Vega`) and `effectiveWavelength`, and a `DESCRIPTION`
explaining where their values come from. For a `transit` BP or RP light curve
the same rule gives 25.3313 / 25.3373 (BP) or 24.7747 / 24.7747 (RP), the
band's own Jy zero point (3663.729 or 2620.688), and a LinearFlux reference of
1.35681e10 or 8.12606e9 electron/s.

**Reference magnitude 0 (`photcal_mag`).** The product declares the zero-point
flux but not the magnitude it belongs to. A Vega zero-point flux is the flux
of a magnitude-0 source, so 0 is used. This is our reading, not an archive
declaration. A reference magnitude m0 declared by a future product is used
instead (and the LinearFlux reference becomes 10^(0.4·(ZP_v3.4 − m0))).

**LinearFlux group: our arbitrary choice.** f [Jy] = 3328.164 · flux /
10^(0.4 · 25.6237) (PhotDM 1.1, Eq. 30), so it gives the same Jy as `mag` with
`photcal_mag`. It reads the product's 3328.164 Jy as the flux of a
magnitude-0 source on the processing zero point, with which the `mag` column
was computed; the archive does not say so. The reference is written with six
significant digits, as in the proposal's example 5.1. An alternative is the
`c_nu` of ESA's passband files (`zeropt_v3.4.txt`, `zeropt_v3.5.txt` in
`gaia-dr4-passbands-20261218.zip`; last column, read in W m⁻² Hz⁻¹ for
1 electron/s, which reproduces ESA's ZpAB). For a Vega magnitude-0 source it
gives:

| Band | product | `c_nu`, v3.4 | `c_nu`, v3.5 |
|---|---|---|---|
| G | 3328.164 Jy | 3336.45 Jy | 3336.96 Jy |
| BP | 3663.729 Jy | 3674.76 Jy | 3679.05 Jy |
| RP | 2620.688 Jy | 2626.81 Jy | 2622.95 Jy |

The DESCRIPTION of the group names the alternative. Which one ESA means is
open (it may be asked).

**The two Pogson groups: both published zero points.** The product does not
carry a zero point for electron/s fluxes. Gaia DR4 publishes two,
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
[gaia_dr4_esac/gaia_dr4_photometric_calibration.md](gaia_dr4_esac/gaia_dr4_photometric_calibration.md).

The `mag` column stays the archive's (v3.4). **So converting `flux` with the
v3.4 group gives `mag`, with the v3.5 group `mag` + 0.0036 (G), + 0.0060 (BP),
+ 0.0000 (RP).** This is stated in the issued file itself: in the
`DESCRIPTION` of the photcal GROUPs, in the FIELD descriptions of `flux` and
`mag`, and in an `INFO name="photometric_system"` on the RESOURCE, each with
the values and sources. The constants are in `config.py`:
`GAIA_DR4_BANDS` (code, filter, column prefix, both zero points per band),
with `GAIA_DR4_G_ZERO_POINT_MAG` (25.6273),
`GAIA_DR4_G_PROCESSING_ZERO_POINT_MAG` (25.6237) and the BP and RP pairs.
(An earlier version of this provider read 25.6273 as a typo for 25.6237; that
was wrong. The evidence it collected is kept in
[gaia_dr4_esac/gaia_dr4_zero_points_doubts.md](gaia_dr4_esac/gaia_dr4_zero_points_doubts.md).)

**Checks before issuing.** The PhotCal used must be for the band issued
(`CCD`: the file's one GROUP must be `GAIA/GAIA4.G`).

*Optional, temporary (data-sniffing experiment):* the product's own `mag`
and `flux` must give the band's processing zero point: for every
observation with both, `|mag + 2.5·log10(flux) − ZP_proc| ≤ 1e-4` mag
(G 25.6237, BP 25.3313, RP 24.7747). Otherwise nothing is issued
(`ValueError` naming the zero point the product implies): recomputed archive
magnitudes would make the texts above wrong. It is not needed to retrieve
the data. Switch: `CHECK_PROCESSING_ZERO_POINT` in `config.py` (on). On
`source_id` 30343944744320 (1148 observations, 2026-12-07), `flux` converted
with the official (v3.5) zero point minus `mag` is 0.003584 to 0.003585 mag. On AA And
`EPOCH_PHOTOMETRY` (2026-12-08): G 0.003584 to 0.003585, BP 0.005961 to
0.005962, RP 0.000043 to 0.000044.

**Zero-point unit.** The zero-point flux of the two Pogson groups and the
LinearFlux reference carry the flux columns' own unit text, `'electron'.s**-1`, as the product declares it on
its flux FIELDs. One spelling per file: until 2026-12-08 the plugin wrote
`electron / s` on the zero point and `'electron'.s**-1` on the columns, and
Astropy then read the two as different units, so flux could not be
converted (`volightcurve` `docs/known_issues.md`, issues 4 and 5). Before
that change `volightcurve` read the VOUnit text in the wrong syntax (issue 4,
fixed in the `volightcurve` working tree, not yet committed). Known
limitation (issue 5): a process that read a file with unquoted `electron`
(TESS style) before a Gaia file may still fail to convert Gaia flux.

The tests check every issued light curve with
`VOLightCurve.calibration_problems()` in a fresh Python process. The plugin
does not call it when issuing.

## 5. Recipe: AA And by hand (TOPCAT and terminal)

Reproduces, step by step, what the `gaia_dr4_esac` plugin does with
the Gaia Archive's data. Example: V* AA And, Gaia
DR3 1936512041221649536, whose Gaia DR4 `source_id` is the same number. All
results below were obtained on 2026-12-08, unless a step gives another date.

**TOPCAT:** for the ADQL, use *VO → Table Access Protocol (TAP) Query*,
service URL `https://gea.esac.esa.int/tap-server/tap`. For a file, use
*File → Load Table*, *Location*: paste the URL or the path.
**Terminal:** run the `curl` commands. The TAP ones return CSV.

### Step 1. Gaia DR3 id → Gaia DR4 id

Only needed when you start from a Simbad name or a Gaia DR3 id. With a DR4
id, go to step 2.

```sql
SELECT source_id, dr3_source_id, angular_distance, magnitude_difference
FROM gaiadr4.dr3_neighbourhood
WHERE dr3_source_id = 1936512041221649536 AND probable_match = 'true'
```

```bash
curl -sS -X POST https://gea.esac.esa.int/tap-server/tap/sync \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=SELECT source_id, dr3_source_id, angular_distance, magnitude_difference FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id = 1936512041221649536 AND probable_match = 'true'"
```

Result:

```
source_id,dr3_source_id,angular_distance,magnitude_difference
1936512041221649536,1936512041221649536,0.20907491,-0.013170242
```

One row, so the DR4 id is `1936512041221649536`. If there are several rows,
the plugin takes the one with the smallest |`magnitude_difference`|. With
none, it stops (empty search result).

### Step 2. Discovery: the catalogue row

As the plugin queries it by default (`n_points` switched off):

```sql
SELECT gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, vcr.classifier_best_class_name
FROM gaiadr4.gaia_source AS gs
JOIN gaiadr4.all_source_flags AS f ON gs.source_id = f.source_id
LEFT JOIN gaiadr4.vari_classifier_result AS vcr ON gs.source_id = vcr.source_id
  AND vcr.classifier_name = 'Ovr'
WHERE gs.source_id = 1936512041221649536 AND f.has_epoch_photometry = 'true'
```

```bash
curl -sS -X POST https://gea.esac.esa.int/tap-server/tap/sync \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=SELECT gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, vcr.classifier_best_class_name FROM gaiadr4.gaia_source AS gs JOIN gaiadr4.all_source_flags AS f ON gs.source_id = f.source_id LEFT JOIN gaiadr4.vari_classifier_result AS vcr ON gs.source_id = vcr.source_id AND vcr.classifier_name = 'Ovr' WHERE gs.source_id = 1936512041221649536 AND f.has_epoch_photometry = 'true'"
```

Result (2026-12-09, 4.5 s):

```
source_id,ra,dec,phot_g_mean_mag,classifier_best_class_name
1936512041221649536,346.34516631261863,47.67629010192446,10.798297,ECL
```

With `RETRIEVE_N_POINTS_ESTIMATE` switched on, the plugin also reads the
`n_points` estimate from `vari_summary` (no index; 10.9 s):

```sql
SELECT gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, vcr.classifier_best_class_name,
  vs.num_selected_gccd, vs.num_selected_g_fov, vs.num_selected_bp, vs.num_selected_rp
FROM gaiadr4.gaia_source AS gs
JOIN gaiadr4.all_source_flags AS f ON gs.source_id = f.source_id
LEFT JOIN gaiadr4.vari_classifier_result AS vcr ON gs.source_id = vcr.source_id
  AND vcr.classifier_name = 'Ovr'
LEFT JOIN gaiadr4.vari_summary AS vs ON gs.source_id = vs.source_id
WHERE gs.source_id = 1936512041221649536 AND f.has_epoch_photometry = 'true'
```

```bash
curl -sS -X POST https://gea.esac.esa.int/tap-server/tap/sync \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=SELECT gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, vcr.classifier_best_class_name, vs.num_selected_gccd, vs.num_selected_g_fov, vs.num_selected_bp, vs.num_selected_rp FROM gaiadr4.gaia_source AS gs JOIN gaiadr4.all_source_flags AS f ON gs.source_id = f.source_id LEFT JOIN gaiadr4.vari_classifier_result AS vcr ON gs.source_id = vcr.source_id AND vcr.classifier_name = 'Ovr' LEFT JOIN gaiadr4.vari_summary AS vs ON gs.source_id = vs.source_id WHERE gs.source_id = 1936512041221649536 AND f.has_epoch_photometry = 'true'"
```

Result:

```
source_id,ra,dec,phot_g_mean_mag,classifier_best_class_name,num_selected_gccd,num_selected_g_fov,num_selected_bp,num_selected_rp
1936512041221649536,346.34516631261863,47.67629010192446,10.798297,ECL,1057,124,117,117
```

The four catalogue rows take `ra_deg`, `dec_deg`, `mag` (G rows) and
`object_class` from this, and, when switched on, `n_points` as a rough
estimate: 1057 (`CCD`), 124 (`transit` G), 117 (BP), 117 (RP); section 1.
No row means the source has no epoch photometry, and the plugin returns an
empty table.

### Step 2b. Discovery by cone (instead of steps 1 and 2)

Centre: AA And's Simbad position, which is at epoch J2000.0 (Simbad `basic`,
`ra` 346.34518681106, `dec` 47.6763108433, `coo_bibcode`
2020yCat.1350....0G; queried 2026-12-09 on
`https://simbad.harvard.edu/simbad/sim-tap/sync`). Radius 10". All results
below: 2026-12-09.

**2b.1 The cone, without `centre_epoch`** (the default; distances at the
Gaia DR4 epoch J2017.5):

```sql
SELECT TOP 100 gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag,
  DISTANCE(POINT(gs.ra, gs.dec), POINT(346.34518681106, 47.6763108433)) * 3600.0 AS distance_arcsec
FROM gaiadr4.gaia_source AS gs
WHERE 1 = CONTAINS(POINT(gs.ra, gs.dec), CIRCLE(346.34518681106, 47.6763108433, 0.002777777777777778))
ORDER BY distance_arcsec
```

```bash
curl -sS -X POST https://gea.esac.esa.int/tap-server/tap/sync \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=SELECT TOP 100 gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, DISTANCE(POINT(gs.ra, gs.dec), POINT(346.34518681106, 47.6763108433)) * 3600.0 AS distance_arcsec FROM gaiadr4.gaia_source AS gs WHERE 1 = CONTAINS(POINT(gs.ra, gs.dec), CIRCLE(346.34518681106, 47.6763108433, 0.002777777777777778)) ORDER BY distance_arcsec"
```

Result (1.9 s):

```
source_id,ra,dec,phot_g_mean_mag,distance_arcsec
1936512041221649536,346.34516631261863,47.67629010192446,10.798297,0.08968981109962632
1936512041218078592,346.3421382010094,47.676356222389394,18.55257,7.391467658339864
1936512041218082304,346.34862678464026,47.675779764628764,19.169046,8.554730081650323
1936512041221649664,346.34388020931897,47.67399605349662,16.998669,8.91482540798481
```

**2b.2 The same cone with `centre_epoch=2000.0`.** The Gaia positions are
moved to J2000.0 before the radius and the distance are applied. The
indexed cone is widened by (2017.5 - 2000.0) x 10.5" = 183.75", so its
radius is (10 + 183.75) / 3600 = 0.05381944444444445 deg:

```sql
SELECT TOP 100 gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag,
  DISTANCE(ivo_epoch_prop_pos(gs.ra, gs.dec, gs.parallax, gs.pmra, gs.pmdec, gs.radial_velocity, gs.ref_epoch, 2000.0),
           POINT(346.34518681106, 47.6763108433)) * 3600.0 AS distance_arcsec
FROM gaiadr4.gaia_source AS gs
WHERE 1 = CONTAINS(POINT(gs.ra, gs.dec), CIRCLE(346.34518681106, 47.6763108433, 0.05381944444444445))
  AND DISTANCE(ivo_epoch_prop_pos(gs.ra, gs.dec, gs.parallax, gs.pmra, gs.pmdec, gs.radial_velocity, gs.ref_epoch, 2000.0),
               POINT(346.34518681106, 47.6763108433)) <= 0.002777777777777778
ORDER BY distance_arcsec
```

```bash
curl -sS -X POST https://gea.esac.esa.int/tap-server/tap/sync \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=SELECT TOP 100 gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, DISTANCE(ivo_epoch_prop_pos(gs.ra, gs.dec, gs.parallax, gs.pmra, gs.pmdec, gs.radial_velocity, gs.ref_epoch, 2000.0), POINT(346.34518681106, 47.6763108433)) * 3600.0 AS distance_arcsec FROM gaiadr4.gaia_source AS gs WHERE 1 = CONTAINS(POINT(gs.ra, gs.dec), CIRCLE(346.34518681106, 47.6763108433, 0.05381944444444445)) AND DISTANCE(ivo_epoch_prop_pos(gs.ra, gs.dec, gs.parallax, gs.pmra, gs.pmdec, gs.radial_velocity, gs.ref_epoch, 2000.0), POINT(346.34518681106, 47.6763108433)) <= 0.002777777777777778 ORDER BY distance_arcsec"
```

Result (3.0 s):

```
source_id,ra,dec,phot_g_mean_mag,distance_arcsec
1936512041221649536,346.34516631261863,47.67629010192446,10.798297,6.975193042964194E-4
1936512041218078592,346.3421382010094,47.676356222389394,18.55257,7.293196065282683
1936512041218082304,346.34862678464026,47.675779764628764,19.169046,8.585511570204302
1936512041221649664,346.34388020931897,47.67399605349662,16.998669,8.814869605246978
```

The same four sources. AA And moves from 0.0897" to 0.0007": Simbad's
position comes from Gaia (`coo_bibcode` 2020yCat.1350....0G) at J2000.0. AA And's proper motion is small
(Simbad `pmra` -2.849, `pmdec` -4.274 mas/yr), so here the epoch changes the
distances only slightly; for Barnard's star it decides whether the star is
found at all (section 1, "Cone search").

**2b.3 Which of them have epoch photometry** (the ids from 2b.1 or 2b.2):

```sql
SELECT source_id FROM gaiadr4.all_source_flags
WHERE source_id IN (1936512041221649536, 1936512041218078592, 1936512041218082304, 1936512041221649664)
  AND has_epoch_photometry = 'true'
```

```bash
curl -sS -X POST https://gea.esac.esa.int/tap-server/tap/sync \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=SELECT source_id FROM gaiadr4.all_source_flags WHERE source_id IN (1936512041221649536, 1936512041218078592, 1936512041218082304, 1936512041221649664) AND has_epoch_photometry = 'true'"
```

Result (2.4 s): all four.

```
source_id
1936512041218078592
1936512041221649536
1936512041221649664
1936512041218082304
```

**2b.4 The class** (only for the ids from 2b.3):

```sql
SELECT source_id, classifier_best_class_name FROM gaiadr4.vari_classifier_result
WHERE source_id IN (1936512041221649536, 1936512041218078592, 1936512041218082304, 1936512041221649664)
  AND classifier_name = 'Ovr'
```

```bash
curl -sS -X POST https://gea.esac.esa.int/tap-server/tap/sync \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=SELECT source_id, classifier_best_class_name FROM gaiadr4.vari_classifier_result WHERE source_id IN (1936512041221649536, 1936512041218078592, 1936512041218082304, 1936512041221649664) AND classifier_name = 'Ovr'"
```

Result (2.0 s): only AA And has a class.

```
source_id,classifier_best_class_name
1936512041221649536,ECL
```

**2b.5 `n_points` estimate, only with `RETRIEVE_N_POINTS_ESTIMATE`** (off by
default; `vari_summary` has no index):

```sql
SELECT source_id, num_selected_gccd, num_selected_g_fov, num_selected_bp, num_selected_rp
FROM gaiadr4.vari_summary
WHERE source_id IN (1936512041221649536, 1936512041218078592, 1936512041218082304, 1936512041221649664)
```

```bash
curl -sS -X POST https://gea.esac.esa.int/tap-server/tap/sync \
  --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" \
  --data-urlencode "QUERY=SELECT source_id, num_selected_gccd, num_selected_g_fov, num_selected_bp, num_selected_rp FROM gaiadr4.vari_summary WHERE source_id IN (1936512041221649536, 1936512041218078592, 1936512041218082304, 1936512041221649664)"
```

Result (14.7 s for four ids): only AA And has a row.

```
source_id,num_selected_gccd,num_selected_g_fov,num_selected_bp,num_selected_rp
1936512041221649536,1057,124,117,117
```

The plugin makes four catalogue rows per source from these (section 1),
16 rows here, nearest source first. Positions (`ra_deg`, `dec_deg`) are the
J2017.5 values from 2b.1 or 2b.2; `distance_arcsec` is from the cone used.

### Step 3. Download the archive file (`EPOCH_PHOTOMETRY_CCD`)

```bash
curl -sS -o aa_and_ccd.xml \
  -w "HTTP %{http_code}, %{size_download} bytes, %{content_type}\n" \
  "https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+1936512041221649536&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY_CCD&LINKING_PARAMETER=SOURCE_ID"
```

Result: `HTTP 200, 77245 bytes, application/x-votable+xml`, after about 28 s.
The file is a VOTable 1.4 serialised as `BINARY2`, with 137 rows (one per
transit). In TOPCAT, load the same URL or `aa_and_ccd.xml`. Its layout is in
section 3.

### Step 4 (optional). Check the archive's zero point (TOPCAT)

Not needed to retrieve the data: skip to step 5. This is a temporary check
from our data-sniffing experiment, which the plugin runs while
`CHECK_PROCESSING_ZERO_POINT` in `config.py` is on. On the archive table, add
a column with the expression:

```
sm_mag + 2.5*log10(sm_flux)
```

Result: from 25.62371 to 25.62372 on all 137 rows, the processing zero point
(v3.4). With the switch on, the plugin refuses a file where this differs
from 25.6237 by more than 1e-4 mag (section 4).

### Step 5. One row per CCD (the plugin's code)

TOPCAT cannot unroll the `af_*` arrays into rows, so this step runs the
plugin's function on the file from step 3. Use any Python environment with
`lc_discovery` installed:

```bash
python - <<'EOF'
from pathlib import Path
from lc_discovery.providers.gaia_dr4_esac.fetch_metadata import flatten_ccd_product

raw = Path("aa_and_ccd.xml").read_bytes()
out = flatten_ccd_product(raw, source_id=1936512041221649536,
                          ra_deg=346.34516631261863, dec_deg=47.67629010192446)
Path("aa_and_ccd_flat.vot").write_bytes(out)
EOF
```

The coordinates are the `ra` and `dec` from step 2. With SM left out (the
default, section 4) the output is byte-identical (352508 bytes, checked
2026-12-08) to what the package
issues for the `CCD` catalogue row: with
`t = search("gaia_dr4_esac", archive_id="1936512041221649536")`,
`fetch(t["lc_key"][t["sampling"] == "CCD"][0])` (the package returns the
four rows in its own order, not the plugin's: on 2026-12-08 the BP row came
first).

Result: 1197 rows, all with `ccd_strip` = `AF` (AF entries without a time
are dropped). With `CCD_SAMPLING_INCLUDE_SM = True`: 1334 rows (391404
bytes), 137 of them `SM`, one per transit. Check in TOPCAT on
`aa_and_ccd_flat.vot`:

| Expression | Result | Meaning |
|---|---|---|
| `25.6273 - 2.5*log10(flux) - mag` | 0.003584 to 0.003585 | the v3.5 flux PhotCal gives `mag` + 0.0036 (section 4) |

### Step 6. Transit light curves (`EPOCH_PHOTOMETRY`)

```bash
curl -sS -o aa_and_epoch.xml \
  -w "HTTP %{http_code}, %{size_download} bytes, %{content_type}\n" \
  "https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+1936512041221649536&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&LINKING_PARAMETER=SOURCE_ID"
```

Result: a `BINARY2` VOTable of 32544 bytes, 137 rows (one per transit), G, BP
and RP side by side (section 3). In TOPCAT, one band is the file with a row
subset, e.g. `!NULL_bp_obs_time` for BP (122 rows), and the columns
`bp_obs_time`, `bp_flux`, `bp_flux_error`, `bp_flux_over_error`, `bp_mag`,
`transit_id`, `transit_acq_flags`, `transit_proc_flags`. The plugin's code,
one band per call:

```bash
python - <<'EOF'
from pathlib import Path
from lc_discovery.providers.gaia_dr4_esac.fetch_metadata import issue_transit_band

raw = Path("aa_and_epoch.xml").read_bytes()
for band in ("G", "BP", "RP"):
    out = issue_transit_band(raw, source_id=1936512041221649536, band_code=band,
                             ra_deg=346.34516631261863, dec_deg=47.67629010192446)
    Path(f"aa_and_transit_{band}.vot").write_bytes(out)
EOF
```

Result: G 137 rows (44257 bytes), BP 122 (37982), RP 122 (38077). Check in
TOPCAT on `aa_and_transit_BP.vot`: `25.3373 - 2.5*log10(flux) - mag` is
0.005961 to 0.005962 (BP: official minus processing zero point).

## Period and epoch

**Only from this archive.** Period and epoch must come from the provider of
the light curve (agreed 2026-12-10); a caller may take them from VSX or
elsewhere, but this plugin never does. The archive's light-curve files carry
none (AA And's `EPOCH_PHOTOMETRY` file: only provenance and PhotCal PARAMs),
so they come from the archive's `gaiadr4.vari_*` tables and are written into
the issued light curve, at fetch, as TABLE PARAMs:

- `period` (`double`, `d`, UCD `src.var;time.period`);
- `epoch` (`double`, `d`, UCD `time.epoch`, `ref="ts"`): in the frame of the
  time column, BJD(TCB) - 2455197.5, as the archive gives it (as in
  `gaia_dr3_veb`). `volightcurve` resolves it through the TIMESYS
  (`get_epoch_jd()`);
- eclipsing binaries only: `primary_eclipse_phase` (UCD `time.phase`).

Each PARAM's DESCRIPTION names the table and column and what the epoch
means. Search rows stay without them (`provides_catalog_epoch_period` is
False).

**Switched off for now:** `PROVIDE_PERIOD_EPOCH = False` in `config.py`
(agreed 2026-12-10). The query is written as if the tables were indexed: one
query per source, `vari_summary` LEFT JOIN the six tables. Today only
`vari_rrlyrae.source_id` is indexed (TAP_SCHEMA, 2026-12-10). For AA And the
query took 53.0 s; a first try returned nothing after 62.5 s (the server
stops at about 60 s). Other measured runs: RR Lyrae 9475350690324992, 58.8 s;
LPV 180847367597649536, 35.1 s; the whole AA And transit G fetch with it,
85.6 s. Switch on when the archive indexes these tables. With it on, each
fetch (each of a source's four rows) runs the query again.

**Which table.** The first, in this order (agreed 2026-12-10, the order of
the Gaia DR3 AIP plugin), whose `vari_summary` flag `in_vari_*` is set and
which has a period:

| Table | `period` | `epoch` (meaning) |
|---|---|---|
| `vari_rrlyrae` | `pf`; `p1_o` when `pf` is empty | `epoch_g` / `epoch_bp` / `epoch_rp` per band: maximum of the model closest to the first observation |
| `vari_cepheid` | `pf`; `p1_o` when `pf` is empty | as RR Lyrae |
| `vari_eclipsing_binary` | `1 / frequency` | `reference_time`: reference time of the geometric model fit, **not** an eclipse time; `primary_eclipse_phase` = `derived_primary_ecl_phase` (primary minimum = epoch + phase x period, not computed by us) |
| `vari_long_period_variable` | `1 / model_phot_frequency[0]`: the column is an array of Fourier components with harmonics, the first is taken (agreed 2026-12-10; for 180847367597649536 it is `[0.0011601235940768807, 0.0023202471881537613]`, the second exactly twice the first) | `model_reference_time` (model phase reference) |
| `vari_planetary_transit` | `transit_period` | `transit_reference_time`: a mid-transit |
| `vari_compact_companion` | `period` | `t0_g` / `t0_bp` / `t0_rp` per band: light-curve model reference time |

The CCD sampling (G) takes the G epoch. A band without its own epoch gets the
period only; it never takes another band's epoch. No period, no PARAMs. Not
used: `vari_rotation_modulation` and `vari_short_timescale` (no epoch).

**Time frame, confirmed** in the Gaia DR4 data model
(`https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/`,
read 2026-12-10): every epoch column above is "Time[Barycentric JD in TCB −
2 455 197.5 (day)]", the same as `g_obs_time`, `bp_obs_time`, `af_obs_time`
and `sm_obs_time` (`.../sec_dm_photometry/ssec_dm_epoch_photometry.html` and
`ssec_dm_epoch_photometry_ccd.html`).

**AA And, ready for TOPCAT**: the plugin's query (`config.adql_period_epoch`;
it ran in the AA And fetch above, 2026-12-10; an equivalent hand-written form
took 53.0 s):

```sql
SELECT vs.source_id, vs.in_vari_rrlyrae, vs.in_vari_cepheid, vs.in_vari_eclipsing_binary, vs.in_vari_long_period_variable, vs.in_vari_planetary_transit, vs.in_vari_compact_companion, rr.pf AS rr_pf, rr.p1_o AS rr_p1_o, rr.epoch_g AS rr_epoch_g, rr.epoch_bp AS rr_epoch_bp, rr.epoch_rp AS rr_epoch_rp, cep.pf AS cep_pf, cep.p1_o AS cep_p1_o, cep.epoch_g AS cep_epoch_g, cep.epoch_bp AS cep_epoch_bp, cep.epoch_rp AS cep_epoch_rp, eb.frequency AS eb_frequency, eb.reference_time AS eb_reference_time, eb.derived_primary_ecl_phase AS eb_derived_primary_ecl_phase, lpv.model_phot_frequency AS lpv_model_phot_frequency, lpv.model_reference_time AS lpv_model_reference_time, pt.transit_period AS pt_transit_period, pt.transit_reference_time AS pt_transit_reference_time, cc.period AS cc_period, cc.t0_g AS cc_t0_g, cc.t0_bp AS cc_t0_bp, cc.t0_rp AS cc_t0_rp FROM gaiadr4.vari_summary AS vs LEFT JOIN gaiadr4.vari_rrlyrae AS rr ON vs.source_id = rr.source_id LEFT JOIN gaiadr4.vari_cepheid AS cep ON vs.source_id = cep.source_id LEFT JOIN gaiadr4.vari_eclipsing_binary AS eb ON vs.source_id = eb.source_id LEFT JOIN gaiadr4.vari_long_period_variable AS lpv ON vs.source_id = lpv.source_id LEFT JOIN gaiadr4.vari_planetary_transit AS pt ON vs.source_id = pt.source_id LEFT JOIN gaiadr4.vari_compact_companion AS cc ON vs.source_id = cc.source_id WHERE vs.source_id = 1936512041221649536
```

Result: `in_vari_eclipsing_binary` true, the other flags false;
`eb_frequency` 1.0694082782374803, `eb_reference_time` 2794.818232693547,
`eb_derived_primary_ecl_phase` 0.24807417; everything else empty. Issued
(transit G, switch on): `period` 0.9350965579283957 d, `epoch`
2794.818232693547 (JD 2457992.3182326937, TCB), `primary_eclipse_phase`
0.24807417392730713.

## Cache and refresh

None (`supports_force_refresh=False`, `supports_cache_purge=False`). Every
fetch downloads the archive file again; the three transit bands download
the same `EPOCH_PHOTOMETRY` file three times.

## Open items

Carried over from the removed `gaia_dr4` provider's working notes
(`docs/providers/gaia_dr4/todo.md`, last in commit `99e05c1`), plus this
provider's own:

1. **`crowded_field_epoch_photometry`** (third DR4 epoch-photometry
   product, for dense fields: globular clusters, the Galactic bulge). Not
   fetched, not inspected. Sources that exist only in
   `gaiadr4.crowded_field_source` may not be found by this provider's
   `gaia_source` id lookup or cone at all. To look at with a known
   crowded-field source; then decide whether this provider takes it or a
   separate one.
2. **SM as a light curve of its own.** `gaia_dr4` planned two series from
   the CCD product: a coarse one from SM (one point per transit) and a fine
   one from AF (up to 9 per transit), never mixed. Here the `CCD` sampling
   issues AF only, with SM mixable by `CCD_SAMPLING_INCLUDE_SM`; whether SM
   may be mixed with AF is `TO RESEARCH` (section 4). An SM-only sampling is
   not offered.
3. **DataLink `links` route postponed.** The proper route, but the archive
   answers it slowly (328 s for AA And, section 2). Postponed while the
   servers are slow (agreed 2026-12-09); the plugin builds the data-server
   URL directly.
4. **Real-shape test fixtures.** The tests build synthetic files shaped
   like the archive's; trimmed copies of real products are not stored.
