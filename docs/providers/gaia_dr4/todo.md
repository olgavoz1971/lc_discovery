# Gaia DR4 provider - working notes (findings and open questions)

Not part of the formal provider note ([../gaia_dr4.md](../gaia_dr4.md)); this
is a running scratch log of what's been checked against the live archive
since release day (2026-12-02) and what's still unresolved. Fold confirmed
items into `gaia_dr4.md` and the code once settled; delete the corresponding
line here when that happens.

## Confirmed findings

- **Archive is live.** `gea.esac.esa.int` TAP service switched over from its
  pre-release placeholder on release day. `gaiadr4.gaia_source` exists with
  the expected `source_id`, `ra`, `dec`, `phot_g_mean_mag` columns.
- **`has_epoch_photometry` moved** off `gaia_source` to
  `gaiadr4.all_source_flags` (same `source_id` key). Code and docs updated
  to join it.
- **`vari_classifier_result` class column renamed**: DR3 used
  `best_class_name`, DR4 uses `classifier_best_class_name`. Updated.
- **Direct id lookup works end-to-end** through `search_catalog` in a few
  seconds. **Cone search (joined with `all_source_flags` +
  `vari_classifier_result`) times out** - tried twice, no result within 90s,
  even wrapped in a `TOP 100` subquery first. A plain `CONTAINS` with no
  joins returns in ~8s; the id-lookup join alone took ~13s for one row. Not
  yet known whether this is release-day load or a standing cost of the join
  at cone scale - see Question 1.
- **DataLink works, but is slow.** The user confirmed the DataLink
  `data-server` host (previously `503`) now works, just slowly. We have not
  yet re-run our own `datalink.fetch_links_table` /
  `pick_epoch_photometry_access_url` against it to confirm which product
  row our substring-matching logic actually selects - see Question 2.
- **Two real downloaded products were inspected, for the same source**
  (`source_id` 2206764401530805248, same 89 transit_ids in both files):
  - `/home/voz/Downloads/dr4_epoch.vot` is **`epoch_photometry_ccd`**
    (CCD-transit level), **G band only** - no BP/RP in this file. Structure:
    - 89 rows = 89 FoV transits.
    - Per transit: one scalar **SM** (Sky Mapper) measurement
      (`sm_obs_time`, `sm_flux`, `sm_flux_error`, `sm_flux_over_error`,
      `sm_mag`) plus an **AF** (Astrometric Field) array of up to 9 CCD
      measurements (`af_obs_time`, `af_flux`, `af_flux_error`,
      `af_flux_over_error`, `af_mag`, all `arraysize="*"`).
    - Masking is real: 26 of 89 transits have 1-4 masked AF slots; some
      `sm_*` transits are masked entirely. Any extraction must drop masked
      entries (`np.ma.compressed`), not just read the raw array length.
    - Exactly **one `PhotCal` GROUP**, covering all of `sm_*` and `af_*`
      together: `filterIdentifier="GAIA/GAIA4.G"`.
  - `/home/voz/Downloads/dr4_epoch_filters.vot` is **`epoch_photometry`**
    (FoV-level), **G + BP + RP together**. Structure:
    - Same 89 rows (same transits as the CCD file - confirmed by comparing
      `transit_id` sets).
    - Every column is **scalar** - no arrays at all. One row = one combined
      value per band per transit: `g_obs_time`/`g_flux`/`g_mag`/`g_n_obs`
      (G is the AF-aggregate; `g_n_obs=9` matches the CCD file's AF array
      length for the same transit), plus `bp_obs_time`/`bp_flux`/`bp_mag`
      and `rp_obs_time`/`rp_flux`/`rp_mag` (BP and RP come from separate
      photometers read at slightly different times within the same
      transit, hence their own `*_obs_time` columns rather than sharing
      `g_obs_time`).
    - BP/RP have real masking too: 3 of 89 `bp_*` and 4 of 89 `rp_*` values
      are masked (that band's measurement failed for that transit).
    - **Three separate `PhotCal` GROUPs, one per band** - this is where the
      real, confirmed calibration for all three bands came from (now in
      `config.GAIA_DR4_BANDS`, see "Resolved" below).
  - Both files share: `TIMESYS` `BARYCENTER`/`TCB`, origin JD 2455197.5 -
    same mission-wide reference epoch as DR3, confirmed unchanged. Both
    already pass `fetch_metadata.enrich_epoch_photometry`'s minimum-invariant
    checks (time FIELD + TIMESYS, photometry FIELD, PhotCal GROUP all
    present) - confirmed by inspection, not yet by a dedicated test against
    these exact files (still open, see Question 5).

## Note: the three DataLink epoch-photometry products (for my own understanding)

ESA's DR4 content page lists three separate DataLink products touching
epoch photometry, not one:

| Product | What it is | Bands | Confirmed? |
|---|---|---|---|
| `epoch_photometry` | FoV-level, aggregated per transit, every column scalar | G + BP + RP together | Yes - inspected above |
| `epoch_photometry_ccd` | CCD-transit level, SM scalar + AF array of up to 9 | G only | Yes - inspected above |
| `crowded_field_epoch_photometry` | For sources processed by Gaia's dedicated crowded-field pipeline (dense regions: globular clusters, the Galactic bulge), presumably against `gaiadr4.crowded_field_source` rather than plain `gaia_source` | Unknown | **Not inspected at all** |

`epoch_photometry` (no `_ccd`) is structurally the closer analog to DR3's
`gaiadr3.epoch_photometry` - one row per transit, no array flattening
needed, and it is the only one of the three that gives BP/RP. That is why
`datalink.pick_epoch_photometry_access_url` now prefers it over
`epoch_photometry_ccd` when both are advertised (see "Resolved" below).
`crowded_field_epoch_photometry` remains completely unknown to this
provider - not fetched, not matched by the picker, not accounted for in the
catalogue (a crowded-field source might not even appear in `gaia_source`
cone/id results the way discovery currently queries it).

## Note for my own understanding: why `af_*` columns are arrays

One row in `epoch_photometry_ccd` is **one transit**, not one time moment. A
transit is the whole pass of the star across Gaia's focal plane as the
satellite scans - an event lasting a few seconds, not instantaneous. The
focal plane has two kinds of CCD strip the star sweeps across in sequence:

1. **Sky Mapper (SM)** - the first strip crossed. It detects the source and
   triggers the readout window. One crossing, one measurement per transit -
   that is why `sm_obs_time`/`sm_flux`/`sm_mag` are **scalars**.
2. **Astrometric Field (AF)** - nine more CCD strips right after SM. The
   same star then sweeps across all nine, one after another, fractions of a
   second to a couple of seconds apart. Each AF CCD crossing is its own
   independent exposure with its own timestamp and its own flux - hence
   `af_obs_time`/`af_flux`/etc. are **arrays** of up to 9 entries per row.
   Some rows have fewer than 9 valid entries (masked) when a CCD crossing
   failed to deliver a usable measurement (bad pixel, saturation, a gap in
   the detector mosaic, etc.).

So the table is not already "one row = one data point." Getting a flat
light curve means choosing one of the two series below and flattening it.

### Design implication: two extraction methods, not one

Because SM and AF are two different optical paths with different per-point
precision (SM: coarser, 1 point/transit; AF: finer, up to 9 points/transit),
this provider needs **two** time-series extraction paths, not a single
"pick one series" step:

- a **coarse-cadence** extractor reading the SM scalars directly (1 point
  per transit, simplest, lower cadence), and
- a **fine-cadence** extractor that flattens the AF arrays across all rows
  (drop masked slots, concatenate, sort by time) into one dense series.

They should **not** be merged into a single combined series: mixing two
optical paths with different precision into one undifferentiated light
curve would hide that difference from the caller. Both share the same
`PhotCal` GROUP in the real sample inspected, so there is no calibration
mismatch in using both - only a precision/cadence one. This changes how
`fetch_metadata.enrich_epoch_photometry` should eventually shape the issued
product (see Question 4 below): it may need to issue SM and AF as two
separate photometry columns/series in the same VOTable (each with its own
FIELD, sharing the filter's PhotCal), rather than collapsing to one.

## Resolved

- **Which DataLink product, and the matching ambiguity** (was Question 2).
  Confirmed: the archive advertises both `epoch_photometry` and
  `epoch_photometry_ccd` for the same source, and a bare `"epoch_photometry"`
  substring match hits both. Fixed: `datalink.pick_epoch_photometry_access_url`
  now prefers a match whose text does not also contain `"ccd"`, falling back
  to a CCD-level match only when that is all that is offered. Tests added.
- **G/BP/RP calibration** (was Question 3). All three bands' real
  `filterIdentifier`, `zeroPointFlux`, `magnitudeSystem`, and
  `effectiveWavelength` are now read from the real `epoch_photometry` file
  and recorded in `config.GAIA_DR4_BANDS` (with `zp_flux_jy` and
  `magnitude_system` fields added). The filter-id spelling assumption
  (`GAIA3` to `GAIA4`) was right; the DR3-carried wavelengths were wrong by
  several hundred Å in all three bands. This provider still does not build
  its own PhotCal from these values - the archive's product already
  carries one, and `fetch_metadata.py` passes it through unchanged. The
  values are recorded for catalogue display and for the planned SM/AF
  reshaping (Question 2), not for independent calibration.
- **BP/RP existence** (part of was-Question 6). Confirmed: BP/RP exist in
  the FoV-level `epoch_photometry` product (scalar, with their own masking),
  not in the CCD-level product (G only, per the archive's own content-page
  description). `crowded_field_epoch_photometry` is still completely
  unknown - kept open below.

## Open questions for the maintainer

1. **Cone search timeout**: retry later once load (if that's what this is)
   settles, or should we add a workaround now (e.g. drop the
   `all_source_flags`/`vari_classifier_result` joins from the cone path and
   filter `has_epoch_photometry` in a second batched query, the way AIP's
   `adql_icrs_ra_dec_box_clauses` workaround exists for a similar Gaia@AIP
   timeout problem)?

2. **Reshaping vs. pass-through.** Per `docs/schema.md`'s "Enrich" step and
   the SM/AF discussion above: should `fetch_metadata.enrich_epoch_photometry`
   now actually reshape this product, instead of just checking invariants
   and passing the whole per-transit/array-valued document through
   unchanged? Confirmed direction (chat, 2026-12-02): **not** a single
   "pick one working series" step - SM and AF are two genuinely different
   cadences (coarse vs. fine) sharing one PhotCal, so flattening should
   produce **two** photometry series in the issued VOTable (e.g. two FIELDs
   or FIELD groups, one for SM's ~89 points, one for AF's ~771 flattened,
   masked-slot-dropped, time-sorted points), not one collapsed series and
   not the raw per-transit array shape. Still open: the exact VOTable
   layout for "two series, one filter" (two separate photometry FIELDs
   referencing the same PhotCal GROUP? two GROUPs? a flag column telling
   SM apart from AF?) - needs a decision before writing the reshaping code,
   and should follow the `volightcurve.write_vo_lightcurve` pattern the
   provider skill requires, not hand-built VOTable XML.

3. **Test fixtures.** We have two real sample files now
   (`/home/voz/Downloads/dr4_epoch.vot` and `dr4_epoch_filters.vot`). Should
   sanitised/trimmed copies (a few transits, not all 89) be added under
   `tests/data/` as "real shape" fixtures for `test_lc_providers_gaia_dr4.py`,
   replacing or supplementing the synthetic minimal-invariant fixtures we
   wrote before the archive went live? Note: `tests/data/` is currently
   caught by a repo-wide `.gitignore` bug (flagged separately, not fixed) -
   new fixtures here would be silently untracked too until that's fixed.

4. **`crowded_field_epoch_photometry`.** Still completely unknown - not
   fetched, not inspected, not matched by `pick_epoch_photometry_access_url`,
   and discovery's `gaia_source` cone/id query may not even find sources
   that only exist in `gaiadr4.crowded_field_source`. Worth a dedicated look
   once a known crowded-field source (e.g. in a globular cluster) is in
   hand, to decide whether this mission should pick it up at all or whether
   it belongs to a separate provider.
