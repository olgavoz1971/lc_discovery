# Gaia DR4 (`gaia_dr4`)

Expands [schema.md](../schema.md). First version, written on 2 December 2026
(the planned DR4 release day), initially while the Gaia Archive
(`gea.esac.esa.int`) was still serving a pre-release placeholder page for
every request this provider needs. The archive went live later that same
day; discovery (section 1), retrieval (section 2), and the photometric
calibration (section 3-4) have since been checked against real, live
queries and real downloaded products, and updated accordingly. What remains
open is mostly **shape**, not facts - see
[docs/providers/gaia_dr4/todo.md](gaia_dr4/todo.md) for the running list of
findings and open questions (cone-search timeout, SM/AF reshaping, the
not-yet-inspected `crowded_field_epoch_photometry` product). Anything still
marked `TO CONFIRM` below must be settled with the maintainer, against a
real response, before that part of this provider's output is trusted.

## 1. Discovery

Confirmed live 2026-12-02 against `https://gea.esac.esa.int/tap-server/tap`
(the service's `capabilities` document lists ADQL 2.0 and ADQL 2.1; this
provider sends `ADQL-2.0`, the same dialect the DR3 (AIP/ARI) providers use).

`gaiadr4.gaia_source` exists with the expected `source_id`, `ra`, `dec`,
`phot_g_mean_mag` columns. The DR3 `has_epoch_photometry` flag is **not**
on `gaia_source` in DR4 - confirmed by querying the table's column list - it
moved to `gaiadr4.all_source_flags` (same `source_id`, flag renamed nothing,
just relocated), matching what an earlier unverified third-party note on
the draft data model had predicted. `gaiadr4.vari_classifier_result` exists
too, but its class-name column is `classifier_best_class_name` (DR3's
`gaiadr3.vari_classifier_result` used `best_class_name`).

**Source lookup** - confirmed working end to end through this provider
(`search_catalog(archive_id="2206763856068736384")`, ran in a few seconds):

```sql
SELECT gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, vcr.classifier_best_class_name
FROM gaiadr4.gaia_source AS gs
JOIN gaiadr4.all_source_flags AS f ON gs.source_id = f.source_id
LEFT JOIN gaiadr4.vari_classifier_result AS vcr ON gs.source_id = vcr.source_id
WHERE gs.source_id = 2206763856068736384 AND f.has_epoch_photometry = 'true'
```

**Cone search** (`radius_deg` is the cone radius in degrees; `TOP` is the
catalogue row limit) - the exact string `search_catalog` builds and sends:

```sql
SELECT TOP 100 gs.source_id, gs.ra, gs.dec, gs.phot_g_mean_mag, vcr.classifier_best_class_name
FROM gaiadr4.gaia_source AS gs
JOIN gaiadr4.all_source_flags AS f ON gs.source_id = f.source_id
LEFT JOIN gaiadr4.vari_classifier_result AS vcr ON gs.source_id = vcr.source_id
WHERE f.has_epoch_photometry = 'true'
AND 1 = CONTAINS(POINT('ICRS', gs.ra, gs.dec), CIRCLE('ICRS', 342.03, 60.45, 0.05))
```

**This cone-search form currently times out against the live archive** (no
result within 90 s, tried twice), even wrapped in a `TOP 100` subquery
before the joins. For comparison: a plain `CONTAINS` with no joins at all on
the same table and radius returns in about 8 s; the direct id lookup above,
which also joins both tables but matches a single `source_id`, took about
13 s. So the joins are the likely cost, not the geometry - but whether this
is a release-day load spike or a standing cost of joining `all_source_flags`
at cone scale is **not yet known** and needs re-testing once the archive has
settled. Until this is resolved, cone search on this mission may raise a
TAP timeout `ValueError`; direct id lookup is the reliable path today.

Each TAP row becomes three catalogue rows: Gaia G, Gaia BP, and Gaia RP, the
same split DR3 uses - confirmed by the id-lookup smoke test, which returned
exactly 3 rows (mean G magnitude filled on the G row only, as expected).

## 2. Retrieval

Gaia DR4 epoch photometry is served only through the IVOA DataLink protocol
(the DR4 archive content table lists `epoch_photometry` as DataLink access,
not TAP - unlike `gaia_source` and `all_source_photometry`, which are TAP).

Discovery call (confirmed from ESA's published "programmatic access"
documentation, which already names Gaia DR4 as the current default release):

```
GET https://gea.esac.esa.int/data-server/datalink/links?ID=Gaia+DR4+<source_id>&RELEASE=Gaia+DR4
```

This returns a DataLink-compliant VOTable listing the products available for
that source. This provider picks the row whose `description`, `semantics`, or
`content_type` mentions "epoch_photometry" (case-insensitive) and downloads
its `access_url`. The exact DataLink vocabulary term Gaia DR4 uses for epoch
photometry is `TO CONFIRM`; this substring match is a best effort until a
real response can be inspected.

**DR4 advertises more than one epoch-photometry product per source -
confirmed 2026-12-02 by downloading two different ones for the same
`source_id`** (see `docs/providers/gaia_dr4/todo.md` for the full
inspection):

| Product | Shape | Bands |
|---|---|---|
| `epoch_photometry` (FoV-level) | One row per transit, every field **scalar** | G, BP, RP together |
| `epoch_photometry_ccd` (CCD-level) | One row per transit; `sm_*` scalar, `af_*` **arrays of up to 9** | G only |

A third, `crowded_field_epoch_photometry`, is listed on the DR4 content page
but not yet inspected. Because a bare substring match on
`"epoch_photometry"` matches both of the first two,
`datalink.pick_epoch_photometry_access_url` now prefers a links row whose
matching text does **not** also contain `"ccd"` - i.e. it targets the
simpler, three-band FoV-level product, which matches this provider's
catalogue shape (one row per band, not per CCD). It falls back to a
CCD-level match only when that is the only one offered. The CCD-level
product's SM/AF split is not reachable through this provider yet; see
`docs/providers/gaia_dr4/todo.md` for why it needs its own, separate
extraction path (two cadences, not one).

The data-server retrieval parameters (`RETRIEVAL_TYPE`, `ID`, `RELEASE`,
`LINKING_PARAMETER`, `FORMAT`, `DATA_STRUCTURE`) are documented, but this
provider follows the `access_url` from the links response rather than
building a `data?RETRIEVAL_TYPE=...` URL itself, so it does not need to guess
the exact `RETRIEVAL_TYPE` string for a direct call. `config.py` still records
a best guess (`EPOCH_PHOTOMETRY`) for reference; it is `TO CONFIRM` and is not
currently used to build a request.

No authentication is required: ESA's documentation states Gaia DR4 DataLink
products can be retrieved without logging in. Anonymous requests are limited
to 50 sources per call (this provider fetches one source at a time).

## 3. Filter identifiers, zero points and wavelengths (now confirmed)

Confirmed 2026-12-02 by reading the `PHOTCAL` `GROUP`s off two real
downloaded DR4 products (`epoch_photometry` and `epoch_photometry_ccd`) for
the same source (`source_id` 2206764401530805248; see
`docs/providers/gaia_dr4/todo.md`):

| Filter identifier | Zero-point flux | Magnitude system | Effective wavelength |
|-------------------|------------------|-------------------|------------------------|
| `GAIA/GAIA4.G` | `3328.164` Jy | Vega | `6395.0` Å (`6.395e-7` m) |
| `GAIA/GAIA4.Gbp` | `3663.729` Jy | Vega | `5202.0` Å (`5.202e-7` m) |
| `GAIA/GAIA4.Grp` | `2620.688` Jy | Vega | `7856.5` Å (`7.8565e-7` m) |

These superseded an earlier maintainer assumption (carrying the Gaia DR3
(AIP) effective wavelengths over unchanged) that turned out close but
wrong - the real G wavelength is 639.5 nm, not the DR3-carried 582 nm. The
filter-id spelling (`GAIA3` to `GAIA4`) assumption was correct.

`config.GAIA_DR4_BANDS` records these values; `catalog.py` writes
`filter_identifier` into every catalogue row from them. This provider still
does not *build* a PhotCal from them: the archive's own product already
carries one (section 4), and these values exist for catalogue display,
sanity-checking future products, and the planned SM/AF reshaping (any new
FIELD created there needs its own filter reference).

## 4. What we change

Nothing. `fetch_lightcurve` downloads the product DataLink advertises and
checks the minimum invariants [mission_lightcurve_providers.md section
5.1](../mission_lightcurve_providers.md#51-minimum-invariants) requires: a
time `FIELD` with `TIMESYS`, a photometry `FIELD`, and a `PhotCal` `GROUP` on
it. The real `epoch_photometry` and `epoch_photometry_ccd` products
inspected both already carry all three (confirmed by inspection, not yet by
a dedicated test against these exact files - see
`docs/providers/gaia_dr4/todo.md`), so this version returns them
**unchanged** - no band selection, no column renaming, no zero point
correction.

If any of those invariants is missing from a future product, `fetch_lightcurve`
still raises `ValueError` rather than issuing an uncalibrated or guessed
product - that check stays, even though the first two real products checked
both pass it. What remains genuinely open is **shape**, not calibration: the
CCD-level product is one row per transit with array-valued CCD columns, not
one flat series per band, and `fetch_metadata.py` does not yet reshape it
(see `docs/providers/gaia_dr4/todo.md`, "Reshaping vs. pass-through").

## Cache and refresh

None in this version (`supports_force_refresh=False`,
`supports_cache_purge=False`). Every `fetch_lightcurve` call repeats the
DataLink links query and download.
