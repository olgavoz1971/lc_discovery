# Gaia DR4: findings from the experimental provider (2026-12-07)

Findings from building [`gaia_dr4_experimental`](../gaia_dr4_experimental.md)
against the live Gaia Archive and real downloaded products. Sources used:
`source_id` 4295806720 (DataLink `links` response, live fetch) and
30343944744320 (downloaded `EPOCH_PHOTOMETRY_CCD` product, 118 transits).

Sections 1 and 2 are **issues to correct in `volightcurve`**, copied with a
fourth (zero-point unit parsing) to `volightcurve/docs/known_issues.md`.
Those issues are not fixed yet. One related addition was made:
`volightcurve` commit `8c84d9d` lets a `PhotCal` carry a `description`,
written as the DESCRIPTION of its photcal GROUP.

Gaia DR4 has two published zero-point systems (processing v3.4, used for
every archive magnitude, and official v3.5): see
[gaia_dr4_photometric_calibration.md](gaia_dr4_photometric_calibration.md).
The archive checks that first showed the difference, and an explanation
since found to be wrong (a typo), are in
[gaia_dr4_zero_points_doubts.md](gaia_dr4_zero_points_doubts.md).

---

## 1. ISSUE (volightcurve): a PhotCal GROUP named `PHOTCAL` is not recognised

**Where:** `volightcurve/src/volightcurve/votable_reader.py`, `extract_photdm`,
line 157:

```python
if node.name_ == "GROUP" and getattr(node, "name", None) == "photcal":
```

**What happens:** the match is case-sensitive and uses only `name`. Gaia DR4
writes

```xml
<GROUP name="PHOTCAL" ID="phot_sys-G" ucd="phot" utype="PhotDM:PhotCal">
```

so the GROUP is skipped. `VOLightCurve(..., strict=True)` reads the
`EPOCH_PHOTOMETRY_CCD` product with a correct TIMESYS but **an empty
`photdms`**, although the product carries a complete calibration
(`GAIA/GAIA4.G`, 3328.164 Jy, Vega, 6395 Å).

**Effect:** any Gaia DR4 product passed through unchanged (the production
`gaia_dr4` provider) reaches the
host app with no calibration. The FoV-level `epoch_photometry` product very
likely has the same GROUP form (`docs/providers/gaia_dr4.md` section 3 reads
its values from `PHOTCAL` GROUPs); not re-checked, because the data server
currently answers HTTP 500 for that product (section 4).

**Suggested fix:** recognise a PhotCal GROUP case-insensitively, by `name`
(`photcal`) or by `utype` (`PhotDM:PhotCal`; the utype prefix is
case-insensitive in practice: Gaia writes `PhotDM:` on the GROUP and
`photDM:` on its PARAMs).

**Reproduce:**

```python
from volightcurve import VOLightCurve
with open("test_lc_ccd.xml", "rb") as f:          # EPOCH_PHOTOMETRY_CCD product
    volc = VOLightCurve(f, strict=True)
print(volc.timesys)    # TCB, BARYCENTER, 2455197.5 - correct
print(volc.photdms)    # {} - expected one PhotDM per referenced column
```

## 2. ISSUE (volightcurve): only the last `FIELDref` of a GROUP is linked

**Where:** same function, lines 175-176 and 219-220:

```python
elif child.name_ == "FIELDref":
    target_col = getattr(child, "ref", None)      # overwritten on each FIELDref
...
if target_col:
    dm_map[_normalize_photdm_column_key(target_col)] = photdm
```

**What happens:** `target_col` holds one value, so a GROUP with several
`FIELDref`s attaches its PhotDM to the last one only. Gaia DR4's GROUP
references ten fields (`af_flux`, `af_flux_error`, `af_flux_over_error`,
`af_mag`, `af_obs_time`, `sm_flux`, `sm_flux_error`, `sm_flux_over_error`,
`sm_mag`, `sm_obs_time`); once issue 1 is fixed, only `sm_obs_time` (the
last, and a time column) would get the calibration.

**Suggested fix:** collect all `FIELDref`s of the GROUP and map each to the
same PhotDM. Whether a PhotDM should be attached to a non-photometric field
the archive lists (time, SNR) is a separate decision for `volightcurve`.

## 3. Possible issue (volightcurve): masked integer column in binary output

`write_vo_lightcurve(..., binary=True)` (the default) fails with astropy
`W31: NaN given in an integral field without a specified null value` when a
column is an integer `MaskedColumn` with masked entries (here `af_position`,
masked on SM rows). `binary=False` (TABLEDATA) works, and the experimental
provider uses it. The writer could set a null value for masked integer
columns. Lower priority; a workaround exists.

---

## 4. Gaia Archive: data server

- **`EPOCH_PHOTOMETRY` (FoV-level, G/BP/RP) answers HTTP 500** for GET (curl)
  and POST (astroquery `Gaia.load_data`), for two different sources. The error
  page shows the server's own error handler failing
  (`esavo.sl.controller.DataRetrievalController.dumpException`:
  `IllegalStateException: getOutputStream() has already been called`), so the
  real cause is hidden. A server-side fault; not fixable on our side.
- **`EPOCH_PHOTOMETRY_CCD` works**: about 5 s for one source.
- **The `links` call is slow** but not needed: every product URL it
  advertises has the form
  `https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+<source_id>&RETRIEVAL_TYPE=<TYPE>&LINKING_PARAMETER=SOURCE_ID`.
  Confirmed `RETRIEVAL_TYPE` values: `EPOCH_PHOTOMETRY`,
  `EPOCH_PHOTOMETRY_CCD`, `EPOCH_ASTROMETRY`, `EPOCH_IMAGE`,
  `EPOCH_SPECTRUM_RVS`, `EPOCH_PARAMETERS_RVS_SINGLE`, `EPOCH_SPECTRUM_XP`,
  `EPOCH_SPECTRUM_XP_CROWDING`, `MEAN_SPECTRUM_XP`, `MCMC_GSP_PHOT`.
- At the time of testing the TAP service (`tap-server/tap/sync`) also answered
  HTTP 503 for a while.

## 5. Production `gaia_dr4` provider: likely broken product picker

`datalink.pick_epoch_photometry_access_url` looks for `"epoch_photometry"`
(underscore) in `description`, `semantics` and `content_type`. In the live
`links` response, `description` reads `Epoch photometry, source ...` /
`Epoch photometry CCDs, source ...` (space), `semantics` is `#this`, and
`content_type` is `application/x-votable+xml`. The underscored name appears
only inside `access_url`, which is not searched. Expected result: "no
epoch-photometry product advertised". Not changed; not yet confirmed by
running the provider.

## 6. The `EPOCH_PHOTOMETRY_CCD` product

- One row per transit; SM values are scalars, AF values are arrays of
  exactly 9, missing entries masked (32 of 1062 in the inspected product).
- G band only; one PhotCal GROUP with filter id, zero-point flux, magnitude
  system and effective wavelength. **No reference magnitude**, so
  `volightcurve` reports that magnitude and flux cannot be converted. Not
  filled in.
- Flux unit `'electron'.s**-1` (VOUnits has no electron; kept as the archive
  writes it, issued as `electron.s-1` with a warning).
- The position in the AF arrays is not a fixed AF strip: in one transit the
  first AF time is 11.9 s after SM, in the next 7.1 s.
- Per-CCD flag arrays have lengths that do not match 1 SM + 9 AF
  (`ccd_acq_flags` 10, `ccd_proc_flags` 20, `phot_ccd_proc_flags` 12,
  `ccd_proc_geom` 1 or 10). Layout to be confirmed from the DR4
  documentation.
- Two transits with different `transit_id` and `transit_acq_flags` (8256 /
  8512) have identical SM time and flux. Meaning to be confirmed.

## 7. Simbad

SIMBAD lists no `Gaia DR4 ...` identifiers yet (0 rows for
`id LIKE 'Gaia DR4%'`, against 14.5 million for DR3). Name resolution cannot
give a DR4 `source_id` until SIMBAD ingests the cross-match.
