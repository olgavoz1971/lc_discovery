# TODO

Open tickets for lc_discovery. Newest first.

## Proposed annotation in our issued light curves (opened 2026-12-21)

The ticket is in volightcurve `TODO.md`. Part 2 there touches the plugins here:
each plugin declares its measurements. Gaia DR4 gets two `Pogson` groups, one per
published zero point (v3.4 and v3.5), plus a `LinearFlux` group in Jy.
Branch `proposed-annotation`, as in volightcurve.

## Ideas from lcserver: improve and extend lc_discovery (opened 2026-12-15)

Source: `https://github.com/karpov-sv/lcserver`, read at commit `cf67ead`
(MIT licence: copied code needs its copyright notice). File names below are
in its `lcserver/processing/`. lcserver shares no code with lc_discovery.

The ASAS-SN move to Sky Patrol V3 (ticket below, done) came from the same
reading.

Way of working: one step at a time, discussed and decided before it is
implemented.

### New plugins

Decided on 2026-12-15: SuperWASP first, then ASAS-3 and NGTS. Hipparcos was
postponed and then added. All four are done (2026-12-16). FRAM and MMT-9 came from a letter
of the author of lcserver; both are done.

The facts below were checked on 2026-12-15 with WASP-18 (HIP 7562, RA
24.354311, Dec -45.677887), unless another source is named.

**1. SuperWASP** (`wasp.py`)

- Archive: `https://wasp.cerit-sc.cz/`. No account was needed.
- Search: `/search?ra=&dec=&radius=&radiusUnit=sec&ptsmin=&limit=`. The answer
  is an HTML table: name, number of points, dates, position, magnitude,
  distance in degrees.
- Light curve: `/csv?object=` (`HJD`, `camera`, `magnitude`,
  `magnitude error`) or `/download?object=` (FITS).
- The FITS file holds more: `TMID`, `FLUX2`, `FLUX2_ERR`, `TAMFLUX2`,
  `TAMFLUX2_ERR`, `IMAGEID`, `CCDX`, `CCDY`, `FLAG`. Fluxes are in micro Vega.
- `1SWASP J013725.03-454040.3`, 8193 points: the CSV magnitude equals
  15 - 2.5 log10(`TAMFLUX2`) to the CSV's rounding (5e-5 mag), and the CSV HJD
  equals `TMID`/86400 + 2453005.5. Both formulas are in Butters et al. 2010
  (`https://arxiv.org/html/1009.5306v1`).
- Filter: the paper says "In 2004 the light was unfiltered", and a 400-700 nm
  filter from 2006 onwards. SVO has `WASP/SuperWASP.SW` (Vega, 3544.07 Jy).
  It does not describe the 2004 data.
- lcserver labels the band V. We should not.

- Star with 2004 data: `1SWASP J183431.62+353941.4`, 6640 points, 4272 of them
  from 2004 (3 May to 29 September), the rest from 2006 to 2008. The year of
  the observation is enough to separate them. `IMAGEID` starts with the camera
  number (101, 102, 104, 105 in 2004; 142, 145, 147, 148 later).
- `FLAG` 32 means that the TAMUZ correction was made (Butters et al. 2010). In
  that star 31 rows have `FLAG` 0.

Decisions (2026-12-15):

- Read the FITS file, not the CSV.
- Issue `TAMFLUX2` (corrected for differences between cameras and years) as the
  main series, and keep `FLUX2` in extra columns.
- Issue the unfiltered 2004 data as a separate series, without a filter
  identifier. The rest gets `WASP/SuperWASP.SW`.
- Time is HJD in UTC, described as our own result (see the facts below).
- Issue the archive's values unchanged, also the negative errors and the fluxes
  with the wrong sign. Warn about them in the plugin description, in the table
  and in the columns, and issue all the columns a user needs to check and
  correct them.
- Add `mag` and `mag_err`, calculated by volightcurve from 15 mag = 1 micro
  Vega. The 2004 series has the same relation, without a filter identifier and
  without a zero point in Jy.

- Keep the rows with `FLAG` 0. `TAMFLUX2` is a copy of `FLUX2` there; say so in
  the description of the flag column.
- List every object in the radius. When the dates lie on both sides of 1 January
  2005, list both series without point counts. An empty series gives a clear
  message at download.

- Keep the flux when it is zero or negative, and leave the magnitude empty.
- Extra columns: `FLUX2`, `FLUX2_ERR`, camera (from `IMAGEID`), `IMAGEID` (as
  `exposure_id`), `CCDX`, `CCDY`, `FLAG`.

Facts for step 3 (checked 2026-12-15):

- **Time scale: UTC.** `IMAGEID` is the camera and the UTC start of the
  exposure. The heliocentric correction (astropy) was subtracted from `TMID`
  for five stars, about 300 points each. The rest is 14.0 s after the start
  (5-95%: 13.1 to 14.9), the same in each year: the middle of a 30 s exposure.
  In TT it would be about 79 s. This is our result; the archive does not state
  it.
- **Negative errors.** `TAMFLUX2_ERR` is negative in most rows where `FLUX2` is
  negative; `FLUX2_ERR` stays positive. Example: `1SWASP J164033.88+400852.9`
  (17.3 mag), 1620 of 9550 rows.
- **Wrong sign.** In `1SWASP J183449.98+354346.6`, 45 rows have a negative
  `FLUX2` and a positive `TAMFLUX2`, always -1.4639 times `FLUX2`. `FLAG` is 0
  there, although the paper says that the two values are then equal. They look
  like normal points of the star but are not.
- Two cameras can take the same moment, so equal times are normal.

Limits of the archive: at most 50 objects for each search, radius up to 4
degrees. Its errors come with HTTP 200, and it refuses numbers like `5e-05`.

Steps:

1. **Search.** Done 2026-12-15: `providers/superwasp_dr1/` (`config.py`,
   `client.py`, `search.py`, `catalog.py`), `tests/test_superwasp_search.py`.
2. **Download.** Done 2026-12-15: `lightcurve.py`,
   `tests/test_superwasp_lightcurve.py`. Values are kept as the archive gives
   them. Points from 2005 stop the download with an error, because the paper
   does not say whether there was a filter then. None were found in 12 stars
   (114 493 points). The archive answers HTTP 500 for an unknown name.
3. **Issue the VOTable;** provider class and registration. Done 2026-12-15:
   `votable.py`, `provider.py`, `tests/test_superwasp_votable.py`. Five real
   light curves (three stars) agree with the archive's CSV to its rounding,
   except that `mag_err` has no minus sign.
4. **Documentation.** Done 2026-12-16: `docs/providers/superwasp_dr1.md`, with
   links in `README.md` and `docs/mission_lightcurve_providers.md`.
5. **Live check** in the application.

**2. ASAS-3** (`asas3.py`)

- Archive: `https://www.astrouw.edu.pl/asas/`. V band, south of +28 degrees,
  from 2000 to 2009 according to lcserver.
- Search: POST to `/cgi-asas/asas_cat_input`, sexagesimal position, HTML
  answer. Light curve: `/cgi-asas/asas_cgi_get_data?<designation>,asas3`, text.
- The search covers a square, not a circle; the form's "box" is half its side (three
  searches on 2026-12-16: 21 to 22% of the stars were outside the circle, a square
  gives 21.5%). It ignores `nmin`, has no limit of rows, and gives neither
  coordinates nor dates. Its `Nobs` is not exactly the number of rows of the file:
  554 against 606 for one field of `140858-4636.7`.
- Light curve: use GET. The form sends POST, whose answer ends without the closing
  chunk (curl exit code 18, an exception in `requests`); GET gives the same bytes and
  ends correctly. The `#ndata=` lines say how many rows to expect.
- For a name it cannot read (`garbage`) the archive sends the data of RA 0, Dec 0.
  For a position without a star it sends rows of 29.999.
- **Many rows can be empty.** `022837+0000.2` has 403 rows and 1 measurement.
- **In crowded fields most rows can belong to other stars.** `174500-2900.4`: 1848 rows,
  145 of its own, 3 of them measured.
- Some files have a 14th column, `FLAG`, not explained anywhere. Found in 6 of 440
  listed stars, all at RA 00h 00m 00-06s; 0 in all 3230 rows. Kept when present.
- Five apertures, 2 to 6 pixels wide. **The column order differs from dataset to
  dataset, also within one file.** The first column is an aperture chosen by the
  archive, the others follow in rising order; the errors have the same order.
  Read it from the `# HJD` header line of each dataset. Found on 2026-12-16 in 139
  datasets of 29 stars: first is `MAG_4` at 8.2-8.6 mag, `MAG_3` at 9.0-10.4,
  `MAG_2` at 9.6-11.2, `MAG_1` at 10.7-12.9, `MAG_0` from 11.5 on. The help page
  gives nearly the same rule: aperture = 12 - V
  (`https://www.astrouw.edu.pl/asas/explanations.html`). lcserver does not read
  the header: see the next ticket.
- One star has several datasets (observed fields), whose mean magnitudes may
  differ slightly. Grades A to D; 29.999 means not measured.
- The errors are "frame errors describing average photometric quality of the
  frame", not errors of the star's own measurement.
- Calibration: "transformed into the standard 'I' and 'V' system using Landolt
  and Hipparcos" (`https://www.astrouw.edu.pl/asas/?page=catalogues`).
- Calibration, from the help page: "ASAS v magnitudes are converted to Johnson's V
  using V=v+const calibration only (no color correction)", and "ASAS never
  pretended to be on any standard system".
- A request returns every entry within 25 arcsec of the position, so a file can
  hold neighbours and double entries with another `desig`.
- **HJD is UTC at the start of the exposure (our result, 2026-12-16).** 12 fast
  variable stars were compared with SuperWASP (UTC, middle of the exposure) in
  2006-2008. ASAS is early by 89 s (formal error 4 s; scatter a little larger);
  half of the 180 s exposure is 90 s. A plain JD fits clearly worse.
- **One HJD for the whole frame:** stars 4 to 6 degrees apart have the same HJD on
  525 to 598 common frames, although their own corrections differ by up to 54 s.
- Dates found: HJD 2451868.6 to 2455168.9 (20 November 2000 to 3 December 2009).
- Sky: 512 fields with centres from -88 to +24 degrees, so up to +28.
- **The errors (`MER_0` to `MER_4`) belong to the frame, not to the star.** Four stars
  of 9.3 to 13.7 mag have identical errors on all their 597 common frames. Against
  the real scatter they are about 3 times too large at 9.3 mag, right at 11.9 and
  about 3 times too small at 13.7 (aperture chosen by the archive).

Decisions (2026-12-16):

- Zero point: `Generic/Johnson.V` of SVO, 3617.5031467419 Jy, Vega. The photcal
  group says that this is our choice, and quotes the archive on its calibration.
- Time: the archive's HJD unchanged, `UTC`, `HELIOCENTER`. The column description
  says: start of the exposure, add 90 s for the middle, measured by us; one HJD
  for the whole frame.
- `mag`, `mag_err`: the aperture the archive chose (the first column), its number in
  `aperture`. Also `mag_0` to `mag_4` with `mag_0_err` to `mag_4_err`. Each pair has
  its own photcal group.
- The errors are normal error columns. Columns, table and plugin description warn
  that they are averages for the frame.
- One light curve for a star, all fields together; `is_requested` is the default
  label column; `designation`, `field` (the dataset) and `grade` can be chosen too.
- `is_requested` (1 or 0) marks the rows of the star that was asked for; the user
  decides what to remove. Rows without a measurement are kept too.
- Keep every row the archive returns within 25 arcsec; the archive's designation is
  a column, and the description warns about neighbours.
- 29.999 (not measured) and 99.999 (not explained, looks the same) become empty
  cells; the file says so. This is an exception to "values unchanged".
- Keep all grades, with the archive's meaning of A to D.
- The search lists every designation as its own row, also close entries whose light
  curves overlap; the note of the row explains it.

Steps: (1) search (done); (2) download (done); (3) VOTable, provider class, registration
(done 2026-12-16);
(4) documentation (done 2026-12-16); (5) live check in the application (done 2026-12-16).

**3. NGTS** (`ngts.py`)

- Next Generation Transit Survey: twelve 20 cm telescopes at Paranal, one
  filter from 520 to 890 nm, 13 s cadence, 2015-2018 (from lcserver).
- Served by ESO's catalogue TAP, `https://archive.eso.org/tap_cat`, tables
  `safcat.NGTS_SOURCE_CAT_V2` and `safcat.NGTS_LC_V2`. 72 fields, 628 268 rows
  in the source catalogue, Dec -66 to +10, down to magnitude 16.
- Columns: `HJD`, `SYSFLUX` and `FLUX_ERR` (adu/s), `FLAG`. A light curve has
  100 000 to 200 000 measurements.
- The columns give no zero point for the flux, only one catalogue magnitude for
  each star (`NGTS_MAG`, from APASS I).

Done on 2026-12-16: the plugin `ngts_dr2`, see `docs/providers/ngts_dr2.md`.

Open:

- **Some light curves have the name of another star** (section 4 there). The
  mistake is in the original file `FLUX_NG0532-3633H.fits`, not in ESO's query
  service. Reported to ESO (`support@eso.org`) by 2026-12-16. After the answer:
  change the warnings and the page, and decide about "the real light curve of a
  star" (described at the end of section 4, not implemented).

**4. Hipparcos** (`hipparcos.py`)

Done on 2026-12-16: the plugin `hipparcos`, see `docs/providers/hipparcos.md`. The
light curves come from ESA's page, because the files at CDS are missing. The flag
mask 440 of lcserver is right: it is the rule of Volume 1, Field HH5.

Open:

- **`centre_epoch` in the application.** `gaia_dr4_esac` and `hipparcos` support it,
  but the application does not send it, so fast stars are missed. To discuss.
- The star list answered slowly (2 to 21 s). If it stays so: the VizieR mirror at
  CfA gave the same list in 0.7 s.

**5. FRAM** (`fram.py`)

Done on 2026-12-16: the plugin `fram`, see `docs/providers/fram.md`.

Open: a letter to the maintainer of the archive with questions about the time (start or
middle of the exposure, correction to the Sun), the flags, the magnitude system, z and N, the
aperture, the camera offsets, the citation and a sky map. After the answer: replace the "unknown"
texts in the VOTable and section 5 of the page.

**6. MMT-9, Mini-MegaTORTORA** (`mmt9.py`)

Done on 2026-12-16: the plugin `mmt9`, see `docs/providers/mmt9.md`.

Open: the same letter asks about the time, the flags, the citation, a column for good points in the text
table, the colour correction, the fixed positions of fast stars, the false bright points and a sky map. After the
answer: replace the "unknown" texts in the VOTable and section 4 of the page.

**Skipped for now:** BGDS, APPLAUSE, DASCH.

**7. ATLAS** (forced photometry on request, not a mission)

Done on 2026-12-17: the service `atlas`, see `docs/forced_photometry.md` and `docs/providers/atlas.md`.

The position and proper motion come from Gaia DR4 with `forced_photometry/gaia_position.py`.

ZTF has a similar service; the same interface can be used.

### Other lcserver light-curve sources: decide which to implement (opened 2026-12-18)

Go through the list and decide, one by one, which to implement. lcserver was
still at commit `cf67ead` (2026-12-12) on 2026-12-18. Names are from each
module's `@survey_source(name=...)`; sources are the URLs in the module.

| lcserver module | Survey | Where lcserver gets it |
|---|---|---|
| `css.py` | Catalina Sky Survey (CSS) | `http://nunuku.caltech.edu/cgi-bin/getcssconedb_release_imgN.cgi` |
| `ptf.py` | Palomar Transient Factory | IRSA, catalogue `ptf_lightcurves` |
| `kelt.py` | KELT | NASA Exoplanet Archive TAP (`kelttimeseries`) |
| `nsvs.py` | NSVS | VizieR `II/287` |
| `kws.py` | Kamogata Wide-field Survey | `http://kws.cetus-net.org/` |
| `omc.py` | INTEGRAL OMC | `https://sdc.cab.inta-csic.es/omc/` |
| `corot.py` | CoRoT | CDS `B/corot` |
| `wise.py` | WISE / NEOWISE (infrared) | IRSA |
| `pgir.py` | Palomar Gattini-IR (infrared) | NOIRLab Data Lab |
| `vista.py` | VISTA surveys VVV, VMC (infrared) | ESO `https://archive.eso.org/tap_cat/sync` |
| `nsc.py` | NOIRLab Source Catalog (NSC DR2, DELVE-MC) | NOIRLab Data Lab |
| `skymapper.py` | SkyMapper Southern Survey DR4 | NOIRLab Data Lab |
| `catch.py` | Archival survey images (CATCH) | `https://catch-api.astro.umd.edu/`; built for comets and asteroids, probably not a variable-star light curve (not checked) |
| `bgds.py` | Bochum Galactic Disk Survey | GAVO `https://dc.g-vo.org/tap/sync` (skipped for now, see above) |
| `applause.py` | APPLAUSE, plate archive | `https://www.plate-archive.org/tap` (skipped for now) |
| `dasch.py` | DASCH, Harvard plates | `https://api.starglass.cfa.harvard.edu/public` (skipped for now) |

Already covered: AAVSO, ASAS-SN, ASAS-3, ATLAS (forced photometry), FRAM,
Gaia, Hipparcos, Kepler, Kolonica (`upjs_ts`), MMT-9, NGTS, OGLE, TESS,
SuperWASP, ZTF. `tess_pixel.py` matches the TESS cutout page of the host
application, not a plugin. Not light curves: APOGEE, DESI, ESO, IACOB, IUE,
LAMOST, SDSS (spectra), SPHEREx (spectrophotometry), and the helper modules.

#### BGDS at GAVO: facts and decisions (2026-12-18/19)

- Route (decided): SSA over TAP, then the light curve from `accref`; no
  DataLink code. TAP `https://dc.g-vo.org/tap/sync`, table
  `bgds2.ssa_time_series` ("metadata about the photometric time series from
  BGDS in IVOA SSA format", tap_schema). `accref` is
  `http://dc.g-vo.org/bgds/l2/tsdl/dlget?ID=<obs_id>`, mime
  `application/x-votable+xml`. Use cone searches only: a count over the whole
  table and `WHERE ssa_length > 300` timed out on the sync service.
- Extra columns besides `ssa_*`: `obs_id`, `time_min`, `time_max`, `amp`,
  `med_mag`, `field`, `ra`, `dec`, `gdr3_id`, `var`, and arrays `mjds`, `mags`,
  `mag_errs` (not used).
- One row per star, band and field; overlapping fields are not matched
  (`bgds2.phot_all` description). Example: Gaia DR3 4159943664658234240 has
  rows in GDS_1825-0623 (72 points) and GDS_1825-0823 (68 points).
- The accref file is complete: `BGDS-1642-4612-i-251.6868364-46.9228052` has
  256 rows, as `ssa_length` says (checked by the developer). lcserver's
  154-point cut concerns the `lc_all` arrays only.
- File (`BGDS-1825-0823-r-275.9226838-7.3977373`, 74 rows, DaCHS 2.13.4):
  TIMESYS `timeorigin` 2400000.5, TCB, BARYCENTER; `obs_time`, `phot` (mag),
  `mag_error`, `stamp_url` (a cutout per point); PhotCal GROUP with
  `filterIdentifier` "SDSS/r" and `effectiveWavelength` 6.12e-7 m, but no zero
  point and no magnitude system. Citation in the file `2026AN....34770087B`;
  `ssa_reference` in the table `2015AN....336..590H`.
- `gdr3_id` (decided): the file's PARAM is empty (`value=""`,
  `<VALUES null="-1">`), astropy shows it as 0. Fill it in place from the SSA
  row's `gdr3_id`, and add to its DESCRIPTION: "Value taken from the BGDS SSA
  table (bgds2.ssa_time_series) for this obs_id; the data file left it empty."
  When the SSA row has no id, write the declared null -1. The developer will
  tell GAVO about the empty value.
- Zero points (decided 2026-12-19): ours, from 2015AN....336..590H Table 1,
  with SVO ids `SLOAN/SDSS.rprime_filter`, `SLOAN/SDSS.iprime_filter`,
  `Generic/Bessell.B`, `Generic/Bessell.V`; see `docs/providers/bgds_dr2.md`, 3.
- Open: ask GAVO which time frame is right (TCB barycentre in the files,
  topocentric UTC in the SSA table).

### Found on the way

- volightcurve gives a column without a unit the unit `mag` when its name
  contains "mag", for example `image_id`. It warns, but the guess is wrong.

### Check the other plugins: does the VOTable explain itself?

Rule added on 2026-12-16 to `docs/adding_a_lightcurve_provider.md`, section 5.2.
SuperWASP follows it. Read one issued file of every other plugin against the
list there, and correct what is missing.

Read on 2026-12-16: the light curves the test suite issues, and the saved genuine
Gaia DR4, OGLE, UPJS, ZTF, TESS and Pan-STARRS1 files. A dash means that nothing is missing there.

| Plugin | Column descriptions | Photcal group descriptions | Table description |
|---|---|---|---|
| `tess` | none | none | points to `docs/providers/tess.md` |
| `kepler_k2` | none | none | points to `docs/providers/kepler_k2.md` |
| `panstarrs1_dr2` | none | none | one line |
| `ztf_dr24` | from the archive; `catflag` does not give its codes, and the text of `mag_err` is cut off | none | - |
| `gaia_dr4_esac` | - | - | none |
| `ogle_ocvs` | - (from the archive) | none | one line (from the archive) |
| `gaia_dr3_veb`, `personal_ts`, `upjs_ts` | - (from our service) | none | one line (from our service) |
| `gaia_dr3_ari` (hidden) | - | only the filter | one line |
| `aavso_aid` | 9 marked "TO CONFIRM" | - | - |
| `asassn`, `superwasp_dr1` | - | - | - |

`gaia_dr3_aip` has its own ticket below. In `upjs_ts` the service describes the
magnitude column `phot` as "Flux"; that is to be corrected in the service.

Order of work, one plugin at a time; the texts and their sources are discussed
before the code is changed:

1. `gaia_dr4_esac`: the table description (the smallest change).
2. `panstarrs1_dr2` and `ztf_dr24`: texts from the archives' documentation, with
   exact references.
3. `tess` and `kepler_k2`: the largest part, each pipeline has its own columns.
   The file itself says where the zero point comes from and how uncertain it is.
4. `ogle_ocvs`, `gaia_dr3_veb`, `personal_ts`, `upjs_ts`: the group description;
   for our own services perhaps in the service instead of the plugin.
5. `aavso_aid`: find out the columns marked "TO CONFIRM".

### Improvements

1. **astropy VOTable writer** (in volightcurve). The C TABLEDATA writer writes
   one byte past its buffer when a row's text is exactly a power of two long.
   Reproduced on astropy 6.1.7 with `PYTHONMALLOC=debug`; 8.0.3 has the same
   code. We use that writer in
   `volightcurve/src/volightcurve/votable_writer.py`. lcserver switches to the
   Python writer (`__init__.py:96`) and measured it as about 10% slower.
2. **"No data" versus "archive failed"** (`utils.py:711`). Belongs with
   "Explain empty results" below.
3. **Cut-off replies** (`utils.py:915`): detect a VOTable that arrived
   incomplete and ask again.
4. **Gaia DR4 `phot_ccd_proc_flags`** (`gaia.py:129`): lcserver gives the order
   as SM, AF1-AF9, BP, RP, with bit 7 meaning "rejected", and cites DR4
   documentation 25.12.1. Check that section first; our docs call the layout
   unknown.
5. **ZTF `clrcoeff`** (`ztf.py`): keep the colour coefficient as a column,
   without applying it.
6. **TESS TASOC and CDIPS** (`tess.py`): its notes on their units (ppm flux,
   magnitudes) may help to calibrate them.

Not for us: conversion to a common g scale with an assumed colour (invented
calibration), and dropping points by default.

## Photcal groups of the issued VOTables (opened 2026-12-16)

Rule (volightcurve `TODO.md`, "One place for the pairing of columns"): a photcal
group holds at most one flux with its error and one magnitude with its error.
What an archive sends, it sends; what we issue follows the rule.

**Checked on 2026-12-16: no plugin breaks it.** Checked were the light curves
issued in the test suite, the saved Gaia DR4 files, and live ones from
`ogle_ocvs` and `personal_ts`. `kepler_k2` was checked in the code only. The genuine
Gaia DR4 CCD file breaks the rule (`af_*` and `sm_*` share one group), but the
one we issue has a group for `flux` with `flux_error` and one for `mag` with
`mag_error`.

Open:

1. **A general test: done 2026-12-16.** `tests/test_issued_calibration.py` checks
   the light curves of every registered plugin; a plugin without a case fails.
2. **Gaia DR4 `mag` has no error: done 2026-12-16.** `mag_error` is issued,
   calculated by volightcurve from `flux_over_error`.
3. **Own calculation of magnitude errors:** only Gaia DR3 (AIP) uses it; see the
   next ticket.
4. **Wrong text in `docs/mission_lightcurve_providers.md`, section 8: corrected
   2026-12-16.**

## Gaia DR3 (AIP): calibration (postponed 2026-12-16)

The plugin `gaia_dr3_aip` is hidden, and it is not certain that the archive keeps
DR3. Do this only when the plugin is shown again; if AIP drops DR3, remove the
plugin and `shared/gaia_epoch_mag_error.py` instead.

1. **Magnitude errors:** `shared/gaia_epoch_mag_error.py` calculates them with its
   own formula. All conversions belong in volightcurve, which has
   `snr_to_mag_err`. Used in `fetch_metadata.py` and `epoch_photometry.py` of the
   plugin. The values must stay the same; check on `tests/data/gaia_aip.vot`.
2. **The VOTable does not explain itself:** no description of the table, the
   columns or the photcal group, and it does not say that `mag_error` is
   calculated by us.
3. **The flux is not issued,** so the signal-to-noise column (`transit_flux_over`,
   `flux_over`) has no photcal group to belong to. The archive table has the flux
   (`g_transit_flux`, `bp_flux`, `rp_flux`). Decide whether to issue it; then both
   go in one group, as in Gaia DR4.

## Tell the lcserver author about the ASAS-3 aperture bug (opened 2026-12-15)

The developer will report this, after our own ASAS-3 plugin is implemented.

**Bug.** `lcserver/processing/asas3.py` (commit `cf67ead`), function
`_parse_lightcurve`, takes the five magnitudes of each row as apertures
0, 1, 2, 3, 4. The file's own header gives another order, the same for the
errors. The order is not fixed (see ASAS-3 above); in this example:

    #     HJD      MAG_3  MAG_0  MAG_1  MAG_2  MAG_4    MER_3 MER_0 MER_1 MER_2 MER_4 GRADE FRAME

| lcserver's name | What the column holds |
|---|---|
| `mag_0` | `MAG_3` |
| `mag_1` | `MAG_0` |
| `mag_2` | `MAG_1` |
| `mag_3` | `MAG_2` |
| `mag_4` | `MAG_4` (correct) |

**Proof.** Star `013725-4540.7`, dataset 1 (`F0045-48_091`) has one row, so its
reference magnitudes must match that row:

- Header: `cmag_0`=9.251, `cmag_1`=9.234, `cmag_2`=9.253, `cmag_3`=9.265,
  `cmag_4`=9.274.
- Row 2521.77412: 9.266 9.252 9.234 9.253 9.274.

They agree (to 0.001) only in the order 3, 0, 1, 2, 4.

**Effect.** The user can get another aperture than the one chosen, and for one
star different apertures from different datasets. The table above is for this
example only. The error is small for single stars and larger for blended ones.

**Fix.** Read the column order from the `# HJD ...` header line of each dataset.

To see the file: POST `desig=013725-4540.7` to
`https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?013725-4540.7,asas3`.

## ASAS-SN: move the plugin to Sky Patrol V3 (opened and done 2026-12-15)

Why: the `asassn` plugin stopped working. It used the Sky Patrol V2 client
(`pyasassn`), and the V2 server no longer has any catalogues. Checked on
2026-12-15: `http://asassn-lb01.ifa.hawaii.edu:9006/get_counts` returns
`{"master_list": 0}`, and a cone search on `stellar_main` fails with
`ValueError: invalid catalog`.

Sky Patrol V3 replaces it: `https://asassn-v3.ifa.hawaii.edu/v3`, described in
`https://asassn-v3.ifa.hawaii.edu/docs/api.html` and `.../docs/data-stars.html`.

Way of working: one step at a time. Each step is discussed and decided first,
and only then implemented. The suggestions below are not decisions.

### Facts about V3

Checked on star 24883984 (3761 rows: g 3206, V 555), unless a page is named.

- It is a plain HTTP API. No account is needed for the requests used here.
- Cone: `/stars/cone?ra=&dec=&r=`. Without an account `r` is at most 60
  arcsec; 61 gives HTTP 400.
- Gaia id: `/stars/gaia/{dr2|dr3|dr4}/{source_id}`. No match gives HTTP 404.
- One star: `/stars/{star_id}` gives the position, reference g magnitude, Gaia
  ids, and the number of rows for each field and band.
- Light curve: `/stars/{star_id}/lc?format=ecsv`, with `cols=full` for all
  columns.
- The catalogue holds stars with g < 18 and 77,421 white dwarfs (text of the
  404 answer). V2 star ids are different numbers and do not work.
- Time: `bjd` is BJD_TDB at mid-exposure. `jd` (JD UTC) comes only with
  `cols=full`.
- Both `mag` and `flux` (mJy) are given. They agree through 3631 Jy in g (AB)
  and 3836.3 Jy in V, the zero points the plugin already uses.
- Non-detections have `detected = 0` and `mag_err = 99.999`. Their `mag` is
  the 5-sigma limit, not a measurement. Their `flux` is a real measurement
  and can be negative.
- One band can come from several fields and cameras, each field with its own
  calibration.
- `quality` is a bit mask, described at `/v3/flags`. The V3 website hides
  `0x617` by default; the API hides nothing.
- The errors are statistical only. For g < 12 the real scatter is 2 to 4 times
  larger (`data-stars.html`, "Uncertainties").
- The file gives a `release_id`, which V3 asks authors to cite.

### Steps

1. **Access.** Done 2026-12-15 (`v3_client.py`). Decided: plain HTTP with
   `requests`; timeout 10 s to connect, 180 s to read; one repeat when V3 is busy
   (`Retry-After` of at most 10 s); no account token. An unknown star has its
   own error, so a search can return an empty result and a download can fail.
2. **Discovery.** Done 2026-12-15 (`v3_search.py`, `v3_catalog.py`). Decided: search by
   position only, in both lists, stars first; at most 60 arcsec. Names and Gaia ids are left
   to the caller's name resolver. Described in `docs/providers/asassn.md`, section 1.
3. **`lc_key`.** Done 2026-12-15. `star_id` or `transient_id`, and `band`. An old V2 key is
   refused with a message that asks for a new search.
4. **Retrieval: columns and rows.** Done 2026-12-15 (`v3_lightcurve.py`, `v3_votable.py`).
   Decided: all three types of photometry (`red`, `sub`, `sub_ref`; the last is
   calculated, two requests) in one table, one row per
   image, for stars and transients; all rows kept; no magnitude for a non-detection; label
   `camera`. Described in `docs/providers/asassn.md`, sections 2 and 3.
5. **Time.** Done 2026-12-15: `bjd`, declared as `TDB` and `BARYCENTER`.
6. **Calibration.** Done 2026-12-15. Each type has its own photcal group with `flux` and `mag`.
   `g`: AB, 3631 Jy. `V`: Vega, 3836.3 Jy. The zero points follow from the magnitudes and fluxes
   of V3. Reasons in `docs/providers/asassn.md`, section 4.
7. **Period and epoch.** Done 2026-12-15. Left out: V3 does not send them, and
   `lc_discovery.vsx` gets them from VSX for any mission.
8. **Finish.** Done 2026-12-15. Removed: the V2 modules and their tests, the `asassn` extra with
   the `skypatrol` fork, and in the host the `skypatrol` requirement, the V2 tests, probe script
   and note.

### Later

- **Registered access.** Optional account token for higher limits: 10,000 requests a day instead
  of 500, shared by all users of one server. See `docs/providers/asassn.md`, section 5.

### Transients in V3 (checked 2026-12-15)

Some transients have no Gaia DR3 id, and V3 keeps transients apart from stars.
The star cone at the position of AT 2025abao (r = 5 arcsec) is empty, but V3
has it as transient 9100.

- There is no cone search for transients. `/transients/table` accepts ranges:
  `f_ra=9.69..9.71&f_dec=40.76..40.78` returned exactly AT 2025abao. A box
  request and our own distance check can replace the cone. The table has
  177,580 transients and is rebuilt daily.
- This address is used by the V3 website but is not in the API reference, so it
  can change. `/transients/{transient_id}/lc` is in it.
- The light curve comes as `sub` (difference image, the default), `sub_ref`
  (difference plus reference) or `red` (total light in the aperture, with
  neighbours). For transient 9100 `sub` has 5647 rows and 150 detections.

A working V3 reader to compare with: `lcserver/processing/asas.py` in
`https://github.com/karpov-sv/lcserver`, commit `ec37484` (MIT licence).

## Gaia DR4 light curves from parquet files (opened 2026-12-13)

An extra way to download Gaia DR4 epoch photometry: the parquet files
on the ESA CDN,
`https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/`.
DataLink stays the default. The host application and other users do
not use the parquet route unless they ask for it.

- Scope: epoch photometry (transits) only for now. Other epoch products
  on the CDN (per-CCD data and others) exist for only some stars and
  are out of scope.
- It must handle one star or many, and is aimed mainly at tasks with
  many stars.
- PHOTCAL: taken from a DataLink response. This is the developer's
  decision.
- Reader: DuckDB 2.0 or later. No custom page reader is needed: from
  2.0, DuckDB downloads only the pages that hold the star. One star
  costs about 4–7 MB for all columns, against 135 MB with 1.5.6.
  Select only the columns that are needed. The measurements are in
  `../dr4_parquet_tmp/DuckDB_one_star_reads.md`, which the data agent
  confirmed on 2026-12-13.
- Dependency: DuckDB is an optional extra (developer's decision,
  2026-12-13). DuckDB 2.x needs Python 3.11 or later, while the package
  stays at `requires-python = ">=3.10"`. So the extra needs Python 3.11
  or later. On Python 3.10, pip silently installs DuckDB 1.5.6, so the
  plugin must check the version and fail with a clear message.
- Bulk reads on one connection: set
  `SET enable_external_file_cache = false` (otherwise memory grows by
  about 21 MB per file). Select stars by `source_id` over the whole
  file, because a star can be split between row groups.
- To check: does `issue_transit_band` accept a VOTable built from the
  parquet data?

## Explain empty results: DISCOVERY_META_EMPTY_REASON (postponed 2026-12-13)

A plugin that knows the star but has no data for it should say so, so
the host can stop instead of going on to ask Simbad. Example: AAVSO
knows V477 Lyr (AUID 000-BDT-883) but has 0 observations of it.

## AAVSO (`aavso_aid`) open items

- Column descriptions marked TO CONFIRM in
  `src/lc_discovery/providers/aavso_aid/votable.py`: they need AAVSO
  documentation.
- The developer reviews and extends the band-to-filter map
  `AAVSO_BAND_FILTER_IDENTIFIER` in `providers/aavso_aid/config.py` by
  hand.
- The cone-search limit (radius at most 1′, AUID required) is a design
  choice and may be revisited.
