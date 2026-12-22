# Kepler and K2 archive (`kepler_k2`)

Expands [schema.md](../schema.md). MAST pipeline light curves of the Kepler spacecraft
(Kepler and K2) via Lightkurve. Pixel products are not this plugin. The plugin is independent of
`tess`: it imports nothing from `providers/tess`, and it keeps its own copy of the MAST
timeout wrapper.

Registered as `kepler_k2`. Install with `pip install -e ".[kepler_k2]"` (Lightkurve).

Facts about the star identifiers and the calibration come from the notes
`kepler_k2_calibration_and_identifiers.md` (maintainer's agent, 2026-11-29), checked against
real files where this note says so.

## 1. Discovery

### 1.1 Identifiers

The `KIC` prefix (Kepler) or the `EPIC` prefix (K2) is **required**: `KIC 11904151`,
`KIC:11904151`, `EPIC 210437941`. A bare integer is not accepted. Lightkurve itself warns that a
bare number may be a KIC, an EPIC or a TIC, and this package already reads bare numbers as TIC
in the `tess` plugin.

The number after the prefix is checked against the ranges Lightkurve uses
(`lightkurve/search.py`, `search_lightcurve`): KIC 1 to 13161029, EPIC 200000001 to 252090717.
A number outside its range raises an explicit `ValueError`. The range table of Huber et al.
(2016) in the notes is wider (custom-aperture targets); Lightkurve's ranges are followed so that
the plugin never contradicts the library it calls.

Simbad cross-identifiers are scanned for `KIC` or `EPIC`. An alias with a number outside the
range is skipped and logged. Whether Simbad lists a KIC or EPIC for a star is not guaranteed.

Names such as Kepler-10, KOI-xxx or K2-xx are planet designations, not catalogue ids; they go
to the name resolver.

### 1.2 Search

Id lookup calls `search_lightcurve("KIC n", mission="Kepler")` or
`search_lightcurve("EPIC n", mission="K2")`. Cone search calls it with both missions. Every
product in the cone is kept. The closest target is not selected. The maximum cone radius is
**10 arcmin** and cone results are capped at **500** rows (the TESS values; not yet tuned for
Kepler).

One catalogue row is one MAST **product file**. For short cadence a quarter has up to three
monthly files with the same quarter, author and cadence; they are told apart by the `Part`
column (1, 2, 3, empty when a quarter has one file).

Rows whose MAST target is not a KIC or EPIC are omitted and logged. Verified case: the cone
search returns Kepler background products (author `KBONUS-BKG`) named by Gaia DR3 source ids.

Extra columns declared on the provider: **Mission** (`Kepler` or `K2`),
**Quarter/Campaign** (`Q4`, `C4`), **Part**, **Exp** (`1800s`), **Author**.

The quarter of a Kepler row comes from the `mission` label (`Kepler Quarter 04`), because the
`sequence_number` column is empty for Kepler. K2 uses `sequence_number`.

`lc_key` payload: `mission`, `id`, `segment` (quarter or campaign), `author`, `exptime`,
`product_filename`. The file name is part of the identity because of the short-cadence parts.

`t_min` and `t_max` are the MJD values MAST gives. **For Kepler they span the whole mission
(54953 to 56423), not the quarter**, so a time window filter cannot separate Kepler quarters.
K2 values are per campaign. `mag` is empty: the search table has no catalogue magnitude. The
catalogue magnitude is kept in the issued table (section 3.4).

Authors seen on MAST for K2: `K2`, `K2SFF`, `EVEREST`, `K2SC`, `K2VARCAT`. Discovery lists every
author. The installed Lightkurve (2.6.0) has **no reader** for `K2SC` and `K2VARCAT`: fetching
them fails with an explicit message and leaves the cache unchanged.

## 2. Retrieval

Lightkurve search with the target, mission and author, then the one row whose
`productFilename` equals the key's file name. Zero or more than one match raises `ValueError`.
The FITS file lives in the Lightkurve cache and is shared by all callers on the machine. A cache
hit does no network call; a truncated cached file is purged and downloaded once more.
`fetch(lc_key, force_refresh=True)` deletes the file of that product and downloads it again;
`purge_cache(lc_key)` deletes the file only.

Every MAST call runs under a 300 s wall-clock limit (`mast_timeout.py`). On the limit, a
connection error or a request timeout the plugin raises `ArchiveUnreachableError`. It is a
network failure and never means that the target has no data.

## 3. What we change

The archive FITS is not returned. The issued VOTable is built here. As in the `tess` plugin, no
column is dropped from an unreviewed author, and whether the result is usable is the caller's
decision.

### 3.1 Time

Lightkurve `TIME` is BKJD (BJD - 2454833), TDB, barycentre. The Lightkurve time object is
checked (`format` `bkjd`, `scale` `tdb`); another format or scale raises an explicit error.
Issued `time` is MJD (`BKJD + 2454833 - 2400000.5`), UCD `time.epoch`, TIMESYS TDB /
BARYCENTER / `timeorigin=2400000.5`.

### 3.2 Calibration of flux in electrons per second (approximate)

Kepler and K2 flux columns in `e-/s` get a PhotCal with zero point flux `1 count/s` (electrons
per second are written as `count/s`, as in the `tess` plugin) and a **magnitude zero point of
25.1 for Kepler and 25.3 for K2**. These are **approximate and are not issued by the archive**:

| Mission | Zero point | Basis |
|---|---|---|
| Kepler | 25.1 | Derived by the notes from the pre-flight benchmark: a G2V star with Kp = 12 gives 1.74e5 e-/s (Jenkins et al. 2010, as quoted in arXiv:1302.2867 and arXiv:2201.07059); 12 + 2.5 log10(1.74e5) = 25.10. NExScI quotes 1.72e5 e-/s through PDC, which gives 25.09. |
| K2 | 25.3 | Lund et al. 2015 (arXiv:1504.05199): Kp = 25.3 - 2.5 log10(median flux), quoted for a 3-pixel aperture; also arXiv:1609.00534, arXiv:2107.01483, arXiv:1611.07080. Armstrong et al. 2015 (arXiv:1412.6304) give 25.0 to 25.3 depending on the aperture. |

No retrieved source explains why the two values differ, and none is claimed. The notes expect
an uncertainty of roughly 0.1 to 0.2 mag; that is the notes' judgement and no uncertainty number
is written into the product. The statement "approximate", the values and the papers are written
in the table description of every product that carries them.

The zero point is attached **from the unit read from the file**, for known and unknown authors
alike (electron or counts per second); the mission comes from the key. A flux with another unit
gets the passband only. Background columns get no PhotCal at all: they are not values. Convert
to magnitudes before any normalisation: after normalisation the e-/s scale is lost.

**Annotation (proposed light-curve annotation, `lightcurve-annotation`, commit `8d67746`,
sections 3.2 and 3.3).** Each flux column is one measurement, one `GROUP name="measure"`: the
flux (`phot.flux`), its error (`stat.error;phot.flux`) and `time` (`time.epoch`). The `PHOTCAL`
group of a flux lists the flux only. `sap_bkg` and its error, when present, are ancillary
members (`instr.background`, `stat.error;instr.background`) of **every** flux measurement, as
for TESS (a decision of the developer, 2026-12-22, `docs/providers/tess.md` 3.1); each
measurement's `DESCRIPTION` says so. No quality column is issued, so there is no flag.

### 3.3 Filter and magnitude system

Filter identifier `Kepler/Kepler.K` (SVO Filter Profile Service, checked by the maintainer),
effective wavelength 5978.1376 angstrom (the SVO `WavelengthEff`). The magnitude system written
is **Vega**, as in the SVO record. **Open point:** Brown et al. (2011) describe Kp as AB-based and
not exactly AB (the notes). The two statements differ; the SVO value is written until the
maintainer decides.

### 3.4 Catalogue magnitude

The header keyword `KEPMAG` (verified present in the primary header of Kepler, K2, EVEREST and
K2SFF products) is kept as the TABLE PARAM `kepmag` (unit `mag`, UCD `phot.mag`). For K2 it is the
EPIC value, which is heterogeneous (notes, section 4: `KepFlag`; Campaign 0 values are often the
proposer's magnitude). Comparing the median flux magnitude with `kepmag` is the caller's job; this
plugin only keeps the value.

### 3.5 Reviewed authors

| Author | Columns issued | Calibration |
|---|---|---|
| `Kepler`, `K2` | `pdcsap_flux`, `sap_flux` (with errors), `sap_bkg` (with error) | e-/s zero point of the mission (3.2) |
| `K2SFF` | `fcor`, `fraw`; no error column | Normalised (3.6) |
| any other (for example `EVEREST`) | every Lightkurve column | Role from `FLUX_ORIGIN`; zero point only if the unit is e-/s (3.2) |

Verified on real files (K2 campaign 4, EPIC 210437941): `EVEREST` flux, `fraw` and `fcor` are in
`e-/s` and are **not normalised** (median about 1.2e5), so EVEREST gets the K2 zero point of 3.2.
`K2SFF` `fcor` and `fraw` have no unit and a median near 1 (1.03 and 1.00). The notes' remark
that third-party K2 products are "often normalised" holds for K2SFF only among those checked.

### 3.6 Normalised flux (K2SFF)

Same treatment as QLP in the `tess` plugin. The unitless columns are written with the
dimensionless unit `1`, UCD `phot.flux;arith.ratio`. The zero point is flux `1` (dimensionless)
with the reference magnitude `KEPMAG` of the product. **This is an assumption of this plugin**, that the
flux is normalised to the star's typical level, so that flux 1 corresponds to the catalogue Kp;
it is not a calibration made by the pipeline. The table description says so. Never write `ct/s`
or `e-/s` for these columns.

## 4. Responsibility split

| Question | Answered by |
|---|---|
| What did the archive deliver, and what can be labelled? | this plugin |
| Does the time claim BKJD / TDB consistently? | this plugin (explicit error otherwise) |
| Which series is the default? Does the median flux magnitude agree with `kepmag`? | the caller |

## 5. Coverage

`list_missions()` reports the coverage of the whole mission, not of one star.

**Time** (`coverage.temporal`, two intervals in MJD, whole days rounded outward, with a gap of
about 300 days between them):

| Interval | MJD | Dates | Source |
|---|---|---|---|
| Kepler | 54953 to 56424 | 2009-05-02 to 2013-05-11 | MAST: first product `t_min` 54953.04, last `t_max` 56423.50 |
| K2 | 56728 to 58388 | 2014-03-08 to 2018-09-26 | MAST: campaign 0 `t_min` 56728.01, campaign 19 `t_max` 58387.02 |

The maintainer's report (`kepler_k2_coverage_report.md`, section 4) gives the prime mission end as
2013-05-08 (Kepler data-products page; K2fov says 2013-05-14). MAST holds data until 2013-05-11,
so the archive value is declared. The K2 engineering test (2014-02-04 to 2014-02-13) has **no K2
pipeline product on MAST** (query on `obs_collection=K2`, author `K2`: nothing before MJD 56700), so
K2 starts at campaign 0. The gap does not cut any star's light curve: the Kepler field (ecliptic
latitude about +65 degrees) and the K2 fields (on the ecliptic) do not overlap (intersection 0.000
deg2 in the report). A K2 target has 28 to 89 days per campaign, some fields were observed in two
or three campaigns (for example C5 and C18, three years apart).

**Space** (`coverage.spatial`, one IVOA MOC string, ICRS) is the union of the Kepler prime field
(84 science channels, four roll seasons), K2 campaigns 0 to 19 (channel corners of the published
`k2-footprint.json`, dead modules excluded) and the K2 engineering test field. It is stored in
`providers/kepler_k2/coverage_data.py`, written by `tools/build_kepler_k2_coverage.py` from the
full-resolution MOC in `tools/kepler_k2_coverage/kepler_k2_union.moc.fits` (order 12, 1997 deg2).
The stored string is **order 8 (2527 deg2, about 80 kB)**: at order 12 the ASCII form has 3.4 MB,
too large to travel with every `list_missions()` call. A lower order only enlarges the footprint,
which is the safe direction for a rule that skips a mission only when the target is explicitly
outside it. The geometry script that builds the FITS MOC, the source report and the FITS itself
live in `tools/kepler_k2_coverage/`.

What the footprint is and is not (from the report, section 2):

- It says where the instrument pointed, not where a star has data. Only pre-selected targets
  received pixels (about 150000 in Kepler, about 10000 per K2 campaign). Use the KIC or EPIC id
  for target availability.
- The Kepler layer is the footprint over all seasons and includes the sky of modules that failed.
- The Kepler roll angle in K2fov (20 degrees, "preliminary") put several known Kepler stars off the
  silicon. The roll was fitted to the header of one target pixel file (KIC 7024511, quarter 11):
  32.84 degrees for season 0, residual 5 arcsec; nine well-known Kepler hosts fall on silicon at
  32 to 34 degrees. The fit rests on one header.
- The engineering field is in the footprint although MAST has no product for it (about 105 deg2).
- Edges are great-circle arcs between channel corners; the thin seams between the two outputs of a
  CCD are missing at full resolution (about 1.8% of the published C13 area).
- Validation in the report: 21 of 21 test positions as expected (Kepler hosts, K2 cluster fields
  inside; M31, Polaris, the LMC and Sirius outside).

**Spectral** coverage is not declared (`None`). Waveband is optical.

Open points: verify the roll with a full-frame image header per season; the Q8 and Q9 dates
overlap in the Kepler data-products table (probably a typo of the source); the K2 "first light"
field (c1001) and campaign 20 (never observed) are not in the footprint.

Other defaults not tuned for Kepler: the default and maximum cone radius are the TESS values.
