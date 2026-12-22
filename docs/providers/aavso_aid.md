# AAVSO International Database (`aavso_aid`)

Expands [schema.md](../schema.md).

Observations of variable stars contributed by observers worldwide, served by the AAVSO
through VSX. AAVSO holds one pooled table per star (visual, CCD, DSLR, photoelectric). This
plugin issues **one light curve per star and AAVSO band**. Observer code (`by`) and
observation type (`obsType`) stay columns; the light curve is not split by them.

No account is needed. On 2026-12-10 every request below answered without a login, and the
AAVSO Data Usage Guidelines (dated 2025-10-01, page 1) say: "The AAVSO provides free access
to a growing collection of data". They ask users to acknowledge the observers and the AAVSO
(section 3.4).

All values in this note were checked on 2026-12-10. The recorded answers are in
`tests/data/aavso_aid/`.

## 1. Discovery

All requests go to `https://vsx.aavso.org/index.php`, one at a time and at least 1 s apart
(the server has bot protection), with the user agent `lc_discovery` and no contact address.
The same `view=` parameters on `www.aavso.org` answer HTTP 403 with a Cloudflare challenge
page, so that host is not used.

| Step | Request | Answer |
|---|---|---|
| Name or AUID to star | `view=api.object&ident=<name or AUID>` | XML `<VSXObject>`; an unknown name gives an empty `<VSXObject/>`. `SS Cyg` and `000-BCP-220` give byte-identical answers. |
| Cone to stars | `view=api.list&ra=<deg>&dec=<deg>&radius=<deg>` | XML `<VSXObjects>`. The radius is in degrees: at SS Cyg, `radius=0.03` (1.8′) lists stars at 0.89′ and 1.06′ but not one at 2.06′; `radius=0.05` (3′) adds stars at 2.06′ and 2.3′. |
| Observations | `view=api.delim&ident=<AUID>&delimiter=@@@`, optional `fromjd`, `tojd`, `band` | Text: a header line with 27 names, then one line per observation |

**Routes.**

- Name: `api.object` with the name; VSX resolves it. Simbad is not used.
- Id: the archive id is the **AAVSO Unique Identifier (AUID)**, for example `000-BCP-220`
  (`resolve_target` recognises one). AUID, not name: names vary in spelling
  (`SS CYG` and `SS Cyg` in one answer). Simbad does not list the AUID.
- Cone: `api.list`, then the stars inside the radius, nearest first. **Maximum radius 1′,
  default 10″** (in practice one star).

**Stars without an AUID are skipped (choice of 2026-12-10, may be revisited).** A VSX star
with no AUID gets no row and no download. On 2026-12-10 such a star
(`Gaia DR3 1972957690592232960`, 0.89′ from SS Cyg) gave a header-only answer, which fits the
reading that no AUID means no AAVSO observations, and trying each one costs one request per
star. One sample is not a proof. The switch is `REQUIRE_AUID` in `config.py`.

**Search downloads the observations.** There is no request that lists a star's bands without
its observations, so search downloads them, stores the answer (section 2) and counts the
bands. Without a time window it downloads the **whole history**; there is no record limit
(SS Cyg: 941 027 rows, 181 676 210 bytes, 34.0 s, 25.2 s before the first byte; one year of
SS Cyg: 26 257 rows, 8 MB, 5.8 s; AA And: 521 rows, 0.9 s). The description warns about
this; there is no guard. With `time_start_mjd` / `time_end_mjd` the window is sent as
`fromjd = MJD + 2400000.5` / `tojd`, and the rows describe that window only
(`provider_note` says so). The window is compared with Julian Dates of unknown time frame
(section 3.1).

**Catalogue row (one per band):**

| Column | Value |
|---|---|
| `distance_arcsec` | From the cone centre; `0.0` for a name or id search |
| `ra_deg`, `dec_deg` | VSX `RA2000`, `Declination2000` |
| `object_name` | VSX `Name` |
| `filter_name` | `AAVSO <band>`, for example `AAVSO V`, `AAVSO Vis.` |
| `filter_identifier` | From the band map (section 3.3); empty for an unmapped band |
| `n_points` | Observations of the band, upper limits included |
| `t_min`, `t_max` | First and last `JD` minus 2400000.5 (no frame change) |
| `object_class` | VSX `VariabilityType` |
| `survey` | `AAVSO International Database` |
| `provider_note` | Number of upper limits (`fainterThan` = 1), and the window when one was given |
| `mag`, `period`, `epoch` | Empty. AAVSO gives no catalogue magnitude. VSX periods are compiled from the literature, not derived from these observations, so none is given. |

Rows are sorted by distance, object name and filter name. `lc_key` holds the AUID, the band,
the window (`fromjd`, `tojd`), the VSX name and position.

## 2. Retrieval

Search stores the unchanged answer for one star and window in the cache directory
(`AAVSO_AID_CACHE_DIR`, default `cache/lc_providers/aavso_aid/`). Fetch reads it and keeps
the rows of the key's band. When it is missing (purged, or a key from elsewhere), fetch
downloads only that band with the server-side filter `band=<band>` (verified: `band=V` gives
only `V` rows) and stores that answer separately. `force_refresh` deletes both files of the
key and downloads the band again. `purge_cache` deletes both; the star file holds all bands
of the star and window, so the other bands are downloaded again too.

No row is dropped: upper limits, every `val` code and untransformed values stay.

## 3. What we change

The 27 columns of the answer are kept, with their names and order. Values are not changed.
Empty numeric fields and the text `None` (both occur in `uncert`) become null. A numeric
column other than `JD` and `mag` that holds a value which is not a number is issued as text,
and its description says so; such a value in `JD` or `mag` is an error
(`ProviderResponseFormatError`). An answer whose header differs from the 27 expected names is
an error too (the format changed).

### 3.1 Time

`JD` is the Julian Date as the observer submitted it. AAVSO states no time scale and no
reference position, and an observer may have submitted a heliocentric JD without any mark in
the data (up to about ±8.3 min). The plugin does not convert it and computes no HJD or BJD.

| Item | Value |
|---|---|
| `JD` FIELD | `datatype="double"`, `unit="d"`, `ucd="time.epoch"`, `ref="ts"` |
| `TIMESYS` | `ID="ts"`, `timeorigin="0.0"`, `timescale="UNKNOWN"`, `refposition="UNKNOWN"` |

`UNKNOWN` is a term of both IVOA vocabularies:
[timescale](http://www.ivoa.net/rdf/timescale) (2019-03-15: "Unknown or unavailable
timescale. This value indicates clients cannot transform the times reliably.") and
[refposition](http://www.ivoa.net/rdf/refposition) (2019-03-15: "The times cannot be
transformed to a different reference position reliably.").

**Reading the times.** Astropy has no `unknown` time scale, so `Time(..., scale="unknown")`
fails. `volightcurve` (`get_observation_times`) reads the declared `UNKNOWN` as Astropy's
`local` scale, which Astropy defines as "meant for free-running clocks or simulation times
(i.e., to represent a time without a properly defined scale). This means it cannot be
converted to any other time scale, and arithmetic is possible only with Time instances with
scale `local` and with TimeDelta instances with scale `local` or None." (Astropy 8.0.3
documentation, Time Scale section). The times can be plotted, subtracted and folded with a
period, but not converted to UTC, TDB or a barycentric time; `time_problems()` says so. A
caller that builds an Astropy `Time` itself should do the same: `UNKNOWN` to `local`.

### 3.2 Columns

| Column | Issued as | UCD | Unit |
|---|---|---|---|
| `JD` | double | `time.epoch` | `d` |
| `mag` | double | `phot.mag` | `mag` |
| `uncert` | double | `stat.error;phot.mag` | `mag` |
| `transformed` | short | `meta.code` | |
| `fainterThan` | short | `meta.code.error;phot.mag` | |
| `airmass` | double | `obs.airMass` | |
| `cmag`, `kmag` | double | none | `mag` |
| `band` | text | `instr.filter` | |
| `by`, `obsID` | text | `meta.id` | |
| `val` | text | `meta.code.qual` | |
| `obsType` | text | `meta.code` | |
| other 15 columns | text | none | |

`cmag` and `kmag` are magnitudes of the comparison and check stars, not of the target. They
get no `phot.mag` UCD, so a caller choosing the working series by UCD does not take them for
the target. Observer names and countries (`obsName`, `obsCountry`) are kept as AAVSO
publishes them. Every FIELD has a description (`votable.py`, `COLUMN_SPECS`); meanings that
were not confirmed from AAVSO documentation are marked `TO CONFIRM` there.

`fainterThan` is 1 when `mag` is an upper limit. Its UCD `meta.code.error;phot.mag` is a choice of
lc_discovery: the UCD list 1.6 defines `meta.code.error` as "Limit uncertainty error flag".

**The measure group (Proposal 3.2).** There is one: time `JD`, value `mag`, error `uncert`, and `val`
as the flag (`meta.code.qual`). `fainterThan`, `transformed` and `airmass` are ancillary members with
the UCDs of the table above. `obsType`, `cmag`, `kmag`, the ids and the text columns are not members.

### 3.3 Photometry calibration

One PhotCal GROUP, referenced by `mag` only (a PhotCal group lists values, Proposal 3.3). **No zero point**: AAVSO publishes
magnitudes only. `photDM:PhotometryFilter.name` is the AAVSO band. `filterIdentifier` comes
from a hardcoded map in `config.py` (`AAVSO_BAND_FILTER_IDENTIFIER`), reviewed and extended by
hand. The starting map holds only ids found both in the
[SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/) and in the UPJS filter
table `filters.main` (Registry record `ivo://astro.upjs/filters/q/main`), and follows the
package's use of `Generic/Bessell.*` for UBVRI:

| AAVSO band (`api.bands` description) | Filter identifier |
|---|---|
| `U` (Johnson U), `B` (Johnson B), `V` (Johnson V) | `Generic/Bessell.U`, `.B`, `.V` |
| `R` (Cousins R), `I` (Cousins I) | `Generic/Bessell.R`, `.I` |
| `SU`, `SG`, `SR`, `SI`, `SZ` (Sloan u g r i z) | `SLOAN/SDSS.u`, `.g`, `.r`, `.i`, `.z` |

Candidates for the review, not mapped yet:

| AAVSO band | Candidate | Why not yet |
|---|---|---|
| `RJ` (Johnson R), `IJ` (Johnson I) | `Generic/Johnson.R`, `Generic/Johnson.I` | In SVO, not in `filters.main`. Bessell R and I are Cousins. |
| `STU`, `STV`, `STB`, `STY` (Strömgren u v b y) | `Generic/Stromgren.u/v/b/y` | In SVO, not in `filters.main` |
| `J`, `H`, `K` (NIR 1.2, 1.6, 2.2 µm) | `2MASS/2MASS.J`, `.H`, `.Ks`; `Generic/Johnson.J` | In SVO, not in `filters.main`; SVO has no `Generic/Johnson.H/K` or `Generic/Bessell.J/H/K`; 2MASS Ks is not K |
| `GG` (GAIA G) | `GAIA/GAIA3.G` | In both, but AAVSO does not say which Gaia release's passband |
| `ZS` (PanSTARRS Z-short), `Y` (PanSTARRS Y) | `PAN-STARRS/PS1.z`, `PAN-STARRS/PS1.y` | In SVO, not in `filters.main`; "Z-short" may not be PS1 z |
| `Vis.`, colour-visual bands, `N/A`, `CV`, `CR`, `TB`, `TG`, `TR`, `HA`, `HAC`, `MA`, `MB`, `MI`, `STHBW`, `STHBN`, `Orange` | none | Visual, unfiltered, tri-colour, narrow-band or non-standard |

When the map grows, rebuild the spectral coverage with `tools/fetch_filter_coverage.py`
(entry `AAVSO_AID_SPECTRAL`).

### 3.4 PARAMs and INFOs

| Element | Value |
|---|---|
| PARAM `ra`, `dec` | VSX `RA2000`, `Declination2000` (deg) |
| PARAM `object_name`, `auid` | VSX name, AUID |
| PARAM `band`, `band_description` | AAVSO band and its `api.bands` description (the 41-band table is in `config.py`) |
| PARAM `time_window` | `whole history` or `JD <from> to JD <to>` |
| INFO `acknowledgement` | "We gratefully acknowledge the contributions of the AAVSO observer community, whose photometric data and metadata resources were used in this study and made available through the AAVSO's scientific archives." (Guidelines page 2, AID row; "[photometric, spectroscopic, solar, exoplanet]" reduced to "photometric") |
| INFO `facility_keyword` | `AAVSO (AID)` (Guidelines page 2) |
| INFO `data_usage` | Short form of the Guidelines' requests (page 1) |
| INFO `source_url` | The `api.delim` URL the rows came from |
| INFO `retrieved` | When that answer was stored (UTC) |

No `period` or `epoch` PARAM.

## 4. Coverage

| Part | Value |
|---|---|
| `spatial` | `0/0-11` (all sky) |
| `temporal` | `None`: the start of the whole database is not known to us (SS Cyg's first observation is JD 2411313.0, 1889-11-06) |
| `spectral` | `AAVSO_AID_SPECTRAL`, the union of the mapped filters (3031 to 10873 Å) from `filters.main`, 2026-12-10 |
| `waveband` | `Optical`, `Infrared` (the band list includes J, H and K; no NIR band is mapped yet) |
