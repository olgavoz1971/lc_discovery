# ASAS-3 (`asas3`)

Expands [schema.md](../schema.md).

The plugin uses the ASAS-3 Photometric V-band Catalogue of the Warsaw University Observatory,
`https://www.astrouw.edu.pl/asas/`: plain HTTPS, no account, no extra installation. The archive is
a set of web forms without a documented API; what is written here about its answers was found by
trying, on 2026-12-16.

Sources:

- **help page:** <https://www.astrouw.edu.pl/asas/explanations.html>
- **catalogue page:** <https://www.astrouw.edu.pl/asas/?page=catalogues>
- **papers:** Pojmanski 1997, AcA 47, 467 (<https://arxiv.org/abs/astro-ph/9712146>); Pojmanski
  2002, AcA 52, 397 (<https://arxiv.org/abs/astro-ph/0210283>)

**A light curve can contain other stars, and its errors are not the errors of the star.** Read
section 4 before using one.

## 1. Discovery

The search is **by position only**, radius at most 1 degree (our limit; the archive has none). A
search by name returns an empty table, so the caller uses its own name resolver and then searches at
the position it gives. There is no time filter.

```text
POST https://www.astrouw.edu.pl/cgi-asas/asas_cat_input
source=asas3  coo=<RA in hours>,<Dec in degrees>  equinox=2000  nmin=0  box=<arcsec>  submit=Search
```

The answer is a web page with one line for each entry: designation, mean magnitude, its scatter and
the number of observations.

- **One row for one designation.** A star has one entry for each observed field, all with the same
  designation. The plugin joins them: `n_points` is their sum, `mag` is from the entry with the most
  observations. Example: `013725-4540.7` (WASP-18) has five entries, with 1, 108, 524, 66 and 5
  observations.
- **Close entries are separate rows,** although their light curves overlap (section 4).
- **The position is read from the designation** `hhmmss+ddmm.m`, because the archive gives no
  coordinates here. It is rounded and can be 8.1 arcsec off; `provider_note` says so.
- **The archive searches a square,** and `box` is half its side. In three searches 21 to 22 percent
  of the stars were outside the circle; a square gives 21.5 percent. The plugin removes the corners.
  It keeps stars up to 8.1 arcsec outside the radius, because of the rounded positions.
- **The nearest 100 stars are listed.** When there are 100 or more, the table metadata gets the
  warning `discovery_may_be_truncated`. One degree near the Galactic centre gave 42 358 entries.
- `n_points` is approximate. It is near the number of measurements, not of rows. Many stars have
  only 1.
- There are no dates, so `t_min` and `t_max` are empty.
- **Errors come with HTTP 200.** "Not found" is an empty result; "unknown ID" (a position the archive
  does not understand), a page that was cut off and every other page are errors.

`lc_key` payload: `designation`, for example `013725-4540.7`.

## 2. Retrieval

```text
GET https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?<designation>,asas3
```

The answer is a text file. The archive's own form sends a POST request. Its answer has the same bytes
but ends without the closing chunk, which the Python package `requests` refuses, so the plugin uses
GET.

The file contains every entry within 25 arcsec (help page). Each entry is one star in one field, with
its own header:

```text
#ndata= 528
#dataset= 2 ; 1 F0130-48_092
#desig= 013725-4540.7
#     HJD      MAG_3  MAG_0  MAG_1  MAG_2  MAG_4    MER_3 MER_0 MER_1 MER_2 MER_4 GRADE FRAME
   1868.58857  9.248  9.176  9.245  9.250  9.258    0.036 0.080 0.038 0.031 0.035  B 60
```

**The order of the columns differs from entry to entry,** also inside one file. The first aperture is
the one the archive chose for the star; the others follow in rising order, and the errors have the
same order. So the plugin reads the titles of every entry.

The plugin checks the number of rows (`#ndata`), the column titles, the grades, and that the star is
in the file. Anything unexpected is an error. The last check is important: for a name it cannot read,
the archive sends the data of RA 0, Dec 0 without an error.

Checked with 160 random stars between declination -88 and +27: all were read.

## 3. What we change

One row is one star on one exposure of 180 s. **All rows are kept,** also those of other stars and
those without a measurement.

| Column | Archive | Content |
| --- | --- | --- |
| `hjd` | `HJD` | plus 2450000 |
| `is_requested` | none | 1 for the star that was asked for, 0 for the others; the default label column |
| `mag`, `mag_err` | first `MAG`, `MER` column | the aperture the archive chose |
| `aperture` | title of that column | its number, 0 to 4 |
| `designation` | `#desig` | name of the star of this row |
| `field` | `#dataset` | observed field, for example `F0130-48_092` |
| `grade` | `GRADE` | unchanged |
| `mag_0`, `mag_0_err` to `mag_4`, `mag_4_err` | `MAG_0`, `MER_0` to `MAG_4`, `MER_4` | all five apertures |
| `frame` | `FRAME` | unchanged |
| `flag` | `FLAG` | unchanged; only where the archive gives it |

- **29.999 and 99.999 become empty cells.** 29.999 is "not measured" in the header of every file.
  99.999 is not explained and looks the same. This is the only change of values; the file says so.
- The apertures are 2, 3, 4, 5 and 6 pixels wide, from `mag_0` to `mag_4`. (The help page says this
  twice; one older answer on the same page says 1 to 5.)
- `flag` was found in 6 of 440 stars, all at RA 0h 0m 0s to 6s. It was 0 in all 3230 rows. The
  archive does not explain it.
- INFO elements: `data_warnings`, `rows_by_star` (rows and magnitudes of each designation),
  `citation`.
- Table parameters: `object_name`, `ra`, `dec`. The position is the archive's own, not the rounded
  one. There is no period or epoch.

### Time

The archive gives an HJD. It names neither the time scale nor the moment of the exposure.
**UTC and the start of the exposure are our own result.** Twelve variable stars with periods of 0.06
to 0.31 days were compared with SuperWASP (UTC, middle of the exposure, see
[superwasp_dr1.md](superwasp_dr1.md), section 3) in 2006 to 2008. The table shows by how many seconds
the ASAS light curve is early:

| Star | Early by | Star | Early by |
| --- | --- | --- | --- |
| `105054-2521.2` | 99 ± 7 | `155519-3439.0` | 127 ± 19 |
| `194734-3547.8` | 77 ± 11 | `092255-3950.4` | 109 ± 23 |
| `195510-2548.4` | 77 ± 10 | `143751-3850.8` | 20 ± 32 |
| `093958-3039.5` | 79 ± 12 | `155354-3520.9` | 112 ± 29 |
| `140859-4636.7` | 78 ± 12 | `020119-3704.9` | 68 ± 31 |
| `130245-2358.2` | 91 ± 21 | `120036-3915.6` | 90 ± 19 |

The weighted mean is 88.6 ± 3.8 s (the scatter is a little larger than these errors, chi-square per
star 1.56). Half of the exposure is 90 s. If the HJD were in TT, the numbers would be about 25 s for
the start of the exposure and about -65 s for the middle. Times without the heliocentric correction
fit clearly worse (mean scatter of the fit 0.041 mag instead of 0.031 mag).

- The TIMESYS is therefore `UTC`, `HELIOCENTER`, time origin 0.
- The plugin does not shift the times. **Add 90 s to get the middle of the exposure.**
- **One HJD is valid for the whole frame,** not for each star. Stars 4 to 6 degrees apart have the same HJD
  on 525 to 598 common frames, although their own corrections differ by up to 54 s.

## 4. What to check in a light curve

The plugin description, the table description and the column descriptions repeat these warnings.

**1. Other stars.** The help page: "there could be just another star within 25", in which case you'll
get mixed data of two stars".

| Star | Rows | Rows of the star | Its values in `mag` | Values of others |
| --- | --- | --- | --- | --- |
| `013725-4540.7` (WASP-18) | 717 | 711 | 700 | 3 |
| `174501-2900.3` (Galactic centre) | 1848 | 1517 | 177 | 14 |
| `174500-2900.4` (Galactic centre) | 1848 | 145 | 3 | 188 |

Use `is_requested` to remove the other rows. This is left to the user, because a row with 0 is not
always another star: the same page says that "one star has 2 entries in the catalog separated by more
than 15"" sometimes.

**2. The errors belong to the frame, not to the star.** The help page: "ERR_x are not individual
photometric errors, but average for the frame". Four stars in the field `F0130-48_092` have identical
errors on all their 597 common frames. Against the real scatter (aperture chosen by the archive):

| Star | mag | Median error | Real scatter |
| --- | --- | --- | --- |
| `013725-4540.7` | 9.3 | 0.033 | 0.012 |
| `011356-4626.5` | 9.5 | 0.033 | 0.015 |
| `011605-4629.4` | 11.9 | 0.037 | 0.037 |
| `011432-4611.6` | 13.7 | 0.043 | 0.135 |

They can tell a good frame from a bad one in one light curve. They do not say how precise the star's
magnitude is.

**3. Offsets between fields.** The help page: datasets "can be offseted by as much as 0.1-0.2 mag".
Use the label `field` to compare them. The plugin corrects nothing.

**4. Empty magnitudes.** `022837+0000.2` has 403 rows and one measurement.

**5. Grades** (header of every file): A "best data"; B "mean data"; C "A and B with 29.999 (not
measured) indication"; D "worst data, probably useless".

**6. Blends and saturation.** The catalogue has a resolution of 15 arcsec. The help page: "Blending
reveals itself as brightening with increased aperture", so compare `mag_0` with `mag_4`. Stars
brighter than about 8 mag are saturated (catalogue page).

**7. Colour.** The magnitudes have no colour correction, see section 5.

## 5. Calibration

| | |
| --- | --- |
| Filter identifier | `Generic/Johnson.V` |
| Magnitude system | Vega |
| Zero point | 0 mag = 3617.5031467419 Jy |
| Effective wavelength | 546.76 nm |

**Why Johnson.** The quotations are from the help page:

- "ASAS v magnitudes are converted to Johnson's V using V=v+const calibration only (no color correction)".
- The constant is the "median" of "V_Tycho = v + constant" for Tycho stars. Their V was calculated from the Tycho
  magnitudes, "using V=VT-0.09 BT calibration".
- The camera had a "standard" V filter (Pojmanski 2002, [astro-ph/0210283](https://arxiv.org/abs/astro-ph/0210283)). No
  filter curve is named.

**How good it is.** "ASAS never pretended to be on any standard system". Its V is accurate on average to about 0.05 mag.

**Colour.** There is no colour correction, so a star whose colour differs from that of the calibration stars can have an
offset. The archive gives neither its size nor a colour term, so the file gives only a warning.

**The zero point in Jy is our choice.** The archive gives none. The value is the parameter `ZeroPoint` in the
[answer of the SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/fps.php?PhotCalID=Generic/Johnson.V/Vega),
with all its digits. The web page of SVO shows it as a calculated value, not a specified one.

**The photcal groups:**

- Their descriptions say all this.
- A photcal group lists values only (Proposal 3.3): each magnitude (`mag` and `mag_0` to `mag_4`)
  has its own group, although the zero points are equal. The errors are in no photcal group.

**The measure groups (Proposal 3.2).** There is one per magnitude: time `hjd` (`time.epoch`), the
magnitude (`phot.mag`), its `_err` (`stat.error;phot.mag`) and `grade` as the flag (`meta.code.qual`).
`grade` is the quality of the frame, so it is the flag of all six. `aperture` (`instr.setup`) is an
ancillary member of the group of `mag` only. `is_requested`, `flag`, `designation`, `field` and `frame`
are not members.

## 6. Coverage

`list_missions()` reports the coverage of the whole survey, not of one star.

- **Time:** 20 November 2000, the first date seen in the files, to December 2010. The main page of the
  archive says that the data until December 2009 are available; the catalogue page says that the last
  observation was in December 2010. The later date is declared. The last date seen is 3 December 2009.
- **Space:** south of declination +28 degrees. The archive lists 512 fields with centres from -88 to
  +24 degrees (<https://www.astrouw.edu.pl/asas/fields.html>). The map is `ASAS3_MOC` in
  `shared/sky_zones.py`, written by `tools/build_sky_zones.py`; its cells of about 1 degree reach a
  little beyond the limit.
- **Spectrum:** the limits of `Generic/Johnson.V` at SVO, 4698 to 7204 angstrom.
