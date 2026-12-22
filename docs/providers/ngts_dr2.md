# NGTS DR2 (`ngts_dr2`)

Expands [schema.md](../schema.md).

The plugin uses data release 2 of the Next Generation Transit Survey at ESO: the TAP service
`https://archive.eso.org/tap_cat`, no account, no extra installation.

| Table | Content |
| --- | --- |
| `safcat.NGTS_SOURCE_CAT_V2` | the star list, 628 268 stars |
| `safcat.NGTS_LC_V2` | the light curves |

Sources:

- **release description:** <https://eso.org/rm/api/v1/public/releaseDescriptions/154> (ESO, 20 July
  2020)
- **survey paper:** Wheatley et al. 2018, MNRAS 475, 4476 (<https://arxiv.org/abs/1710.11100>)

**Some light curves do not fit their star.** Read section 4 before using one.

## 1. Discovery

The search is **by position only**, radius at most 1 degree. A search by name returns an empty table,
so the caller uses its own name resolver and then searches at the position it gives. There is no time
filter.

```sql
SELECT source_id, ra_ngts, dec_ngts, ngts_mag, flux_mean, npts_total,
       flag_cnt_0, flag_cnt_2, flag_cnt_3, flag_cnt_4
FROM safcat.NGTS_SOURCE_CAT_V2
WHERE CONTAINS(POINT('', ra_ngts, dec_ngts), CIRCLE('', <ra>, <dec>, <radius>)) = 1
```

- **The nearest 100 stars are listed.** When there are 100 or more, the table metadata gets the
  warning `discovery_may_be_truncated`.
- `n_points` is `npts_total`, the number of rows of the light curve, also the empty ones.
- `mag` is `ngts_mag`, the catalogue magnitude. It is not a mean of the light curve.
- There are no dates in the star list, so `t_min` and `t_max` are empty.
- A star in one of the 28 fields of section 4 has a warning in its note.

`lc_key` payload: `source_id`, for example `NGTSJ053325.2-075634`.

## 2. Retrieval

```sql
SELECT hjd, sysflux, flux_err, flag FROM safcat.NGTS_LC_V2 WHERE source_id = '<source_id>'
```

The plugin also reads the row of the star from the star list.

- **The row limit must be asked for** (`MAXREC`). Without it the service stops at 20 000 rows.
- The number of rows must be equal to `npts_total`; otherwise the download is an error.
- **A light curve is long:** 63 167 to 247 841 rows. In four trials a download took 12 to 19 s.

## 3. What we change

One row is the photometry of one 10 s exposure, every 13 s. All rows are kept, sorted by time.

| Column | Archive | Content |
| --- | --- | --- |
| `hjd` | `HJD` | unchanged |
| `flux` | `SYSFLUX` | unchanged, adu/s; common trends are removed with the SYSREM algorithm |
| `flux_err` | `FLUX_ERR` | unchanged, adu/s |
| `flag` | `FLAG` | unchanged; the label column |

- The release description, section 3.4: "Erroneous flux measurements produced by the pipeline were
  either set to 'not a number' (NaN) or to zero." NaN is an empty cell in the VOTable. **Zeros stay
  zeros.**
- Values of `flag`, from Table 3 of the release description. They can be added together:

| Value | Meaning |
| --- | --- |
| 1 | saturation |
| 2 | cosmic ray; its counts in the star list are "placeholder columns with no information" |
| 4 | a laser, aircraft or similar crosses the aperture |
| 8 | outlier of more than 7 sigma |
| 16 | spike of a bright star in the aperture |

- INFO elements: `assignment_check` (section 4), `data_warnings`, `citation`, `acknowledgement` (the
  texts the release description asks for).
- Table parameters: `object_name`, `ra`, `dec` and `ngts_mag`, the catalogue magnitude of the star. The
  magnitude is not calculated from the light curve and is not a zero point. There is no period or epoch.

### Time

The release description, section 3.4: "The time at which the measurement was taken, converted into HJD
(UTC)". The TIMESYS is `UTC`, `HELIOCENTER`, time origin 0.

**That it is the middle of the exposure is our own result.** The header of an original file gives the
time of its first and last exposure (`MJD-OBS`, `MJD-END`). The heliocentric correction was calculated
with astropy for one star in each of six fields and subtracted from `HJD`:

| Field | First exposure | Last exposure |
| --- | --- | --- |
| `NG0531-0826` | 4.80 s | 4.90 s |
| `NG2346-3633` | 4.88 s | 4.64 s |
| `NG1318-4500` | 4.34 s | 4.87 s |
| `NG1444+0537` | 4.97 s | 4.69 s |
| `NG2004-1028` | 4.48 s | 4.81 s |
| `NG0618-6441` | 4.73 s | 4.69 s |

Half of the exposure is 5 s. The HJD is calculated for each star and given in whole seconds.

## 4. Light curves that do not fit their star

Found on 2026-12-16. **In the one original file that was checked, the light curves have the names of
other stars.** ESO's TAP service repeats what is in the file.

**Example.** Two stars of the field `NG0532-3633`:

| | `NGTSJ053457.9-364956` | `NGTSJ053233.1-364844` |
| --- | --- | --- |
| Star list: `ngts_mag` | 12.41 | 15.25 |
| Star list: `flux_mean` | 1573.5 | 119.6 |
| Star list: points with flag bits 0, 2, 3, 4 | 0, 17, 1040, 11 | 0, 50, 121, 32 |
| Gaia DR3 at the position of the star: G | 12.68 | 15.64 |
| **Light curve:** mean flux | **120.1** | 153.4 |
| **Light curve:** points with flag bits 0, 2, 3, 4 | **0, 50, 121, 32** | not checked |

- Gaia agrees with the star list, so the star list is right here.
- The light curve of the first star has the numbers of the second one. No other star in the whole list
  has these four flag counts.
- In the same field, the 42 stars with `ngts_mag` 12.36 to 12.46 have a `flux_mean` of 1483 to 1659.

To repeat it:

```sql
SELECT count(*), avg(sysflux) FROM safcat.NGTS_LC_V2
WHERE source_id = 'NGTSJ053457.9-364956' AND flag = 0 AND sysflux > 0
```

**The original file.** `FLUX_NG0532-3633H.fits`
(<https://dataportal.eso.org/dataPortal/file/ADP.2020-07-02T12:34:05.528>, 2.4 GB) has the light curves
of 293 stars, 208 706 points each:

- The light curve of `NGTSJ053457.9-364956` is the same as in the TAP service: all fluxes, errors and
  flags are equal, the times to 5e-10 d.
- **No light curve has the four flag counts of the star it is named after.** 290 of the 293 have the
  counts of exactly one other star of the field; the median ratio of the mean flux to `flux_mean` of
  that star is 1.003. Three fit no star.
- **The names are shifted, not mixed.** ESO's catalogue file of the field,
  `SOURCE_CATALOGUE_NG0532-3633.fits`
  (<https://dataportal.eso.org/dataPortal/file/ADP.2020-07-02T12:34:04.106>), has one row for each
  star, and the light curve file has its names in the same order. A light curve belongs to a star 14
  to 46 rows before the star it is named after, and this number only grows along the file. Example:
  the light curve named `NGTSJ053457.9-364956` (row 4424) belongs to `NGTSJ053233.1-364844` (row 4378).

A likely reason, not proven: some stars were removed from the list of names but not from the list of
light curves. Table 2 of the release description gives 7386 stars for this field; the
catalogue file has 7316 rows.

The original files of the other fields were not checked.

**All fields.** A field is a square of sky of 2.8 degrees, observed by one telescope; its name gives the
centre. Three tests were made for the 72 fields:

1. **Number of stars:** the column "Sources" in Table 2 of the release description against the number of
   stars in `safcat.NGTS_SOURCE_CAT_V2`. That table has no field column, so the stars were selected by
   position and by `npts_total`, which is the same for all stars of a field.
2. **Centre:** five random stars of 11 to 15 mag within 0.35 degrees of the centre; the median flux of
   6000 points of the light curve against `flux_mean`. A difference of more than 15 percent counts.
3. **South:** the flag counts of the southernmost star against the star list. The catalogue file of
   `NG0532-3633` goes from north to south, so a shift should show there. This was done for the fields
   where test 2 found nothing; in `NG0504-3633` and `NG1429-3056` with five southern stars.

| Fields | Stars missing from the star list | Centre and south |
| --- | --- | --- |
| 28 | 1 to 149 | in every field, some light curves do not fit their star |
| 44 | 0 | all tested light curves fit |

The 28 fields, with the number of missing stars:

`NG0445-3056` (5), `NG0450-3633` (4), `NG0456-3345` (46), `NG0458-3056` (32), `NG0502-3922` (7),
`NG0504-3633` (24), `NG0509-3345` (30), `NG0511-3056` (28), `NG0518-3633` (33), `NG0524-3056` (36),
`NG0531-0826` (1), `NG0532-3633` (70), `NG0537-3056` (89), `NG0603-3345` (77), `NG0612-2518` (4),
`NG0618-6441` (11), `NG1416-3056` (50), `NG1421-3345` (55), `NG1428-2518` (82), `NG1429-3056` (38),
`NG1431-2807` (37), `NG1442-3056` (149), `NG1444-2807` (63), `NG1455-3056` (129),
`NG2004-1028` (6), `NG2058-0248` (14), `NG2145-3345` (25), `NG2158-3345` (8)

- In 24 of them at least two of the stars near the centre differ. In `NG0445-3056`, `NG0504-3633`,
  `NG0531-0826` and `NG1429-3056` the stars near the centre fit, and those in the south do not. **A field
  can be right in one part and wrong in another.**
- The other 44 fields are probably right. This is a sample, not a proof: about six stars in a field were
  tested, one of them had no usable flux, and in 11 fields other stars have the same flag counts as the
  southernmost one.

**The times belong to the star that fits.** The HJD is calculated for the position of each star. For the
290 light curves of the checked file with a match, four exposures were compared with the correction
calculated from the positions of the stars. With the stars that fit, 0.28 to 0.29 s remain, which is the
rounding to whole seconds. With the stars in the names, 0.61 to 5.5 s remain. This also confirms the
matches without flux and flags.

**What the plugin does.**

- **Search:** the note of a star in one of the 28 fields begins with a warning. The field is recognised
  by `npts_total`, which is different in all 72 fields (`AFFECTED_FIELDS` in `config.py`).
- **Download:** the plugin counts the flagged points and takes the median flux of the good points. It
  compares both with the star list and writes the result into the INFO `assignment_check`:

| Flag counts | Flux within 10 percent | `assignment_check` |
| --- | --- | --- |
| equal | yes, or not comparable | `OK: ...` |
| equal | no | `WARNING: this can be a wrong light curve ...` |
| different | any | `WARNING: WRONG LIGHT CURVE ...` |

- The flux is compared only when the light curve has at least 1000 good points.
- A warning also stands at the start of the table description, and the log gets it.
- **Star that fits:** for a wrong light curve the plugin looks in the same field for stars with the same
  four flag counts. If the flux fits exactly one of them, the warning names it (`SUGGESTION: ...`).
  Otherwise it gives the numbers and names none: stars with few flagged points can be equal by chance.

It only suggests. The light curve is issued in all cases, and `object_name`, `ra`, `dec` and `ngts_mag`
are those of the requested star.

### Not implemented: the real light curve of a star

The plugin tells whose light curve a file really is. It does not answer the opposite question: under
which name is the light curve of my star? This is how it could be done:

1. Take the catalogue file of the field (`SOURCE_CATALOGUE_<field>.fits`, about 3 MB). Its row order is
   fixed; the TAP service has no column for it.
2. Find the row of the star. Its light curve should have a name from a **later** row: in the checked file
   14 to 46 rows later.
3. Read the flag counts of the light curve in a later row, not more rows away than stars are missing in the
   field:
   `SELECT flag, count(*) FROM safcat.NGTS_LC_V2 WHERE source_id = '<name>' GROUP BY flag`.
   The star that fits it gives the shift at that place.
4. The shift only grows along the file, so each answer narrows the rows where the light curve can be.
   Continue until the flag counts and the flux are those of the star.

Open points:

- The steady shift was measured in one file of one field only.
- The light curves of some stars at the end of the list may not be published at all: there seem to be
  more light curves than names.
- Stars with few flagged points need the flux, and sometimes the times, as a further check.
- If ESO corrects the data, this is not needed. So the decision waits for the answer from ESO.

## 5. Calibration

**There is no zero point, on purpose.** The release description, section 5: "The NGTS pipeline performs
only relative photometry as an absolute photometric calibration is not necessary for the primary
science goal of the survey." So `flux` cannot be converted to a magnitude, and none is issued.

| | |
| --- | --- |
| Filter identifier | `Paranal/NGTS.NGTS` (520 to 890 nm) |
| Effective wavelength | 671.5 nm (SVO Filter Profile Service, 2026-12-16) |
| Zero point | none |

The photcal group in the file has the filter and a description that says this. It lists `flux` only;
`flux_err` is in no photcal group (Proposal 3.3).

**The measure group (Proposal 3.2):** time `hjd`, value `flux`, error `flux_err`, and `flag` as the quality
flag (`meta.code.qual`). There are no ancillary members.

The aperture has a radius of 3 pixels, 15 arcsec (the survey paper, section 5.4), so close neighbours
add their light.

## 6. Coverage

`list_missions()` reports the coverage of the whole survey, not of one star.

- **Time:** 21 September 2015 to 1 April 2018 (release description, section 1). Each field was observed in
  a part of it only (Table 2 there).
- **Space:** the 72 fields of Table 2, each a circle of 2.1 degrees around its centre. The fields are
  squares of 2.8 degrees, so the circles contain the corners. The map is `NGTS_DR2_MOC` in
  `shared/sky_zones.py`, written by `tools/build_sky_zones.py`. It is a little larger than the observed
  sky, on purpose.
- **Spectrum:** the limits of `Paranal/NGTS.NGTS` at SVO, 5125.7 to 8972.6 angstrom.
