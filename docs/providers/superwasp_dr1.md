# SuperWASP (`superwasp_dr1`)

Expands [schema.md](../schema.md).

The plugin uses the public archive of WASP DR1 at CERIT-SC, `https://wasp.cerit-sc.cz`: plain
HTTP, no account, no extra installation. The archive is a web site without a documented API; what
is written here about its answers was found by trying, on 2026-12-15.

Survey paper: Butters et al. 2010, A&A 520, L10 (<https://arxiv.org/abs/1009.5306>), called "the
paper" below.

**Some values of the archive are wrong.** The plugin issues them unchanged. Read section 4 before
using a light curve.

## 1. Discovery

The search is **by position only**, radius at most 1 degree (the archive allows 4). A search by
name returns an empty table, so the caller uses its own name resolver and then searches at the
position it gives. There is no time filter.

```text
GET /search?ra=<deg>&dec=<deg>&radius=<arcsec>&radiusUnit=sec&limit=50&ptsmin=1
```

The answer is a web page. The plugin reads its table by the column titles.

- **At most 50 objects**, the nearest ones. This is the archive's own limit. When the list is full,
  the table metadata gets the warning `discovery_may_be_truncated`.
- **Errors come with HTTP 200**, as the search form with a message. The plugin raises an error with
  that message. A page that has neither the table nor "No objects matching" is also an error, never
  an empty result.
- Numbers must be plain decimals: the archive refuses `5e-05`.
- Every object in the radius is listed, with its distance. The pixels are 13.7 arcsec wide (the
  paper), so a close neighbour can add its light. `provider_note` says so.

### One object, one or two rows

The paper says: "In 2004 the light was unfiltered", and "From 2006 onwards a broadband filter was
installed with a passband from 400 to 700 nm". So the 2004 points are a light curve of their own.

| Observed | Rows | `t_min` | `t_max` | `n_points` |
| --- | --- | --- | --- | --- |
| only in 2004 | `WASP unfiltered (2004)` | yes | yes | yes |
| only later | `WASP 400-700 nm` | yes | yes | yes |
| both | `WASP unfiltered (2004)` | yes | empty | empty |
| | `WASP 400-700 nm` | empty | yes | empty |

The search gives only the first date, the last date and the total number of points. For an object
with two rows the other values are not known before the download, so they stay empty, and
`provider_note` gives the total. `mag` is the archive's magnitude, the same on both rows.

`lc_key` payload: `object` (archive name, for example `1SWASP J013725.03-454040.3`) and `series`
(`unfiltered` or `filtered`).

## 2. Retrieval

```text
GET /download?object=<archive name>
```

The answer is one FITS file with all the years. The archive also has `/csv`, with the time, the
camera, the magnitude and its error only; the plugin does not use it.

The plugin checks the object name, the number of rows (`NPTS`), the zero of the time (`JD_REF`) and
the unit of the fluxes. Anything unexpected is an error. Then it selects the series by the year in
`IMAGEID`:

- **2004:** unfiltered. **2006 and later:** filtered.
- **2005:** the paper does not say whether there was a filter. If a file has points from 2005, the
  download stops with an error. None were found in 12 objects (114 493 points).
- A series without points is an error that says where the points are.

The archive answers HTTP 500 for a name it does not know.

## 3. What we change

One row is one exposure of one camera. Two cameras can take the same moment, so equal times are
normal. All rows are kept.

| Column | Archive | Content |
| --- | --- | --- |
| `hjd` | `TMID` | `TMID` / 86400 + 2453005.5 (the paper) |
| `camera` | `IMAGEID` | first three digits; the label column |
| `flux`, `flux_err` | `TAMFLUX2`, `TAMFLUX2_ERR` | unchanged; corrected for the differences between cameras and years (TAMUZ) |
| `mag`, `mag_err` | none | calculated by `volightcurve` |
| `flux2`, `flux2_err` | `FLUX2`, `FLUX2_ERR` | unchanged; before the correction |
| `flag` | `FLAG` | unchanged |
| `exposure_id` | `IMAGEID` | unchanged: camera, UTC start of the exposure, one more digit |
| `ccdx`, `ccdy` | `CCDX`, `CCDY` | unchanged; in 1/16 pixel |

- `mag` and `mag_err` are empty where `flux` is zero or negative.
- `mag_err` is calculated without the sign of `flux_err`. The archive's CSV has a negative magnitude
  error there.
- The column is not called `image_id`, because `volightcurve` takes a name with "mag" in it for a
  magnitude.
- INFO elements: `data_warnings`, `citation`, `acknowledgement` (the text the archive asks for).
- Table parameters: `object_name`, `ra`, `dec`. There is no period or epoch: the archive does not
  give them.

Checked on 2026-12-15 with five light curves of three objects: `hjd`, `mag` and the size of
`mag_err` agree with the archive's CSV to its rounding.

### Time scale

`TMID` is heliocentric (the paper). Neither the paper nor the archive names the time scale.
**UTC is our own result.** `IMAGEID` holds the UTC start of the exposure. The heliocentric correction
was calculated with astropy and subtracted from `TMID`, for five objects with about 300 points each:

| | `TMID` without the correction, after the exposure start |
| --- | --- |
| Found | 14.0 s (5 to 95 percent: 13.1 to 14.9), nearly the same in each year |
| Expected in UTC, middle of a 30 s exposure | 15 s |
| Expected in TT | about 79 s |

The TIMESYS is therefore `UTC`, `HELIOCENTER`, time origin 0.

## 4. Wrong and suspicious values

Bright stars are mostly fine. The archive's values are never changed or removed; the plugin
description, the table description and the column descriptions repeat these warnings.

**1. The correction was not made (`flag` = 0).** Then `flux` should be a copy of `flux2` (the
paper), although the column is the "corrected" flux. `flag` = 32 means that the correction was made.
Such points can be offset: in `1SWASP J183431.62+353941.4`, 31 of 6640 points have `flag` 0, with a
median of 10.52 mag against 10.67 mag for the rest. The share differs much from star to star: in
`1SWASP J115914.96+201459.1` it is 9055 of 13 850 points.

**2. Negative errors.** In faint stars `flux_err` is negative in most rows where `flux2` is
negative. `flux2_err` is positive there, with nearly the same size. Example:
`1SWASP J164033.88+400852.9` (17.3 mag), 1620 of 9550 rows.

**3. Wrong sign.** In `1SWASP J183449.98+354346.6` (15.4 mag), 45 rows have a negative `flux2` and a
positive `flux`, always -1.4639 times `flux2`. `flag` is 0, so the two should be equal. These rows
look like normal points of the star, but they are not. All 45 come from camera 105 on two dates.

Conditions to find them:

| Rows | Condition |
| --- | --- |
| Not corrected | `flag == 0` |
| Negative error | `flux_err < 0` |
| Wrong sign | `flux2 < 0` and `flux > 0` |

Compare also the cameras with each other.

## 5. Calibration

The paper, Eq. 2: magnitude = 15 - 2.5 log10(flux in micro Vega).

| | `WASP 400-700 nm` | `WASP unfiltered (2004)` |
| --- | --- | --- |
| Filter identifier | `WASP/SuperWASP.SW` | none |
| Magnitude system | Vega | Vega |
| `flux` (own group) | 1 micro Vega = 15 mag | the same |
| `flux2` (own group) | 1 micro Vega = 15 mag, see below | the same |
| `mag` | 0 mag = 3544.07 Jy | 1 micro Vega = 15 mag |
| Effective wavelength | 545.2 nm | none |

- A micro Vega is a ratio to the flux of Vega, so the flux columns and their zero point have no unit.
- The zero point in Jy and the effective wavelength come from the SVO Filter Profile Service
  (`https://svo2.cab.inta-csic.es/theory/fps/fps.php?Facility=WASP`, 2026-12-15). The archive does
  not give them.
- The 2004 data have no zero point in Jy, because no filter curve describes them.
- The band is broad. It is not `V`, although the archive's search form calls the magnitude `V`.

### `flux` and `flux2`

By definition both have the same calibration. The paper, section 4.1: "In both the flux cases the
units are given as micro Vegas". In practice `flux2` has another offset for each camera and year,
because it is the flux before the correction. Measured on 2026-12-16 on the points with `flag` 32,
as the magnitude of `flux2` minus that of `flux` (camera and year only with at least 100 points):

| Object | Median | Camera and year |
| --- | --- | --- |
| `1SWASP J013725.03-454040.3` | 0.004 | 0.002 to 0.010 |
| `1SWASP J163924.57+400910.7` | 0.004 | -0.213 to 0.174 |
| `1SWASP J235946.67+295515.7` | 0.060 | -0.117 to 0.081 |
| `1SWASP J115914.96+201459.1` | -0.148 | -0.171 to 0.321 |
| `1SWASP J183431.62+353941.4` | -0.197 | -0.239 to -0.089 |

One zero point for `flux2` cannot describe this, and the archive gives none for each camera. So
`flux2` keeps the value of the paper, in its own photcal group, whose description says all this.

There are three photcal groups, one for each value: `flux`, `flux2` and `mag`. A photcal group lists
values only (Proposal 3.3), so the errors are in none.

### The measure groups

There are two (Proposal 3.2). The first is one value given as a flux and as a magnitude, because
`mag` is calculated from `flux`: `flux` with `flux_err` and `mag` with `mag_err`. The second is
`flux2` with `flux2_err`. Both have the time `hjd`, `flag` as the quality flag (`meta.code.qual`) and
`camera` as an ancillary member. `exposure_id`, `ccdx` and `ccdy` are not members.

## 6. Coverage

`list_missions()` reports the coverage of the whole survey, not of one star.

- **Time:** 2 May 2004 to the night of 9 August 2008 (the paper, section 3), one interval.
- **Space:** the two declination bands of the paper, section 3: "the data from the Northern
  hemisphere cover the sky north of +20 deg and south of +66 deg, in the Southern hemisphere it is
  south of -20 deg almost to the pole" (Table 1: to -89.07). The southern band is declared to the
  pole. The map is `SUPERWASP_DR1_MOC` in `shared/sky_zones.py`, written by
  `tools/build_sky_zones.py`; its cells of about 1 degree reach a little beyond the limits.
- **Spectrum:** the limits of `WASP/SuperWASP.SW` at SVO.

**The sky map is larger than the observed sky,** on purpose: an empty search is better than a missed
light curve. On 2026-12-16 the archive was searched at 29 positions, radius 0.5 degrees:

| Declination | Positions with objects |
| --- | --- |
| +80, +68 | 0 of 4 |
| +64, +40, +38, +22 | 7 of 7 |
| +15, +5, -5, -15 | 0 of 8 |
| -22 | 2 of 2 |
| -30, -45 (near the Galactic plane) | 0 of 2 |
| -50, -80, -88 | 2 of 6 |
