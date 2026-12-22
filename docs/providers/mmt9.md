# MMT-9 (`mmt9`)

Expands [schema.md](../schema.md).

The plugin gives photometry from the sky survey of MMT-9 (Mini-MegaTORTORA): nine wide-field cameras in the
Caucasus, Russia, owned by the Kazan Federal University. No account and no extra installation are needed.

| Part | Where |
| --- | --- |
| Archive ("the first page" below) | <http://survey.favor2.info/favor2/> |
| Photometry, with a help text ("the help page" below) | <http://survey.favor2.info/favor2/search/photometry> |
| Every measurement, all columns | `http://survey.favor2.info/favor2/photometry/text` |
| Good points only, three columns | `http://survey.favor2.info/favor2/photometry/mjd` |

All numbers on this page were measured on 2026-12-16, unless another source is named.

## 1. The archive

- **Images:** one camera sees about 9 x 11 degrees, with about 16 arcsec per pixel. The survey uses "mostly"
  exposures of 20 to 60 s in white light (first page).
- **Photometry:** it is measured in a circle of 1.5 FWHM radius and stored. Only measurements with a
  signal-to-noise ratio above 5 are kept (help page).
- **Calibration:** each image is calibrated with Gaia DR3 synthetic photometry of stars brighter than V = 13 (help
  page).

**Two kinds of objects** (help page; the archive's column `Cat`):

| `Cat` | Object | Position |
| --- | --- | --- |
| 1 | a star of Gaia DR2 brighter than G = 14 | fixed: the position of 2015.5 in all years |
| 0 | detected on the image, not in that list | measured on each image, so it moves |

A bright star can be missing from the list. RR Lyr (about 8 mag here) has only `Cat = 0`, because its magnitude
in Gaia DR2 is wrong (G = 17.04).

**There is no page with a list of stars.** The archive answers with every measurement inside a circle.

## 2. Discovery

Position only. A search by name gives an empty table, so the caller goes on to its own name resolver. The radius is
30 arcsec by default and at most 180 arcsec.

The plugin downloads all measurements inside the circle and finds the stars in them:

- **Stars of the list:** measurements within 2 arcsec of each other are one star and get one row.
- **Other objects:** all of them within 15 arcsec of the searched position (the default radius of the archive) get one
  common row, "not in catalogue". They can be different objects.

| Column | Content |
| --- | --- |
| `distance_arcsec` | from the searched position; 0 for "not in catalogue" |
| `ra_deg`, `dec_deg` | position of the star, epoch 2015.5; the searched position for "not in catalogue" |
| `object_name` | made of this position, for example `MMT-9 346.34517 +47.67631` |
| `filter_name` | `Clear`, because `mag` in this table is the white-light magnitude |
| `n_points`, `mag`, `t_min`, `t_max` | of **all** measurements, also those that the light curve leaves out |
| `filter_identifier`, `object_class`, `period`, `epoch` | empty |

`lc_key` payload: `ra`, `dec`, `catalogued`.

At most the nearest 100 stars are listed.

**Time of the answer.** The first request for AA And took 65 s, later ones 3 to 14 s. If the archive answers with HTTP
502 or 504, the plugin asks once more. If it fails again, the message says to try again in a minute.

## 3. Retrieval

Two requests are sent, with a radius of 3 arcsec for a star of the list and 15 arcsec for "not in catalogue":

1. `/photometry/text` gives every measurement, but does not say which ones are good.
2. `/photometry/mjd` gives only the good ones. The plugin finds them in the first table by the time, the corrected
   magnitude and the error. If a good point is not found there, the plugin stops with an error.

**Only good measurements are issued.** The file says how many were left out (INFO `left_out_rows`) and gives the
address of the full table (INFO `full_table`).

| Star | All | Issued | Median `mag` |
| --- | --- | --- | --- |
| AA And | 16 696 | 10 367 | 10.82 |
| RR Lyr, "not in catalogue" | 861 | 248 | 7.97 |
| Groombridge 1830 | 4 052 | 39 | 6.70 |

**The cuts of the archive** (help page) remove flagged measurements, images with unusual properties, and measurements
with an unusual error or concentration of light. They never look at the magnitude, so a deep minimum is kept. A
blended star is kept too.

## 4. What we change

The values are unchanged.

| Column | Archive | Content |
| --- | --- | --- |
| `mjd` | `MJD` | Modified Julian Date |
| `mag`, `mag_err` | `Mag`, `Magerr` | white-light magnitude, and its error |
| `mag_calib` | `MagCalib` | magnitude corrected to V by the archive |
| `mag_calib_err` | `Magerr` | the same numbers as `mag_err`: the archive has one error for both |
| `channel` | `Channel` | number of the camera, 1 to 9 |
| `color_term` | `ColorTerm` | colour term of the image; used in `mag_calib`, not in `mag` |
| `flags` | `Flags` | numbers not explained by the archive |
| `distance_arcsec` | added | distance of the measured position from the position of the light curve |
| `ra_measured`, `dec_measured` | `RA`, `Dec` | renamed, because `ra` and `dec` are the position of the light curve |
| `x`, `y` | `X`, `Y` | position on the detector |
| `fwhm` | `FWHM` | seeing of the image; no unit is given |
| `concentration` | `Concentration` | concentration of the light |
| `std`, `zp_std`, `final_frac` | `Std`, `ZpStd`, `FinalFrac` | quality of the calibration of the image |
| `nstars` | `Nstars` | not explained; probably the number of calibration stars |
| `crowding`, `flux_radius`, `centroid_offset` | `Crowding`, `FluxRadius`, `CentroidOffset` | not explained |

Left out: `Date` and `Time` (the same time as `MJD`) and `Cat` (the same for the whole file).

**The measure groups (Proposal 3.2).** There are two, with time `mjd`: `mag` with `mag_err`, and `mag_calib` with
`mag_calib_err`. Both have the same ancillary members, with the UCDs of their columns: `flags`, `fwhm`, `std`, `nstars`,
`color_term`, `distance_arcsec`, `channel`, `crowding`, `concentration` and `centroid_offset`. There is no quality
flag, because the archive does not explain `flags`. `ra_measured`, `dec_measured`, `x`, `y`, `flux_radius`, `zp_std`
and `final_frac` are not members.

### Two magnitudes

The archive has two magnitudes, and the file gives both, each with its own calibration group:

| Column | What it is |
| --- | --- |
| `mag` | White light. The zero point of the image is set by V, but the colour of the star is not corrected. It equals V only for a star with B-V = 0. |
| `mag_calib` | Corrected by the archive to V: `mag + (B-V) * color_term` |

There is no flux and no instrumental magnitude in the archive.

**The B-V is fitted, not measured.** The archive finds it from the light curve itself. The file gives it in the PARAM
`b_v_used`. It can be wrong:

| Object | B-V used by the archive | Known B-V |
| --- | --- | --- |
| AA And | 0.27 | |
| RR Lyr | 1.03 | 0.435 (Hipparcos Catalogue) |
| False star in M67 (section 6) | 46.9 | |

So compare `b_v_used` with the known B-V of the star before you use `mag_calib`. If it is wrong, calculate the V magnitude
from `mag` with the known B-V.

**How large it is.** For AA And 90 % of the images have a `color_term` between 0.045 and 0.215. With these numbers a star
with B-V = 1.5 would have a correction of 0.07 to 0.32 mag. For AA And itself the correction is small: the scatter is
0.048 mag in `mag` and 0.047 mag in `mag_calib`.

### What the archive does not tell

The file names all of it as unknown:

- the time scale. The eclipses of AA And come 60 ± 66 s from those in the UTC times of [FRAM](fram.md). This
  excludes local time, but not TT. The TIMESYS has `timescale="UNKNOWN"`;
- whether the time is corrected to the Sun or the barycentre. The TIMESYS has `refposition="UNKNOWN"`;
- whether the time is the start or the middle of the exposure;
- the exposure time of each measurement;
- the response in white light, and any zero point in Jy;
- which V curve `mag_calib` refers to;
- the meaning of the numbers in `flags`;
- how to cite the light curves. The file names the publication about the photometric calibration, Karpov et al.
  (2018), [10.1002/asna.201813509](https://doi.org/10.1002/asna.201813509).

## 5. Calibration

| Column | Filter | Filter identifier | Zero point, Jy | Effective wavelength, nm |
| --- | --- | --- | --- | --- |
| `mag` | Clear | none | none | none |
| `mag_calib` | V | `Generic/Johnson.V` | 3617.5031467419 | 546.76 |

Each PHOTCAL group lists its value only; the errors are in no PHOTCAL group (Proposal 3.3).

**`mag`** has no zero point in Jy, because the archive gives neither one nor the response in white light. So it cannot be
converted to flux.

**`mag_calib`:**

- **Why Johnson:** the archive says "The resulting magnitudes are in the Johnson V system, as the Clear band is closest to
  it" (help page). It does not say which V curve is meant. This is asked in a letter to the author.
- **Where the zero point comes from:** the parameter `ZeroPoint` in the
  [answer of the SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/fps.php?PhotCalID=Generic/Johnson.V/Vega),
  at 0 mag in the Vega system, with all its digits. The web page of SVO shows it as a calculated value, not a specified one.
- **It is our choice:** the archive gives no zero point. The file says so.

## 6. Precision and traps

**Precision.** The help page gives a limit of "roughly 0.02 mag" for one measurement, also for bright stars. For AA And
(V = 10.8) the scatter around the folded light curve is 0.048 mag, 2.2 times the median error (0.022).

**Cameras.** For AA And, with its variability removed, the nine cameras lie between -0.025 and +0.017 mag from the common
curve, so two of them differ by up to 0.04 mag. Compare them with the column `channel`.

**Fast stars seem to fade.** The star leaves its fixed circle:

| Star | Motion, arcsec per year | What happens |
| --- | --- | --- |
| Groombridge 1830 | 7 | fades from 6.4 to 8 mag; the cuts leave 39 of 4 052 measurements |
| Barnard's star | 10 | no measurements after 2018 |

**Close neighbours add their light.** In M67 two stars 12 arcsec apart spoil each other: one has values from 8.8 to
14.1 mag.

**False bright points can pass the cuts.** In M67 a star of G = 12.6 (RA 132.82492, Dec +11.76505) has 37 measurements.
15 of them are "good", with a median of 6.3 mag. Do not trust a row with few measurements.

## 7. Coverage

- **Time:** from 4 June 2014 ("Archive covers nights from 2014_06_04", first page), still observing.
- **Space:** north of declination -45 degrees. This is read from the
  [picture of the archive](http://survey.favor2.info/favor2//static/survey_coverage.jpg): the edge is between -30 and
  -39 degrees, and one patch goes to about -44. The limit is wider than the true edge on purpose, so that no data are
  missed. Near it a search can find nothing.
- **Spectrum:** unknown, because the response in white light is not given.
