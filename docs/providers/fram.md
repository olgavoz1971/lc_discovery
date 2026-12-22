# FRAM (`fram`)

Expands [schema.md](../schema.md).

The plugin gives photometry from the FRAM telescopes: small robotic telescopes of the Institute of Physics of
the Czech Academy of Sciences. They watch the atmosphere at large observatories, and their images also give
the brightness of stars. No account and no extra installation are needed.

| Part | Where |
| --- | --- |
| Archive | <http://fram.fzu.cz/> |
| Photometry, with a help text ("the help page" below) | <http://fram.fzu.cz/archive/search/photometry/> |
| Light curves for programs | `http://fram.fzu.cz/archive/photometry/votable` |

All numbers on this page were measured on 2026-12-16.

## 1. The archive

**Telescopes** (from the first page of the archive):

| `site` | Place | `ccd` | Pixel, arcsec | Field |
| --- | --- | --- | --- | --- |
| `auger` | Pierre Auger Observatory, Argentina | `NF…` | 0.92 | 60 x 60 arcmin |
| `auger` | | `WF…` | 6 | 7 x 7 degrees |
| `auger2` | Pierre Auger Observatory, Argentina | `WF…` | 6 | 7 x 7 degrees |
| `cta-n` | La Palma, Spain | `C…` | 1.52 | 26 x 26 arcmin |
| `cta-n` | | `WF…` | 14.1 | 15 x 15 degrees |
| `cta-s0`, `cta-s1` | Paranal, Chile | `WF…` | 14.1 | 15 x 15 degrees |

The archive does not say which camera name belongs to which telescope. This is taken from the program
[lcserver](https://github.com/karpov-sv/lcserver) (`lcserver/processing/fram.py`).

**How the photometry is made.** It is not made on demand. The help page speaks of the calibration "the
pipeline stores for every measurement". A request only selects stored measurements and applies the
quality cuts.

- Stars are detected on each image. They are not measured at a fixed position, so the measured position moves
  from image to image.
- Each image has one zero point from its calibration stars: "some fifty" for a narrow field and "several
  hundred" for a wide field (help page).
- The reference is Gaia DR3 synthetic photometry for B, V, R, I and a catalogue R for N (from lcserver).

**There is no list of stars.** The archive answers with every measurement inside a circle.

## 2. Two radii: 10 and 40 arcsec

Every band is given twice. The column `radius` of the search table says `10 asec` or `40 asec`.

| Radius | Use it for |
| --- | --- |
| 10 asec | a crowded field: less risk to take a neighbour |
| 40 asec | an isolated star: many more points |

**Why 40.** On the wide-field cameras the measured position of a star is often tens of arcseconds away. Points in
the band V, after the selection of section 4, counted in an answer with 40 arcsec:

| Star | 3 | 5 | 10 | 20 | 40 arcsec |
| --- | --- | --- | --- | --- | --- |
| AA And | 213 | 271 | 397 | 646 | 909 |
| WASP-18 | 199 | 315 | 573 | 1552 | 2924 |
| RR Lyr | 32 | 189 | 693 | 864 | 1177 |

The median V magnitudes at 10 and 40 arcsec agree within 0.004 mag for these stars. For AA And the points
30 to 40 arcsec away are as precise as the points within 10 arcsec.

**What a small radius cannot do.** It does not remove the light of a neighbour that falls on the same pixels. In a
crowded field 10 arcsec is safer, but not always clean.

## 3. Discovery

Position only. A search by name gives an empty table, so the caller goes on to its own name resolver.

- **The radius of the search is checked (at most 60 arcsec), but not used:** the two radii are fixed.
- One request is sent for each radius, the larger one first. If it finds nothing, the second is not sent.
- A band without a single good point has no row.

| Column | Content |
| --- | --- |
| `distance_arcsec` | always 0 |
| `ra_deg`, `dec_deg` | the position of the search |
| `object_name` | made of this position, for example `FRAM 346.34517 +47.67631` |
| `filter_name` | band of the archive |
| `radius` | `10 asec` or `40 asec` |
| `n_points`, `t_min`, `t_max` | of the points that are issued |
| `mag` | their median |
| `object_class`, `period`, `epoch` | empty |

`lc_key` payload: `ra`, `dec`, `radius`, `band`.

**Time of the answer.** The proxy of the archive gives up after 60 s with HTTP 502, but the archive goes on working
and keeps its answer for ten minutes. The plugin repeats such a request once. If it fails again, the message says
to try again in a minute. New positions with 40 arcsec took up to about two minutes; AA And took 5 s.

## 4. Retrieval

The request of the search is sent again, with the same radius:
`http://fram.fzu.cz/archive/photometry/votable?ra=<deg>&dec=<deg>&sr=<deg>`.

**The band is never a part of the request.** The quality cuts depend on everything that is asked for: for
WASP-18 the same 1163 V measurements had slightly different marks in a request for V only and in a request for
all bands.

### Which measurements are issued

1. **Quality:** only those that pass the quality cuts of the archive (its column `good`). The archive does not
   describe the cuts.
2. **The star:** only those within 2.5 pixels of their camera from the position, and only the nearest one on each
   image. This is the rule of lcserver.

The file says how many measurements were left out for each reason (INFO `left_out_rows`) and gives the address of
the full table (INFO `full_table`).

Check with AA And against the archive's own table of good points (`/archive/photometry/mjd`):

| Band | 10 arcsec: issued / archive | 40 arcsec: issued / archive |
| --- | --- | --- |
| B | 350 / 350 | 1199 / 1240 |
| V | 388 / 388 | 909 / 943 |
| R | 427 / 427 | 928 / 947 |

Every issued point is in the table of the archive, with the same time and magnitude. The difference at 40 arcsec
comes from rule 2. It is cautious: AA And has no neighbour brighter than G = 16 within 60 arcsec (Gaia DR3), so
these points can be the star itself.

**The web page of the archive shows fewer points,** because its default radius is 3 arcsec: 186 for AA And in V.

## 5. What we change

The values are unchanged.

| Column | Archive | Content |
| --- | --- | --- |
| `mjd` | `mjd` | Modified Julian Date of the exposure, UTC |
| `mag`, `magerr` | same | magnitude without a colour correction, and its error |
| `distance_arcsec` | added | distance of the measured position from the searched one |
| `site`, `ccd` | same | site and camera |
| `flags` | same | not explained by the archive |
| `ra_measured`, `dec_measured` | `ra`, `dec` | position on the image; renamed, because `ra` and `dec` are the searched position |
| `fwhm` | same | in pixels |
| `std` | same | scatter of the zero point of the image |
| `nstars` | same | number of calibration stars |
| `color_term` | same | colour term of the image; not applied in `mag` |
| `image_id`, `night` | same | image and observing night |

Left out: `time` (it is `mjd` written as a date; no difference in 25 235 rows) and `good` (always 1).

**The measure group (Proposal 3.2).** There is one: time `mjd`, value `mag`, error `magerr`. `flags`, `fwhm`,
`std`, `nstars`, `color_term`, `distance_arcsec` and `ccd` are ancillary members, with the UCDs of their columns.
There is no quality flag, because the archive does not explain `flags`. `ra_measured`, `dec_measured`, `site`,
`image_id` and `night` are not members.

### What the archive does not tell

The file names all of it as unknown:

- whether the time is the start or the middle of the exposure;
- whether the time is corrected to the Sun or the barycentre. The TIMESYS has `refposition="UNKNOWN"`;
- the exposure time;
- the zero point and the magnitude system;
- the aperture of the photometry;
- the meaning of `flags`;
- the reference frame of the measured positions;
- how to cite the light curves. The file names two publications about the telescopes from the archive's list.

## 6. Calibration

| Band | Filter identifier | Zero point, Jy | Effective wavelength, nm |
| --- | --- | --- | --- |
| B | `Generic/Johnson.B` | 4323.9083402529 | 436.95 |
| V | `Generic/Johnson.V` | 3617.5031467419 | 546.76 |
| R | `Generic/Cousins.R` | 3072.8287108195 | 635.74 |
| I | `Generic/Cousins.I` | 2452.0236969678 | 782.87 |
| z, N, others | none | none | none |

The numbers are from the SVO Filter Profile Service, at 0 mag in the Vega system. **They are our choice:** the
archive gives neither a zero point nor a magnitude system. The file says so.

- **N** is the channel without a filter, so it is not a standard band.
- **z** is only on the La Palma telescope; its system is not known.
- A band that is not in this table is issued too, without a calibration.
- The PHOTCAL group lists `mag` only; `magerr` is in no PHOTCAL group (Proposal 3.3).

## 7. Precision

Scatter around the folded light curve of AA And (V = 10.9, period 0.935095 d), points within 40 arcsec:

| Band | Scatter, mag | Median of `magerr` |
| --- | --- | --- |
| B | 0.058 | 0.054 |
| V | 0.046 | 0.035 |
| R | 0.050 | 0.038 |

So the data are useful for large amplitudes, not for precise work.

- **Cameras:** the help page says they "sit tenths of a magnitude apart". For AA And the main cameras agreed within
  about 0.02 mag. Compare them with the columns `site` and `ccd`. The camera `auger/WF4` was the worst for
  WASP-18 (scatter 0.09 mag in V).
- **Colour:** a star whose colour differs from the calibration stars "picks up an offset that follows the color
  response of the frame" (help page). The effect is largest in B. The archive can correct it, the plugin
  does not ask for it.

## 8. Coverage

- **Time:** from 1 January 2014 ("First Night: 20140101" on the first page of the archive), still observing.
- **Space:** unknown; the archive gives no map.
- **Spectrum:** unknown, because the response of the channel without a filter and of z is not known.
