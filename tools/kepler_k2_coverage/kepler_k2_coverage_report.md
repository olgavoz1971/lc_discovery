# Kepler and K2: united spatial coverage (MOC) and time coverage

Compiled 2026-11-29. Status tags: **[verified]** = taken from a source or computed in this work; **[derived]** = my inference from verified facts; **[unverified]** = not checked.

## 1. Summary

- A united Kepler + K2 spatial MOC was built from CCD-channel corner coordinates, without downloading any images. It covers **about 1997 deg²** at HEALPix order 12 (cells of about 0.9′). [verified]
- **Time gap: yes.** Kepler's prime mission ended on 2013 May 8. The first K2 observations (an engineering test) began 272 days later, on 2014 Feb 4. The first full campaign (C0) began 304 days after the end, and C1, from which NASA dates the start of K2 data collection, 387 days after. [verified from the dates in section 4; the "start of data collection" wording is NASA's]
- **The gap does not break any star's light curve.** The Kepler field (ecliptic latitude about +65°) and the K2 fields (on the ecliptic) do not overlap: the intersection of the two MOCs is 0.000 deg². [verified]

## 2. Spatial coverage

### 2.1 Inputs

| Part | Source | Notes |
|---|---|---|
| K2 campaigns 0–19 | `k2-footprint.json` from [KeplerGO/K2FootprintFiles](https://github.com/KeplerGO/K2FootprintFiles) (linked from the [K2 campaign fields page](https://keplergo.github.io/KeplerScienceWebsite/k2-fields.html)) | Corner RA/Dec of every CCD channel per campaign. Dead modules already excluded: 76 channels for C0–C10, 72 for C11–C19. Campaign 20 is also in the JSON but was **not** used, since K2 ended after C19. |
| K2 engineering test field (Feb 2014) | K2fov (v8.0.1), parameters of its "c1002" field | Computed, with modules 3 and 7 treated as dead (76 channels). Not in the published JSON. |
| Kepler prime field | K2fov, "c1000" boresight RA 290.66666667°, Dec +44.5° | All 84 science channels, four roll seasons (see 2.3). |

The "K2 first light" field listed in K2fov's parameters ("c1001") was not included, because I could not establish that public data exist for it. [unverified]

### 2.2 Method

1. For each channel, take the four corners, order them by angle around the centroid, and build a polygon MOC with `mocpy` (`MOC.from_polygon`, max depth 12).
2. Union the channels of each campaign, then all campaigns, the engineering field and the four Kepler roll seasons.
3. Save as FITS MOC (also ASCII).

The build script is `tools/kepler_k2_coverage/build_kepler_k2_moc.py`; it needs `mocpy`, `astropy`, `numpy` and `K2fov`. The full-resolution FITS MOC lives in this folder; `tools/build_kepler_k2_coverage.py` writes the order-8 string that the plugin declares.

### 2.3 The Kepler roll angle (important)

K2fov lists the Kepler prime-field roll as about 20° + 90°×season and marks it "preliminary". With that value, several well-known Kepler stars fell outside the footprint. I therefore fitted the roll from the header of a Kepler target pixel file in the lightkurve test data (KIC 7024511, quarter 11, channel 62, column 258, row 427, with RA_OBJ/DEC_OBJ). The best fit is a roll of 302.84° for that season, i.e. **32.84° for season 0**, with a **5″** residual. [verified]

A scan over roll offsets, using nine well-known Kepler hosts (Kepler-10, -16, -22, -37, -62, -186, -444, -452 and KIC 8462852), put all nine on silicon only at offsets of 32–34°. With 20° only four of the nine fall on silicon. [verified]

The final Kepler MOC uses rolls 32.84°, 122.84°, 212.84° and 302.84°. The fit rests on one header, so it is good but not exhaustive. For exact edges, the headers of one Kepler full-frame image per roll carry the exact per-channel WCS. [unverified]

### 2.4 Results

| Component | Channels | Area (deg²) |
|---|---|---|
| Kepler, one roll | 84 | 116.5 |
| Kepler, union of 4 rolls | 84 | 117.7 |
| K2 C0–C10, each | 76 | about 105 |
| K2 C11–C19, each | 72 | about 100 |
| K2 engineering field | 76 | 105.4 |
| K2 C0–C19, sum of campaigns | | about 2109 |
| K2 C0–C19, unique area | | about 1830 (13% is re-observed sky) |
| **Union, all** | | **1997.2** |

The per-roll Kepler area agrees with the 115–116 deg² quoted in the literature. [verified]

### 2.5 Validation

- 21 of 21 test positions came out as expected, including Kepler hosts and K2 cluster fields inside the footprint and M31, Polaris, the LMC and Sirius outside. [verified]
- M4 (Campaign 2) and the Hyades centre (C4, C13) are *not* in the footprint, and are also absent from the repository's own published MOCs. They were wrongly expected by me and were removed from the test list. [verified]
- A K2 test target (EPIC 201907706, C1) lies inside its own C1 channel polygon from the JSON. [verified]
- Against the repository's published Campaign 13 MOC: published 97.8 deg²; mine 98.5 deg² at order 13 and 99.8 at order 12. About 1.8% of the published area is not in mine. A plausible cause is the thin seams between the two outputs of each CCD, which fall outside the channel polygons. The area estimate fits, but I did not verify it. [unverified]

### 2.6 Limits

- The MOC says where the instrument pointed, not where a star has data. Only pre-selected targets received pixels (about 150,000 in Kepler, about 10,000 per K2 campaign). Use the KIC/EPIC ID for target availability.
- The Kepler layer includes the sky of modules that failed during the mission, since other roll seasons covered that sky; it is the footprint over all seasons.
- Boundary resolution is about 1′; edges between corners are great-circle arcs.
- A numpy compatibility line in the installed K2fov (`projection.py`, `pixToSky`) had to be patched to run the roll fit. The MOC build itself does not use that function.

## 3. Files

- `kepler_k2_union.moc.fits`: the united MOC (order 12)
- `build_kepler_k2_moc.py`: script (run `python3 -I build_kepler_k2_moc.py K2_FOOTPRINT_JSON OUTDIR [ORDER]`)
- Regenerated files (`kepler_k2_union.moc.ascii`, `kepler.moc.fits`, `kepler_channel_corners.json`) are not kept.

## 4. Time coverage

### 4.1 Kepler prime mission

Launch: 2009 March 6 (NASA's key-dates list; the key-facts table gives 03:49:57 UTC on March 7). The prime mission operated **from 2009 May 2 until 2013 May 8**, when a second reaction wheel failed. [verified] That is a span of 1467 days.

Quarter dates as written on the [Kepler/K2 data-products page](https://keplergo.github.io/KeplerScienceWebsite/data-products.html):

| Q | Start | Stop | Q | Start | Stop |
|---|---|---|---|---|---|
| 0 | 2009 May 02 | 2009 May 11 | 9 | 2011 Mar 19 | 2011 Jun 27 |
| 1 | 2009 May 13 | 2009 Jun 15 | 10 | 2011 Jun 28 | 2011 Sep 27 |
| 2 | 2009 Jun 20 | 2009 Sep 16 | 11 | 2011 Sep 29 | 2012 Jan 04 |
| 3 | 2009 Sep 18 | 2009 Dec 16 | 12 | 2012 Jan 05 | 2012 Mar 28 |
| 4 | 2009 Dec 19 | 2010 Mar 19 | 13 | 2012 Mar 29 | 2012 Jun 27 |
| 5 | 2010 Mar 20 | 2010 Jun 23 | 14 | 2012 Jun 28 | 2012 Oct 03 |
| 6 | 2010 Jun 24 | 2010 Sep 22 | 15 | 2012 Oct 05 | 2013 Jan 11 |
| 7 | 2010 Sep 23 | 2010 Dec 22 | 16 | 2013 Jan 12 | 2013 Apr 08 |
| 8 | 2010 Dec 22 | 2011 Mar 24 | 17 | 2013 Apr 09 | 2013 May 08 |

- Q8 stops after Q9 starts (2011 Mar 24 vs Mar 19) in that table; this is probably a typo in the source, not checked.
- K2fov's parameter file gives the end of the original field as 2013-05-14, six days after the page above. I used the page.
- A previous reaction wheel failed in July 2012; the prime mission continued on three wheels until May 2013 (NASA mission page). [verified]
- Short gaps inside quarters (downlinks, safe modes) are not tabulated here. [unverified]

### 4.2 The gap between Kepler and K2

| From | To | Days |
|---|---|---|
| Kepler end (2013 May 8) | K2 engineering test start (2014 Feb 4) | **272** |
| Kepler end | K2 C0 start (2014 Mar 8) | **304** |
| Kepler end | K2 C1 start (2014 May 30) | **387** |

NASA's mission page says K2 was approved in May 2014 "with data collection beginning May 30", i.e. at C1. The engineering test (9 days) and C0 therefore precede that formal start. [verified; my reading of the order of events]

### 4.3 K2

Dates from the [K2 campaign fields page](https://keplergo.github.io/KeplerScienceWebsite/k2-fields.html). "E" is the engineering test.

| Field | Start | Stop | Days | Gap before (days) |
|---|---|---|---|---|
| E | 2014-02-04 | 2014-02-13 | 9 | |
| 0 | 2014-03-08 | 2014-05-27 | 80 | 23 |
| 1 | 2014-05-30 | 2014-08-21 | 83 | 3 |
| 2 | 2014-08-23 | 2014-11-13 | 82 | 2 |
| 3 | 2014-11-14 | 2015-02-03 | 81 | 1 |
| 4 | 2015-02-07 | 2015-04-23 | 75 | 4 |
| 5 | 2015-04-27 | 2015-07-10 | 74 | 4 |
| 6 | 2015-07-14 | 2015-09-30 | 78 | 4 |
| 7 | 2015-10-04 | 2015-12-26 | 83 | 4 |
| 8 | 2016-01-03 | 2016-03-23 | 80 | 8 |
| 9 | 2016-04-21 | 2016-07-01 | 71 | 29 |
| 10 | 2016-07-06 | 2016-09-20 | 76 | 5 |
| 11 | 2016-09-24 | 2016-12-08 | 75 | 4 |
| 12 | 2016-12-15 | 2017-03-04 | 79 | 7 |
| 13 | 2017-03-08 | 2017-05-27 | 80 | 4 |
| 14 | 2017-05-31 | 2017-08-19 | 80 | 4 |
| 15 | 2017-08-23 | 2017-11-20 | 89 | 4 |
| 16 | 2017-12-07 | 2018-02-25 | 80 | 17 |
| 17 | 2018-03-01 | 2018-05-08 | 68 | 4 |
| 18 | 2018-05-12 | 2018-07-02 | 51 | 4 |
| 19 | 2018-08-29 | 2018-09-26 | 28 | 58 |

- K2 observed from 2014-03-08 (C0) to 2018-09-26 (C19 stop), a span of 1663 days, or 1695 days from the engineering test.
- NASA announced on 2018 Oct 30 that Kepler was out of fuel and would be retired. [verified] I did not retrieve a separate statement of the last day of K2 data.
- The page notes that C9, C16, C17 and C19 are forward-facing campaigns. C9's 29-day lead-in gap and the long gap before C19 are the largest in the table; I did not look up the reasons. [unverified]

### 4.4 Repeated K2 fields

Pairs of campaigns overlapping by more than 5 deg² (computed from the footprints): C5–C18 (101.6), C6–C17 (61.5), C12–C19 (58.1), C5–C16 (34.9), C16–C18 (31.2), C9–C11 (7.0), C2–C15 (5.0). [verified] In those fields, stars have two or three separate K2 baselines, for example C5 (2015 Apr 27) and C18 (2018 May 12), about three years apart. Single campaigns are 28–89 days long, so periods longer than about 40 days are poorly sampled by K2 alone. [derived]

### 4.5 What the time coverage means for the plugin

- Kepler targets have up to 1467 days of coverage and K2 targets 28–89 days, sometimes repeated. No target is in both, so no light curve spans the 272–387-day gap. [derived]
- The dates here are *observation* windows. What exists in MAST per star can be shorter (targets are chosen per quarter or campaign, and some data are flagged or missing). That was not checked.

## 5. Open points

- Verify the Kepler roll with the header of one full-frame image per roll (or one more target pixel file at a different position).
- Check the K2 end date and the Q8/Q9 date overlap against another source.
- Decide whether to add the K2 "first light" field (c1001) and Campaign 20 (never observed); both are excluded now.
- Optional: build the K2 part from the published per-campaign MOCs in the repository (order 14), which carry the seams between channels that mine misses.

## 6. Sources

- [K2 campaign fields](https://keplergo.github.io/KeplerScienceWebsite/k2-fields.html): campaign dates, boresights, footprint file links
- [KeplerGO/K2FootprintFiles](https://github.com/KeplerGO/K2FootprintFiles): channel-corner JSON/CSV and per-campaign MOCs
- [Kepler and K2 data products](https://keplergo.github.io/KeplerScienceWebsite/data-products.html): quarter dates; prime mission 2009 May 2 – 2013 May 8
- [NASA Kepler mission, in depth](https://science.nasa.gov/mission/kepler/in-depth/): launch, wheel failures, K2 data collection from May 30, retirement announcement on 2018 Oct 30
- [K2fov](https://github.com/KeplerGO/K2fov) (PyPI 8.0.1): focal-plane geometry and `k2-campaign-parameters.json`
- [lightkurve](https://github.com/lightkurve/lightkurve) `tests/data`: Kepler and K2 target pixel file headers used to fit the roll and check the K2 channel
- [mocpy](https://github.com/cds-astro/mocpy) 0.21.0: MOC construction
