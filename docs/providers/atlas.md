# ATLAS forced photometry (`atlas`)

A service for [forced photometry on request](../forced_photometry.md), not a mission: it has no list of stars.
Expands [schema.md](../schema.md).

ATLAS (Asteroid Terrestrial-impact Last Alert System) measures its images at the position you send. The images go
back to 2015.

| Part | Where |
| --- | --- |
| Server | <https://fallingstar-data.com/forcedphot/> |
| Meaning of the columns ("the result page" below) | <https://fallingstar-data.com/forcedphot/resultdesc/> |
| Advice on bad points ("the FAQ" below) | <https://fallingstar-data.com/forcedphot/faq/> |
| Program of the server ("the server code" below) | <https://github.com/lukeshingles/atlasserver> |

All numbers on this page were measured on 2026-12-17, unless another source is named.

**Coverage** (`coverage` in `list_services()`):

| Part | Value | Source |
| --- | --- | --- |
| Sky | whole sky (`0/0-11`) | "we are robotically surveying the whole sky" (server home page, read 2026-12-25) |
| Time | MJD 57174 (2015-06-01) onward, ongoing | "ATLAS achieved first light in June 2015" (Tonry et al. 2018, PASP 130, 064505, §1), rounded outward to the first of the month. The first calibrated exposures are from Sep 2015 (same paper, Fig. 7). The server pages give no start of the archive, only "the full history of ATLAS survey" (home page) |
| Spectrum | 4157.33 to 8249.18 Å | SVO `Misc/Atlas.cyan` WavelengthMin and `Misc/Atlas.orange` WavelengthMax (read 2026-12-25); H-alpha has no profile |
| Waveband | Optical | |

## 1. Account

You need your own account: register at the server (one account per person), copy the token from
<https://fallingstar-data.com/forcedphot/apitoken/> and set it:

```bash
export ATLAS_TOKEN=...
```

Or give it with each call: `credentials={"token": "..."}` ([Login](../forced_photometry.md#login)).

The results are public and you may share them; please cite ATLAS (INFO `citation` in the file). The account protects
the server, not the data: "The queue gives each user a fair share of the run time" (the FAQ). So use your own token, and
do not share it.

## 2. Request

```python
ticket = fp.submit("atlas", position, image_type="reduced")
```

| What you give | What is sent |
| --- | --- |
| position | unchanged |
| proper motion and its epoch | unchanged. ATLAS moves the position for every image. The epoch can have only one decimal (2016.0, 2017.5); another one is refused, because the server would round it. |
| no proper motion | nothing. ATLAS then measures one fixed position, and the file warns about it. |
| `time_start_mjd`, `time_end_mjd` | the limits. Without a start the plugin asks from MJD 50000, so for the whole history; the server alone would take only the last 30 days. |
| `image_type` | `reduced` or `difference`. You must choose. |

- **`reduced`** gives the total flux on the original images: the usual choice for a variable star.
- **`difference`** gives the flux on the image minus the flux in the reference of the same field: for transients and
  crowded fields. It is not photometry against comparison stars. ATLAS cuts the reference from its all-sky reference
  images, the "wallpaper", matches it to each image and subtracts it with a modified HOTPANTS (Tonry et al. 2018, PASP
  130, 064505, arXiv:1802.00879, §VI; Smith et al. 2020, arXiv:2003.09052, §III). A variable star "may be either
  brighter or fainter than the template image used for subtraction" (the FAQ), so the flux can be negative, and the
  flux of the star in the reference is not added back. These sources do not say whether the wallpaper is one image or
  a combination of many.
- The wallpaper is rebuilt "about once per year" (Smith et al. 2020, §III). The FAQ names the changes near MJD 58417
  (2018-10-26) and 58882 (2020-02-03); its banner says that the c and o wallpaper was replaced at 2026-12-17 19:45 UTC.
  Difference fluxes can jump at these dates; reduced fluxes do not depend on the wallpaper.
- Both kinds are calibrated against reference stars of a catalogue, not against neighbouring stars: Pan-STARRS1 north
  of Dec −30° and APASS south of it at the time of Tonry et al. 2018 (§VIII).

**Waiting time:**

| Request | In the queue | Measuring | Points |
| --- | --- | --- | --- |
| AA And, one year, reduced | 7 s | 20 min | 638 |
| AA And, one year, difference | 7 min | 14 min | 637 |
| BT Com, whole history, reduced | 2 min | 59 min | 5358 |

The queue position does not tell the waiting time: a short request (BT Com, 30 days) was at position 4980 and was
finished 20 s later.

If the server does not answer to `submit`, the plugin does not send the task again, because it may have been
accepted. Look at your queue first.

**Known error of the server:** the last image inside the requested time can be missing
([issue 162](https://github.com/lukeshingles/atlasserver/issues/162), open on 2026-12-17).

## 3. Result

One VOTable per filter, with every point:

| Filter | Name in the file | Filter identifier | Effective wavelength, Å |
| --- | --- | --- | --- |
| `c` | ATLAS cyan | `Misc/Atlas.cyan` | 5182.4187728719 |
| `o` | ATLAS orange | `Misc/Atlas.orange` | 6629.8207075155 |
| `H` | ATLAS H-alpha | none | none |

H-alpha is rare: 4 of the 5358 points of BT Com. SVO does not have this filter.

A filter without points gives no file; the `notes` of the result say so. If ATLAS has no images at all for the position
("No data returned"), the result is empty and has a note.

| Column | ATLAS | Content |
| --- | --- | --- |
| `mjd` | `MJD` | start of the 30 s exposure, not corrected to the barycentre |
| `mag`, `mag_err` | `m`, `dm` | AB magnitude; **empty where the flux is zero or negative** |
| `flux`, `flux_err` | `uJy`, `duJy` | flux in µJy |
| `chi_n` | `chi/N` | reduced chi² of the PSF fit |
| `err_code` | `err` | error code of the photometry program |
| `quality_flag` | added | see section 4 |
| `mag5sig`, `sky` | `mag5sig`, `Sky` | depth of the image, sky brightness |
| `ra`, `dec` | `RA`, `Dec` | position measured on this image |
| `x`, `y`, `maj`, `min`, `phi`, `apfit` | same | detector position, PSF, aperture correction |
| `obs` | `Obs` | name of the image |

**Why some magnitudes are empty:** for a negative flux ATLAS writes the magnitude of the absolute value with a minus
sign, for example -12.870 for -25834 µJy.

**Time scale:** `UNKNOWN`. The pages of ATLAS do not name it.

**Calibration:** AB, 3631 Jy, for both the magnitude and the flux. The result page gives
m = -2.5 log10(µJy) + 23.9 and names ATLAS Refcat2 as the source of the zero points. The identifiers and wavelengths are
from the SVO Filter Profile Service, with all its digits. The PHOTCAL group lists `mag` and `flux` only; the errors are
in none (Proposal 3.3).

**The measure group (Proposal 3.2).** There is one: `flux` with `flux_err` and `mag` with `mag_err` are one value. The
time `mjd` has the role `time.start`, because it is the start of the exposure; its column UCD stays `time.epoch`, which
the volightcurve writer and reader need for the column that the TIMESYS refers to. `quality_flag` is the flag
(`meta.code.qual`). `err_code`, `chi_n`, `mag5sig`, `sky`, `maj`, `min`, `phi` and `apfit` are ancillary members with the
UCDs of their columns. `mag5sig` has the UCD `instr.sensitivity;phot.mag` (a choice of lc_discovery: it is a detection
threshold, not a value). `ra`, `dec`, `x`, `y` and `obs` are not members.

## 4. `quality_flag`

This flag is **our decision, not an ATLAS product**. It is 0 when all checks passed. Otherwise it is the sum of the failed
checks:

| Value | A point fails when it does not have | Source |
| --- | --- | --- |
| 1 | `flux_err < 10000` | FAQ |
| 2 | `err_code == 0` | FAQ |
| 4 | `x` and `y` between 100 and 10460 | FAQ |
| 8 | `maj` and `min` between 1.6 and 5 | FAQ |
| 16 | `apfit` between -1 and -0.1 | FAQ |
| 32 | `mag5sig > 17` and `sky > 17` | FAQ |
| 64 | `chi_n < 100` | [lcserver](https://github.com/karpov-sv/lcserver) |

The FAQ recipe does not find saturated stars, so we added the last check. No point is removed.

**What it does** for BT Com, cyan and orange together (the star varies between about 14.3 and 15.4 mag):

| Kept | Points with a magnitude | Outside 14.0 to 15.6 mag |
| --- | --- | --- |
| everything | 5308 | 77 |
| `quality_flag == 0` | 4778 | 2 |

**Limits:**

- It also rejects good points, for example near the detector edge.
- All 4 H-alpha points of BT Com have the value 32, although their magnitudes look right.
- It does not flag zero or negative flux, which can be a real measurement of a faint star.

## 5. Bright stars

ATLAS saturates at about magnitude 11. For AA And (V = 10.9) the fit fails for 623 of 638 points, while the
errors still say 0.001 mag. The file warns when more than half of the fits fail. On difference images of the same star
fewer fits fail, so there the flag does not prove that the light curve is good.
