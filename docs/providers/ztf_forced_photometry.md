# ZTF forced photometry (`ztf`)

A service for [forced photometry on request](../forced_photometry.md), not a mission: it has no list of stars. It is
not the ZTF light curves of the catalogue: those are [ztf.md](ztf.md). Section 1 says how the plugin works; the other
sections record what we learned from the documents and from one real result.

ZFPS (ZTF Forced-Photometry Service) measures the ZTF difference images at the position you send, in g, r and i.

| Source | Where |
| --- | --- |
| The service guide ("the guide" below): Masci, Laher et al., draft 2023-05-30 | <https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_zfps_userguide.pdf> |
| ZTF data processing ("the paper" below): Masci et al. 2019, PASP 131, 018003 | <https://arxiv.org/abs/1902.01872> |
| The result file itself: its header defines every column | `batchfp_req0005315431_lc.txt` (section 2) |

All numbers from the result file are from request 5315431 (section 2), read on 2026-12-25.

## 1. The plugin

```python
ticket = fp.submit("ztf", position)        # no options
fp.status(ticket).state                     # hours later; ZTF also sends an e-mail
for curve in fp.result(ticket).light_curves:
    open(f"{curve.filter_name}.vot", "wb").write(curve.votable)
```

**Account.** The service needs its own account. Ask for it by e-mail to ztf@ipac.caltech.edu (guide, section 3); the
password comes by e-mail, and the IRSA login does not work. The e-mail address is case-sensitive. Set
`ZTF_FP_EMAIL` and `ZTF_FP_PASSWORD`, or give `credentials={"email": ..., "password": ...}`
([Login](../forced_photometry.md#login)).

**Coverage** (`coverage` in `list_services()`):

| Part | Value | Source |
| --- | --- | --- |
| Sky | declination -30° to 90°, as ZTF DR24 | To confirm: the guide gives no declination limit |
| Time | MJD 58194 (2018-03-17) onward, ongoing | Survey start JD 2458194.5 (guide, section 3.1) |
| Spectrum | 3798 to 8400 Å, as ZTF DR24 | Stand-ins SDSS g, r, i of the UPJS filter table |
| Waveband | Optical | |

**What is sent** (guide, Appendix A): one position and one time range, with ZTF's shared account `ztffps` (printed in
the guide, section 3.1) and the user's e-mail and password.

- ZTF applies no proper motion. A position with a proper motion is moved linearly to the middle of the requested time;
  this is the exception to "the position is sent exactly as given". RA and Dec are sent with 7 decimals, as in the
  guide's script.
- Without a start the survey start is sent, JD 2458194.5 (guide, section 3.1); without an end, the next 0 h UTC after
  the request.
- One request per position, not split in time: ZTF did not apply our split (section 2).
- Do not send the same position again within 90 days (guide, section 3.1). The plugin keeps nothing and cannot check
  it.

**Status.** The answer to a request has no job number, and it repeats the e-mail and the password, so it is never
shown. The plugin reads the list of recent jobs (guide, Appendix B) and takes the job at the sent position (within 0.1
arcsec) with the sent start (and end, when the caller gave one). The list is remade at the top of each hour and keeps
30 days (guide, section 3.2): a request younger than 2 hours that is not in the list yet is `waiting`; one older than
30 days is `unknown`. When several jobs match, the newest is used and the message says so. ZTF cannot delete a job.

The status query carries the e-mail and the password in its address. The plugin never puts that address, the
exception of `requests` (its text repeats the address) or an answer of the server into a message. urllib3 logs every
request line at DEBUG level, query included: do not switch on DEBUG logging for urllib3 with a ZTF login.

**Result.** The file is downloaded with the shared account only, from the path that the list gives (checked against
`/ztf/ops/forcedphot/lc/.../..._lc.txt`). One VOTable per filter (`ZTF_g`, `ZTF_r`, `ZTF_i`), with all rows and all 41
columns of ZTF, unchanged except that -99999 (no measurement) becomes an empty cell. Added:

| Column | Meaning |
| --- | --- |
| `hjd` | Heliocentric JD (UTC) of the middle of the exposure: `jd` + `exptime`/2 + light travel time (Astropy, Palomar, the sent position), as `hjd` of ZTF DR24. The main time, `TIMESYS` HELIOCENTER |
| `mag`, `mag_err` | Total magnitude of guide section 6.5 with the PSF-fit difference flux (section 5); empty where SNR_tot ≤ 3, without a measurement, or without a reference source within 1 arcsec |
| `mag_limit` | Upper limit of guide 6.5, item 3: `zpdiff` − 2.5 log10(SNU · Fluxunc_tot), SNU = 5. Only where SNR_tot ≤ 3 in a measurement with a reference source, so a usable row has either `mag` or `mag_limit`. UCD `instr.sensitivity;phot.mag`, as `diffmaglim` |
| `diff_flux`, `diff_flux_err` | `forcediffimflux` and its error in Jy: × 3631 Jy × 10^(−0.4 `zpdiff`), one zero point for all rows (guide 6.6, eq. 9 and 10) |
| `diff_flux_ap`, `diff_flux_ap_err` | The same for `forcediffimfluxap` (aperture). That `zpdiff` applies to the aperture flux is not stated in the guide: not confirmed |
| `quality_flag` | Ours: 1 `infobitssci` ≥ 33554432, 2 `scisigpix` > 25, 4 `sciinpseeing` > 4 (guide 6.1); 8 `procstatus` 56; 16 other non-zero `procstatus` (guide Table 1); 32 no `mag` |

`jd` (start of the exposure, UTC) keeps its value and references its own `TIMESYS` (TOPOCENTER): ZTF does not say so,
but it matches DR24 once corrected (section 8). `mag` has the PHOTCAL group of the ZTF DR24 light curves
(`Palomar/ZTF.g`, `.r`, `.i`, AB, 3631 Jy), with the zero-colour caveat. `forcediffimflux` has none: its zero point
changes from row to row (section 4). `diff_flux` and `diff_flux_ap` are these fluxes on one zero point, so each has
a PHOTCAL group with the same AB zero point; their magnitude is the difference magnitude of guide 6.4 (for a
transient), which does not exist where the flux is negative.

The measure group: `hjd` (`time.epoch;meta.main`), `jd` (`time.start`), `mag`, `mag_err`; flags `quality_flag`,
`infobitssci`, `diffimgstatus`, `procstatus` (role `meta.code.qual`); ancillary `ccdid`, `zpdiff`, `clrcoeff`,
`diffmaglim`, `sciinpseeing`, `scisigpix`, `scibckgnd`, `forcediffimchisq`, and `mag_limit` (the limit is not a
value: `stat.max` may not come first in a UCD, and `phot.mag` first would make it a second value). Two more measure
groups hold `diff_flux` and `diff_flux_ap` with their errors, the same times and flags, and (aperture) `aperturecorr`:
values that cannot be computed from `mag` by a calibration are different measurements (proposal 3.2). ZTF gives no
UCDs; ours are in
`src/lc_discovery/forced_photometry/ztf/votable.py`. Zero points get `phot.calib;phot.mag`, so that no reader takes
them for magnitudes.

The table description warns when the epochs come from several combinations of field, CCD quadrant and reference image
(section 7), and the result notes say when the file names another requested time than the one sent.

## 2. The first request: BT Com, 2026-12-25

ZTF's mail asked us to split long time ranges. We sent two requests for BT Com, each with the Gaia DR4 position (source_id 1448549399286282880) moved to
the middle of its range (ZTF does not apply a proper motion):

| Request id | Julian date range sent | RA, Dec sent (degrees) |
| --- | --- | --- |
| 5315431 | 2458194.5 – 2459797.0 | 203.7309662, 26.4500894 |
| 5315430 | 2459797.0 – 2461399.5 | 203.7309581, 26.4500849 |

Both jobs ended on 2026-12-25 at 07:22 UT with exit code 56. The guide defines 56 only per epoch (Table 1:
"Measurement impacted by bad or blank pixels"), not for a whole job.

**ZTF did not apply the split.** The list of jobs shows our two ranges, but both file headers say
"Requested JD start = 2458194.5 days" and "Requested JD end = 2461399.5 days". Both files hold the same 1643
epochs, JD 2458202.87348 (2018-03-25) to 2461076.98363 (2026-02-05). They differ only in the position. Not yet
reported to ZTF.

The same position must not be sent again within 90 days: not before 2027-03-25.

## 3. The result file

Text, space-separated, 41 columns, one header line per column. One row is one epoch: one science image (`pid`) of one
CCD quadrant in one filter (section 4).

| Filter | Epochs | `procstatus` |
| --- | --- | --- |
| `ZTF_g` | 691 | 0: 634, 56: 57 |
| `ZTF_r` | 783 | 0: 704, 56: 78, 55: 1 |
| `ZTF_i` | 169 | 0: 164, 56: 5 |

Code 55 is "Too many bad pixels" (guide, Table 1). That row (`sindex` 1524, r) has `forcediffimflux` = -99999.000000:
a marker for no value, not a measurement.

`jd` is "Julian Date at start of exposure [days]" (file header); `exptime` is 30 s.

## 4. Images and zero points

**Science image.** One 30 s exposure of one CCD quadrant in one filter: "a single overscan-corrected CCD-quadrant image
in a given filter". The pipeline "applies the calibration image corrections (biases and flats)", "corrects for detector
non-linearity", and calibrates astrometry and photometry (paper, section 3.5).

**DN.** "Digital Number" (guide, glossary), the raw unit of the pixels; the gain is "∼ 6.2 e-/DN" (guide, section 3).

**Every science image is calibrated against PS1 on its own.** The stars of the quadrant are matched to calibrators from
"Pan-STARRS1 DR1 … MeanObject", and "mdiff = mPS1 − mZTF … used to derive a single calibration zero-point (ZPf) and
color term (cf) for the CCD quadrant", from a fit of mdiff = ZPf + cf · PS1clr, with PS1clr = g−r, g−r, r−i for g, r, i
(paper, section 3.5.2). In the file: `zpmaginpsci` (zero point), `clrcoeff` (colour term), `ncalmatches` (number of
calibrators: 269 in row 0). The zero point changes from image to image with the atmosphere and the optics: `zpdiff`
runs from 21.689 to 28.675 in g, 23.064 to 28.583 in r, 23.195 to 27.021 in i.

The paper does not say what happens when an image's calibration fails. The pipeline "assigns an overall quality flag
with a bit-string recording the details of processing" (paper, section 3.5); in the file this is `infobitssci`
(section 6).

**Reference image.** "a co-add … of 15 (minimum) to 40 (maximum) high quality historical CCD-quadrant images" of one
field, CCD quadrant and filter (paper, section 3.7). The input images are rescaled "using their photometric zeropoints
to a fixed target zero-point, one for each filter", which becomes the co-add's zero point `MAGZP`; "reference images
are not recalibrated against PS1" (paper, section 3.7). The target zero points are three numbers, one per filter,
derived "by medianing the zeropoints of a few hundred thousand images" and "fixed for the entire survey" (paper,
footnote 34). The paper does not give their values.

A reference image can contain epochs of the light curve: the g reference of field 627 (`rfid` 627120138) was made from
images of JD 2458166.92 – 2458280.73 (`refjdstart`, `refjdend`), and our g epochs start at JD 2458202.87.

**Difference image.** The reference is resampled onto the science image, the "photometric throughputs" of both are
matched, and science − reference is computed with ZOGY after PSF matching (paper, section 3.6). `zpdiff` is the
"Photometric zeropoint for difference image [mag]" (file header).

In our file `zpdiff` equals `zpmaginpsci` in 687 of 691 g rows, 757 of 783 r rows and all 169 i rows. In the other rows
it is 26.325 (g) or 26.275 (r). These 30 rows are all in field 627 (CCD 10, quadrant 3), JD 2458214.83 – 2458286.78
(2018-04-06 to 2018-06-17), with normal calibrations (`infobitssci` 0, `procstatus` 0, about 270 calibrators, 160 in
row 36). Other rows of the same months have `zpdiff` = `zpmaginpsci`. The two values are probably the target zero
points of the reference images, but neither the guide nor the paper says so. **Open question for ZTF.**

**One PHOTCAL group cannot calibrate `forcediffimflux`**, because every row has its own zero point. Decided
2026-12-26: `forcediffimflux` stays as ZTF gives it (DN), and `diff_flux` gives it in Jy on one zero point, the
rescaling of guide 6.6 (eq. 9 and 10) with the AB zero point of `mag`; the same for the aperture flux.

## 5. Flux and magnitude

`forcediffimflux` is the "Forced difference image PSF-fit flux [DN]" (file header): the PSF fit at our position on the
difference image. It is the star's flux in this exposure minus its flux in the reference image, on the scale `zpdiff`.
It is negative when the star is fainter than in the reference image.

**The source in the reference image.** The `nearestref…` columns describe "the nearest reference-image source": the
nearest object in the catalogue of the reference image, here BT Com itself, not a comparison star. The guide asks for
`dnearestrefsrc` < 1″ and a PSF-like source (guide, section 6.5). In our file `dnearestrefsrc` is 0.067″ – 0.192″ and
`nearestrefsharp` is -0.091 to 0.034 ("~0 => PSF like", file header).

**Total magnitude** (guide, section 6.5):

```text
nearestrefflux    = 10**( 0.4 * (zpdiff - nearestrefmag) )
nearestreffluxunc = nearestrefmagunc * nearestrefflux / 1.0857
Flux_tot          = forcediffimflux + nearestrefflux
Fluxunc_tot       = sqrt( forcediffimfluxunc**2 - nearestreffluxunc**2 )   # add the variances if <= 0
SNR_tot           = Flux_tot / Fluxunc_tot
if SNR_tot > SNT:  mag = zpdiff - 2.5 * log10(Flux_tot);  sigma_mag = 1.0857 / SNR_tot
else:              mag = zpdiff - 2.5 * log10(SNU * Fluxunc_tot)            # upper limit
```

with SNT = 3 and SNU = 5 as recommended (guide, section 6.4). Since mag = nearestrefmag − 2.5 log10(1 + forcediffimflux /
nearestrefflux), `zpdiff` only brings this epoch's DN to the scale of the reference image; the level comes from
`nearestrefmag`.

Row 0 (g), file values: `zpdiff` 26.2621, `nearestrefmag` 14.8770000457764, `forcediffimflux` -11609.6708093161 DN.
Then nearestrefflux = 35812.94 DN, Flux_tot = 24203.27 DN, mag = 15.3024.

**Colour.** The magnitude "assumes the source of interest has zero color in the Pan-STARRS1 photometric system"; with a
known colour add "+clrcoeff ∗ (gPS1 − rPS1)" for g and r, "+clrcoeff ∗ (rPS1 − iPS1)" for i (guide, section 6.5).
Medians of `clrcoeff` in our file: g -0.048 (range -0.149 to 1.096), r 0.122, i 0.184. For g−r = 0.5 the r magnitudes
would change by about +0.06 mag.

## 6. Quality

The guide advises removing epochs with `infobitssci` ≥ 33554432 (2^25, "bad photometric calibration"), `scisigpix` >
25 DN, or `sciinpseeing` > 4″ (guide, section 6.1). The file header gives `sciinpseeing` in pixels; the pixel is about
1″ (paper, section 3.7).

| Filter | `infobitssci` ≥ 2^25 | `scisigpix` > 25 | `sciinpseeing` > 4 | any of the three |
| --- | --- | --- | --- | --- |
| g | 26 | 9 | 21 | 48 |
| r | 41 | 22 | 22 | 73 |
| i | 10 | 0 | 4 | 13 |

Agreed design: `quality_flag` from these criteria and `procstatus`, as a decision of lc_discovery.

## 7. Several reference images per filter

Each combination of field, CCD quadrant and reference image has its own baseline, so they must be analysed separately
before they are joined (guide, section 6, page 9).

| Filter | (field, CCD, quadrant, `rfid`): epochs |
| --- | --- |
| g | (627, 10, 3, 627120138): 620; (1671, 1, 4, 1671120103): 38; (1672, 4, 3, 1672140114): 28; (627, 10, 3, 1000627130138): 3; (1671, 1, 4, 1001671130103): 1; (1672, 4, 3, 1672120114): 1 |
| r | (627, 10, 3, 627120238): 674; (1671, 1, 4, 1671120203): 59; (1672, 4, 3, 1672120214): 48; (1671, 1, 4, 1001671130203): 1; (1672, 4, 3, 1001672130214): 1 |
| i | (627, 10, 3, 627120338): 169 |

Agreed design: one VOTable per filter, with columns for field and detector and a warning about jumps.

## 8. Comparison with the DR24 catalogue light curves

We compared the total magnitudes of section 5 with the ready-made ZTF DR24 light curves of the same star, as issued by
the `ztf_dr24` plugin ([ztf.md](ztf.md)): OIDs 627110300002951 and 1671101400004872 (g), 627210300005924,
1671201400002596 and 1672204300003330 (r), 627310300006711 (i). Checked on 2026-12-25.

**Same exposure.** DR24 gives `hjd`, "Heliocentric Julian Date of the midpoint of the exposure". ZFPS gives `jd` at
the start of the exposure. After adding half of `exptime` and the heliocentric light time (Palomar, the requested
position), the times of the same exposure agree within 0.012 s. Pairs: 626 in g, 689 in r. The DR24 files have no
exposure id.

**Colour does not explain the differences.** Both are magnitudes for zero colour: guide, section 6.5, and DR24 release
notes, Cautionary Note 12 ([ztf.md](ztf.md), section 3). Both would be corrected with the `clrcoeff` of the same image,
so the correction cancels in the difference. Forced − DR24 does not follow `clrcoeff` (correlation 0.01 in g, 0.10 in
r, field 627). A rough colour from g and r forced epochs within 30 min of each other: g − r ≈ 0.19 (41 pairs), which
would change r by about +0.02 mag and g by about −0.01 mag.

**The light curves.** Period from these data (periodogram, then the smallest scatter when folded): P = 0.5735534 d
(periods 0.5735524 – 0.5735544 d fold with a scatter at most 10 % larger). It is not checked against a
catalogue. Folded on it, both sources show the same light curve in g, r and i. The § 6.1 cuts remove most of the
outliers of the forced photometry.

**The forced amplitude depends on the difference flux used.** We fitted forced − DR24 = b + s · (DR24 mag −
`nearestrefmag`) on pairs that are clean on both sides (§ 6.1 passed, `catflag` 0). A positive s means a larger forced
amplitude. Field 627:

| Filter | Pairs | PSF-fit flux: b, s, scatter | Aperture flux: b, s, scatter | Aperture / PSF-fit flux |
| --- | --- | --- | --- | --- |
| g | 525 | −0.012, +0.034, 0.027 | +0.014, +0.062, 0.036 | 1.057 |
| r | 559 | +0.029, +0.035, 0.028 | −0.010, −0.006, 0.017 | 0.886 |
| i | 145 | +0.020, +0.024, 0.020 | +0.024, −0.002, 0.015 | 0.986 |

"PSF-fit flux" is `forcediffimflux` (section 5); "aperture flux" is `forcediffimfluxap`, "Forced difference image
aperture flux using a fixed 9-pixel diameter aperture [DN]", to which `aperturecorr` "was applied" (file header). Both
use the same PSF-fit `nearestrefmag`. The last column is the median ratio of the two difference fluxes where the
PSF-fit flux exceeds 2000 DN in size. Scatter is 1.4826 × the median absolute deviation, in mag.

With the PSF-fit flux, the forced light curve is about 0.03 – 0.04 mag deeper from maximum to minimum in all three
filters; in g its maxima look sharper. With the aperture flux the difference disappears in r and i, and nearly doubles
in g. So the amplitude follows the scale of the difference flux relative to `nearestrefmag`. A neighbour's light in
DR24 would not depend on which forced flux is used. The constant offset in r also changes (+0.029 PSF-fit, −0.010
aperture), so it does not come only from `nearestrefmag`.

The two difference fluxes differ by filter: +5.7 % in g, −11.4 % in r, −1.4 % in i. In fields 1671 and 1672 (r, 30
and 17 pairs) the ratio is 0.963 and 0.957. Neither the guide nor the paper says which of the two is on the scale of
`nearestrefmag`.

## 9. Open

- Which difference flux, PSF-fit or aperture, is on the scale of `nearestrefmag` (section 8). A question for ZTF.
- Whether to tell ZTF that the time ranges were ignored (section 2).
- The meaning of `zpdiff` = 26.325 / 26.275 (section 4) and of exit code 56 for a whole job (section 2).
- What the list of jobs says after a wrong e-mail or password: not seen yet. The plugin then reports that the list
  did not come as a table.
