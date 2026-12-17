# ASAS-SN (`asassn`)

Expands [schema.md](../schema.md). Discovery and retrieval only. Enrichment is not reviewed here.

The plugin uses ASAS-SN Sky Patrol V3. It needs no extra installation. The V2 service, its client
(`skypatrol`) and the V2 star numbers are no longer used: the V2 service has no catalogues any more.

## 1. Discovery

Service: `https://asassn-v3.ifa.hawaii.edu/v3`, plain HTTP, no account. No time filter.

The search is **by position only**, radius at most 60 arcsec (the V3 limit without an
account). A search by name or Gaia id returns an empty table, so the caller uses its own name
resolver and then searches at the position it gives. The name search of V3 is not used: it
matches just the beginning of a name (`V4` finds `V488 Sge`).

V3 keeps two separate lists, and both are always searched:

```text
GET /stars/cone?ra=<deg>&dec=<deg>&r=<arcsec>&limit=100
GET /transients/table?f_ra=<low>..<high>&f_dec=<low>..<high>&per=500
```

- **Stars** (g < 18). A row for each band (`g`, `V`) that has points. `n_points` is
  approximate, the light curve can have newer points. `mag` is the reference g magnitude of
  the catalogue, on the g row only.
- **Transients.** V3 has no cone search for them. The plugin asks for a box and checks the
  distance itself. This address is used by the V3 web page, but it is not in the V3 API
  reference and can change. Two candidate rows (`g`, `V`), without `n_points` and `mag`.
  The limits must be plain decimals: V3 misreads `-5e-05` without an error.

Stars are listed first, then transients, each sorted by distance. An object can be in both
lists. Neither is hidden, because no distance tells safely whether they are the same object:
the V3 star of VW Hyi is 4.4 arcsec from its transient position. In the four objects compared
on 2026-12-15 (AT 2021kvn, SN 2022snr, AT 2016gyw, Gaia16aye) the star light curve had every
image of the transient one, and more. The transient rows carry a note about this.

If only the transient search fails, the stars are returned and `provider_note` says that
transients could not be checked. The table metadata also gets the warning
`discovery_may_be_truncated` with the reason in `discovery_truncation_detail`; the host shows
that text above the results. If there are no stars either, the search fails with an error.

`lc_key` payload: `star_id` or `transient_id`, and `band`. A key from V2 (`asas_sn_id`) is
refused with a request to search again.

## 2. Retrieval

V3 has up to three types of photometry for an image:

| V3 `product` | What it is | Columns here |
| --- | --- | --- |
| `red` | total flux on the original ("reduced") image | `flux`, `mag`, ... |
| `sub` | flux change since the reference image, can be negative | `flux_sub`, `mag_sub`, ... |
| `sub_ref` | the change plus the flux in the reference image | `flux_sub_ref`, `mag_sub_ref`, ... |

V3 sends one type for each request. `fetch_lightcurve` sends two requests, with `format=ecsv`,
`cols=full` and `band=g` or `band=V`:

```text
/v3/transients/{id}/lc?product=red | sub
/v3/stars/{id}/lc                       (the star endpoint refuses product=red)
/v3/stars/{id}/lc?product=sub
```

The plugin joins the two tables by camera and image number and calculates `sub_ref`:

- `flux_sub_ref` = `flux_sub` + reference flux. The header of `sub` lists the reference fluxes
  (`reference_fluxes`), and `reference_index` of each row points to one. The plugin checks that
  its camera, field and band are those of the row.
- `flux_sub_ref_err`, the limit and the quality are those of `sub`. An image is detected when
  flux / error > 5. Magnitudes are calculated by `volightcurve`.
- Compared on 2026-12-15 with the `sub_ref` of V3 for transient 9100 and stars 24883984 and
  5510981: the same within rounding. The API page of V3 gives the same relation ("Subtract the
  reference flux for the signed difference").
- An image without a reference (`reference_index` = -1) has no `_sub_ref` values.

When V3 answers 429 or 503 with a `Retry-After` of at most 10 seconds, the request is repeated
once after that time (searches too). A request without an answer, or with another error, is not repeated.

- Every image that `red` or `sub` has is one row. Usually `red` has more images, but not
  always: on 2026-12-15 transient 177000 had 67 rows in `red` and 70 in `sub`.
- If one request fails, the whole download fails. If V3 answers that it has no `sub` data for
  the object, the light curve is returned without `_sub` and `_sub_ref` values and the table
  description says so.
- An image that occurs twice in one table is an error, because the join would be ambiguous.

## 3. What we change

V3 sends ECSV. The plugin writes one VOTable for the band; every column has a description.

- Time: `bjd`, timescale `TDB`, reference position `BARYCENTER`, time origin `0`.
- `camera` is the label column. `field` is kept, because each field has its own calibration.
- Fluxes stay in mJy, as V3 sends them.
- `mag` and `mag_err` are empty for a non-detection (`detected` = 0). For stars V3 writes the
  5-sigma limit there, with the error 99.999. The limit is in `limit`.
- All rows are kept, also flagged ones and negative fluxes. The meaning of the `quality` bits is
  in the INFO element `quality_bits`, copied from `/v3/flags`.
- `mag_sub` is the magnitude of the positive excess flux above the reference image. It describes
  only the excess; `mag_sub_ref` is the total magnitude. V3 says the same in
  <https://asassn-v3.ifa.hawaii.edu/docs/light-curves.html>.
- `limit_sub` and `quality_sub` serve `sub` and `sub_ref`.
- Each of the three types has its own photcal group with the same values; see section 4.
- INFO elements: reference flux of each camera and field, V3 release and citation of `red` and `sub`,
  acknowledgement. The table description gives the number of preliminary rows.
- Table parameters: `star_id` or `transient_id`, `object_name`, `ra`, `dec`. There is no period
  or epoch: V3 does not send them. `lc_discovery.vsx` gets them from VSX.

## 4. Calibration

| | `g` | `V` |
| --- | --- | --- |
| Filter identifier | `SLOAN/SDSS.g` | `Generic/Bessell.V` |
| Magnitude system | AB | Vega |
| Flux of magnitude 0 | 3631 Jy | 3836.3 Jy |
| Effective wavelength | 467.17822137652 nm | 544.54294088648 nm |

**Flux zero points.** V3 sends both the magnitude and the flux, so the zero point follows from
each detection: `F0 = flux * 10^(0.4 * mag)`. Checked on 2026-12-15 with stars 24883984 and
5510981 and transient 9100: 3631.0 Jy in `g` (7871 detections) and 3836.3 Jy in `V` (1945
detections), the same for every point within rounding. V3 states the same values in
<https://asassn-v3.ifa.hawaii.edu/docs/data-stars.html>.

**Magnitude systems.** The zero point of the AB system is 3631 Jy by definition. So `g` is AB,
and V3 says so too. `V` is not AB, and in practice a `V` magnitude that is not AB is a Vega
magnitude. V3 does not name the system of `V`.

3836.3 Jy is the value ASAS-SN uses; V3 does not explain where it comes from. The SVO Filter
Profile Service gives 3630.2 Jy for `Generic/Bessell.V` in the Vega system. Keep 3836.3 Jy: only
this value connects the magnitudes and fluxes of V3. A `V` flux of ASAS-SN is therefore 6 percent
(0.060 mag) higher than the flux that the SVO zero point gives for the same magnitude.

**Filters.** V3 names the bands only `g` and `V`, and SVO has no ASAS-SN filters. The wavelengths
are the SVO effective wavelengths of the filters we name.

- `g`: ASAS-SN calls it "the SDSS g-band filter" ([Jayasinghe et al. 2018](https://arxiv.org/abs/1803.01001),
  section 1), so the identifier is `SLOAN/SDSS.g`.
- `V`: the V3 pages and the papers cited here say only "V", without a filter curve. They do not say
  Johnson or Bessell. `Generic/Bessell.V` is our choice, the same as in the spectral coverage of
  this plugin. Before 2026-12-17 it was `Generic/Johnson.V`.

**Reference stars.** The V3 pages do not name them. Earlier versions of Sky Patrol:

- First version: APASS stars with 11.5 < V < 14
  ([Kochanek et al. 2017](https://arxiv.org/abs/1706.07060), section 2).
- V2: the reference images were calibrated with the ATLAS Reference Catalog
  ([Hart et al. 2023](https://arxiv.org/abs/2304.03791), section 2.1). Its g is in the Pan-STARRS
  system ([Tonry et al. 2018](https://arxiv.org/abs/1809.09157)). It has g, r, i and z but no V, and
  the paper does not say how V was calibrated with it.

We found no statement about a colour correction between the ASAS-SN filters and the reference stars.

**In the file.** The description of each photcal group says which values are stated by ASAS-SN and
which are our choice. The three groups of a band differ only in the type of photometry.

## 5. Limits of V3

The plugin uses V3 without an account. The limits hold for an internet address, so all users of
one server share them. From <https://asassn-v3.ifa.hawaii.edu/docs/api.html>, "Rate limits and
accounts", read on 2026-12-15:

| Access | Requests per day | Download per day | Requests per minute | Cone radius |
| --- | --- | --- | --- | --- |
| No account (this plugin) | 500 | 512 MiB | 30 | 60 arcsec |
| Registered | 10,000 | 20 GiB | 60 | 600 arcsec |
| Verified | 100,000 | 1 TiB | 120 | 3,600 arcsec |

- A search costs two requests (stars and transients) and a light curve costs two. One search with
  one light curve is four requests, so about 125 a day.
- Requests that end with an error count too.
- The allowance starts again at 00:00 UTC. Until then V3 answers "Daily request or download
  allowance reached" (`daily_quota`), and searches and downloads fail with this message.
- Keep this in mind when testing against the live service: the tests of one day used up the
  allowance on 2026-12-15.

Access with an account is not implemented (TODO.md, "Later").
