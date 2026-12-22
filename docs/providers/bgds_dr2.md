# BGDS DR2 (`bgds_dr2`)

Bochum Galactic Disk Survey, second data release, served by the GAVO Data
Center. Expands [schema.md](../schema.md).

## 1. Discovery

TAP `https://dc.g-vo.org/tap` (sync), ADQL 2.1, table `bgds2.ssa_time_series`.

```sql
SELECT TOP <n> obs_id, accref, ssa_bandpass, ssa_location, ssa_length, field,
       gdr3_id, var, med_mag, time_min, time_max
FROM bgds2.ssa_time_series
WHERE 1 = CONTAINS(ssa_location, CIRCLE(ra_deg, dec_deg, radius_deg))
```

Optional bounds `time_max > start` and `time_min < end` (MJD). There is one row
per star, band and field; overlapping fields are not merged, so a star can have
two light curves in the same band.

`ssa_targname` holds the survey field, not the star. The object name is
`Gaia DR3 <gdr3_id>`, or the `obs_id` when the row has no Gaia id.

Gaia DR3 id lookup. `gdr3_id` is not indexed in `bgds2.ssa_time_series`
(`tap_schema.columns.indexed` = 0); a query on it alone timed out on
2026-12-19. It is indexed in `bgds2.matched`, so the lookup is:

```sql
SELECT ra, dec FROM bgds2.matched WHERE gdr3_id = <id>
```

then the cone above with a radius of 5 arcsec around that position and
`AND gdr3_id = <id>`. The radius is our choice; the rows are kept by
`gdr3_id`. For Gaia DR3 4159943900855578240 the eight rows lie 0.0 to 1.09
arcsec from the `bgds2.matched` position (B and V farthest).

## 2. Retrieval

`fetch_lightcurve` downloads the `accref` of the SSA row
(`http://dc.g-vo.org/bgds/l2/tsdl/dlget?ID=<obs_id>`). The file holds all
points (`ssa_length` of them): `obs_time`, `phot` (mag), `mag_error`,
`stamp_url` (a cutout per point).

## 3. What we change

The points, units and TIMESYS are issued as served.

- Table name: the archive's `instance_<band>` (for example `instance_r`) is
  replaced by the `obs_id`, which every light curve has (not every star has a
  Gaia DR3 id). The archive name is kept in the table description.
- `gdr3_id` and `var`: the files leave these PARAMs empty (`value=""`,
  `<VALUES null="-1">`). They are filled from the SSA row of the same
  `obs_id`, with -1 when the row has no value too, and their DESCRIPTION gets
  "Value taken from the BGDS SSA table (bgds2.ssa_time_series) for this
  obs_id; the data file left it empty." A value the file already has is kept.
- Photcal group: GAVO gives `filterIdentifier` and `effectiveWavelength`, but
  no zero point and no magnitude system. For the four bands seen so far we
  replace the identifier and add a zero point (at 0 mag) and a magnitude
  system. This is our calibration, not GAVO's or the survey's; the group's
  DESCRIPTION says so and gives the sources.

  | Archive id | Our SVO id | Zero point | System |
  |---|---|---|---|
  | `SDSS/r` | `SLOAN/SDSS.rprime_filter` | 3631.0 Jy | AB |
  | `SDSS/i` | `SLOAN/SDSS.iprime_filter` | 3631.0 Jy | AB |
  | `Johnson/B` | `Generic/Bessell.B` | 4266.7 Jy | Vega |
  | `Johnson/V` | `Generic/Bessell.V` | 3836.3 Jy | Vega |

  Sources and reasons:
  - Paper II, Hackstein et al. 2015 (`2015AN....336..590H`,
    arXiv:1508.01701), section 4: "The filters of the GDS are Johnson UBV and
    Sloan r′ i′ z′". UBV are Landolt's Johnson-Cousins catalogue magnitudes;
    r′ i′ z′ come from a Planck fit to the Landolt BVRI, "converted to
    magnitude, using the values in Table 1". Table 1 (taken there from
    `http://www.gemini.edu/?q=node/11119`) gives central wavelength and F0:
    U 0.365 µm 1895.8 Jy, B 0.433 µm 4266.7 Jy, V 0.550 µm 3836.3 Jy,
    r′ 0.623 µm 3631.0 Jy, i′ 0.764 µm 3631.0 Jy, z′ 0.906 µm 3564.7 Jy.
  - Paper III, Blex et al. 2026 (`2026AN....34770087B`, arXiv:2603.13539),
    section 5.1: "the 𝑟′ and 𝑖′ filters used in the GDS differ from those of
    the SDSS photometric system (Fukugita et al. 1996)". No SVO curve is exact.
  - r′ and i′: the papers' central wavelengths, 623 and 764 nm (Paper II,
    Table 1) and 626 and 767 nm (Paper IV, arXiv:2610.38827, Table 1), are
    closer to the primed SDSS filters (SVO WavelengthEff 6201.7109011203 and
    7672.5942580956 Å) than to SDSS r and i (6141.1230039377 and
    7457.889035897 Å). GAVO's numbers follow SDSS r: `effectiveWavelength`
    6.12e-7 m and SSA range 5.42e-7 to 6.99e-7 m (SVO `SLOAN/SDSS.r`:
    5418.2260933102 to 6994.4222709001 Å). 3631 Jy is the F0 the survey used
    for these bands.
  - B and V: calibrated on Landolt's Johnson-Cousins standards, so we use
    Bessell's curves, SVO's usual entry for that system. The F0 from Table 1
    is not part of the survey's calibration for these bands; SVO gives
    3908.4589846433 Jy (`Generic/Bessell.B`) and 3630.2172842325 Jy
    (`Generic/Bessell.V`), Vega.
  - Other bands (U, z′, narrow bands) have not been seen in a light curve;
    they are left as served, and the table description says they have no
    zero point. A file that already has a zero point or magnitude system
    stops the plugin, so the calibration is reviewed.
  - The PARAMs we add follow the Proposal (section 3.3): `zeroPointFlux` with
    UCD `phot.flux.density;arith.zp` (its unit is Jy) and `referenceMagnitude`
    0.0 with UCD `phot.mag`.
  - The group gets `ucd="phot"` and `utype="PhotDM:PhotCal"` (Proposal 3.1),
    in every band; GAVO's group has neither. Its `name` stays `photcal`. A
    file whose group already has another `ucd` or `utype` stops the plugin.
- Measure group (Proposal 3.2): added after the photcal group in every band,
  with time `obs_time` (`time.epoch`), value `phot` (`phot.mag`) and error
  `mag_error` (`stat.error;phot.mag`). `stamp_url` is not a member. A file
  that already has a measure group stops the plugin. The MIVOT block of GAVO
  is kept unchanged.
- The TABLE gets a DESCRIPTION (the files have none) listing these changes
  and the time-frame doubt: the file declares TCB at the barycentre
  (`<TIMESYS refposition="BARYCENTER" timeorigin="2400000.5" timescale="TCB"/>`),
  while `tap_schema.columns` describes the same values in the SSA table
  (`time_min`, `time_max`) as "MJD Topocentric UTC". The values are not
  changed.

## 4. Open

- Time frame of `obs_time` (above): to ask GAVO.
- Empty `gdr3_id` and `var` in the files: to tell GAVO.
- Zero point and magnitude system of each band: ours (section 3) until the
  survey or GAVO publishes them.
