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

The points, units, TIMESYS and the photcal group are issued as served.

- `gdr3_id` and `var`: the files leave these PARAMs empty (`value=""`,
  `<VALUES null="-1">`). They are filled from the SSA row of the same
  `obs_id`, with -1 when the row has no value too, and their DESCRIPTION gets
  "Value taken from the BGDS SSA table (bgds2.ssa_time_series) for this
  obs_id; the data file left it empty." A value the file already has is kept.
- The TABLE gets a DESCRIPTION (the files have none) that states:
  - Time: the file declares TCB at the barycentre
    (`<TIMESYS refposition="BARYCENTER" timeorigin="2400000.5" timescale="TCB"/>`),
    while `tap_schema.columns` describes the same values in the SSA table
    (`time_min`, `time_max`) as "MJD Topocentric UTC". Which is right is not
    confirmed; the values are not changed.
  - No zero point: the photcal group has `filterIdentifier` (for example
    `SDSS/r`) and `effectiveWavelength`, but no zero point and no magnitude
    system. None is added, so there is no flux.
  - The filter identifier is the archive's own, not an SVO Filter Profile
    Service identifier.

## 4. Open

- Time frame of `obs_time` (above): to ask GAVO.
- Empty `gdr3_id` and `var` in the files: to tell GAVO.
- Zero point and magnitude system of each band.
