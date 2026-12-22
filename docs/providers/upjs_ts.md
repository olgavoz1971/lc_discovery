# UPJŠ time series (`upjs_ts`)

Expands [schema.md](../schema.md).

## 1. Discovery

TAP `https://skvo.science.upjs.sk/tap`, ADQL 2.1, table `upjs_ts.ts_ssa`.

```sql
SELECT object_id, accref, ssa_bandpass, ssa_targname, ssa_targclass,
       ssa_location, ssa_length, ssa_collection, t_min, t_max, mean_mag
FROM upjs_ts.ts_ssa
WHERE <predicate>
```

`<predicate>` is `ssa_targname = '…'`, `object_id = '…'`, or
`1 = CONTAINS(ssa_location, CIRCLE(ra_deg, dec_deg, radius_deg))`.
Optional `t_min` / `t_max` bounds in MJD. A name lookup on
`upjs_ts.objects` (`simbad_name`, `vsx_name`) only resolves an
`object_id`; it does not return the light curve.

## 2. Retrieval

The points are not in the TAP result. `fetch_lightcurve` downloads the
`accref` URL from the SSA row.

## 3. What we change

Every product of this provider. The magnitude zero point is `0.0` mag when
the file has none and `photDM:PhotometryFilter.identifier` is one of
`Generic/Bessell.U`, `Generic/Bessell.B`, `Generic/Bessell.V`,
`Generic/Bessell.R`, `Generic/Bessell.I`, `SLOAN/SDSS.g`, `SLOAN/SDSS.r`,
`SLOAN/SDSS.i`. Any other
identifier is left unchanged. A magnitude zero point the archive already
published is left as it is. The flux zero point stays as published. The
archive table name, description, and column names are kept.

The magnitude zero point we add is the PARAM `referenceMagnitude` with UCD
`phot.mag` (Proposal 3.3).

When the product has one photcal group, it gets `ucd="phot"` and
`utype="PhotDM:PhotCal"` (Proposal 3.1), and a measure group (Proposal 3.2)
is added after it: the time (the column with UCD `time.epoch`), the value
(the column the photcal group references) and its error, when there is
one (the column whose UCD starts with `stat.error;phot.mag`). `airmass` (UCD `obs.airMass`) is an
ancillary member. Other columns are not members.
The error is no longer linked to the photcal group: a photcal group lists
values only (Proposal 3.3). The plugin stops with an error when there is not
exactly one time and one value column, or more than one error column, when the group already has another `ucd` or
`utype`, or when the file already has a measure group. Several photcal
groups are left as they are.
