# Gaia DR3 VEB (`gaia_dr3_veb`)

Expands [schema.md](../schema.md). Not yet reviewed against the contract.

## 1. Discovery

TAP `https://skvo.science.upjs.sk/tap`, ADQL 2.1.

Source lookup:

```sql
SELECT accref, ssa_bandpass, ssa_dstitle, ssa_targname, ssa_targclass,
       ssa_location, ssa_length, ssa_creator, ssa_collection, t_min, t_max
FROM gaiadr3_eb.ts_ssa
WHERE source_id = <source_id>
```

Cone search. `radius_deg` is the requested radius in degrees. `TOP` is the catalogue row limit.

```sql
SELECT TOP <row_limit> accref, ssa_bandpass, ssa_dstitle, ssa_targname, ssa_targclass,
       ssa_location, ssa_length, ssa_creator, ssa_collection, t_min, t_max
FROM gaiadr3_eb.ts_ssa
WHERE 1 = CONTAINS(ssa_location, CIRCLE(<ra_deg>, <dec_deg>, <radius_deg>))
```

When a time window is set, both queries add `AND t_max > <time_start_mjd>` and `AND t_min < <time_end_mjd>`, so a product is kept when its time span overlaps the window. Either bound may be absent. A product with a gap across the whole window still passes; the catalogue cannot tell.

## 2. Retrieval

The points are not in the TAP result. Retrieval downloads the `accref` URL from the selected SSA row.

## 3. What we change

The service now serves its files annotated in the Proposal's style: two
photcal groups for the flux `phot` (`Pogson`, 1 `s**-1` at
`zero_point_vegamag`, and `LinearFlux`, to Jy) and a measure group. Such a
file (a photcal group with `zeroPointType`, or a measure group) keeps its
photcal and measure groups as served. The plugin only checks them, and stops
with an error when a photcal group has no Gaia DR3 filter identifier, no
`zeroPointType`, or not `ucd="phot"` and `utype="PhotDM:PhotCal"`, when the
file has no measure group, or when a group names no FIELD of the table. The
table edits below (facility, instrument, `epoch`) are made for both kinds of
file. In an annotated file, the TABLE description then ends with a sentence
that lists those of them that changed the file, starting "Changed by
lc_discovery:"; when the archive gives all three, nothing is added. A file of the earlier service, with neither, gets the corrections
below, unchanged.

The flux column is in electron/s (`s**-1`). The file carries a flux zero
point in Jy. That value and its unit are discarded for the filters below.
The flux zero point is set to `1` `s**-1`, with UCD `phot.flux` (the archive
gives `phot.mag;arith.zp`). The magnitude zero point, in the PARAM
`referenceMagnitude` with UCD `phot.mag` (Proposal 3.3), is copied unchanged
from the file's own TABLE PARAM `zero_point_vegamag` (unit `mag`). This is
done for the filters `GAIA/GAIA3.G`, `GAIA/GAIA3.Gbp` and `GAIA/GAIA3.Grp`.
For example, the recorded BP file gives `zero_point_vegamag` =
`25.3385422158` mag. Retrieval stops with an error if that PARAM is missing,
empty or not in `mag`.

The archive table name and description are kept. Values the archive
gives in the TABLE PARAMs are not changed. When the file has no `facility_name` or
`instrument_name`, it is added as `Gaia`, from this provider's config.

When the product has one photcal group, it gets `ucd="phot"` and
`utype="PhotDM:PhotCal"` (Proposal 3.1), and a measure group (Proposal 3.2)
is added after it: the time (the column with UCD `time.epoch`), the flux the
photcal group references (`phot`, in `s**-1`) and its error, when there is
one (the column whose UCD starts with `stat.error;phot.flux`). The error is no
longer linked to the photcal group: a photcal group lists values only
(Proposal 3.3). The plugin stops with an error when the photcal value is not
a flux, when there is not exactly one time column or more than one error
column, when the group already has another `ucd` or `utype`, or when the file
already has a measure group.

The folding `epoch` parameter keeps its published value, already
`JD-2455197.5` like the time column. When it has no `ref`, it receives
`ref="ts"`; a `ref` the archive gives is kept. Retrieval stops with an
error when that `ref` names no TIMESYS of the file.
