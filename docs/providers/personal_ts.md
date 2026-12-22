# Personal collections (`personal_ts`)

Expands [schema.md](../schema.md).

## 1. Discovery

TAP `https://skvo.science.upjs.sk/tap`, ADQL 2.1.

Object lookup:

```sql
SELECT object_id, accref, ssa_bandpass, ssa_targname, ssa_targclass,
       ssa_location, ssa_length, ssa_collection, t_min, t_max, mean_mag
FROM personal.ts_ssa
WHERE object_id = '<object_id>'
```

Cone search. `radius_deg` is the requested radius in degrees. `TOP` is the catalogue row limit.

```sql
SELECT TOP <row_limit> object_id, accref, ssa_bandpass, ssa_targname, ssa_targclass,
       ssa_location, ssa_length, ssa_collection, t_min, t_max, mean_mag
FROM personal.ts_ssa
WHERE 1 = CONTAINS(ssa_location, CIRCLE(<ra_deg>, <dec_deg>, <radius_deg>))
```

When a time window is set, both queries add `AND t_max > <time_start_mjd>` and `AND t_min < <time_end_mjd>`, so a product is kept when its time span overlaps the window. Either bound may be absent. A product with a gap across the whole window still passes; the catalogue cannot tell.

A name is resolved on `personal.objects` before the SSA lookup. That query does not return the light curve.

```sql
SELECT object_id, identifiers
FROM personal.objects
WHERE object_id = '<object_id>'
```

```sql
SELECT object_id, identifiers
FROM personal.objects
WHERE identifiers LIKE '%<fragment>%'
```

## 2. Retrieval

The points are not in the TAP result. Retrieval downloads the `accref` URL from the selected SSA row.

## 3. What we change

Every product of this provider. The magnitude zero point is `0.0` mag when
the file has none and `photDM:PhotometryFilter.identifier` is one of
`Generic/Bessell.U`, `Generic/Bessell.B`, `Generic/Bessell.V`,
`Generic/Bessell.R`, `Generic/Bessell.I`, `Palomar/Arp1961.103aO_atm`.
Any other identifier is left unchanged. A magnitude zero point the archive
already published is left as it is. The flux zero point stays as published.
The archive table name, description, and column names are kept.

The magnitude zero point we add is the PARAM `referenceMagnitude` with UCD
`phot.mag` (Proposal 3.3).

When the product has one photcal group, it gets `ucd="phot"` and
`utype="PhotDM:PhotCal"` (Proposal 3.1), and a measure group (Proposal 3.2)
is added after it: the time (the column with UCD `time.epoch`), the value
(the column the photcal group references) and its error, when there is
one (the column whose UCD starts with `stat.error;phot.mag`). A column with UCD `obs.airMass` would be
an ancillary member; the files seen have none. Other columns are not members.
The error is no longer linked to the photcal group: a photcal group lists
values only (Proposal 3.3). The plugin stops with an error when there is not
exactly one time and one value column, or more than one error column, when the group already has another `ucd` or
`utype`, or when the file already has a measure group. Several photcal
groups are left as they are.

When a folding `epoch` parameter is present, its published value stays.
That value is MJD, the same origin as the time column (`timeorigin`
`2400000.5`). It receives `ref="ts"`.
