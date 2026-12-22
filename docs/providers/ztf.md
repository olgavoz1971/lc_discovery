# ZTF DR24 (`ztf_dr24`)

Expands [schema.md](../schema.md). Discovery and retrieval only. Enrichment is not reviewed here.

Discovery uses IRSA TAP through `astroquery.ipac.irsa.Irsa.query_tap`, table `ztf_objects_dr24`. Time bounds are not applied. The cone is limited to 1 degree.

## 1. Discovery

OID lookup:

```sql
SELECT oid, ra, dec, filtercode, nobsrel, meanmag
FROM ztf_objects_dr24
WHERE oid = <oid>
```

Cone search. `radius_deg` is the requested radius in degrees. The query has no `TOP`. Rows are truncated in Python after the service returns.

```sql
SELECT oid, ra, dec, filtercode, nobsrel, meanmag
FROM ztf_objects_dr24
WHERE CONTAINS(POINT('ICRS', ra, dec),
               CIRCLE('ICRS', <ra_deg>, <dec_deg>, <radius_deg>)) = 1
```

A row with `nobsrel` missing, not numeric, or not greater than 0 is omitted. Each remaining TAP row is one catalogue row. The filter is `filtercode` (`zg`, `zr`, or `zi`). The points are not in this result. The fetch key stores `oid` only.

## 2. Retrieval

The catalogue row already has `filtercode`, `ra`, and `dec`. Retrieval does not read them. It asks IRSA for that OID a second time, with the same query as the discovery OID lookup:

```sql
SELECT oid, ra, dec, filtercode, nobsrel, meanmag
FROM ztf_objects_dr24
WHERE oid = <oid>
```

`filtercode`, `ra`, and `dec` are taken from the first row of that result. An OID can have more than one filter, so this first row may not be the filter of the catalogue row that was opened.

The points come from a separate download, `ztfquery.lightcurve.LCQuery.from_id(<oid>)`. That is not an ADQL query. The default keeps every epoch. The other quality, `bad_catflags`, drops an epoch when `catflags` has bit 15 set (mask `32768`).

The download columns, from the CSV header, are `oid`, `expid`, `hjd`, `mjd`, `mag`, `magerr`, `catflags`, `filtercode`, `ra`, `dec`, `chi`, `sharp`, `filefracday`, `field`, `ccdid`, `qid`, `limitmag`, `magzp`, `magzprms`, `clrcoeff`, `clrcounc`, `exptime`, `airmass`, `programid`. There is no `hmjd` column.

## 3. What we change

The issued light curve keeps one time column: `hjd` when the download has it, otherwise `hmjd`. A row is removed when that time or `mag` is missing. A missing `magerr` stays an empty `mag_err` cell.

`magerr` is written as `mag_err`. `catflags` is written as `catflag`. The other kept names are unchanged. The download is the IRSA VOTable. Each kept column copies the `ucd`, unit, datatype, and description from the IRSA FIELD of the source column. Those values are not set in this plugin. `hmjd` is not in that file, so a `hmjd` column has no UCD and no description unless IRSA supplies them.

Only `mag` has a PHOTCAL group: a PHOTCAL group lists values, not errors (Proposal 3.3). Filter identifiers are `Palomar/ZTF.g`, `Palomar/ZTF.r`, and `Palomar/ZTF.i`. Magnitude system AB, flux zero point `3631` Jy, magnitude zero point `0.0` mag.

Kept columns: `oid`, `hjd` (or `hmjd`), `mag`, `mag_err`, `catflag`, `chi`, `sharp`, `field`, `ccdid`, `qid`, `limitmag`, `exptime`, `airmass`. `exptime` ("Exposure time from scheduler", s) and `airmass` ("Airmass at approximately the center of the focal plane at time of exposure") are kept for users who check trends; their declared UCDs (`time.duration;obs.exposure`, `obs.airMass`) keep them from being read as time, photometry or label columns.

The issued file has one measure group (Proposal 3.2). The roles are on its FIELDrefs; the columns keep their own UCDs:

- `hjd` (or `hmjd`): `time.epoch`;
- `mag`: `phot.mag`; `mag_err`: `stat.error;phot.mag`;
- `catflag`: `meta.code.qual`, the quality flag. This is a choice of lc_discovery: IRSA declares `meta.code`. Section 2 gives the bit 15 rule;
- `chi`, `sharp`, `limitmag`, `exptime`, `airmass`: ancillary members, each with the issued UCD of its column as role. They are not values (Proposal 3.5).

`oid`, `field`, `ccdid` and `qid` are identifiers and are not members. An ancillary column with no UCD in the IRSA download stops the issue with an error, because it would have no role.

The light curve has no flux columns and no other magnitude. The ZTF public data release notes (https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/ztf_release_notes_latest, Public Data Release 24, last updated 2026-01-21), Section 10:

- Cautionary Note 7: "Lightcurves were constructed using exclusively measurements from the calibrated single-exposure PSF-fit-derived catalogs, not the aperture-based photometry catalogs."
- Cautionary Note 12: "The lightcurve photometry measurements (mag values) already have their epoch-dependent photometric zeropoints applied (magzp column in returned metadata). All photometry is in the native ZTF photometric system. No color corrections are applied (or rather, zero color in the AB system is assumed). To transform photometry onto the AB (PS1) system, you will require knowledge of the source color in that system. The exact color used during initial photometric calibration against PS1 is defined by column pcolor and the color coefficient to transform to the PS1 system is given by column clrcoeff."

So the declared AB calibration holds for a source with g − r = 0. The TABLE description of the issued file says so and cites the release notes. `magzp`, `magzprms`, `clrcoeff` and `clrcounc` are not kept, so the colour correction cannot be applied from the issued file.
