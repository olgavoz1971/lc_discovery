# Pan-STARRS1 DR2 (`panstarrs1_dr2`)

Expands [schema.md](../schema.md). Discovery and retrieval only. Enrichment is not reviewed here.

TAP `https://mast.stsci.edu/vo-tap/api/v0.1/ps1dr2/`, ADQL 2.1. Time bounds are not applied. The cone is limited to 0.24 degrees.

## 1. Discovery

`objID` lookup:

```sql
SELECT objID, raMean, decMean, nDetections, ng, nr, ni, nz, ny,
       gMeanPSFMag, rMeanPSFMag, iMeanPSFMag, zMeanPSFMag, yMeanPSFMag
FROM dbo.MeanObjectView
WHERE objID = <obj_id>
```

Cone search. `radius_deg` is the requested radius in degrees. `TOP` is the catalogue row limit.

```sql
SELECT TOP <row_limit> objID, raMean, decMean, nDetections, ng, nr, ni, nz, ny,
       gMeanPSFMag, rMeanPSFMag, iMeanPSFMag, zMeanPSFMag, yMeanPSFMag
FROM dbo.MeanObjectView
WHERE CONTAINS(POINT('ICRS', raMean, decMean),
               CIRCLE('ICRS', <ra_deg>, <dec_deg>, <radius_deg>)) = 1
  AND nDetections > 1
ORDER BY randomId
```

One mean-object row becomes one catalogue row per filter `g`, `r`, `i`, `z`, `y` whose count (`ng`, `nr`, `ni`, `nz`, `ny`) is at least 1. The points are not in this result. Filters `w` and `open` are not catalogued.

## 2. Retrieval

One TAP query for the catalogue `objID` and filter:

```sql
SELECT d.objID, d.obsTime, d.psfFlux, d.psfFluxErr, d.psfQfPerfect,
       d.apFlux, d.apFluxErr, d.kronFlux, d.kronFluxErr, m.epochMean
FROM dbo.Detection AS d
NATURAL JOIN dbo.Filter AS f
INNER JOIN dbo.MeanObjectView AS m ON d.objID = m.objID
WHERE d.objID = <obj_id>
  AND f.filterType = '<filter>'
  AND ((d.psfFlux <> -999.0 AND d.psfQfPerfect >= 0.9)
       OR d.apFlux <> -999.0 OR d.kronFlux <> -999.0)
ORDER BY d.obsTime
```

A detection is returned when at least one of its three fluxes passes its cut. Only `-999` marks a flux as missing: a negative flux is a measurement (a faint source with noise) and passes. `psfQfPerfect` (PSF-weighted fraction of fully unmasked pixels) is a PSF-fit quantity, so it cuts the PSF flux only. The Detection table has no magnitude column. All three fluxes and their errors are in Janskys, and the default value of a missing number is `-999` (MAST, "PS1 Detection table fields", https://outerspace.stsci.edu/display/PANSTARRS/PS1+Detection+table+fields).

`obsTime` is MJD. `epochMean` is the mean detection epoch in MJD. It is the coordinate epoch (`COOSYS`), not a folding epoch. There is no folding `epoch` parameter.

The time scale is TAI and the reference position is topocentric. That comes from the MAST PS1 FAQ, "PS1 FAQ – Frequently asked questions", https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812205/PS1+FAQ+-+Frequently+asked+questions and from Flewelling et al., "The Pan-STARRS1 Database and Data Products", The Astrophysical Journal Supplement Series, Volume 251, Issue 1, id.7, 62 pp., bibcode 2020ApJS..251....7F, doi:[10.3847/1538-4365/abb82d](https://doi.org/10.3847/1538-4365/abb82d).

## 3. What we change

The TAP result is a table of detections, not a light-curve VOTable. The issued product is one VOTable for the selected filter.

- Columns: `obsTime` becomes `obs_time`; `psfFlux`, `apFlux` and `kronFlux` become `psf_flux`, `ap_flux` and `kron_flux`; their errors `psfFluxErr`, `apFluxErr` and `kronFluxErr` become `psf_flux_error`, `ap_flux_error` and `kron_flux_error`.
- The cuts are applied again per flux: a flux must not be empty or `-999`, and the PSF flux also needs `psfQfPerfect` at least `0.9`. A negative flux is kept. A flux that fails its cut is an empty cell, and so is its error. A row is removed only when `obsTime` is missing or all three fluxes are empty, so an epoch with an aperture or Kron flux but no usable PSF flux is kept.
- A missing error (empty or `-999`) is an empty cell; it does not remove the row.
- `obs_time` stays in MJD. `TIMESYS` time origin is `2400000.5`, timescale `tai`, reference position `TOPOCENTER`.
- The fluxes and errors keep the downloaded numbers. The unit is `Jy`. Each flux has its own photcal group, which lists the flux only (Proposal 3.3), so the file has three. Each flux also has its own measure group (Proposal 3.2): time `obs_time`, the flux and its error; there is no flag and no ancillary member. The photcal groups have: magnitude system AB, flux zero point `3631` Jy, magnitude zero point `0.0` mag, the filter identifier and its name (`g`, `r`, `i`, `z`, `y`). The AB system and its 3631 Jy zero point are cited in `config.py`. Filter identifiers and effective wavelengths:

| Filter | Identifier | Wavelength |
| --- | --- | --- |
| `g` | `PAN-STARRS/PS1.g` | `4.81016e-7` m |
| `r` | `PAN-STARRS/PS1.r` | `6.15547e-7` m |
| `i` | `PAN-STARRS/PS1.i` | `7.50303e-7` m |
| `z` | `PAN-STARRS/PS1.z` | `8.66836e-7` m |
| `y` | `PAN-STARRS/PS1.y` | `9.61360e-7` m |

- The TAP table has no description, title, facility, instrument, or bibcode. The product adds them: facility `Haleakala`, instrument `Pan-STARRS 1.8 m telescope`, bibcode `2020ApJS..251....7F`. The description names the object, `objID`, and filter. The title is the object label and the filter.
