# Gaia DR2 (GAVO) (`gaia_dr2_gavo`)

Gaia Data Release 2 epoch photometry of the objects that DR2 considered variable, in G, BP and RP,
re-published by the GAVO Data Center "with invalid points removed" (the TABLE description of the
files). Expands [schema.md](../schema.md).

## 1. Discovery

TAP `https://dc.g-vo.org/tap` (sync), ADQL 2.1, table `gaia.dr2_ts_ssa`. There is one row per
source and band; `ssa_bandpass` is `Gaia G`, `Gaia BP` or `Gaia RP`.

```sql
SELECT TOP <n> accref, ssa_bandpass, ssa_location, ssa_length, ssa_targname, ssa_targclass,
       time_min, time_max
FROM gaia.dr2_ts_ssa
WHERE 1 = CONTAINS(ssa_location, CIRCLE(ra_deg, dec_deg, radius_deg))
```

Optional bounds `time_max > start` and `time_min < end` (MJD; the SSA table describes them as
"MJD Barycentric TCB").

**Id lookup.** The table has no `source_id` column. `ssa_targname` is `Gaia DR2 <source_id>` and is
indexed (`tap_schema.columns.indexed` = 1, 2026-12-22), so the lookup is:

```sql
SELECT ... FROM gaia.dr2_ts_ssa WHERE ssa_targname = 'Gaia DR2 <source_id>'
```

A Gaia DR2 id is accepted as digits or as `Gaia DR2 <digits>`. A `Gaia DR3` identifier is not
taken for DR2, because the DR2 and DR3 ids of one star can differ. From Simbad the plugin takes the
identifier that starts with `Gaia DR2 `.

**Coverage.** The sky and the spectral range come from the VO Registry record
`ivo://org.gavo.dc/gaia/q2/ssa` (`registry_coverage.py`, 2026-12-22). The temporal coverage of that
record is one day, MJD 57174, while the SSA rows seen run from MJD 56964 to 57507. It would exclude
this plugin from most time windows, so the plugin declares its time coverage as unknown.

## 2. Retrieval

`fetch_lightcurve` downloads the `accref` of the SSA row, for example
`http://dc.g-vo.org/getproduct/gaia/q2/1866721434011386240/G`. The server answers with a redirect
(301) to `http://dc.zah.uni-heidelberg.de/gaia/q2/tsdl/dlget?ID=<source_id>&BANDPASS=<band>`, which
the download follows. The file has:

| Column | UCD | Unit | GAVO's description |
| --- | --- | --- | --- |
| `obs_time` | `time.epoch` | d | Observation time (JD in barycentric TCB). |
| `phot` | `phot.mag;em.opt` | mag | Magnitude in GAIA/GAIA2.G, Vega system. |
| `flux` | `phot.flux;em.opt` | `s**-1` | Integrated flux in GAIA/GAIA2.G. This is in CCD electrons per second. |
| `flux_error` | `stat.error;phot.flux;em.opt` | `s**-1` | Error in GAIA/GAIA2.G flux. |

(BP and RP have `em.opt.B` and `em.opt.R`.) There is no magnitude error and no flag. A TIMESYS
(`BARYCENTER`, `TCB`, time origin 0), the PARAM `source_id`, two `photcal` groups and a MIVOT
block.

The two `photcal` groups have the same PARAMs: the filter identifier (`GAIA/GAIA2.G`,
`GAIA/GAIA2.Gbp`, `GAIA/GAIA2.Grp`), `zeroPointFlux` in Jy (G 2836.53, BP 3399.69, RP 2489.74; "taken
from the SVO filter profile service", TABLE description), `magnitudeSystem` Vega, and
`effectiveWavelength`. One references `phot`, the other `flux`.

**The calibration of `flux` is wrong.** A zero point in Jy cannot be applied to a flux in electrons
per second; volightcurve reports "Flux column unit (1 / s) is not equivalent to the zero-point flux
unit (Jy)". In every row of the three files of Gaia DR2 1866721434011386240 (38, 36 and 37 rows),
`phot + 2.5 log10(flux)` is 25.6884 (G), 25.3514 (BP) and 24.7619 (RP). ESA's zero points with all
digits are 25.6883657251, 25.3513881707 and 24.7619199882 (VEGAMAG; `GaiaDR2_ZeroPoints.dat` in the
zip "Gaia DR2 passbands and zero points used for the magnitudes published in Gaia DR2",
https://www.cosmos.esa.int/web/gaia/iow_20180316; Evans et al. 2018). So GAVO calculated `phot` from
`flux` with the rounded values.

## 3. What we change

The points, units, the TIMESYS and the MIVOT block are issued as served.

- **Table name:** `instance_<band>` becomes `Gaia DR2 <source_id> <band>`, for example
  `Gaia DR2 1866721434011386240 G`. The archive name is kept in the table description.
- **Both `photcal` groups** get `ucd="phot"` and `utype="PhotDM:PhotCal"` (Proposal 3.1). The group of
  `phot` is otherwise unchanged.
- **The group of `flux`** gets a calibration in the unit of the flux (Proposal 3.3 and 5.1):
  `zeroPointFlux` = 1 `s**-1` (UCD `phot.flux`), `referenceMagnitude` = 25.6884, 25.3514 or 24.7619
  mag (UCD `phot.mag`), `zeroPointType` = `Pogson`. The filter identifier, the magnitude system and
  the effective wavelength stay. The reference magnitudes are GAVO's rounded values, with which
  `phot` was calculated; they reproduce `phot` from `flux`. The group's DESCRIPTION gives GAVO's
  zero point and ESA's values. The MIVOT block still has GAVO's zero point in Jy for `flux`; the
  table description says so.
- **A measure group** (Proposal 3.2), after the `photcal` group of `flux`: time `obs_time`
  (`time.epoch`), `phot` (`phot.mag`) and `flux` (`phot.flux`) as one value, and `flux_error`
  (`stat.error;phot.flux`). There is no flag and no ancillary member.
- **The TABLE DESCRIPTION** gets a text after GAVO's that lists these changes.

The plugin stops with an error when the file differs from what is described here: another
`source_id` than the SSA row, other `photcal` groups, a group that already has a `ucd`, `utype`,
reference magnitude or zero-point type, a filter identifier other than the three above, a missing
FIELD of the measure group, or a measure group already in the file.

## 4. Reference

Gaia Collaboration 2018, `2018gdr2.reptE...5B` (the SSA table's `ssa_reference`). The files ask to
follow ESAC's guide on how to acknowledge and cite Gaia DR2 (INFO `legal`).
