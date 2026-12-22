# Hipparcos (`hipparcos`)

Expands [schema.md](../schema.md).

The plugin gives the Hipparcos epoch photometry: the brightness of 118 204 bright stars at every transit
across the field of view of ESA's satellite, from November 1989 to March 1993. No account and no extra
installation are needed.

| Part | Where |
| --- | --- |
| Star list | table `public.hipparcos` (the main catalogue) in ESA's Gaia archive, `https://gea.esac.esa.int/tap-server/tap` |
| Light curves | ESA's page <https://hipparcos-tools.cosmos.esa.int/HIPcatalogueSearch.html> |

The star list is only stored in the Gaia archive. No Gaia data are used.

The definitions are in *The Hipparcos and Tycho Catalogues*, ESA SP-1200 (1997ESASP1200.....E),
[Volume 1](https://www.cosmos.esa.int/documents/532822/552851/vol1_all.pdf/99adf6e3-6893-4824-8fc2-8d3c9cbba2b5);
the light curves are in Section 2.5. "Field H52" and similar names below are fields of that volume.

## 1. Discovery

**By HIP number:** `object_name="HIP 11767"`, or `archive_id="11767"`. The plugin also takes the HIP number
from Simbad's list of identifiers. Other names give an empty table, so the caller goes on to its own name
resolver.

**By position:** radius at most 1 degree; the nearest 100 stars are listed. With 100 or more stars, the table
metadata gets the warning `discovery_may_be_truncated`.

```sql
SELECT hip, ra, de, rahms, dedms, pmra, pmde, hpmag, o_hpmag, m_hpmag, period, hvartype
FROM public.hipparcos
WHERE hpmag IS NOT NULL
  AND (1 = CONTAINS(POINT('ICRS', ra, de), CIRCLE('ICRS', <ra>, <dec>, <radius>)) OR ra IS NULL)
```

- **Stars without `ra` and `de`:** 263 stars have a position only as text (`rahms`, `dedms`), 249 of them
  with a magnitude. They are always read, and the plugin checks their distance itself. They have no
  proper motion in the list; the note of the row says so.
- **Stars without an Hp magnitude** (14) are not listed. The two that were tried, HIP 31437 and HIP 60178,
  have no light curve.

### The epoch of the position: `centre_epoch`

The catalogue positions are for the epoch J1991.25. `centre_epoch` (optional, Julian year, 1900 to 2100) is
the epoch of the search position, for example 2000.0 for a position from Simbad.

- **Given:** the circle in the query is made larger by 10.5 arcsec for each year of difference. Then every star
  is moved along its proper motion to that epoch, and only stars inside the radius are listed.
- **Not given:** nothing is moved, and fast stars can be missed.

Example, Barnard's star (HIP 87937, 10.36 arcsec per year), its J2000 position with a radius of 15 arcsec: without
`centre_epoch` it is not found, because it was 91 arcsec away in 1991; with 2000.0 it is found at 0.01 arcsec.
217 stars move more than 1 arcsec per year.

### Columns of the search table

| Column | Content |
| --- | --- |
| `distance_arcsec` | at J1991.25, or at `centre_epoch`; 0 for a search by number |
| `ra_deg`, `dec_deg` | always J1991.25 |
| `mag` | median Hp (`hpmag`) |
| `object_class` | type of variability (Field H52), where the catalogue gives it |
| `period` | Field H51, cut to 2 decimals by the catalogue; the light curve has the better value |
| `n_points` | empty: the list gives only the number of accepted transits, which is in the note |
| `t_min`, `t_max`, `epoch` | empty: not in the list |

`lc_key` payload: `hip`, and the position `ra`, `dec`, because the page with the light curve has no position.

## 2. Retrieval

One request for one star:
`https://hipparcos-tools.cosmos.esa.int/cgi-bin/HIPcatalogueSearch.pl?hipepId=<hip>`. The answer is a web page
with a header (fields HH1 to HH14) and one line for each transit (HT1 to HT4).

- For a star without a light curve the page says `<hip> not found`; this is an error with a clear text.
- The number of lines must be equal to the number in the header (HH4); otherwise the download is an
  error.
- On 2026-12-16 a download took 0.2 to 0.3 s. A search took 2 to 21 s, because the star list answered slowly.

## 3. What we change

All transits are issued, in the order of the archive. **The values are unchanged.** One column is added.

| Column | Archive | Content |
| --- | --- | --- |
| `time` | HT1 | barycentric Julian Date in TT, minus 2 440 000.0 |
| `mag` | HT2 | calibrated Hp magnitude |
| `mag_err` | HT3 | its estimated standard error |
| `is_accepted` | added | 1 = photometrically accepted, 0 = suspicious; the default label |
| `flag` | HT4 | quality flag; it can be chosen as the label too |

### Time and epoch

Volume 1 on HT1: "Observation epochs are given in Terrestrial Time (TT), and have been corrected for light
propagation time to the solar system barycentre." The TIMESYS is `TT`, `BARYCENTER`, time origin
2 440 000.0.

**The parameter `epoch` refers to the same TIMESYS,** so it has the same offset. For HIP 11767 it is 8501.59,
that is JD 2 448 501.59. It is the first zero phase after JD(TT) 2 448 500.0. Field P13: "The phase of the
maximum is used, except for eclipsing binaries and RV Tau variables where the zero phase is determined by the
phase of the primary minimum".

`period` and `epoch` are issued only when the header has them. **Some periodic stars have no period:** 170 of
the 2708 stars of type P in the star list. Algol (HIP 14576) has an epoch but no period.

### `flag` and `is_accepted`

The flag is a sum (Table 2.5.2):

| Value | Bit | Meaning | Not accepted |
| --- | --- | --- | --- |
| 1 | 0 | NDAC data only | |
| 2 | 1 | FAST data only | |
| 4 | 2 | not used | |
| 8 | 3 | very high background; may be reliable for stars brighter than 10 mag | x |
| 16 | 4 | possible interfering object in either field of view | x |
| 32 | 5 | FAST quality flag set | x |
| 64 | 6 | perturbed for other identified reasons | |
| 128 | 7 | observation during Sun-pointing | x |
| 256 | 8 | significant difference between FAST and NDAC data | x |

NDAC and FAST are the two groups that reduced the data.

**The page does not mark the accepted transits, it gives only their number** (HH5). The plugin marks them by the
rule of Field HH5:

1. A transit is not accepted if any of the bits 3, 4, 5, 7, 8 is set.
2. For some double stars the catalogue accepted bit 4 too. This is used only when the number in the header
   agrees with it and not with rule 1.
3. If neither rule gives the number of the header, rule 1 is used and the file has a warning.

Check on 2026-12-16 with 127 stars (14 215 transits): rule 1 gives the right number for 125 stars, rule 2
for the other two, both with the component flag B. The median magnitude of the accepted transits agrees with the
header to 0.00005 mag for all of them.

Bit 6 marks disturbed transits too. The catalogue accepted them, although "ideally" they should have been
excluded (Field HH5). So `is_accepted` is 1 for them.

### The measure group

One measure group (Proposal 3.2): time `time`, value `mag`, error `mag_err`, and two quality flags
(`meta.code.qual`, Proposal 3.2 allows several): `flag`, the archive's, and `is_accepted`, ours. The column
`is_accepted` keeps its own UCD `meta.code`; its role in the group is a flag.

### Other parts of the file

- **Parameters:** `object_name`; `ra` and `dec` with a COOSYS element (ICRS, J1991.25); `hp_median`; `v_i`, the
  colour index used for the reduction; `component` and `variability_type`, where the header has them.
- **INFO elements:** `data_warnings`, `source` (the page of the star), `documentation`, `citation`.

### Warnings in the file

- How many transits are not accepted, and by which rule.
- **Combined light** (HH2): `*` a double system, `-` a multiple system; a letter is one component.
- **Type R:** the colour index used for the reduction was wrong, so the magnitudes can have a false trend with
  time. The archive did not correct it.

## 4. Calibration

| | |
| --- | --- |
| Filter identifier | `Hipparcos/Hipparcos.Hp` |
| Zero point | 3680.7937462485 Jy at 0 mag, Vega system |
| Effective wavelength | 490.2 nm |

The numbers are from the SVO Filter Profile Service (2026-12-16). **The zero point in Jy is our choice,** the
archive gives none. Volume 1, Section 1.3, defines the magnitudes by Hp = 0 for V = 0 and B-V = 0. The file
says both. The PHOTCAL group lists `mag` only; `mag_err` is in no PHOTCAL group (Proposal 3.3).

## 5. Coverage

- **Time:** 1 November 1989 to 1 April 1993. Volume 1: "High-quality scientific data were acquired between
  November 1989 and March 1993".
- **Space:** the whole sky.
- **Spectrum:** the limits of the filter at SVO, 3411.8 to 8750 angstrom.

## 6. Other sources of the data

Checked on 2026-12-16. The VizieR mirrors at CfA, IDIA and China-VO have the star list (`I/239/hip_main`), but not
the light curve files (`I/239/epophot`). At CDS itself both gave HTTP 404. So ESA's page is the only source of
the light curves we know.
