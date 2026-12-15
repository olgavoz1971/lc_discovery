# TODO

Open tickets for lc_discovery. Newest first.

## ASAS-SN: move the plugin to Sky Patrol V3 (opened and done 2026-12-15)

Why: the `asassn` plugin stopped working. It used the Sky Patrol V2 client
(`pyasassn`), and the V2 server no longer has any catalogues. Checked on
2026-12-15: `http://asassn-lb01.ifa.hawaii.edu:9006/get_counts` returns
`{"master_list": 0}`, and a cone search on `stellar_main` fails with
`ValueError: invalid catalog`.

Sky Patrol V3 replaces it: `https://asassn-v3.ifa.hawaii.edu/v3`, described in
`https://asassn-v3.ifa.hawaii.edu/docs/api.html` and `.../docs/data-stars.html`.

Way of working: one step at a time. Each step is discussed and decided first,
and only then implemented. The suggestions below are not decisions.

### Facts about V3

Checked on star 24883984 (3761 rows: g 3206, V 555), unless a page is named.

- It is a plain HTTP API. No account is needed for the requests used here.
- Cone: `/stars/cone?ra=&dec=&r=`. Without an account `r` is at most 60
  arcsec; 61 gives HTTP 400.
- Gaia id: `/stars/gaia/{dr2|dr3|dr4}/{source_id}`. No match gives HTTP 404.
- One star: `/stars/{star_id}` gives the position, reference g magnitude, Gaia
  ids, and the number of rows for each field and band.
- Light curve: `/stars/{star_id}/lc?format=ecsv`, with `cols=full` for all
  columns.
- The catalogue holds stars with g < 18 and 77,421 white dwarfs (text of the
  404 answer). V2 star ids are different numbers and do not work.
- Time: `bjd` is BJD_TDB at mid-exposure. `jd` (JD UTC) comes only with
  `cols=full`.
- Both `mag` and `flux` (mJy) are given. They agree through 3631 Jy in g (AB)
  and 3836.3 Jy in V, the zero points the plugin already uses.
- Non-detections have `detected = 0` and `mag_err = 99.999`. Their `mag` is
  the 5-sigma limit, not a measurement. Their `flux` is a real measurement
  and can be negative.
- One band can come from several fields and cameras, each field with its own
  calibration.
- `quality` is a bit mask, described at `/v3/flags`. The V3 website hides
  `0x617` by default; the API hides nothing.
- The errors are statistical only. For g < 12 the real scatter is 2 to 4 times
  larger (`data-stars.html`, "Uncertainties").
- The file gives a `release_id`, which V3 asks authors to cite.

### Steps

1. **Access.** Done 2026-12-15 (`v3_client.py`). Decided: plain HTTP with
   `requests`; timeout 10 s to connect, 180 s to read; one repeat when V3 is busy
   (`Retry-After` of at most 10 s); no account token. An unknown star has its
   own error, so a search can return an empty result and a download can fail.
2. **Discovery.** Done 2026-12-15 (`v3_search.py`, `v3_catalog.py`). Decided: search by
   position only, in both lists, stars first; at most 60 arcsec. Names and Gaia ids are left
   to the caller's name resolver. Described in `docs/providers/asassn.md`, section 1.
3. **`lc_key`.** Done 2026-12-15. `star_id` or `transient_id`, and `band`. An old V2 key is
   refused with a message that asks for a new search.
4. **Retrieval: columns and rows.** Done 2026-12-15 (`v3_lightcurve.py`, `v3_votable.py`).
   Decided: all three types of photometry (`red`, `sub`, `sub_ref`; the last is
   calculated, two requests) in one table, one row per
   image, for stars and transients; all rows kept; no magnitude for a non-detection; label
   `camera`. Described in `docs/providers/asassn.md`, sections 2 and 3.
5. **Time.** Done 2026-12-15: `bjd`, declared as `TDB` and `BARYCENTER`.
6. **Calibration.** Done 2026-12-15. Each type has its own photcal group with `flux` and `mag`.
   `g`: AB, 3631 Jy. `V`: Vega, 3836.3 Jy. The zero points follow from the magnitudes and fluxes
   of V3. Reasons in `docs/providers/asassn.md`, section 4.
7. **Period and epoch.** Done 2026-12-15. Left out: V3 does not send them, and
   `lc_discovery.vsx` gets them from VSX for any mission.
8. **Finish.** Done 2026-12-15. Removed: the V2 modules and their tests, the `asassn` extra with
   the `skypatrol` fork, and in the host the `skypatrol` requirement, the V2 tests, probe script
   and note.

### Later

- **Registered access.** Optional account token for higher limits: 10,000 requests a day instead
  of 500, shared by all users of one server. See `docs/providers/asassn.md`, section 5.

### Transients in V3 (checked 2026-12-15)

Some transients have no Gaia DR3 id, and V3 keeps transients apart from stars.
The star cone at the position of AT 2025abao (r = 5 arcsec) is empty, but V3
has it as transient 9100.

- There is no cone search for transients. `/transients/table` accepts ranges:
  `f_ra=9.69..9.71&f_dec=40.76..40.78` returned exactly AT 2025abao. A box
  request and our own distance check can replace the cone. The table has
  177,580 transients and is rebuilt daily.
- This address is used by the V3 website but is not in the API reference, so it
  can change. `/transients/{transient_id}/lc` is in it.
- The light curve comes as `sub` (difference image, the default), `sub_ref`
  (difference plus reference) or `red` (total light in the aperture, with
  neighbours). For transient 9100 `sub` has 5647 rows and 150 detections.

A working V3 reader to compare with: `lcserver/processing/asas.py` in
`https://github.com/karpov-sv/lcserver`, commit `ec37484` (MIT licence).

## Gaia DR4 VOTables with a full calibration (postponed 2026-12-14)

The epoch photometry VOTables from the Gaia DR4 archive (DataLink) have an
incomplete PHOTCAL. Each band's group gives `zeroPointFlux` in Jy, but the
flux columns are in `'electron'.s**-1`, and there is no zero point in
magnitudes. So the file alone cannot convert flux to magnitude. Example:
`lc_1935008974466198016.vot`:

| Group | `filterIdentifier` | `zeroPointFlux` (Jy) | `magnitudeSystem` |
|---|---|---|---|
| `phot_sys-G` | `GAIA/GAIA4.G` | 3328.164 | Vega |
| `phot_sys-Gbp` | `GAIA/GAIA4.Gbp` | 3663.729 | Vega |
| `phot_sys-Grp` | `GAIA/GAIA4.Grp` | 2620.688 | Vega |

The flux columns `g_flux`, `bp_flux` and `rp_flux` are all in
`'electron'.s**-1`.

This is the provider's (ESA's) inconsistency. The developer's decision is
that the Gaia DR4 plugin will issue its own VOTables with a full
calibration, later. The archive's `mag` columns use the processing zero
points 25.6237, 25.3313 and 24.7747 (G, BP, RP) with a flux zero point of
1 e-/s, not the official v3.5 ones. See
`docs/providers/gaia_dr4_esac/gaia_dr4_photometric_calibration.md`.

## Gaia DR4 light curves from parquet files (opened 2026-12-13)

An extra way to download Gaia DR4 epoch photometry: the parquet files
on the ESA CDN,
`https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/`.
DataLink stays the default. The host application and other users do
not use the parquet route unless they ask for it.

- Scope: epoch photometry (transits) only for now. Other epoch products
  on the CDN (per-CCD data and others) exist for only some stars and
  are out of scope.
- It must handle one star or many, and is aimed mainly at tasks with
  many stars.
- PHOTCAL: taken from a DataLink response. This is the developer's
  decision.
- Reader: DuckDB 2.0 or later. No custom page reader is needed: from
  2.0, DuckDB downloads only the pages that hold the star. One star
  costs about 4–7 MB for all columns, against 135 MB with 1.5.6.
  Select only the columns that are needed. The measurements are in
  `../dr4_parquet_tmp/DuckDB_one_star_reads.md`, which the data agent
  confirmed on 2026-12-13.
- Dependency: DuckDB is an optional extra (developer's decision,
  2026-12-13). DuckDB 2.x needs Python 3.11 or later, while the package
  stays at `requires-python = ">=3.10"`. So the extra needs Python 3.11
  or later. On Python 3.10, pip silently installs DuckDB 1.5.6, so the
  plugin must check the version and fail with a clear message.
- Bulk reads on one connection: set
  `SET enable_external_file_cache = false` (otherwise memory grows by
  about 21 MB per file). Select stars by `source_id` over the whole
  file, because a star can be split between row groups.
- To check: does `issue_transit_band` accept a VOTable built from the
  parquet data?

## Explain empty results: DISCOVERY_META_EMPTY_REASON (postponed 2026-12-13)

A plugin that knows the star but has no data for it should say so, so
the host can stop instead of going on to ask Simbad. Example: AAVSO
knows V477 Lyr (AUID 000-BDT-883) but has 0 observations of it.

## AAVSO (`aavso_aid`) open items

- Column descriptions marked TO CONFIRM in
  `src/lc_discovery/providers/aavso_aid/votable.py`: they need AAVSO
  documentation.
- The developer reviews and extends the band-to-filter map
  `AAVSO_BAND_FILTER_IDENTIFIER` in `providers/aavso_aid/config.py` by
  hand.
- The cone-search limit (radius at most 1′, AUID required) is a design
  choice and may be revisited.
