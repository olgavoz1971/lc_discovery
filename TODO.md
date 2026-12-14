# TODO

Open tickets for lc_discovery. Newest first.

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
