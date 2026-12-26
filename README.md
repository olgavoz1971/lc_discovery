# lc_discovery

Licence: [MIT](LICENSE).

Catalogue search and calibrated light-curve fetch.

## Install

The library alone, from a release tag (no clone needed; it brings the matching
`volightcurve`):

```bash
pip install "lc_discovery @ git+https://github.com/olgavoz1971/lc_discovery.git@v0.1.0"
# with an extra, for example the TESS archive plugin (installs Lightkurve; see below)
pip install "lc_discovery[tess] @ git+https://github.com/olgavoz1971/lc_discovery.git@v0.1.0"
```

Extras: `tess` and `kepler_k2` (Lightkurve), `coverage` (mocpy), `scripts`
(astroquery), `tools` (mocpy, tess-point), `dev` (pytest).

Two lines are released. `v0.1.0` writes the annotation of the light-curve
annotation proposal and needs `volightcurve` 0.2.x; it stops at import with
any other version. `v0.0.4` (with `volightcurve` v0.1.1) writes the annotation
of the IVOA Note *Time Series: Annotation of light curves in VOTable* (Nebot
et al. 2023); it is frozen. Both have the same package names, so each needs its
own virtual environment.

**Agents and their users: clone the tag.** The agent skills
(`.cursor/skills/`), the helper scripts (`scripts/`), the developer tools
(`tools/`) and `docs/` are not part of the installed package; they come only
with a clone:

```bash
git clone --branch v0.1.0 https://github.com/olgavoz1971/lc_discovery.git
cd lc_discovery
pip install ".[scripts]"
```

**Development:** from a clone, `pip install -e ".[dev]"`. An editable install
keeps the version it had when it was installed: reinstall it after a version
change.

Search for and retrieve light curves from the registered archives. The package knows nothing about any application, plot or UI. The
public calls are `list_missions`, `search`, `resolve_target`,
`archive_id_from_identifiers`, `fetch`, and `purge_cache`.

## Reading order

1. This file (`README.md`): public API, search kinds, `fetch` bytes, reading points as a `Table`.
2. [docs/schema.md](docs/schema.md): issued product and enrich rules.
3. [docs/providers/](docs/providers/): one note per mission. Calibration changes live only here.
4. [docs/adding_a_lightcurve_provider.md](docs/adding_a_lightcurve_provider.md): checklist for a new plugin.
5. [docs/mission_lightcurve_providers.md](docs/mission_lightcurve_providers.md): plugin architecture inside this package.

Applications and agents import those names from `lc_discovery`.
They do not call mission plugins, and they do not decode `lc_key`.

```python
from lc_discovery import (
    list_missions,
    search,
    resolve_target,
    archive_id_from_identifiers,
    fetch,
    purge_cache,
)
```

## Public API

### `list_missions(include_hidden=False)`

Returns the registered missions as a list, sorted by display name. Hidden
missions (see below) are left out unless `include_hidden=True`. Each
entry has:

| Field | Meaning |
| --- | --- |
| `mission_id` | Stable slug passed to `search` (for example `ogle_ocvs`). |
| `display_name` | Label for a mission selector. |
| `export_profile` | Name of the export profile for this mission (a label for the caller). |
| `description` | Human-readable text: what the source is, where it comes from, bands, time coverage, reference. |
| `summary` | One sentence on one line: what the source is. Shown first, for example in a plugin list. |
| `data_group` | Id of the content this mission serves. Missions with the same `data_group` serve the same data (for example `gaia_dr3_epoch_photometry`). A mission with unique content uses its own `mission_id`. |
| `is_subset` | `True` when the mission serves only part of the `data_group` content (for example only eclipsing binaries). |
| `subset_description` | What the subset holds; empty unless `is_subset` is `True`. |
| `group_rank` | Order among the non-subset members of a group; lower is asked first. |
| `coverage` | Space, time and spectrum of the whole mission, as in the VO Registry (`MissionCoverage`, see below). A part that is `None` is unknown, not empty. |
| `capabilities` | What that mission accepts. See below. |
| `is_mock` | `True` only for a synthetic mission. None of the registered missions are mocks. |
| `hidden` | `True` for a mission that stays registered but is switched off, because its service cannot answer. Listed only with `include_hidden=True`. |
| `hidden_reason` | Why the mission is hidden, with the date it was checked; empty unless `hidden` is `True`. |

A hidden mission is refused by `search`, `resolve_target`,
`archive_id_from_identifiers` and `fetch`: they raise `ValueError` with the
`hidden_reason`. `purge_cache` still works for it, so a stored product can be
removed. Hidden now: `gaia_dr3_ari` (the service no longer serves the
`gaiadr3` schema) and `gaia_dr3_aip` (the service answers queries with a
maintenance page), both since 2026-12-10.

`coverage` follows the VO Registry description of coverage (IVOA
[VODataService 1.2](https://www.ivoa.net/documents/VODataService/20211102/REC-VODataService-1.2.html),
section 3.2; [RegTAP 1.2](https://www.ivoa.net/documents/RegTAP/20241002/REC-RegTAP-1.2.html),
tables `rr.stc_spatial`, `rr.stc_temporal`, `rr.stc_spectral`;
[MOC 2.0](https://www.ivoa.net/documents/MOC/index.html)), so that providers can later be
found through the Registry in the same terms. One spatial and one temporal coverage describe
the whole mission:

| Part | Meaning |
| --- | --- |
| `spatial` | A MOC in the IVOA ASCII serialisation, ICRS (`"0/0-11"` is the whole sky), or `None`. The package does not parse it and needs no MOC library; use one (for example MOCpy) to test a position. |
| `temporal` | A tuple of `(start, end)` intervals in MJD (TDB), whole days, rounded outward; `100000` is the end of an ongoing mission; or `None`. |
| `spectral` | A tuple of `(start, end)` intervals in joules (messenger energy), or `None`. |
| `waveband` | A tuple of terms of the IVOA messenger vocabulary (for example `"Optical"`), or `None`. |

`None` means unknown. It is never a reason to skip a mission.

An agent reads the coverage before searching; the rules are in `.cursor/skills/lc-discovery/SKILL.md` (section "Coverage of a mission"). The coverage values are produced by the developer tools in `tools/` (extra `tools`). To see a mission's sky footprint on a real survey, see the example [See where a mission looks on the sky](#see-where-a-mission-looks-on-the-sky).

To see which missions may have data at a position, `lc_discovery.coverage_check.coverage_at(ra_deg, dec_deg, time_start_mjd=None, time_end_mjd=None)` compares the position (not a cone) and the time interval with every declared coverage, without asking any archive (extra `coverage`, for mocpy). Each mission gets `inside` (may have data, not a check for the star), `outside` (a declared coverage excludes it) or `unknown` (nothing excludes it, but a needed coverage is not declared), and a short reason.

`capabilities` is a set of flags:

- `supports_cone_search`: sky position and radius are accepted.
- `supports_name_resolve`: an object name is accepted.
- `supports_id_lookup`: a mission archive id is accepted.
- `supports_force_refresh`: `fetch(..., force_refresh=True)` discards the locally cached product and downloads it again.
- `supports_cache_purge`: `purge_cache(lc_key)` deletes the locally cached product of one key.
- `provides_catalog_epoch_period`: catalogue rows can carry epoch and period.
- `supports_discovery_time_filter`: `time_start_mjd` and `time_end_mjd` are accepted. When this is false, a time window is an error.
- `discovery_catalog_includes_object_class`: rows can carry an object class.
- `discovery_catalog_includes_n_points`: rows can carry a point count.

`list_missions()` does not return a provider object. There is no public
call that hands one out.

### `resolve_target(mission_id, name)`

Maps a target string to a mission archive id. Does not query the
catalogue. Returns `None` when the mission does not recognise the name,
or a match with `archive_id`, `match_kind`, and `matched_label`. The
caller then uses `search(..., archive_id=match.archive_id)`.

Unknown `mission_id` raises `ValueError`.

### `archive_id_from_identifiers(mission_id, identifiers, ...)`

Picks a mission archive id from Simbad-style identifier strings. Pass
the cross-identifier list; optionally `query_name` and `main_id`. Do
not pass a Simbad client object. Returns the same match type as
`resolve_target`, or `None`. Then call `search(..., archive_id=...)`.

### `search(mission_id, **kwargs)`

Searches one mission catalogue. Pass only the arguments that mission's
capabilities allow. Unknown `mission_id` raises `ValueError`.

| Argument | Meaning |
| --- | --- |
| `mission_id` | Slug from `list_missions()`. |
| `ra_deg`, `dec_deg` | ICRS position in degrees. Used with `radius_arcsec`. |
| `radius_arcsec` | Cone radius in arcseconds. |
| `object_name` | Catalogue name or identifier. |
| `archive_id` | Mission-native archive id. |
| `time_start_mjd`, `time_end_mjd` | Optional MJD window. `None` means that side is unbounded. |

Returns an Astropy `Table`. Each row includes an opaque string column
`lc_key`. The table may be empty. Callers pass `lc_key` to `fetch` and
do not parse it.

The three search kinds this package maintains are **cone**, **name**,
and **archive id**. A **time window** is an extra constraint on a
mission that sets `supports_discovery_time_filter`.

### `fetch(lc_key, *, force_refresh=False)`

Retrieves one light curve.

| Argument | Meaning |
| --- | --- |
| `lc_key` | Value from a `search` row. |
| `force_refresh` | Discards the locally cached product of this key and downloads it again. Only where `supports_force_refresh` is true and the mission keeps a local product cache. |

Returns `bytes`: the calibrated VOTable document. Enrichment has already
been applied inside the mission. A bad key, an unknown mission, or a
plugin that does not return bytes raises `ValueError`.


### `purge_cache(lc_key)`

Deletes the locally cached product of one light curve: one object, one
sector, one author. It never clears the whole cache. The next `fetch` of the
same key downloads the product again. Returns `True` when a file was
deleted and `False` when none was cached.

Only missions with `supports_cache_purge` keep a local product cache (today
`tess` and `kepler_k2`: the MAST FITS file in the Lightkurve cache; `gaia_dr3_aip`; and
`aavso_aid`: the stored VSX answer of one star). For any other mission
it raises `ValueError`. `fetch(lc_key, force_refresh=True)` is purge and
download in one call.

### Forced photometry: `lc_discovery.forced_photometry`

For services that measure a position on request and answer later. Separate calls
(`list_services`, `submit`, `status`, `result`, `delete`) and a separate list of
services. See [docs/forced_photometry.md](docs/forced_photometry.md). The only
service today is [ATLAS](docs/providers/atlas.md), which needs your own account.

### VSX lookups: `lc_discovery.vsx`

A host application may ask the AAVSO VSX index directly, outside the mission
plugins, for example to get a period and epoch for folding. Import from
`lc_discovery.vsx`:

- `resolve_vsx(name)` returns one `VsxObject` (one `view=api.object` request).
  An unknown name raises `VsxNotResolvedError`.
- `search_vsx_cone(ra_deg, dec_deg, radius_arcsec)` returns the VSX objects in a
  cone as `VsxConeMatch` (`star`, `separation_arcsec`), nearest first, only those
  inside the radius; an empty list when there is none (one `view=api.list`
  request). A radius that is not positive, or an answer that is not XML, raises
  `ValueError`.

`VsxObject` gives the VSX name, OID, AUID, J2000 position, variability type,
`period_days`, `epoch_jd`, magnitude range, spectral type and the detail page URL.
Missing values are `None`. Network failures are raised as `requests` exceptions.

The epoch is a bare number: the API gives no time-system label. The VSX detail page
labels it HJD (AA And, OID 55, on 2026-12-12: "Epoch 14 Aug 2002 (HJD 2452500.73)",
API `<Epoch>2452500.73</Epoch>`), but old entries can be JD or BJD. The package does
not convert it; say which time system you assume.

The VSX server has bot protection: one request at a time, and no loops over long
lists. Positions are J2000 without proper motion; allow for it with the radius.

## Why `fetch` does not return an Astropy Table or VOTableFile

An astronomer asking for “the Astropy VOTable” usually means one of two
objects: `astropy.table.Table` after `Table.read(..., format="votable")`,
or `astropy.io.votable.VOTableFile`. This package uses Astropy for
catalogue rows (`search` returns a `Table`) and for parsing VOTable
structure inside tests and plugins. The issued light curve is still
returned as **bytes**.

The product is a **VOTable document**, not a table of columns. The
document holds `TABLE` name and description, `PARAM` with `utype` and
unit, `FIELD` with `ucd`, unit, and `ref`, photometry `GROUP` with
`FIELDref` (the calibration that ties a magnitude or flux column to its
error), `TIMESYS`, and `COOSYS`. Enrichment writes those into the XML.
That is the calibrated product.

`astropy.table.Table` keeps columns and a flat `meta` dictionary. It
does not keep photometry `GROUP`s, `FIELDref`s, or `TIMESYS` links.
Returning a `Table` would drop the calibration this package exists to
issue. To load **only the points** after `fetch`, see
[Read the points as an Astropy Table](#read-the-points-as-an-astropy-table).

`astropy.io.votable.VOTableFile` can hold that document in memory. It is
Astropy’s representation of a VOTable file. `fetch` does not return it
because the contract is the file the mission just issued. Writing that
object back with `to_xml()` can change namespaces, empty units, and
identifier spelling. The bytes are the document without that rewrite.
Callers who want `VOTableFile` parse the bytes themselves:

```python
import io
from astropy.io.votable import parse

payload = fetch(catalog["lc_key"][0])
votable = parse(io.BytesIO(payload))
```

## Helper scripts for agents

`scripts/` holds small helpers that are not public API and are not imported by the package.
`scripts/vsx_resolve.py` finds a variable star in the AAVSO VSX index when Simbad cannot
resolve its name (a thin command line over `lc_discovery.vsx.resolve_vsx` and `search_vsx_cone`, which a host application may also call, see "VSX lookups" above). `scripts/gaia_position.py` finds the Gaia DR4 position and proper motion of a star for a
[forced photometry](docs/forced_photometry.md) request. `scripts/simbad_resolve.py` resolves a name, or lists the objects around a
position, in Simbad and returns its magnitudes and what `archive_id_from_identifiers` needs (extra `scripts`, needs
`astroquery`). The Simbad helper does not choose a mirror: the caller gives `--server` (or sets `Simbad.server`) and a wall-clock limit, as described in the `lc-discovery` skill, section "Simbad mirrors". The skill describes when and how to use the helpers.

## What is not public

Mission classes, `fetch_lightcurve`, `enrich_votable`, ADQL, TAP
clients, `get_provider`, and `encode_lc_key` / `decode_lc_key` are
inside the package.

## Examples

Inspect what a mission accepts before choosing a search kind:

```python
from lc_discovery import (
    list_missions,
    search,
    resolve_target,
    archive_id_from_identifiers,
    fetch,
)

for mission in list_missions():
    caps = mission.capabilities
    print(
        mission.mission_id,
        "cone=", caps.supports_cone_search,
        "name=", caps.supports_name_resolve,
        "id=", caps.supports_id_lookup,
        "time=", caps.supports_discovery_time_filter,
    )
```

### Cone search

Sky position and a radius. Requires `supports_cone_search`.

```python
catalog = search(
    "gaia_dr3_veb",
    ra_deg=346.3451680066482,
    dec_deg=47.676291847527416,
    radius_arcsec=10.0,
)
```

### Name search

An object name or catalogue identifier. Requires
`supports_name_resolve`. Missions that set this false (Pan-STARRS1 DR2,
ZTF) do not take a Simbad-style name here.

```python
catalog = search("ogle_ocvs", object_name="OGLE-LMC-RRLYR-13820")
```

If that table is empty, resolve a native spelling then search by archive
id:

```python
match = resolve_target("ogle_ocvs", "OGLE SMC-ECL- 5425")
if match is not None:
    catalog = search("ogle_ocvs", archive_id=match.archive_id)
```

After Simbad, pass identifier strings (not a Simbad object):

```python
match = archive_id_from_identifiers(
    "ogle_ocvs",
    ["OGLE SMC-ECL- 5425", "TYC 1-2-1"],
    query_name="OGLE SMC-ECL- 5425",
    main_id="V* DP Peg",
)
```

### Archive-id search

The mission-native identifier. Requires `supports_id_lookup`. The
string is that archive’s id, not a decoded `lc_key`.

```python
catalog = search("gaia_dr3_veb", archive_id="1936512041221649536")
catalog = search("ogle_ocvs", archive_id="OGLE-LMC-RRLYR-13820")
catalog = search("panstarrs1_dr2", archive_id="165243463579570976")
```

ZTF uses `archive_id` as the object id from a previous cone row of
`ztf_dr24`. Do not invent an oid.

### Time window

Optional MJD limits on missions with `supports_discovery_time_filter`.
`None` on one side means that side is unbounded. Gaia AIP, Gaia ARI, Gaia DR4,
ASAS-SN, Pan-STARRS1, and ZTF reject a time window.

```python
catalog = search(
    "ogle_ocvs",
    object_name="OGLE-LMC-RRLYR-13820",
    time_start_mjd=55000.0,
    time_end_mjd=58000.0,
)
```

### Retrieve and save the issued VOTable

```python
if len(catalog) == 0:
    raise SystemExit("No catalogue row.")

payload = fetch(catalog["lc_key"][0])
with open("lightcurve.vot", "wb") as handle:
    handle.write(payload)
```

`payload` is the enriched VOTable document. Writing it in binary mode
stores that product on disk. A text or binary VOTable rewrite for a
download button belongs to the application, after `fetch`.

### Read the points as an Astropy Table

The **columns and rows** of the light curve can be loaded with Astropy.
That is not the full issued product: photometry `GROUP`s, `FIELDref`s,
`TIMESYS`, and `COOSYS` do not appear on the `Table`. Facility, filter
identifier, and zero points stay in the VOTable `PARAM`s.

Usual path:

```python
import io
from astropy.table import Table

table = Table.read(io.BytesIO(payload), format="votable")
```

`table.colnames` and `len(table)` are the fields and the number of
epochs. For the OGLE example above this is 167 rows and the columns
`obs_time`, `phot`, `mag_err`, `ogle_phase`. `table.meta` holds only a
few labels (`name`, `description`).

The same columns from Astropy’s VOTable object:

```python
from astropy.io.votable import parse_single_table

vot_table = parse_single_table(io.BytesIO(payload), verify="ignore")
table = vot_table.to_table()
```

`verify="ignore"` avoids treating VOTable 1.5 warnings as failures.
Astropy’s VOTable reader is written for versions 1.1–1.4; this archive
product is 1.5.

### See where a mission looks on the sky

One command writes an HTML page that draws a mission's spatial coverage
(its MOC, `coverage.spatial`) over a sky survey in Aladin Lite. It needs
the extra `coverage` (mocpy, see [Install](#install)).

```bash
python -m lc_discovery.coverage_view gaia_dr2_gavo --out-dir maps
```

This writes `maps/gaia_dr2_gavo.html`; open it in a browser. More
than one mission can be given, and `--all` writes a page for every
mission and every forced photometry service. A forced photometry service
is given by its service id (`atlas`, `ztf`):

```bash
python -m lc_discovery.coverage_view kepler_k2 tess --out-dir maps
python -m lc_discovery.coverage_view atlas ztf --out-dir maps
python -m lc_discovery.coverage_view --all --out-dir maps
```

`--survey` sets the background HiPS survey (default `P/DSS2/color`).
Without `--out-dir` the pages go to the current directory.

A mission whose `coverage.spatial` is `None` has no map. Asked for by
name, it stops the command with an error. With `--all` it is skipped
with a warning.

Viewing needs internet access: Aladin Lite v3 and the survey images are
loaded from the CDS servers. Aladin Lite v3 can use a lot of CPU, so
open one page at a time and close it when you have finished.

This command is semi-internal: its options may change.

## Discovery process and provider notes

[docs/schema.md](docs/schema.md) is the common discovery process. Every provider
follows it. A provider note does not replace it.

[docs/adding_a_lightcurve_provider.md](docs/adding_a_lightcurve_provider.md) is the
checklist for a new plugin.

[docs/mission_lightcurve_providers.md](docs/mission_lightcurve_providers.md)
describes the plugin layout.

Each file under `docs/providers/` expands the schema for one mission. Empty
sections stay empty until that provider is reviewed.

- [AAVSO International Database](docs/providers/aavso_aid.md) (`aavso_aid`)
- [ASAS-3](docs/providers/asas3.md) (`asas3`)
- [ASAS-SN](docs/providers/asassn.md) (`asassn`)
- [BGDS DR2](docs/providers/bgds_dr2.md) (`bgds_dr2`)
- [FRAM](docs/providers/fram.md) (`fram`)
- [Gaia DR2 (GAVO)](docs/providers/gaia_dr2_gavo.md) (`gaia_dr2_gavo`)
- [Gaia DR3 AIP](docs/providers/gaia_dr3_aip.md) (`gaia_dr3_aip`, hidden)
- [Gaia DR3 ARI](docs/providers/gaia_dr3_ari.md) (`gaia_dr3_ari`, hidden)
- [Gaia DR3 VEB](docs/providers/gaia_dr3_veb.md) (`gaia_dr3_veb`)
- [Gaia DR4 (ESAC)](docs/providers/gaia_dr4_esac.md) (`gaia_dr4_esac`)
- [Hipparcos](docs/providers/hipparcos.md) (`hipparcos`)
- [MMT-9](docs/providers/mmt9.md) (`mmt9`)
- [NGTS DR2](docs/providers/ngts_dr2.md) (`ngts_dr2`)
- [OGLE OCVS](docs/providers/ogle_ocvs.md) (`ogle_ocvs`)
- [Pan-STARRS1 DR2](docs/providers/panstarrs1_dr2.md) (`panstarrs1_dr2`)
- [Personal collections](docs/providers/personal_ts.md) (`personal_ts`)
- [SuperWASP](docs/providers/superwasp_dr1.md) (`superwasp_dr1`)
- [UPJŠ time series](docs/providers/upjs_ts.md) (`upjs_ts`)
- [ZTF](docs/providers/ztf.md) (`ztf_dr24`)
- [TESS archive](docs/providers/tess.md) (`tess`)
- [Kepler and K2 archive](docs/providers/kepler_k2.md) (`kepler_k2`)
