---
name: lc-discovery-provider
description: >-
  Add or change an lc_discovery mission plugin (search_catalog, fetch_lightcurve,
  enrich). Use when registering a mission, editing providers/, TAP/ADQL, photcal,
  or a file under docs/providers/.
---

# lc_discovery mission plugins

Read `docs/adding_a_lightcurve_provider.md` and `docs/schema.md`. Architecture detail: `docs/mission_lightcurve_providers.md`. Per-mission rules: `docs/providers/<mission_id>.md`.

## Boundary

Plugins live under `src/lc_discovery/providers/<mission_id>/`. They return catalogue tables and **VOTable bytes**. They do not import any application package. Enrich is the only step that may change the retrieved product. Every calibration change is written in that mission’s provider note first.

Register the class in `src/lc_discovery/registry.py`. Applications call `list_missions`, `search`,
`resolve_target`, `archive_id_from_identifiers`, and `fetch`.

To switch off a plugin whose service cannot answer, hide it instead of unregistering it: `HIDDEN = True` and a dated `HIDDEN_REASON` (what was checked and what it answered) in its `config.py`, mapped to `hidden` / `hidden_reason` on the class (`docs/adding_a_lightcurve_provider.md`, section 4.2).

## Description

Set `description` on the provider (checklist in `docs/adding_a_lightcurve_provider.md`, section 2.1). Use `TO CONFIRM` for facts not yet checked; do not guess coverage dates, bands or references. When `supports_id_lookup` is true, include the "Id lookup" line: which id the mission takes as `archive_id`, and which Simbad identifier it comes from (or that Simbad does not list it). Set `supports_discovery_time_filter` to match the description: false when the search ignores time windows.

End the description with a `Search row columns:` paragraph (guide, section 2.1, point 8): the columns the search rows fill, the empty ones, what each filled one means for this mission, and the rows per star. Verify it with a real `search` call.

## Data group

Set `data_group`, `is_subset`, `subset_description` and `group_rank` on the provider (`docs/adding_a_lightcurve_provider.md`, section 2.2). Alone: `data_group = mission_id`, `is_subset = False`, `subset_description = ""`, `group_rank = 1`. Same data as an existing provider: reuse its `data_group` and take a free `group_rank`. Only part of another provider's data: reuse its `data_group`, set `is_subset = True` and describe the subset. Ask the maintainer for the rank; do not choose a reason for it.

## Coverage

Set `coverage = MissionCoverage(spatial=..., temporal=..., spectral=..., waveband=...)` (`docs/adding_a_lightcurve_provider.md`, section 2.3). All four arguments are required; `None` means unknown. Do not invent values: leave `None` and say so in the provider note until the maintainer confirms them. Time limits are whole MJD days, rounded outward.
Use the tools in `tools/` to produce the values (table in section 2.3 of the provider guide) instead of typing MOC strings by hand.

## Search

Implement `search_catalog` with cone, name, and/or archive id according to `MissionCapabilities`. `centre_epoch` (epoch of the cone centre, default `None`) reaches every plugin; one that cannot propagate positions ignores it through `**mission_options`. One that does must say so in its `description`, propagate only when it is given, and state that it makes the query slower (example: `gaia_dr4_esac`). Do not invent collection names or filter identifiers. Opaque `lc_key` via package `lc_key` helpers inside the plugin only. Extra result-table columns are a declared `(field, header)` list on the provider (default none). Do not add mission-specific names to the core catalogue schema.

## Time, units and the VOTable writer

Read the skill of every package this one depends on (`volightcurve`: `.cursor/skills/volightcurve/SKILL.md`) before you write issuing code.

- **Source-agnostic time.** Issue the archive's own time values together with a declared `TIMESYS` (`timeorigin`, `timescale`, `refposition`). Do not shift the values to a mission convention; where an archive convention is converted (TESS BTJD to MJD), the provider note says so and the origin is declared. Do not leave a time column without a declared origin.
- **Units.** Keep the archive's unit text. A unit that VOUnits does not support is issued as given (and only warns); never drop or rewrite it silently. Electrons per second are issued as `count/s` (VOUnits 1.1 has no electron).
- **Build the VOTable with `volightcurve.write_vo_lightcurve`** (astropy table, one `PhotDM` per calibration, `table_params` for archive items). Do not hand-write VOTable XML. A provider that only patches the archive's own product may keep its patching code.

## Fetch

`fetch_lightcurve` returns enriched bytes. Keep every science photometry
column the archive supplied; attach PhotCal per column. Do not write VOTables
to disk for debugging.

## Tests

Add regressions under `tests/` that import `lc_discovery` only. Do not load files from `/tmp`. Mock remote calls; mark live ones `@pytest.mark.integration`.

## Local product cache

If the mission keeps a local copy of archive products, set
`supports_force_refresh=True` and `supports_cache_purge=True`, override
`purge_cached_product(lc_key)` (delete the one product, return whether a file
was deleted), and make `fetch_lightcurve(force_refresh=True)` discard that
product first. Document the cache in `docs/providers/<mission_id>.md`.

## Behaviour

Fail fast. No silent photcal defaults. Discuss before coding unless the developer ordered implementation.
