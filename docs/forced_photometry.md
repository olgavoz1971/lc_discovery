# Forced photometry on request

Some surveys have no catalogue of light curves. They measure their images at
the position you send, and the answer comes after minutes or hours. Search and
`fetch` do not fit this, so these services have their own calls and their own
list. Services are not missions: `list_missions` does not show them.

| Service | `service_id` | Account |
| --- | --- | --- |
| [ATLAS](providers/atlas.md) | `atlas` | yes |
| [ZTF](providers/ztf_forced_photometry.md) | `ztf` | yes |

## Calls

```python
from lc_discovery import forced_photometry as fp

position = fp.ForcedPosition(
    203.7309715405677, 26.45009241444971,   # ICRS, degrees
    epoch=2017.5,                           # Julian year
    pm_ra_masyr=-5.9534, pm_dec_masyr=-3.7339,
    object_name="BT Com",
    origin="Gaia DR4, source_id 1448549399286282880",
)
ticket = fp.submit("atlas", position, image_type="reduced")   # keep this text

fp.status(ticket).state                               # later
for curve in fp.result(ticket).light_curves:
    open(f"{curve.filter_name}.vot", "wb").write(curve.votable)
```

| Call | What it does |
| --- | --- |
| `list_services()` | The services, their options, whether you need an account, and their `coverage` (sky, time and spectrum, as for the missions; a part is `None` when unknown). |
| `submit(service_id, position, *, time_start_mjd=None, time_end_mjd=None, credentials=None, **options)` | Sends one request for all filters and returns a ticket. Without time limits it asks for the whole history. |
| `status(ticket)` | Asks once for the state: `waiting`, `running`, `finished`, `failed`, or `unknown` (the service does not know the task). It does not wait. |
| `result(ticket)` | One calibrated VOTable per filter that has points, and `notes`, for example which filter has none. Raises `ResultNotReadyError` when it is too early. |
| `delete(ticket)` | Deletes the task at the service, if the service allows it. Nothing is deleted unless you call this. |

## Rules

- **Nothing is stored here.** Keep the ticket. It is a text with the task
  number and your request, so the issued files can say what was asked for.
- **The position is sent exactly as given**, except by ZTF, which applies no proper motion: there it is moved to the
  middle of the requested time ([ztf_forced_photometry.md](providers/ztf_forced_photometry.md)). The proper motion in right
  ascension includes the cos(Dec) factor, as in Gaia. A proper motion needs the
  epoch of the position.
- **Required options have no default.** `submit` stops and lists the choices.
- **Your own account.** See the next section.

## Login

A service with `requires_credentials` needs your own account. There are two ways to give the login:

| | For | How |
| --- | --- | --- |
| Environment variables | your own computer | set them once; the calls need nothing more |
| `credentials={...}` in the call | an application for several people, or a script that keeps the login elsewhere | give it to `submit`, `status`, `result` and `delete` |

```python
fp.status(ticket, credentials={"token": token})
```

`list_services()` says what a login consists of. Each entry of `credential_fields` has:

| Attribute | Meaning |
| --- | --- |
| `name` | the key in `credentials` |
| `label` | a text for an input field |
| `secret` | hide the value while it is typed |
| `env` | the environment variable |

- **When `credentials` is given, the environment variables are never read**, also when it is empty or incomplete: that
  is an error. So an application must always give it. Otherwise a visitor without a login would use the account
  of the server.
- The login is used for one call and kept nowhere. It is never in a ticket, a file or a message.
- The same ticket works in an application and on your own computer, with the login of the same account.

## The position from Gaia DR4

A request needs a precise position and proper motion. `lc_discovery.forced_photometry.gaia_position` finds them in
Gaia DR4. It returns candidates and **never chooses a star**: you take one row.

```python
from lc_discovery.forced_photometry import gaia_position as gp

found = gp.candidates_by_position(270.89, -30.03, 5.0, magnitude_range=(14, 16))
print(found, found.meta["notes"])
position = gp.forced_position(found[0], "my star")
ticket = fp.submit("atlas", position, image_type="reduced")
```

| You have | Call | How the star is found |
| --- | --- | --- |
| an answer of Simbad | `candidates_for_simbad(answer, radius_arcsec)` | by its Gaia DR4 or DR3 id; without one, around the position |
| a record of VSX | `candidates_for_vsx(star, radius_arcsec)` | by a Gaia id, if that is the name of the star; otherwise around the position |
| a Gaia id | `candidates_by_source_id(source_id, release=3)` | a DR3 id is translated with `gaiadr4.dr3_neighbourhood`; all matches are shown |
| a position | `candidates_by_position(ra, dec, radius_arcsec)` | all stars in the radius, at most 60 arcsec |

The package does not ask Simbad itself. `scripts/gaia_position.py` does it all from a name (extra `scripts`):

```bash
python scripts/gaia_position.py --server simbad.idia.ac.za name "BT Com"
```

The order, starting from a name:

1. Simbad gives a Gaia **DR4** id: it is used directly. Simbad has no DR4 ids yet (2026-12-17).
2. Simbad gives a Gaia **DR3** id: it is translated to DR4.
3. Simbad knows the name but gives no such id: position and magnitude of Simbad.
4. Only VSX knows the name: a Gaia id if that is the name of the star there, otherwise position and magnitude range of
   VSX.

When an id is not found in Gaia DR4, the next way is tried. The notes of the result say which way was used. When
Simbad does not answer, the script stops; it does not go on to VSX.

**The nearest star is often the wrong one.** Within 5 arcsec of a position in Baade's Window Gaia DR4 has 124 stars;
only one of them has G between 14 and 16 (2026-12-17). So use the magnitude:

- **`magnitude_range`** is your own choice. Other stars are removed, and a note says how many.
- **A hint** comes from Simbad or VSX. It removes nothing: stars that fit within 1 mag come first, with
  `fits_hint` true. It can be wrong, because it is often in another band. For Barnard's star VSX has V = 9.55 and Gaia
  G = 8.23, so the right star does not fit.

**Look at `neighbours`** before you send the request: the number of other Gaia stars within 6 arcsec, of any
magnitude. Their light can be mixed into the measurement.

**Epochs.** `ra` and `dec` are at 2017.5. Give `centre_epoch=2000.0` for a J2000 position, or a fast star is not
found: Barnard's star has moved by 182 arcsec since 2000. Simbad and VSX positions are taken as J2000.

## Adding a service

Subclass `ForcedPhotometryService` (`src/lc_discovery/forced_photometry/base.py`),
set its attributes, write `submit_request`, `task_status`, `task_result` and, if
the service allows it, `delete_task`, and add it to `SERVICES` in `registry.py`.
The issued VOTables follow [schema.md](schema.md), like those of the missions.

- `task_status`, `task_result` and `delete_task` get the whole ticket. A service that gives no task
  number returns `None` from `submit_request`, and its plugin finds the task by the request and its time.
- Set `coverage` (a `MissionCoverage`, see [adding_a_lightcurve_provider.md](adding_a_lightcurve_provider.md), section
  2.3), with the source of every value in a comment. A value without a source is `None`.
- Declare the parts of the login in `credential_fields`. Every method gets the login as an argument. Never keep it in
  the plugin object: one object serves all callers.
- When credentials are part of an address, keep that address out of messages and logs.
- The task id must not be a URL: build the address in the plugin, so that a
  changed ticket cannot send the token to another server.
- Always send a start time when the caller gives none, if the service has its
  own shorter default.
- Use `CredentialsRejectedError` for a refused token and
  `ProviderUnavailableError` for a service that does not answer or asks to wait.
