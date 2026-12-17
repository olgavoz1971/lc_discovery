# Forced photometry on request

Some surveys have no catalogue of light curves. They measure their images at
the position you send, and the answer comes after minutes or hours. Search and
`fetch` do not fit this, so these services have their own calls and their own
list. Services are not missions: `list_missions` does not show them.

| Service | `service_id` | Account |
| --- | --- | --- |
| [ATLAS](providers/atlas.md) | `atlas` | yes |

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
| `list_services()` | The services, their options, and whether you need an account. |
| `submit(service_id, position, *, time_start_mjd=None, time_end_mjd=None, **options)` | Sends one request for all filters and returns a ticket. Without time limits it asks for the whole history. |
| `status(ticket)` | Asks once for the state: `waiting`, `running`, `finished`, `failed`, or `unknown` (the service does not know the task). It does not wait. |
| `result(ticket)` | One calibrated VOTable per filter that has points, and `notes`, for example which filter has none. Raises `ResultNotReadyError` when it is too early. |
| `delete(ticket)` | Deletes the task at the service, if the service allows it. Nothing is deleted unless you call this. |

## Rules

- **Nothing is stored here.** Keep the ticket. It is a text with the task
  number and your request, so the issued files can say what was asked for.
- **The position is sent exactly as given.** The proper motion in right
  ascension includes the cos(Dec) factor, as in Gaia. A proper motion needs the
  epoch of the position.
- **Required options have no default.** `submit` stops and lists the choices.
- **Your own account.** A service with `requires_credentials` reads your token
  from the environment variable `credentials_env`. The token is never in a
  ticket, a file or a message. A public application hides such services.

## Adding a service

Subclass `ForcedPhotometryService` (`src/lc_discovery/forced_photometry/base.py`),
set its attributes, write `submit_request`, `task_status`, `task_result` and, if
the service allows it, `delete_task`, and add it to `SERVICES` in `registry.py`.
The issued VOTables follow [schema.md](schema.md), like those of the missions.

- The task id must not be a URL: build the address in the plugin, so that a
  changed ticket cannot send the token to another server.
- Always send a start time when the caller gives none, if the service has its
  own shorter default.
- Use `CredentialsRejectedError` for a refused token and
  `ProviderUnavailableError` for a service that does not answer or asks to wait.
