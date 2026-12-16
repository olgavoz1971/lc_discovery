"""Synchronous TAP query execution via pyvo."""

from __future__ import annotations

import logging

from astropy.table import Table

from lc_discovery.errors import (
    ProviderQueryRejectedError,
    ProviderResponseFormatError,
    ProviderUnavailableError,
)
from lc_discovery.tap.dialect import TapQueryDialect

logger = logging.getLogger(__name__)


def run_tap_sync_query(
    tap_url: str,
    adql: str,
    *,
    dialect: TapQueryDialect | str,
    maxrec: int | None = None,
) -> Table:
    """Runs a synchronous TAP query and returns the result table.

    Args:
        tap_url (str): TAP service base URL.
        adql (str): Complete ADQL query string.
        dialect (TapQueryDialect or str): TAP ``LANG`` value (e.g. ``ADQL-2.1``).
        maxrec (int, optional): Row limit to ask for. Needed where the service's default
            limit is smaller than the expected result.

    Returns:
        astropy.table.Table: Query result (possibly empty).

    Raises:
        ValueError: When pyvo is unavailable, the arguments are empty, or
            the failure does not match a more specific case below.
        ProviderQueryRejectedError: The service rejected the query itself
            (bad ADQL, or a table/column this package assumes exists no
            longer does) - a maintainer needs to update the provider.
        ProviderResponseFormatError: The service answered, but not with a
            parseable VOTable (for example a maintenance page served with
            an HTTP 200 status).
        ProviderUnavailableError: The service did not answer correctly:
            an HTTP error, a job timeout, or a rate limit. Not a bug in
            this package; retrying later is the right response.
    """
    if not tap_url or not str(tap_url).strip():
        raise ValueError("TAP URL is empty.")
    if not adql or not str(adql).strip():
        raise ValueError("ADQL query is empty.")

    language = dialect.value if isinstance(dialect, TapQueryDialect) else str(dialect)
    logger.info(
        "TAP ADQL query tap_url=%s dialect=%s adql=%s",
        tap_url,
        language,
        adql.strip(),
    )

    try:
        import pyvo
        from pyvo.dal.exceptions import DALAccessError, DALFormatError, DALQueryError
    except ImportError as exc:
        raise ValueError("pyvo is required for TAP provider queries.") from exc

    try:
        service = pyvo.dal.TAPService(tap_url)
        limit = {} if maxrec is None else {"maxrec": maxrec}
        result = service.run_sync(adql, language=language, **limit)
        table = result.to_table()
        logger.info(
            "TAP sync query tap_url=%s dialect=%s rows=%s",
            tap_url,
            language,
            len(table),
        )
        return table
    except ValueError:
        raise
    except Exception as exc:
        logger.warning(
            "TAP query failed tap_url=%s dialect=%s: %s",
            tap_url,
            language,
            exc,
        )
        # pyvo implements the IVOA DAL error conventions: DALQueryError means
        # the service understood the request and rejected the query itself
        # (our schema assumption is stale); DALFormatError means it answered
        # with something that isn't a parseable VOTable; any other
        # DALAccessError (DALServiceError, DALJobTimeoutError,
        # DALRateLimitError, ...) means the service itself did not answer
        # correctly. See docs/mission_lightcurve_providers.md section 10.
        if isinstance(exc, DALQueryError):
            raise ProviderQueryRejectedError(
                f"TAP query rejected by {tap_url}: {exc}",
                url=tap_url,
                cause=exc,
            ) from exc
        if isinstance(exc, DALFormatError):
            raise ProviderResponseFormatError(
                f"TAP response from {tap_url} was not a usable VOTable: {exc}",
                url=tap_url,
                cause=exc,
            ) from exc
        if isinstance(exc, DALAccessError):
            raise ProviderUnavailableError(
                f"TAP service at {tap_url} did not answer: {exc}",
                url=tap_url,
                cause=exc,
            ) from exc
        raise ValueError(f"TAP query failed against {tap_url}: {exc}") from exc
