"""Typed failures this package raises, layered under ``ValueError``.

See docs/mission_lightcurve_providers.md section 10: failures are
``ValueError`` and the message is the interface a caller shows as is. Every
exception here is still a ``ValueError``, so existing ``except ValueError``
callers are unaffected by this module. Catch one of the subclasses instead
only where the distinction changes what the caller should do: retry later,
report a bug to this package's maintainer, or inspect an unexpected
response.
"""

from __future__ import annotations


class LcDiscoveryError(ValueError):
    """Base class for failures this package classifies, not a raw passthrough.

    Attributes:
        url (str): Service URL involved in the failed call.
        cause (Exception or None): Underlying exception that triggered this
            one. Also set as ``__cause__`` by the usual ``raise ... from exc``.
    """

    def __init__(self, message: str, *, url: str, cause: Exception | None = None) -> None:
        """Initialises the error with its message and classification context.

        Args:
            message (str): Human-readable failure description; this is the
                text a caller shows as is.
            url (str): Service URL involved in the failed call.
            cause (Exception, optional): Underlying exception.
        """
        super().__init__(message)
        self.url = url
        self.cause = cause


class ProviderUnavailableError(LcDiscoveryError):
    """The service did not answer correctly: HTTP error, timeout, or rate limit.

    Not a bug in this package or its caller's query. Retrying later, or
    asking the same question once the service is reachable again, is the
    right response.
    """


class ProviderQueryRejectedError(LcDiscoveryError):
    """The service understood the request and rejected the query itself.

    Typically a stale schema assumption in this package (a renamed or
    removed table or column) or malformed ADQL. Retrying will not help; a
    maintainer needs to update the provider.
    """


class ProviderResponseFormatError(LcDiscoveryError):
    """The service answered, but not with a response this package can parse.

    For example an HTML maintenance page served with an HTTP 200 status
    instead of a VOTable.
    """


class CredentialsMissingError(LcDiscoveryError):
    """The service needs a user account and the caller gave no credentials.

    The message names what is missing: the environment variable, or the part of the
    login that was given with the call. Retrying without it will not help.
    """


class CredentialsRejectedError(LcDiscoveryError):
    """The service refused the caller's credentials (wrong, expired or banned)."""


class ResultNotReadyError(ValueError):
    """The result of a forced photometry task was asked for before it was finished.

    Not a failure of the task: ask for the status again later.
    """
