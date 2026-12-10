"""Disk cache of raw ``api.delim`` answers.

Search stores the answer for one star and time window; fetch reads it, so the server is asked
once. When fetch finds no star file it downloads only the key's band (server-side filter) and
stores that answer in a band file. The files are the unchanged answer text.
"""

from __future__ import annotations

import hashlib
import logging
import re
import threading
from pathlib import Path

from lc_discovery.providers.aavso_aid import config

logger = logging.getLogger(__name__)

_LOCK = threading.Lock()


def _safe(text: str) -> str:
    """Makes a file-name part from free text (letters, digits, ``.``, ``_``, ``-``).

    Args:
        text (str): Any text.

    Returns:
        str: Safe text; a short hash is added when characters were replaced.
    """
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", text)
    if safe != text:
        safe = f"{safe}_{hashlib.sha256(text.encode('utf-8')).hexdigest()[:8]}"
    return safe


def _window_part(fromjd: float | None, tojd: float | None) -> str:
    """Returns the file-name part of a time window.

    Args:
        fromjd (float, optional): First Julian Date.
        tojd (float, optional): Last Julian Date.

    Returns:
        str: For example ``all_all`` or ``2459945.5_2460310.5``.
    """
    first = "all" if fromjd is None else repr(float(fromjd))
    last = "all" if tojd is None else repr(float(tojd))
    return f"{first}_{last}"


def path_for(
    auid: str,
    fromjd: float | None,
    tojd: float | None,
    band: str | None = None,
) -> Path:
    """Returns the cache file path of one answer.

    Args:
        auid (str): AAVSO Unique Identifier.
        fromjd (float, optional): First Julian Date of the request.
        tojd (float, optional): Last Julian Date of the request.
        band (str, optional): Band of a band-filtered request; ``None`` for the whole star.

    Returns:
        pathlib.Path: File path (the directory is not created here).
    """
    name = f"{_safe(auid)}__{_window_part(fromjd, tojd)}"
    if band is not None:
        name += f"__band_{_safe(band)}"
    return config.CACHE_DIR / f"{name}.txt"


def store(path: Path, text: str) -> None:
    """Writes one answer to the cache.

    Args:
        path (pathlib.Path): Target file from ``path_for``.
        text (str): Answer text.
    """
    with _LOCK:
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_suffix(".part")
        temporary.write_text(text, encoding="utf-8")
        temporary.replace(path)
    logger.debug("%s cached %s bytes at %s", config.DISPLAY_NAME, len(text), path)


def load(path: Path) -> str | None:
    """Reads one cached answer.

    Args:
        path (pathlib.Path): File from ``path_for``.

    Returns:
        str or None: The text, or ``None`` when the file does not exist.
    """
    if not path.is_file():
        return None
    return path.read_text(encoding="utf-8")


def remove(*paths: Path) -> bool:
    """Deletes cached answers.

    Args:
        *paths (pathlib.Path): Files from ``path_for``.

    Returns:
        bool: True when at least one file was deleted.
    """
    removed = False
    with _LOCK:
        for path in paths:
            if path.is_file():
                path.unlink()
                removed = True
    return removed
