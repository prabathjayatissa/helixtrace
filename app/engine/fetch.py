"""Fetch structures from RCSB PDB."""

from __future__ import annotations

import re
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

from .net import ssl_context

DOWNLOAD_URL = "https://files.rcsb.org/download/{entry_id}.{ext}"
USER_AGENT = "HelixTrace/2.0 (DNA 3DI explorer)"


class FetchError(Exception):
    """A friendly error for problems talking to RCSB."""


def _normalize(entry_id: str) -> str:
    candidate = re.sub(r"^pdb[:_\s-]*", "", entry_id.strip(), flags=re.IGNORECASE)
    candidate = candidate.upper()
    if not re.fullmatch(r"[0-9A-Z]{4}", candidate):
        raise FetchError(
            "PDB identifiers are four characters, like 1BNA or 4Z6C."
        )
    return candidate


def fetch_entry(entry_id: str, timeout: float = 25.0) -> tuple[str, str]:
    """Download a structure from RCSB.

    Tries the legacy PDB format first and falls back to mmCIF, which is the
    only format RCSB offers for very large entries.
    """
    entry_id = _normalize(entry_id)
    last_error: str | None = None
    context = ssl_context()

    for ext, fmt in (("pdb", "pdb"), ("cif", "cif")):
        url = DOWNLOAD_URL.format(entry_id=entry_id, ext=ext)
        request = Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urlopen(request, timeout=timeout, context=context) as response:
                data = response.read()
        except HTTPError as error:
            if error.code == 404:
                last_error = f"RCSB has no {ext.upper()} download for {entry_id}."
                continue
            raise FetchError(
                f"RCSB returned HTTP {error.code} while fetching {entry_id}."
            ) from error
        except URLError as error:
            raise FetchError(
                "Could not reach RCSB PDB. Check your connection, or upload a "
                "local .pdb/.cif file instead."
            ) from error
        except TimeoutError as error:
            raise FetchError(
                f"RCSB did not respond in time for {entry_id}. Try again or "
                "upload a local file."
            ) from error

        if data:
            return data.decode("utf-8", "replace"), fmt

    raise FetchError(last_error or f"Could not download {entry_id} from RCSB.")
