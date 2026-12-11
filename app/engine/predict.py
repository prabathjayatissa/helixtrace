"""ESMFold structure prediction via Meta's public ESM Atlas endpoint.

The public service accepts a single protein sequence (up to 400 residues),
returns PDB text, requires no API key, and is rate limited.  When that service
is unavailable, HelixTrace falls back to a public Hugging Face ESMFold Space.
Predictions are cached on disk so repeated folds of the same peptide cost
nothing.
"""

from __future__ import annotations

import hashlib
import json
import os
import socket
import tempfile
import threading
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlparse
from urllib.request import Request, urlopen

from .net import ssl_context

ESMFOLD_URL = "https://api.esmatlas.com/foldSequence/v1/pdb/"
BACKEND_NAME = "ESMFold v1 · ESM Atlas"
SPACE_URL = os.environ.get(
    "HELIXTRACE_ESMFOLD_SPACE_URL",
    "https://foreversheikh-protein-folding-api.hf.space",
).rstrip("/")
SPACE_BACKEND_NAME = "ESMFold v1 · Hugging Face Space"
SPACE_FALLBACK_ENABLED = os.environ.get(
    "HELIXTRACE_ESMFOLD_FALLBACK", "1"
).strip().lower() not in {"0", "false", "no", "off"}
MAX_LENGTH = 400
MIN_LENGTH = 5
MAX_RESPONSE_BYTES = 25 * 1024 * 1024
STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
DEFAULT_CACHE_DIR = Path(__file__).resolve().parents[2] / "data" / "predictions"

# ESM Atlas is shared infrastructure; do not hammer it from one process.
_SEMAPHORE = threading.BoundedSemaphore(2)


class PredictionError(Exception):
    """A user-facing prediction failure with an HTTP status hint."""

    def __init__(self, message: str, status_code: int = 400) -> None:
        super().__init__(message)
        self.status_code = status_code


def normalize_protein(sequence: str) -> str:
    normalized = "".join(sequence.split()).upper()
    if not normalized:
        raise PredictionError("There is no peptide sequence to fold.")
    invalid = sorted(set(normalized) - STANDARD_AMINO_ACIDS)
    if invalid:
        raise PredictionError(
            "ESMFold accepts the 20 standard amino acids only; found "
            + ", ".join(repr(char) for char in invalid)
            + ". Translate a complete coding sequence first."
        )
    if len(normalized) < MIN_LENGTH:
        raise PredictionError(
            f"ESMFold needs at least {MIN_LENGTH} amino acids; this peptide "
            f"has {len(normalized)}."
        )
    if len(normalized) > MAX_LENGTH:
        raise PredictionError(
            f"ESMFold supports up to {MAX_LENGTH} amino acids; this peptide "
            f"has {len(normalized)}. Shorten the sequence or use a local "
            "folding backend."
        )
    return normalized


def mean_plddt(pdb: str) -> float | None:
    """Mean Cα pLDDT from ESMFold's B-factor column."""
    values: list[float] = []
    for line in pdb.splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[12:16].strip() != "CA":
            continue
        try:
            value = float(line[60:66])
        except ValueError:
            continue
        if 0.0 <= value <= 100.0:
            values.append(value)
    if not values:
        return None
    if max(values) <= 1.5:
        values = [value * 100 for value in values]
    return round(sum(values) / len(values), 1)


def _normalize_plddt_scale(pdb: str) -> str:
    """Some ESMFold wrappers write pLDDT as 0–1 instead of 0–100."""
    values: list[float] = []
    for line in pdb.splitlines():
        if not line.startswith("ATOM"):
            continue
        try:
            values.append(float(line[60:66]))
        except ValueError:
            continue
    if not values or not 0 < max(values) <= 1.5:
        return pdb

    lines = []
    for line in pdb.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            try:
                value = float(line[60:66])
                line = line[:60] + f"{value * 100:6.2f}" + line[66:]
            except ValueError:
                pass
        lines.append(line)
    return "\n".join(lines) + ("\n" if pdb.endswith("\n") else "")


def _fetch_esmfold(sequence: str, timeout: float) -> str:
    request = Request(
        ESMFOLD_URL,
        data=sequence.encode("utf-8"),
        headers={
            "Content-Type": "text/plain; charset=utf-8",
            "User-Agent": "HelixTrace/2.0 (peptide folding)",
        },
    )

    try:
        with urlopen(request, timeout=timeout, context=ssl_context()) as response:
            payload = response.read(MAX_RESPONSE_BYTES + 1)
    except HTTPError as error:
        body = ""
        try:
            body = error.read(400).decode("utf-8", "replace").strip()
        except Exception:
            pass
        if error.code == 429:
            raise PredictionError(
                "ESMFold is rate-limiting requests right now. Wait a moment "
                "and try again.",
                429,
            ) from error
        if error.code in (400, 413):
            detail = f" {body}" if body else ""
            raise PredictionError(
                f"ESMFold rejected this sequence.{detail}", 400
            ) from error
        if error.code == 504:
            raise PredictionError(
                "ESMFold timed out upstream. The public service may be busy; "
                "try again in a minute or use a shorter peptide.",
                504,
            ) from error
        raise PredictionError(
            f"ESMFold returned HTTP {error.code}. Try again later.", 502
        ) from error
    except (TimeoutError, socket.timeout) as error:
        raise PredictionError(
            "ESMFold took too long to respond. Try again or use a shorter "
            "peptide.",
            504,
        ) from error
    except URLError as error:
        reason = getattr(error, "reason", None)
        if isinstance(reason, (TimeoutError, socket.timeout)):
            raise PredictionError(
                "ESMFold took too long to respond. Try again or use a shorter "
                "peptide.",
                504,
            ) from error
        raise PredictionError(
            "Could not reach ESMFold. Check your connection and try again.",
            502,
        ) from error

    if len(payload) > MAX_RESPONSE_BYTES:
        raise PredictionError("ESMFold returned an unexpectedly large file.", 502)

    pdb = payload.decode("utf-8", "replace")
    if "ATOM" not in pdb:
        raise PredictionError(
            "ESMFold returned an empty or malformed structure. Try again.", 502
        )
    return pdb


def _parse_sse_complete(text: str) -> list | dict | None:
    """Return the payload of the final ``event: complete`` SSE block."""
    for block in text.split("\n\n"):
        event = ""
        data_lines: list[str] = []
        for line in block.splitlines():
            if line.startswith("event:"):
                event = line[6:].strip()
            elif line.startswith("data:"):
                data_lines.append(line[5:].strip())
        if event != "complete" or not data_lines:
            continue
        try:
            return json.loads("\n".join(data_lines))
        except json.JSONDecodeError:
            return None
    return None


def _is_safe_space_file(url: str | None) -> bool:
    """Only accept structure files served by the configured Space host."""
    parsed = urlparse(url or "")
    if parsed.scheme not in ("https", "http"):
        return False
    expected = urlparse(SPACE_URL).hostname
    return bool(expected) and parsed.hostname == expected


def _fetch_space(sequence: str, timeout: float) -> str:
    """Fold through a public Hugging Face Gradio Space as a fallback."""
    headers = {
        "Content-Type": "application/json",
        "User-Agent": "HelixTrace/2.0 (peptide folding fallback)",
    }
    start = Request(
        f"{SPACE_URL}/gradio_api/call/generate_structure",
        data=json.dumps({"data": [sequence, "Cartoon"]}).encode("utf-8"),
        headers=headers,
    )

    try:
        with urlopen(start, timeout=timeout, context=ssl_context()) as response:
            payload = response.read(MAX_RESPONSE_BYTES + 1)
    except HTTPError as error:
        raise PredictionError(
            f"The fallback ESMFold Space returned HTTP {error.code}.", 502
        ) from error
    except (TimeoutError, socket.timeout) as error:
        raise PredictionError(
            "The fallback ESMFold Space took too long to start.", 504
        ) from error
    except URLError as error:
        raise PredictionError(
            "Could not reach the fallback ESMFold Space.", 502
        ) from error

    if len(payload) > MAX_RESPONSE_BYTES:
        raise PredictionError("The fallback ESMFold Space returned too much data.", 502)
    try:
        event_id = json.loads(payload.decode("utf-8", "replace"))["event_id"]
    except (ValueError, KeyError, TypeError) as error:
        raise PredictionError(
            "The fallback ESMFold Space returned an unexpected response.", 502
        ) from error

    poll = Request(
        f"{SPACE_URL}/gradio_api/call/generate_structure/{event_id}",
        headers={"User-Agent": headers["User-Agent"]},
    )
    try:
        with urlopen(poll, timeout=timeout, context=ssl_context()) as response:
            stream = response.read(MAX_RESPONSE_BYTES + 1)
    except HTTPError as error:
        raise PredictionError(
            f"The fallback ESMFold Space returned HTTP {error.code}.", 502
        ) from error
    except (TimeoutError, socket.timeout) as error:
        raise PredictionError(
            "The fallback ESMFold Space timed out while folding the peptide.",
            504,
        ) from error
    except URLError as error:
        raise PredictionError(
            "Lost the connection to the fallback ESMFold Space.", 502
        ) from error

    if len(stream) > MAX_RESPONSE_BYTES:
        raise PredictionError("The fallback ESMFold Space returned too much data.", 502)
    data = _parse_sse_complete(stream.decode("utf-8", "replace"))
    if not isinstance(data, list) or not data or not isinstance(data[0], dict):
        raise PredictionError(
            "The fallback ESMFold Space did not return a structure.", 502
        )

    file_url = data[0].get("url")
    if not file_url and data[0].get("path"):
        file_url = f"{SPACE_URL}/gradio_api/file={data[0]['path']}"
    if not _is_safe_space_file(file_url):
        raise PredictionError(
            "The fallback ESMFold Space returned an unsafe file URL.", 502
        )

    try:
        with urlopen(
            Request(file_url, headers={"User-Agent": headers["User-Agent"]}),
            timeout=timeout,
            context=ssl_context(),
        ) as response:
            pdb_payload = response.read(MAX_RESPONSE_BYTES + 1)
    except HTTPError as error:
        raise PredictionError(
            f"Could not download the fallback prediction (HTTP {error.code}).",
            502,
        ) from error
    except (TimeoutError, socket.timeout) as error:
        raise PredictionError(
            "Downloading the fallback prediction timed out.", 504
        ) from error
    except URLError as error:
        raise PredictionError(
            "Could not download the fallback prediction.", 502
        ) from error

    if len(pdb_payload) > MAX_RESPONSE_BYTES:
        raise PredictionError("The fallback prediction file is too large.", 502)
    pdb = pdb_payload.decode("utf-8", "replace")
    if "ATOM" not in pdb:
        raise PredictionError(
            "The fallback ESMFold Space returned a malformed structure.", 502
        )
    return pdb


def _fetch_prediction(sequence: str, timeout: float) -> tuple[str, str]:
    """Try Meta's ESM Atlas first, then the public Hugging Face fallback.

    Validation and rate-limit errors are returned directly: only upstream
    outages (502/504) trigger the fallback.
    """
    try:
        return _fetch_esmfold(sequence, timeout), BACKEND_NAME
    except PredictionError as primary:
        if primary.status_code not in (502, 504):
            raise
        primary_error = primary

    if not SPACE_FALLBACK_ENABLED:
        raise primary_error

    try:
        pdb = _fetch_space(sequence, max(timeout, 180.0))
    except PredictionError as fallback:
        raise PredictionError(
            f"{primary_error} The fallback Hugging Face Space also failed: "
            f"{fallback}",
            primary_error.status_code,
        ) from fallback
    return pdb, SPACE_BACKEND_NAME


def _atomic_write(path: Path, text: str) -> None:
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    ) as handle:
        handle.write(text)
        temporary = Path(handle.name)
    temporary.replace(path)


def _read_metadata(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}


def predict_structure(
    sequence: str,
    cache_dir: Path | str | None = None,
    timeout: float = 90.0,
) -> dict:
    normalized = normalize_protein(sequence)
    started = time.perf_counter()
    cache = Path(cache_dir) if cache_dir is not None else DEFAULT_CACHE_DIR
    cache.mkdir(parents=True, exist_ok=True)

    key = hashlib.sha256(normalized.encode("utf-8")).hexdigest()
    pdb_path = cache / f"{key}.pdb"
    meta_path = cache / f"{key}.json"

    def cached_result() -> dict:
        pdb = pdb_path.read_text(encoding="utf-8")
        meta = _read_metadata(meta_path)
        return {
            "pdb": pdb,
            "sequence": normalized,
            "length": len(normalized),
            "mean_plddt": meta.get("mean_plddt", mean_plddt(pdb)),
            "backend": meta.get("backend", BACKEND_NAME),
            "cached": True,
            "elapsed_ms": round((time.perf_counter() - started) * 1000, 1),
            "created_at": meta.get("created_at"),
            "max_length": MAX_LENGTH,
            "cache_key": key,
        }

    if pdb_path.exists():
        return cached_result()

    with _SEMAPHORE:
        if pdb_path.exists():
            return cached_result()

        pdb, backend = _fetch_prediction(normalized, timeout)
        pdb = _normalize_plddt_scale(pdb)
        confidence = mean_plddt(pdb)
        created_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
        metadata = {
            "sequence": normalized,
            "length": len(normalized),
            "mean_plddt": confidence,
            "backend": backend,
            "created_at": created_at,
        }
        _atomic_write(pdb_path, pdb)
        _atomic_write(meta_path, json.dumps(metadata, indent=2))

    return {
        "pdb": pdb,
        "sequence": normalized,
        "length": len(normalized),
        "mean_plddt": confidence,
        "backend": backend,
        "cached": False,
        "elapsed_ms": round((time.perf_counter() - started) * 1000, 1),
        "created_at": created_at,
        "max_length": MAX_LENGTH,
        "cache_key": key,
    }


def prediction_config() -> dict:
    return {
        "backend": BACKEND_NAME,
        "fallback_backend": SPACE_BACKEND_NAME,
        "max_length": MAX_LENGTH,
        "min_length": MIN_LENGTH,
        "privacy": (
            "Prediction sends the peptide sequence to Meta's public ESM Atlas "
            "service. If that service is unavailable, HelixTrace falls back to "
            "a public Hugging Face ESMFold Space. Do not submit confidential "
            "sequences."
        ),
    }
