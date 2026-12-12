"""FastAPI application for HelixTrace."""

from __future__ import annotations

import asyncio
import time
from pathlib import Path
from typing import Literal

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from .engine import (
    FetchError,
    PredictionError,
    SequenceError,
    analyze_sequence,
    analyze_structure_text,
    fetch_entry,
    predict_structure,
    prediction_config,
)

BASE_DIR = Path(__file__).resolve().parent
STATIC_DIR = BASE_DIR / "static"
SAMPLE_PATH = BASE_DIR.parent / "sample_data" / "1bna.pdb"
MAX_UPLOAD_BYTES = 30 * 1024 * 1024

app = FastAPI(
    title="HelixTrace",
    description=(
        "DNA, RNA and protein structural-alphabet explorer plus a "
        "DNA → mRNA → peptide → ESMFold central-dogma workflow."
    ),
    version="2.1.0",
)

app.mount("/static", StaticFiles(directory=STATIC_DIR), name="static")


class SequenceRequest(BaseModel):
    dna: str = Field(min_length=1, max_length=40_000)
    strand: Literal["coding", "template"] = "coding"
    frame: int = Field(default=1, ge=1, le=3)
    stop_at_stop: bool = True
    name: str | None = Field(default=None, max_length=120)


class PredictRequest(BaseModel):
    sequence: str = Field(min_length=1, max_length=10_000)
    name: str | None = Field(default=None, max_length=120)


@app.get("/", include_in_schema=False)
async def index() -> FileResponse:
    return FileResponse(STATIC_DIR / "index.html")


@app.get("/api/health")
async def health() -> dict:
    return {"status": "ok", "service": "helixtrace", "version": "2.1.0"}


@app.get("/api/sample")
async def sample() -> dict:
    """Analyze the bundled 1BNA dodecamer (works offline)."""
    if not SAMPLE_PATH.exists():
        raise HTTPException(status_code=404, detail="Bundled sample is missing.")
    started = time.perf_counter()
    text = SAMPLE_PATH.read_text(encoding="utf-8", errors="replace")
    result = _analyze(text, source_label="1BNA (bundled sample)", hint="1BNA")
    result["elapsed_ms"] = round((time.perf_counter() - started) * 1000, 1)
    return result


@app.post("/api/analyze")
async def analyze(
    file: UploadFile | None = File(default=None),
    pdb_id: str | None = Form(default=None),
    text: str | None = Form(default=None),
) -> dict:
    started = time.perf_counter()

    if pdb_id and pdb_id.strip():
        try:
            content, fmt = fetch_entry(pdb_id)
        except FetchError as error:
            raise HTTPException(status_code=400, detail=str(error)) from error
        result = _analyze(content, fmt=fmt, hint=pdb_id.strip().upper())
    elif file is not None:
        payload = await file.read()
        if not payload:
            raise HTTPException(status_code=400, detail="The uploaded file is empty.")
        if len(payload) > MAX_UPLOAD_BYTES:
            raise HTTPException(
                status_code=413,
                detail="That file is larger than the 30 MB limit.",
            )
        content = payload.decode("utf-8", "replace")
        filename = Path(file.filename or "structure").name
        hint = Path(filename).stem
        result = _analyze(content, source_label=filename, hint=hint)
    elif text and text.strip():
        result = _analyze(text, source_label="pasted structure")
    else:
        raise HTTPException(
            status_code=400,
            detail="Provide a PDB ID, a structure file, or pasted coordinates.",
        )

    result["elapsed_ms"] = round((time.perf_counter() - started) * 1000, 1)
    return result


@app.post("/api/sequence")
async def sequence_endpoint(payload: SequenceRequest) -> dict:
    started = time.perf_counter()
    try:
        result = analyze_sequence(
            payload.dna,
            strand=payload.strand,
            frame=payload.frame,
            stop_at_stop=payload.stop_at_stop,
        )
    except SequenceError as error:
        raise HTTPException(status_code=400, detail=str(error)) from error

    result["name"] = payload.name or "Untitled DNA sequence"
    result["elapsed_ms"] = round((time.perf_counter() - started) * 1000, 1)
    return result


@app.get("/api/predict/config")
async def predict_config() -> dict:
    return prediction_config()


@app.post("/api/predict")
async def predict_endpoint(payload: PredictRequest) -> dict:
    started = time.perf_counter()
    try:
        result = await asyncio.to_thread(
            predict_structure, payload.sequence
        )
    except PredictionError as error:
        raise HTTPException(
            status_code=error.status_code, detail=str(error)
        ) from error

    result["name"] = payload.name or "peptide"
    result["elapsed_ms"] = round((time.perf_counter() - started) * 1000, 1)
    return result


def _analyze(
    content: str,
    fmt: str | None = None,
    source_label: str | None = None,
    hint: str = "",
) -> dict:
    try:
        return analyze_structure_text(
            content, fmt=fmt, source_label=source_label, pdb_id_hint=hint
        )
    except ValueError as error:
        raise HTTPException(status_code=400, detail=str(error)) from error
