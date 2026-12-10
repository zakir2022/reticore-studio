# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP routes for the Methods paragraph panel.

* ``POST /api/methods/read``: upload input and output files; returns the
  settings found in them.
* ``POST /api/methods/read-text``: the same for files the window already has
  as text (the job the Calculation tab writes), with optional hints.
* ``POST /api/methods/write``: settings in, paragraph, reference list, BibTeX
  and RIS out.
* ``GET /api/methods/library``: the whole reference library.
"""

from __future__ import annotations

from fastapi import APIRouter, File, HTTPException, UploadFile
from pydantic import BaseModel, Field

from .. import __version__
from . import references as refs
from .detect import detect_files
from .writer import write_methods

#: Large outputs: the settings are near the top, so read at most this much of each file.
MAX_BYTES = 4_000_000
STYLES = ("numeric", "authoryear", "latex")


class TextFiles(BaseModel):
    files: dict[str, str]
    hints: dict = Field(default_factory=dict)


class WriteRequest(BaseModel):
    settings: dict
    style: str = "numeric"
    studio: bool = True
    ase: bool = False


def _cut(text: str) -> str:
    """Keep the head and the tail of a very long output (version at the top, final settings at the end)."""
    if len(text) <= MAX_BYTES:
        return text
    half = MAX_BYTES // 2
    return text[:half] + "\n" + text[-half:]


def make_router() -> APIRouter:
    r = APIRouter(prefix="/api/methods")

    @r.post("/read")
    async def read(files: list[UploadFile] = File(...)):
        texts = {}
        for f in files:
            data = await f.read()
            texts[f.filename or "file"] = _cut(data.decode(errors="replace"))
        found = detect_files(texts)
        if not any(found["files"].values()):
            raise HTTPException(
                400,
                "None of these files looks like a VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian or GAMESS input or output.",
            )
        return found

    @r.post("/read-text")
    def read_text(req: TextFiles):
        return detect_files({k: _cut(v) for k, v in req.files.items()}, req.hints)

    @r.post("/write")
    def write(req: WriteRequest):
        if req.style not in STYLES:
            raise HTTPException(400, f"Citation style must be one of {', '.join(STYLES)}")
        return write_methods(
            req.settings, style=req.style, studio=req.studio, ase=req.ase, studio_version=__version__
        )

    @r.get("/library")
    def library():
        return {
            "references": [
                {"key": k, "label": refs.short_label(k), "text": refs.plain(k), "doi": v.get("doi", "")}
                for k, v in refs.library().items()
            ]
        }

    return r
