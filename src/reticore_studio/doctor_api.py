# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP routes for the error doctor (see ``reticore_studio.doctor``)."""

from __future__ import annotations

from fastapi import APIRouter, File, HTTPException, UploadFile

from . import doctor

#: Outputs can be huge (a long OUTCAR); the doctor needs the start (echoed input,
#: settings) and the end (the error). Keep both and drop the middle.
MAX_BYTES = 64 * 1024 * 1024
HEAD, TAIL = 8 * 1024 * 1024, 48 * 1024 * 1024


def _text(data: bytes) -> str:
    if len(data) > MAX_BYTES:
        data = data[:HEAD] + b"\n[... middle of the file skipped by the error doctor ...]\n" + data[-TAIL:]
    return data.decode("utf-8", errors="replace").replace("\r\n", "\n")


def make_router() -> APIRouter:
    r = APIRouter(prefix="/api/doctor")

    @r.post("")
    async def diagnose(output: UploadFile = File(...), inputs: list[UploadFile] = File(default=[])):
        out = _text(await output.read())
        ins = [(f.filename or "input", _text(await f.read())) for f in inputs]
        return doctor.diagnose(out, output.filename or "output", ins)

    @r.get("/examples")
    def examples():
        return doctor.examples()

    @r.get("/example/{name}")
    def example(name: str):
        try:
            ex = doctor.example(name)
        except KeyError:
            raise HTTPException(404, f"No example called {name}")
        res = doctor.diagnose(ex["output"], ex["output_name"], [(i["name"], i["text"]) for i in ex["inputs"]])
        res["example"] = {"output_name": ex["output_name"], "inputs": [i["name"] for i in ex["inputs"]]}
        return res

    @r.get("/sources")
    def sources():
        return {"sources": [{"key": k, "title": t, "url": u} for k, (t, u) in doctor.SOURCES.items()],
                "rules": doctor.all_rules()}

    return r
