# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP routes for the Figures panel in the Results tab."""

from __future__ import annotations

import base64
import csv
import io
import math
from typing import Any

import numpy as np
from fastapi import APIRouter, File, HTTPException, UploadFile
from pydantic import BaseModel, Field

from . import plots, readers, style

MAX_UPLOAD = 300 * 1024 * 1024


class RenderRequest(BaseModel):
    kind: str
    data: dict[str, Any]
    options: dict[str, Any] = Field(default_factory=dict)
    style: dict[str, Any] = Field(default_factory=dict)
    format: str = "svg"
    name: str = "figure"


class FedFigureRequest(BaseModel):
    pathway: str
    energies: dict[str, float]
    gas: dict[str, float] = Field(default_factory=dict)
    U: float = 0.0
    pH: float = 0.0
    corrections: dict[str, float] = Field(default_factory=dict)
    at_limiting: bool = True


def to_csv(table: dict) -> bytes:
    cols = list(table)
    vals = [list(np.asarray(v).tolist()) if not isinstance(v, list) else v for v in table.values()]
    n = max((len(v) for v in vals), default=0)
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(cols)
    for i in range(n):
        row = []
        for v in vals:
            x = v[i] if i < len(v) else ""
            if isinstance(x, float):
                x = "" if math.isnan(x) else f"{x:.6g}"
            row.append(x)
        w.writerow(row)
    return buf.getvalue().encode()


def render(req: RenderRequest) -> dict:
    if req.kind not in plots.PLOTS:
        raise ValueError(f"unknown figure kind {req.kind!r}")
    st = style.FigureStyle.from_dict(req.style)
    fig, table, notes = plots.PLOTS[req.kind](req.data, req.options, st)
    fmt = req.format.lower()
    safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in req.name) or "figure"
    if fmt == "csv":
        import matplotlib.pyplot as plt

        plt.close(fig)
        data, mime = to_csv(table), "text/csv"
    else:
        data = style.export(fig, fmt, st.dpi)
        fmt = "tiff" if fmt == "tif" else fmt
        mime = style.FORMATS[fmt]
    w, h = st.size_mm()
    return {
        "filename": f"{safe}.{'tif' if fmt == 'tiff' else fmt}",
        "mime": mime,
        "content_b64": base64.b64encode(data).decode(),
        "notes": notes,
        "warnings": st.warnings(),
        "font": style.resolve_font(st.font),
        "size_mm": [round(w, 1), round(h, 1)],
    }


def make_router() -> APIRouter:
    r = APIRouter()

    @r.get("/api/figure/options")
    def options():
        return {**style.options(), "kinds": plots.KINDS}

    @r.post("/api/figure/read")
    async def read(files: list[UploadFile] = File(...)):
        ups = []
        total = 0
        for f in files:
            data = await f.read()
            total += len(data)
            if total > MAX_UPLOAD:
                raise HTTPException(413, "These files are too large (300 MB in total at most).")
            ups.append(readers.Upload(f.filename or "file", data))
        try:
            out = readers.read_files(ups)
            dos = out["datasets"].get("dos")
            if dos is not None:
                dos["default_projections"] = plots.default_projections(dos.get("pdos") or {})
            return out
        except Exception as exc:  # noqa: BLE001
            raise HTTPException(400, f"Could not read the files: {exc}") from exc

    @r.post("/api/figure/render")
    def render_route(req: RenderRequest):
        try:
            return render(req)
        except HTTPException:
            raise
        except Exception as exc:  # noqa: BLE001
            raise HTTPException(400, f"Could not draw the figure: {exc}") from exc

    @r.post("/api/figure/fed")
    def fed(req: FedFigureRequest):
        from reticore import che

        try:
            kw = dict(pH=req.pH, corrections=req.corrections)
            lim = che.limiting_potential(req.pathway, req.energies, req.gas, **kw)
            diagrams = [{"label": f"U = {req.U:g} V", "steps": [[k, v] for k, v in che.free_energy_diagram(
                req.pathway, req.energies, req.gas, U=req.U, **kw)]}]
            ul = lim.get("U_L")
            if req.at_limiting and ul is not None and abs(ul - req.U) > 1e-6:
                diagrams.append({"label": f"U = {ul:.2f} V", "steps": [[k, v] for k, v in che.free_energy_diagram(
                    req.pathway, req.energies, req.gas, U=ul, **kw)]})
        except Exception as exc:  # noqa: BLE001
            raise HTTPException(400, str(exc)) from exc
        return {"diagrams": diagrams, "U_L": ul,
                "potential_determining_step": lim.get("potential_determining_step"), "pathway": req.pathway,
                "pH": req.pH}

    return r
