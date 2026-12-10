# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP endpoints for the Excited states tab (ISC/RISC workflow).

Stateless like the rest of the API: the page keeps the parsed results and
sends back what each step needs.
"""

from __future__ import annotations

import base64
import io
import json
import zipfile

from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from pydantic import BaseModel, Field

from . import photophys as pp
from .model import from_dict


class Structure(BaseModel):
    name: str | None = None
    symbols: list[str]
    positions: list[list[float]]
    cell: list[list[float]] | None = None
    pbc: list[bool] | bool | None = None


class GaussianReq(BaseModel):
    structure: Structure
    settings: dict = Field(default_factory=dict)


class EsdReq(BaseModel):
    settings: dict = Field(default_factory=dict)
    levels: dict
    socme: dict | None = None


class SummaryReq(BaseModel):
    levels: dict
    rates: dict = Field(default_factory=dict)
    temperature: float = 298.15


def _zip(files: dict[str, str], top: str) -> dict:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for name, text in files.items():
            info = zipfile.ZipInfo(f"{top}/{name}", date_time=(2026, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            if name.endswith(".sh"):
                info.external_attr = 0o755 << 16
            z.writestr(info, text)
    return {"filename": f"{top}.zip", "content_b64": base64.b64encode(buf.getvalue()).decode()}


def _bad(exc: Exception) -> HTTPException:
    return HTTPException(400, str(exc))


async def _text(f: UploadFile | None) -> str | None:
    if f is None:
        return None
    return (await f.read()).decode(errors="replace")


def identify(name: str, text: str) -> dict:
    """Read any file of the workflow and say what it is."""
    low = name.lower()
    head = text[:4000]
    if low.endswith((".fchk", ".fch")) or ("Atomic numbers" in text[:20000] and " I   N=" in text[:20000]):
        f = pp.read_fchk(text)
        fr = None
        if f.hessian is not None:
            freqs, _, ntr = pp.normal_modes(f.hessian, f.coords_bohr, f.masses)
            fr = [round(float(x), 2) for x in freqs[ntr:ntr + 6]]
        return {"type": "fchk", "title": f.title, "route": f.route, "natoms": int(len(f.numbers)),
                "charge": f.charge, "multiplicity": f.multiplicity, "energy": f.energy,
                "has_hessian": f.hessian is not None, "frequencies": fr}
    if "Gaussian, Inc." in head or "Entering Gaussian System" in head:
        return {"type": "gaussian_log", **pp.read_gaussian_log(text)}
    if "O   R   C   A" in text[:20000] or "* O R C A *" in text[:20000] or "ORCA ESD" in text:
        if "CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS" in text:
            return {"type": "orca_soc", **pp.read_orca_soc(text)}
        if "rate constant is" in text:
            return {"type": "orca_esd", **pp.read_orca_esd(text)}
        raise ValueError("This ORCA output has neither a SOCME table nor an ESD rate")
    if "rate constant is" in text:
        return {"type": "orca_esd", **pp.read_orca_esd(text)}
    raise ValueError("Not a Gaussian .fchk or .log, or an ORCA SOC or ESD output")


def make_router() -> APIRouter:
    r = APIRouter()

    @r.get("/api/isc/options")
    def options():
        return pp.options()

    @r.post("/api/isc/gaussian")
    def gaussian(req: GaussianReq):
        try:
            s = pp.Settings.from_dict(req.settings)
            atoms = from_dict(req.structure.model_dump())
            if atoms.pbc.any():
                raise ValueError("This workflow is for molecules; the loaded structure is periodic. Cut a cluster first.")
            files = pp.gaussian_inputs(atoms.get_chemical_symbols(), atoms.positions, s)
        except (ValueError, KeyError) as exc:
            raise _bad(exc) from exc
        return {"files": files, "notes": s.notes(), **_zip(files, f"{s.name}_isc_1_gaussian")}

    @r.post("/api/isc/read")
    async def read(file: UploadFile = File(...)):
        text = await _text(file)
        name = file.filename or "file"
        try:
            out = identify(name, text)
        except (ValueError, KeyError, IndexError) as exc:
            raise HTTPException(400, f"Could not read {name}: {exc}") from exc
        out["filename"] = name
        return out

    @r.post("/api/isc/handoff")
    async def handoff(
        settings: str = Form("{}"),
        s0: UploadFile = File(...), s1: UploadFile = File(...), t1: UploadFile = File(...),
        s0_log: UploadFile | None = File(None), s1_log: UploadFile | None = File(None),
        t1_log: UploadFile | None = File(None),
    ):
        try:
            s = pp.Settings.from_dict(json.loads(settings or "{}"))
            fchks = {}
            for lab, f in (("S0", s0), ("S1", s1), ("T1", t1)):
                try:
                    fchks[lab] = pp.read_fchk(await _text(f))
                except ValueError as exc:
                    raise ValueError(f"{lab} ({f.filename}): {exc}") from exc
            logs = {}
            for lab, f in (("S0", s0_log), ("S1", s1_log), ("T1", t1_log)):
                if f is not None and f.filename:
                    logs[lab] = pp.read_gaussian_log(await _text(f))
            res = pp.handoff(fchks["S0"], fchks["S1"], fchks["T1"], s, logs)
        except (ValueError, KeyError) as exc:
            raise _bad(exc) from exc
        files = res.pop("files")
        return {**res, "file_names": sorted(files), "charge": s.charge,
                **_zip(files, f"{s.name}_isc_2_orca_soc")}

    @r.post("/api/isc/esd")
    def esd(req: EsdReq):
        try:
            s = pp.Settings.from_dict(req.settings)
            files = pp.esd_inputs(s, req.levels, req.socme)
        except (ValueError, KeyError) as exc:
            raise _bad(exc) from exc
        return {"files": files, **_zip(files, f"{s.name}_isc_3_orca_esd")}

    @r.post("/api/isc/combine")
    async def combine(role: str = Form(...), file: UploadFile = File(...)):
        text = await _text(file)
        try:
            esd_out = pp.read_orca_esd(text)
            res = pp.combine_rates(esd_out, role)
        except (ValueError, KeyError) as exc:
            raise HTTPException(400, f"Could not read {file.filename}: {exc}") from exc
        warn = []
        d = esd_out.get("isc_direction")
        if role in ("isc", "risc") and d and d != role:
            warn.append(f"This output looks like the {d.upper()} run (initial-state Hessian), not {role.upper()}.")
        if not esd_out["finished"]:
            warn.append("ORCA_ESD did not report a normal finish.")
        return {**res, "filename": file.filename, "temperature": esd_out.get("temperature"),
                "adiabatic_cm": esd_out.get("adiabatic_cm"), "warnings": warn}

    @r.post("/api/isc/summary")
    def summary(req: SummaryReq):
        try:
            return pp.summary(req.levels, req.rates, req.temperature)
        except (ValueError, KeyError, TypeError) as exc:
            raise _bad(exc) from exc

    return r
