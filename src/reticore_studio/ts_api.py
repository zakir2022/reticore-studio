# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP endpoints for the TS tab (transition states).

Stateless like the rest of the API: structures come in as the usual
structure dictionaries or as uploaded files, and every answer carries what
the page needs to draw (profiles, movies) and to save (a zip of the job).
"""

from __future__ import annotations

import base64
import io
import zipfile

from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from pydantic import BaseModel, Field

from . import ts
from .model import from_dict, view_model

#: Largest upload read from a NEB folder. OUTCARs are large; only the text we parse is kept.
MAX_FILE = 400 * 1024 * 1024


class Structure(BaseModel):
    name: str | None = None
    symbols: list[str]
    positions: list[list[float]]
    cell: list[list[float]] | None = None
    pbc: list[bool] | bool | None = None


class NebReq(BaseModel):
    initial: Structure
    final: Structure
    settings: dict = Field(default_factory=dict)
    save: bool = False


class TsReq(BaseModel):
    structures: dict[str, Structure]
    settings: dict = Field(default_factory=dict)


class ModeReq(BaseModel):
    symbols: list[str]
    positions: list[list[float]]
    mode: list[list[float]]
    amplitude: float = 0.5
    step: float = 0.1
    label: str = "mode"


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


def _structure_file(name: str, data: bytes) -> dict:
    """Read one structure file (POSCAR, CONTCAR, CIF, XYZ, Gaussian/ORCA output…)."""
    import tempfile
    from pathlib import Path

    from ase.io import read

    low = name.lower()
    fmt = None
    if low in ("poscar", "contcar") or low.startswith(("poscar", "contcar")) or low.endswith(".vasp"):
        fmt = "vasp"
    elif low.endswith((".log", ".out")):
        # a TS output: take the geometry the frequencies refer to (not the last IRC point)
        text = data.decode(errors="replace")
        head = text[:20000]
        r = None
        if "Gaussian, Inc." in head or "Entering Gaussian System" in head:
            r, fmt = ts.read_gaussian(text), "gaussian-out"
        elif "O   R   C   A" in head or "* O R C A *" in head:
            r, fmt = ts.read_orca(text), "orca-output"
        if r is not None and r.symbols:
            from ase import Atoms

            return view_model(Atoms(r.symbols, positions=r.positions), Path(name).stem)
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / (Path(name).name or "structure")
        p.write_bytes(data)
        try:
            atoms = read(p, format=fmt, index=-1) if fmt else read(p, index=-1)
        except Exception as exc:
            raise ValueError(f"Could not read a structure from {name}: {exc}") from exc
    return view_model(atoms, Path(name).stem)


def _neb_members(z: zipfile.ZipFile) -> dict[str, str]:
    out = {}
    for info in z.infolist():
        base = info.filename.rsplit("/", 1)[-1].upper()
        if info.is_dir() or info.file_size > MAX_FILE:
            continue
        if base in ("OUTCAR", "CONTCAR", "POSCAR", "NEB.DAT") or base.startswith("OUTCAR"):
            out[info.filename] = z.read(info).decode(errors="replace")
    return out


def make_router() -> APIRouter:
    r = APIRouter()

    @r.get("/api/ts/options")
    def options():
        return ts.options()

    @r.post("/api/ts/structure")
    async def structure(file: UploadFile = File(...)):
        data = await file.read()
        try:
            return _structure_file(file.filename or "structure", data)
        except ValueError as exc:
            raise _bad(exc) from exc

    @r.post("/api/ts/neb/setup")
    def neb_setup(req: NebReq):
        try:
            s = ts.NebSettings.from_dict(req.settings)
            out = ts.neb_setup(from_dict(req.initial.model_dump()), from_dict(req.final.model_dump()), s)
        except (ValueError, KeyError) as exc:
            raise _bad(exc) from exc
        files = out.pop("files")
        res = {**out, "names": sorted(files)}
        res["preview"] = {k: files[k] for k in ("INCAR", "KPOINTS", "README.md", "run_neb.sh", "01/POSCAR")}
        if req.save:
            res.update(_zip(files, f"{s.name}_neb"))
        return res

    @r.post("/api/ts/neb/results")
    async def neb_results(files: list[UploadFile] = File(...), e_first: str = Form(""), e_last: str = Form("")):
        texts: dict[str, str] = {}
        for f in files:
            data = await f.read()
            name = f.filename or "file"
            if name.lower().endswith(".zip"):
                try:
                    with zipfile.ZipFile(io.BytesIO(data)) as z:
                        texts.update(_neb_members(z))
                except zipfile.BadZipFile as exc:
                    raise HTTPException(400, f"{name} is not a valid zip file") from exc
            else:
                texts[name] = data.decode(errors="replace")
        try:
            data = ts.read_neb_files(texts, {"first": e_first or None, "last": e_last or None})
            return ts.neb_profile(data)
        except (ValueError, KeyError, IndexError) as exc:
            raise _bad(exc) from exc

    @r.post("/api/ts/inputs")
    def inputs(req: TsReq):
        try:
            s = ts.TsSettings.from_dict(req.settings)
            mols = {}
            for role, st in req.structures.items():
                a = from_dict(st.model_dump())
                if a.pbc.any():
                    raise ValueError(f"The {role} structure is periodic. Gaussian and ORCA TS searches here are for molecules; use the VASP NEB for slabs and crystals.")
                mols[role] = (a.get_chemical_symbols(), a.positions.tolist())
            files = ts.ts_inputs(s, mols)
        except (ValueError, KeyError) as exc:
            raise _bad(exc) from exc
        return {"files": files, **_zip(files, f"{s.name}_{s.program}_ts")}

    @r.post("/api/ts/read")
    async def read(file: UploadFile = File(...)):
        name = file.filename or "output"
        text = (await file.read()).decode(errors="replace")
        try:
            return ts.read_output(name, text)
        except (ValueError, KeyError, IndexError) as exc:
            raise HTTPException(400, f"Could not read {name}: {exc}") from exc

    @r.post("/api/ts/mode")
    def mode(req: ModeReq):
        try:
            frames = ts.mode_frames(req.positions, req.mode, req.amplitude)
            plus, minus = ts.displaced(req.positions, req.mode, req.step)
        except (ValueError, IndexError) as exc:
            raise _bad(exc) from exc
        return {
            "movie": ts.multi_xyz(frames, req.symbols, [f"{req.label} frame {k + 1}" for k in range(len(frames))]),
            "plus": ts.xyz_block(req.symbols, plus, f"{req.label}: displaced +{req.step} A"),
            "minus": ts.xyz_block(req.symbols, minus, f"{req.label}: displaced -{req.step} A"),
        }

    return r
