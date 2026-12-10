# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP endpoints for the Orbitals tab: orbitals, ESP maps, density differences and Bader charges.

Stateless like the rest of the API: files are uploaded with each request and
the page gets back cube text for 3Dmol.js plus the numbers it shows.
"""

from __future__ import annotations

import base64
import json
import re

import numpy as np
from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from pydantic import BaseModel, Field

from . import bader, volume_inputs, volumes
from .volumes import BOHR, HARTREE_EV, Volume

#: Largest grid sent to the page; bigger grids are thinned evenly (the numbers
#: shown, the ESP range and the planar averages always use the full grid).
MAX_POINTS = 2_000_000

WAVEFUNCTION_EXT = (".fchk", ".fch", ".molden", ".molden.input", ".wfn", ".wfx")


def _bad(exc: Exception) -> HTTPException:
    return HTTPException(400, str(exc))


async def _text(f: UploadFile) -> str:
    data = await f.read()
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError:
        return data.decode("latin-1")


def _wavefunction():
    """The wavefunction reader (QTAIM work), when this build has it."""
    try:
        from . import wavefunction  # type: ignore
    except ImportError:
        return None
    return wavefunction


def _box(coords: np.ndarray, spacing: float, margin: float) -> tuple[np.ndarray, np.ndarray, list[int]]:
    lo = coords.min(axis=0) - margin
    hi = coords.max(axis=0) + margin
    n = [int(np.ceil((h - l) / spacing)) + 1 for l, h in zip(lo, hi)]
    return lo, np.eye(3) * spacing, n


def orbitals_from_wavefunction(data: bytes, filename: str, below: int = 1, above: int = 1,
                               spacing: float = 0.25, margin: float = 6.0, density: bool = False,
                               spin: int = 0) -> list[Volume]:
    """HOMO-below ... LUMO+above (and optionally the density) on a grid, from .fchk/.molden/.wfn/.wfx.

    ``spacing`` and ``margin`` are in bohr; the defaults give pictures as smooth as
    a medium ``cubegen`` grid.
    """
    wfmod = _wavefunction()
    if wfmod is None:
        raise ValueError("Reading .fchk/.molden directly needs the wavefunction module, which is not in this build. "
                         "Make cube files instead (see 'How to make the files').")
    wf = wfmod.load_bytes(data, filename)
    homo = wf.homo(spin=spin)
    if homo is None:
        raise ValueError("Could not tell which orbital is the HOMO in this file.")
    lumo = wf.lumo(spin=spin)
    picks: list[tuple[str, int]] = []
    for k in range(below, 0, -1):
        picks.append((f"HOMO-{k}", _shift(wf, homo, -k, spin)))
    picks.append(("HOMO", homo))
    if lumo is not None:
        picks.append(("LUMO", lumo))
        for k in range(1, above + 1):
            picks.append((f"LUMO+{k}", _shift(wf, lumo, k, spin)))
    picks = [(lab, i) for lab, i in picks if i is not None]
    coords = np.asarray(wf.coords, float)
    origin, axes, n = _box(coords, spacing, margin)
    while n[0] * n[1] * n[2] > 4_000_000:   # keep it quick on large molecules
        spacing *= 1.25
        origin, axes, n = _box(coords, spacing, margin)
    grid = Volume(data=np.zeros(n), origin=origin, axes=axes, numbers=np.asarray(wf.atnums, int), coords=coords)
    pts = grid.points()
    vals = np.atleast_2d(wf.mo_values(pts, [i for _l, i in picks]))
    charges = np.asarray(getattr(wf, "charges", wf.atnums), float)
    out = []
    for (lab, i), row in zip(picks, vals):
        e = float(wf.mo_energy[i]) * HARTREE_EV
        out.append(Volume(data=row.reshape(n), origin=origin, axes=axes, numbers=grid.numbers, coords=coords,
                          charges=charges, kind="orbital", title=f"{filename} {lab}",
                          label=lab, mo=int(i) + 1, energy=round(e, 4),
                          meta={"source": filename, "spin": "beta" if spin else "alpha"}))
    if density:
        rho = np.asarray(wf.density(pts)).reshape(n)
        out.append(Volume(data=rho, origin=origin, axes=axes, numbers=grid.numbers, coords=coords,
                          charges=charges, kind="density", title=f"{filename} density", label="density"))
    return out


def _shift(wf, start: int, k: int, spin: int) -> int | None:
    """The k-th orbital above (k > 0) or below (k < 0) ``start`` with the same spin."""
    same = [i for i in range(wf.nmo) if int(wf.mo_spin[i]) == spin]
    try:
        j = same.index(start) + k
    except ValueError:
        return None
    return same[j] if 0 <= j < len(same) else None


def _structure_from(text: str, name: str) -> dict:
    """Symbols, positions (angstrom) and cube nuclear charges from any grid or POSCAR."""
    up = name.upper()
    if up.endswith((".CUBE", ".CUB")) or not volumes.looks_like_vasp(text):
        lines = text.splitlines()
        nat = abs(int(lines[2].split()[0]))
        rows = [lines[6 + i].split() for i in range(nat)]
        from ase.data import chemical_symbols
        unit = BOHR if int(lines[3].split()[0]) > 0 else 1.0
        return {"symbols": [chemical_symbols[int(float(r[0]))] for r in rows],
                "positions": [[float(x) * unit for x in r[2:5]] for r in rows],
                "valence": [float(r[1]) for r in rows], "cell": None}
    import io

    from ase.io import read
    atoms = read(io.StringIO(text), format="vasp")
    return {"symbols": atoms.get_chemical_symbols(), "positions": atoms.positions.round(5).tolist(),
            "valence": None, "cell": np.asarray(atoms.cell).round(5).tolist()}


class InputsReq(BaseModel):
    program: str
    name: str = "job"
    symbols: list[str] = Field(default_factory=list)
    charge: int = 0
    multiplicity: int = 1
    below: int = 1
    above: int = 1
    nelect: float | None = None
    grid: str = "medium"


def make_router() -> APIRouter:
    r = APIRouter()

    @r.post("/api/volumes/open")
    async def open_volumes(files: list[UploadFile] = File(...), below: int = Form(1), above: int = Form(1),
                           spacing: float = Form(0.25), spin: int = Form(0)):
        out = []
        try:
            for f in files:
                name = f.filename or ""
                if name.lower().endswith(WAVEFUNCTION_EXT):
                    vols = orbitals_from_wavefunction(await f.read(), name, below, above, spacing, spin=spin)
                else:
                    vols = volumes.read_volume(await _text(f), name)
                for v in vols:
                    d = volumes.describe(v, MAX_POINTS)
                    d["file"] = name
                    out.append(d)
        except (ValueError, IndexError, KeyError) as exc:
            raise _bad(exc)
        return {"volumes": out}

    @r.post("/api/volumes/esp")
    async def esp_map(density: UploadFile = File(...), potential: UploadFile = File(...),
                      isovalue: float = Form(0.001)):
        try:
            rho = volumes.read_volume(await _text(density), density.filename or "density")[0]
            pot = volumes.read_volume(await _text(potential), potential.filename or "esp")[0]
            if rho.kind not in ("density",):
                rho.kind = "density"
            flipped = pot.kind == "potential"
            if flipped:
                # LOCPOT is the potential energy of an electron (eV); the ESP is its negative,
                # so red still means electron-rich
                pot.data = -pot.data
            info = volumes.esp_on_density(rho, pot, isovalue)
            mapped = Volume(data=info.pop("data"), origin=rho.origin, axes=rho.axes, numbers=rho.numbers,
                            coords=rho.coords, charges=rho.charges, kind="esp", title=pot.title,
                            units=pot.units if pot.kind != "potential" else "eV", cell=rho.cell)
        except (ValueError, IndexError) as exc:
            raise _bad(exc)
        units = "eV" if pot.kind == "potential" else "a.u."
        return {
            "density": {**volumes.describe(rho, MAX_POINTS), "isovalue": isovalue, "file": density.filename},
            "esp": {"cube": volumes.to_cube(mapped.coarsened(MAX_POINTS)).rstrip(), "units": units,
                    "regridded": not pot.same_grid(rho), "file": potential.filename,
                    "sign_flipped": flipped, **info},
        }

    @r.post("/api/volumes/diff")
    async def density_difference(whole: UploadFile = File(...), parts: list[UploadFile] = File(...),
                                 axis: int = Form(2)):
        try:
            ab = volumes.read_volume(await _text(whole), whole.filename or "AB")[0]
            frags = [volumes.read_volume(await _text(p), p.filename or "part")[0] for p in parts]
            d = volumes.difference(ab, frags)
            prof = volumes.planar_average(d, axis)
        except (ValueError, IndexError) as exc:
            raise _bad(exc)
        out = volumes.describe(d, MAX_POINTS)
        out["profile"] = prof
        out["files"] = [whole.filename] + [p.filename for p in parts]
        return out

    @r.get("/api/bader/status")
    def bader_status():
        return {"installed": bader.bader_program() is not None, "url": bader.BADER_URL,
                "citation": bader.BADER_CITATION}

    @r.post("/api/bader/table")
    async def bader_table(acf: UploadFile = File(...), structure: UploadFile = File(...),
                          valence: UploadFile | None = File(None), zval: str = Form("{}")):
        try:
            s = _structure_from(await _text(structure), structure.filename or "")
            table_zval: dict[str, float] = {}
            source = "atomic number"
            from ase.data import atomic_numbers
            for sym in s["symbols"]:
                table_zval.setdefault(sym, float(atomic_numbers.get(sym, 0)))
            if s["valence"]:
                for sym, q in zip(s["symbols"], s["valence"]):
                    if q > 0:
                        table_zval[sym] = q
                source = "cube file (nuclear or ECP valence charge)"
            if valence is not None and valence.filename:
                table_zval.update(bader.zval_from_file(await _text(valence), valence.filename))
                source = valence.filename
            typed = {k: float(v) for k, v in json.loads(zval or "{}").items() if v not in (None, "")}
            if typed:
                table_zval.update(typed)
                source = "typed in" if not (valence and valence.filename) else source + " + typed in"
            parsed = bader.parse_acf(await _text(acf))
            t = bader.net_charges(s["symbols"], parsed, table_zval)
        except (ValueError, IndexError, json.JSONDecodeError) as exc:
            raise _bad(exc)
        return {**t, "symbols": s["symbols"], "positions": s["positions"], "cell": s["cell"],
                "zval": table_zval, "zval_source": source, "csv": bader.to_csv(t)}

    @r.post("/api/bader/run")
    async def bader_run(main: UploadFile = File(...), ref: UploadFile | None = File(None)):
        files = {main.filename: await main.read()}
        if ref is not None and ref.filename:
            files[ref.filename] = await ref.read()
        try:
            return bader.run_bader(files, main.filename, ref.filename if ref is not None and ref.filename else None)
        except (RuntimeError, OSError) as exc:
            raise _bad(exc)

    @r.post("/api/bader/chgsum")
    async def make_chgsum(aeccar0: UploadFile = File(...), aeccar2: UploadFile = File(...)):
        try:
            text = bader.chgsum(await _text(aeccar0), await _text(aeccar2))
        except (ValueError, IndexError) as exc:
            raise _bad(exc)
        return {"filename": "CHGCAR_sum", "content_b64": base64.b64encode(text.encode()).decode()}

    @r.post("/api/volumes/inputs")
    def make_inputs(req: InputsReq):
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", req.name or "job").strip("_") or "job"
        try:
            if req.program == "gaussian":
                return volume_inputs.gaussian(name, req.symbols, req.charge, req.multiplicity, req.below, req.above, grid=req.grid)
            if req.program == "orca":
                return volume_inputs.orca(name, req.symbols, req.charge, req.multiplicity, req.below, req.above)
            if req.program == "vasp":
                return volume_inputs.vasp(name, req.nelect, req.below, req.above)
        except ValueError as exc:
            raise _bad(exc)
        raise HTTPException(400, f"Unknown program {req.program!r}")

    @r.get("/api/volumes/capabilities")
    def capabilities():
        return {"wavefunction": _wavefunction() is not None, "bader": bader.bader_program() is not None,
                "kinds": volumes.KINDS, "max_points": MAX_POINTS}

    return r
