# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP routes for the QTAIM panel: load a wavefunction, find critical points
and bond paths, NCI (RDG) grids and plots, job inputs that write the right
wavefunction file, and an optional cross-check with Multiwfn."""

from __future__ import annotations

import base64
import io
import math
import os
import re
import shutil
import subprocess
import tempfile
import uuid
import zipfile
from collections import OrderedDict
from pathlib import Path

import numpy as np
from ase import Atoms
from fastapi import APIRouter, File, HTTPException, UploadFile
from pydantic import BaseModel

from . import qtaim, wavefunction
from .model import view_model
from .wavefunction import BOHR

MULTIWFN_URL = "http://sobereva.com/multiwfn/"
MULTIWFN_CITE = "T. Lu, F. Chen, J. Comput. Chem. 33, 580-592 (2012); T. Lu, J. Chem. Phys. 161, 082503 (2024)."

#: Keystrokes for Multiwfn's topology analysis (main function 2): search from
#: nuclei, atom-pair midpoints, triangle and pyramid centres, generate bond
#: paths, write the properties of every CP to CPprop.txt, then quit.
MULTIWFN_SCRIPT = "2\n2\n3\n4\n5\n8\n7\n0\n-10\nq\n"


class _Cache:
    """The last few loaded wavefunctions, kept in memory by id."""

    def __init__(self, size: int = 4):
        self.size = size
        self.items: OrderedDict[str, dict] = OrderedDict()

    def put(self, item: dict) -> str:
        key = uuid.uuid4().hex[:12]
        self.items[key] = item
        while len(self.items) > self.size:
            self.items.popitem(last=False)
        return key

    def get(self, key: str) -> dict:
        if key not in self.items:
            raise HTTPException(404, "That wavefunction is no longer loaded: open the file again.")
        self.items.move_to_end(key)
        return self.items[key]


CACHE = _Cache()


class AnalyseReq(BaseModel):
    id: str
    thorough: bool = False
    hbond_all: bool = False


class NciReq(BaseModel):
    id: str
    spacing: float = 0.2     # Bohr
    margin: float = 3.0      # Bohr
    rho_cut: float = 0.05
    atoms: list[int] | None = None


class JobReq(BaseModel):
    structure: dict
    program: str = "gaussian"
    method: str = ""
    basis: str = ""
    charge: int = 0
    multiplicity: int = 1
    optimise: bool = False
    correlated: bool = False
    nprocs: int = 4


class MultiwfnReq(BaseModel):
    id: str
    exe: str | None = None


def _clean(x):
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return _clean(x.tolist())
    if isinstance(x, (np.floating, float)):
        v = float(x)
        return v if math.isfinite(v) else None
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def _atoms_of(wf) -> Atoms:
    return Atoms(numbers=wf.atnums, positions=wf.coords * BOHR)


def _cp_json(c: dict) -> dict:
    out = {k: v for k, v in c.items() if k not in ("pos", "path")}
    out["pos"] = (np.asarray(c["pos"]) * BOHR).round(5).tolist()
    if "path" in c:
        p = np.asarray(c["path"]) * BOHR
        if len(p) > 80:
            keep = np.unique(np.r_[np.linspace(0, len(p) - 1, 80).round().astype(int)])
            p = p[keep]
        out["path"] = p.round(4).tolist()
    return _clean(out)


# ---------------------------------------------------------------------------
# job inputs


def job_input(req: JobReq) -> dict:
    s = req.structure
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", (s.get("name") or "molecule")) or "molecule"
    symbols, pos = s["symbols"], s["positions"]
    geom = "\n".join(f"{el:<3s} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}" for el, p in zip(symbols, pos))
    prog = req.program.lower()
    notes = []
    if prog == "gaussian":
        method = req.method or ("MP2" if req.correlated else "B3LYP")
        basis = req.basis or "aug-cc-pVTZ"
        route = f"#p {method}/{basis}"
        if method.upper().startswith("B3LYP") or method.upper().startswith("PBE1PBE"):
            route += " EmpiricalDispersion=GD3BJ"
        if req.optimise:
            route += " Opt"
        if req.correlated:
            route += " Density=Current"
        route += " Output=WFX"
        text = (f"%chk={name}.chk\n%nprocshared={req.nprocs}\n%mem=4GB\n{route}\n\n"
                f"{name}: wavefunction for QTAIM/NCI\n\n{req.charge} {req.multiplicity}\n{geom}\n\n{name}.wfx\n\n")
        filename = f"{name}.gjf"
        notes += [
            "Output=WFX writes the wavefunction to the file named on the line after the geometry. "
            "Open that .wfx here.",
            f"Or keep the checkpoint and run: formchk {name}.chk {name}.fchk, then open the .fchk.",
        ]
        if req.correlated:
            notes.append("Density=Current puts the correlated (MP2/CC) density in the file, not the Hartree-Fock one.")
        run = f"g16 {name}.gjf"
    elif prog == "orca":
        method = req.method or ("RI-MP2" if req.correlated else "B3LYP D3BJ")
        basis = req.basis or "def2-TZVP"
        kw = f"! {method} {basis} TightSCF"
        if "RI-MP2" in method.upper() and "/C" not in basis.upper():
            kw += f" {basis}/C"
        if req.optimise:
            kw += " Opt"
        blocks = f"%pal nprocs {req.nprocs} end\n%maxcore 2000\n"
        if req.correlated:
            blocks += "%mp2\n  Density relaxed\n  NatOrbs true\nend\n"
        text = f"{kw}\n{blocks}\n* xyz {req.charge} {req.multiplicity}\n{geom}\n*\n"
        filename = f"{name}.inp"
        notes += [
            f"After the run: orca_2aim {name}  (writes {name}.wfx; older ORCA writes {name}.wfn). Open that file here.",
            f"Or: orca_2mkl {name} -molden  (writes {name}.molden.input).",
        ]
        if req.correlated:
            notes.append(f"For the MP2 natural orbitals: orca_2mkl {name}.mp2nat -molden, then open that Molden file.")
        run = f"orca {name}.inp > {name}.out"
    else:
        raise HTTPException(400, "QTAIM job inputs are written for Gaussian or ORCA")
    heavy = [el for el in symbols if wavefunction.atomic_number(el) > 36]
    if heavy:
        notes.append(f"{', '.join(sorted(set(heavy)))}: def2 basis sets use ECPs beyond Kr. The core density "
                     "is then missing; use an all-electron basis (e.g. x2c-TZVPall, SARC or DKH) for QTAIM near those atoms.")
    return {"filename": filename, "text": text, "notes": notes, "run": run}


# ---------------------------------------------------------------------------
# Multiwfn


_CP_HEAD = re.compile(r"CP\s+(\d+)\s*,\s*Type\s*\(\s*3\s*,\s*([-+]?\s*\d)\s*\)", re.I)
_FIELDS = {
    "rho": r"Density of all electrons\s*:\s*(\S+)",
    "laplacian": r"Laplacian of electron density\s*:\s*(\S+)",
    "G": r"Lagrangian kinetic energy G\(r\)\s*:\s*(\S+)",
    "K": r"Hamiltonian kinetic energy K\(r\)\s*:\s*(\S+)",
    "V": r"Potential energy density V\(r\)\s*:\s*(\S+)",
    "H": r"Energy density E\(r\) or H\(r\)\s*:\s*(\S+)",
    "ellipticity": r"Ellipticity of electron density\s*:\s*(\S+)",
}


def parse_cpprop(text: str) -> list[dict]:
    """Read the CP list Multiwfn writes to CPprop.txt (topology option 7, 0)."""
    heads = list(_CP_HEAD.finditer(text))
    out = []
    for k, m in enumerate(heads):
        block = text[m.end(): heads[k + 1].start() if k + 1 < len(heads) else len(text)]
        sig = int(m.group(2).replace(" ", ""))
        cp = {"index": int(m.group(1)), "signature": sig, "kind": qtaim.CP_NAMES.get(sig, "?")}
        pm = re.search(r"Position \(Bohr\)\s*:\s*(\S+)\s+(\S+)\s+(\S+)", block)
        if pm:
            cp["pos"] = [float(v.replace("D", "E")) for v in pm.groups()]
        for key, rx in _FIELDS.items():
            fm = re.search(rx, block, re.I)
            if fm:
                try:
                    cp[key] = float(fm.group(1).replace("D", "E"))
                except ValueError:
                    pass
        out.append(cp)
    return out


def compare_with_multiwfn(ours: list[dict], theirs: list[dict], tol: float = 0.05) -> dict:
    """Match CPs by position (Bohr) and report the largest differences."""
    rows = []
    matched = set()
    for c in ours:
        best, bd = None, tol
        for j, t in enumerate(theirs):
            if "pos" not in t or t["signature"] != c["signature"] or j in matched:
                continue
            d = float(np.linalg.norm(np.asarray(t["pos"]) - np.asarray(c["pos"])))
            if d < bd:
                best, bd = j, d
        row = {"index": c["index"], "kind": c["kind"], "label": c.get("label"), "matched": best is not None}
        if best is not None:
            matched.add(best)
            t = theirs[best]
            row["multiwfn_index"] = t["index"]
            row["shift_bohr"] = bd
            for k in ("rho", "laplacian", "G", "V", "H", "ellipticity"):
                if k in t and k in c and c[k] is not None:
                    row[k] = c[k]
                    row[k + "_multiwfn"] = t[k]
        rows.append(row)
    diffs = {}
    for k in ("rho", "laplacian", "G", "V", "H"):
        d = [abs(r[k] - r[k + "_multiwfn"]) for r in rows if k + "_multiwfn" in r]
        diffs[k] = max(d) if d else None
    counts = {k: sum(1 for t in theirs if t["kind"] == k) for k in ("NCP", "BCP", "RCP", "CCP")}
    return {"rows": rows, "max_abs_diff": diffs, "multiwfn_counts": counts,
            "unmatched_multiwfn": len(theirs) - len(matched)}


def find_multiwfn(exe: str | None = None) -> str | None:
    cands = [exe] if exe else []
    cands += [os.environ.get("MULTIWFN_EXE"), "Multiwfn_noGUI", "Multiwfn", "multiwfn"]
    mw_dir = os.environ.get("Multiwfnpath")
    if mw_dir:
        cands += [str(Path(mw_dir) / n) for n in ("Multiwfn_noGUI", "Multiwfn", "Multiwfn.exe")]
    for c in cands:
        if not c:
            continue
        p = shutil.which(c) or (c if Path(c).is_file() and os.access(c, os.X_OK) else None)
        if p:
            return p
    return None


def run_multiwfn(exe: str, filename: str, data: bytes, timeout: int = 600) -> str:
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / Path(filename).name
        f.write_bytes(data)
        proc = subprocess.run([exe, f.name], input=MULTIWFN_SCRIPT, cwd=tmp, text=True,
                              capture_output=True, timeout=timeout)
        out = Path(tmp) / "CPprop.txt"
        if not out.exists():
            tail = (proc.stdout or "")[-1500:] + (proc.stderr or "")[-500:]
            raise RuntimeError("Multiwfn did not write CPprop.txt. Last output:\n" + tail)
        return out.read_text(encoding="utf-8", errors="replace")


# ---------------------------------------------------------------------------
# router


def make_router() -> APIRouter:
    r = APIRouter()

    @r.post("/api/qtaim/load")
    async def load(file: UploadFile = File(...)):
        data = await file.read()
        name = file.filename or "wavefunction"
        try:
            wf = wavefunction.load_bytes(data, name)
        except Exception as exc:
            raise HTTPException(400, f"Could not read {name}: {exc}") from exc
        key = CACHE.put({"wf": wf, "name": name, "data": data})
        atoms = _atoms_of(wf)
        summary = wf.summary()
        summary["electrons"] = round(wf.nelec, 4)
        return _clean({"id": key, "filename": name, "summary": summary,
                       "model": view_model(atoms, Path(name).stem.split(".")[0])})

    @r.post("/api/qtaim/analyse")
    def analyse(req: AnalyseReq):
        item = CACHE.get(req.id)
        wf = item["wf"]
        try:
            res = qtaim.analyse(wf, random_seeds=60 * wf.natom if req.thorough else 0, hbond_all=req.hbond_all)
        except Exception as exc:
            raise HTTPException(400, f"Topology search failed: {exc}") from exc
        item["cps"] = res["cps"]
        rows = qtaim.table_rows(res)
        return _clean({
            "counts": res["counts"], "poincare_hopf": res["poincare_hopf"], "ok": res["ok"],
            "cps": [_cp_json(c) for c in res["cps"]],
            "rows": rows, "csv": qtaim.to_csv(rows),
            "columns": qtaim.CSV_COLUMNS,
        })

    @r.post("/api/qtaim/nci")
    def nci(req: NciReq):
        item = CACHE.get(req.id)
        wf = item["wf"]
        spacing = min(max(req.spacing, 0.06), 0.6)
        g = qtaim.nci_grid(wf, spacing=spacing, margin=req.margin, rho_cut=req.rho_cut, atoms=req.atoms)
        x, s, n_low = qtaim.nci_scatter(g)
        item["nci"] = g
        return _clean({
            "rdg_cube": qtaim.cube_text(wf, g, g["rdg_visible"], "RDG (rho above cutoff set to 100)"),
            "sl2r_cube": qtaim.cube_text(wf, g, g["sl2r"], "sign(lambda2)*rho (au)"),
            "scatter": {"x": np.round(x, 5), "s": np.round(s, 4), "n_low": n_low},
            "regions": qtaim.nci_regions(g),
            "spacing": g["spacing"], "shape": g["shape"], "points": int(np.prod(g["shape"])),
        })

    @r.post("/api/qtaim/nci/zip")
    def nci_zip(req: NciReq):
        item = CACHE.get(req.id)
        wf = item["wf"]
        g = item.get("nci") or qtaim.nci_grid(wf, spacing=req.spacing, margin=req.margin, rho_cut=req.rho_cut, atoms=req.atoms)
        stem = Path(item["name"]).name.split(".")[0] or "nci"
        x = g["sl2r"].ravel()
        s = g["rdg"].ravel()
        m = s < 2.0
        buf = io.StringIO()
        buf.write("sign(lambda2)*rho (au),RDG\n")
        for a, b in zip(x[m], s[m]):
            buf.write(f"{a:.6e},{b:.5f}\n")
        mem = io.BytesIO()
        with zipfile.ZipFile(mem, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr(f"{stem}_nci/{stem}-RDG.cube", qtaim.cube_text(wf, g, g["rdg_visible"], "RDG"))
            z.writestr(f"{stem}_nci/{stem}-sl2r.cube", qtaim.cube_text(wf, g, g["sl2r"], "sign(lambda2)*rho"))
            z.writestr(f"{stem}_nci/{stem}-scatter.csv", buf.getvalue())
            z.writestr(f"{stem}_nci/{stem}-nci.vmd", _vmd_script(stem))
        return {"filename": f"{stem}_nci.zip", "content_b64": base64.b64encode(mem.getvalue()).decode()}

    @r.post("/api/qtaim/job")
    def job(req: JobReq):
        return job_input(req)

    @r.get("/api/qtaim/multiwfn")
    def multiwfn_info(exe: str | None = None):
        return {"found": find_multiwfn(exe), "url": MULTIWFN_URL, "cite": MULTIWFN_CITE,
                "script": MULTIWFN_SCRIPT}

    @r.post("/api/qtaim/multiwfn/run")
    def multiwfn_run(req: MultiwfnReq):
        item = CACHE.get(req.id)
        if "cps" not in item:
            raise HTTPException(400, "Run the critical point search first.")
        exe = find_multiwfn(req.exe)
        if not exe:
            raise HTTPException(400, "Multiwfn was not found. Install it from sobereva.com/multiwfn and give its path.")
        try:
            text = run_multiwfn(exe, item["name"], item["data"])
        except Exception as exc:
            raise HTTPException(400, str(exc)) from exc
        return _clean(compare_with_multiwfn(item["cps"], parse_cpprop(text)))

    @r.post("/api/qtaim/multiwfn/compare")
    async def multiwfn_compare(id: str, file: UploadFile = File(...)):
        item = CACHE.get(id)
        if "cps" not in item:
            raise HTTPException(400, "Run the critical point search first.")
        text = (await file.read()).decode(errors="replace")
        theirs = parse_cpprop(text)
        if not theirs:
            raise HTTPException(400, "No critical points found in that file (expected Multiwfn's CPprop.txt).")
        return _clean(compare_with_multiwfn(item["cps"], theirs))

    return r


def _vmd_script(stem: str) -> str:
    return f"""# NCI isosurface in VMD: RDG = 0.5, coloured by sign(lambda2)*rho from -0.035 (blue) to 0.02 (red)
color scale method BGR
mol new {stem}-sl2r.cube
mol addfile {stem}-RDG.cube
mol delrep 0 top
mol representation CPK 1.0 0.3 18.0 16.0
mol addrep top
mol representation Isosurface 0.5 1 0 0 1 1
mol color Volume 0
mol scaleminmax top 1 -0.035 0.02
mol addrep top
"""
