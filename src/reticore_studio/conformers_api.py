# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP routes for the Conformers tab: conformer search, torsion scans,
stereochemistry (R/S, E/Z, stereoisomers, mirror images) and QM job folders
for the chosen conformers (conformers.py does the chemistry)."""

from __future__ import annotations

import base64
import csv
import io
import re
import tempfile
import zipfile
from pathlib import Path

import numpy as np
from ase import Atoms
from fastapi import APIRouter, File, HTTPException, UploadFile
from pydantic import BaseModel, Field

from reticore import molcalc

from . import chiroptical as X
from . import conformers as C
from .model import view_model


class Struct(BaseModel):
    name: str | None = None
    symbols: list[str]
    positions: list[list[float]]
    cell: list[list[float]] | None = None
    pbc: list[bool] | bool | None = None


class Source(BaseModel):
    """A molecule: the loaded structure, or a SMILES string."""

    structure: Struct | None = None
    smiles: str | None = None
    charge: int = 0
    name: str | None = None


class IsomersRequest(Source):
    every: bool = False


class InvertRequest(Source):
    atom: int


class SearchRequest(Source):
    method: str = "etkdg"
    n_conf: int | None = None
    ff: str = "MMFF94"
    rms: float = 0.5
    window: float = 10.0
    temperature: float = 298.15
    seed: int = 42
    max_keep: int = 100
    step: float = 120.0
    stereo: str = "as-is"
    polar_h: bool = True


class ScanRequest(BaseModel):
    molblock: str
    positions: list[list[float]]
    atoms: list[int]
    step: float = 15.0
    ff: str = "MMFF94"
    relax: bool = True


class Conf(BaseModel):
    id: str
    positions: list[list[float]]
    energy: float | None = None
    rel: float | None = None
    population: float | None = None
    isomer: str | None = None


class QmRequest(BaseModel):
    name: str = "molecule"
    symbols: list[str]
    conformers: list[Conf]
    program: str = "orca"
    options: dict = Field(default_factory=dict)


class ExportRequest(BaseModel):
    name: str = "molecule"
    symbols: list[str]
    conformers: list[Conf]
    format: str = "xyz"
    molblock: str | None = None


class SpecItem(BaseModel):
    id: str
    weight: float
    data: list[dict]


class SpectrumRequest(BaseModel):
    kind: str = "ecd"
    items: list[SpecItem]
    sigma: float = 0.3
    shift: float = 0.0
    gamma: float = 6.0
    scale: float = 1.0
    xmin: float | None = None
    xmax: float | None = None


def _bad(exc: Exception) -> HTTPException:
    return HTTPException(400, str(exc))


def _mol(src: Source):
    if src.smiles and src.smiles.strip():
        return C.from_smiles(src.smiles)
    if src.structure is None or not src.structure.symbols:
        raise ValueError("Load a molecule or type a SMILES first.")
    pbc = src.structure.pbc
    if pbc and (pbc is True or any(pbc)):
        raise ValueError("This is a periodic structure. Conformer search is for single molecules: "
                         "load a molecule, or type its SMILES.")
    return C.from_structure(src.structure.symbols, src.structure.positions, src.charge)


def _vm(mol, name: str, conf_id: int = -1) -> dict:
    atoms = Atoms(symbols=C.symbols(mol), positions=C.positions(mol, conf_id))
    return view_model(atoms, name)


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", name or "molecule").strip("_") or "molecule"


def _b64(name: str, data: bytes) -> dict:
    return {"filename": name, "content_b64": base64.b64encode(data).decode()}


def _xyz(symbols, confs: list[Conf]) -> str:
    out = []
    for c in confs:
        out.append(str(len(symbols)))
        bits = [c.id]
        if c.isomer:
            bits.append(f"isomer={c.isomer}")
        if c.energy is not None:
            bits.append(f"E={c.energy:.4f} kcal/mol")
        if c.rel is not None:
            bits.append(f"dE={c.rel:.3f} kcal/mol")
        if c.population is not None:
            bits.append(f"pop={100 * c.population:.1f}%")
        out.append("  ".join(bits))
        for s, p in zip(symbols, c.positions):
            out.append(f"{s:<2} {p[0]:14.6f} {p[1]:14.6f} {p[2]:14.6f}")
    return "\n".join(out) + "\n"


def _csv(confs: list[Conf]) -> str:
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(["conformer", "isomer", "E (kcal/mol)", "dE (kcal/mol)", "population (%)"])
    for c in confs:
        w.writerow([c.id, c.isomer or "", "" if c.energy is None else f"{c.energy:.4f}",
                    "" if c.rel is None else f"{c.rel:.3f}",
                    "" if c.population is None else f"{100 * c.population:.2f}"])
    return buf.getvalue()


def _xyz_lines(atoms) -> str:
    return "\n".join(f"{s:<2} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}" for s, p in zip(atoms.get_chemical_symbols(), atoms.positions))


def _orca_job(atoms, cid, o, charge, mult, opt, freq, vcd, ecd, nstates, nprocs, solvent) -> str:
    """ORCA input: optimisation/frequencies (with VCD), then a TD-DFT ECD job on the final geometry."""
    method = o.get("method") or "PBE0"
    composite = method.lower().endswith("-3c")
    basis = "" if composite else (o.get("basis") or "def2-SVP")
    cpcm = f" CPCM({solvent})" if solvent else ""
    head = f"%pal nprocs {nprocs} end\n%maxcore 3000\n"
    parts = []
    if opt or freq:
        kw = [method, basis] + ([] if composite else ["D3BJ", "RIJCOSX", "def2/J"]) + ["TightSCF"]
        if freq:
            kw.append("Freq")
        if opt:
            kw.append("Opt")
        job = "! " + " ".join(k for k in kw if k) + cpcm + "\n" + head
        if vcd:
            # VCD needs the analytic Hessian (not NumFreq)
            job += "%freq\n  DoVCD true\nend\n"
        job += f"* xyz {charge} {mult}\n{_xyz_lines(atoms)}\n*\n"
        parts.append(job)
    if ecd:
        em = o.get("ecd_method") or "CAM-B3LYP"
        eb = o.get("ecd_basis") or (basis or "def2-SVP")
        job = f"! {em} {eb} RIJCOSX def2/J TightSCF{cpcm}\n" + head
        job += f"%tddft\n  nroots {nstates}\n  tda false\nend\n"
        if opt:
            # the optimisation above writes its last geometry to <name>.xyz
            job += f"* xyzfile {charge} {mult} {cid}.xyz\n"
        else:
            job += f"* xyz {charge} {mult}\n{_xyz_lines(atoms)}\n*\n"
        parts.append(job)
    if not parts:
        kw = [method, basis] + ([] if composite else ["D3BJ", "RIJCOSX", "def2/J"]) + ["TightSCF"]
        parts.append("! " + " ".join(k for k in kw if k) + cpcm + "\n" + head
                     + f"* xyz {charge} {mult}\n{_xyz_lines(atoms)}\n*\n")
    return "\n$new_job\n".join(parts)


def _gaussian_job(atoms, cid, name, o, charge, mult, opt, freq, vcd, ecd, optrot, nstates, nprocs, solvent, d) -> str:
    """Gaussian input: optimisation/frequencies (Freq=VCD), then --Link1-- steps for ECD and [alpha]D."""
    method = o.get("method") or "PBE1PBE"
    basis = o.get("basis") or "def2SVP"
    scrf = f" SCRF=(SMD,Solvent={solvent})" if solvent else ""
    link0 = f"%chk={cid}.chk\n%nprocshared={nprocs}\n%mem=4GB\n"
    parts = []
    first = True
    if opt or freq or not (ecd or optrot):
        route = ["EmpiricalDispersion=GD3BJ", "SCF=Tight"]
        if freq:
            route.append("Freq=VCD" if vcd else "Freq")
        if solvent:
            route.append(f"SCRF=(SMD,Solvent={solvent})")
        p = molcalc.write_gaussian(atoms, d / f"{cid}.gjf", charge=charge, multiplicity=mult, method=method,
                                   basis=basis, route=route, nprocs=nprocs, title=f"{name} {cid}",
                                   chk=f"{cid}.chk", opt=opt)
        parts.append(p.read_text(encoding="utf-8").rstrip("\n") + "\n\n")
        first = False
    em = o.get("ecd_method") or "CAM-B3LYP"
    eb = o.get("ecd_basis") or basis

    def step(route, title, tail=""):
        nonlocal first
        if first:
            first = False
            return (link0 + f"#p {route}{scrf}\n\n{title}\n\n{charge} {mult}\n{_xyz_lines(atoms)}\n\n" + tail)
        return ("--Link1--\n" + link0 + f"#p {route} Geom=Check Guess=Read{scrf}\n\n{title}\n\n{charge} {mult}\n\n" + tail)

    if ecd:
        parts.append(step(f"{em}/{eb} TD=(NStates={nstates}) SCF=Tight", f"{name} {cid} ECD"))
    if optrot:
        parts.append(step(f"{em}/{eb} Polar=OptRot CPHF=RdFreq SCF=Tight", f"{name} {cid} optical rotation",
                          "589.3nm\n\n"))
    return "".join(parts)


RUN_ORCA = """#!/bin/bash
# Runs every conformer one after the other. Set ORCA to the full path of the
# orca program (ORCA needs the full path for parallel runs).
ORCA=${ORCA:-$(command -v orca)}
for d in conf_*/; do
  n=${d%/}
  ( cd "$n" && "$ORCA" "$n.inp" > "$n.out" 2>&1 )
  echo "$n done"
done
"""

RUN_GAUSSIAN = """#!/bin/bash
# Runs every conformer one after the other with g16 (or set G=g09).
G=${G:-g16}
for d in conf_*/; do
  n=${d%/}
  ( cd "$n" && "$G" < "$n.gjf" > "$n.log" 2>&1 )
  echo "$n done"
done
"""


def make_router() -> APIRouter:
    r = APIRouter(prefix="/api/conformers")

    @r.post("/stereo")
    def stereo(src: Source):
        try:
            mol = _mol(src)
            rep = C.stereo_report(mol)
        except Exception as exc:
            raise _bad(exc) from exc
        rep["charge"] = C.formal_charge(mol)
        rep["multiplicity"] = C.multiplicity(mol)
        rep["rotors"] = C.rotatable_bonds(mol)
        rep["natoms"] = mol.GetNumAtoms()
        try:
            # the real number: meso forms and symmetry make it less than 2^n
            rep["n_isomers"] = len(C.enumerate_isomers(mol, every=True)) if rep["elements"] else 1
        except Exception:
            rep["n_isomers"] = None
        rep["from_smiles"] = bool(src.smiles and src.smiles.strip())
        return rep

    @r.post("/build")
    def build(src: Source):
        """One 3D structure from a SMILES, minimised, to load into Studio."""
        try:
            mol = C.embed_one(C.from_smiles(src.smiles or ""))
        except Exception as exc:
            raise _bad(exc) from exc
        return _vm(mol, src.name or None)

    @r.post("/isomers")
    def isomers(req: IsomersRequest):
        try:
            mol = _mol(req)
            isos = C.enumerate_isomers(mol, every=req.every)
            unset = any(not e["specified"] for e in C.stereo_elements(mol))
            out = []
            done: dict[str, tuple] = {}  # canonical SMILES -> (3D molecule, energy)
            for k, iso in enumerate(isos):
                # an enantiomer of one already built is its mirror image, with the same energy
                twin = done.get(C._canonical(C.mirror_mol(iso)))
                if twin is not None:
                    m3 = C.from_molblock(C.to_molblock(twin[0]), C.mirror_positions(C.positions(twin[0])))
                    energy = twin[1]
                else:
                    m3 = C.embed_one(iso, seed=11 + k, n=24)
                    energy = C.ff_energy(m3, "MMFF94")
                done[C._canonical(iso)] = (m3, energy)
                rep = C.stereo_report(m3)
                rel = "one of the possible isomers" if unset else C.relation(mol, iso)
                base = (req.structure.name if req.structure else None) or req.name or "isomer"
                out.append({
                    "smiles": C.smiles(iso),
                    "descriptor": rep["descriptor"] or "no stereo labels",
                    "relation": rel,
                    "chiral": C.is_chiral(iso),
                    "energy": round(energy, 3),
                    "model": _vm(m3, f"{base} {rep['descriptor']}".strip()),
                })
        except Exception as exc:
            raise _bad(exc) from exc
        return {"isomers": out, "truncated": len(out) >= C.MAX_ISOMERS}

    @r.post("/mirror")
    def mirror(s: Struct):
        if not s.symbols:
            raise HTTPException(400, "Load a molecule first.")
        name = (s.name or "molecule") + " (mirror image)"
        if name.endswith(" (mirror image) (mirror image)"):
            name = name[: -len(" (mirror image) (mirror image)")]
        atoms = Atoms(symbols=s.symbols, positions=C.mirror_positions(s.positions))
        return view_model(atoms, name)

    @r.post("/invert")
    def invert(req: InvertRequest):
        try:
            mol = _mol(req)
            new = C.invert_centre(mol, req.atom)
            rep = C.stereo_report(new)
        except Exception as exc:
            raise _bad(exc) from exc
        vm = _vm(new, (req.structure.name if req.structure else None) or "molecule")
        vm["stereo"] = rep
        return vm

    @r.post("/search")
    def search(req: SearchRequest):
        try:
            mol = _mol(req)
            res = C.search(
                mol, method=req.method, n_conf=req.n_conf, ff=req.ff, rms=req.rms,
                window=req.window, temperature=req.temperature, seed=req.seed,
                max_keep=req.max_keep, step=req.step, stereo=req.stereo, polar_h=req.polar_h,
            )
        except Exception as exc:
            raise _bad(exc) from exc
        first = res["conformers"][0]
        atoms = Atoms(symbols=res["symbols"], positions=first["positions"])
        if (req.smiles or "").strip():
            name = req.name
        else:
            name = req.structure.name if req.structure is not None else None
        # searching again from a conformer: keep its "conf_.." suffix out of the new names
        name = re.sub(r"\s+conf_[A-Za-z]?\d+.*$", "", name or "").strip() or atoms.get_chemical_formula()
        res["name"] = name
        res["template"] = view_model(atoms, name)
        res["charge"] = C.formal_charge(mol) if (req.smiles or "").strip() else req.charge
        res["multiplicity"] = C.multiplicity(mol)
        return res

    @r.post("/scan")
    def scan(req: ScanRequest):
        try:
            mol = C.from_molblock(req.molblock, req.positions)
            return C.torsion_scan(mol, req.atoms, step=max(2.0, min(req.step, 120.0)), ff=req.ff, relax=req.relax)
        except Exception as exc:
            raise _bad(exc) from exc

    @r.post("/qm")
    def qm(req: QmRequest):
        prog = req.program.lower()
        if prog not in ("orca", "gaussian"):
            raise HTTPException(400, "Choose ORCA or Gaussian.")
        if not req.conformers:
            raise HTTPException(400, "Tick at least one conformer.")
        o = req.options
        charge = int(o.get("charge") or 0)
        mult = int(o.get("multiplicity") or 1)
        opt = bool(o.get("opt", True))
        vcd = bool(o.get("vcd", False))
        freq = bool(o.get("freq", True)) or vcd
        ecd = bool(o.get("ecd", False))
        optrot = bool(o.get("optrot", False)) and prog == "gaussian"
        nstates = max(1, int(o.get("nstates") or 30))
        nprocs = int(o.get("nprocs") or 4)
        solvent = (o.get("solvent") or "").strip()
        stem = _safe(req.name)
        buf = io.BytesIO()
        with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
            for c in req.conformers:
                atoms = Atoms(symbols=req.symbols, positions=c.positions)
                d = Path(tmp) / c.id
                d.mkdir(parents=True, exist_ok=True)
                try:
                    if prog == "orca":
                        text = _orca_job(atoms, c.id, o, charge, mult, opt, freq, vcd, ecd, nstates, nprocs, solvent)
                        name = f"{c.id}.inp"
                    else:
                        text = _gaussian_job(atoms, c.id, req.name, o, charge, mult, opt, freq, vcd, ecd, optrot,
                                             nstates, nprocs, solvent, d)
                        name = f"{c.id}.gjf"
                except Exception as exc:
                    raise _bad(exc) from exc
                zf.writestr(f"{stem}_conformers_{prog}/{c.id}/{name}", text)
            base = f"{stem}_conformers_{prog}"
            zf.writestr(f"{base}/ensemble.xyz", _xyz(req.symbols, req.conformers))
            zf.writestr(f"{base}/ensemble.csv", _csv(req.conformers))
            info = zipfile.ZipInfo(f"{base}/run_all.sh")
            info.external_attr = 0o755 << 16
            zf.writestr(info, RUN_ORCA if prog == "orca" else RUN_GAUSSIAN)
            steps = []
            if opt or freq:
                steps.append(("optimisation" if opt else "single point") + (" + frequencies" if freq else "")
                             + (" with VCD" if vcd else ""))
            if ecd:
                steps.append(f"TD-DFT ECD ({nstates} states, {o.get('ecd_method') or 'CAM-B3LYP'})")
            if optrot:
                steps.append("optical rotation at 589.3 nm (sodium D line)")
            zf.writestr(f"{base}/README.txt", (
                f"{len(req.conformers)} conformers of {req.name} for {'ORCA' if prog == 'orca' else 'Gaussian'}.\n"
                f"Each folder holds one input: {', then '.join(steps) or 'single point'}.\n"
                "Run them with ./run_all.sh or submit them to your queue one by one.\n"
                "ensemble.csv lists the force-field energies and populations they were picked with.\n\n"
                "When they are done, open the outputs in Reticore Studio: Conformers > Read QM results.\n"
                "Studio ranks them again by the QM energy (or by the Gibbs energy when\n"
                "frequencies were computed), gives the new Boltzmann populations, and\n"
                "draws the Boltzmann-averaged ECD and VCD spectra and [alpha]D, with the\n"
                "mirror image (the other enantiomer) beside them.\n"
            ))
        return _b64(f"{stem}_conformers_{prog}.zip", buf.getvalue())

    @r.post("/qm-read")
    async def qm_read(files: list[UploadFile] = File(...)):
        out = []
        for f in files:
            name = Path(f.filename or "output").name
            text = (await f.read()).decode(errors="replace")
            row = {"filename": name, "stem": Path(name).stem}
            m = re.search(r"conf_[A-Za-z]?\d+", name)
            row["id"] = m.group(0) if m else None
            try:
                row.update(C.read_qm_energy(text))
            except Exception as exc:
                # a plain ECD table from another program (energy or nm, R, f)
                table = X.read_ecd_table(text) if not re.search(r"[A-DF-Za-df-z]{4,}", re.sub(r"#.*", "", text)) else None
                if table:
                    row.update({"program": "table", "energy": table.pop("energy"), "gibbs": None, "ok": True, "imaginary": 0,
                                "chiro": {"ecd": table}})
                else:
                    row["error"] = str(exc)
                out.append(row)
                continue
            chiro = X.read_all(text)
            if chiro:
                row["chiro"] = chiro
            out.append(row)
        return {"results": out}

    @r.post("/spectrum")
    def spectrum(req: SpectrumRequest):
        """Boltzmann-averaged ECD or VCD curve, its mirror image, and each conformer's curve."""
        items = [it for it in req.items if it.weight > 0 and it.data]
        if not items:
            raise HTTPException(400, "No conformer with this spectrum was read.")
        if req.kind == "ecd":
            # 190 nm is about where CD instruments stop; reach past the longest band
            longest = max((X.EV_NM / (t["energy_ev"] + req.shift) for it in items for t in it.data
                           if t["energy_ev"] + req.shift > 0), default=350.0)
            lo, hi = sorted((req.xmin or 190.0, req.xmax or min(800.0, max(400.0, longest + 60.0))))
            x = np.linspace(max(lo, 50.0), hi, 600)
            curves = [X.ecd_curve(it.data, x, req.sigma, req.shift) for it in items]
            uvs = [X.uv_curve(it.data, x, req.sigma, req.shift) for it in items]
            uv = X.average(uvs, [it.weight for it in items]).tolist() if all(u is not None for u in uvs) else None
            sticks = [{"x": X.EV_NM / (t["energy_ev"] + req.shift), "R": it.weight * t["R"]}
                      for it in items for t in it.data if lo <= X.EV_NM / (t["energy_ev"] + req.shift) <= hi]
        elif req.kind == "vcd":
            lo, hi = sorted((req.xmin or 900.0, req.xmax or 1800.0))
            x = np.linspace(max(lo, 1.0), hi, 900)
            curves = [X.vcd_curve(it.data, x, req.gamma, req.scale) for it in items]
            uv = None
            sticks = [{"x": m["freq"] * req.scale, "R": it.weight * m["R"]}
                      for it in items for m in it.data if lo <= m["freq"] * req.scale <= hi]
        else:
            raise HTTPException(400, "kind must be ecd or vcd")
        avg = X.average(curves, [it.weight for it in items])
        w = np.asarray([it.weight for it in items], float)
        w = w / w.sum()
        return {
            "x": np.round(x, 3).tolist(),
            "average": np.round(avg, 5).tolist(),
            "mirror": np.round(-avg, 5).tolist(),
            "uv": None if uv is None else np.round(uv, 3).tolist(),
            "conformers": [{"id": it.id, "weight": float(wk), "y": np.round(cv, 5).tolist()}
                           for it, wk, cv in zip(items, w, curves)],
            "sticks": sticks,
        }

    @r.post("/export")
    def export(req: ExportRequest):
        stem = _safe(req.name)
        fmt = req.format.lower()
        if fmt == "xyz":
            return _b64(f"{stem}_conformers.xyz", _xyz(req.symbols, req.conformers).encode())
        if fmt == "csv":
            return _b64(f"{stem}_conformers.csv", _csv(req.conformers).encode())
        if fmt == "sdf":
            if not req.molblock:
                raise HTTPException(400, "Run the search again to save an SDF file.")
            try:
                parts = []
                for c in req.conformers:
                    mol = C.from_molblock(req.molblock, c.positions)
                    block = C.to_molblock(mol).splitlines()
                    block[0] = c.id
                    props = []
                    if c.energy is not None:
                        props += [">  <E_kcal_mol>", f"{c.energy:.4f}", ""]
                    if c.rel is not None:
                        props += [">  <dE_kcal_mol>", f"{c.rel:.3f}", ""]
                    if c.population is not None:
                        props += [">  <population>", f"{c.population:.4f}", ""]
                    parts.append("\n".join(block) + "\n" + "\n".join(props) + ("\n" if props else "") + "$$$$\n")
            except Exception as exc:
                raise _bad(exc) from exc
            return _b64(f"{stem}_conformers.sdf", "".join(parts).encode())
        raise HTTPException(400, f"Unknown format {req.format!r}")

    return r

