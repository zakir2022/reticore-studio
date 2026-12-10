# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP endpoints for the Surface energy tab.

Stateless like the rest of the API: the page sends the bulk structure and the
list of slab settings with each request. Slabs are always rebuilt from the
bulk on the server, so the fixed planes and the planes list never go stale.
"""

from __future__ import annotations

import base64
import io
import json
import re
import tempfile
import zipfile
from pathlib import Path

import numpy as np
from ase import Atoms
from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from pydantic import BaseModel, Field
from reticore.calc import parsers as calc_parsers
from reticore.calc import writers as calc_writers

from . import slabs as S
from . import surface_energy as SE
from .model import from_dict, view_model

#: Programs the slab batch can write. All are periodic; QE is the default (free).
PROGRAMS = {
    "qe": {"label": "Quantum ESPRESSO (free)", "free": True},
    "cp2k": {"label": "CP2K (free)", "free": True},
    "siesta": {"label": "SIESTA (free)", "free": True},
    "vasp": {"label": "VASP", "free": False},
    "atk": {"label": "QuantumATK", "free": False},
}
#: Molecular codes: they cannot run a periodic slab.
MOLECULAR = {"orca": "ORCA", "gaussian": "Gaussian", "gamess": "GAMESS"}


class Structure(BaseModel):
    name: str | None = None
    symbols: list[str]
    positions: list[list[float]]
    cell: list[list[float]] | None = None
    pbc: list[bool] | bool | None = None


class UnitRequest(BaseModel):
    structure: Structure
    hkl: list[int]


class SlabRequest(BaseModel):
    structure: Structure
    spec: dict


class PlanRequest(BaseModel):
    structure: Structure
    specs: list[dict]
    include_bulk: bool = True
    static_twins: bool = False


class BatchRequest(PlanRequest):
    program: str = "qe"
    dipole: bool = False
    spin: bool = False
    kdensity: float = 25.0
    cutoff: float | None = None  # QE ecutwfc (Ry), VASP ENCUT (eV), CP2K CUTOFF (Ry), SIESTA mesh (Ry)


class AnalyseRequest(BaseModel):
    jobs: list[dict]
    refs: dict[str, float | None] = Field(default_factory=dict)
    tol_J: float = 0.01


class WulffRequest(BaseModel):
    structure: Structure
    facets: list[dict]


class EmtRequest(BaseModel):
    structure: Structure
    jobs: list[dict]


def _bad(exc: Exception) -> HTTPException:
    return HTTPException(400, str(exc))


def _bulk(s: Structure) -> Atoms:
    a = from_dict(s.model_dump())
    if not np.all(a.pbc) or a.cell.rank < 3:
        raise ValueError("Load a bulk crystal first (a structure with a 3D cell): open a CIF or POSCAR, "
                         "or pick one of the bulk crystals in this tab.")
    return a


# --------------------------------------------------------------------------- bulk presets


def _presets() -> dict[str, tuple[str, callable]]:
    from ase.build import bulk
    from ase.spacegroup import crystal

    return {
        "Cu": ("Cu, fcc, a = 3.615 Å", lambda: bulk("Cu", "fcc", 3.615)),
        "Ag": ("Ag, fcc, a = 4.086 Å", lambda: bulk("Ag", "fcc", 4.086)),
        "Au": ("Au, fcc, a = 4.078 Å", lambda: bulk("Au", "fcc", 4.078)),
        "Pt": ("Pt, fcc, a = 3.924 Å", lambda: bulk("Pt", "fcc", 3.924)),
        "Pd": ("Pd, fcc, a = 3.891 Å", lambda: bulk("Pd", "fcc", 3.891)),
        "Ni": ("Ni, fcc, a = 3.524 Å", lambda: bulk("Ni", "fcc", 3.524)),
        "Al": ("Al, fcc, a = 4.050 Å", lambda: bulk("Al", "fcc", 4.050)),
        "Fe": ("Fe, bcc, a = 2.866 Å", lambda: bulk("Fe", "bcc", 2.866)),
        "W": ("W, bcc, a = 3.165 Å", lambda: bulk("W", "bcc", 3.165)),
        "Si": ("Si, diamond, a = 5.431 Å", lambda: bulk("Si", "diamond", 5.431)),
        "MgO": ("MgO, rock salt, a = 4.212 Å", lambda: bulk("MgO", "rocksalt", 4.212)),
        "NaCl": ("NaCl, rock salt, a = 5.640 Å", lambda: bulk("NaCl", "rocksalt", 5.640)),
        "ZnO": ("ZnO, wurtzite, a = 3.250, c = 5.207 Å", lambda: bulk("ZnO", "wurtzite", a=3.250, c=5.207, u=0.382)),
        "TiO2": ("TiO2, rutile, a = 4.594, c = 2.959 Å",
                 lambda: crystal(["Ti", "O"], [(0, 0, 0), (0.3049, 0.3049, 0)], spacegroup=136,
                                 cellpar=[4.594, 4.594, 2.959, 90, 90, 90])),
        "CeO2": ("CeO2, fluorite, a = 5.411 Å", lambda: bulk("CeO2", "fluorite", 5.411)),
        "SrTiO3": ("SrTiO3, cubic perovskite, a = 3.905 Å",
                   lambda: crystal(["Sr", "Ti", "O"], [(0, 0, 0), (0.5, 0.5, 0.5), (0.5, 0.5, 0)],
                                   spacegroup=221, cellpar=[3.905] * 3 + [90] * 3)),
    }


# --------------------------------------------------------------------------- job metadata


def _meta(slab: S.Slab) -> dict:
    d = slab.to_dict()
    d.update(kind="slab", hkl=list(slab.spec.hkl), fix_bottom=len({slab.plane_of_atom[i] for i in slab.fixed}),
             unit_natoms=len(slab.unit.atoms), unit_composition=S._composition(slab.unit.atoms),
             energy=None, energy_static=None)
    return d


def _bulk_meta(unit: S.OrientedUnit, label: str, repeat=(1, 1)) -> tuple[Atoms, dict]:
    a = S.oriented_bulk(unit, repeat)
    return a, {"label": label, "kind": "bulk", "hkl": list(unit.hkl), "natoms": len(a),
               "composition": S._composition(a), "formula": a.get_chemical_formula(mode="metal"),
               "area": round(float(np.linalg.norm(np.cross(a.cell[0], a.cell[1]))), 5),
               "unit_natoms": len(unit.atoms), "energy": None, "spec": {"hkl": list(unit.hkl)}}


def plan_jobs(bulk: Atoms, specs: list[dict], include_bulk=True, static_twins=False):
    """Build every slab (and its bulk reference). Returns [(atoms, meta, task)]."""
    units: dict[tuple, S.OrientedUnit] = {}
    out = []
    labels = set()
    formula = None
    for d in specs:
        spec = S.SlabSpec.from_dict(d)
        u = units.get(spec.hkl)
        if u is None:
            u = units[spec.hkl] = S.oriented_unit(bulk, spec.hkl)
        slab = S.make_slab(bulk, spec, unit=u)
        meta = _meta(slab)
        formula = formula or u.formula
        if meta["label"] in labels:
            continue
        labels.add(meta["label"])
        meta["task"] = "relax"
        out.append((slab.atoms, meta, "relax"))
        if static_twins and slab.fixed:
            m2 = dict(meta)
            m2["label"] = meta["label"] + "_static"
            m2["static_of"] = meta["label"]
            m2["task"] = "static"
            out.append((slab.atoms, m2, "static"))
    if include_bulk:
        for hkl, u in units.items():
            lab = f"{formula}_bulk_" + "".join(f"m{-x}" if x < 0 else str(x) for x in hkl)
            a, m = _bulk_meta(u, lab)
            m["task"] = "static"
            out.append((a, m, "static"))
    return out


# --------------------------------------------------------------------------- input writers


def _kpts(atoms: Atoms, density: float, slab: bool) -> tuple[int, int, int]:
    lengths = atoms.cell.lengths()
    k = [max(1, int(np.ceil(density / x))) for x in lengths]
    if slab:
        k[2] = 1
    return tuple(k)


def _dipole_centre(atoms: Atoms) -> float:
    z = atoms.get_scaled_positions()[:, 2]
    return float((z.min() + z.max()) / 2)


def write_job(atoms: Atoms, meta: dict, task: str, program: str, d: Path, opts: BatchRequest) -> list[str]:
    """Write one job into directory ``d``. Returns notes."""
    slab = meta["kind"] == "slab"
    kpts = _kpts(atoms, opts.kdensity, slab)
    if not slab:
        # bulk reference: same in-plane mesh as the slabs of this facet
        kpts = _kpts(atoms, opts.kdensity, False)
    fixed = sorted(int(i) for c in atoms.constraints for i in c.get_indices()) if atoms.constraints else []
    notes: list[str] = []
    dip = bool(opts.dipole and slab)
    if program == "qe":
        data = {"control": {"calculation": "relax" if task == "relax" else "scf"},
                "system": {} if opts.spin else {"nspin": 1}}
        if opts.cutoff:
            data["system"].update(ecutwfc=float(opts.cutoff), ecutrho=8 * float(opts.cutoff))
        if dip:
            zc = _dipole_centre(atoms)
            data["control"].update(tefield=True, dipfield=True)
            data["system"].update(edir=3, emaxpos=round((zc + 0.5 - 0.025) % 1.0, 4), eopreg=0.05, eamp=0.0)
        if not opts.spin:
            atoms = atoms.copy()
            atoms.set_initial_magnetic_moments(None)
        calc_writers.write_inputs(atoms, d, "qe", kpts=kpts, input_data=data)
        if not opts.spin:
            p = d / "pw.in"
            txt = p.read_text(encoding="utf-8")
            txt = re.sub(r"^\s*starting_magnetization\(\d+\)\s*=.*\n", "", txt, flags=re.M)
            txt = re.sub(r"^\s*tot_magnetization\s*=.*\n", "", txt, flags=re.M)
            p.write_text(txt, encoding="utf-8", newline="\n")
    elif program == "vasp":
        incar = {"ISIF": 2}
        if task != "relax":
            incar.update(NSW=0, IBRION=-1)
        if not opts.spin:
            incar["ISPIN"] = 1
        if opts.cutoff:
            incar["ENCUT"] = float(opts.cutoff)
        if dip:
            incar.update(LDIPOL=".TRUE.", IDIPOL=3, DIPOL=f"0.5 0.5 {_dipole_centre(atoms):.4f}")
        calc_writers.write_inputs(atoms, d, "vasp", kpts=kpts, incar=incar)
        if not opts.spin:
            p = d / "INCAR"
            p.write_text(re.sub(r"^MAGMOM = .*\n", "", p.read_text(encoding="utf-8"), flags=re.M), encoding="utf-8", newline="\n")
    elif program == "cp2k":
        kw = {"run_type": "GEO_OPT" if task == "relax" else "ENERGY"}
        if opts.cutoff:
            kw["cutoff"] = int(opts.cutoff)
        calc_writers.write_inputs(atoms, d, "cp2k", **kw)
        p = d / "cp2k.inp"
        txt = p.read_text(encoding="utf-8")
        if not opts.spin:
            txt = txt.replace("    UKS .TRUE.\n", "")
        if dip:
            txt = txt.replace("  &DFT\n", "  &DFT\n    SURFACE_DIPOLE_CORRECTION .TRUE.\n", 1)
        if fixed and task == "relax":
            txt += _cp2k_fixed(fixed)
        p.write_text(txt, encoding="utf-8", newline="\n")
        if max(kpts[:2]) > 1:
            notes.append("CP2K runs at the Γ point only: make the in-plane cell large enough "
                         "(for a metal use a 3×3 or 4×4 repeat), and use the same repeat for the bulk.")
    elif program == "siesta":
        write_siesta(atoms, d, task, kpts, fixed if task == "relax" else [], dip, opts)
    elif program == "atk":
        calc_writers.write_inputs(atoms, d, "atk", kpts=kpts, task="relax" if task == "relax" else "scf",
                                  fixed=fixed, slab=slab, spin=bool(opts.spin))
    else:
        raise ValueError(f"Unknown program {program!r}")
    return notes


def _cp2k_fixed(fixed: list[int]) -> str:
    rows = []
    one = [i + 1 for i in fixed]
    for k in range(0, len(one), 12):
        rows.append("      LIST " + " ".join(map(str, one[k:k + 12])))
    return ("&MOTION\n  &CONSTRAINT\n    &FIXED_ATOMS\n" + "\n".join(rows)
            + "\n    &END FIXED_ATOMS\n  &END CONSTRAINT\n&END MOTION\n")


def write_siesta(atoms: Atoms, d: Path, task: str, kpts, fixed: list[int], dipole: bool, opts) -> None:
    """A Siesta fdf for one slab or bulk job (PBE, DZP, Fermi-Dirac 300 K)."""
    d.mkdir(parents=True, exist_ok=True)
    species: list[str] = []
    for s in atoms.get_chemical_symbols():
        if s not in species:
            species.append(s)
    from ase.data import atomic_numbers

    L = [f"# Siesta input written by Reticore Studio (Surface energy tab): {atoms.info.get('name', 'job')}",
         "SystemName        surface energy job", "SystemLabel       siesta", "",
         f"NumberOfAtoms     {len(atoms)}", f"NumberOfSpecies   {len(species)}",
         "%block ChemicalSpeciesLabel"]
    L += [f"  {k + 1}  {atomic_numbers[s]}  {s}" for k, s in enumerate(species)]
    L += ["%endblock ChemicalSpeciesLabel", "", "LatticeConstant   1.0 Ang", "%block LatticeVectors"]
    L += ["  " + "  ".join(f"{x:14.8f}" for x in v) for v in atoms.cell]
    L += ["%endblock LatticeVectors", "", "AtomicCoordinatesFormat  Ang",
          "%block AtomicCoordinatesAndAtomicSpecies"]
    L += ["  " + "  ".join(f"{x:14.8f}" for x in r) + f"  {species.index(s) + 1:3d}"
          for r, s in zip(atoms.positions, atoms.get_chemical_symbols(), strict=True)]
    L += ["%endblock AtomicCoordinatesAndAtomicSpecies", "",
          "PAO.BasisSize     DZP", "PAO.EnergyShift   0.01 Ry", "XC.functional     GGA", "XC.authors        PBE",
          f"Spin              {'polarized' if opts.spin else 'non-polarized'}",
          "ElectronicTemperature  300 K", f"Mesh.Cutoff       {float(opts.cutoff or 300):g} Ry", "",
          "%block kgrid.MonkhorstPack"]
    for i in range(3):
        row = [0, 0, 0]
        row[i] = kpts[i]
        L.append(f"  {row[0]:3d} {row[1]:3d} {row[2]:3d}   0.0")
    L += ["%endblock kgrid.MonkhorstPack", "", "MaxSCFIterations  300", "SCF.DM.Tolerance  1.0e-4",
          "SCF.Mixer.Method  Pulay", "SCF.Mixer.Weight  0.1", "SCF.Mixer.History 6"]
    if dipole:
        L.append("Slab.DipoleCorrection  T")
    if task == "relax":
        L += ["", "MD.TypeOfRun      CG", "MD.Steps          300", "MD.MaxForceTol    0.02 eV/Ang",
              "WriteCoorXmol     T"]
        if fixed:
            L.append("%block Geometry.Constraints")
            one = [i + 1 for i in fixed]
            for k in range(0, len(one), 12):
                L.append("  atom " + " ".join(map(str, one[k:k + 12])))
            L.append("%endblock Geometry.Constraints")
    (d / "siesta.fdf").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")


RUN_LINES = {
    "qe": "mpirun pw.x -in pw.in > pw.out",
    "vasp": "mpirun vasp_std > vasp.out   # add POTCAR first",
    "cp2k": "mpirun cp2k.psmp -i cp2k.inp -o cp2k.out",
    "siesta": "mpirun siesta < siesta.fdf > siesta.out",
    "atk": "mpiexec atkpython atk.py > atk.log",
}


def _readme(program: str, metas: list[dict], notes: list[str]) -> str:
    name = PROGRAMS[program]["label"]
    lines = [
        f"Surface energy batch for {name}, written by Reticore Studio (Surface energy tab).",
        "",
        "One folder per job. Run each folder, then in Studio open the Surface energy tab and use",
        "'Read finished jobs…' on this whole folder (or the output files). The energies fill the",
        "table, the convergence plots and γ. jobs.json lists every job; keep it with the folders.",
        "",
        "Jobs:",
    ]
    for m in metas:
        what = "bulk reference (same in-plane cell and k-mesh as its slabs)" if m["kind"] == "bulk" else (
            f"slab ({' '.join(map(str, m['spec']['hkl']))}), {m['spec']['layers']} layers, "
            f"{m['spec']['vacuum']:g} Å vacuum, {m['natoms']} atoms"
            + (f", bottom {m['fix_bottom']} planes fixed" if m.get("fix_bottom") else "")
            + (", static (no relaxation)" if m.get("task") == "static" else ""))
        lines.append(f"  {m['label']}: {what}")
    lines += ["", "Run (each folder):", "  " + RUN_LINES[program], ""]
    if program == "qe":
        lines += ["Put the pseudopotential files named in pw.in (e.g. Cu.UPF) next to it, or set",
                  "pseudo_dir. Use the same pseudopotentials and ecutwfc for every job, bulk included.", ""]
    if program == "siesta":
        lines += ["Put one pseudopotential per species (e.g. Cu.psml) in each folder.", ""]
    if program == "vasp":
        lines += ["POTCAR is not included: add the same POTCAR to every folder.", ""]
    lines += [
        "Good practice:",
        "  * Relax the bulk lattice constant with the same functional and settings first, and cut",
        "    the slabs from that relaxed bulk. Otherwise the slabs are strained.",
        "  * Keep the cutoff, smearing and in-plane k-mesh the same for slabs and bulk.",
        "  * γ = (E_slab − n·E_bulk) / 2A holds for stoichiometric slabs with two equal faces.",
    ]
    lines += [f"  * {n}" for n in notes]
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------- reading outputs


def read_output(path: Path) -> dict:
    """Energy, convergence and atom count from one output (any supported code)."""
    name = path.name
    text = path.read_text(encoding="utf-8", errors="replace")[:4_000_000]
    if "WELCOME TO SIESTA" in text or re.search(r"^Siesta Version\s*:", text, re.M):
        m = re.findall(r"^siesta:\s+Total\s*=\s*([-+]?\d+\.\d+)", text, re.M)
        if not m:
            m = re.findall(r"^siesta: E_KS\(eV\)\s*=\s*([-+]?\d+\.\d+)", text, re.M)
        nat = re.search(r"initatomlists: Number of atoms, orbitals, and projectors:\s+(\d+)", text)
        conv = "End of run" in text or "Job completed" in text
        relax_ok = ("outcoor: Relaxed atomic coordinates" in text) or "MD.TypeOfRun" not in text
        return {"code": "siesta", "energy": float(m[-1]) if m else None, "converged": bool(conv and relax_ok),
                "natoms": int(nat.group(1)) if nat else None, "messages": [] if conv else ["run did not finish"]}
    if name.upper().startswith("OUTCAR"):
        tmp = path.parent / "OUTCAR"
        if tmp != path:
            path.rename(tmp)
        res = calc_parsers.read_vasp(tmp.parent)
    elif name == "atk_result.json":
        res = calc_parsers.read_atk(path)
    else:
        res = calc_parsers.read_result(path)
    return {"code": res.code, "energy": res.energy, "converged": bool(res.converged),
            "natoms": len(res.atoms) if res.atoms is not None else None, "messages": list(res.messages)}


def match_job(relpath: str, info: dict, jobs: list[dict]) -> str | None:
    """The job a file belongs to: by folder name, else by a unique atom count."""
    parts = re.split(r"[\\/]", relpath)
    labels = sorted((j["label"] for j in jobs), key=len, reverse=True)
    for part in reversed(parts[:-1]):
        for lab in labels:
            if part == lab:
                return lab
    for lab in labels:
        if lab in relpath:
            return lab
    if info.get("natoms"):
        hits = [j["label"] for j in jobs if j.get("natoms") == info["natoms"]]
        if len(hits) == 1:
            return hits[0]
    return None


OUTPUT_NAMES = ("OUTCAR", "pw.out", "cp2k.out", "siesta.out", "atk_result.json")


def _is_output(name: str, text_head: str) -> bool:
    if name in OUTPUT_NAMES or name.upper().startswith("OUTCAR"):
        return True
    if name.endswith((".out", ".log")):
        return any(k in text_head for k in ("Program PWSCF", "CP2K|", "WELCOME TO SIESTA", "Siesta Version", "vasp."))
    return False


# --------------------------------------------------------------------------- router


def make_router() -> APIRouter:
    r = APIRouter(prefix="/api/surfen")

    @r.get("/info")
    def info():
        return {"programs": PROGRAMS, "molecular": MOLECULAR,
                "presets": {k: v[0] for k, v in _presets().items()},
                "emt_metals": list(SE.EMT_METALS), "j_per_ev_a2": SE.EV_A2_TO_J_M2}

    @r.get("/preset/{name}")
    def preset(name: str):
        p = _presets().get(name)
        if p is None:
            raise HTTPException(404, f"No bulk crystal called {name}")
        a = p[1]()
        return view_model(a, f"{name} bulk")

    @r.post("/unit")
    def unit(req: UnitRequest):
        try:
            u = S.oriented_unit(_bulk(req.structure), req.hkl)
        except Exception as exc:
            raise _bad(exc) from exc
        out = u.to_dict()
        # what each termination gives (bottom face, top face, polarity) for a 3-layer slab
        terms = []
        bulk = _bulk(req.structure)
        for t in range(len(u.planes)):
            row = {"termination": t, "plane": u.planes[t].label}
            for sym in (False, True):
                try:
                    s = S.make_slab(bulk, {"hkl": req.hkl, "layers": 3, "vacuum": 10, "termination": t,
                                           "symmetric": sym}, unit=u)
                    row["sym" if sym else "plain"] = {
                        "top": S._top_label(s), "stoichiometric": s.stoichiometric,
                        "faces_equivalent": s.faces_equivalent, "polarity": s.polarity.get("kind"),
                        "tasker": s.polarity.get("tasker")}
                except Exception as exc:  # pragma: no cover - shown in the panel
                    row["sym" if sym else "plain"] = {"error": str(exc)}
            terms.append(row)
        out["terminations"] = terms
        return out

    @r.post("/slab")
    def slab(req: SlabRequest):
        try:
            s = S.make_slab(_bulk(req.structure), req.spec)
        except Exception as exc:
            raise _bad(exc) from exc
        vm = view_model(s.atoms, s.atoms.info.get("name"))
        vm["slab"] = _meta(s)
        vm["slab"]["plane_of_atom"] = s.plane_of_atom
        return vm

    @r.post("/plan")
    def plan(req: PlanRequest):
        try:
            jobs = plan_jobs(_bulk(req.structure), req.specs, req.include_bulk, req.static_twins)
        except Exception as exc:
            raise _bad(exc) from exc
        return {"jobs": [m for _, m, _ in jobs]}

    @r.post("/batch")
    def batch(req: BatchRequest):
        prog = req.program.lower()
        if prog in MOLECULAR:
            raise HTTPException(400, f"{MOLECULAR[prog]} is a molecular code and cannot run a periodic slab. "
                                     "Choose Quantum ESPRESSO, CP2K, SIESTA, VASP or QuantumATK.")
        if prog not in PROGRAMS:
            raise HTTPException(400, f"Unknown program {req.program!r}")
        try:
            bulk = _bulk(req.structure)
            jobs = plan_jobs(bulk, req.specs, req.include_bulk, req.static_twins)
            notes: list[str] = []
            buf = io.BytesIO()
            stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", (req.structure.name or "surface").strip()) or "surface"
            with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
                root = Path(tmp)
                for atoms, meta, task in jobs:
                    d = root / meta["label"]
                    for n in write_job(atoms, meta, task, prog, d, req):
                        if n not in notes:
                            notes.append(n)
                    for p in sorted(d.rglob("*")):
                        if p.is_file():
                            zf.writestr(f"{stem}_{prog}/{meta['label']}/{p.relative_to(d).as_posix()}", p.read_bytes().replace(b"\r\n", b"\n"))
                metas = [m for _, m, _ in jobs]
                manifest = {"program": prog, "bulk": req.structure.model_dump(), "jobs": metas,
                            "settings": {"dipole": req.dipole, "spin": req.spin, "kdensity": req.kdensity,
                                         "cutoff": req.cutoff}}
                zf.writestr(f"{stem}_{prog}/jobs.json", json.dumps(manifest, indent=1))
                zf.writestr(f"{stem}_{prog}/README.txt", _readme(prog, metas, notes))
                zf.writestr(f"{stem}_{prog}/run_all.sh",
                            "#!/bin/sh\n# Run every job in turn (or submit each folder to your queue).\n"
                            "for d in */; do (cd \"$d\" && " + RUN_LINES[prog].split("#")[0].strip() + "); done\n")
        except HTTPException:
            raise
        except Exception as exc:
            raise _bad(exc) from exc
        return {"filename": f"{stem}_{prog}.zip", "content_b64": base64.b64encode(buf.getvalue()).decode(),
                "jobs": metas, "notes": notes}

    @r.post("/read")
    async def read(files: list[UploadFile] = File(...), paths: str = Form("[]"), jobs: str = Form("[]")):
        try:
            rels = json.loads(paths or "[]")
            joblist = json.loads(jobs or "[]")
        except json.JSONDecodeError as exc:
            raise _bad(exc) from exc
        results = []
        manifest = None
        with tempfile.TemporaryDirectory() as tmp:
            for k, f in enumerate(files):
                rel = rels[k] if k < len(rels) and rels[k] else (f.filename or f"file{k}")
                data = await f.read()
                name = Path(rel).name
                if name == "jobs.json":
                    try:
                        manifest = json.loads(data)
                    except Exception:
                        pass
                    continue
                head = data[:20000].decode(errors="replace")
                if not _is_output(name, head):
                    continue
                d = Path(tmp) / f"f{k}"
                d.mkdir()
                p = d / name
                p.write_bytes(data)
                try:
                    info = read_output(p)
                except Exception as exc:
                    results.append({"path": rel, "error": str(exc)})
                    continue
                info["path"] = rel
                results.append(info)
        if manifest and not joblist:
            joblist = manifest.get("jobs", [])
        for res in results:
            if "error" not in res:
                res["job"] = match_job(res["path"], res, joblist)
        return {"results": results, "manifest": manifest}

    @r.post("/analyse")
    def analyse(req: AnalyseRequest):
        try:
            return SE.analyse(req.jobs, req.refs, req.tol_J)
        except Exception as exc:
            raise _bad(exc) from exc

    @r.post("/wulff")
    def wulff(req: WulffRequest):
        try:
            conv, _prim, _sg = S.standard_cells(_bulk(req.structure))
            facets = [(S.reduce_hkl(f["hkl"]), float(f["gamma"])) for f in req.facets if f.get("gamma") is not None]
            return SE.wulff(conv, facets)
        except Exception as exc:
            raise _bad(exc) from exc

    @r.post("/emt")
    def emt(req: EmtRequest):
        bulk = _bulk(req.structure)
        if not SE.emt_supported(bulk.get_chemical_symbols()):
            raise HTTPException(400, "The classroom EMT model covers only Al, Cu, Ag, Au, Ni, Pd and Pt. "
                                     "For other crystals write the inputs and run DFT.")
        try:
            jobs = plan_jobs(bulk, [j["spec"] for j in req.jobs if j.get("kind") == "slab"
                                    and not j.get("static_of")],
                             include_bulk=True,
                             static_twins=any(j.get("static_of") for j in req.jobs))
            out = {}
            for atoms, meta, task in jobs:
                if meta["kind"] == "slab" and len(atoms) > 400:
                    raise ValueError(f"{meta['label']} has {len(atoms)} atoms; the EMT demo stops at 400.")
                out[meta["label"]] = SE.emt_energy(atoms, relax=(task == "relax"))
                out[meta["label"]].pop("positions")
        except Exception as exc:
            raise _bad(exc) from exc
        return {"energies": out,
                "note": "EMT is a simple effective-medium potential for fcc metals, used here so the "
                        "method can be tried in seconds. Its numbers are not DFT: use them to learn the "
                        "workflow, then run the written inputs."}

    return r
