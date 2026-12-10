# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The Tools tab: FrameGap, FrameFlaw, MXHetero and OpenFrameCat without code.

Each tool is a separate package with its own DOI. They are optional: the
Studio starts without them, and ``/api/tools`` reports which ones are
installed so the page can grey out the rest. Every endpoint works on the
structure the window sends, like the rest of the API, except the
OpenFrameCat database, which lives in a per-user data folder so ingested
results survive a restart.
"""

from __future__ import annotations

import base64
import csv
import io
import math
import os
import sys
import tarfile
import tempfile
import zipfile
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np
from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from pydantic import BaseModel, Field

from . import model
from .model import from_dict, view_model

AUTHOR = {"family": "Ullah", "given": "Zakir", "orcid": "0000-0001-8647-1986"}

#: Name, title (from each package's CITATION.cff), DOI and what the panel does.
TOOLS = {
    "framegap": {
        "name": "FrameGap",
        "title": "FrameGap: finding conducting and semiconducting framework materials",
        "doi": "10.5281/zenodo.24993805",
        "repo": "https://github.com/zakir2022/framegap",
        "panel": "Conduction",
        "blurb": "Conduction pathways, band-edge alignment, band-gap screening and HSE06 job bundles.",
    },
    "frameflaw": {
        "name": "FrameFlaw",
        "title": "FrameFlaw: chemically valid defects and edge sites in covalent organic frameworks",
        "doi": "10.5281/zenodo.24993920",
        "repo": "https://github.com/zakir2022/frameflaw",
        "panel": "Defects",
        "blurb": "Linkage detection, symmetry-unique defects, new metal pockets, PXRD and pore metrics.",
    },
    "mxhetero": {
        "name": "MXHetero",
        "title": "MXHetero: framework-on-MXene heterostructures for DFT",
        "doi": "10.5281/zenodo.24994158",
        "repo": "https://github.com/zakir2022/mxhetero",
        "panel": "Interfaces",
        "blurb": "MXene slabs with mixed terminations, lattice matching and DFT input sets.",
    },
    "openframecat": {
        "name": "OpenFrameCat",
        "title": "OpenFrameCat: an open dataset of metal sites in framework catalysts",
        "doi": "10.5281/zenodo.24994484",
        "repo": "https://github.com/zakir2022/openframecat",
        "panel": "Catalysis data",
        "blurb": "Plan and bundle metal-site jobs, collect results, site tables and volcano plots.",
    },
}


def tool_version(key: str) -> str | None:
    """Installed version of a tool, or None when it cannot be imported."""
    try:
        return version(key)
    except PackageNotFoundError:
        pass
    # a frozen app may lack package metadata; the module itself still knows
    try:
        return str(getattr(import_module(key), "__version__", None) or "") or None
    except Exception:
        return None


def citation(key: str) -> dict:
    """Plain-text and BibTeX citation for one tool, for the installed version."""
    t = TOOLS[key]
    ver = tool_version(key) or "0.1.0"
    year = "2026"
    url = f"https://doi.org/{t['doi']}"
    text = (
        f"{AUTHOR['family']}, {AUTHOR['given'][0]}. ({year}). {t['title']} "
        f"(Version {ver}) [Computer software]. Zenodo. {url}"
    )
    bibtex = (
        f"@software{{{key}_{year},\n"
        f"  author    = {{{AUTHOR['family']}, {AUTHOR['given']}}},\n"
        f"  title     = {{{t['title']}}},\n"
        f"  year      = {{{year}}},\n"
        f"  version   = {{{ver}}},\n"
        f"  publisher = {{Zenodo}},\n"
        f"  doi       = {{{t['doi']}}},\n"
        f"  url       = {{{url}}}\n"
        f"}}"
    )
    return {"text": text, "bibtex": bibtex, "url": url}


def tools_info() -> list[dict]:
    out = []
    for key, t in TOOLS.items():
        ver = tool_version(key)
        out.append({"key": key, **t, "version": ver, "available": ver is not None, "cite": citation(key)})
    return out


def data_dir() -> Path:
    """Per-user folder for data the Studio keeps (the OpenFrameCat database)."""
    env = os.environ.get("RETICORE_STUDIO_DATA")
    if env:
        base = Path(env)
    elif sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local") / "ReticoreStudio"
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Application Support" / "ReticoreStudio"
    else:
        base = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local" / "share") / "ReticoreStudio"
    base.mkdir(parents=True, exist_ok=True)
    return base


# ---------------------------------------------------------------- helpers

class Structure(BaseModel):
    name: str | None = None
    symbols: list[str]
    positions: list[list[float]]
    cell: list[list[float]] | None = None
    pbc: list[bool] | bool | None = None


def _atoms(s: Structure):
    return from_dict(s.model_dump())


def _need(key: str):
    if tool_version(key) is None:
        raise HTTPException(400, f"{TOOLS[key]['name']} is not installed")
    return import_module(key)


def clean(x):
    """Make tool output JSON-safe: numpy to Python, NaN and inf to None."""
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        x = float(x)
        return x if math.isfinite(x) else None
    return x


def zip_dir(folder: Path, top: str) -> str:
    """Zip ``folder`` with its files under ``top/`` and return it base64-encoded."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(folder.rglob("*")):
            if p.is_file():
                z.write(p, f"{top}/{p.relative_to(folder).as_posix()}")
    return base64.b64encode(buf.getvalue()).decode()


def _safe_extract(data: bytes, filename: str, dest: Path) -> Path:
    """Unpack an uploaded .zip or .tar.gz bundle, refusing paths that leave ``dest``."""
    dest = dest.resolve()

    def inside(name: str) -> bool:
        target = (dest / name).resolve()
        return target == dest or dest in target.parents

    low = filename.lower()
    if low.endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for n in z.namelist():
                if not inside(n):
                    raise HTTPException(400, f"unsafe path in archive: {n}")
            z.extractall(dest)
    elif low.endswith((".tar.gz", ".tgz", ".tar")):
        with tarfile.open(fileobj=io.BytesIO(data)) as t:
            for m in t.getmembers():
                if not inside(m.name) or m.issym() or m.islnk() or m.isdev():
                    raise HTTPException(400, f"unsafe entry in archive: {m.name}")
            if hasattr(tarfile, "data_filter"):
                t.extractall(dest, filter="data")
            else:
                t.extractall(dest)
    else:
        raise HTTPException(400, "Choose the bundle as a .zip or .tar.gz archive")
    # a bundle archive usually holds one top folder
    kids = [p for p in dest.iterdir() if not p.name.startswith(".")]
    return kids[0] if len(kids) == 1 and kids[0].is_dir() else dest


def _vm(atoms, name: str | None = None) -> dict:
    return view_model(atoms, name)


# ---------------------------------------------------------------- requests

class StructReq(BaseModel):
    structure: Structure


class EdgesReq(BaseModel):
    vbm: float
    cbm: float
    pH: float = 7.0


class GapBundleReq(BaseModel):
    structures: list[Structure]
    meta: list[dict] = Field(default_factory=list)
    functional: str = "hse06"
    relax: bool = False
    bands: bool = True
    kdensity: float = 20.0


class ModelCofReq(BaseModel):
    linkage: str = "imine"
    layers: int = 1


class DefectsReq(BaseModel):
    structure: Structure
    kinds: list[str] = ["hydrolysis", "missing_linker", "missing_node"]


class PxrdReq(BaseModel):
    structure: Structure
    wavelength: float = 1.5406
    two_theta_min: float = 2.0
    two_theta_max: float = 40.0
    pores: bool = True


class DefectBundleReq(BaseModel):
    structure: Structure
    kinds: list[str] = ["hydrolysis", "missing_linker", "missing_node"]
    code: str = "vasp"


class MxeneReq(BaseModel):
    mxene: str = "Ti3C2"
    termination: str | dict[str, float] = "O"
    size: list[int] = [1, 1]


class MatchReq(MxeneReq):
    top: str = "cof366"          # current | cof366 | c2n | graphene
    metal: str = "Co"
    structure: Structure | None = None
    max_strain: float = 0.03
    max_atoms: int = 1000
    sort: str = "atoms"


class StackReq(MatchReq):
    index: int = 0
    distance: float = 3.2
    top_layers: int = 1
    both_sides: bool = False


class MxInputsReq(StackReq):
    code: str = "vasp"
    task: str = "relax"


class PlanReq(BaseModel):
    structure: Structure
    metals: list[str] = ["Mn", "Fe", "Co", "Ni", "Cu", "Zn"]
    reactions: list[str] = ["HER", "CO2RR_CO", "NO3RR_NH3"]
    budget: int | None = None


class TableReq(BaseModel):
    database: str = "main"          # main | demo
    reactions: list[str] = ["HER", "CO2RR_CO", "NO3RR_NH3"]
    pH: float = 0.0


# ---------------------------------------------------------------- router

def make_router() -> APIRouter:
    r = APIRouter()
    gap_models: dict[str, object] = {}

    @r.get("/api/tools")
    def tools():
        return {"tools": tools_info()}

    # ------------------------------------------------ FrameGap

    @r.post("/api/framegap/pathway")
    def fg_pathway(req: StructReq):
        _need("framegap")
        from framegap import classify_pathway
        from framegap.graph import build_graph
        from framegap.pathway import conjugated_atoms

        atoms = _atoms(req.structure)
        try:
            g = build_graph(atoms)
            res = classify_pathway(atoms, g)
            conj = np.flatnonzero(conjugated_atoms(atoms, g))
        except Exception as exc:
            raise HTTPException(400, f"Could not classify this structure: {exc}") from exc
        return {"pathway": clean(res.to_dict()), "conjugated": [int(i) for i in conj]}

    @r.post("/api/framegap/edges")
    def fg_edges(req: EdgesReq):
        _need("framegap")
        from framegap import edges

        if req.cbm <= req.vbm:
            raise HTTPException(400, "The conduction band minimum must lie above the valence band maximum")
        al = edges.align(req.vbm, req.cbm, pH=req.pH)
        rows = [
            {"couple": a.couple, "kind": a.kind, "level": a.level, "driving_force": a.driving_force,
             "ok": a.driving_force >= 0}
            for a in al.values()
        ]
        tasks = {t: edges.task_score(req.vbm, req.cbm, t, req.pH) for t in edges.TASKS}
        return clean({"gap": req.cbm - req.vbm, "couples": rows, "tasks": tasks})

    @r.post("/api/framegap/model")
    async def fg_model(file: UploadFile = File(...)):
        """Load a saved FrameGap model (.joblib) for this session."""
        _need("framegap")
        from framegap.model import GapModel

        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "model.joblib"
            p.write_bytes(await file.read())
            try:
                m = GapModel.load(p)
            except Exception as exc:
                raise HTTPException(400, f"Not a FrameGap model: {exc}") from exc
        gap_models["current"] = m
        return {"loaded": file.filename, "target": m.target, "n_train": None if m.y_train is None else len(m.y_train),
                "history": clean(m.history)}

    @r.post("/api/framegap/train")
    async def fg_train(file: UploadFile = File(...), label: str = Form("band_gap")):
        """Train a model from a CSV with FrameGap's feature columns and a gap column."""
        _need("framegap")
        from framegap.features import FEATURE_NAMES
        from framegap.model import GapModel

        text = (await file.read()).decode("utf-8-sig", errors="replace")
        rows = list(csv.DictReader(io.StringIO(text)))
        if not rows:
            raise HTTPException(400, "The CSV file is empty")
        cols = set(rows[0])
        missing = [f for f in FEATURE_NAMES if f not in cols]
        if missing:
            raise HTTPException(400, f"The CSV lacks {len(missing)} feature columns (e.g. {', '.join(missing[:3])}); "
                                     "make it with 'framegap featurize'")
        if label not in cols:
            raise HTTPException(400, f"No '{label}' column in the CSV")

        def num(v):
            try:
                return float(v)
            except (TypeError, ValueError):
                return math.nan

        X = np.array([[num(row[f]) for f in FEATURE_NAMES] for row in rows])
        y = np.array([num(row[label]) for row in rows])
        ok = ~np.isnan(y) & ~np.isnan(X).any(axis=1)
        if ok.sum() < 10:
            raise HTTPException(400, f"Only {int(ok.sum())} complete rows; at least 10 are needed")
        m = GapModel(target=label).fit(X[ok], y[ok], label=f"train({label})")
        gap_models["current"] = m
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "gap_model.joblib"
            m.save(p)
            b64 = base64.b64encode(p.read_bytes()).decode()
        return {"trained_on": int(ok.sum()), "target": label, "filename": "gap_model.joblib", "content_b64": b64}

    @r.post("/api/framegap/screen")
    async def fg_screen(files: list[UploadFile] = File(...)):
        """Screen many structure files: pathways, descriptors and, with a model, gaps and ranks."""
        _need("framegap")
        from framegap.screen import predict_rows, rank, screen_folder

        with tempfile.TemporaryDirectory() as d:
            for f in files:
                name = Path(f.filename or "structure.cif").name
                (Path(d) / name).write_bytes(await f.read())
            rows = screen_folder(d, None, n_jobs=1, with_sites=True)
            m = gap_models.get("current")
            if m is not None:
                predict_rows(rows, m)
                rank([x for x in rows if not math.isnan(float(x.get("ml_gap", math.nan)))])
        keep = ("name", "file", "formula", "natoms", "pathway", "dimensionality", "ml_gap", "ml_gap_std",
                "score_conductor", "rank_conductor", "score_photocatalyst", "rank_photocatalyst", "error")
        out = []
        for row in rows:
            d_ = {k: row.get(k) for k in keep if k in row}
            d_["file"] = row.get("file") or row.get("name")
            if row.get("n_anchor_sites") is not None:
                d_["sites"] = row["n_anchor_sites"]
            out.append(d_)
        return {"rows": clean(out), "model": m is not None}

    @r.post("/api/framegap/bundle")
    def fg_bundle(req: GapBundleReq):
        _need("framegap")
        from framegap.bundle import write_bundle

        if not req.structures:
            raise HTTPException(400, "Nothing to bundle")
        entries = []
        for i, s in enumerate(req.structures):
            meta = req.meta[i] if i < len(req.meta) else {}
            entries.append(((s.name or f"structure{i + 1}").replace(" ", "_"), _atoms(s), meta))
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "framegap-bundle"
            try:
                write_bundle(entries, out, functional=req.functional, relax=req.relax, bands=req.bands,
                             kdensity=req.kdensity)
            except Exception as exc:
                raise HTTPException(400, f"Could not write the bundle: {exc}") from exc
            return {"filename": "framegap-bundle.zip", "content_b64": zip_dir(out, "framegap-bundle"),
                    "n": len(entries)}

    # ------------------------------------------------ FrameFlaw

    @r.get("/api/frameflaw/linkages")
    def ff_linkages():
        ff = _need("frameflaw")
        return {"linkages": list(ff.LINKAGES),
                "kinds": ["hydrolysis", "missing_linker", "missing_node", "edge", "stacking_fault"]}

    @r.post("/api/frameflaw/model")
    def ff_model(req: ModelCofReq):
        ff = _need("frameflaw")
        try:
            atoms = ff.model_cof(req.linkage, layers=req.layers)
        except Exception as exc:
            raise HTTPException(400, str(exc)) from exc
        return _vm(atoms, f"model {req.linkage} COF")

    def _framework(s: Structure):
        ff = _need("frameflaw")
        try:
            return ff.Framework(_atoms(s))
        except Exception as exc:
            raise HTTPException(400, f"FrameFlaw could not read this framework: {exc}") from exc

    @r.post("/api/frameflaw/describe")
    def ff_describe(req: StructReq):
        return clean(_framework(req.structure).describe())

    @r.post("/api/frameflaw/defects")
    def ff_defects(req: DefectsReq):
        ff = _need("frameflaw")
        fw = _framework(req.structure)
        try:
            defects = fw.enumerate(req.kinds)
        except Exception as exc:
            raise HTTPException(400, f"Could not build defects: {exc}") from exc
        out = []
        for d in defects:
            try:
                pockets = ff.find_defect_pockets(d)
            except Exception:
                pockets = []
            out.append({
                "label": d.label, "kind": d.kind, "linkage": d.linkage, "multiplicity": d.multiplicity,
                "released": [m.get_chemical_formula() if hasattr(m, "get_chemical_formula") else str(m)
                             for m in d.released],
                "added": len(d.added), "n_bonds_broken": d.n_bonds_broken,
                "center": d.center,
                "pockets": [{"kind": p.kind, "center": p.center, "donors": list(p.donors)} for p in pockets],
                "model": _vm(d.atoms, f"{req.structure.name or 'framework'} {d.label}"),
            })
        return clean({"defects": out})

    @r.post("/api/frameflaw/pxrd")
    def ff_pxrd(req: PxrdReq):
        ff = _need("frameflaw")
        atoms = _atoms(req.structure)
        if not atoms.pbc.all():
            raise HTTPException(400, "PXRD needs a periodic structure with a unit cell")
        try:
            pat = ff.powder_pattern(atoms, wavelength=req.wavelength,
                                    two_theta=(req.two_theta_min, req.two_theta_max))
            pores = ff.pore_metrics(atoms) if req.pores else None
        except Exception as exc:
            raise HTTPException(400, str(exc)) from exc
        tt, inten = np.asarray(pat.two_theta), np.asarray(pat.intensity)
        step = max(1, len(tt) // 900)
        peaks = []
        for p in list(pat.peaks)[:30]:
            if isinstance(p, dict):
                peaks.append(p)
            else:
                peaks.append(getattr(p, "__dict__", None) or list(p))
        return clean({
            "two_theta": tt[::step], "intensity": inten[::step], "peaks": peaks, "wavelength": pat.wavelength,
            "pores": None if pores is None else {
                "largest_cavity_diameter": pores.largest_cavity_diameter,
                "void_fraction": pores.void_fraction,
                "accessible_fraction": pores.accessible_fraction,
                "probe": pores.probe,
            },
        })

    @r.post("/api/frameflaw/bundle")
    def ff_bundle(req: DefectBundleReq):
        from frameflaw import bundles

        fw = _framework(req.structure)
        defects = fw.enumerate(req.kinds)
        if not defects:
            raise HTTPException(400, "No defects of the chosen kinds")
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "frameflaw-defects"
            try:
                bundles.defect_bundle(fw.atoms, defects, out, code=req.code)
            except Exception as exc:
                raise HTTPException(400, f"Could not write the bundle: {exc}") from exc
            return {"filename": "frameflaw-defects.zip", "content_b64": zip_dir(out, "frameflaw-defects"),
                    "n": len(defects)}

    # ------------------------------------------------ MXHetero

    @r.get("/api/mxhetero/options")
    def mx_options():
        mx = _need("mxhetero")
        return {"mxenes": list(mx.MXENES), "terminations": ["O", "OH", "F"],
                "presets": clean(mx.REPORTED_TERMINATIONS)}

    def _mxene(req: MxeneReq):
        mx = _need("mxhetero")
        term = req.termination
        if isinstance(term, str) and term in mx.REPORTED_TERMINATIONS:
            term = dict(mx.REPORTED_TERMINATIONS[term])
        try:
            return mx.build_mxene(req.mxene, term, size=tuple(req.size))
        except Exception as exc:
            raise HTTPException(400, f"Could not build the MXene: {exc}") from exc

    def _top(req: MatchReq):
        mx = _need("mxhetero")
        try:
            if req.top == "current":
                if req.structure is None:
                    raise HTTPException(400, "Load a framework layer first")
                return mx.as_layer(_atoms(req.structure))
            if req.top == "cof366":
                return mx.cof366(req.metal)
            if req.top == "c2n":
                return mx.c2n()
            if req.top == "graphene":
                return mx.graphene()
        except HTTPException:
            raise
        except Exception as exc:
            raise HTTPException(400, f"Could not use this layer: {exc}") from exc
        raise HTTPException(400, f"Unknown top layer {req.top}")

    def _matches(req: MatchReq):
        mx = _need("mxhetero")
        bottom, top = _mxene(req), _top(req)
        try:
            ms = mx.match_layers(bottom, top, max_strain=req.max_strain, max_atoms=req.max_atoms, sort=req.sort)
        except Exception as exc:
            raise HTTPException(400, f"Lattice matching failed: {exc}") from exc
        return bottom, top, ms

    @r.post("/api/mxhetero/mxene")
    def mx_mxene(req: MxeneReq):
        name = req.termination if isinstance(req.termination, str) else "mixed"
        return _vm(_mxene(req), f"{req.mxene}-{name}")

    @r.post("/api/mxhetero/matches")
    def mx_matches(req: MatchReq):
        _, _, ms = _matches(req)
        rows = [{"index": i, "angle": m.angle, "strain_top": m.max_strain_top, "strain_bottom": m.max_strain_bottom,
                 "n_top": m.n_top, "n_bottom": m.n_bottom, "n_atoms": m.n_atoms, "summary": m.summary()}
                for i, m in enumerate(ms[:40])]
        return clean({"matches": rows})

    def _stack(req: StackReq):
        mx = _need("mxhetero")
        bottom, top, ms = _matches(req)
        if not 0 <= req.index < len(ms):
            raise HTTPException(400, "Pick a match from the list")
        try:
            return mx.stack(bottom, top, ms[req.index], distance=req.distance, top_layers=req.top_layers,
                            both_sides=req.both_sides)
        except Exception as exc:
            raise HTTPException(400, f"Could not stack the layers: {exc}") from exc

    @r.post("/api/mxhetero/stack")
    def mx_stack(req: StackReq):
        return _vm(_stack(req), f"{req.mxene}/{req.top} interface")

    @r.post("/api/mxhetero/inputs")
    def mx_inputs(req: MxInputsReq):
        mx = _need("mxhetero")
        atoms = _stack(req)
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "mxhetero-interface"
            try:
                mx.write_interface_set(atoms, out, code=req.code, task=req.task)
            except Exception as exc:
                raise HTTPException(400, f"Could not write the inputs: {exc}") from exc
            return {"filename": f"mxhetero-{req.code}-{req.task}.zip",
                    "content_b64": zip_dir(out, "mxhetero-interface")}

    # ------------------------------------------------ OpenFrameCat

    def _plan(req: PlanReq, folder: Path):
        _need("openframecat")
        from openframecat import sampling

        p = folder / f"{(req.structure.name or 'framework').replace(' ', '_')}.cif"
        p.write_bytes(model.export(_atoms(req.structure), "CIF")[1])
        fw = sampling.Framework(name=p.stem, path=str(p))
        try:
            jobs = sampling.make_plan([fw], metals=req.metals, reactions=req.reactions)
        except Exception as exc:
            raise HTTPException(400, f"Could not plan jobs: {exc}") from exc
        report = None
        if req.budget:
            jobs, report = sampling.trim(jobs, req.budget)
        if not jobs:
            raise HTTPException(400, "No metal sites found (OpenFrameCat looks for N4 pockets)")
        return jobs, report or {"summary": sampling.summarize(jobs)}

    @r.get("/api/openframecat/options")
    def ofc_options():
        _need("openframecat")
        from openframecat import sampling

        return {"metals": list(sampling.DEFAULT_METALS), "reactions": list(sampling.DEFAULT_REACTIONS),
                "database": str(data_dir() / "openframecat.db")}

    @r.post("/api/openframecat/plan")
    def ofc_plan(req: PlanReq):
        from openframecat import sampling

        with tempfile.TemporaryDirectory() as d:
            jobs, _ = _plan(req, Path(d))
            return clean(sampling.summarize(jobs))

    @r.post("/api/openframecat/bundle")
    def ofc_bundle(req: PlanReq):
        from openframecat.bundle import write_bundle

        with tempfile.TemporaryDirectory() as d:
            jobs, report = _plan(req, Path(d))
            out = Path(d) / "openframecat-bundle"
            try:
                write_bundle(jobs, out, report=clean(report))
            except Exception as exc:
                raise HTTPException(400, f"Could not write the bundle: {exc}") from exc
            return {"filename": "openframecat-bundle.zip", "content_b64": zip_dir(out, "openframecat-bundle"),
                    "n": len(jobs)}

    def _db(which: str):
        _need("openframecat")
        from openframecat import Database

        if which == "demo":
            p = data_dir() / "openframecat-demo.db"
            if not p.exists():
                from openframecat.demo import make_demo_db

                return make_demo_db(p)
            return Database(p)
        return Database(data_dir() / "openframecat.db")

    @r.post("/api/openframecat/ingest")
    async def ofc_ingest(file: UploadFile = File(...), lenient: bool = Form(False)):
        db = _db("main")
        data = await file.read()
        with tempfile.TemporaryDirectory() as d:
            root = _safe_extract(data, file.filename or "bundle.zip", Path(d))
            try:
                rep = db.ingest_bundle(root, strict=not lenient)
            except Exception as exc:
                raise HTTPException(400, f"Could not read this bundle: {exc}") from exc
        rejected = getattr(rep, "rejected", {}) or {}
        return clean({"summary": rep.summary(), "rejected": {k: list(v) for k, v in list(rejected.items())[:50]},
                      "stats": db.stats()})

    @r.post("/api/openframecat/table")
    def ofc_table(req: TableReq):
        from openframecat import site_table

        db = _db(req.database)
        try:
            stats = db.stats()
            rows = site_table(db, reactions=tuple(req.reactions), pH=req.pH) if stats.get("records") else []
        except Exception as exc:
            raise HTTPException(400, f"Could not build the site table: {exc}") from exc
        return clean({"rows": rows, "stats": stats, "synthetic": req.database == "demo"})

    return r
