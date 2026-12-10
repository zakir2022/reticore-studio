"""HTTP API behind the Reticore Studio window.

The server is stateless: the window sends the current structure with every
request and gets a new view model back. It only listens on 127.0.0.1, and
when started from the launcher every API call must carry the per-session
token, so other programs on the machine cannot drive it.
"""

from __future__ import annotations

import base64
import io
import re
import tempfile
import warnings
import zipfile
from pathlib import Path

import numpy as np
from fastapi import FastAPI, File, HTTPException, Request, UploadFile
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

import reticore
from reticore import adsorbates as ads_mod
from reticore import che, molcalc, reactions
from reticore.calc import parsers as calc_parsers
from reticore.calc import writers as calc_writers
from reticore.data import available as example_names
from reticore.data import example_path
from reticore.sites import Site, find_sites, unique_sites
from reticore.metalate import place_metal
from reticore.spin import unpaired_electron_options

from . import __version__, model, tools
from .model import FORMATS, from_dict, view_model

STATIC = Path(__file__).parent / "static"

#: Calculation programs offered in the Calculation panel.
PROGRAMS = {
    "vasp": {"label": "VASP", "periodic": True, "kind": "periodic"},
    "qe": {"label": "Quantum ESPRESSO", "periodic": True, "kind": "periodic"},
    "cp2k": {"label": "CP2K", "periodic": True, "kind": "periodic"},
    "orca": {"label": "ORCA", "periodic": False, "kind": "molecular"},
    "gaussian": {"label": "Gaussian", "periodic": False, "kind": "molecular"},
    "gamess": {"label": "GAMESS (also for XMVB Cloud)", "periodic": False, "kind": "molecular"},
}

#: Default free energies (eV) of gas references for the free-energy diagram panel.
GAS_DEFAULTS = {"H2": -6.77, "H2O": -14.22, "CO2": -22.96, "CO": -14.43, "NH3": -19.54}


class Structure(BaseModel):
    name: str | None = None
    symbols: list[str]
    positions: list[list[float]]
    cell: list[list[float]] | None = None
    pbc: list[bool] | bool | None = None


class EditRequest(BaseModel):
    structure: Structure
    op: str
    args: dict = Field(default_factory=dict)


class SitesRequest(BaseModel):
    structure: Structure
    kinds: list[str] = ["macrocycle", "chelate", "oms"]
    unique: bool = True


class MetalateRequest(BaseModel):
    structure: Structure
    site: dict
    element: str
    oxidation_state: int = 2


class AdsorbateRequest(BaseModel):
    structure: Structure
    metal_index: int
    name: str
    normal: list[float] | None = None


class InputsRequest(BaseModel):
    structure: Structure
    program: str
    options: dict = Field(default_factory=dict)


class ExportRequest(BaseModel):
    structure: Structure
    format: str


class FedRequest(BaseModel):
    pathway: str
    energies: dict[str, float]
    gas: dict[str, float] = Field(default_factory=lambda: dict(GAS_DEFAULTS))
    U: float = 0.0
    pH: float = 0.0
    corrections: dict[str, float] = Field(default_factory=dict)


class SpinRequest(BaseModel):
    element: str
    oxidation_state: int = 2


def _atoms(s: Structure):
    return from_dict(s.model_dump())


def _bad(exc: Exception) -> HTTPException:
    return HTTPException(status_code=400, detail=str(exc))


def create_app(token: str | None = None, on_ready=None) -> FastAPI:
    """Build the API. ``on_ready`` is called when the page reports it is up."""
    app = FastAPI(title="Reticore Studio", version=__version__)

    @app.middleware("http")
    async def check_token(request: Request, call_next):
        if token and request.url.path.startswith("/api/"):
            if request.headers.get("x-studio-token") != token:
                return JSONResponse({"detail": "Not allowed"}, status_code=403)
        return await call_next(request)

    @app.get("/")
    def index():
        return FileResponse(STATIC / "index.html")

    app.mount("/static", StaticFiles(directory=STATIC), name="static")
    app.include_router(tools.make_router())

    # ------------------------------------------------------------ info

    @app.post("/api/ready")
    def ready():
        if on_ready is not None:
            on_ready()
        return {"ok": True}

    @app.get("/api/info")
    def info():
        return {
            "version": __version__,
            "reticore": reticore.__version__,
            "examples": example_names(),
            "formats": list(FORMATS),
            "programs": PROGRAMS,
            "adsorbates": ads_mod.available(),
            "pathways": {
                name: {
                    "description": pw.description,
                    "states": [s.label for s in pw.states],
                    "keys": ["*"] + [f"*{a}" for a in pw.adsorbates],
                    "gas": sorted(
                        {g for s in pw.states for g in (*s.gas_in, *s.gas_out)} | {"H2"}
                    ),
                }
                for name, pw in reactions.PATHWAYS.items()
            },
            "gas_defaults": GAS_DEFAULTS,
        }

    # ------------------------------------------------------------ structures

    @app.get("/api/example/{name}")
    def example(name: str):
        try:
            from ase.io import read

            atoms = read(example_path(name))
        except KeyError as exc:
            raise HTTPException(404, str(exc)) from exc
        return view_model(atoms, name)

    @app.post("/api/open")
    async def open_file(file: UploadFile = File(...)):
        data = await file.read()
        try:
            atoms = model.read_upload(file.filename or "structure", data)
        except Exception as exc:
            raise HTTPException(400, f"Could not read {file.filename}: {exc}") from exc
        return view_model(atoms)

    @app.post("/api/model")
    def rebuild(s: Structure):
        return view_model(_atoms(s), s.name)

    @app.post("/api/edit")
    def edit(req: EditRequest):
        try:
            atoms = model.edit(_atoms(req.structure), req.op, req.args)
        except (ValueError, IndexError, KeyError) as exc:
            raise _bad(exc) from exc
        return view_model(atoms, req.structure.name)

    @app.post("/api/export")
    def export(req: ExportRequest):
        atoms = _atoms(req.structure)
        if req.structure.name:
            atoms.info["name"] = req.structure.name
        try:
            name, data = model.export(atoms, req.format)
        except Exception as exc:
            raise _bad(exc) from exc
        return {"filename": name, "content_b64": base64.b64encode(data).decode()}

    # ------------------------------------------------------------ sites

    @app.post("/api/sites")
    def sites(req: SitesRequest):
        atoms = _atoms(req.structure)
        found = find_sites(atoms, kinds=req.kinds)
        if req.unique and found:
            try:
                found = unique_sites(atoms, found)
            except Exception:
                pass
        return {"sites": [s.to_dict() for s in found]}

    @app.post("/api/metalate")
    def metalate(req: MetalateRequest):
        atoms = _atoms(req.structure)
        try:
            site = Site.from_dict(req.site)
            res = place_metal(atoms, site, req.element.capitalize(), req.oxidation_state)
        except Exception as exc:
            raise _bad(exc) from exc
        vm = view_model(res.atoms, req.structure.name)
        vm["metal_index"] = res.metal_index
        vm["formal_charge"] = res.formal_charge
        vm["removed_hydrogens"] = res.removed_hydrogens
        vm["normal"] = [float(x) for x in site.normal]
        try:
            vm["spin_options"] = list(unpaired_electron_options(res.element, req.oxidation_state))
        except Exception:
            vm["spin_options"] = []
        return vm

    @app.post("/api/adsorbate")
    def adsorbate(req: AdsorbateRequest):
        atoms = _atoms(req.structure)
        normal = np.asarray(req.normal if req.normal else [0, 0, 1], float)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                out = ads_mod.add_adsorbate(atoms, req.metal_index, req.name, normal)
            except Exception as exc:
                raise _bad(exc) from exc
        vm = view_model(out, req.structure.name)
        vm["notes"] = [str(w.message) for w in caught]
        return vm

    @app.post("/api/spin")
    def spin(req: SpinRequest):
        try:
            return {"unpaired": list(unpaired_electron_options(req.element, req.oxidation_state))}
        except Exception as exc:
            raise _bad(exc) from exc

    # ------------------------------------------------------------ calculation inputs

    def _write_inputs(req: InputsRequest) -> dict[str, bytes]:
        atoms = _atoms(req.structure)
        prog = req.program.lower()
        opt = dict(req.options)
        if prog not in PROGRAMS:
            raise ValueError(f"Unknown program {prog!r}")
        if PROGRAMS[prog]["periodic"] and not atoms.pbc.any():
            raise ValueError(
                f"{PROGRAMS[prog]['label']} needs a periodic cell. "
                "Use Build > Put in a box or load a crystal first."
            )
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp) / "job"
            if prog in calc_writers.WRITERS:
                kw = {}
                for key in ("charge", "unpaired", "metal_index"):
                    if opt.get(key) not in (None, ""):
                        kw[key] = int(opt[key])
                if opt.get("kpts"):
                    kw["kpts"] = tuple(int(k) for k in opt["kpts"])
                if prog == "cp2k":
                    for key in ("run_type", "basis"):
                        if opt.get(key):
                            kw[key] = opt[key]
                    if opt.get("cutoff"):
                        kw["cutoff"] = int(opt["cutoff"])
                if prog == "vasp" and opt.get("incar"):
                    kw["incar"] = dict(opt["incar"])
                if prog == "qe" and opt.get("relax"):
                    kw["input_data"] = {"control": {"calculation": "relax"}}
                calc_writers.write_inputs(atoms, d, prog, **kw)
            else:
                kw = {
                    "charge": int(opt.get("charge") or 0),
                    "multiplicity": int(opt.get("multiplicity") or 1),
                    "opt": bool(opt.get("opt", False)),
                }
                if opt.get("method"):
                    kw["method"] = opt["method"]
                if opt.get("basis"):
                    kw["basis"] = opt["basis"]
                if opt.get("tddft"):
                    kw["tddft"] = int(opt["tddft"])
                name = atoms.info.get("name") or "job"
                if prog == "orca":
                    if opt.get("nprocs"):
                        kw["nprocs"] = int(opt["nprocs"])
                    molcalc.write_orca(atoms, d / f"{name}.inp", **kw)
                elif prog == "gaussian":
                    if opt.get("nprocs"):
                        kw["nprocs"] = int(opt["nprocs"])
                    molcalc.write_gaussian(atoms, d / f"{name}.gjf", **kw)
                else:
                    if opt.get("solvent"):
                        kw["solvent"] = opt["solvent"]
                    molcalc.write_gamess(atoms, d / f"{name}.inp", **kw)
            return {
                str(p.relative_to(d)): p.read_bytes() for p in sorted(d.rglob("*")) if p.is_file()
            }

    @app.post("/api/inputs")
    def inputs(req: InputsRequest):
        try:
            files = _write_inputs(req)
        except Exception as exc:
            raise _bad(exc) from exc
        notes = []
        if req.program.lower() == "vasp":
            notes.append("POTCAR is not included: add the POTCAR files from your VASP licence.")
        if req.program.lower() == "qe":
            notes.append("Put the pseudopotential files named in pw.in next to it.")
        return {
            "files": {k: v.decode(errors="replace") for k, v in files.items()},
            "notes": notes,
        }

    @app.post("/api/inputs/zip")
    def inputs_zip(req: InputsRequest):
        try:
            files = _write_inputs(req)
        except Exception as exc:
            raise _bad(exc) from exc
        buf = io.BytesIO()
        stem = (req.structure.name or "job").replace(" ", "_")
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
            for name, data in files.items():
                zf.writestr(f"{stem}_{req.program}/{name}", data)
        return {
            "filename": f"{stem}_{req.program}.zip",
            "content_b64": base64.b64encode(buf.getvalue()).decode(),
        }

    # ------------------------------------------------------------ results

    @app.post("/api/result")
    async def result(file: UploadFile = File(...)):
        data = await file.read()
        fname = Path(file.filename or "output").name
        text = data[:400000].decode(errors="replace")
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / fname
            p.write_bytes(data)
            try:
                out = _parse_result(p, fname, text)
            except Exception as exc:
                raise HTTPException(400, f"Could not read {fname}: {exc}") from exc
        out["filename"] = fname
        return out

    @app.post("/api/fed")
    def fed(req: FedRequest):
        try:
            diag = che.free_energy_diagram(
                req.pathway, req.energies, req.gas, U=req.U, pH=req.pH,
                corrections=req.corrections,
            )
            lim = che.limiting_potential(
                req.pathway, req.energies, req.gas, pH=req.pH, corrections=req.corrections
            )
        except Exception as exc:
            raise _bad(exc) from exc
        lim.pop("diagram", None)
        return {"diagram": [[k, v] for k, v in diag], **lim}

    @app.exception_handler(HTTPException)
    async def http_error(_request, exc: HTTPException):
        return JSONResponse({"detail": exc.detail}, status_code=exc.status_code)

    return app


_IONIC_STEP = re.compile(r"FREE\s+ENERGIE\s+OF\s+(?:THE\s+)?ION-ELECTRON\s+SYSTEM", re.I)


def vasp_ionic_steps(outcar_text: str) -> int:
    """Ionic steps in an OUTCAR, for VASP 5 and VASP 6 wording alike.

    VASP 5 prints "FREE ENERGIE OF THE ION-ELECTRON SYSTEM", which reticore
    0.4.0 does not count (it looks for the line without "THE").
    """
    return len(_IONIC_STEP.findall(outcar_text))


def _parse_result(p: Path, fname: str, text: str) -> dict:
    """Pick the right reticore parser for an uploaded output file."""
    low = fname.lower()
    mol_reader = None
    if "O   R   C   A" in text or "* O R C A *" in text:
        mol_reader = molcalc.read_orca
    elif "Gaussian, Inc." in text or "Entering Gaussian System" in text:
        mol_reader = molcalc.read_gaussian
    elif "GAMESS" in text and ("EXECUTION OF GAMESS" in text or "GAMESS VERSION" in text):
        mol_reader = molcalc.read_gamess
    if mol_reader is not None:
        res = mol_reader(p)
        out = {"kind": "molecular", **res.to_dict()}
        if res.excitations:
            x, y = molcalc.spectrum(res.excitations)
            out["spectrum"] = {"x": np.round(x, 3).tolist(), "y": np.round(y, 6).tolist()}
        structure = None
        if mol_reader is molcalc.read_gamess:
            try:
                structure = view_model(molcalc.read_gamess_geometry(p), p.stem)
            except Exception:
                structure = None
        else:
            try:
                from ase.io import read

                fmt = "gaussian-out" if mol_reader is molcalc.read_gaussian else "orca-output"
                structure = view_model(read(p, format=fmt), p.stem)
            except Exception:
                structure = None
        out["structure"] = structure
        return out

    if low in ("outcar", "vasprun.xml") or low.startswith("outcar"):
        target = p.parent / "OUTCAR" if low.startswith("outcar") else p
        if target != p:
            p.rename(target)
        res = calc_parsers.read_vasp(target.parent)
        steps = vasp_ionic_steps(target.read_text(errors="replace"))
        if steps > (res.n_ionic_steps or 0):
            res.n_ionic_steps = steps
    else:
        res = calc_parsers.read_result(p)
    out = {"kind": "periodic", **res.to_dict()}
    out["structure"] = view_model(res.atoms, p.stem) if res.atoms is not None else None
    return out


app = create_app()
