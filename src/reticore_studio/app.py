# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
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
import time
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

from . import __version__, codes, jobscripts, model, photophys_api, server_api, surface, tools, vibrations
from .codes import potcar as potcar_mod
from .figures import api as figures_api
from .model import FORMATS, from_dict, view_model
from .qtaim_api import make_router as qtaim_router

from . import conditions  # noqa: I001  (kept on its own line so other branches merge cleanly)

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
#: Siesta, Jaguar and QuantumATK carry their own settings form (schema).
PROGRAMS.update({k: {**spec, "kind": "schema"} for k, spec in codes.specs().items()})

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
    conditions: dict = Field(default_factory=dict)


class ClusterRequest(BaseModel):
    profile: dict


class ScriptRequest(BaseModel):
    program: str
    profile: dict
    files: list[str] = Field(default_factory=list)
    name: str | None = None


class PotcarFolder(BaseModel):
    folder: str


class PotcarRequest(BaseModel):
    species: list[str]
    choice: dict[str, str] = Field(default_factory=dict)
    encut: float | None = None
    cell_relax: bool = False
    folder: str | None = None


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
    temperature: float = 298.15
    reference: str = "SHE"


class SpinRequest(BaseModel):
    element: str
    oxidation_state: int = 2


def _atoms(s: Structure):
    return from_dict(s.model_dump())


def _bad(exc: Exception) -> HTTPException:
    return HTTPException(status_code=400, detail=str(exc))


def create_app(
    token: str | None = None,
    on_ready=None,
    config_dir: Path | None = None,
    use_keyring: bool = True,
    system_known_hosts: Path | None = None,
) -> FastAPI:
    """Build the API. ``on_ready`` is called when the page reports it is up.

    ``config_dir`` is where saved settings such as cluster and server
    profiles live (default: the per-user settings folder). ``use_keyring``
    lets the Server window keep passwords in the system keychain;
    ``system_known_hosts`` replaces ``~/.ssh/known_hosts`` (for tests).
    """
    app = FastAPI(title="Reticore Studio", version=__version__)
    clusters = jobscripts.ProfileStore(config_dir)

    @app.middleware("http")
    async def check_token(request: Request, call_next):
        if token and request.url.path.startswith("/api/"):
            if request.headers.get("x-studio-token") != token:
                return JSONResponse({"detail": "Not allowed"}, status_code=403)
        return await call_next(request)

    @app.get("/")
    def index():
        return FileResponse(STATIC / "index.html")

    # Methods paragraph writer (Results tab): its own routes under /api/methods
    from .methods import api as methods_api

    app.include_router(methods_api.make_router())

    from . import ts_api  # the TS tab: NEB, TS searches and IRC
    app.include_router(ts_api.make_router())
    app.mount("/static", StaticFiles(directory=STATIC), name="static")
    from .volumes_api import make_router as volumes_router  # Orbitals tab
    app.include_router(volumes_router())
    from .surface_energy_api import make_router as surface_energy_router  # Surface energy tab
    app.include_router(surface_energy_router())
    app.include_router(tools.make_router())
    app.include_router(figures_api.make_router())
    app.include_router(photophys_api.make_router())
    app.include_router(surface.make_router())
    app.include_router(vibrations.make_router())

    # ------------------------------------------------------------ info

    @app.post("/api/ready")
    def ready():
        if on_ready is not None:
            on_ready()
        return {"ok": True}

    # the MD tab (AIMD analysis and input templates) lives in aimd.py
    from . import aimd

    app.include_router(aimd.make_router())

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
            "schedulers": {k: v[0] for k, v in jobscripts.SCHEDULERS.items()},
            "cluster_programs": {
                k: {"label": s.label, "exe": s.exe, "layout": s.layout}
                for k, s in jobscripts.PROGRAMS.items()
            },
            "cluster_defaults": jobscripts.ClusterProfile().to_dict(),
        }

    # ------------------------------------------------------------ structures

    @app.get("/api/example/{name}")
    def example(name: str):
        try:
            from ase.io import read

            atoms = read(example_path(name))
        except KeyError as exc:
            raise HTTPException(404, str(exc)) from exc
        return view_model(model.center_in_cell(atoms), name)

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

    # ------------------------------------------------------------ notebook

    from . import notebook  # the project notebook (imports _parse_result from here)

    app.include_router(notebook.make_router())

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

    # Conformers tab: conformer search and stereochemistry (conformers_api.py, static/conformers.js)
    from .conformers_api import make_router as conformers_router

    app.include_router(conformers_router())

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

    # ------------------------------------------------------------ Build tab (COF, MOF, polymer)

    from . import builder_api

    app.include_router(builder_api.make_router())

    # ------------------------------------------------------------ calculation inputs

    def _write_inputs(req: InputsRequest) -> tuple[dict[str, bytes], list[str]]:
        atoms = _atoms(req.structure)
        prog = req.program.lower()
        opt = dict(req.options)
        if prog not in PROGRAMS:
            raise ValueError(f"Unknown program {prog!r}")
        if prog in codes.CODES:
            files, notes = codes.write(prog, atoms, opt, req.structure.name)
            return {k: v.encode() for k, v in files.items()}, notes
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
                    if opt.get("maxcore"):
                        kw["maxcore"] = int(opt["maxcore"])
                    molcalc.write_orca(atoms, d / f"{name}.inp", **kw)
                elif prog == "gaussian":
                    if opt.get("nprocs"):
                        kw["nprocs"] = int(opt["nprocs"])
                    if opt.get("mem"):
                        kw["mem"] = str(opt["mem"])
                    molcalc.write_gaussian(atoms, d / f"{name}.gjf", **kw)
                else:
                    if opt.get("solvent"):
                        kw["solvent"] = opt["solvent"]
                    if opt.get("mwords"):
                        kw["mwords"] = int(opt["mwords"])
                    molcalc.write_gamess(atoms, d / f"{name}.inp", **kw)
            files = {
                # forward slashes and LF line ends on every OS: the files go to Linux clusters
                p.relative_to(d).as_posix(): p.read_bytes().replace(b"\r\n", b"\n")
                for p in sorted(d.rglob("*")) if p.is_file()
            }
        notes = []
        if prog == "vasp":
            notes += _add_potcar(files, opt)
        if prog == "qe":
            notes.append("Put the pseudopotential files named in pw.in next to it.")
        return files, notes

    def _add_potcar(files: dict[str, bytes], opt: dict) -> list[str]:
        """Build POTCAR from the user's own potential folder when they ask for it."""
        folder = potcar_mod.load_settings().get("potcar_folder")
        if not opt.get("potcar"):
            return ["POTCAR is not included. Use Build POTCAR (your licensed potential folder) "
                    "or add the POTCAR files from your VASP licence yourself."]
        if not folder:
            raise ValueError("Choose your VASP potential folder first (Calculation > VASP > POTCAR folder).")
        species = potcar_mod.species_from_poscar(files["POSCAR"].decode())
        incar = files.get("INCAR", b"").decode()
        m = re.search(r"^\s*ENCUT\s*=\s*([0-9.]+)", incar, re.M | re.I)
        isif = re.search(r"^\s*ISIF\s*=\s*(\d+)", incar, re.M | re.I)
        text, report = potcar_mod.build(
            folder, species, opt.get("potcar_choice") or {},
            encut=float(m.group(1)) if m else None,
            cell_relax=bool(isif and int(isif.group(1)) >= 3),
        )
        files["POTCAR"] = text.encode()
        rows = ", ".join(f"{r['potential']} (ENMAX {r['enmax']:g} eV)" if r["enmax"] else r["potential"]
                         for r in report["potentials"])
        return [f"POTCAR built from your folder in POSCAR order: {rows}."] + report["warnings"]

    def _cluster_profile(req: InputsRequest) -> jobscripts.ClusterProfile | None:
        """Read the cluster request and make the input agree with it.

        ORCA's %pal/%maxcore, Gaussian's %nprocshared/%mem and GAMESS's
        MWORDS are set from the cores and memory the script asks for.
        """
        raw = req.options.get("cluster")
        if not raw:
            return None
        profile = jobscripts.ClusterProfile.from_dict(raw)
        req.options = {**req.options, **jobscripts.input_settings(req.program, profile)}
        return profile

    def _job_files(req: InputsRequest) -> tuple[dict[str, bytes], list[str]]:
        """Input files plus, when a cluster is chosen, its submit script."""
        prog = req.program.lower()
        profile = _cluster_profile(req) if prog in jobscripts.PROGRAMS else None
        if req.options.get("cluster") and profile is None:
            raise ValueError(f"No cluster script is available for {req.program}")
        files, notes = _with_conditions(req)  # inputs with the Conditions panel applied
        if profile is not None:
            name, text, script_notes = jobscripts.write_script(
                prog, profile, list(files), req.structure.name or "job"
            )
            files[name] = text.encode()
            notes += script_notes
        return files, notes

    @app.get("/api/clusters")
    def list_clusters():
        return clusters.list()

    @app.post("/api/clusters")
    def save_cluster(req: ClusterRequest):
        try:
            return clusters.save(jobscripts.ClusterProfile.from_dict(req.profile))
        except (TypeError, ValueError) as exc:
            raise _bad(exc) from exc
        except OSError as exc:
            raise HTTPException(500, f"Could not save the cluster profile: {exc}") from exc

    @app.delete("/api/clusters/{name}")
    def delete_cluster(name: str):
        try:
            return clusters.delete(name)
        except KeyError as exc:
            raise HTTPException(404, f"No cluster profile named {name!r}") from exc

    @app.post("/api/jobscript")
    def jobscript(req: ScriptRequest):
        """A submit script on its own, for a job folder written elsewhere."""
        try:
            profile = jobscripts.ClusterProfile.from_dict(req.profile)
            name, text, notes = jobscripts.write_script(req.program, profile, req.files, req.name or "job")
            settings = jobscripts.input_settings(req.program, profile)
        except (TypeError, ValueError) as exc:
            raise _bad(exc) from exc
        return {"filename": name, "script": text, "notes": notes, "input_settings": settings}

    def _build_job(structure: dict, program: str, options: dict):
        """Files, notes and scheduler for a job sent straight to a cluster."""
        options = dict(options)
        cond = options.pop("conditions", None) or {}
        req = InputsRequest(structure=Structure(**structure), program=program, options=options, conditions=cond)
        if not req.options.get("cluster"):
            raise ValueError("Tick Add submit script and fill in the cluster settings first")
        files, notes = _job_files(req)
        scheduler = jobscripts.ClusterProfile.from_dict(req.options["cluster"]).scheduler
        return files, notes, scheduler

    remote_router = server_api.make_router(
        token, config_dir, _build_job, _parse_result,
        use_keyring=use_keyring, system_known_hosts=system_known_hosts,
    )
    app.include_router(remote_router)

    def _with_conditions(req: InputsRequest) -> tuple[dict[str, bytes], list[str]]:
        if req.program.lower() == "gamess" and req.conditions.get("solvent", "none") != "none":
            # reticore's GAMESS writer adds $PCM with the cavity radii; the panel adds the model
            req = req.model_copy(update={"options": {**req.options,
                                                     "solvent": conditions.gamess_solvent(req.conditions)}})
        out = _write_inputs(req)
        files, notes = out if isinstance(out, tuple) else (out, [])
        if not req.conditions:
            return files, list(notes)
        text = {k: v.decode() for k, v in files.items()}
        text, extra = conditions.apply(req.program, text, req.conditions)
        return {k: v.encode() for k, v in text.items()}, [*notes, *extra]

    @app.get("/api/conditions")
    def conditions_info():
        return conditions.summary()

    @app.post("/api/inputs")
    def inputs(req: InputsRequest):
        try:
            files, notes = _job_files(req)
        except Exception as exc:
            raise _bad(exc) from exc
        return {
            "files": {k: v.decode(errors="replace") for k, v in files.items()},
            "notes": notes,
        }

    @app.post("/api/inputs/zip")
    def inputs_zip(req: InputsRequest):
        try:
            files, _notes = _job_files(req)
        except Exception as exc:
            raise _bad(exc) from exc
        buf = io.BytesIO()
        stem = (req.structure.name or "job").replace(" ", "_")
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
            for name, data in files.items():
                info = zipfile.ZipInfo(f"{stem}_{req.program}/{name}", date_time=time.localtime()[:6])
                info.compress_type = zipfile.ZIP_DEFLATED
                if name.endswith((".slurm", ".pbs", ".sge", ".sh")):
                    info.external_attr = 0o755 << 16  # submit scripts keep their run bit
                else:
                    info.external_attr = 0o644 << 16
                zf.writestr(info, data)
        return {
            "filename": f"{stem}_{req.program}.zip",
            "content_b64": base64.b64encode(buf.getvalue()).decode(),
        }

    # ------------------------------------------------------------ VASP POTCAR (user's own files)

    @app.get("/api/potcar")
    def potcar_info():
        folder = potcar_mod.load_settings().get("potcar_folder")
        out = {"folder": folder, "recommended": potcar_mod.RECOMMENDED, "advice": potcar_mod.ADVICE,
               "available": None, "error": None}
        if folder:
            try:
                out["available"] = potcar_mod.available(folder)
            except ValueError as exc:
                out["error"] = str(exc)
        return out

    @app.post("/api/potcar/folder")
    def potcar_folder(req: PotcarFolder):
        try:
            avail = potcar_mod.available(req.folder)
        except ValueError as exc:
            raise _bad(exc) from exc
        potcar_mod.save_settings(potcar_folder=str(Path(req.folder).expanduser()))
        return {"folder": str(Path(req.folder).expanduser()), "available": avail}

    @app.post("/api/potcar/check")
    def potcar_check(req: PotcarRequest):
        folder = req.folder or potcar_mod.load_settings().get("potcar_folder")
        if not folder:
            raise HTTPException(400, "Choose your VASP potential folder first.")
        try:
            _text, report = potcar_mod.build(folder, req.species, req.choice, req.encut, req.cell_relax)
        except (ValueError, OSError) as exc:
            raise _bad(exc) from exc
        return report

    # ------------------------------------------------------------ results

    @app.post("/api/result")
    async def result(file: UploadFile = File(...)):
        data = await file.read()
        fname = Path(file.filename or "output").name
        full = data[:60_000_000].decode(errors="replace")
        kind = codes.detect(fname, full)
        if kind is not None:
            try:
                out = codes.read(kind, full)
            except Exception as exc:
                raise HTTPException(400, f"Could not read {fname}: {exc}") from exc
            atoms = out.pop("atoms", None)
            out["structure"] = view_model(atoms, Path(fname).stem) if atoms is not None and len(atoms) else None
            if atoms is not None and len(atoms):
                out["formula"] = atoms.get_chemical_formula()
            out["kind"] = out.get("kind") or "analysis"
            out["filename"] = fname
            return _jsonable(out)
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
            cond = conditions.Conditions.from_dict(
                {"U": req.U, "pH": req.pH, "temperature": req.temperature, "reference": req.reference}
            )
            U, pH = cond.fed_arguments()
            diag = che.free_energy_diagram(
                req.pathway, req.energies, req.gas, U=U, pH=pH,
                corrections=req.corrections,
            )
            lim = che.limiting_potential(
                req.pathway, req.energies, req.gas, pH=pH, corrections=req.corrections
            )
        except Exception as exc:
            raise _bad(exc) from exc
        lim.pop("diagram", None)
        if cond.reference == "RHE" and lim.get("U_L") is not None:
            lim["U_L"] = lim["U_L"] + cond.kT_ln10 * cond.pH  # limiting potential on the RHE scale
        return {"diagram": [[k, v] for k, v in diag], **lim, "U_SHE": U, "reference": cond.reference,
                "temperature": cond.temperature}

    # ------------------------------------------------------------ Databases tab

    from . import structure_search

    app.include_router(structure_search.make_router())

    @app.exception_handler(HTTPException)
    async def http_error(_request, exc: HTTPException):
        return JSONResponse({"detail": exc.detail}, status_code=exc.status_code)

    from .doctor_api import make_router as doctor_router  # Results > Error doctor

    app.include_router(doctor_router())
    # QTAIM and NCI analysis (qtaim_api.py, static/qtaim.js)
    app.include_router(qtaim_router())

    return app


def _jsonable(obj):
    """numpy scalars and arrays to plain Python for the JSON response."""
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    return obj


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
        steps = vasp_ionic_steps(target.read_text(encoding="utf-8", errors="replace"))
        if steps > (res.n_ionic_steps or 0):
            res.n_ionic_steps = steps
    else:
        res = calc_parsers.read_result(p)
    out = {"kind": "periodic", **res.to_dict()}
    out["structure"] = view_model(res.atoms, p.stem) if res.atoms is not None else None
    return out


app = create_app()
