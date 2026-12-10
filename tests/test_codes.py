# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Siesta, Jaguar and QuantumATK input writers and output readers, and Build POTCAR.

The Siesta and Jaguar outputs in tests/data are real program outputs (see
tests/data/README.md). The POTCAR tests use synthetic stub files only: no
VASP potential data is part of this repository.
"""

import json
from pathlib import Path

import pytest
from ase.build import bulk, molecule
from fastapi.testclient import TestClient

from reticore_studio import codes
from reticore_studio.app import create_app
from reticore_studio.codes import jaguar, potcar, quantumatk, siesta

DATA = Path(__file__).parent / "data"


def text(*parts):
    return (DATA.joinpath(*parts)).read_text(encoding="utf-8", errors="replace")


def structure(atoms, name="job"):
    return {"name": name, "symbols": atoms.get_chemical_symbols(), "positions": atoms.positions.tolist(),
            "cell": atoms.cell.tolist(), "pbc": atoms.pbc.tolist()}


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


# ------------------------------------------------------------------ Siesta writer


def test_siesta_molecule_keywords():
    files, notes = siesta.write(molecule("H2O"), {}, "water")
    fdf = " ".join(files["water.fdf"].split())
    for key in ("SystemLabel water", "NumberOfAtoms 3", "NumberOfSpecies 2", "%block ChemicalSpeciesLabel",
                "PAO.BasisSize DZP", "PAO.EnergyShift 0.01 Ry", "XC.functional GGA", "XC.authors PBE",
                "Mesh.Cutoff 300 Ry", "MD.TypeOfRun CG", "MD.MaxForceTol 0.04 eV/Ang",
                "AtomicCoordinatesFormat Ang", "%block AtomicCoordinatesAndAtomicSpecies", "%block LatticeVectors"):
        assert key in fdf, key
    assert "%block kgrid.MonkhorstPack 1 0 0 0.0 0 1 0 0.0 0 0 1 0.0" in fdf  # molecules: Gamma point only
    assert any("box" in n for n in notes)
    assert "run_siesta.sh" in files


def test_siesta_crystal_cell_relax_d3_spin():
    fe = bulk("Fe", "bcc", a=2.87, cubic=True)
    files, _ = siesta.write(fe, {"task": "cellrelax", "multiplicity": 5, "d3": True, "kpts": "6 6 6"}, "fe")
    fdf = " ".join(files["fe.fdf"].split())
    assert "MD.VariableCell T" in fdf and "MD.MaxStressTol 1 GPa" in fdf
    assert "DFTD3 T" in fdf and "DFTD3.UseXCDefaults T" in fdf
    assert "Spin polarized" in fdf and "Spin.Total 4" in fdf
    assert "%block kgrid.MonkhorstPack" in fdf and "6 0 0 0.0 0 6 0 0.0" in fdf


def test_siesta_rejects_bad_combinations():
    with pytest.raises(ValueError):
        siesta.write(molecule("H2O"), {"task": "cellrelax"})
    with pytest.raises(ValueError):
        siesta.write(molecule("H2O"), {"xc": "VDW-DRSLL", "d3": True})
    with pytest.raises(ValueError):
        siesta.write(molecule("H2O"), {"multiplicity": 2})  # 10 electrons need an odd multiplicity


# ------------------------------------------------------------------ Siesta readers (real outputs)


def test_siesta_reads_relaxation():
    r = siesta.read_output(text("siesta", "cg.out"))
    assert r["energy"] == pytest.approx(-2963.00038, abs=1e-4)
    assert r["fermi_level"] == pytest.approx(-4.765, abs=1e-3)
    assert r["n_ionic_steps"] >= 2 and r["converged"] is False
    assert r["atoms"] is not None and len(r["atoms"]) == 10
    assert {c["title"] for c in r["charts"]} >= {"Relaxation: energy per step", "Last SCF cycle"}


def test_siesta_reads_spin_and_scf_failure():
    r = siesta.read_output(text("siesta", "pdos_kp_pol.out"))
    assert r["converged"] and r["magnetization"] == pytest.approx(2.14577, abs=1e-4)
    bad = siesta.read_output(text("siesta", "fe_spin.out"))
    assert bad["converged"] is False and any("SCF" in m for m in bad["messages"])


def test_siesta_bands_and_dos_files():
    b = codes.read(codes.detect("si.bands", text("siesta", "si.bands")), text("siesta", "si.bands"))
    assert b["fermi_level"] == pytest.approx(-4.5) and b["band_gap"] == pytest.approx(2.3, abs=1e-3)
    assert [t[1] for t in b["charts"][0]["xticks"]] == ["Γ", "X", "L"]
    d = codes.read(codes.detect("si.DOS", text("siesta", "si.DOS")), text("siesta", "si.DOS"))
    assert len(d["charts"][0]["series"][0]["x"]) == 201


# ------------------------------------------------------------------ Jaguar


def test_jaguar_keywords():
    files, _ = jaguar.write(molecule("H2O"), {"task": "optfreq", "solvation": "pcm", "solvent": "water", "nroot": 5}, "w")
    inp = files["w.in"]
    for key in ("&gen", "dftname=B3LYP-D3", "basis=6-31G**", "molchg=0", "multip=1", "igeopt=1",
                "ifreq=1", "irder=1", "isolv=7", "solvent=water", "itddft=1", "nroot=5", "&zmat", "O1"):
        assert key in inp, key


def test_jaguar_dispersion_rules():
    assert jaguar.dftname("M06-2X", "D3") == "M06-2X-D3"
    with pytest.raises(ValueError):
        jaguar.dftname("M06-2X", "D4")
    files, _ = jaguar.write(molecule("H2O"), {"functional": "wB97X-D"}, "w")  # default D3 dropped
    assert "dftname=wB97X-D\n" in files["w.in"]
    files, _ = jaguar.write(molecule("H2O"), {"functional": "HF"}, "w")
    assert "dftname" not in files["w.in"]
    with pytest.raises(ValueError):
        jaguar.write(molecule("H2O"), {"functional": "wB97X-D", "dispersion": "D3"})


def test_jaguar_reads_real_outputs():
    opt = jaguar.read_output(text("jaguar", "dvb_gopt_ks.out"))
    assert opt["version"].startswith("13.3") and opt["converged"]
    assert opt["energy_hartree"] == pytest.approx(-382.30825, abs=1e-4) and opt["n_ionic_steps"] >= 2
    assert len(opt["atoms"]) == 20
    ir = jaguar.read_output(text("jaguar", "dvb_ir.out"))
    assert len(ir["frequencies_cm1"]) == 54 and ir["n_imaginary"] == 0
    assert any(t["title"].startswith("Thermochemistry") for t in ir["tables"])
    td = jaguar.read_output(text("jaguar", "dvb_td.out"))
    assert len(td["excitations"]) == 5 and td["excitations"][0]["energy_ev"] > 0
    un = jaguar.read_output(text("jaguar", "dvb_un_sp_ks.out"))
    assert un["s_squared"] == pytest.approx(0.778, abs=0.01)


# ------------------------------------------------------------------ QuantumATK


def test_quantumatk_bulk_script():
    files, _ = quantumatk.write(bulk("Si"), {"task": "relax", "bands": True, "kpts": "6 6 6", "d3": True}, "si")
    py = files["si.py"]
    for key in ("BulkConfiguration(", "UnitCell(vector_a, vector_b, vector_c)", "elements = [Silicon, Silicon]",
                "LCAOCalculator(", "BasisGGAPseudoDojo", "exchange_correlation=GGA.PBE", "GrimmeDFTD3(",
                "MonkhorstPackGrid(na=6, nb=6, nc=6)", "density_mesh_cutoff=75", "OptimizeGeometry(",
                "optimize_cell=False", "Bandstructure(", "DensityOfStates(", "MullikenPopulation(",
                "'generator': 'reticore-studio quantumatk script'", "processIsMaster()", "import numpy\n"):
        assert key in py, key
    compile(py, "si.py", "exec")  # valid Python


def test_quantumatk_molecule_spin_and_hybrid():
    files, notes = quantumatk.write(molecule("O2"), {"multiplicity": 3, "functional": "B3LYP", "vibrations": True}, "o2")
    py = files["o2.py"]
    assert "MoleculeConfiguration(" in py and "fixed_spin_moment=2" in py
    assert "HybridSGGA.B3LYP" in py and "VibrationalMode(" in py and "optimize_cell" not in py
    compile(py, "o2.py", "exec")


def test_quantumatk_reads_summary():
    r = codes.read("quantumatk", text("quantumatk", "si_summary.json"))
    assert r["energy"] == pytest.approx(-215.4321) and r["converged"]
    assert r["band_gap"] == pytest.approx(0.6) and r["atoms"].get_chemical_formula() == "Si2"
    assert {c["title"].split(" (")[0] for c in r["charts"]} == {"Band structure", "Density of states"}


def test_detect():
    assert codes.detect("x.out", text("jaguar", "dvb_ir.out")) == "jaguar"
    assert codes.detect("x.out", text("siesta", "cg.out")) == "siesta"
    assert codes.detect("s.json", text("quantumatk", "si_summary.json")) == "quantumatk"
    assert codes.detect("random.txt", "hello") is None


# ------------------------------------------------------------------ API


@pytest.mark.parametrize("program,atoms,suffix", [
    ("siesta", molecule("H2O"), ".fdf"), ("siesta", bulk("Si"), ".fdf"),
    ("jaguar", molecule("H2O"), ".in"),
    ("quantumatk", bulk("Si"), ".py"), ("quantumatk", molecule("CH4"), ".py"),
])
def test_api_inputs(client, program, atoms, suffix):
    r = client.post("/api/inputs", json={"structure": structure(atoms), "program": program, "options": {}})
    assert r.status_code == 200, r.text
    assert any(k.endswith(suffix) for k in r.json()["files"])


def test_api_info_has_schemas(client):
    progs = client.get("/api/info").json()["programs"]
    for k in ("siesta", "jaguar", "quantumatk"):
        assert progs[k]["kind"] == "schema" and progs[k]["schema"]


@pytest.mark.parametrize("parts,code", [
    (("siesta", "cg.out"), "siesta"), (("jaguar", "dvb_ir.out"), "jaguar"),
    (("quantumatk", "si_summary.json"), "quantumatk"), (("siesta", "si.bands"), "siesta"),
])
def test_api_result(client, parts, code):
    r = client.post("/api/result", files={"file": (parts[-1], DATA.joinpath(*parts).read_bytes())})
    assert r.status_code == 200, r.text
    out = r.json()
    assert out["code"] == code and out["charts"]
    json.dumps(out)


def test_help_video_map(client):
    r = client.get("/static/help-videos.json")
    assert r.status_code == 200
    videos = r.json()["videos"]
    for key in ("structure", "sites", "calculation", "results", "tools", "potcar",
                "calculation.siesta", "calculation.jaguar", "calculation.quantumatk"):
        assert key in videos
    assert all(v == "" or v.startswith(("https://www.youtube.com/", "https://youtu.be/")) for v in videos.values())


# ------------------------------------------------------------------ Build POTCAR (stub files only)

STUB = """  PAW_PBE {name} 01Jan2000
 SYNTHETIC TEST STUB - NOT A VASP POTENTIAL
   VRHFIN ={el}: stub
   TITEL  = PAW_PBE {name} 01Jan2000
   LEXCH  = {lexch}
   ENMAX  = {enmax}; ENMIN = 100.000 eV
   ZVAL   = 4.000
 End of Dataset
"""


@pytest.fixture
def stub_folder(tmp_path, monkeypatch):
    monkeypatch.setenv("APPDATA", str(tmp_path / "cfg"))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "cfg"))
    root = tmp_path / "potpaw_stub"
    for name, el, enmax, lexch in [("Si", "Si", 245.3, "PE"), ("O", "O", 400.0, "PE"), ("O_s", "O", 282.9, "PE"),
                                   ("Fe_pv", "Fe", 293.2, "PE"), ("Fe", "Fe", 267.9, "CA"), ("Bad", "Ni", 270.0, "PE")]:
        (root / name).mkdir(parents=True)
        (root / name / "POTCAR").write_text(STUB.format(name=name, el=el, enmax=enmax, lexch=lexch))
    return root


def test_potcar_build_order_and_checks(stub_folder):
    assert potcar.available(stub_folder)["O"] == ["O", "O_s"]
    txt, rep = potcar.build(stub_folder, ["Si", "O"], {}, encut=300)
    assert txt.index("PAW_PBE Si") < txt.index("PAW_PBE O")
    assert rep["max_enmax"] == 400.0 and any("below the largest ENMAX" in w for w in rep["warnings"])
    _, rep = potcar.build(stub_folder, ["Si", "O"], {}, encut=450, cell_relax=True)
    assert any("1.3" in w for w in rep["warnings"])
    _, rep = potcar.build(stub_folder, ["O"], {"O": "O_s"}, encut=500)
    assert any("soft" in w for w in rep["warnings"])
    _, rep = potcar.build(stub_folder, ["Fe", "O"], {"Fe": "Fe"}, encut=500)
    assert any("different functionals" in w for w in rep["warnings"])
    with pytest.raises(ValueError):
        potcar.build(stub_folder, ["Si"], {"Si": "Bad"})  # the Bad stub is a Ni potential


def test_potcar_api_flow(client, stub_folder):
    assert client.post("/api/potcar/folder", json={"folder": str(stub_folder / "missing")}).status_code == 400
    r = client.post("/api/potcar/folder", json={"folder": str(stub_folder)})
    assert r.status_code == 200 and "Si" in r.json()["available"]
    assert client.get("/api/potcar").json()["folder"] == str(stub_folder)
    si = structure(bulk("Si"))
    r = client.post("/api/inputs", json={"structure": si, "program": "vasp", "options": {"potcar": True}})
    assert r.status_code == 200, r.text
    assert "PAW_PBE Si" in r.json()["files"]["POTCAR"]
    assert any("POSCAR order" in n for n in r.json()["notes"])
    r = client.post("/api/inputs", json={"structure": si, "program": "vasp", "options": {}})
    assert "POTCAR" not in r.json()["files"]
    rep = client.post("/api/potcar/check", json={"species": ["Si", "O"], "encut": 520}).json()
    assert [p["potential"] for p in rep["potentials"]] == ["Si", "O"]
