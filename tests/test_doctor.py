# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
import re

import pytest
from fastapi.testclient import TestClient

from reticore_studio import doctor
from reticore_studio.app import create_app
from reticore_studio.doctor import editors as ed

# example name -> (program, status, rule ids, text expected in the corrected input)
EXPECT = {
    "vasp-zbrent": ("vasp", "failed", {"vasp-zbrent"}, ["IBRION = 1", "EDIFF  = 1E-6", "ADDGRID = .TRUE."]),
    "vasp-edddav": ("vasp", "failed", {"vasp-edddav"}, ["ALGO = All"]),
    "vasp-scf-nelm": ("vasp", "failed", {"vasp-scf"}, ["ALGO = All", "NELM = 200", "BMIX_MAG = 0.0001"]),
    "qe-scf": ("qe", "failed", {"qe-scf"}, ["mixing_beta = 0.3", "electron_maxstep = 200"]),
    "cp2k-scf": ("cp2k", "failed", {"cp2k-scf"}, ["&OUTER_SCF", "&END OUTER_SCF", "MAX_SCF 30"]),
    "orca-scf-fecl4": ("orca", "failed", {"orca-scf"}, ["SlowConv", "MaxIter 500", "%scf"]),
    "orca-imag-nh3": ("orca", "warning", {"orca-imag"}, ["TightOpt"]),
    "gaussian-l502": ("gaussian", "failed", {"g-l502"}, ["SCF=(XQC,MaxCycle=512)"]),
    "gaussian-opt-steps": ("gaussian", "failed", {"g-steps"}, ["Opt=(MaxCycles=200,CalcFC)"]),
    "gaussian-l103": ("gaussian", "failed", {"g-l103"}, ["Opt=Cartesian"]),
    "gaussian-imag-nh3": ("gaussian", "warning", {"g-imag"}, ["Opt=(Tight,CalcFC)", "Int=UltraFine"]),
    "gamess-scf": ("gamess", "failed", {"gms-scf"}, ["MAXIT=200", "DAMP=.TRUE.", "SOSCF=.FALSE."]),
    "siesta-scf": ("siesta", "failed", {"siesta-scf"}, ["SCF.Mixer.Weight  0.1", "Max.SCF.Iterations 500"]),
    "jaguar-scf": ("jaguar", "failed", {"jaguar-scf"}, ["iacscf=1", "maxit=100"]),
    "quantumatk-scf": ("quantumatk", "failed", {"qatk-scf"}, ["damping_factor=0.05", "max_steps=200", "number_of_history_steps=12"]),
}


def run(name):
    ex = doctor.example(name)
    return doctor.diagnose(ex["output"], ex["output_name"], [(i["name"], i["text"]) for i in ex["inputs"]])


def test_every_example_is_covered():
    assert {e["name"] for e in doctor.examples()} == set(EXPECT)


@pytest.mark.parametrize("name", sorted(EXPECT))
def test_example(name):
    program, status, rules, expect = EXPECT[name]
    r = run(name)
    assert r["program"] == program
    assert r["status"] == status
    assert {f["id"] for f in r["findings"]} == rules
    corrected = "\n".join(f["corrected"] for f in r["files"])
    for text in expect:
        assert text in corrected, (name, text)
    for f in r["findings"]:
        assert f["sources"] and all(s["url"].startswith("https://") for s in f["sources"])
        assert f["evidence"], f["id"]
    assert r["snippet"] == []


def test_imaginary_mode_moves_atoms_along_the_mode():
    r = run("orca-imag-nh3")
    inp = next(f for f in r["files"] if f["kind"] == "input")["corrected"]
    zs = [float(l.split()[3]) for l in inp.splitlines() if re.match(r"^\s+[NH]\s", l)]
    assert zs[0] > 0 and all(abs(z + 0.1) < 1e-6 for z in zs[1:])  # umbrella mode, 0.1 Å for the H atoms


def test_gaussian_restart_uses_last_geometry():
    r = run("gaussian-opt-steps")
    inp = r["files"][0]["corrected"]
    assert "-1.26800000" in inp and inp.endswith("\n\n")


def test_rebuilt_inputs_without_an_input_file():
    for name, kind in (("orca-scf-fecl4", "orca"), ("gamess-scf", "gamess"), ("siesta-scf", "siesta")):
        r = run(name)
        assert r["files"] and r["files"][0]["rebuilt"], name


def test_snippet_when_no_input_given():
    ex = doctor.example("vasp-zbrent")
    r = doctor.diagnose(ex["output"], "vasp.out", [])
    assert {s["label"] for s in r["snippet"]} == {"IBRION = 1", "ADDGRID = .TRUE.", "EDIFF = 1E-6"}


def test_normal_run_and_unknown_file():
    ok = "Entering Gaussian System\n SCF Done: E(RHF) = -1.0\n Normal termination of Gaussian 16 at Wed Dec  9\n"
    assert doctor.diagnose(ok, "x.log")["status"] == "ok"
    cut = " Entering Gaussian System\n SCF Done: E(RHF) = -1.0\n"
    assert doctor.diagnose(cut, "x.log")["status"] == "stopped"
    assert doctor.diagnose("hello world", "x.txt")["program"] is None


def test_vasp_imaginary_from_outcar():
    outcar = """ vasp.6.3.0
   POTCAR:    PAW_PBE N 08Apr2002
   POTCAR:    PAW_PBE H 15Jun2001
   ions per type =               1   3
      direct lattice vectors                 reciprocal lattice vectors
    10.000000000  0.000000000  0.000000000     0.100000000  0.000000000  0.000000000
     0.000000000 10.000000000  0.000000000     0.000000000  0.100000000  0.000000000
     0.000000000  0.000000000 10.000000000     0.000000000  0.000000000  0.100000000
 Eigenvectors and eigenvalues of the dynamical matrix
   12 f/i=   26.471000 THz   166.322 2PiTHz  882.9 cm-1   109.48 meV
             X         Y         Z           dx          dy          dz
      0.000000  0.000000  0.000000     0.000000  0.000000  0.112600
      1.000000  0.000000  0.000000     0.000000  0.000000 -0.521500
     -0.500000  0.866025  0.000000     0.000000  0.000000 -0.521500
     -0.500000 -0.866025  0.000000     0.000000  0.000000 -0.521500

"""
    r = doctor.diagnose(outcar, "OUTCAR", [("INCAR", "IBRION = 5\nEDIFF = 1E-6\n")])
    assert [f["id"] for f in r["findings"]] == ["vasp-imag"]
    names = {f["name"]: f for f in r["files"]}
    assert "EDIFF = 1E-7" in names["INCAR"]["corrected"]
    pos = names["POSCAR"]["corrected"].splitlines()
    assert pos[5].split() == ["N", "H"] and pos[6].split() == ["1", "3"]
    assert abs(float(pos[9].split()[2]) + 0.1) < 1e-6


# ---------------------------------------------------------------- editors
def test_incar_editor_keeps_comments_and_semicolons():
    t = "ISMEAR = 1 ; SIGMA = 0.1   # smearing\nALGO = Fast\n"
    t = ed.incar_set(t, "SIGMA", "0.05")
    t = ed.incar_set(t, "NELM", "200")
    assert "ISMEAR = 1 ; SIGMA = 0.05   # smearing" in t
    assert "NELM = 200" in t and "ALGO = Fast" in t


def test_qe_editor_adds_missing_namelist_in_order():
    t = "&CONTROL\n  calculation='scf'\n/\n&SYSTEM\n  ecutwfc=40\n/\nATOMIC_SPECIES\n"
    t = ed.qe_set(t, "&ELECTRONS", "mixing_beta", 0.3)
    assert t.index("&ELECTRONS") > t.index("&SYSTEM") and t.index("&ELECTRONS") < t.index("ATOMIC_SPECIES")
    t = ed.qe_set(t, "&ELECTRONS", "diagonalization", "cg")
    assert "diagonalization = 'cg'" in t


def test_cp2k_editor_creates_nested_sections():
    t = "&FORCE_EVAL\n  &DFT\n    &SCF\n      MAX_SCF 50\n    &END SCF\n  &END DFT\n&END FORCE_EVAL\n"
    t = ed.cp2k_set(t, "FORCE_EVAL/DFT/SCF/SMEAR", "METHOD", "FERMI_DIRAC")
    assert ed.cp2k_get(t, "FORCE_EVAL/DFT/SCF/SMEAR", "METHOD") == "FERMI_DIRAC"
    assert ed.cp2k_get(t, "FORCE_EVAL/DFT/SCF", "MAX_SCF") == "50"
    t = ed.cp2k_set(t, "MOTION/GEO_OPT", "MAX_ITER", "500")  # no MOTION section: left alone
    assert "MAX_ITER" not in t


def test_gaussian_route_editor_merges_options():
    t = "%chk=a.chk\n#p B3LYP/6-31G(d) Opt=(CalcFC) SCF=QC\n\ntitle\n\n0 1\n H 0 0 0\n H 0 0 0.74\n"
    t = ed.gaussian_option(t, "Opt", "MaxCycles", "200")
    t = ed.gaussian_option(t, "SCF", "XQC", drop=["QC"])
    assert "Opt=(CalcFC,MaxCycles=200)" in t and "SCF=XQC" in t and "B3LYP/6-31G(d)" in t
    assert ed.gaussian_charge_mult(t) == (0, 1)


def test_orca_and_gamess_and_fdf_editors():
    t = "! B3LYP def2-SVP\n%scf MaxIter 100 end\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n"
    t = ed.orca_set_block(t, "scf", "MaxIter", "500")
    assert "MaxIter 500" in t and "MaxIter 100" not in t
    g = " $CONTRL SCFTYP=RHF $END\n $DATA\nx\nC1\n $END\n"
    g = ed.gamess_set(g, "SCF", "DAMP", ".TRUE.")
    assert g.index("$SCF") < g.index("$DATA")
    f = "DM.MixingWeight 0.3\n"
    assert ed.fdf_set(f, "SCF.Mixer.Weight", "0.1", ("DM.MixingWeight",)).startswith("DM.MixingWeight   0.1")


# ---------------------------------------------------------------- API
@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def test_api_upload(client):
    ex = doctor.example("qe-scf")
    files = [("output", ("cu111.out", ex["output"].encode())), ("inputs", ("cu111.in", ex["inputs"][0]["text"].encode()))]
    r = client.post("/api/doctor", files=files)
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["program"] == "qe" and d["files"][0]["changed"]


def test_api_examples_and_sources(client):
    names = [e["name"] for e in client.get("/api/doctor/examples").json()]
    assert "orca-scf-fecl4" in names
    d = client.get("/api/doctor/example/orca-scf-fecl4").json()
    assert d["status"] == "failed" and d["example"]["output_name"] == "fecl4.out"
    assert client.get("/api/doctor/example/no-such-example").status_code == 404
    s = client.get("/api/doctor/sources").json()
    assert len(s["rules"]) >= 35 and all(x["url"].startswith("https://") for x in s["sources"])
