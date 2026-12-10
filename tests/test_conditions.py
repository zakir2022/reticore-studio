# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Conditions panel: each condition becomes the program's own keyword, or nothing with a note."""

import io
import math

import pytest
from ase.build import fcc111, molecule
from ase.io import read
from fastapi.testclient import TestClient

from reticore_studio import conditions as C
from reticore_studio.app import create_app
from reticore_studio.model import to_dict


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def mol():
    return to_dict(molecule("H2O"), "water")


def slab():
    s = fcc111("Pt", (2, 2, 3), vacuum=8.0)
    s.pbc = True
    return to_dict(s, "pt111")


def files(client, structure, program, cond, options=None, ok=True):
    r = client.post("/api/inputs", json={"structure": structure, "program": program,
                                         "options": options or {}, "conditions": cond})
    if not ok:
        assert r.status_code == 400, r.text
        return r.json()["detail"]
    assert r.status_code == 200, r.text
    return r.json()


def test_api_lists_support(client):
    d = client.get("/api/conditions").json()
    assert d["solvents"]["water"]["eps"] == pytest.approx(78.3553)
    assert d["support"]["orca"]["models"] == ["cpcm", "smd"]
    assert d["support"]["vasp"]["constant_potential"]["status"] == "yes"
    assert d["support"]["orca"]["constant_potential"]["status"] == "no"
    assert "acetonitrile" not in d["support"]["gamess"]["solvents"]
    for prog in d["support"].values():
        for key in ("thermo", "solvent", "constant_potential", "fed"):
            assert prog[key]["how"]


def test_no_conditions_changes_nothing(client):
    a = files(client, mol(), "orca", {})
    b = client.post("/api/inputs", json={"structure": mol(), "program": "orca", "options": {}}).json()
    assert a["files"] == b["files"]


def test_gaussian(client):
    r = files(client, mol(), "gaussian", {"solvent": "acetonitrile", "model": "smd", "thermo": True,
                                          "temperature": 350, "pressure": 2})
    route = next(ln for ln in next(iter(r["files"].values())).splitlines() if ln.startswith("#"))
    assert "SCRF=(SMD,Solvent=Acetonitrile)" in route
    assert "Freq" in route and "Temperature=350.00" in route and "Pressure=2" in route


def test_orca(client):
    text = next(iter(files(client, mol(), "orca", {"solvent": "water", "model": "smd", "thermo": True,
                                                    "temperature": 310})["files"].values()))
    assert text.splitlines()[0].endswith("CPCM(water) Freq")
    assert '%cpcm\n  smd true\n  SMDsolvent "water"\nend' in text
    assert "%freq\n  Temp 310.00\n  Pressure 1\nend" in text
    assert text.index("%freq") < text.index("* xyz")
    # ORCA has no IEF-PCM: refused rather than written wrong
    assert "ORCA cannot write PCM" in files(client, mol(), "orca", {"solvent": "water", "model": "pcm"}, ok=False)


def test_gamess(client):
    text = next(iter(files(client, mol(), "gamess", {"solvent": "methanol", "model": "cpcm", "thermo": True,
                                                      "temperature": 320}, {"opt": True})["files"].values()))
    assert " $PCM IEF=-10 SOLVNT=CH3OH" in text
    assert "HSSEND=.TRUE." in text and "$FORCE TEMP(1)=320.00 $END" in text
    assert "no built-in parameters in GAMESS" in files(client, mol(), "gamess", {"solvent": "dmf", "model": "cpcm"},
                                                         ok=False)
    assert "SMD is not written" in files(client, mol(), "gamess", {"solvent": "water", "model": "smd"}, ok=False)


def test_molecular_codes_refuse_constant_potential(client):
    msg = files(client, mol(), "gaussian", {"constant_potential": True}, ok=False)
    assert "free-energy diagram" in msg


def test_vasp_solvent_pressure_and_vaspsolpp(client):
    r = files(client, slab(), "vasp", {"solvent": "water", "electrolyte": 0.1, "cell_pressure": 2,
                                       "constant_potential": True, "cp_method": "vaspsolpp", "U": -0.5})
    incar = r["files"]["INCAR"]
    assert "ISIF = 3" in incar and "PSTRESS = 20" in incar
    assert "LSOL = .TRUE." in incar and "EB_K = 78.3553" in incar
    assert "ISOL = 2" in incar and "C_MOLAR = 0.1" in incar
    assert "EFERMI_ref = -3.94" in incar  # -(U + 4.44)
    assert incar.rstrip().splitlines()[-1].startswith("MAGMOM")
    assert incar.count("ISIF") == 1


def test_vasp_nelect_scan_and_debye(client):
    r = files(client, slab(), "vasp", {"solvent": "water", "electrolyte": 1.0, "constant_potential": True,
                                       "cp_method": "nelect", "nelect_steps": "-1 0 1"})
    incar = r["files"]["INCAR"]
    lam = float(next(ln.split("=")[1] for ln in incar.splitlines() if ln.startswith("LAMBDA_D_K")))
    assert lam == pytest.approx(3.04, abs=0.03)  # textbook: 0.304 nm / sqrt(c) in water at 25 C
    script = r["files"]["run_nelect_scan.sh"]
    assert "for dn in -1 0 1; do" in script and "NELECT" in script
    assert "needs an electrolyte" in files(client, slab(), "vasp", {"solvent": "water", "constant_potential": True,
                                                                    "cp_method": "nelect"}, ok=False)


def test_vasp_md_temperature():
    f, _ = C.apply("vasp", {"INCAR": "IBRION = 0\nMAGMOM = 1*0\n"}, {"temperature": 450})
    assert "TEBEG = 450" in f["INCAR"] and "TEEND = 450" in f["INCAR"]
    f, _ = C.apply("vasp", {"INCAR": "IBRION = 2\nMAGMOM = 1*0\n"}, {"temperature": 450})
    assert "TEBEG" not in f["INCAR"]


def _read_qe(text):
    return read(io.StringIO(text), format="espresso-in")


def test_qe_environ_and_pressure(client):
    r = files(client, slab(), "qe", {"solvent": "water", "electrolyte": 0.5, "cell_pressure": 1.5})
    pw = r["files"]["pw.in"]
    assert "calculation      = 'vc-relax'" in pw and "press            = 15" in pw
    assert pw.index("&CELL") < pw.index("ATOMIC_SPECIES")
    env = r["files"]["environ.in"]
    assert "environ_type = 'water'" in env and "env_electrolyte_ntyp = 2" in env and "cion(1) = 0.5" in env
    assert len(_read_qe(pw)) == 12


def test_qe_constant_potential(client):
    for method, key in (("gcscf", "gcscf_mu"), ("fcp", "fcp_mu")):
        r = files(client, slab(), "qe", {"constant_potential": True, "cp_method": method, "U": 0.0})
        pw = r["files"]["pw.in"]
        assert "assume_isolated  = 'esm'" in pw and "esm_bc           = 'bc3'" in pw
        assert f"{key:<16s} = -4.44" in pw
        atoms = _read_qe(pw)
        z = atoms.positions[:, 2]
        assert z.min() + z.max() == pytest.approx(0, abs=1e-6)
    assert "lfcp             = .true." in pw and "&FCP" in pw
    assert "not combined with Environ" in files(
        client, slab(), "qe", {"solvent": "water", "constant_potential": True, "cp_method": "gcscf"}, ok=False)


def test_cp2k(client):
    r = files(client, slab(), "cp2k", {"solvent": "water", "cell_pressure": 1})
    inp = r["files"]["cp2k.inp"]
    assert "RUN_TYPE CELL_OPT" in inp and "EXTERNAL_PRESSURE 10000" in inp
    assert "&SCCS\n      RELATIVE_PERMITTIVITY 78.3553" in inp
    assert inp.index("&SCCS") < inp.index("&END DFT") < inp.index("&END FORCE_EVAL") < inp.index("&MOTION")
    r = files(client, slab(), "cp2k", {"temperature": 400}, {"run_type": "MD"})
    assert "ENSEMBLE NVT\n    TEMPERATURE 400" in r["files"]["cp2k.inp"]
    assert "No constant-potential" in files(client, slab(), "cp2k", {"constant_potential": True}, ok=False)


def test_text_codes_on_other_branches():
    """Siesta, Jaguar and QuantumATK writers live elsewhere; the mappings act on their text."""
    fdf = "MD.TypeOfRun      CG\nMD.VariableCell   T\n"
    f, _ = C.apply("siesta", {"x.fdf": fdf}, {"cell_pressure": 3, "solvent": "water"})
    assert "MD.TargetPressure 3 GPa" in f["x.fdf"]
    jag = "&gen\ndftname=B3LYP\nbasis=6-31G**\nifreq=1\n&\n&zmat\nO1 0 0 0\n&\n"
    f, _ = C.apply("jaguar", {"x.in": jag}, {"solvent": "water", "model": "smd", "thermo": True, "temperature": 300,
                                             "pressure": 3})
    gen = f["x.in"].split("&zmat")[0]
    assert "isolv=8\nsolvent=water" in gen and "tmpini=300.00" in gen and "press=3" in gen
    assert gen.count("ifreq") == 1
    atk = "configuration = OptimizeGeometry(\n    configuration,\n    optimize_cell=True,\n)\n"
    f, _ = C.apply("quantumatk", {"atk.py": atk}, {"cell_pressure": 2})
    assert "target_stress=2 * GPa," in f["atk.py"]


def test_fed_temperature_and_rhe(client):
    base = {"pathway": "HER", "energies": {"*": -100.0, "*H": -103.5}}
    r0 = client.post("/api/fed", json={**base, "U": 0, "pH": 7}).json()
    r1 = client.post("/api/fed", json={**base, "U": 0, "pH": 7, "temperature": 350}).json()
    d0, d1 = r0["diagram"][-1][1], r1["diagram"][-1][1]
    n_pe = 2  # HER: two proton-electron pairs from * to * + H2
    assert d1 - d0 == pytest.approx(n_pe * C.K_B * LN10 * (350 - 298.15) * 7, rel=1e-6)
    # on the RHE scale the pH drops out of the limiting potential
    a = client.post("/api/fed", json={**base, "U": 0, "pH": 0, "reference": "RHE"}).json()
    b = client.post("/api/fed", json={**base, "U": 0, "pH": 10, "reference": "RHE"}).json()
    assert a["U_L"] == pytest.approx(b["U_L"], abs=1e-9)
    assert b["reference"] == "RHE"


LN10 = math.log(10)


def test_conditions_derived():
    c = C.Conditions.from_dict({"U": 0.2, "reference": "RHE", "pH": 14, "temperature": 298.15})
    assert c.U_SHE == pytest.approx(0.2 - 0.05916 * 14, abs=1e-3)
    with pytest.raises(ValueError):
        C.Conditions.from_dict({"solvent": "mercury"})
