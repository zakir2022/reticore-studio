# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""ISC/RISC workflow: Gaussian inputs, Hessian handoff, ORCA SOC and ESD."""

import base64
import io
import json
import math
import zipfile
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

from reticore_studio import photophys as pp
from reticore_studio.app import create_app

DATA = Path(__file__).parent / "data" / "isc"
WATER = {"name": "water", "symbols": ["O", "H", "H"],
         "positions": [[0, 0, 0.117], [0, 0.757, -0.469], [0, -0.757, -0.469]],
         "cell": None, "pbc": [False, False, False]}

# Harmonic frequencies of the S0 sample from PySCF's own harmonic analysis (cm-1)
S0_FREQS = [1193.1, 1265.1, 1530.2, 1863.3, 2867.0, 2926.1]


def text(name):
    return (DATA / name).read_text()


@pytest.fixture(scope="module")
def fchks():
    return {k: pp.read_fchk(text(f"{k}.fchk")) for k in ("S0", "S1", "T1")}


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def read_hess(t):
    """Minimal reader for the .hess layout (ORCA's own blocks of five columns)."""
    lines = t.splitlines()
    i = lines.index("$hessian")
    n = int(lines[i + 1])
    h = np.zeros((n, n))
    j = i + 2
    while lines[j].strip():
        cols = [int(c) for c in lines[j].split()]
        for r in range(n):
            vals = lines[j + 1 + r].split()
            assert int(vals[0]) == r
            h[r, cols] = [float(v) for v in vals[1:]]
        j += n + 1
    k = lines.index("$atoms")
    atoms = [ln.split() for ln in lines[k + 2: k + 2 + int(lines[k + 1])]]
    f = lines.index("$vibrational_frequencies")
    freqs = [float(ln.split()[1]) for ln in lines[f + 2: f + 2 + n]]
    return h, atoms, freqs


# ------------------------------------------------------------------ Gaussian

def test_gaussian_inputs_chain_checkpoints():
    s = pp.Settings(name="water", solvent="toluene", nprocs=4, mem_gb=8)
    files = pp.gaussian_inputs(WATER["symbols"], WATER["positions"], s)
    s0, s1, t1 = files["01_S0_opt_freq.gjf"], files["02_S1_opt_freq.gjf"], files["03_T1_opt_freq.gjf"]
    assert "%chk=S0.chk" in s0 and "#p B3LYP/def2SVP EmpiricalDispersion=GD3BJ SCRF=(PCM,Solvent=Toluene) Opt Freq" in s0
    assert s0.rstrip().endswith("-0.46900000") and s0.endswith("\n\n")
    assert "%oldchk=S0.chk\n%chk=S1.chk" in s1
    assert "TD(NStates=10,Root=1) Opt Freq Geom=Check Guess=Read" in s1 and "\n0 1\n" in s1
    assert "#p UB3LYP/def2SVP" in t1 and "\n0 3\n" in t1 and "Guess=Read" not in t1
    assert "formchk T1.chk T1.fchk" in files["run_gaussian.sh"]
    s.t1_method = "tddft"
    t1 = pp.gaussian_inputs(WATER["symbols"], WATER["positions"], s)["03_T1_opt_freq.gjf"]
    assert "TD(Triplets,NStates=10,Root=1)" in t1 and "\n0 1\n" in t1


def test_gaussian_inputs_reject_odd_electrons():
    with pytest.raises(ValueError, match="even electron count"):
        pp.gaussian_inputs(WATER["symbols"], WATER["positions"], pp.Settings(charge=1))


def test_orca_keywords_match_gaussian_functional():
    s = pp.Settings(functional="B3LYP", solvent="dichloromethane")
    assert s.orca_level() == "B3LYP/G def2-SVP D3BJ TightSCF CPCM(CH2Cl2)"
    assert pp.Settings(functional="PBE0").gaussian_level() == "PBE1PBE/def2SVP EmpiricalDispersion=GD3BJ"
    assert "D3ZERO" in pp.Settings(functional="M06-2X").orca_level()
    with pytest.raises(ValueError):
        pp.Settings.from_dict({"functional": "nope"})


def test_read_fchk(fchks):
    s0 = fchks["S0"]
    assert s0.symbols == ["C", "O", "H", "H"]
    assert s0.multiplicity == 1 and fchks["T1"].multiplicity == 3
    assert s0.hessian.shape == (12, 12) and np.allclose(s0.hessian, s0.hessian.T)
    assert s0.energy == pytest.approx(-114.4154976827725)


def test_frequencies_match_reference(fchks):
    f = fchks["S0"]
    freqs, modes, ntr = pp.normal_modes(f.hessian, f.coords_bohr, f.masses)
    assert ntr == 6
    assert freqs[:6] == pytest.approx(0, abs=1e-9)
    assert freqs[6:] == pytest.approx(S0_FREQS, abs=0.1)
    assert np.linalg.norm(modes[:, 6:], axis=0) == pytest.approx(1)


def test_hess_file_round_trip(fchks):
    f = fchks["T1"]
    t = pp.hess_from_fchk(f)
    for key in ("$orca_hessian_file", "$act_energy", "$hessian", "$vibrational_frequencies",
                "$normal_modes", "$atoms", "$actual_temperature", "$end"):
        assert key in t
    h, atoms, freqs = read_hess(t)
    assert np.allclose(h, f.hessian, rtol=1e-9, atol=1e-12)
    assert [a[0] for a in atoms] == f.symbols
    assert np.allclose([[float(x) for x in a[2:]] for a in atoms], f.coords_bohr, atol=1e-10)
    assert freqs[6] == pytest.approx(773.0, abs=0.1)
    assert f"{f.energy:.10f}" in t


def test_gaussian_log():
    s1 = pp.read_gaussian_log(text("02_S1_opt_freq.log"))
    assert s1["energy"] == pytest.approx(-114.279511382)  # the TD-DFT total energy, not SCF Done
    assert s1["scf_energy"] == pytest.approx(-114.416611382)
    assert s1["n_imaginary"] == 0 and s1["stationary_point"] and s1["normal_termination"]
    assert s1["excited_states"][0]["energy_ev"] == pytest.approx(3.7307)
    assert "TD(NStates=10,Root=1)" in s1["route"] and "Guess=Read" in s1["route"]
    assert s1["zpe"] > 0 and not s1["warnings"]
    t1 = pp.read_gaussian_log(text("03_T1_opt_freq.log"))
    assert t1["multiplicity"] == 3 and t1["scf_method"] == "UB3LYP"
    bad = text("01_S0_opt_freq.log").replace(" 1193.1081", "-1193.1081")
    bad = bad.replace("Normal termination", "Error termination")
    warn = pp.read_gaussian_log(bad)["warnings"]
    assert len(warn) == 2 and "imaginary" in warn[1]


# ------------------------------------------------------------------ handoff

def test_handoff(fchks):
    logs = {k: pp.read_gaussian_log(text(n)) for k, n in
            (("S0", "01_S0_opt_freq.log"), ("S1", "02_S1_opt_freq.log"), ("T1", "03_T1_opt_freq.log"))}
    res = pp.handoff(fchks["S0"], fchks["S1"], fchks["T1"], pp.Settings(name="formaldehyde"), logs)
    lv = res["levels"]
    assert lv["S1_eV"] == pytest.approx(3.7004, abs=1e-4)
    assert lv["T1_eV"] == pytest.approx(2.9350, abs=1e-4)
    assert lv["dEST_eV"] == pytest.approx(lv["S1_eV"] - lv["T1_eV"])
    assert lv["dele_risc_cm"] == pytest.approx(-lv["dele_isc_cm"])
    assert not res["warnings"], res["warnings"]
    assert "zpe_corrected" in lv
    f = res["files"]
    assert {"S0.hess", "S1.hess", "T1.hess", "S0.xyz", "T1.xyz", "04_soc_T1geom.inp", "04_soc_S1geom.inp"} <= set(f)
    soc = f["04_soc_T1geom.inp"]
    assert "! B3LYP/G def2-SVP D3BJ TightSCF RI-SOMF(1X)" in soc
    assert "dosoc   true" in soc and "triplets true" in soc and "* xyzfile 0 1 T1.xyz" in soc
    assert "* xyzfile 0 1 S1.xyz" in f["04_soc_S1geom.inp"]


def test_handoff_rejects_other_molecule(fchks):
    other = pp.read_fchk(text("S0.fchk").replace("           6           8           1           1",
                                                   "           7           8           1           1"))
    with pytest.raises(ValueError, match="different molecule"):
        pp.handoff(fchks["S0"], other, fchks["T1"], pp.Settings())


# ------------------------------------------------------------------ ORCA

def test_soc_manual_example():
    """The acetophenone row of the ORCA 6.1 manual gives 3.19 cm-1 = 1.45e-5 a.u."""
    table = """
--------------------------------------------------------------------------------
                CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS
--------------------------------------------------------------------------------
     Root                          <T|HSO|S>  (Re, Im) cm-1
   T      S             Z                     X                     Y
--------------------------------------------------------------------------------
   1      0    (   0.00 ,   -2.00 )    (   0.00 ,   29.24 )    (  -0.00 ,  -41.11 )
   1      1    (   0.00 ,   -0.59 )    (   0.00 ,    1.79 )    (  -0.00 ,   -2.57 )
   1      2    (   0.00 ,    0.52 )    (   0.00 ,   -3.19 )    (  -0.00 ,    3.21 )
"""
    r = pp.read_orca_soc(table)
    assert len(r["rows"]) == 3
    assert r["socme_total_cm"] == pytest.approx(3.19, abs=0.005)
    assert r["socme_isc_au"] == pytest.approx(1.45e-5, rel=0.01)
    assert r["socme_risc_au"] == pytest.approx(r["socme_isc_au"] / math.sqrt(3))


def test_soc_sample_files():
    r = pp.read_orca_soc(text("04_soc_T1geom.out"))
    assert r["pair"] == "T1-S1" and len(r["rows"]) == 6
    assert r["socme_total_cm"] == pytest.approx(math.sqrt(0.05**2 + 0.86**2 + 1.21**2))


def test_esd_manual_fluorescence_excerpt():
    """Layout copied from the ORCA 6.1 manual (benzene in hexane)."""
    out = ("Calculating correlation function:\t\t...done\n"
           "Last element of the correlation function:\t0.000000,-0.000000\n"
           "Computing the Fourier Transform:\t\t...done\n\n"
           "The calculated fluorescence rate constant is\t1.688355e+06 s-1*\n"
           "with 0.00% from FC and 100.00% from HT\n\n"
           "*The rate is multiplied by the square of the refractive index\n")
    r = pp.read_orca_esd(out)["rates"][0]
    assert r["kind"] == "fluorescence" and r["rate"] == pytest.approx(1.688355e6)
    assert r["fc_percent"] == 0 and r["ht_percent"] == 100 and r["refractive_index_scaled"]
    ic = pp.read_orca_esd("Adiabatic energy difference:      16699.89 cm-1\n"
                          "The calculated internal conversion rate constant is 3.823146e+08 s-1\n")
    assert ic["rates"][0]["kind"] == "ic" and ic["adiabatic_cm"] == pytest.approx(16699.89)


def test_esd_sample_files_and_sublevel_rules():
    isc = pp.read_orca_esd(text("05_isc_S1_to_T1.out"))
    assert isc["isc_direction"] == "isc" and isc["finished"] and isc["temperature"] == 298.15
    assert pp.combine_rates(isc, "isc")["rate"] == pytest.approx(4.215e7)
    risc = pp.read_orca_esd(text("06_risc_T1_to_S1.out"))
    assert risc["isc_direction"] == "risc" and risc["adiabatic_cm"] < 0
    ht = pp.combine_rates(pp.read_orca_esd(text("05_isc_S1_to_T1_HT.out")), "isc")
    assert ht["rate"] == pytest.approx(4.3e7) and "sum" in ht["how"]
    # biacetyl sublevel rates from the manual: averaged, not summed
    ph = pp.combine_rates(pp.read_orca_esd(text("08_phosphorescence_T1.out")), "phosphorescence")
    assert ph["rate"] == pytest.approx((8.91 + 0.55 + 284) / 3) and "average" in ph["how"]
    with pytest.raises(ValueError):
        pp.combine_rates(isc, "fluorescence")


def test_esd_inputs(fchks):
    lv = pp.levels_from_energies({k: f.energy for k, f in fchks.items()})
    s = pp.Settings(name="f", temperature=77)
    with pytest.raises(ValueError, match="SOC outputs"):
        pp.esd_inputs(s, lv)
    files = pp.esd_inputs(s, lv, {"isc_au": 1.45e-5, "risc_au": 8.37e-6})
    isc, risc = files["05_isc_S1_to_T1.inp"], files["06_risc_T1_to_S1.inp"]
    assert "! ESD(ISC) NOITER" in isc and 'ISCISHESS  "S1.hess"' in isc and 'ISCFSHESS  "T1.hess"' in isc
    assert "SOCME      0.0, 1.4500e-05" in isc and "* XYZFILE 0 1 T1.xyz" in isc and "TEMP       77" in isc
    assert f"DELE       {lv['dele_isc_cm']:.0f}" in isc and "USEJ       TRUE" in isc
    assert 'ISCISHESS  "T1.hess"' in risc and "* XYZFILE 0 1 S1.xyz" in risc and "DELE       -" in risc
    fl = files["07_fluorescence_S1.inp"]
    assert "ESD(FLUOR)" in fl and 'GSHESSIAN  "S0.hess"' in fl and 'ESHESSIAN  "S1.hess"' in fl and "S0.xyz" in fl
    ph = files["08_phosphorescence_T1.inp"]
    assert ph.count("$NEW_JOB") == 2 and "IROOT   3" in ph and 'TSHESSIAN       "T1.hess"' in ph
    s.herzberg_teller = True
    ht = pp.esd_inputs(s, lv)["05_isc_S1_to_T1.inp"]
    assert ht.count("$NEW_JOB") == 2 and "TROOTSSL -1" in ht and "DOHT            TRUE" in ht and "DOSOC   TRUE" in ht


def test_summary_detailed_balance():
    """The values in the request: S1 2.15 eV, T1 1.71 eV, kISC 1.54e10, kRISC 2.17e2 s-1."""
    lv = {"S1_eV": 2.15, "T1_eV": 1.708, "dEST_eV": 0.442}
    out = pp.summary(lv, {"isc": 1.54e10, "risc": 2.17e2})
    assert out["risc_detailed_balance"] == pytest.approx(171, rel=0.05)
    assert out["checks"][0]["ok"]
    assert out["tau_isc_ps"] == pytest.approx(64.9, abs=0.1)
    assert out["tadf_like"] is False


# ------------------------------------------------------------------ API

def _files(name):
    return (name, (DATA / name).read_bytes())


def test_api_full_workflow(client):
    opts = client.get("/api/isc/options").json()
    assert "B3LYP" in opts["functionals"] and "toluene" in opts["solvents"]

    r = client.post("/api/isc/gaussian", json={"structure": WATER, "settings": {"name": "water"}})
    assert r.status_code == 200, r.text
    z = zipfile.ZipFile(io.BytesIO(base64.b64decode(r.json()["content_b64"])))
    assert "water_isc_1_gaussian/02_S1_opt_freq.gjf" in z.namelist()
    assert z.getinfo("water_isc_1_gaussian/run_gaussian.sh").external_attr >> 16 == 0o755

    files = {"s0": _files("S0.fchk"), "s1": _files("S1.fchk"), "t1": _files("T1.fchk"),
             "s0_log": _files("01_S0_opt_freq.log"), "s1_log": _files("02_S1_opt_freq.log"),
             "t1_log": _files("03_T1_opt_freq.log")}
    r = client.post("/api/isc/handoff", data={"settings": json.dumps({"name": "hcho"})}, files=files)
    assert r.status_code == 200, r.text
    h = r.json()
    assert "S1.hess" in h["file_names"] and not h["warnings"]
    lv = h["levels"]

    socs = {}
    for geom in ("T1", "S1"):
        rr = client.post("/api/isc/read", files={"file": _files(f"04_soc_{geom}geom.out")}).json()
        assert rr["type"] == "orca_soc"
        socs[geom] = rr
    socme = {"isc_au": socs["T1"]["socme_isc_au"], "risc_au": socs["S1"]["socme_risc_au"]}
    r = client.post("/api/isc/esd", json={"settings": {"name": "hcho"}, "levels": lv, "socme": socme})
    assert r.status_code == 200, r.text
    assert "05_isc_S1_to_T1.inp" in r.json()["files"]

    rates = {}
    for role, name in (("isc", "05_isc_S1_to_T1.out"), ("risc", "06_risc_T1_to_S1.out"),
                       ("fluorescence", "07_fluorescence_S1.out"), ("phosphorescence", "08_phosphorescence_T1.out")):
        rr = client.post("/api/isc/combine", data={"role": role}, files={"file": _files(name)})
        assert rr.status_code == 200, rr.text
        assert not rr.json()["warnings"]
        rates[role] = rr.json()["rate"]
    wrong = client.post("/api/isc/combine", data={"role": "isc"}, files={"file": _files("06_risc_T1_to_S1.out")}).json()
    assert "RISC" in wrong["warnings"][0]

    s = client.post("/api/isc/summary", json={"levels": lv, "rates": rates}).json()
    assert s["checks"][0]["ok"]


def test_api_read_identifies_files(client):
    for name, kind in (("S0.fchk", "fchk"), ("02_S1_opt_freq.log", "gaussian_log"),
                       ("05_isc_S1_to_T1.out", "orca_esd"), ("04_soc_S1geom.out", "orca_soc")):
        r = client.post("/api/isc/read", files={"file": _files(name)})
        assert r.status_code == 200 and r.json()["type"] == kind, r.text
    assert client.post("/api/isc/read", files={"file": ("x.txt", b"hello")}).status_code == 400
    r = client.post("/api/isc/gaussian", json={"structure": {**WATER, "pbc": [True] * 3,
                                                             "cell": [[9, 0, 0], [0, 9, 0], [0, 0, 9]]}})
    assert r.status_code == 400 and "periodic" in r.json()["detail"]
