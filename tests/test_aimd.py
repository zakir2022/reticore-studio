# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""MD tab: readers, equilibration, RDF, MSD, player frames and input templates."""

from __future__ import annotations

import base64
import io
import zipfile
from pathlib import Path

import numpy as np
import pytest
from ase.build import bulk
from fastapi.testclient import TestClient

from reticore_studio import aimd
from reticore_studio.app import create_app

DATA = Path(__file__).parent / "data" / "aimd"


def files(*names):
    return [(n, (DATA / n).read_bytes()) for n in names]


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def si8():
    a = bulk("Si", "diamond", 5.43, cubic=True)
    return {"name": "si8", "symbols": a.get_chemical_symbols(), "positions": a.positions.tolist(),
            "cell": a.cell.tolist(), "pbc": [True, True, True]}


# ------------------------------------------------------------------ readers


def test_vasp_xdatcar_oszicar_incar():
    run = aimd.build_run(files("XDATCAR", "OSZICAR", "INCAR"))
    assert run.program == "VASP"
    assert run.nframes == 60 and len(run.symbols) == 32
    assert run.symbols[:24] == ["Cu"] * 24 and run.symbols[24:] == ["Au"] * 8
    assert run.periodic
    assert np.allclose(run.frame_time[:3], [0, 2, 4])  # POTIM from the INCAR
    tr = run.traces
    assert len(tr["time"]) == 60 and tr["time"][0] == 2.0
    assert {"temperature", "potential", "conserved", "kinetic"} <= set(tr)
    assert np.allclose(tr["conserved"], tr["potential"] + tr["kinetic"], atol=1e-5)
    assert not run.notes


def test_vasp_without_potim_says_so():
    run = aimd.build_run(files("XDATCAR", "OSZICAR"))
    assert any("POTIM" in n for n in run.notes)
    assert run.frame_time[1] == 1.0
    run = aimd.build_run(files("XDATCAR", "OSZICAR"), dt_fs=2.0)
    assert run.frame_time[1] == 2.0 and not run.notes


def test_vasprun_matches_xdatcar():
    run = aimd.build_run(files("vasprun.xml"))
    ref = aimd.build_run(files("XDATCAR"), dt_fs=2.0)
    assert run.nframes == ref.nframes
    assert np.allclose(run.positions, ref.positions, atol=1e-5)
    assert np.allclose(run.frame_time, ref.frame_time)  # POTIM read from vasprun
    tr = run.traces
    osz = aimd.read_oszicar((DATA / "OSZICAR").read_text())
    assert np.allclose(tr["kinetic"], osz["kinetic"], rtol=1e-4)
    assert np.allclose(tr["potential"], osz["potential"], atol=1e-6)
    # temperature from the kinetic energy with 3N - 3 degrees of freedom
    assert np.allclose(tr["temperature"], 2 * tr["kinetic"] / (93 * aimd.KB_EV))
    # pressure: trace/3 of the vasprun stress, the same number CP2K writes
    cp2k = aimd.read_cp2k_stress((DATA / "cuau-1.stress").read_text())
    assert np.allclose(tr["pressure"], cp2k["pressure"], rtol=1e-5, atol=1e-6)


def test_xdatcar_variable_cell():
    text = (DATA / "XDATCAR").read_text().splitlines()
    head, body = text[:7], text[7:]
    out, k = [], 0
    nat = 32
    while k < len(body):
        scale = 1.0 + 0.01 * (k // (nat + 1))
        out += [head[0], f"   {scale:.4f}", *head[2:7], *body[k : k + nat + 1]]
        k += nat + 1
    _sy, _pos, cells = aimd.read_xdatcar("\n".join(out))
    vols = [abs(np.linalg.det(c)) for c in cells]
    assert len(cells) == 60 and vols[-1] > vols[0] * 1.5


def test_cp2k_files():
    run = aimd.build_run(files("cuau-pos-1.xyz", "cuau-1.ener", "cuau-1.cell", "cuau-1.stress"))
    assert run.program == "CP2K"
    assert run.nframes == 60 and run.periodic
    assert np.allclose(run.frame_time[:3], [0, 2, 4])
    tr = run.traces
    assert {"temperature", "potential", "conserved", "kinetic", "pressure", "time"} <= set(tr)
    vasp = aimd.build_run(files("XDATCAR", "OSZICAR", "INCAR"))
    # the same run written both ways: same energies (Hartree converted to eV)
    assert np.allclose(tr["potential"], vasp.traces["potential"], atol=1e-6)
    assert np.allclose(tr["temperature"], vasp.traces["temperature"], atol=0.6)


def test_cp2k_cell_from_input_or_typed():
    inp = b"&FORCE_EVAL\n &SUBSYS\n  &CELL\n   ABC [angstrom] 7.4 7.4 7.4\n  &END CELL\n &END SUBSYS\n&END FORCE_EVAL\n"
    run = aimd.build_run(files("cuau-pos-1.xyz", "cuau-1.ener") + [("md.inp", inp)])
    assert run.periodic and np.allclose(np.diag(run.cells[0]), 7.4)
    run = aimd.build_run(files("cuau-pos-1.xyz", "cuau-1.ener"))
    assert not run.periodic and any("cell" in n for n in run.notes)
    run = aimd.build_run(files("cuau-pos-1.xyz", "cuau-1.ener"), cell_abc=[7.4, 7.4, 7.4])
    assert run.periodic


def test_qe_md_output():
    run = aimd.build_run(files("qe_si8_svr.out"))
    assert run.program == "Quantum ESPRESSO"
    assert len(run.symbols) == 8 and run.periodic
    tr = run.traces
    assert len(tr["time"]) == 40
    assert tr["time"][1] - tr["time"][0] == pytest.approx(2.0, abs=1e-6)
    assert {"temperature", "conserved", "kinetic", "potential", "pressure"} <= set(tr)
    assert 1000 < tr["temperature"][0] < 4000
    assert run.frame_time[1] == pytest.approx(2.0, abs=1e-6)


def test_two_files_of_one_kind_rejected():
    with pytest.raises(ValueError, match="Two"):
        aimd.build_run(files("XDATCAR") + [("XDATCAR_2", (DATA / "XDATCAR").read_bytes())])


def test_energies_without_positions_rejected():
    with pytest.raises(ValueError, match="no positions"):
        aimd.build_run(files("OSZICAR"))


# ------------------------------------------------------------------ statistics


def test_equilibration_finds_the_drift():
    rng = np.random.default_rng(1)
    n = 2000
    x = rng.normal(0, 1, n)
    x[:400] += np.linspace(30, 0, 400)  # relaxing start, then stationary noise
    t0, g, neff = aimd.detect_equilibration(x)
    assert 300 <= t0 <= 600
    assert g >= 1 and neff > 1000


def test_statistical_inefficiency_of_correlated_noise():
    rng = np.random.default_rng(2)
    white = rng.normal(size=20000)
    assert aimd.statistical_inefficiency(white) == pytest.approx(1.0, abs=0.2)
    ar = np.zeros(20000)
    for i in range(1, len(ar)):
        ar[i] = 0.9 * ar[i - 1] + white[i]
    # AR(1): g = (1 + phi) / (1 - phi) = 19
    assert aimd.statistical_inefficiency(ar) == pytest.approx(19, rel=0.25)


def test_trace_analysis_manual_start_and_drift():
    run = aimd.build_run(files("XDATCAR", "OSZICAR", "INCAR"))
    ta = aimd.trace_analysis(run, start_fs=40.0)
    assert ta["start_fs"] == 40.0 and not ta["auto"]
    assert ta["averages"]["temperature"]["mean"] > 500
    assert "drift_meV_atom_ps" in ta
    auto = aimd.trace_analysis(run)
    assert auto["auto"] and 0 <= auto["start_fs"] <= 0.75 * 120


# ------------------------------------------------------------------ structure


def test_rdf_ideal_gas_is_one():
    rng = np.random.default_rng(3)
    nf, n, L = 30, 200, 12.0
    pos = rng.uniform(0, L, (nf, n, 3))
    cells = np.repeat((np.eye(3) * L)[None], nf, axis=0)
    run = aimd.Run(["Ar"] * n, pos, cells, np.arange(nf) * 1.0)
    res = aimd.rdf(run, rmax=5.0, dr=0.1)
    g = np.array(res["pairs"][0]["g"])
    r = np.array(res["pairs"][0]["r"])
    assert abs(g[r > 2].mean() - 1.0) < 0.03
    cn = res["pairs"][0]["cn"][-1]
    assert cn == pytest.approx((n - 1) / L**3 * 4 / 3 * np.pi * 5.0**3, rel=0.05)


def test_rdf_of_crystal_silicon():
    a = bulk("Si", "diamond", 5.43, cubic=True) * 2
    pos = np.repeat(a.positions[None], 3, axis=0)
    run = aimd.Run(a.get_chemical_symbols(), pos, np.repeat(np.array(a.cell)[None], 3, axis=0), np.arange(3.0))
    p = aimd.rdf(run, rmax=4.0, dr=0.01)["pairs"][0]
    assert p["r_peak"] == pytest.approx(2.351, abs=0.03)
    assert p["cn_first_shell"] == pytest.approx(4.0, abs=0.01)


def test_rdf_ignores_an_atoms_own_image():
    """In a small cell every atom sees itself one lattice vector away: no spike there."""
    rng = np.random.default_rng(6)
    nf, n, L = 40, 16, 5.43
    pos = rng.uniform(0, L, (nf, n, 3))
    run = aimd.Run(["Si"] * n, pos, np.repeat((np.eye(3) * L)[None], nf, axis=0), np.arange(nf) * 1.0)
    res = aimd.rdf(run, rmax=6.0, dr=0.05)
    g = np.array(res["pairs"][0]["g"])
    r = np.array(res["pairs"][0]["r"])
    assert g[(r > 5.3) & (r < 5.6)].max() < 2.0
    assert res["note"] and res["half_cell"] == pytest.approx(L / 2)


def test_rdf_pairs_and_counts():
    run = aimd.build_run(files("XDATCAR", "OSZICAR", "INCAR"))
    res = aimd.rdf(run)
    pairs = [p["pair"] for p in res["pairs"]]
    assert pairs == ["Cu-Cu", "Cu-Au", "Au-Au"]
    cu_cu = res["pairs"][0]
    assert 2.0 < cu_cu["r_peak"] < 3.0  # EMT Cu-Cu first shell
    assert 3.0 < cu_cu["r_min"] < 4.2
    # a liquid metal: about 12 neighbours in the first shell
    assert 9 < cu_cu["cn_first_shell"] + np.interp(cu_cu["r_min"], res["pairs"][1]["r"], res["pairs"][1]["cn"]) < 15


def test_rdf_needs_a_cell():
    run = aimd.Run(["Ar"] * 2, np.zeros((3, 2, 3)), None, np.arange(3.0))
    with pytest.raises(ValueError, match="periodic"):
        aimd.rdf(run)


def test_msd_of_random_walk():
    """Unwrapped MSD of a random walk in a periodic box gives the set D."""
    rng = np.random.default_rng(4)
    nf, n, L, dt = 2000, 50, 10.0, 1.0
    D = 1e-4  # cm^2/s
    D_a2fs = D / aimd.A2FS_TO_CM2S
    steps = rng.normal(0, np.sqrt(2 * D_a2fs * dt), (nf, n, 3))
    true = np.cumsum(steps, axis=0)
    wrapped = true % L  # as written by the program
    cells = np.repeat((np.eye(3) * L)[None], nf, axis=0)
    run = aimd.Run(["Li"] * n, wrapped, cells, np.arange(nf) * dt)
    assert np.allclose(aimd.unwrap(run) - aimd.unwrap(run)[0], true - true[0], atol=1e-9)
    res = aimd.msd(run)
    li = res["elements"][0]
    assert li["D_cm2_s"] == pytest.approx(D, rel=0.15)
    assert li["D_xy_cm2_s"] == pytest.approx(D, rel=0.2)
    assert li["D_z_cm2_s"] == pytest.approx(D, rel=0.3)
    assert li["alpha"] == pytest.approx(1.0, abs=0.1)


def test_msd_fft_matches_direct():
    rng = np.random.default_rng(5)
    x = np.cumsum(rng.normal(size=(50, 4)), axis=0)
    fast = aimd._msd_fft(x)
    direct = np.array([np.mean((x[k:] - x[: len(x) - k]) ** 2, axis=0) for k in range(len(x))])
    assert np.allclose(fast, direct, atol=1e-8)


def test_msd_removes_centre_of_mass_drift():
    nf, n = 200, 10
    pos = np.zeros((nf, n, 3)) + np.arange(n)[None, :, None]
    pos[:, :, 0] += np.arange(nf)[:, None] * 0.1  # everything drifts together
    run = aimd.Run(["Ar"] * n, pos, np.repeat((np.eye(3) * 50)[None], nf, axis=0), np.arange(nf) * 1.0)
    assert aimd.msd(run)["elements"][0]["D_cm2_s"] == pytest.approx(0.0, abs=1e-12)


def test_player_frames_are_thinned_and_wrapped():
    run = aimd.build_run(files("cuau-pos-1.xyz", "cuau-1.ener", "cuau-1.cell"))
    pl = aimd.player_frames(run, max_frames=20)
    assert len(pl["frames"]) == 20 and pl["frames"][-1]["i"] == 59
    L = run.cells[0][0][0]
    p = np.array(pl["frames"][5]["positions"])
    assert p.min() >= -1e-3 and p.max() <= L + 1e-3


# ------------------------------------------------------------------ templates


@pytest.mark.parametrize("th", ["csvr", "nose", "nhc", "langevin", "andersen"])
def test_vasp_nvt_templates(th):
    files_, notes = aimd.md_templates(aimd.MDTemplateRequest(structure=si8(), program="vasp", thermostat=th,
                                                              temperature=500, timestep_fs=1.5, tau_fs=60))
    incar = files_["INCAR"]
    assert "IBRION  = 0" in incar and "TEBEG   = 500" in incar and "POTIM   = 1.5" in incar
    assert "ISYM    = 0" in incar and "ISIF    = 2" in incar
    algo = {"csvr": "MDALGO  = 5", "nose": "MDALGO  = 2", "nhc": "MDALGO  = 4", "langevin": "MDALGO  = 3",
            "andersen": "MDALGO  = 1"}[th]
    assert algo in incar
    if th == "csvr":
        assert "CSVR_PERIOD = 60" in incar
    if th == "nhc":
        assert "NHC_PERIOD  = 40" in incar  # 60 fs / 1.5 fs
    if th == "langevin":
        assert "LANGEVIN_GAMMA = 16.6667" in incar  # 1000/60 ps^-1
    assert files_["POSCAR"].splitlines()[5].split() == ["Si"]
    assert "Gamma" in files_["KPOINTS"]
    assert any("POTCAR" in n for n in notes)


def test_vasp_nve_and_langevin_per_species():
    d = si8()
    d["symbols"][0] = "O"
    f, _ = aimd.md_templates(aimd.MDTemplateRequest(structure=d, program="vasp", ensemble="NVE"))
    assert "MDALGO  = 1" in f["INCAR"] and "ANDERSEN_PROB = 0.0" in f["INCAR"]
    f, _ = aimd.md_templates(aimd.MDTemplateRequest(structure=d, program="vasp", thermostat="langevin", tau_fs=100))
    assert "LANGEVIN_GAMMA = 10 10" in f["INCAR"]
    assert f["POSCAR"].splitlines()[5].split() == ["O", "Si"]  # species order matches the gammas


@pytest.mark.parametrize("ens,th", [("NVT", "csvr"), ("NVT", "nose"), ("NVE", None)])
def test_cp2k_templates(ens, th):
    f, _ = aimd.md_templates(aimd.MDTemplateRequest(structure=si8(), program="cp2k", ensemble=ens, thermostat=th,
                                                     timestep_fs=0.5, tau_fs=100, temperature=350))
    inp = f["md.inp"]
    assert "RUN_TYPE MD" in inp and f"ENSEMBLE {ens}" in inp
    assert "TIMESTEP [fs] 0.5" in inp and "TEMPERATURE [K] 350" in inp
    assert "UKS .FALSE." in inp and "STRESS_TENSOR ANALYTICAL" in inp
    assert inp.count("&MOTION") == 1 and inp.index("&END FORCE_EVAL") < inp.index("&MOTION")
    if ens == "NVT":
        assert f"TYPE {th.upper()}" in inp and "TIMECON [fs] 100" in inp
    else:
        assert "&THERMOSTAT" not in inp
    # balanced sections
    opens = sum(1 for line in inp.splitlines() if line.strip().startswith("&") and not line.strip().startswith("&END"))
    closes = sum(1 for line in inp.splitlines() if line.strip().startswith("&END"))
    assert opens == closes


@pytest.mark.parametrize("th", ["svr", "berendsen", "andersen", "nose"])
def test_qe_templates(th):
    f, _ = aimd.md_templates(aimd.MDTemplateRequest(structure=si8(), program="qe", thermostat=th, timestep_fs=2,
                                                     tau_fs=40, temperature=1500, steps=6))
    text = f["md.in"]
    assert "calculation      = 'md'" in text
    assert "dt               = 41.3411" in text  # 2 fs in Rydberg atomic units
    assert f"ion_temperature  = '{th}'" in text
    assert "&CELL" not in text and "&FCP" not in text
    if th == "nose":
        assert "fnosep           = 25.0" in text  # THz = 1/(40 fs)
    else:
        assert "nraise           = 20" in text


def test_qe_sample_was_written_by_the_template():
    """The QE sample run used above came from this template (pw.x accepted it)."""
    f, _ = aimd.md_templates(aimd.MDTemplateRequest(structure=si8(), program="qe", thermostat="svr", timestep_fs=2,
                                                     tau_fs=40, temperature=2500, steps=40, encut=12))
    sample = (DATA / "qe_si8_svr.in").read_text()
    for line in ("calculation      = 'md'", "ion_temperature  = 'svr'", "nraise           = 20", "dt               = 41.3411"):
        assert line in f["md.in"] and line in sample


def test_template_rejects_molecule_and_bad_step():
    mol = {"symbols": ["O", "H", "H"], "positions": [[0, 0, 0], [0, 0.76, 0.59], [0, -0.76, 0.59]]}
    with pytest.raises(ValueError, match="periodic"):
        aimd.md_templates(aimd.MDTemplateRequest(structure=mol))
    with pytest.raises(ValueError, match="time step"):
        aimd.md_templates(aimd.MDTemplateRequest(structure=si8(), timestep_fs=20))


def test_hydrogen_timestep_note():
    d = si8()
    d["symbols"][0] = "H"
    _, notes = aimd.md_templates(aimd.MDTemplateRequest(structure=d, timestep_fs=1.0))
    assert any("0.5 fs" in n for n in notes)


# ------------------------------------------------------------------ API


def test_api_open_analyse_csv(client):
    up = [("files", (n, (DATA / n).read_bytes())) for n in ("XDATCAR", "OSZICAR", "INCAR")]
    r = client.post("/api/aimd/open", files=up)
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["summary"]["natoms"] == 32 and d["summary"]["pairs"] == ["Cu-Cu", "Cu-Au", "Au-Au"]
    assert len(d["traces"]["time"]) == 60
    assert d["rdf"]["pairs"] and d["msd"]["elements"]
    assert d["player"]["frames"][0]["cell"]
    r = client.post("/api/aimd/analyse", json={"id": d["id"], "start_fs": 30, "rmax": 5, "what": ["rdf"]})
    assert r.status_code == 200, r.text
    a = r.json()
    assert a["equilibration"]["start_fs"] == 30 and a["rdf"]["rmax"] == 5 and "msd" not in a
    r = client.post("/api/aimd/csv", json={"id": d["id"]})
    z = zipfile.ZipFile(io.BytesIO(base64.b64decode(r.json()["content_b64"])))
    assert {"traces.csv", "rdf.csv", "msd.csv", "diffusion.csv", "README.txt"} <= set(z.namelist())
    assert z.read("traces.csv").decode().startswith("time_fs,temperature_K")


def test_api_unknown_run(client):
    r = client.post("/api/aimd/analyse", json={"id": "nope"})
    assert r.status_code == 404 and "Open the files again" in r.json()["detail"]


def test_api_open_error_is_readable(client):
    r = client.post("/api/aimd/open", files=[("files", ("OSZICAR", (DATA / "OSZICAR").read_bytes()))])
    assert r.status_code == 400 and "no positions" in r.json()["detail"]


def test_api_template_zip(client):
    r = client.post("/api/aimd/template/zip", json={"structure": si8(), "program": "cp2k", "ensemble": "NVT"})
    assert r.status_code == 200, r.text
    z = zipfile.ZipFile(io.BytesIO(base64.b64decode(r.json()["content_b64"])))
    assert sorted(n.split("/")[1] for n in z.namelist()) == ["README_MD.txt", "md.inp"]
    info = client.get("/api/aimd/info").json()
    assert set(info["thermostats"]) == {"vasp", "cp2k", "qe"}
