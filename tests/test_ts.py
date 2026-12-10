# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The TS tab: VASP NEB set-up and results, Gaussian/ORCA TS inputs and outputs."""

import base64
import io
import math
import zipfile
from pathlib import Path

import numpy as np
import pytest
from ase.build import add_adsorbate, fcc100, molecule
from fastapi.testclient import TestClient

from reticore_studio import ts
from reticore_studio.app import create_app
from reticore_studio.model import to_dict

DATA = Path(__file__).parent / "data" / "ts"


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def _ends():
    slab = fcc100("Cu", size=(2, 2, 3), vacuum=6.0)
    a = 3.61 / math.sqrt(2)
    ini, fin = slab.copy(), slab.copy()
    add_adsorbate(ini, "H", 0.95, (a * 0.5, a * 0.5))
    add_adsorbate(fin, "H", 0.95, (a * 1.5, a * 0.5))
    return ini, fin


def _neb_files():
    root = DATA / "cu100_h_neb"
    return {p.relative_to(DATA).as_posix(): p.read_text(encoding="utf-8") for p in root.rglob("*") if p.is_file()}


# ----------------------------------------------------------------- VASP NEB set-up

def test_neb_setup_writes_vtst_folders():
    ini, fin = _ends()
    s = ts.NebSettings.from_dict({"images": 5, "iopt": 1, "name": "h hop"})
    out = ts.neb_setup(ini, fin, s)
    f = out["files"]
    assert [k for k in f if k.endswith("POSCAR")] == [f"{k:02d}/POSCAR" for k in range(7)]
    incar = f["INCAR"]
    for line in ("IMAGES = 5", "SPRING = -5", "LCLIMB = .TRUE.", "IBRION = 3", "POTIM = 0", "IOPT = 1", "ICHAIN = 0"):
        assert line in incar
    assert s.name == "h_hop"
    assert out["potcar_order"] == ["Cu", "H"]
    assert out["report"]["path_length"] == pytest.approx(3.61 / math.sqrt(2), abs=0.05)
    assert out["movie"].count("image") == 7
    assert not [w for w in out["warnings"] if "close" in w]


def test_neb_unwraps_atoms_across_the_cell():
    ini, fin = _ends()
    ini.positions[-1][0] = 0.1
    fin.positions[-1] = ini.positions[-1] - [0.3, 0.0, 0.0]
    fin.wrap()  # the H now sits on the far side of the cell
    raw = np.linalg.norm(fin.positions[-1] - ini.positions[-1])
    assert raw > 2.0
    out = ts.neb_setup(ini, fin, ts.NebSettings(images=3))
    assert out["report"]["path_length"] == pytest.approx(0.3, abs=0.01)
    assert any("crossed a cell face" in w for w in out["warnings"])


def test_neb_rejects_different_atom_order():
    ini, fin = _ends()
    fin = fin[[len(fin) - 1] + list(range(len(fin) - 1))]
    with pytest.raises(ValueError, match="different order"):
        ts.neb_setup(ini, fin, ts.NebSettings())


def test_neb_flags_clashes_and_large_steps():
    ini, fin = _ends()
    fin.positions[-1] = ini.positions[-1] + [0.0, 0.0, -3.6]  # dives into the slab
    out = ts.neb_setup(ini, fin, ts.NebSettings(images=2, interpolation="linear"))
    text = " ".join(out["warnings"])
    assert "largest step" in text and "too close" in text


def test_neb_settings_validation():
    with pytest.raises(ValueError):
        ts.NebSettings.from_dict({"iopt": 5})
    with pytest.raises(ValueError):
        ts.NebSettings.from_dict({"kpoints": "3 3"})
    with pytest.raises(ValueError):
        ts.NebSettings.from_dict({"images": 0})


# ----------------------------------------------------------------- VASP NEB results

def test_neb_results_from_folder():
    data = ts.read_neb_files(_neb_files())
    p = ts.neb_profile(data)
    assert p["highest_image"] == "03"
    assert p["barrier_forward"] == pytest.approx(0.1535, abs=1e-3)
    assert p["barrier_reverse"] == pytest.approx(0.1505, abs=1e-3)
    assert p["reaction_energy"] == pytest.approx(0.003, abs=1e-4)
    assert p["units"]["distance"] == "Å"
    assert p["movie"] and p["movie"].count("image") == 7
    # neb.dat round trip
    again = ts.neb_profile(ts.read_neb_dat(p["neb_dat"]))
    assert again["barrier_forward"] == pytest.approx(p["barrier_forward"], abs=1e-4)
    # spline passes through the images
    xs, ys = np.array(p["spline"]["x"]), np.array(p["spline"]["y"])
    for pt in p["points"]:
        assert np.interp(pt["s"], xs, ys) == pytest.approx(pt["E"], abs=2e-3)


def test_neb_results_outcars_only_use_vtst_distances():
    files = {k: v for k, v in _neb_files().items() if k.endswith("OUTCAR")}
    data = ts.read_neb_files(files)
    assert data["s"][-1] == pytest.approx(3.61 / math.sqrt(2), abs=0.01)
    assert data["movie"] is None


def test_neb_results_endpoint_energy_needed():
    files = {k: v for k, v in _neb_files().items() if not k.startswith("cu100_h_neb/06/OUTCAR")}
    with pytest.raises(ValueError, match="end point"):
        ts.read_neb_files(files)
    data = ts.read_neb_files(files, {"last": -45.868234})
    assert ts.neb_profile(data)["reaction_energy"] == pytest.approx(0.003, abs=1e-4)


# ----------------------------------------------------------------- Gaussian / ORCA inputs

def _water():
    a = molecule("H2O")
    return a.get_chemical_symbols(), a.positions.tolist()


def test_gaussian_ts_then_irc():
    s = ts.TsSettings.from_dict({"program": "gaussian", "mode": "ts", "solvent": "water", "basis": "def2-SVP"})
    files = ts.ts_inputs(s, {"guess": _water()})
    g = files["ts.gjf"]
    assert "Opt=(TS,CalcFC,NoEigenTest,RecalcFC=5,MaxCycles=100) Freq" in g
    assert "B3LYP/Def2SVP EmpiricalDispersion=GD3BJ SCRF=(PCM,Solvent=water)" in g
    assert "--Link1--" in g and "IRC=(RCFC,MaxPoints=30,StepSize=10) Geom=AllCheck Guess=Read" in g
    assert g.count("%chk=ts.chk") == 2


def test_gaussian_qst2_needs_matching_order():
    s = ts.TsSettings.from_dict({"program": "gaussian", "mode": "qst2", "irc": False})
    sym, pos = _water()
    files = ts.ts_inputs(s, {"reactant": (sym, pos), "product": (sym, pos)})
    g = files["ts.gjf"]
    assert "Opt=(QST2,CalcFC,MaxCycles=100)" in g and "reactant" in g and "product" in g and "--Link1--" not in g
    with pytest.raises(ValueError, match="atom order"):
        ts.ts_inputs(s, {"reactant": (sym, pos), "product": (sym[::-1], pos)})
    with pytest.raises(ValueError, match="needs the product"):
        ts.ts_inputs(s, {"reactant": (sym, pos)})


def test_gaussian_m062x_uses_zero_damping():
    s = ts.TsSettings.from_dict({"program": "gaussian", "mode": "ts", "functional": "M06-2X", "basis": "6-31G(d)"})
    assert "EmpiricalDispersion=GD3 " in ts.ts_inputs(s, {"guess": _water()})["ts.gjf"]


def test_orca_optts_and_nebts():
    s = ts.TsSettings.from_dict({"program": "orca", "mode": "optts", "name": "w"})
    f = ts.ts_inputs(s, {"guess": _water()})
    inp = f["w.inp"]
    assert "! B3LYP def2-SVP D3BJ def2/J RIJCOSX OptTS Freq IRC TightSCF" in inp
    assert "Calc_Hess true" in inp and "Recalc_Hess 5" in inp and "Direction both" in inp
    assert "* xyzfile 0 1 ts_guess.xyz" in inp and "ts_guess.xyz" in f
    s = ts.TsSettings.from_dict({"program": "orca", "mode": "nebts", "functional": "r2SCAN-3c", "neb_images": 10})
    f = ts.ts_inputs(s, {"reactant": _water(), "product": _water()})
    inp = f["ts.inp"]
    assert "! r2SCAN-3c NEB-TS Freq IRC" in inp
    assert 'NEB_End_XYZFile "product.xyz"' in inp and "NImages 10" in inp and "NEB_TS_XYZFile" not in inp
    assert set(f) == {"ts.inp", "reactant.xyz", "product.xyz", "README.md"}


def test_bad_charge_multiplicity():
    s = ts.TsSettings.from_dict({"program": "orca", "mode": "optts", "multiplicity": 2})
    with pytest.raises(ValueError, match="impossible"):
        ts.ts_inputs(s, {"guess": _water()})


# ----------------------------------------------------------------- reading outputs

def test_read_gaussian_ts_and_irc():
    r = ts.read_output("hcn.log", (DATA / "hcn_ts_irc.log").read_text())
    assert r["type"] == "gaussian"
    assert r["frequencies"][0] == pytest.approx(-1185.62)
    assert r["verdict"]["ok"] is True and r["verdict"]["n_imag"] == 1
    assert r["energy"] == pytest.approx(-93.3741215)
    assert r["converged"] is True
    assert r["symbols"] == ["C", "N", "H"]
    assert r["modes"][0][2] == [0.6, 0.79, 0.0]
    irc = r["irc"]
    assert irc["points"] == 17 and irc["ts_index"] == 8 and irc["both_sides"]
    assert irc["barrier_from_first_kcal"] > 0 and irc["barrier_from_last_kcal"] > irc["barrier_from_first_kcal"]
    assert irc["movie"].count("IRC point") == 17


def test_read_orca_optts_irc():
    r = ts.read_output("hcn.out", (DATA / "hcn_optts_irc.out").read_text())
    assert r["type"] == "orca"
    assert r["frequencies"] == [-1185.62, 2047.31, 2621.87]
    assert r["modes"][0][2] == pytest.approx([0.6, 0.79, 0.0])
    assert r["verdict"]["ok"] is True and r["converged"] is True
    assert r["irc"]["ts_index"] == 8
    assert r["irc"]["barrier_from_last_kcal"] == pytest.approx(0.0423 * 627.5095 * (1 - math.exp(-(1.6 / 0.7) ** 2)), abs=0.05)


def test_read_orca_neb_path_summary():
    r = ts.read_output("neb.out", (DATA / "hcn_nebts.out").read_text())
    n = r["neb"]
    assert len(n["rows"]) == 10 and n["has_dist"]
    top = max(range(10), key=lambda k: n["rows"][k]["E"])
    assert n["ci"] == top
    assert n["barrier_kcal"] == pytest.approx(n["ts"]["dE_kcal"]) and n["barrier_kcal"] > n["rows"][top]["dE_kcal"]


def test_verdicts():
    def res(freqs):
        return ts.TsResult("orca", frequencies=freqs)
    assert ts.verdict(res([-30.0, 100.0]))["ok"] is False  # tiny imaginary
    assert ts.verdict(res([120.0, 300.0]))["n_imag"] == 0
    assert "higher-order" in ts.verdict(res([-500.0, -80.0, 100.0]))["text"]


def test_mode_frames_and_displacement():
    pos = [[0, 0, 0], [0, 0, 1.2]]
    mode = [[0, 0, 0.1], [0, 0, -0.2]]
    frames = ts.mode_frames(pos, mode, amplitude=0.4, n=8)
    assert len(frames) == 8
    swing = max(abs(f[1][2] - 1.2) for f in frames)
    assert swing == pytest.approx(0.4, abs=1e-6)
    plus, minus = ts.displaced(pos, mode, 0.1)
    assert plus[1][2] == pytest.approx(1.1) and minus[1][2] == pytest.approx(1.3)


def test_xyz_trajectory_with_energies():
    text = "".join(f"2\nCoordinates from ORCA-job x E {-1.0 - 0.01 * (k - 2) ** 2:.6f}\nH 0 0 0\nH 0 0 {0.7 + 0.1 * k:.3f}\n" for k in range(5))
    r = ts.read_output("x_IRC_Full_trj.xyz", text)
    assert r["frames"] == 5 and r["irc"]["ts_index"] == 2


# ----------------------------------------------------------------- HTTP

def test_api_neb_setup_and_results(client):
    ini, fin = _ends()
    r = client.post("/api/ts/neb/setup", json={"initial": to_dict(ini), "final": to_dict(fin), "settings": {"images": 3}, "save": True})
    assert r.status_code == 200, r.text
    body = r.json()
    z = zipfile.ZipFile(io.BytesIO(base64.b64decode(body["content_b64"])))
    names = z.namelist()
    assert "neb_neb/INCAR" in names and "neb_neb/04/POSCAR" in names and "neb_neb/run_neb.sh" in names

    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zz:
        for k, v in _neb_files().items():
            zz.writestr(k, v)
    r = client.post("/api/ts/neb/results", files=[("files", ("run.zip", buf.getvalue()))])
    assert r.status_code == 200, r.text
    assert r.json()["highest_image"] == "03"

    # a folder upload: one file per part, named by its relative path
    parts = [("files", (k, v.encode())) for k, v in _neb_files().items()]
    r = client.post("/api/ts/neb/results", files=parts)
    assert r.status_code == 200, r.text


def test_api_molecular(client):
    w = to_dict(molecule("H2O"))
    w["pbc"] = [False] * 3
    r = client.post("/api/ts/inputs", json={"structures": {"guess": w}, "settings": {"program": "orca", "mode": "optts"}})
    assert r.status_code == 200, r.text
    assert "ts.inp" in r.json()["files"]
    r = client.post("/api/ts/inputs", json={"structures": {}, "settings": {"program": "gaussian", "mode": "qst3"}})
    assert r.status_code == 400
    r = client.post("/api/ts/read", files={"file": ("hcn.log", (DATA / "hcn_ts_irc.log").read_bytes())})
    assert r.status_code == 200 and r.json()["verdict"]["ok"]
    body = r.json()
    r = client.post("/api/ts/mode", json={"symbols": body["symbols"], "positions": body["positions"], "mode": body["modes"][0]})
    assert r.status_code == 200 and r.json()["movie"].startswith("3\n")
    r = client.post("/api/ts/read", files={"file": ("notes.txt", b"hello")})
    assert r.status_code == 400


def test_api_structure_file(client):
    r = client.post("/api/ts/structure", files={"file": ("CONTCAR", (DATA / "cu100_h_neb" / "00" / "CONTCAR").read_bytes())})
    assert r.status_code == 200, r.text
    assert r.json()["symbols"].count("H") == 1


def test_api_structure_from_ts_output_is_the_ts(client):
    for f in ("hcn_ts_irc.log", "hcn_optts_irc.out"):
        r = client.post("/api/ts/structure", files={"file": (f, (DATA / f).read_bytes())})
        assert r.status_code == 200, r.text
        assert r.json()["positions"][2] == pytest.approx([1.1, 0.13, 0.0])
