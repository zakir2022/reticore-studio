# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Normal modes, IR intensities and phonopy phonons (the Vibrations tab)."""

import base64
import io
import zipfile
from pathlib import Path

import numpy as np
import pytest
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.io import read, write
from fastapi.testclient import TestClient

from reticore_studio import vibrations as vib
from reticore_studio.app import create_app

DATA = Path(__file__).parent / "data"


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def _open(client, name):
    r = client.post("/api/vib/modes", files={"file": (name, (DATA / name).read_bytes())})
    assert r.status_code == 200, r.text
    return r.json()


def test_gaussian_modes(client):
    r = _open(client, "water_gaussian.log")
    assert r["program"] == "Gaussian"
    assert r["structure"]["formula"] == "H2O"
    assert [m["freq"] for m in r["modes"]] == [1713.09, 3727.28, 3849.05]
    assert [m["sym"] for m in r["modes"]] == ["A1", "A1", "B2"]
    assert r["modes"][0]["ir"] == pytest.approx(75.4193)
    assert r["n_imaginary"] == 0
    v = np.array(r["modes"][2]["vector"])
    assert v.shape == (3, 3)
    assert np.linalg.norm(v, axis=1).max() == pytest.approx(1.0, abs=1e-4)


def test_orca_imaginary_mode(client):
    r = _open(client, "water_ts_orca.out")
    assert r["program"] == "ORCA"
    freqs = [m["freq"] for m in r["modes"]]
    assert freqs == [-412.33, 3727.28, 3849.05]  # translations and rotations dropped
    assert r["modes"][0]["imaginary"]
    assert r["n_imaginary"] == 1
    assert "imaginary" in r["messages"][0]
    assert r["modes"][2]["ir"] == pytest.approx(18.67)


def test_vasp_outcar_ir_from_born_charges():
    r = vib.read_modes(DATA / "co_box_OUTCAR")
    assert r["program"] == "VASP"
    assert r["structure"]["pbc"] == [True, True, True]
    stretch = r["modes"][-1]
    assert stretch["freq"] == pytest.approx(2133.94)
    # a diatomic with Born charges +/-q: I = 42.2561 q^2 / mu (POMASS 12.01 and 16.00)
    mu = 12.01 * 16.00 / (12.01 + 16.00)
    assert stretch["ir"] == pytest.approx(42.2561 * 4 / mu, rel=1e-3)
    # f/i lines become negative, but tiny ones only rate a note
    assert r["modes"][0]["freq"] < 0 and r["n_imaginary"] == 0
    assert any("numerical noise" in m for m in r["messages"])


def test_qe_dyn_matches_vasp():
    r = vib.read_modes(DATA / "co_box.dyn")
    assert r["program"] == "Quantum ESPRESSO"
    cell = np.array(r["structure"]["cell"])
    assert np.allclose(cell, 10.0 * np.eye(3), atol=1e-4)
    stretch = r["modes"][-1]
    mu = 12.011 * 15.999 / (12.011 + 15.999)
    assert stretch["ir"] == pytest.approx(42.2561 * 4 / mu, rel=1e-3)
    # the stretch moves the two atoms in opposite directions along z
    v = np.array(stretch["vector"])
    assert v[0, 2] * v[1, 2] < 0 and abs(v[0, 0]) < 1e-6


def test_molden():
    r = vib.read_modes(DATA / "water.molden")
    assert r["structure"]["positions"][1][1] == pytest.approx(0.763239, abs=1e-5)
    assert [m["ir"] for m in r["modes"]] == [75.42, 2.36, 18.67]


def test_unrecognised_file(client):
    r = client.post("/api/vib/modes", files={"file": ("notes.txt", b"hello")})
    assert r.status_code == 400
    assert "recognise" in r.json()["detail"]


def test_displace_along_mode(client):
    r = _open(client, "water_ts_orca.out")
    s = {k: r["structure"][k] for k in ("name", "symbols", "positions", "cell", "pbc")}
    out = client.post("/api/vib/displace", json={"structure": s, "vector": r["modes"][0]["vector"], "amplitude": 0.1})
    assert out.status_code == 200
    moved = np.array(out.json()["positions"]) - np.array(s["positions"])
    assert np.linalg.norm(moved, axis=1).max() == pytest.approx(0.1, abs=1e-4)


def _setup(client, atoms, program="vasp", sc=(3, 3, 3)):
    s = {"name": "Cu", "symbols": atoms.get_chemical_symbols(), "positions": atoms.positions.tolist(),
         "cell": np.asarray(atoms.cell).tolist(), "pbc": [True] * 3}
    r = client.post("/api/phonons/setup", json={"structure": s, "program": program, "supercell": list(sc)})
    assert r.status_code == 200, r.text
    return r.json(), zipfile.ZipFile(io.BytesIO(base64.b64decode(r.json()["content_b64"])))


def test_phonopy_setup_qe(client):
    info, z = _setup(client, bulk("Cu", "fcc", a=3.6), "qe")
    names = z.namelist()
    assert info["n_displacements"] == 1 and info["supercell_atoms"] == 27
    assert any(n.endswith("disp-001.in") for n in names)
    pw = z.read([n for n in names if n.endswith("disp-001.in")][0]).decode()
    assert "tprnfor" in pw and "Cu.UPF" in pw


def test_phonopy_needs_a_crystal(client):
    s = {"symbols": ["O", "H", "H"], "positions": [[0, 0, 0], [0, 0.76, 0.5], [0, -0.76, 0.5]]}
    r = client.post("/api/phonons/setup", json={"structure": s, "program": "vasp"})
    assert r.status_code == 400


def test_phonopy_round_trip(client, tmp_path):
    """Set up Cu, compute forces with EMT, read them back in shuffled order."""
    info, z = _setup(client, bulk("Cu", "fcc", a=3.6))
    disp = [n for n in z.namelist() if n.endswith("phonopy_disp.yaml")][0]
    files = [("files", ("phonopy_disp.yaml", z.read(disp)))]
    for n in sorted(z.namelist(), reverse=True):
        if n.endswith("/POSCAR"):
            a = read(io.StringIO(z.read(n).decode()), format="vasp")
            a.calc = EMT()
            a.get_forces()
            buf = io.StringIO()
            write(buf, a, format="extxyz")
            files.append(("files", ("run.xyz", buf.getvalue().encode())))
    r = client.post("/api/phonons/collect", files=files)
    assert r.status_code == 200, r.text
    out = r.json()
    assert out["stability"]["stable"]
    labels = [t["label"] for t in out["bands"]["ticks"]]
    assert labels[0] == "Γ" and "X" in labels
    assert len(out["gamma"]["modes"]) == 3
    top = max(max(max(b) for b in s["bands"]) for s in out["bands"]["segments"])
    assert 150 < top < 350  # EMT copper: about 7 THz, ~230 cm-1
    zz = zipfile.ZipFile(io.BytesIO(base64.b64decode(out["download"]["content_b64"])))
    assert any(n.endswith("FORCE_SETS") for n in zz.namelist())


def test_phonopy_unstable_flagged(client):
    """bcc copper is dynamically unstable; the soft branches must be flagged."""
    info, z = _setup(client, bulk("Cu", "bcc", a=2.87), sc=(4, 4, 4))
    disp = [n for n in z.namelist() if n.endswith("phonopy_disp.yaml")][0]
    files = [("files", ("phonopy_disp.yaml", z.read(disp)))]
    for n in z.namelist():
        if n.endswith("/POSCAR"):
            a = read(io.StringIO(z.read(n).decode()), format="vasp")
            a.calc = EMT()
            a.get_forces()
            buf = io.StringIO()
            write(buf, a, format="extxyz")
            files.append(("files", (n.replace("/", "_") + ".xyz", buf.getvalue().encode())))
    out = client.post("/api/phonons/collect", files=files).json()
    assert not out["stability"]["stable"]
    assert out["stability"]["min_freq"] < -10


def test_missing_outputs_reported(client):
    info, z = _setup(client, bulk("Cu", "bcc", a=2.87), sc=(2, 2, 2))
    disp = [n for n in z.namelist() if n.endswith("phonopy_disp.yaml")][0]
    r = client.post("/api/phonons/collect", files=[("files", ("phonopy_disp.yaml", z.read(disp)))])
    assert r.status_code == 400


def test_band_yaml_plot(client, tmp_path):
    import phonopy

    info, z = _setup(client, bulk("Cu", "fcc", a=3.6))
    p = tmp_path / "phonopy_disp.yaml"
    p.write_bytes(z.read([n for n in z.namelist() if n.endswith("phonopy_disp.yaml")][0]))
    ph = phonopy.load(p, produce_fc=False, log_level=0)
    forces = []
    for s in ph.supercells_with_displacements:
        a = vib._to_ase(s)
        a.calc = EMT()
        forces.append(a.get_forces())
    ph.forces = forces
    ph.produce_force_constants()
    ph.run_band_structure([[[0, 0, 0], [0.5, 0, 0.5]]], labels=["G", "X"])
    ph.write_yaml_band_structure(filename=str(tmp_path / "band.yaml"))
    r = client.post("/api/phonons/plot", files={"band": ("band.yaml", (tmp_path / "band.yaml").read_bytes())})
    assert r.status_code == 200, r.text
    out = r.json()
    assert [t["label"] for t in out["bands"]["ticks"]] == ["Γ", "X"]
    assert out["stability"]["stable"]
