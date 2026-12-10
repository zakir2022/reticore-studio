# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Orbitals tab: cube and VASP grid readers, ESP mapping, density differences and Bader charges."""

from __future__ import annotations

import base64
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

from reticore_studio import bader, volume_inputs, volumes
from reticore_studio.app import create_app
from reticore_studio.volumes import BOHR, Volume

DATA = Path(__file__).parent / "data" / "volumes"


def _read(name):
    return volumes.read_volume((DATA / name).read_text(), name)


# ------------------------------------------------------------------ cube files
def test_real_orbital_cubes_are_signed_and_normalised():
    homo = _read("water_homo.cube")[0]
    assert homo.kind == "orbital" and homo.label == "HOMO"
    assert homo.shape == (20, 20, 20)
    assert homo.symbols() == ["O", "H", "H"]
    assert homo.stats()["min"] < 0 < homo.stats()["max"]
    # a normalised orbital: integral of psi^2 close to 1 even on a coarse grid
    assert homo.stats()["norm"] == pytest.approx(1.0, abs=0.1)
    assert homo.suggest_isovalue() == 0.03
    assert _read("water_lumo.cube")[0].label == "LUMO"


def test_density_integrates_to_electron_count():
    rho = _read("water_density.cube")[0]
    assert rho.kind == "density"
    # 10 electrons; a 20^3 grid (0.75 bohr steps) misses much of the O 1s cusp
    assert 7.5 < rho.stats()["integral"] < 10.5
    assert rho.suggest_isovalue() == 0.001


def test_cube_round_trip_and_angstrom_axes():
    v = _read("water_homo.cube")[0]
    back = volumes.read_cube(volumes.to_cube(v), "again_homo.cube")[0]
    assert np.allclose(back.data, v.data, rtol=1e-4, atol=1e-9)
    assert np.allclose(back.axes, v.axes) and np.allclose(back.coords, v.coords)
    # a negative point count means the axes are in angstrom
    lines = volumes.to_cube(v).splitlines()
    for k in (3, 4, 5):
        p = lines[k].split()
        lines[k] = f"{-int(p[0])} " + " ".join(f"{float(x) * BOHR:.8f}" for x in p[1:])
    p = lines[2].split()
    lines[2] = f"{p[0]} " + " ".join(f"{float(x) * BOHR:.8f}" for x in p[1:4])
    ang = volumes.read_cube("\n".join(lines))[0]
    assert np.allclose(ang.axes, v.axes, atol=1e-6) and np.allclose(ang.origin, v.origin, atol=1e-6)


def test_multi_orbital_cube_is_split():
    v = _read("water_homo.cube")[0]
    w = _read("water_lumo.cube")[0]
    text = volumes.to_cube(v).splitlines()
    text[2] = text[2].replace(f"{len(v.numbers):5d}", f"{-len(v.numbers):5d}", 1)
    head = text[: 6 + len(v.numbers)] + ["    2    5    6"]
    both = np.stack([v.data.ravel(), w.data.ravel()], axis=1).ravel()
    body = [" ".join(f"{x:.5E}" for x in both[i:i + 6]) for i in range(0, both.size, 6)]
    out = volumes.read_cube("\n".join(head + body))
    assert [o.mo for o in out] == [5, 6] and all(o.kind == "orbital" for o in out)
    assert np.allclose(out[1].data, w.data, atol=1e-9)


@pytest.mark.parametrize("name,kind,label", [
    ("pna_homo-1.cube", "orbital", "HOMO-1"), ("x_lumop1.cube", "orbital", "LUMO+1"),
    ("job.mo23a.cube", "orbital", "MO 23"), ("orca.scfp.esp.cube", "esp", ""),
    ("orca.eldens.cube", "density", ""), ("homogeneous_density.cube", "density", ""),
])
def test_kind_from_file_name(name, kind, label):
    k, lab, _ = volumes._guess_kind("", name)
    assert (k, lab) == (kind, label)


# ------------------------------------------------------------------ VASP
def _chgcar(rho_e_per_A3: np.ndarray, cell: np.ndarray, spin: np.ndarray | None = None) -> str:
    """A CHGCAR as VASP writes it: rho*V, x running fastest, augmentation lines between blocks."""
    vol = abs(np.linalg.det(cell))
    lines = ["H2O test", "1.0"] + [" ".join(f"{x:.6f}" for x in r) for r in cell]
    lines += ["O H", "1 2", "Direct", "0.5 0.5 0.5", "0.5 0.6 0.45", "0.5 0.4 0.45", ""]

    def block(a):
        n = a.shape
        out = [f"{n[0]} {n[1]} {n[2]}"]
        flat = (a * vol).transpose(2, 1, 0).ravel()
        out += [" ".join(f"{x:.11E}" for x in flat[i:i + 5]) for i in range(0, flat.size, 5)]
        return out

    lines += block(rho_e_per_A3)
    if spin is not None:
        lines += ["augmentation occupancies 1 2", " 0.1 0.2", ""] + block(spin)
    return "\n".join(lines) + "\n"


def test_chgcar_reader_units_and_order():
    cell = np.diag([8.0, 9.0, 10.0])
    n = (8, 9, 10)
    rng = np.random.default_rng(1)
    rho = rng.random(n)
    rho *= 10 / (rho.sum() * np.prod(np.diag(cell)) / np.prod(n))   # 10 electrons
    mag = 0.1 * rng.random(n)
    vols = volumes.read_vasp_grid(_chgcar(rho, cell, mag), "CHGCAR")
    v = vols[0]
    assert v.kind == "density" and v.units == "e/bohr^3"
    assert v.symbols() == ["O", "H", "H"]
    assert v.stats()["integral"] == pytest.approx(10, rel=1e-6)
    # grid order: value at (i, j, k) survives the x-fastest layout
    assert v.data[3, 4, 5] == pytest.approx(rho[3, 4, 5] * BOHR ** 3, rel=1e-8)
    assert vols[1].kind == "spin"
    assert np.allclose(v.coords[1] * BOHR, [4.0, 5.4, 4.5])
    assert volumes.read_volume(_chgcar(rho, cell), "PARCHG.0024.ALLK")[0].kind == "partial"
    assert volumes.read_volume(_chgcar(rho, cell), "LOCPOT")[0].units == "eV"


def test_chgsum_matches_sum_of_aeccars():
    cell = np.diag([6.0, 6.0, 6.0])
    a0, a2 = np.random.default_rng(2).random((2, 6, 6, 6))
    s = bader.chgsum(_chgcar(a0, cell), _chgcar(a2, cell))
    tot = volumes.read_vasp_grid(s, "CHGCAR_sum")[0]
    ref = volumes.read_vasp_grid(_chgcar(a0 + a2, cell), "CHGCAR")[0]
    assert np.allclose(tot.data, ref.data, rtol=1e-9)


# ------------------------------------------------------------------ ESP and differences
def test_esp_on_density_regrids_and_has_sensible_range():
    rho = _read("water_density.cube")[0]
    esp = _read("water_esp.cube")[0]
    assert not esp.same_grid(rho)
    info = volumes.esp_on_density(rho, esp, 0.001)
    assert info["data"].shape == rho.shape
    # water: negative (oxygen lone pairs) and positive (hydrogens) on the 0.001 surface,
    # a few tens of kcal/mol either way
    assert -0.12 < info["min"] < -0.02 and 0.02 < info["max"] < 0.15
    assert "warning" not in info


def test_box_edge_warning():
    rho = _read("water_density.cube")[0]
    small = Volume(**{**rho.__dict__, "data": rho.data[4:-4, 4:-4, 4:-4].copy(), "origin": rho.origin + 4 * np.diag(rho.axes)})
    assert small.edge_max() > 0.001
    assert "warning" in volumes.esp_on_density(small, small, 0.001)


def test_density_difference_and_profile():
    rho = _read("water_density.cube")[0]
    part = Volume(**{**rho.__dict__, "data": rho.data * 0.6})
    d = volumes.difference(rho, [part, Volume(**{**rho.__dict__, "data": rho.data * 0.3})])
    assert np.allclose(d.data, rho.data * 0.1)
    prof = volumes.planar_average(d, axis=2)
    assert prof["cumulative"][-1] == pytest.approx(d.stats()["integral"], rel=1e-6)
    with pytest.raises(ValueError, match="grids differ"):
        volumes.difference(rho, [Volume(**{**rho.__dict__, "data": rho.data[:-1]})])


# ------------------------------------------------------------------ Bader
ACF = """    #         X           Y           Z       CHARGE      MIN DIST   ATOMIC VOL
 --------------------------------------------------------------------------------
    1    0.000000    0.000000    0.221664    9.170000    1.100000   80.000000
    2    0.000000    1.430905   -0.886659    0.415000    0.500000   20.000000
    3    0.000000   -1.430905   -0.886659    0.415000    0.500000   20.000000
 --------------------------------------------------------------------------------
    VACUUM CHARGE:               0.0000
    VACUUM VOLUME:               0.0000
    NUMBER OF ELECTRONS:        10.0000
"""
POTCAR = """  PAW_PBE O 08Apr2002
 6.00000000000000000
 parameters from PSCTR are:
   VRHFIN =O: s2p4
   TITEL  = PAW_PBE O 08Apr2002
   POMASS =   16.000; ZVAL   =    6.000    mass and valenz
 End of Dataset
  PAW_PBE H 15Jun2001
 1.00000000000000000
   TITEL  = PAW_PBE H 15Jun2001
   POMASS =    1.000; ZVAL   =    1.000    mass and valenz
 End of Dataset
"""
OUTCAR = """ vasp.6.4.2 18Apr23 (build Nov 23 2023) complex
 POTCAR:    PAW_PBE Fe_pv 06Sep2000
 POTCAR:    PAW_PBE O 08Apr2002
   TITEL  = PAW_PBE Fe_pv 06Sep2000
   TITEL  = PAW_PBE O 08Apr2002
   Ionic Valenz
   ZVAL   =   14.00   6.00
"""


def test_acf_and_valences():
    acf = bader.parse_acf(ACF)
    assert len(acf["atoms"]) == 3 and acf["totals"]["number_of_electrons"] == 10
    assert bader.zval_from_file(POTCAR, "POTCAR") == {"O": 6.0, "H": 1.0}
    assert bader.zval_from_file(OUTCAR, "OUTCAR") == {"Fe": 14.0, "O": 6.0}
    t = bader.net_charges(["O", "H", "H"], acf, {"O": 8, "H": 1})
    assert [r["charge"] for r in t["rows"]] == pytest.approx([-1.17, 0.585, 0.585])
    assert t["total_charge"] == pytest.approx(0, abs=1e-6)
    assert bader.to_csv(t).splitlines()[1].startswith("1,O,8")
    with pytest.raises(ValueError, match="No valence"):
        bader.net_charges(["O", "H", "H"], acf, {"O": 6})


# ------------------------------------------------------------------ inputs
def test_input_lines_count_orbitals_right():
    sym = ["O", "H", "H"]
    g = volume_inputs.gaussian("water", sym)["files"]["water_cubes.sh"]
    assert "cubegen 0 MO=5 water.fchk water_homo.cube" in g
    assert "MO=4" in g and "MO=6" in g and "MO=7" in g
    assert "Potential=SCF water.fchk water_esp.cube -1 h water_density.cube" in g
    o = volume_inputs.orca("water", sym)["files"]["water_plots.inp"]
    assert 'MO("water_homo.cube", 4, 0);' in o and 'MO("water_lumo.cube", 5, 0);' in o
    v = volume_inputs.vasp("x", nelect=10)["files"]
    assert "IBAND = 4 5 6 7" in v["INCAR.parchg"] and "LAECHG = .TRUE." in v["INCAR.bader"]
    with pytest.raises(ValueError):
        volume_inputs.electrons(sym, 0, 2)


# ------------------------------------------------------------------ API
@pytest.fixture()
def client():
    return TestClient(create_app())


def test_api_open_esp_diff_bader(client):
    files = [("files", (n, (DATA / n).read_bytes())) for n in ("water_homo.cube", "water_lumo.cube")]
    r = client.post("/api/volumes/open", files=files)
    assert r.status_code == 200
    vols = r.json()["volumes"]
    assert [v["label"] for v in vols] == ["HOMO", "LUMO"]
    assert vols[0]["cube"].count("\n") > 100 and not vols[0]["cube"].endswith("\n")

    r = client.post("/api/volumes/esp", files={
        "density": ("water_density.cube", (DATA / "water_density.cube").read_bytes()),
        "potential": ("water_esp.cube", (DATA / "water_esp.cube").read_bytes())}, data={"isovalue": "0.001"})
    assert r.status_code == 200 and r.json()["esp"]["regridded"] is True

    d = (DATA / "water_density.cube").read_bytes()
    r = client.post("/api/volumes/diff", files=[("whole", ("AB.cube", d)), ("parts", ("A.cube", d))])
    assert r.status_code == 200 and abs(r.json()["stats"]["max"]) < 1e-12

    r = client.post("/api/bader/table", files={"acf": ("ACF.dat", ACF.encode()), "structure": ("water_density.cube", d)})
    body = r.json()
    assert r.status_code == 200 and body["zval"] == {"O": 8.0, "H": 1.0}
    assert body["rows"][0]["charge"] == pytest.approx(-1.17)
    r = client.post("/api/bader/table", files={"acf": ("ACF.dat", ACF.encode()), "structure": ("water_density.cube", d),
                                               "valence": ("POTCAR", POTCAR.encode())})
    assert r.json()["rows"][0]["charge"] == pytest.approx(6 - 9.17)

    r = client.post("/api/volumes/inputs", json={"program": "orca", "name": "w", "symbols": ["O", "H", "H"]})
    assert r.status_code == 200 and "w_plots.inp" in r.json()["files"]
    assert client.get("/api/bader/status").json()["url"].startswith("https://henkelmanlab.org")


def test_api_bad_file_is_a_clear_400(client):
    r = client.post("/api/volumes/open", files=[("files", ("notes.cube", b"hello\nworld\n"))])
    assert r.status_code == 400 and "cube" in r.json()["detail"]


def test_api_chgsum(client):
    cell = np.diag([5.0, 5.0, 5.0])
    a0, a2 = np.ones((2, 5, 5, 5))
    r = client.post("/api/bader/chgsum", files={"aeccar0": ("AECCAR0", _chgcar(a0, cell).encode()),
                                                 "aeccar2": ("AECCAR2", _chgcar(a2, cell).encode())})
    text = base64.b64decode(r.json()["content_b64"]).decode()
    assert volumes.read_vasp_grid(text, "CHGCAR_sum")[0].stats()["integral"] == pytest.approx(2 * 125, rel=1e-6)
