# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Work functions and band alignment (Surface tab)."""

from pathlib import Path

import numpy as np
import pytest
from ase.build import fcc111
from fastapi.testclient import TestClient

from reticore_studio import surface as sf
from reticore_studio.app import create_app

DATA = Path(__file__).parent / "data"


# ------------------------------------------------------------------ synthetic files


def slab_potential(nz=240, length=30.0, vac=4.0, step=0.0, layers=(10.0, 12.0, 14.0, 16.0, 18.0)):
    """A model planar potential: wells at the atoms, flat vacuum, optional dipole step.

    The step sits at z = 0 (the cell edge, in the vacuum), so the vacuum above
    the slab is at ``vac`` and the vacuum below it at ``vac - step``.
    """
    z = np.arange(nz) * length / nz
    v = np.full(nz, vac, float)
    v[z < 7.0] = vac - step  # below the slab, up to where it begins
    lo, hi = min(layers) - 2.0, max(layers) + 2.0
    inside = (z > lo) & (z < hi)
    v[inside] = -1.0
    for zl in layers:
        v -= 8.0 * np.exp(-((z - zl) ** 2) / 0.3)
    # smooth surface ramps into vacuum
    v = np.where((z >= 7.0) & (z <= lo), vac - step, v)
    return z, v, length


def write_locpot(path, v1d, length, layers, nxy=(3, 3)):
    nx, ny = nxy
    nz = len(v1d)
    lines = ["model slab", "1.0", " 3.0 0.0 0.0", " 0.0 3.0 0.0", f" 0.0 0.0 {length}", "Al", str(len(layers)), "Direct"]
    lines += [f" 0.0 0.0 {zl / length:.6f}" for zl in layers]
    lines += ["", f"{nx} {ny} {nz}"]
    data = np.broadcast_to(v1d[:, None, None], (nz, ny, nx)).ravel()  # x fastest
    for k in range(0, len(data), 5):
        lines.append(" ".join(f"{x:.6E}" for x in data[k : k + 5]))
    Path(path).write_text("\n".join(lines) + "\n")


def write_cube(path, v1d, length, layers, unit=sf.RY_EV):
    nz = len(v1d)
    b = sf.BOHR_A
    lines = ["cube", "model", f"{len(layers)} 0.0 0.0 0.0",
             f"2 {3.0 / b / 2:.8f} 0 0", f"2 0 {3.0 / b / 2:.8f} 0", f"{nz} 0 0 {length / b / nz:.8f}"]
    lines += [f"13 0.0 0.0 0.0 {zl / b:.6f}" for zl in layers]
    vals = []
    for _ in range(4):  # (x, y) points, z runs fastest
        vals += list(v1d / unit)
    for k in range(0, len(vals), 6):
        lines.append(" ".join(f"{x:.6E}" for x in vals[k : k + 6]))
    Path(path).write_text("\n".join(lines) + "\n")


# ------------------------------------------------------------------ readers and analysis


def test_real_al100_symmetric():
    """Al(100), 4 layers, LDA: the vacuum level and Φ ≈ 4.42 eV."""
    g = sf.read_locpot((DATA / "al100.LOCPOT").read_bytes())
    p = sf.planar_profile(g)
    assert p.axis == 2
    r = sf.analyse_profile(p, efermi=-0.8205)
    assert len(r["plateaus"]) == 1
    assert r["plateaus"][0]["side"] == "both faces"
    assert r["work_function"] == pytest.approx(4.4235, abs=2e-3)
    assert r["window"] == pytest.approx(2.02, abs=0.01)  # Al(100) layer spacing
    assert "dipole_step" not in r


def test_real_al100_na_dipole():
    """Na on one face, dipole layer on: two vacuum levels, Na face lower."""
    g = sf.read_locpot((DATA / "al100_na.LOCPOT").read_bytes())
    r = sf.analyse_profile(sf.planar_profile(g), efermi=-0.2882)
    sides = {p["side"]: p for p in r["plateaus"]}
    top = sides["top face"]
    bottom = sides["bottom face"]
    assert top["work_function"] == pytest.approx(3.513, abs=5e-3)
    assert bottom["work_function"] == pytest.approx(4.475, abs=5e-3)
    assert r["dipole_step"] == pytest.approx(-0.962, abs=5e-3)
    assert r["dipole_moment"]["debye"] < 0
    assert r["work_function"] is None  # two different faces: no single value


def test_synthetic_step_and_units(tmp_path):
    layers = (10.0, 12.0, 14.0, 16.0, 18.0)
    z, v, length = slab_potential(step=0.8, layers=layers)
    write_locpot(tmp_path / "LOCPOT", v, length, layers)
    write_cube(tmp_path / "pot.cube", v, length, layers)
    r1 = sf.analyse_profile(sf.planar_profile(sf.read_potential("LOCPOT", (tmp_path / "LOCPOT").read_bytes())), 0.0)
    r2 = sf.analyse_profile(sf.planar_profile(sf.read_potential("pot.cube", (tmp_path / "pot.cube").read_bytes())), 0.0)
    for r in (r1, r2):
        sides = {p["side"][:3]: p["level"] for p in r["plateaus"]}
        assert sides["top"] == pytest.approx(4.0, abs=1e-3)
        assert sides["bot"] == pytest.approx(3.2, abs=1e-3)
        assert r["dipole_step"] == pytest.approx(0.8, abs=1e-3)
    assert r2["notes"][0].startswith("Cube values read as Ry")


def test_avg_dat():
    z, v, length = slab_potential()
    n = len(z)
    rows = [f"{zi / sf.BOHR_A:.6f} {vi / sf.RY_EV:.8f} {vi / sf.RY_EV:.8f}" for zi, vi in zip(z, v)]
    rows.append(f"{length / sf.BOHR_A:.6f} {v[0] / sf.RY_EV:.8f} {v[0] / sf.RY_EV:.8f}")
    p = sf.read_potential("avg.dat", "\n".join(rows).encode())
    assert len(p.v) == n
    assert p.length == pytest.approx(length, rel=1e-4)
    r = sf.analyse_profile(p, efermi=-1.0)
    assert r["work_function"] == pytest.approx(5.0, abs=1e-3)


def test_macro_average_removes_period():
    n, length, period = 300, 30.0, 2.0
    z = np.arange(n) * length / n
    v = np.sin(2 * np.pi * z / period) + 3.0
    m = sf.macro_average(v, length / n, period)
    assert np.allclose(m, 3.0, atol=1e-6)


def test_no_vacuum_is_an_error():
    z = np.linspace(0, 10, 200, endpoint=False)
    with pytest.raises(ValueError, match="No flat vacuum"):
        sf.analyse(z, np.sin(z * 3), 10.0)


@pytest.mark.parametrize("text, ef, program", [
    (" E-fermi :  -1.2345     XC(G=0): -9.1\n E-fermi :  -1.5000  XC\n   LDIPOL =      T\n   IDIPOL =      3", -1.5, "VASP"),
    ('<i name="efermi">     -2.71828 </i>', -2.71828, "VASP"),
    ("     the Fermi energy is    -3.1416 ev\n", -3.1416, "Quantum ESPRESSO"),
    ("     highest occupied, lowest unoccupied level (ev):    -5.1000   -3.9000\n", -5.1, "Quantum ESPRESSO"),
])
def test_read_fermi(text, ef, program):
    r = sf.read_fermi(text)
    assert r["efermi"] == pytest.approx(ef)
    assert r["program"] == program


def test_vasp_dipole_flag():
    r = sf.read_fermi(" E-fermi :  -1.5\n   LDIPOL =      T\n   IDIPOL =      3")
    assert r["dipole"] is True and r["dipole_axis"] == 3


# ------------------------------------------------------------------ input lines


def test_flags_vasp_and_qe():
    slab = fcc111("Pt", size=(2, 2, 4), vacuum=9.0)
    v = sf.input_flags(slab, "vasp")
    inc = v["files"]["INCAR (add these lines)"]
    assert "LVHAR  = .TRUE." in inc and "LDIPOL = .TRUE." in inc and "IDIPOL = 3" in inc
    assert v["centre"] == pytest.approx(0.5, abs=0.01)
    assert f"DIPOL  = 0.5 0.5 {v['centre']:.4f}" in inc
    q = sf.input_flags(slab, "qe")
    pw = q["files"]["pw.x input (add to the namelists)"]
    assert "tefield  = .true." in pw and "dipfield = .true." in pw and "edir    = 3" in pw
    emax = float(pw.split("emaxpos =")[1].split()[0])
    assert 0 < emax < 1
    # the sawtooth region is in the vacuum, not in the slab
    f = slab.get_scaled_positions()[:, 2]
    assert not ((f > emax) & (f < emax + 0.05)).any()
    assert "plot_num = 11" in q["files"]["pp.x input"]
    assert "output_format = 6" in q["files"]["pp.x input"]


def test_flags_warn_thin_vacuum():
    slab = fcc111("Pt", size=(1, 1, 4), vacuum=4.0)
    assert any("vacuum" in n for n in sf.input_flags(slab, "vasp")["notes"])


# ------------------------------------------------------------------ band alignment


def test_alignment_types_and_schottky():
    r = sf.band_alignment([
        {"name": "A", "vbm": -6.0, "cbm": -3.0},
        {"name": "B", "vbm": -5.5, "cbm": -3.5},   # inside A: type I
        {"name": "C", "vbm": -5.0, "cbm": -2.5},   # staggered with A: type II
        {"name": "D", "vbm": -2.8, "cbm": -1.0},   # above A's CBM: type III
        {"name": "M", "kind": "metal", "wf": 4.0},
    ], pH=7)
    pairs = {(p["a"], p["b"]): p for p in r["pairs"]}
    assert pairs[("A", "B")]["type"] == "I"
    assert pairs[("A", "C")]["type"] == "II"
    assert pairs[("A", "D")]["type"] == "III"
    s = pairs[("M", "A")]
    assert s["phi_n"] == pytest.approx(1.0) and s["phi_p"] == pytest.approx(2.0)
    assert s["detail"] == "n-type Schottky contact"
    assert r["redox"]["H+/H2"] == pytest.approx(-4.44 + 0.0591 * 7)
    assert r["redox"]["O2/H2O"] == pytest.approx(-4.44 + 0.0591 * 7 - 1.23)
    assert r["materials"][0]["splits_water"] is True


def test_alignment_rejects_bad_edges():
    with pytest.raises(ValueError, match="CBM is below"):
        sf.band_alignment([{"name": "X", "vbm": -3.0, "cbm": -4.0}])
    with pytest.raises(ValueError, match="negative"):
        sf.band_alignment([{"name": "X", "vbm": 3.0, "cbm": 4.0}])


# ------------------------------------------------------------------ API


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def test_api_potential_fermi_and_reanalyse(client):
    data = (DATA / "al100_na.LOCPOT").read_bytes()
    r = client.post("/api/surface/potential", files={"file": ("LOCPOT", data)}, data={"efermi": "-0.2882"})
    assert r.status_code == 200, r.text
    res = r.json()
    assert len(res["plateaus"]) == 2 and res["structure"]["natoms"] == 5
    f = client.post("/api/surface/fermi", files={"file": ("OUTCAR", b" E-fermi :  -0.2882  XC(G=0)\n")})
    assert f.json()["efermi"] == pytest.approx(-0.2882)
    again = client.post("/api/surface/analyse", json={
        "z": res["z"], "planar": res["planar"], "length": res["length"], "efermi": 0.0,
        "window": 4.04, "atoms_z": res["atoms_z"], "area": res["area"]})
    assert again.status_code == 200, again.text
    assert again.json()["window"] == pytest.approx(4.04)
    assert client.post("/api/surface/fermi", files={"file": ("x.txt", b"nothing")}).status_code == 400
    bad = client.post("/api/surface/potential", files={"file": ("LOCPOT", b"junk\n" * 3)})
    assert bad.status_code == 400


def test_api_flags_and_alignment(client):
    r = client.post("/api/surface/flags", json={"program": "qe"})
    assert r.status_code == 200 and "pp.x input" in r.json()["files"]
    a = client.post("/api/surface/alignment", json={"materials": [
        {"name": "A", "vbm": -6, "cbm": -3}, {"name": "Ti3C2O2", "kind": "metal", "wf": 5.8}]})
    assert a.status_code == 200, a.text
    assert a.json()["pairs"][0]["kind"] == "schottky"
    assert client.post("/api/surface/alignment", json={"materials": [{"name": "A"}]}).status_code == 400


def test_page_loads_surface_tab(client):
    html = client.get("/").text
    assert "/static/surface.js" in html
    assert client.get("/static/surface.js").status_code == 200
