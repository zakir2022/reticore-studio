# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""QTAIM and NCI: wavefunction readers, density evaluator, critical points,
bond paths, BCP descriptors and the HTTP routes.

Test files (tests/data/qtaim) are B3LYP/def2-SVP water dimer (S22 geometry)
and benzene wavefunctions computed with PySCF 2.15, written as Molden and
.wfn by PySCF and as .fchk/.wfx by IOData. The reference density values come
from PySCF's own evaluator.
"""

import json
import stat
import sys
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

from reticore_studio import qtaim, qtaim_api, wavefunction
from reticore_studio.app import create_app

DATA = Path(__file__).parent / "data" / "qtaim"
FORMATS = ["wd_svp.molden", "wd_svp.wfn", "wd_svp.wfx", "wd_svp.fchk"]


@pytest.fixture(scope="module")
def ref():
    return json.loads((DATA / "wd_svp_pyscf_reference.json").read_text())


@pytest.fixture(scope="module")
def wd():
    return wavefunction.load(DATA / "wd_svp.molden")


@pytest.fixture(scope="module")
def wd_result(wd):
    return qtaim.analyse(wd)


# --------------------------------------------------------------- evaluator


@pytest.mark.parametrize("name", FORMATS)
def test_density_matches_pyscf(name, ref):
    wf = wavefunction.load(DATA / name)
    assert wf.natom == 6 and list(wf.atnums) == [8, 1, 1, 8, 1, 1]
    assert wf.nelec == pytest.approx(20.0, abs=1e-6)
    pts = np.array(ref["points"])
    rho, grad, hess, G = wf.density_derivs(pts, kinetic=True)
    # Molden keeps all digits; wfn/wfx/fchk print 8-10 significant figures
    tol = 1e-10 if name.endswith("molden") else 2e-7
    scale = np.max(np.abs(ref["rho"]))
    assert np.max(np.abs(rho - ref["rho"])) < tol * scale
    assert np.max(np.abs(grad - np.array(ref["grad"]))) < tol * np.max(np.abs(ref["grad"]))
    assert np.max(np.abs(np.trace(hess, axis1=1, axis2=2) - ref["laplacian"])) < tol * np.max(np.abs(ref["laplacian"]))
    assert np.max(np.abs(G - ref["tau"])) < tol * np.max(np.abs(ref["tau"]))
    assert np.allclose(wf.density(pts), rho)


def test_hessian_is_derivative_of_gradient(wd, ref):
    x = np.array(ref["points"][:6])
    e = 1e-4
    fd = np.stack([(wd.density_grad(x + e * np.eye(3)[k])[1] - wd.density_grad(x - e * np.eye(3)[k])[1]) / (2 * e)
                   for k in range(3)], 1)
    assert np.max(np.abs(fd - wd.density_derivs(x)[2])) < 1e-6


def test_orbitals_and_frontier(wd):
    homo, lumo = wd.homo(), wd.lumo()
    assert wd.mo_occ[homo] == 2 and wd.mo_occ[lumo] == 0
    assert wd.mo_energy[homo] < wd.mo_energy[lumo]
    # orbitals are normalised (analytic overlap)
    norms = wavefunction.overlap_quadratic(wd.prim_xyz, wd.prim_exp, wd.prim_l, wd.mo_coef[[0, homo, lumo]])
    assert np.allclose(norms, 1.0, atol=1e-8)
    v = wd.mo_values(wd.coords[:2], [homo, lumo])
    assert v.shape == (2, 2)


def test_solid_harmonics_are_orthogonal():
    # the pure functions built from Cartesians must be mutually orthogonal
    for l in range(2, 6):
        polys = [wavefunction.solid_harmonic(l, m) for m in wavefunction.pure_order(l)]
        S = np.array([[sum(u * w * wavefunction._gauss_moment(a + a2, 1.0) * wavefunction._gauss_moment(b + b2, 1.0)
                           * wavefunction._gauss_moment(c + c2, 1.0)
                           for (a, b, c), u in p.items() for (a2, b2, c2), w in q.items()) for q in polys] for p in polys])
        off = S - np.diag(np.diag(S))
        assert np.max(np.abs(off)) < 1e-10 * np.max(np.diag(S))


def test_sniffs_format_without_extension():
    data = (DATA / "wd_svp.wfx").read_bytes()
    assert wavefunction.load_bytes(data, "noext").fmt == "wfx"
    with pytest.raises(ValueError):
        wavefunction.load_bytes(b"hello", "x.txt")


# --------------------------------------------------------------- topology


def test_water_dimer_topology(wd_result):
    r = wd_result
    assert r["counts"] == {"NCP": 6, "NNA": 0, "BCP": 5, "RCP": 0, "CCP": 0}
    assert r["ok"] and r["poincare_hopf"] == 1
    bcps = [c for c in r["cps"] if c["kind"] == "BCP"]
    labels = sorted(c["label"] for c in bcps)
    assert labels == ["H3–O4", "O1–H2", "O1–H3", "O4–H5", "O4–H6"]
    for c in bcps:
        assert c["grad_norm"] < 1e-7
        # the path runs from one nucleus through the BCP to the other
        # the path runs nucleus (attractor) to attractor, nearly straight here
        assert 0.9 * c["distance"] < c["path_length"] < 1.05 * c["distance"]


def test_water_dimer_hydrogen_bond(wd_result):
    hb = [c for c in wd_result["cps"] if c.get("hbond")]
    assert len(hb) == 1
    c = hb[0]
    assert c["label"] == "H3–O4"
    # B3LYP/def2-SVP. Koch & Popelier H-bond ranges: rho 0.002-0.034, lap 0.024-0.139 au
    assert c["rho"] == pytest.approx(0.0260, abs=5e-4)
    assert c["laplacian"] == pytest.approx(0.0834, abs=1e-3)
    assert c["laplacian"] > 0 and abs(c["H"]) < 0.003
    assert 0.85 < c["V_over_G"] < 1.15
    assert c["V"] == pytest.approx(0.25 * c["laplacian"] - 2 * c["G"])
    assert c["H"] == pytest.approx(c["G"] + c["V"])
    # Espinosa E = V/2, Emamian BE = -223.08 rho + 0.7423 (kcal/mol)
    assert c["E_espinosa"] == pytest.approx(0.5 * c["V"] * qtaim.HARTREE_KCAL)
    assert -7.0 < c["E_espinosa"] < -4.5
    assert c["BE_emamian"] == pytest.approx(-223.08 * c["rho"] + 0.7423)
    oh = [x for x in wd_result["cps"] if x["kind"] == "BCP" and not x.get("hbond")]
    assert all(x["interaction"].startswith("shared") and x["laplacian"] < 0 for x in oh)


def test_benzene_ring_and_bonds():
    wf = wavefunction.load(DATA / "benzene_svp.wfn")
    r = qtaim.analyse(wf)
    assert r["counts"]["NCP"] == 12 and r["counts"]["BCP"] == 12 and r["counts"]["RCP"] == 1
    assert r["ok"]
    cc = [c for c in r["cps"] if c["kind"] == "BCP" and c["label"].count("C") == 2]
    assert len(cc) == 6
    for c in cc:
        # aromatic C-C: rho ~0.31 au and a pi ellipticity ~0.2 (Bader)
        assert c["rho"] == pytest.approx(0.308, abs=0.005)
        assert 0.18 < c["ellipticity"] < 0.25
    rcp = [c for c in r["cps"] if c["kind"] == "RCP"][0]
    assert np.linalg.norm(rcp["pos"] - wf.coords.mean(axis=0)) < 0.01
    assert rcp["rho"] == pytest.approx(0.020, abs=0.002)


def test_table_and_csv(wd_result):
    rows = qtaim.table_rows(wd_result)
    assert len(rows) == 11
    csv = qtaim.to_csv(rows)
    head = csv.splitlines()[0]
    assert "rho (au)" in head and "E_HB Espinosa (kcal/mol)" in head
    hb = [r for r in rows if r["hbond"]][0]
    assert hb["distance"] == pytest.approx(1.95, abs=0.05)   # Angstrom


# --------------------------------------------------------------- NCI


def test_nci_water_dimer(wd):
    g = qtaim.nci_grid(wd, spacing=0.25)
    reg = qtaim.nci_regions(g)
    # the hydrogen bond is a small, strongly attractive low-RDG disc
    assert reg["points"] > 0
    assert reg["attractive"] > 0 and reg["repulsive"] == 0
    assert -0.03 < reg["min_sl2r"] < -0.02
    x, s, n = qtaim.nci_scatter(g)
    assert len(x) == len(s) and n >= len(x) and np.all(s < 2)
    cube = qtaim.cube_text(wd, g, g["rdg"], "rdg")
    lines = cube.splitlines()
    assert lines[2].split()[0] == "6"
    assert len(lines) == 6 + 6 + g["shape"][0] * g["shape"][1] * ((g["shape"][2] + 5) // 6)


def test_nci_benzene_ring_is_steric():
    wf = wavefunction.load(DATA / "benzene_svp.wfn")
    reg = qtaim.nci_regions(qtaim.nci_grid(wf, spacing=0.25))
    assert reg["repulsive"] > 0 and reg["attractive"] == 0


# --------------------------------------------------------------- Multiwfn

CPPROP = """ ----------------   CP     1,     Type (3,-3)     ----------------
 Corresponding nucleus:     1(O )
 Position (Bohr):     -2.930978425170     -0.215878614760      0.000000000000
 Density of all electrons:  0.2989163148E+03
 Laplacian of electron density: -0.5104232845E+05
 Lagrangian kinetic energy G(r):  0.4167049017E+03
 Potential energy density V(r): -0.1359468785E+05
 Energy density E(r) or H(r): -0.1317798295E+05
 ----------------   CP     7,     Type (3,-1)     ----------------
 Position (Bohr):      {x}      {y}      {z}
 Density of all electrons:  {rho}
 Laplacian of electron density:  {lap}
 Lagrangian kinetic energy G(r):  {G}
 Potential energy density V(r): {V}
 Energy density E(r) or H(r):  {H}
 Ellipticity of electron density:  {eps}
"""


def _cpprop_for(c):
    x, y, z = c["pos"]
    return CPPROP.format(x=x, y=y, z=z, rho=f"{c['rho']:.10E}", lap=f"{c['laplacian']:.10E}", G=f"{c['G']:.10E}",
                         V=f"{c['V']:.10E}", H=f"{c['H']:.10E}", eps=f"{c['ellipticity']:.10E}")


def test_parse_cpprop_and_compare(wd_result):
    hb = [c for c in wd_result["cps"] if c.get("hbond")][0]
    theirs = qtaim_api.parse_cpprop(_cpprop_for(hb))
    assert [t["kind"] for t in theirs] == ["NCP", "BCP"]
    assert theirs[1]["rho"] == pytest.approx(hb["rho"])
    cmp = qtaim_api.compare_with_multiwfn(wd_result["cps"], theirs)
    row = [r for r in cmp["rows"] if r["index"] == hb["index"]][0]
    assert row["matched"] and row["rho_multiwfn"] == pytest.approx(hb["rho"])
    assert abs(row["laplacian"] - row["laplacian_multiwfn"]) < 1e-9
    assert cmp["multiwfn_counts"]["BCP"] == 1


@pytest.mark.skipif(sys.platform.startswith("win"), reason="uses a POSIX shell script as a stand-in")
def test_run_multiwfn_with_stand_in(tmp_path, wd_result):
    """The driver feeds the keystrokes and reads CPprop.txt from the job folder."""
    hb = [c for c in wd_result["cps"] if c.get("hbond")][0]
    exe = tmp_path / "Multiwfn"
    (tmp_path / "out.txt").write_text(_cpprop_for(hb))
    exe.write_text(f"#!/bin/sh\ncat > keys.txt\ncp {tmp_path / 'out.txt'} CPprop.txt\n")
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    assert qtaim_api.find_multiwfn(str(exe)) == str(exe)
    text = qtaim_api.run_multiwfn(str(exe), "wd.molden", (DATA / "wd_svp.molden").read_bytes())
    assert qtaim_api.parse_cpprop(text)[1]["rho"] == pytest.approx(hb["rho"])


# --------------------------------------------------------------- HTTP


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def test_api_flow(client):
    with open(DATA / "wd_svp.wfx", "rb") as f:
        r = client.post("/api/qtaim/load", files={"file": ("wd_svp.wfx", f.read())})
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["summary"]["electrons"] == pytest.approx(20)
    assert d["model"]["natoms"] == 6 and d["model"]["formula"]
    key = d["id"]
    r = client.post("/api/qtaim/analyse", json={"id": key})
    assert r.status_code == 200, r.text
    a = r.json()
    assert a["ok"] and a["counts"]["BCP"] == 5
    bcp = [c for c in a["cps"] if c["kind"] == "BCP"]
    assert all(len(c["path"]) >= 3 for c in bcp)
    assert a["csv"].startswith("CP,Kind,Type")
    r = client.post("/api/qtaim/nci", json={"id": key, "spacing": 0.3})
    assert r.status_code == 200, r.text
    n = r.json()
    assert n["rdg_cube"].count("\n") > 100 and n["scatter"]["n_low"] > 0
    r = client.post("/api/qtaim/nci/zip", json={"id": key, "spacing": 0.3})
    assert r.status_code == 200 and r.json()["filename"].endswith("_nci.zip")
    r = client.post(f"/api/qtaim/multiwfn/compare?id={key}", files={"file": ("CPprop.txt", b"nothing here")})
    assert r.status_code == 400


def test_api_bad_file_and_unknown_id(client):
    r = client.post("/api/qtaim/load", files={"file": ("x.wfx", b"<Title>\nno\n</Title>")})
    assert r.status_code == 400
    assert client.post("/api/qtaim/analyse", json={"id": "nope"}).status_code == 404


WATER = {"name": "water", "symbols": ["O", "H", "H"],
         "positions": [[0, 0, 0.117], [0, 0.757, -0.469], [0, -0.757, -0.469]]}


def test_job_inputs(client):
    g = client.post("/api/qtaim/job", json={"structure": WATER, "program": "gaussian"}).json()
    assert "Output=WFX" in g["text"] and g["text"].rstrip().endswith("water.wfx")
    assert g["filename"] == "water.gjf"
    g2 = client.post("/api/qtaim/job", json={"structure": WATER, "program": "gaussian", "correlated": True}).json()
    assert "MP2/" in g2["text"] and "Density=Current" in g2["text"]
    o = client.post("/api/qtaim/job", json={"structure": WATER, "program": "orca", "optimise": True}).json()
    assert o["text"].startswith("! B3LYP D3BJ def2-TZVP") and " Opt" in o["text"]
    assert any("orca_2aim water" in n for n in o["notes"])
    assert client.post("/api/qtaim/job", json={"structure": WATER, "program": "vasp"}).status_code == 400


def test_multiwfn_info(client, monkeypatch):
    monkeypatch.setenv("PATH", "")
    monkeypatch.delenv("Multiwfnpath", raising=False)
    monkeypatch.delenv("MULTIWFN_EXE", raising=False)
    d = client.get("/api/qtaim/multiwfn").json()
    assert d["found"] is None and "sobereva" in d["url"]
    assert d["script"].startswith("2\n")
