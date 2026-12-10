# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Slabs, surface energies, convergence fits and Wulff shapes (Surface energy tab)."""

import base64
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pytest
from ase.build import bulk
from ase.neighborlist import neighbor_list
from ase.spacegroup import crystal
from fastapi.testclient import TestClient

from reticore_studio import slabs as S
from reticore_studio import surface_energy as SE
from reticore_studio.app import create_app

DATA = Path(__file__).parent / "data" / "surface_energy"
CU = bulk("Cu", "fcc", 3.615)
MGO = bulk("MgO", "rocksalt", 4.212)
ZNO = bulk("ZnO", "wurtzite", a=3.25, c=5.207, u=0.382)
RUTILE = crystal(["Ti", "O"], [(0, 0, 0), (0.3049, 0.3049, 0)], spacegroup=136,
                 cellpar=[4.594, 4.594, 2.959, 90, 90, 90])


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def _st(atoms, name="bulk"):
    return {"name": name, "symbols": atoms.get_chemical_symbols(), "positions": atoms.positions.tolist(),
            "cell": atoms.cell.tolist(), "pbc": [True, True, True]}


# --------------------------------------------------------------------------- cutting


@pytest.mark.parametrize("hkl, area_factor, nplanes", [((1, 1, 1), np.sqrt(3) / 4, 1), ((1, 0, 0), 0.5, 1),
                                                       ((1, 1, 0), np.sqrt(2) / 2, 1)])
def test_fcc_surface_cells(hkl, area_factor, nplanes):
    u = S.oriented_unit(CU, hkl)
    a = 3.615
    assert u.area == pytest.approx(area_factor * a * a, rel=1e-6)
    assert len(u.atoms) == 1 and len(u.planes) == nplanes
    # the oriented unit is still bulk Cu: 12 neighbours at a/sqrt(2)
    i, d = neighbor_list("id", u.atoms, 2.7)
    assert np.all(np.bincount(i) == 12)
    assert np.allclose(d, a / np.sqrt(2), atol=1e-6)


def test_interplanar_spacing():
    a = 3.615
    for hkl, d in (((1, 1, 1), a / np.sqrt(3)), ((1, 0, 0), a / 2), ((1, 1, 0), a / (2 * np.sqrt(2)))):
        assert S.oriented_unit(CU, hkl).spacing == pytest.approx(d, rel=1e-6)


def test_slab_layers_vacuum_and_fixed():
    s = S.make_slab(CU, {"hkl": (1, 1, 1), "layers": 6, "vacuum": 14, "fix_bottom": 2})
    assert len(s.atoms) == 6 and s.stoichiometric and s.n_bulk == 6
    assert s.atoms.cell[2][2] == pytest.approx(s.thickness + 14)
    assert s.thickness == pytest.approx(5 * 3.615 / np.sqrt(3), rel=1e-6)
    assert s.fixed == [i for i, p in enumerate(s.plane_of_atom) if p < 2] and len(s.fixed) == 2
    assert s.atoms.constraints and sorted(s.atoms.constraints[0].get_indices()) == s.fixed
    assert s.faces_equivalent is True


def test_in_plane_repeat():
    s = S.make_slab(CU, {"hkl": (1, 0, 0), "layers": 3, "vacuum": 10, "repeat": (2, 3), "fix_bottom": 1})
    assert len(s.atoms) == 18 and len(s.fixed) == 6


def test_tasker_types():
    assert S.make_slab(MGO, {"hkl": (1, 0, 0), "layers": 3}).polarity["tasker"] == 1
    assert S.make_slab(MGO, {"hkl": (1, 1, 1), "layers": 3}).polarity["kind"] == "polar"
    assert S.make_slab(ZNO, {"hkl": (0, 0, 1), "layers": 3}).polarity["kind"] == "polar"
    assert S.make_slab(ZNO, {"hkl": (1, 0, 0), "layers": 3}).polarity["tasker"] == 1


def test_rutile_110_terminations():
    u = S.oriented_unit(RUTILE, (1, 1, 0))
    assert sorted(p.label for p in u.planes) == ["O", "O", "O2Ti2"]
    kinds = {}
    for t in range(3):
        s = S.make_slab(RUTILE, {"hkl": (1, 1, 0), "layers": 3, "termination": t}, unit=u)
        kinds[t] = (s.polarity["tasker"], s.faces_equivalent)
    # exactly one termination is the O-Ti2O2-O stack: non-polar (type 2) with equal faces
    assert sorted(kinds.values(), key=str).count((2, True)) == 1
    assert sum(1 for v in kinds.values() if v[0] == 3) == 2


def test_symmetric_option_can_break_stoichiometry():
    s = S.make_slab(ZNO, {"hkl": (0, 0, 1), "layers": 3, "symmetric": True})
    assert not s.stoichiometric and s.excess["Zn"] == pytest.approx(1)
    c = S.make_slab(CU, {"hkl": (1, 1, 1), "layers": 3, "symmetric": True})
    assert c.stoichiometric and c.n_bulk == 4


def test_bad_input():
    with pytest.raises(ValueError):
        S.reduce_hkl((0, 0, 0))
    with pytest.raises(ValueError):
        S.oriented_unit(_molecule(), (1, 1, 1))


def _molecule():
    from ase.build import molecule

    return molecule("H2O")


# --------------------------------------------------------------------------- gamma


def _job(label, n, energy, area=10.0, **kw):
    j = {"label": label, "kind": "slab", "natoms": n, "area": area, "stoichiometric": True, "n_bulk": n,
         "faces_equivalent": True, "polarity": {"kind": "nonpolar"}, "fix_bottom": 0, "energy": energy,
         "unit_natoms": 1, "spec": {"hkl": [1, 1, 1], "termination": 0, "symmetric": False, "fix_bottom": 0,
                                    "repeat": [1, 1], "layers": n, "vacuum": 15.0}}
    j.update(kw)
    return j


def test_gamma_formula_and_fit():
    eb, g, A = -3.7, 0.08, 10.0
    jobs = [_job(f"L{n}", n, n * eb + 2 * A * g) for n in (3, 4, 5, 7)]
    jobs.append({"label": "bulk", "kind": "bulk", "natoms": 1, "energy": eb, "hkl": [1, 1, 1]})
    res = SE.analyse(jobs)
    for r in res["rows"]:
        assert r["gamma"] == pytest.approx(g)
        assert r["gamma_J"] == pytest.approx(g * SE.EV_A2_TO_J_M2)
    fit = next(s for s in res["series"] if s["vary"] == "layers")["fit"]
    assert fit["gamma"] == pytest.approx(g) and fit["eps_bulk"] == pytest.approx(eb)
    assert fit["bulk_mismatch"] == pytest.approx(0, abs=1e-9)


def test_fit_removes_bulk_drift():
    eps, g, A, delta = -3.7, 0.08, 10.0, 0.01  # separate bulk run is 10 meV off
    jobs = [_job(f"L{n}", n, n * eps + 2 * A * g) for n in (3, 5, 7, 9)]
    jobs.append({"label": "bulk", "kind": "bulk", "natoms": 1, "energy": eps + delta, "hkl": [1, 1, 1]})
    res = SE.analyse(jobs)
    direct = [r["gamma"] for r in res["rows"]]
    assert direct[0] > direct[-1]  # drifts with n
    s = next(s for s in res["series"] if s["vary"] == "layers")
    assert s["fit"]["gamma"] == pytest.approx(g)
    assert s["fit"]["drift_per_layer_J"] == pytest.approx(-delta / (2 * A) * SE.EV_A2_TO_J_M2)
    assert res["facets"][0]["source"] == "linear fit"


def test_relaxed_face_from_static_twin():
    eb, A = -3.7, 10.0
    g_un, g_rel = 0.09, 0.08
    E_static = 5 * eb + 2 * A * g_un
    E_relax = 5 * eb + A * (g_un + g_rel)
    r = SE.gamma_entry(_job("x", 5, E_relax, fix_bottom=2, energy_static=E_static), eb)
    assert r["gamma"] == pytest.approx(g_rel) and r["gamma_unrelaxed"] == pytest.approx(g_un)
    r2 = SE.gamma_entry(_job("x", 5, E_relax, fix_bottom=2), eb)
    assert r2["gamma"] == pytest.approx((g_un + g_rel) / 2) and "between" in r2["flags"][0]


def test_polar_and_nonstoichiometric_get_reasons():
    r = SE.gamma_entry(_job("p", 5, -10.0, polarity={"kind": "polar"}), -2.0)
    assert r["gamma"] is None and "polar" in r["reason"]
    j = _job("ns", 7, -30.0, stoichiometric=False, composition={"Zn": 4, "O": 3})
    r = SE.gamma_entry(j, -9.0, {}, {"O": 1, "Zn": 1})
    assert r["gamma"] is None and "chemical potential" in r["reason"]


def test_gamma_vs_mu_line():
    # ZnO-like: E_fu = -9, E(Zn) = -1.2, E(O) = -4.9; slab Zn4O3 has one excess Zn
    e_fu, ezn, eo, A = -9.0, -1.2, -4.9, 10.0
    g_rich = 0.05
    E = 3 * e_fu + ezn + 2 * A * g_rich
    j = _job("ns", 7, E, area=A, stoichiometric=False, composition={"Zn": 4, "O": 3})
    r = SE.gamma_entry(j, e_fu, {"Zn": ezn, "O": eo}, {"O": 1, "Zn": 1})
    line = r["mu_line"]
    assert line["element"] == "Zn" and line["excess"] == pytest.approx(1)
    assert line["gamma_rich"] == pytest.approx(g_rich)
    assert line["slope"] == pytest.approx(-1 / (2 * A))
    assert line["range"][0] == pytest.approx(e_fu - ezn - eo)  # ΔH_f / y with y = 1


# --------------------------------------------------------------------------- Wulff


def test_wulff_cube_and_hidden_facet():
    conv, _, _ = S.standard_cells(CU)
    w = SE.wulff(conv, [((1, 0, 0), 1.0), ((1, 1, 1), 2.0)])
    fam = {tuple(f["hkl"]): f for f in w["families"]}
    assert fam[(1, 0, 0)]["area_fraction"] == pytest.approx(1.0) and fam[(1, 0, 0)]["multiplicity"] == 6
    assert not fam[(1, 1, 1)]["shows"]
    assert w["volume"] == pytest.approx(1.0)  # distances scale to the largest γ: half-width 1/2


def test_wulff_truncated_octahedron():
    conv, _, _ = S.standard_cells(CU)
    w = SE.wulff(conv, [((1, 1, 1), 1.0), ((1, 0, 0), 1.1)])
    fam = {tuple(f["hkl"]): f for f in w["families"]}
    assert fam[(1, 1, 1)]["multiplicity"] == 8 and fam[(1, 0, 0)]["multiplicity"] == 6
    assert fam[(1, 1, 1)]["area_fraction"] > fam[(1, 0, 0)]["area_fraction"] > 0


def test_wulff_open_shape_is_refused():
    conv, _, _ = S.standard_cells(ZNO)
    with pytest.raises(ValueError):
        SE.wulff(conv, [((0, 0, 1), 1.0)])


# --------------------------------------------------------------------------- API


def test_api_unit_and_slab(client):
    r = client.post("/api/surfen/unit", json={"structure": _st(RUTILE), "hkl": [1, 1, 0]})
    assert r.status_code == 200, r.text
    u = r.json()
    assert u["space_group"].startswith("P4_2/mnm") and len(u["terminations"]) == 3
    r = client.post("/api/surfen/slab", json={"structure": _st(CU), "spec": {"hkl": [1, 1, 1], "layers": 4, "fix_bottom": 1}})
    m = r.json()
    assert m["natoms"] == 4 and m["slab"]["fixed"] == [0] and m["slab"]["plane_labels"] == ["Cu"] * 4


def test_api_needs_bulk(client):
    from ase.build import molecule

    r = client.post("/api/surfen/unit", json={"structure": {**_st(molecule("H2O")), "cell": None, "pbc": False}, "hkl": [1, 1, 1]})
    assert r.status_code == 400 and "bulk crystal" in r.json()["detail"]


def test_api_emt_cu_facets(client):
    specs = [{"hkl": h, "layers": 6, "vacuum": 10} for h in ([1, 1, 1], [1, 0, 0], [1, 1, 0])]
    jobs = client.post("/api/surfen/plan", json={"structure": _st(CU), "specs": specs}).json()["jobs"]
    assert [j["kind"] for j in jobs].count("bulk") == 3
    e = client.post("/api/surfen/emt", json={"structure": _st(CU), "jobs": jobs}).json()["energies"]
    for j in jobs:
        j["energy"] = e[j["label"]]["energy"]
    res = client.post("/api/surfen/analyse", json={"jobs": jobs}).json()
    g = {tuple(f["hkl"]): f["gamma_J"] for f in res["facets"]}
    assert 0.8 < g[(1, 1, 1)] < g[(1, 0, 0)] < g[(1, 1, 0)] < 1.5


def test_api_emt_refuses_oxides(client):
    r = client.post("/api/surfen/emt", json={"structure": _st(MGO), "jobs": []})
    assert r.status_code == 400


def _zip(client, prog, **kw):
    body = {"structure": _st(CU, "Cu bulk"), "specs": [{"hkl": [1, 1, 1], "layers": 4, "vacuum": 12, "fix_bottom": 2}],
            "program": prog, "static_twins": True, **kw}
    r = client.post("/api/surfen/batch", json=body)
    assert r.status_code == 200, r.text
    d = r.json()
    return zipfile.ZipFile(io.BytesIO(base64.b64decode(d["content_b64"]))), d


def _read(z, end):
    return next(z.read(n).decode() for n in z.namelist() if n.endswith(end))


def test_batch_qe_is_default_and_complete(client):
    z, _ = _zip(client, "qe", dipole=True)
    names = z.namelist()
    assert any(n.endswith("Cu_111_t0_L04_V12/pw.in") for n in names)
    assert any(n.endswith("Cu_111_t0_L04_V12_static/pw.in") for n in names)
    assert any(n.endswith("Cu_bulk_111/pw.in") for n in names)
    relax = z.read(next(n for n in names if n.endswith("L04_V12/pw.in"))).decode()
    static = z.read(next(n for n in names if n.endswith("L04_V12_static/pw.in"))).decode()
    assert "'relax'" in relax and "'scf'" in static and "dipfield" in relax
    assert relax.count("   0 0 0") == 2  # two fixed atoms
    assert "nspin            = 1" in relax and "starting_magnetization" not in relax
    k = relax.split("K_POINTS automatic\n")[1].split()[:3]
    assert k[2] == "1"
    man = json.loads(_read(z, "jobs.json"))
    assert man["program"] == "qe" and len(man["jobs"]) == 3
    assert "pw.x" in _read(z, "README.txt")
    assert client.get("/api/surfen/info").json()["programs"]["qe"]["free"]


def test_batch_cp2k_siesta_vasp_atk(client):
    z, _ = _zip(client, "cp2k")
    inp = _read(z, "L04_V12/cp2k.inp")
    assert "&FIXED_ATOMS" in inp and "LIST 1 2" in inp and "GEO_OPT" in inp
    assert "ENERGY" in _read(z, "L04_V12_static/cp2k.inp")
    z, _ = _zip(client, "siesta", dipole=True)
    fdf = _read(z, "L04_V12/siesta.fdf")
    assert "Geometry.Constraints" in fdf and "atom 1 2" in fdf and "Slab.DipoleCorrection  T" in fdf
    assert "MD.TypeOfRun" not in _read(z, "L04_V12_static/siesta.fdf")
    assert "kgrid.MonkhorstPack" in fdf
    z, _ = _zip(client, "vasp")
    assert "Selective dynamics" in _read(z, "L04_V12/POSCAR")
    assert "NSW = 0" in _read(z, "L04_V12_static/INCAR")
    z, _ = _zip(client, "atk")
    assert "'fixed': [0, 1]" in _read(z, "L04_V12/atk.py")


def test_batch_refuses_molecular_codes(client):
    for prog in ("gamess", "orca", "gaussian"):
        r = client.post("/api/surfen/batch", json={"structure": _st(CU), "specs": [{"hkl": [1, 1, 1]}], "program": prog})
        assert r.status_code == 400 and "molecular code" in r.json()["detail"]


def test_read_outputs_and_match(client):
    jobs = [{"label": "Cu_111_t0_L05_V15", "natoms": 5}, {"label": "Cu_111_t0_L05_V15_static", "natoms": 5},
            {"label": "Si_bulk", "natoms": 2}]
    files = [("files", ("pw.out", (DATA / "pw_synthetic.out").read_bytes())),
             ("files", ("siesta.out", (DATA / "siesta_cg.out").read_bytes())),
             ("files", ("WAVECAR", b"\0" * 10))]
    paths = ["run/Cu_111_t0_L05_V15_static/pw.out", "run/Si_bulk/siesta.out", "run/x/WAVECAR"]
    r = client.post("/api/surfen/read", files=files, data={"paths": json.dumps(paths), "jobs": json.dumps(jobs)})
    assert r.status_code == 200, r.text
    res = {x["path"]: x for x in r.json()["results"]}
    assert len(res) == 2  # the WAVECAR is skipped
    qe = res[paths[0]]
    assert qe["job"] == "Cu_111_t0_L05_V15_static"  # the longest matching folder name wins
    assert qe["energy"] == pytest.approx(-425.12345678 * 13.605693122994, rel=1e-6)
    si = res[paths[1]]
    assert si["code"] == "siesta" and si["job"] == "Si_bulk" and si["energy"] == pytest.approx(-2963.000380)
