# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Build tab: reticular frameworks (COF, MOF) and polymers."""

import numpy as np
import pytest
from ase import Atoms
from fastapi.testclient import TestClient

from reticore_studio import polymer as P
from reticore_studio import reticular as R
from reticore_studio.app import create_app
from reticore_studio.builder_api import PRESETS

L = R.library_block


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


# ---------------------------------------------------------------- nets and blocks


@pytest.mark.parametrize("key", list(R.nets()))
def test_nets_have_the_right_coordination(key):
    net = R.nets()[key]
    nbrs, d = R.net_edges(net.cell, net.verts, net.dim, net.coord)
    assert all(len(x) == net.coord for x in nbrs)
    assert d == pytest.approx(1.0, abs=1e-6)
    if hasattr(net, "conv"):
        cc, cf, _ = net.conv
        nbrs, d = R.net_edges(cc, cf @ cc, net.dim, net.coord)
        assert d == pytest.approx(1.0, abs=1e-6)


def test_library_covers_every_block():
    keys = {b["key"] for b in R.library()}
    assert set(R.ORGANIC) | set(R.SBUS) <= keys
    conn = {b["key"]: b["connectivity"] for b in R.library()}
    assert conn["zn4o"] == 6 and conn["zr6"] == 12 and conn["paddlewheel"] == 4
    assert conn["tapb"] == 3 and conn["tam"] == 4 and conn["pda_cho"] == 2


def test_sbu_geometry_is_chemical():
    zn = L("zn4o")
    p = zn.positions
    zn_o = [np.linalg.norm(p[i] - p[j]) for i, s in enumerate(zn.symbols) if s == "Zn" for j, t in enumerate(zn.symbols) if t == "O"]
    assert min(zn_o) == pytest.approx(1.94, abs=0.05)
    assert L("paddlewheel").with_metal("Zn").symbols.count("Zn") == 2


def test_fit_rotation_handles_symmetric_nodes():
    E = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
    rot = R.rot_axis(np.array([1, 2, 3.0]), 0.7)
    R_, perm, rms = R.fit_rotation(E @ rot.T, E)
    assert rms < 1e-6
    assert sorted(perm) == list(range(6))


# ---------------------------------------------------------------- frameworks


def _build(name, **kw):
    p = PRESETS[name]
    return R.build_framework(p["net"], L(p["node_a"]), L(p["node_b"]) if p.get("node_b") else None,
                             L(p["linker"]) if p.get("linker") else None,
                             stacking=p.get("stacking", "AA"), catenation=p.get("catenation", 1), **kw)


@pytest.mark.parametrize("name", list(PRESETS))
def test_every_preset_builds_clean(name):
    atoms, rep = _build(name)
    assert rep["ok"], rep["warnings"]
    assert rep["overlaps"] == 0
    assert rep["new_bond_worst_dev"] < 0.1
    assert rep["min_distance"] > 0.9
    assert atoms.pbc.all()


@pytest.mark.parametrize("name, a_lit, tol", [
    ("MOF-5", 12.92, 0.2),          # Fm-3m a = 25.83 Å, primitive cubic repeat a/2
    ("COF-366", 25.4, 0.6),
    ("TAPB-PDA COF", 37.1, 0.8),
    ("COF-5", 29.7, 1.2),
])
def test_cells_match_the_literature(name, a_lit, tol):
    atoms, _ = _build(name)
    assert atoms.cell.lengths()[0] == pytest.approx(a_lit, abs=tol)


def test_uio66_conventional_cell():
    atoms, rep = R.build_framework("fcu", L("zr6"), None, L("phenylene"), conventional=True)
    assert atoms.cell.lengths() == pytest.approx([20.75] * 3, abs=0.3)   # UiO-66: a = 20.75 Å
    assert atoms.get_chemical_formula() == "C192H112O128Zr24"
    assert rep["ok"]


def test_stackings_set_layers_and_cell():
    a, b = L("tapb"), L("pda_cho")
    out = {st: R.build_framework("hcb", a, None, b, stacking=st, interlayer=3.6) for st in R.STACKINGS}
    n1 = len(out["AA"][0])
    assert len(out["AB"][0]) == 2 * n1 and len(out["ABC"][0]) == 3 * n1 and len(out["serrated"][0]) == 2 * n1
    assert out["AA"][0].cell[2] == pytest.approx([0, 0, 3.6])
    assert out["AB"][0].cell[2][2] == pytest.approx(7.2)
    inc = out["inclined"][0].cell[2]
    assert np.linalg.norm(inc[:2]) == pytest.approx(1.4, abs=1e-6)
    assert out["monolayer"][0].cell[2][2] == pytest.approx(20.0)
    for atoms, rep in out.values():
        assert rep["overlaps"] == 0


def test_auto_interlayer_gives_paddlewheels_room():
    atoms, rep = R.build_framework("sql", L("paddlewheel"), None, L("phenylene"), stacking="AA")
    assert atoms.cell[2][2] > 5.0
    assert rep["overlaps"] == 0
    cof, _ = R.build_framework("sql", L("tapp"), None, L("pda_cho"))
    assert cof.cell[2][2] == pytest.approx(3.6)


def test_two_fold_interpenetration():
    one, _ = R.build_framework("pcu", L("zn4o"), None, L("phenylene"))
    two, rep = R.build_framework("pcu", L("zn4o"), None, L("phenylene"), catenation=2)
    assert len(two) == 2 * len(one)
    assert rep["overlaps"] == 0 and "2-fold" in rep["stacking"]


def test_direct_node_to_node_imine():
    atoms, rep = R.build_framework("hcb", L("tapb"), L("tfb"), None)
    assert rep["new_bonds"] == 3
    assert rep["new_bond_min"] == pytest.approx(1.28, abs=0.08)


def test_metal_swap():
    atoms, _ = R.build_framework("pcu", L("zn4o").with_metal("Co"), None, L("phenylene"))
    assert "Co" in atoms.get_chemical_symbols() and "Zn" not in atoms.get_chemical_symbols()


def test_wrong_coordination_is_explained():
    with pytest.raises(R.BuildError, match="4-connected"):
        R.build_framework("sql", L("tapb"), None, L("pda_cho"))


def test_amine_with_amine_is_flagged():
    _, rep = R.build_framework("hcb", L("tapb"), None, L("pda_nh2"))
    assert any("two amines" in w for w in rep["warnings"])


def test_custom_smiles_block():
    b = R.embed_smiles("[*]c1ccc(cc1)C#Cc1ccc([*])cc1", "pe")
    assert b.n == 2 and "C" in b.symbols
    atoms, rep = R.build_framework("pcu", L("zn4o"), None, b)
    assert rep["ok"]
    assert atoms.cell.lengths()[0] > 18


def test_drawn_block_from_selected_atoms():
    # benzene with two para H as connection markers -> 1,4-phenylene
    a = Atoms("C6H6", positions=[[1.39 * np.cos(t), 1.39 * np.sin(t), 0] for t in np.radians(np.arange(0, 360, 60))]
              + [[2.47 * np.cos(t), 2.47 * np.sin(t), 0] for t in np.radians(np.arange(0, 360, 60))])
    b = R.block_from_structure(a, [6, 9])
    assert b.n == 2 and len(b.symbols) == 10
    atoms, rep = R.build_framework("pcu", L("zn4o"), None, b)
    assert rep["ok"]


# ---------------------------------------------------------------- polymers


def test_polyethylene_repeat_length():
    atoms, rep = P.build_polymer(P.units_for("[*]CC[*]"))
    assert rep["repeat_length"] == pytest.approx(2.55, abs=0.06)    # all-trans PE fibre repeat
    assert rep["new_bond_min"] == pytest.approx(1.52, abs=0.03)
    assert atoms.get_chemical_formula() == "C2H4"


@pytest.mark.parametrize("key", list(P.EXAMPLES))
def test_polymer_examples_build(key):
    atoms, rep = P.build_polymer(P.units_for(P.EXAMPLES[key][1]))
    assert rep["overlaps"] == 0
    assert rep["closure_error"] < 0.2
    assert rep["min_distance"] > 0.9


def test_odd_backbone_uses_two_units():
    _, rep = P.build_polymer(P.units_for("[*]CCO[*]"))   # PEO zigzag repeats every two units
    assert rep["units"] == 2


def test_finite_chain_is_capped():
    atoms, rep = P.build_polymer(P.units_for("[*]CC[*]"), mode="chain", units=6)
    assert atoms.get_chemical_formula() == "C12H26"
    assert not atoms.pbc.any()


def test_two_d_polymer_cell():
    atoms, rep = P.build_polymer(P.units_for(P.EXAMPLES["pdy_2d"][1]))
    assert rep["dimension"] == 2
    a, b, c = atoms.cell.lengths()
    assert a == pytest.approx(b, abs=0.2) and c > 10


def test_polymer_labels_are_checked():
    with pytest.raises(R.BuildError, match="exactly two"):
        P.units_from_smiles("[1*]CC([1*])[1*]")


# ---------------------------------------------------------------- API


def test_api_options(client):
    r = client.get("/api/build/options").json()
    assert {n["key"] for n in r["nets"]} >= {"sql", "hcb", "kgm", "dia", "pcu", "fcu"}
    assert "COF-366" in r["presets"] and "polyethylene" in r["polymers"]


def test_api_framework_and_errors(client):
    r = client.post("/api/build/framework", json={"net": "pcu", "node_a": {"library": "zn4o", "metal": "Co"},
                                                  "linker": {"library": "phenylene"}})
    assert r.status_code == 200
    body = r.json()
    assert body["model"]["natoms"] == 53 and body["report"]["ok"]
    assert "Co" in body["model"]["symbols"]
    bad = client.post("/api/build/framework", json={"net": "sql", "node_a": {"library": "tapb"}})
    assert bad.status_code == 400 and "4-connected" in bad.json()["detail"]


def test_api_block_and_polymer(client):
    r = client.post("/api/build/block", json={"smiles": "[*]=Nc1ccc(N=[*])cc1"}).json()
    assert r["block"]["connectivity"] == 2 and len(r["points"]) == 2
    p = client.post("/api/build/polymer", json={"smiles": "[*]c1ccc([*])cc1", "units": 2}).json()
    assert p["model"]["natoms"] == 20 and p["report"]["dimension"] == 1


def test_preset_with_own_linker_saves_as_cif_and_poscar(client):
    # MOF-5 with a longer linker given as SMILES, then exported
    r = client.post("/api/build/framework", json={"net": "pcu", "node_a": {"library": "zn4o"},
                                                  "linker": {"smiles": "[*]c1ccc(cc1)C#Cc1ccc([*])cc1"},
                                                  "name": "MOF-5-variant"}).json()
    assert r["report"]["ok"]
    m = r["model"]
    s = {k: m[k] for k in ("name", "symbols", "positions", "cell", "pbc")}
    import base64
    import io

    from ase.io import read
    for fmt, ase_fmt in (("CIF", "cif"), ("VASP POSCAR", "vasp")):
        out = client.post("/api/export", json={"structure": s, "format": fmt}).json()
        assert out["filename"].startswith("MOF-5-variant")
        atoms = read(io.StringIO(base64.b64decode(out["content_b64"]).decode()), format=ase_fmt)
        assert len(atoms) == m["natoms"]
        assert atoms.cell.lengths()[0] == pytest.approx(m["lattice"]["a"], abs=1e-3)


@pytest.mark.parametrize("name, a_lit, tol", [
    ("COF-42", 30.4, 1.0), ("ACOF-1", 15.3, 0.6), ("TpPa-1", 22.5, 0.6), ("CTF-1", 14.6, 0.4),
])
def test_other_linkages(name, a_lit, tol):
    atoms, rep = _build(name)
    assert rep["ok"] and rep["overlaps"] == 0
    assert atoms.cell.lengths()[0] == pytest.approx(a_lit, abs=tol)


def test_every_linkage_has_blocks_on_both_sides():
    keys = {b["key"]: b for b in R.library()}
    for link, (_label, blocks) in R.LINKAGES.items():
        assert all(k in keys for k in blocks), link
        assert any(keys[k]["connectivity"] > 2 for k in blocks), link
        assert any(keys[k]["connectivity"] == 2 for k in blocks), link
        assert all(link in keys[k]["linkages"] for k in blocks)
