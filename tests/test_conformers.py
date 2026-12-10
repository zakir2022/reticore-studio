# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
import base64
import io
import zipfile

import numpy as np
import pytest
from fastapi.testclient import TestClient

pytest.importorskip("rdkit")

from reticore_studio import conformers as C  # noqa: E402
from reticore_studio.app import create_app  # noqa: E402


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def _structure(smiles, seed=3):
    m = C.embed_one(C.from_smiles(smiles), seed=seed)
    return {"name": "test", "symbols": C.symbols(m), "positions": C.positions(m),
            "cell": [[0, 0, 0]] * 3, "pbc": [False] * 3}


# ------------------------------------------------------------------ stereochemistry


@pytest.mark.parametrize("smiles, labels", [
    ("C[C@H](N)C(=O)O", ["S"]),                       # L-alanine
    ("C[C@@H](N)C(=O)O", ["R"]),                      # D-alanine
    ("CC[C@@H](C)O", ["R"]),                          # (R)-butan-2-ol
    ("CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", ["S", "R", "R"]),  # (-)-menthol, 1R,2S,5R
    ("C/C=C/C", ["E"]),
    ("C/C=C\\C", ["Z"]),
])
def test_cip_labels(smiles, labels):
    rep = C.stereo_report(C.from_smiles(smiles))
    assert [e["label"] for e in rep["elements"]] == labels
    assert rep["unassigned"] == 0


def test_unset_centres_are_flagged():
    rep = C.stereo_report(C.from_smiles("CC(O)C(F)C"))
    assert rep["unassigned"] == 2
    assert all(not e["specified"] for e in rep["elements"])
    assert "not set" in rep["summary"]


def test_meso_and_chiral():
    assert C.is_chiral(C.from_smiles("C[C@H](O)[C@H](C)O"))          # (R,R)-butane-2,3-diol
    assert not C.is_chiral(C.from_smiles("C[C@H](O)[C@@H](C)O"))     # meso
    assert not C.is_chiral(C.from_smiles("CCO"))


def test_stereo_read_from_3d_keeps_atom_order():
    s = _structure("C[C@H](N)C(=O)O")
    mol = C.from_structure(s["symbols"], s["positions"])
    assert C.symbols(mol) == s["symbols"]
    assert [e["label"] for e in C.stereo_report(mol)["elements"]] == ["S"]
    # the mirror image of the 3D structure is the other enantiomer
    mir = C.from_structure(s["symbols"], C.mirror_positions(s["positions"]))
    assert [e["label"] for e in C.stereo_report(mir)["elements"]] == ["R"]
    assert C.relation(mol, mir) == "enantiomer"


def test_enumerate_and_relations():
    mol = C.from_smiles("C[C@H](O)[C@H](N)C(=O)O")   # threonine-like, two centres
    every = C.enumerate_isomers(mol, every=True)
    assert len(every) == 4
    rel = sorted(C.relation(mol, x) for x in every)
    assert rel == ["diastereomer", "diastereomer", "enantiomer", "same"]
    # tartaric acid: 3 stereoisomers (R,R), (S,S) and meso
    assert len(C.enumerate_isomers(C.from_smiles("OC(C(O)C(=O)O)C(=O)O"), every=True)) == 3
    # only the unset ones are filled in by default
    assert len(C.enumerate_isomers(C.from_smiles("C[C@H](O)C(N)C(=O)O"))) == 2


def test_invert_centre():
    s = _structure("C[C@H](O)[C@H](C)CC")
    mol = C.from_structure(s["symbols"], s["positions"])
    centre = C.stereo_report(mol)["elements"][0]["atoms"][0]
    new = C.invert_centre(mol, centre)
    assert C.symbols(new) == s["symbols"]
    assert C.relation(mol, new) == "diastereomer"


# ------------------------------------------------------------------ conformers


def test_boltzmann():
    p = C.boltzmann([0.0, 0.0])
    assert p == pytest.approx([0.5, 0.5])
    # 1.364 kcal/mol is a factor of ~10 at 298 K
    p = C.boltzmann([0.0, 1.3642], 298.15)
    assert p[0] / p[1] == pytest.approx(10.0, rel=0.01)
    assert sum(C.boltzmann([0, 1, 2, 3], 500)) == pytest.approx(1.0)


def test_butane_search_finds_anti_and_gauche():
    res = C.search(C.from_smiles("CCCC"), n_conf=60, seed=1)
    confs = res["conformers"]
    assert len(res["groups"]) == 1
    # anti (180) lowest, one gauche (the two gauche ones are mirror images and
    # merge under symmetry-aware RMSD)
    rot = res["groups"][0]["rotors"]
    assert len(rot) == 1
    tors = [abs(c["torsions"][0]) for c in confs]
    assert tors[0] > 170
    assert any(50 < t < 80 for t in tors)
    gauche = next(c for c, t in zip(confs, tors) if 50 < t < 80)
    assert 0.3 < gauche["rel"] < 1.5      # MMFF94: ~0.8 kcal/mol
    assert sum(c["population"] for c in confs) == pytest.approx(1.0)
    assert confs[0]["rel"] == 0.0


def test_search_groups_by_stereoisomer():
    res = C.search(C.from_smiles("CC(O)C(F)CC"), n_conf=30, seed=2)
    assert len(res["groups"]) == 4
    for g in res["groups"]:
        pops = [c["population"] for c in res["conformers"] if c["isomer"] == g["index"]]
        assert sum(pops) == pytest.approx(1.0)
    # enantiomer pairs have the same lowest energy
    e = sorted(round(g["e_min"], 2) for g in res["groups"])
    assert e[0] == pytest.approx(e[1], abs=0.05) and e[2] == pytest.approx(e[3], abs=0.05)
    ids = [c["id"] for c in res["conformers"]]
    assert len(ids) == len(set(ids)) and ids[0].startswith("conf_A")


def test_search_from_structure_marks_input_and_keeps_stereo():
    s = _structure("C[C@H](N)C(=O)O")
    mol = C.from_structure(s["symbols"], s["positions"])
    res = C.search(mol, n_conf=40)
    assert res["symbols"] == s["symbols"]
    assert any(c["from_input"] for c in res["conformers"])
    for c in res["conformers"]:
        m = C.from_structure(res["symbols"], c["positions"])
        assert [e["label"] for e in C.stereo_report(m)["elements"]] == ["S"]


def test_systematic_search():
    res = C.search(C.from_smiles("CCCCC"), method="systematic", step=120)
    assert res["groups"][0]["embedded"] == 9   # 3 x 3 grid over the two inner bonds
    assert 2 <= len(res["conformers"]) <= 9


def test_torsion_scan_butane():
    m = C.embed_one(C.from_smiles("CCCC"))
    r = C.torsion_scan(m, [0, 1, 2, 3], step=30)
    pts = {round(p["angle"]) % 360: p["rel"] for p in r["points"]}
    assert pts[180] == pytest.approx(0.0, abs=0.05)
    assert pts[0] == pytest.approx(r["barrier"], abs=0.01)     # syn is the top
    assert pts[60] == pytest.approx(pts[300], abs=0.05)
    assert 3.5 < r["barrier"] < 7.0


def test_read_qm_energy():
    orca = ("* O R C A *\nFINAL SINGLE POINT ENERGY      -76.123456789\n"
            "Final Gibbs free energy         ...    -76.10000000 Eh\n****ORCA TERMINATED NORMALLY****\n")
    r = C.read_qm_energy(orca)
    assert r["program"] == "ORCA" and r["energy"] == pytest.approx(-76.123456789)
    assert r["gibbs"] == pytest.approx(-76.1) and r["ok"]
    g = (" Entering Gaussian System\n SCF Done:  E(RPBE1PBE) =  -76.3000000     A.U.\n"
         " Sum of electronic and thermal Free Energies=           -76.290000\n"
         " Normal termination of Gaussian 16\n")
    r = C.read_qm_energy(g)
    assert r["program"] == "Gaussian" and r["gibbs"] == pytest.approx(-76.29) and r["ok"]
    with pytest.raises(ValueError):
        C.read_qm_energy("nothing here")


# ------------------------------------------------------------------ API


def test_api_stereo_and_isomers(client):
    r = client.post("/api/conformers/stereo", json={"smiles": "C[C@H](O)[C@@H](C)O"})
    assert r.status_code == 200, r.text
    assert r.json()["chiral"] is False
    r = client.post("/api/conformers/isomers", json={"smiles": "C[C@H](O)[C@@H](C)O", "every": True})
    isos = r.json()["isomers"]
    assert len(isos) == 3
    chiral = [x for x in isos if x["chiral"]]
    assert len(chiral) == 2 and chiral[0]["energy"] == pytest.approx(chiral[1]["energy"], abs=1e-6)
    assert {x["relation"] for x in isos} == {"same", "diastereomer"}


def test_api_errors(client):
    assert client.post("/api/conformers/stereo", json={"smiles": "C1CC"}).status_code == 400
    s = _structure("CCO")
    s["pbc"] = [True] * 3
    s["cell"] = [[10, 0, 0], [0, 10, 0], [0, 0, 10]]
    r = client.post("/api/conformers/search", json={"structure": s})
    assert r.status_code == 400 and "periodic" in r.json()["detail"]


def test_api_search_mirror_invert(client):
    s = _structure("C[C@H](N)C(=O)O")
    r = client.post("/api/conformers/search", json={"structure": s, "n_conf": 30})
    assert r.status_code == 200, r.text
    res = r.json()
    assert res["template"]["natoms"] == len(s["symbols"])
    assert res["name"] == "test"
    m = client.post("/api/conformers/mirror", json=s).json()
    assert np.allclose(np.array(m["positions"])[:, 0], -np.array(s["positions"])[:, 0])
    inv = client.post("/api/conformers/invert", json={"structure": s, "atom": 1}).json()
    assert inv["stereo"]["elements"][0]["label"] == "R"


def test_api_scan(client):
    res = client.post("/api/conformers/search", json={"smiles": "CCCC", "n_conf": 20}).json()
    g, c = res["groups"][0], res["conformers"][0]
    r = client.post("/api/conformers/scan", json={"molblock": g["molblock"], "positions": c["positions"],
                                                  "atoms": g["rotors"][0]["atoms"], "step": 30})
    assert r.status_code == 200, r.text
    assert len(r.json()["points"]) == 12


@pytest.mark.parametrize("program, ext", [("orca", ".inp"), ("gaussian", ".gjf")])
def test_api_qm_job_folder(client, program, ext):
    res = client.post("/api/conformers/search", json={"smiles": "CCCC", "n_conf": 20, "name": "butane"}).json()
    confs = [{"id": c["id"], "positions": c["positions"], "energy": c["energy"], "rel": c["rel"],
              "population": c["population"]} for c in res["conformers"]]
    r = client.post("/api/conformers/qm", json={"name": res["name"], "symbols": res["symbols"], "conformers": confs,
                                                "program": program, "options": {"freq": True, "solvent": "water"}})
    assert r.status_code == 200, r.text
    z = zipfile.ZipFile(io.BytesIO(base64.b64decode(r.json()["content_b64"])))
    names = z.namelist()
    assert f"butane_conformers_{program}/run_all.sh" in names
    assert f"butane_conformers_{program}/ensemble.csv" in names
    inputs = [n for n in names if n.endswith(ext)]
    assert len(inputs) == len(confs)
    text = z.read(inputs[0]).decode()
    if program == "orca":
        assert "Freq" in text and "CPCM(water)" in text and "Opt" in text
    else:
        assert "Freq" in text and "SMD" in text and "opt" in text.lower()


def test_api_export_and_qm_read(client):
    res = client.post("/api/conformers/search", json={"smiles": "CCO", "n_conf": 10}).json()
    confs = [{"id": c["id"], "positions": c["positions"], "energy": c["energy"]} for c in res["conformers"]]
    for fmt in ("xyz", "sdf", "csv"):
        r = client.post("/api/conformers/export", json={"name": "ethanol", "symbols": res["symbols"], "conformers": confs,
                                                        "format": fmt, "molblock": res["groups"][0]["molblock"]})
        assert r.status_code == 200, r.text
        text = base64.b64decode(r.json()["content_b64"]).decode()
        assert "conf_01" in text
    out = "* O R C A *\nFINAL SINGLE POINT ENERGY  -155.0\n****ORCA TERMINATED NORMALLY****\n"
    r = client.post("/api/conformers/qm-read", files=[("files", ("conf_01.out", out.encode())),
                                                      ("files", ("junk.out", b"hello"))])
    rows = r.json()["results"]
    assert rows[0]["id"] == "conf_01" and rows[0]["energy"] == -155.0
    assert "error" in rows[1]


def test_page_loads_tab_script(client):
    assert "/static/conformers.js" in client.get("/").text
    assert client.get("/static/conformers.js").status_code == 200
    assert client.get("/static/conformers.css").status_code == 200


def test_api_counts_meso_isomers(client):
    r = client.post("/api/conformers/stereo", json={"smiles": "OC(C(O)C(=O)O)C(=O)O"}).json()
    assert r["n_isomers"] == 3          # tartaric acid: R,R + S,S + meso
