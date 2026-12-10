# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
import base64
import io
import zipfile

import pytest
from fastapi.testclient import TestClient

from reticore_studio.app import create_app

WATER_XYZ = b"3\nwater\nO 0 0 0.117\nH 0 0.757 -0.469\nH 0 -0.757 -0.469\n"


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def strip(m):
    return {k: m[k] for k in ("name", "symbols", "positions", "cell", "pbc")}


@pytest.fixture(scope="module")
def porphine(client):
    r = client.get("/api/example/porphine")
    assert r.status_code == 200
    return r.json()


@pytest.fixture(scope="module")
def water(client):
    r = client.post("/api/open", files={"file": ("water.xyz", WATER_XYZ)})
    assert r.status_code == 200, r.text
    return r.json()


def test_token_required():
    c = TestClient(create_app(token="secret"))
    assert c.get("/api/info").status_code == 403
    assert c.get("/api/info", headers={"x-studio-token": "secret"}).status_code == 200
    assert c.get("/").status_code == 200  # the page itself loads; the token comes in the URL


def test_info(client):
    info = client.get("/api/info").json()
    assert "porphine" in info["examples"]
    assert {"vasp", "qe", "cp2k", "orca", "gaussian", "gamess"} <= set(info["programs"])
    assert "HER" in info["pathways"]
    assert "CIF" in info["formats"]


def test_page_and_assets(client):
    assert "Reticore Studio" in client.get("/").text
    assert client.get("/static/studio.js").status_code == 200
    assert client.get("/static/vendor/3Dmol-min.js").status_code == 200


def test_open_water(water):
    assert water["formula"] == "H2O"
    assert sorted(map(tuple, water["bonds"])) == [(0, 1), (0, 2)]
    assert water["pbc"] == [False, False, False]


def test_example_is_periodic(porphine):
    assert porphine["natoms"] > 20
    assert any(porphine["pbc"])
    assert porphine["lattice"]["a"] > 0
    assert porphine["bonds"]


def test_edits(client, water):
    s = strip(water)
    r = client.post("/api/edit", json={"structure": s, "op": "set_element", "args": {"indices": [0], "element": "s"}})
    assert r.json()["formula"] == "H2S"
    r = client.post("/api/edit", json={"structure": s, "op": "delete", "args": {"indices": [2]}})
    assert r.json()["natoms"] == 2
    r = client.post("/api/edit", json={"structure": s, "op": "add_atom", "args": {"element": "C", "attach_to": 0}})
    m = r.json()
    assert m["natoms"] == 4 and [0, 3] in m["bonds"]
    r = client.post("/api/edit", json={"structure": s, "op": "set_distance", "args": {"indices": [0, 1], "distance": 1.2}})
    import numpy as np

    p = np.array(r.json()["positions"])
    assert abs(np.linalg.norm(p[1] - p[0]) - 1.2) < 1e-6
    r = client.post("/api/edit", json={"structure": s, "op": "box", "args": {"vacuum": 5, "pbc": [True] * 3}})
    assert r.json()["pbc"] == [True, True, True]
    r = client.post("/api/edit", json={"structure": s, "op": "bogus"})
    assert r.status_code == 400


def test_add_hydrogens_to_carbon(client):
    s = {"symbols": ["C"], "positions": [[0, 0, 0]], "cell": None, "pbc": False}
    m = client.post("/api/edit", json={"structure": s, "op": "add_hydrogens"}).json()
    assert m["formula"] == "CH4"


def test_supercell(client, porphine):
    r = client.post("/api/edit", json={"structure": strip(porphine), "op": "supercell", "args": {"repeat": [2, 1, 1]}})
    assert r.json()["natoms"] == 2 * porphine["natoms"]


def test_export_formats(client, porphine):
    for fmt in ("CIF", "XYZ", "VASP POSCAR"):
        r = client.post("/api/export", json={"structure": strip(porphine), "format": fmt})
        assert r.status_code == 200, (fmt, r.text)
        assert base64.b64decode(r.json()["content_b64"])


def test_sites_metalate_adsorbate(client, porphine):
    s = strip(porphine)
    sites = client.post("/api/sites", json={"structure": s}).json()["sites"]
    assert sites and sites[0]["kind"].startswith("N4")
    r = client.post("/api/metalate", json={"structure": s, "site": sites[0], "element": "Co", "oxidation_state": 2})
    assert r.status_code == 200, r.text
    m = r.json()
    assert m["symbols"][m["metal_index"]] == "Co"
    assert m["formal_charge"] == 0
    r = client.post("/api/adsorbate", json={"structure": strip(m), "metal_index": m["metal_index"], "name": "CO", "normal": m["normal"]})
    assert r.status_code == 200, r.text
    assert r.json()["natoms"] == m["natoms"] + 2


@pytest.mark.parametrize("program", ["orca", "gaussian", "gamess"])
def test_molecular_inputs(client, water, program):
    r = client.post("/api/inputs", json={"structure": strip(water), "program": program, "options": {"charge": 0, "multiplicity": 1, "tddft": 5}})
    assert r.status_code == 200, r.text
    files = r.json()["files"]
    assert len(files) == 1
    text = next(iter(files.values()))
    assert "O" in text and "H" in text


@pytest.mark.parametrize("program", ["vasp", "qe", "cp2k"])
def test_periodic_inputs(client, porphine, program):
    r = client.post("/api/inputs", json={"structure": strip(porphine), "program": program, "options": {"charge": 0}})
    assert r.status_code == 200, r.text
    files = r.json()["files"]
    if program == "vasp":
        assert {"POSCAR", "INCAR", "KPOINTS"} <= set(files)
    r = client.post("/api/inputs/zip", json={"structure": strip(porphine), "program": program, "options": {}})
    z = zipfile.ZipFile(io.BytesIO(base64.b64decode(r.json()["content_b64"])))
    assert z.namelist()


def test_periodic_code_needs_cell(client, water):
    r = client.post("/api/inputs", json={"structure": strip(water), "program": "vasp", "options": {}})
    assert r.status_code == 400
    assert "periodic" in r.json()["detail"]


def test_free_energy_diagram(client):
    r = client.post("/api/fed", json={"pathway": "HER", "energies": {"*": -100.0, "*H": -103.5}})
    assert r.status_code == 200, r.text
    d = r.json()
    assert [k for k, _ in d["diagram"]] == ["*", "*H", "*"]
    assert "U_L" in d


ORCA_OUT = """
                                 *****************
                                 * O   R   C   A *
                                 *****************
FINAL SINGLE POINT ENERGY      -76.300000000000
                             ****ORCA TERMINATED NORMALLY****
"""


def test_result_orca(client):
    r = client.post("/api/result", files={"file": ("water.out", ORCA_OUT.encode())})
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["kind"] == "molecular"
    assert abs(d["energy"] - (-76.3 * 27.211386)) < 0.05


def test_result_garbage(client):
    r = client.post("/api/result", files={"file": ("notes.txt", b"hello")})
    assert r.status_code == 400


def test_single_atom_and_building(client):
    empty = {"symbols": [], "positions": [], "cell": None, "pbc": False}
    m = client.post("/api/edit", json={"structure": empty, "op": "add_atom", "args": {"element": "C", "position": [0, 0, 0]}})
    assert m.status_code == 200, m.text
    s = strip(m.json() | {"name": "x"})
    for _ in range(2):
        s = strip(client.post("/api/edit", json={"structure": s, "op": "add_atom", "args": {"element": "C", "attach_to": 0}}).json())
    m = client.post("/api/edit", json={"structure": s, "op": "add_hydrogens"}).json()
    assert m["formula"] == "C3H8"


@pytest.mark.parametrize("xyz,expected", [
    # benzene ring without hydrogens -> C6H6
    ("\n".join(f"C {1.39*__import__('math').cos(k*__import__('math').pi/3):.4f} {1.39*__import__('math').sin(k*__import__('math').pi/3):.4f} 0" for k in range(6)), "C6H6"),
    ("C 0 0 0\nO 0 0 1.21", "CH2O"),          # formaldehyde
    ("C 0 0 0\nC 0 0 1.54", "C2H6"),          # ethane
    ("C 0 0 0\nC 0 0 1.34", "C2H4"),          # ethene
    ("N 0 0 0", "H3N"),
])
def test_add_hydrogens_hybridisation(client, xyz, expected):
    lines = [l.split() for l in xyz.splitlines()]
    s = {"symbols": [l[0] for l in lines], "positions": [[float(x) for x in l[1:]] for l in lines], "cell": None, "pbc": False}
    m = client.post("/api/edit", json={"structure": s, "op": "add_hydrogens"}).json()
    assert m["formula"] == expected
    v = m["validation"]
    assert v["min_distance"] > 0.9


def test_vasp5_outcar_counts_ionic_steps(client):
    from reticore_studio.app import vasp_ionic_steps

    v5 = "  FREE ENERGIE OF THE ION-ELECTRON SYSTEM (eV)\n  free  energy   TOTEN  =      -10.0 eV\n"
    v6 = "  FREE ENERGIE OF ION-ELECTRON SYSTEM (eV)\n"
    assert vasp_ionic_steps(v5 * 3) == 3
    assert vasp_ionic_steps(v6 * 2) == 2
    outcar = (" vasp.5.4.4.18Apr17-6-g9f103f2a35\n" + v5 * 3 +
              "  energy  without entropy=      -10.0  energy(sigma->0) =      -10.0\n").encode()
    r = client.post("/api/result", files={"file": ("OUTCAR", outcar)})
    assert r.status_code == 200, r.text
    assert r.json()["n_ionic_steps"] == 3


def test_example_is_whole_inside_cell():
    # The bundled CIF has the molecule split across the cell edge; the
    # example endpoint should hand it back in one piece, near the centre.
    import numpy as np
    from fastapi.testclient import TestClient

    from reticore_studio.app import create_app

    m = TestClient(create_app()).get("/api/example/porphine").json()
    frac = np.array(m["positions"]) @ np.linalg.inv(np.array(m["cell"]))
    assert frac[:, :2].min() > 0.15 and frac[:, :2].max() < 0.85
