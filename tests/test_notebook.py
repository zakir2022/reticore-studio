# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
import base64
import csv
import io
import json
import zipfile

import pytest
from fastapi.testclient import TestClient

from reticore_studio.app import create_app
from reticore_studio.notebook import DB_NAME, Notebook, Projects, extract_levels

WATER = {"name": "water", "symbols": ["O", "H", "H"],
         "positions": [[0, 0, 0.117], [0, 0.757, -0.469], [0, -0.757, -0.469]], "cell": None, "pbc": False}

ORCA_OUT = """
                                 * O   R   C   A *
------------------
ORBITAL ENERGIES
------------------

  NO   OCC          E(Eh)            E(eV)
   0   2.0000     -20.550000      -559.2000
   4   2.0000      -0.495000       -13.4700
   5   0.0000       0.115000         3.1300
   6   0.0000       0.190000         5.1700

FINAL SINGLE POINT ENERGY      -76.300000000000
                             ****ORCA TERMINATED NORMALLY****
"""


@pytest.fixture()
def client(tmp_path, monkeypatch):
    monkeypatch.setenv("RETICORE_STUDIO_DATA", str(tmp_path / "data"))
    monkeypatch.setenv("RETICORE_STUDIO_PROJECT", str(tmp_path / "proj"))
    return TestClient(create_app())


def test_levels_orca():
    lv = extract_levels(ORCA_OUT)
    assert lv["homo_ev"] == pytest.approx(-13.47)
    assert lv["lumo_ev"] == pytest.approx(3.13)
    assert lv["gap_ev"] == pytest.approx(16.6)


def test_levels_gaussian():
    text = (" Alpha  occ. eigenvalues --  -19.1  -1.0  -0.50000\n"
            " Alpha virt. eigenvalues --   0.10000   0.2\n")
    lv = extract_levels(text)
    assert lv["gap_ev"] == pytest.approx(0.6 * 27.211386, rel=1e-6)


def test_levels_qe_and_vasp():
    assert extract_levels("     highest occupied, lowest unoccupied level (ev):    -1.2000    0.8000\n")["gap_ev"] == pytest.approx(2.0)
    assert extract_levels("     the Fermi energy is     5.4321 ev\n")["fermi_ev"] == pytest.approx(5.4321)
    outcar = """ E-fermi :   -1.5000     XC(G=0):  -1.0
 spin component 1

 k-point     1 :       0.0000    0.0000    0.0000
  band No.  band energies     occupation
      1      -3.0000      2.00000
      2      -2.0000      2.00000
      3       0.5000      0.00000
"""
    lv = extract_levels(outcar)
    assert lv["fermi_ev"] == pytest.approx(-1.5)
    assert lv["gap_ev"] == pytest.approx(2.5)


def test_store_round_trip(tmp_path):
    nb = Notebook(tmp_path / "p")
    assert (tmp_path / "p" / DB_NAME).exists()
    e = nb.add({"kind": "input", "program": "orca", "structure": WATER, "options": {"charge": 0},
                "files": {"water.inp": "! B3LYP def2-SVP\n"}, "tags": "test, Water ,test"})
    assert e["formula"] == "H2O" and e["natoms"] == 3 and e["periodic"] is False
    assert e["tags"] == "test, Water"
    assert [f["name"] for f in e["files"]] == ["water.inp"]
    nb.update(e["id"], {"notes": "first try", "status": "submitted"})
    assert nb.search("first")[0]["id"] == e["id"]
    assert nb.search(tag="water")[0]["id"] == e["id"]
    assert nb.search(status="done") == []
    assert nb.tags() == ["test", "Water"]
    with pytest.raises(ValueError):
        nb.update(e["id"], {"status": "nonsense"})
    # a result with the same formula and program finds the open entry
    assert nb.find_open("orca", "H2O")["id"] == e["id"]
    out = nb.set_results(e["id"], {"program": "ORCA", "energy": -2076.3, "converged": True, "formula": "H2O"},
                         {"gap_ev": 16.6})
    assert out["status"] == "done" and out["gap_ev"] == 16.6 and out["energy_ev"] == -2076.3
    assert nb.find_open("orca", "H2O") is None
    nb.close()
    # the folder is the project: reopen it and everything is there
    again = Notebook(tmp_path / "p")
    assert again.get(e["id"])["notes"] == "first try"


def test_job_folder_match(tmp_path):
    nb = Notebook(tmp_path / "p")
    e = nb.add({"kind": "job", "program": "vasp", "job": {"server": "hpc", "id": "123", "folder": "/home/u/jobs/a"}})
    nb.add({"kind": "job", "program": "vasp", "job": {"server": "hpc", "id": "124", "folder": "/home/u/jobs/ab"}})
    assert nb.find_job("hpc", "/home/u/jobs/a/OUTCAR")["id"] == e["id"]
    assert nb.find_job("other", "/home/u/jobs/a/OUTCAR") is None
    assert nb.find_job(None, "/elsewhere/OUTCAR") is None


def test_bundle(tmp_path):
    nb = Notebook(tmp_path / "Co porphyrin HER")
    nb.set_meta("description", "HER on Co-N4")
    a = nb.add({"title": "Co-N4 *H", "program": "orca", "structure": WATER, "files": {"job.inp": "! PBE\n"},
                "notes": "spin 1/2", "tags": ["HER"]})
    nb.set_results(a["id"], {"program": "ORCA", "energy": -10.0, "converged": True})
    b = nb.add({"title": "Co-N4", "program": "orca", "structure": WATER})
    nb.set_results(b["id"], {"program": "ORCA", "energy": -9.5, "converged": False})
    nb.add_file(b["id"], "output", "job.out", b"output text")
    name, data = nb.bundle()
    assert name.endswith(".zip")
    z = zipfile.ZipFile(io.BytesIO(data))
    names = z.namelist()
    top = names[0].split("/")[0]
    readme = z.read(f"{top}/README.md").decode()
    assert "HER on Co-N4" in readme and "Co-N4 *H" in readme and "How to reproduce" in readme
    manifest = json.loads(z.read(f"{top}/manifest.json"))
    assert len(manifest["entries"]) == 2 and "reticore" in manifest["software"]
    rows = list(csv.DictReader(io.StringIO(z.read(f"{top}/notebook.csv").decode())))
    rel = {r["title"]: float(r["rel_energy_eV"]) for r in rows}
    assert rel == {"Co-N4 *H": 0.0, "Co-N4": 0.5}
    assert any(n.endswith("/inputs/job.inp") for n in names)
    assert any(n.endswith("/outputs/job.out") for n in names)
    assert any(n.endswith("/structure.xyz") for n in names)
    assert any(n.endswith("/notes.md") for n in names)
    # only the ticked ones
    _, data = nb.bundle([a["id"]])
    z = zipfile.ZipFile(io.BytesIO(data))
    top = z.namelist()[0].split("/")[0]
    assert len(json.loads(z.read(f"{top}/manifest.json"))["entries"]) == 1


def test_projects_remember(tmp_path):
    pr = Projects(tmp_path / "data", default=tmp_path / "first")
    assert pr.current().folder == (tmp_path / "first").resolve()
    pr.open(str(tmp_path / "second"), name="Second")
    assert pr.current().name == "Second"
    again = Projects(tmp_path / "data", default=tmp_path / "first")
    assert again.current().folder == (tmp_path / "second").resolve()
    assert [r["name"] for r in again.recent()] == ["second", "first"]
    again.auto = False
    assert Projects(tmp_path / "data").auto is False


def test_api_flow(client, tmp_path):
    st = client.get("/api/notebook").json()
    assert st["project"]["folder"] == str((tmp_path / "proj").resolve()) and st["auto"] is True

    r = client.post("/api/inputs", json={"structure": WATER, "program": "orca", "options": {"charge": 0}})
    files = r.json()["files"]
    e = client.post("/api/notebook/entries", json={"kind": "input", "program": "orca", "structure": WATER,
                                                  "options": {"charge": 0}, "files": files}).json()
    assert e["status"] == "planned" and e["files"]

    # the result is read in the Results tab and lands on the same entry
    res = client.post("/api/result", files={"file": ("water.out", ORCA_OUT.encode())}).json()
    res["structure"] = {**WATER}  # a real output carries its final geometry
    linked = client.post("/api/notebook/entries", json={"kind": "result", "results": res, "link": True}).json()
    assert linked["id"] == e["id"] and linked["linked"] and linked["status"] == "done"

    # keep the output file and pick up the gap from it
    r = client.post(f"/api/notebook/entries/{e['id']}/output", files={"file": ("water.out", ORCA_OUT.encode())},
                    data={"parse": "false"})
    assert r.status_code == 200, r.text
    assert r.json()["gap_ev"] == pytest.approx(16.6)
    out = [f for f in r.json()["files"] if f["role"] == "output"][0]
    got = client.get(f"/api/notebook/files/{out['id']}").json()
    assert base64.b64decode(got["content_b64"]).decode() == ORCA_OUT

    r = client.patch(f"/api/notebook/entries/{e['id']}", json={"tags": ["water", "test"], "notes": "B3LYP"})
    assert r.json()["tags"] == "water, test"
    assert client.get("/api/notebook/entries?q=B3LYP").json()["entries"][0]["id"] == e["id"]
    assert client.get("/api/notebook/entries?tag=nope").json()["entries"] == []

    # a cluster job for the same structure becomes its own entry once the first is done
    j = client.post("/api/notebook/job", json={"server": "hpc", "id": "42", "folder": "/scratch/water_orca",
                                              "program": "orca", "structure": WATER, "files": files}).json()
    assert j["id"] != e["id"] and j["status"] == "submitted" and j["job"]["id"] == "42" and j["files"]
    m = client.post("/api/notebook/job-result", json={"path": "/scratch/water_orca/water.out", "results": res}).json()
    assert m["matched"] and m["entry"]["id"] == j["id"]

    b = client.post("/api/notebook/bundle", json={"ids": [e["id"], j["id"]]}).json()
    assert zipfile.ZipFile(io.BytesIO(base64.b64decode(b["content_b64"]))).namelist()
    c = client.post("/api/notebook/csv", json={"ids": []}).json()
    assert "rel_energy_eV" in base64.b64decode(c["content_b64"]).decode()

    assert client.delete(f"/api/notebook/entries/{e['id']}").json()["ok"]
    assert client.get(f"/api/notebook/entries/{e['id']}").status_code == 404

    # switch to a new project folder
    st = client.post("/api/notebook/project", json={"folder": str(tmp_path / "other"), "name": "Other"}).json()
    assert st["project"]["name"] == "Other" and st["project"]["entries"] == 0
    assert (tmp_path / "other" / DB_NAME).exists()


def test_api_errors(client):
    assert client.post("/api/notebook/entries", json={"status": "bogus"}).status_code == 400
    assert client.patch("/api/notebook/entries/999", json={"notes": "x"}).status_code == 404
    assert client.post("/api/notebook/project", json={"folder": "  "}).status_code == 400


def test_page_loads_notebook(client):
    html = client.get("/").text
    assert "/static/notebook.js" in html
    assert client.get("/static/notebook.js").status_code == 200
    assert client.get("/static/notebook.css").status_code == 200
