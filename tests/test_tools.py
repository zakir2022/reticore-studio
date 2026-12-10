# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The Tools tab: FrameGap, FrameFlaw, MXHetero and OpenFrameCat."""

import base64
import csv
import io
import os
import tarfile
import zipfile
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from reticore_studio.app import create_app

DOIS = {
    "framegap": "10.5281/zenodo.24993805",
    "frameflaw": "10.5281/zenodo.24993920",
    "mxhetero": "10.5281/zenodo.24994158",
    "openframecat": "10.5281/zenodo.24994484",
}


@pytest.fixture(scope="module")
def client(tmp_path_factory):
    os.environ["RETICORE_STUDIO_DATA"] = str(tmp_path_factory.mktemp("data"))
    return TestClient(create_app())


def strip(m):
    return {k: m[k] for k in ("name", "symbols", "positions", "cell", "pbc")}


def names(b64):
    return zipfile.ZipFile(io.BytesIO(base64.b64decode(b64))).namelist()


@pytest.fixture(scope="module")
def cof(client):
    r = client.post("/api/frameflaw/model", json={"linkage": "imine"})
    assert r.status_code == 200, r.text
    return strip(r.json())


@pytest.fixture(scope="module")
def porphine(client):
    return strip(client.get("/api/example/porphine").json())


def test_tools_listed_with_doi_and_citation(client):
    tools = {t["key"]: t for t in client.get("/api/tools").json()["tools"]}
    assert set(tools) == set(DOIS)
    for key, doi in DOIS.items():
        t = tools[key]
        assert t["available"] and t["doi"] == doi
        assert f"https://doi.org/{doi}" in t["cite"]["text"]
        assert f"doi       = {{{doi}}}" in t["cite"]["bibtex"]
        assert "Ullah" in t["cite"]["text"]


def test_framegap_pathway_and_edges(client, cof):
    r = client.post("/api/framegap/pathway", json={"structure": cof})
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["pathway"]["dimensionality_label"] in {"0D", "1D", "2D", "3D"}
    assert d["conjugated"] and max(d["conjugated"]) < len(cof["symbols"])

    e = client.post("/api/framegap/edges", json={"vbm": -6.0, "cbm": -3.5, "pH": 7}).json()
    assert abs(e["gap"] - 2.5) < 1e-9
    couples = {c["couple"]: c for c in e["couples"]}
    assert couples["H+/H2"]["ok"] and couples["O2/H2O"]["ok"]
    assert "water_splitting" in e["tasks"]
    assert client.post("/api/framegap/edges", json={"vbm": -3, "cbm": -4}).status_code == 400


def test_framegap_screen_train_and_bundle(client, cof):
    import framegap

    ex = Path(framegap.__file__).parent / "data" / "examples"
    files = [("files", (p.name, p.read_bytes())) for p in sorted(ex.glob("*.cif"))[:3]]
    r = client.post("/api/framegap/screen", files=files)
    assert r.status_code == 200, r.text
    rows = r.json()["rows"]
    assert len(rows) == 3 and all(row["dimensionality"] for row in rows)

    # train a tiny model from a features CSV, then the screen predicts gaps
    from framegap.features import FEATURE_NAMES
    from framegap.screen import featurize_files

    feats = featurize_files(sorted(ex.glob("*.cif")), n_jobs=1)
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow([*FEATURE_NAMES, "band_gap"])
    for k in range(4):  # repeat to reach the 10-row minimum
        for i, row in enumerate(feats):
            w.writerow([row[f] for f in FEATURE_NAMES] + [1.0 + 0.3 * i + 0.01 * k])
    r = client.post("/api/framegap/train", files={"file": ("f.csv", buf.getvalue().encode())},
                    data={"label": "band_gap"})
    assert r.status_code == 200, r.text
    assert r.json()["trained_on"] >= 10
    rows = client.post("/api/framegap/screen", files=files).json()["rows"]
    assert all(row.get("ml_gap") is not None for row in rows)

    r = client.post("/api/framegap/bundle", json={"structures": [cof]})
    assert r.status_code == 200, r.text
    assert any(n.endswith("INCAR") for n in names(r.json()["content_b64"]))


def test_frameflaw_defects_pxrd_bundle(client, cof):
    d = client.post("/api/frameflaw/describe", json={"structure": cof}).json()
    assert d["linkages"] == {"imine": 6}

    r = client.post("/api/frameflaw/defects", json={"structure": cof, "kinds": ["hydrolysis", "missing_linker"]})
    assert r.status_code == 200, r.text
    defects = r.json()["defects"]
    assert {x["kind"] for x in defects} == {"hydrolysis", "missing_linker"}
    assert all(x["model"]["natoms"] > 0 for x in defects)
    assert any(x["pockets"] for x in defects)

    p = client.post("/api/frameflaw/pxrd", json={"structure": cof}).json()
    assert len(p["two_theta"]) == len(p["intensity"]) > 50
    assert p["peaks"][0]["hkl"] and p["pores"]["void_fraction"] > 0

    r = client.post("/api/frameflaw/bundle", json={"structure": cof, "kinds": ["hydrolysis"]})
    assert r.status_code == 200, r.text
    assert len(names(r.json()["content_b64"])) > 3


def test_mxhetero_build_match_stack_inputs(client):
    o = client.get("/api/mxhetero/options").json()
    assert "Ti3C2" in o["mxenes"] and "hf" in o["presets"]
    m = client.post("/api/mxhetero/mxene", json={"mxene": "Ti3C2", "termination": "hf", "size": [2, 2]})
    assert m.status_code == 200, m.text
    assert {"Ti", "C"} <= set(m.json()["symbols"])

    req = {"mxene": "Ti3C2", "termination": "O", "top": "cof366", "metal": "Co"}
    ms = client.post("/api/mxhetero/matches", json=req).json()["matches"]
    assert ms and "strain" in ms[0]["summary"]
    s = client.post("/api/mxhetero/stack", json={**req, "index": 0, "distance": 3.3})
    assert s.status_code == 200, s.text
    assert s.json()["natoms"] == ms[0]["n_atoms"]
    r = client.post("/api/mxhetero/inputs", json={**req, "index": 0, "code": "vasp", "task": "relax"})
    assert r.status_code == 200, r.text
    n = names(r.json()["content_b64"])
    assert any("/interface/" in x for x in n) and any("/mxene/" in x for x in n)


def test_openframecat_plan_bundle_and_tables(client, porphine):
    r = client.post("/api/openframecat/plan", json={"structure": porphine, "metals": ["Co", "Ni"]})
    assert r.status_code == 200, r.text
    assert set(r.json()["by_metal"]) == {"Co", "Ni"}
    b = client.post("/api/openframecat/bundle", json={"structure": porphine, "metals": ["Co"], "reactions": ["HER"]})
    assert b.status_code == 200, b.text
    assert b.json()["n"] > 0

    t = client.post("/api/openframecat/table", json={"database": "demo"}).json()
    assert t["synthetic"] and t["rows"] and "U_L_HER" in t["rows"][0]
    empty = client.post("/api/openframecat/table", json={"database": "main"}).json()
    assert empty["rows"] == []


def test_ingest_refuses_unsafe_archives(client):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as t:
        data = b"x"
        info = tarfile.TarInfo("../evil.txt")
        info.size = len(data)
        t.addfile(info, io.BytesIO(data))
    r = client.post("/api/openframecat/ingest", files={"file": ("b.tar.gz", buf.getvalue())})
    assert r.status_code == 400 and "unsafe" in r.json()["detail"]
