# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The Databases tab: PubChem, Materials Project and COD (network replaced)."""

import json
import os
import urllib.parse

import pytest
from fastapi.testclient import TestClient

from reticore_studio import structure_search as ss
from reticore_studio.app import create_app

WATER_SDF = b"""962
  -OEChem-12092612003D

  3  2  0     0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.2774    0.8929    0.2544 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.6068   -0.2383   -0.7169 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  1  0  0  0  0
M  END
$$$$
"""

NACL_CIF = b"""data_1000041
_cell_length_a 5.62
_cell_length_b 5.62
_cell_length_c 5.62
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F m -3 m'
_symmetry_Int_Tables_number 225
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0 0 0
Cl1 Cl 0.5 0.5 0.5
"""

PROPS = {"PropertyTable": {"Properties": [{
    "CID": 962, "MolecularFormula": "H2O", "MolecularWeight": "18.015", "SMILES": "O",
    "InChIKey": "XLYOFNOQVPJJNP-UHFFFAOYSA-N", "IUPACName": "oxidane", "Title": "Water"}]}}

MP_SUMMARY = {"data": [{
    "material_id": "mp-2657", "formula_pretty": "TiO2", "nsites": 6, "band_gap": 1.78,
    "energy_above_hull": 0.0, "is_stable": True,
    "symmetry": {"symbol": "P4_2/mnm", "number": 136, "crystal_system": "Tetragonal"}}]}

MP_STRUCT = {"data": [{"material_id": "mp-2657", "structure": {
    "@module": "pymatgen.core.structure", "@class": "Structure", "charge": 0,
    "lattice": {"matrix": [[4.65, 0, 0], [0, 4.65, 0], [0, 0, 2.97]]},
    "sites": [
        {"species": [{"element": "Ti", "occu": 1}], "abc": [0, 0, 0], "xyz": [0, 0, 0], "label": "Ti"},
        {"species": [{"element": "Ti", "occu": 1}], "abc": [.5, .5, .5], "xyz": [2.325, 2.325, 1.485], "label": "Ti"},
        {"species": [{"element": "O", "occu": 1}], "abc": [.3, .3, 0], "xyz": [1.395, 1.395, 0], "label": "O"},
        {"species": [{"element": "O", "occu": 1}], "abc": [.7, .7, 0], "xyz": [3.255, 3.255, 0], "label": "O"},
        {"species": [{"element": "O", "occu": 1}], "abc": [.2, .8, .5], "xyz": [0.93, 3.72, 1.485], "label": "O"},
        {"species": [{"element": "O", "occu": 1}], "abc": [.8, .2, .5], "xyz": [3.72, 0.93, 1.485], "label": "O"},
    ]}}]}

COD_ROWS = [{"file": "1000041", "a": "5.620", "b": "5.620", "c": "5.620", "alpha": "90", "beta": "90",
             "gamma": "90", "sg": "F m -3 m", "formula": "- Cl Na -", "mineral": "Halite",
             "chemname": "Sodium chloride", "journal": "Acta Cryst.", "year": "1998", "title": "Rock salt"}]


class FakeKeychain(ss.Keychain):
    def __init__(self):
        super().__init__(enabled=False)
        self.box = {}
        self._kr = self
        self.reason = ""

    # minimal keyring backend
    def get_password(self, service, name):
        return self.box.get((service, name))

    def set_password(self, service, name, value):
        self.box[(service, name)] = value

    def delete_password(self, service, name):
        self.box.pop((service, name), None)


@pytest.fixture()
def net(monkeypatch, tmp_path):
    calls = []

    def fake(url, headers=None, data=None):
        calls.append((url, headers or {}, data))
        u = urllib.parse.urlsplit(url)
        if u.netloc == "pubchem.ncbi.nlm.nih.gov":
            if "/record/SDF" in url:
                return WATER_SDF
            if "/synonyms/" in url:
                return json.dumps({"InformationList": {"Information": [
                    {"CID": 962, "Synonym": ["water", "7732-18-5", "1234-56-7"]}]}}).encode()
            if "/name/nothing" in url:
                raise LookupError(404, "PUGREST.NotFound")
            return json.dumps(PROPS).encode()
        if u.netloc == "api.materialsproject.org":
            if headers.get("X-API-KEY") != "a" * 32:
                raise LookupError(401, "bad key")
            q = urllib.parse.parse_qs(u.query)
            return json.dumps(MP_STRUCT if "structure" in q["_fields"][0] else MP_SUMMARY).encode()
        if u.netloc == "www.crystallography.net":
            return NACL_CIF if url.endswith(".cif") else json.dumps(COD_ROWS).encode()
        raise AssertionError(url)

    monkeypatch.setattr(ss, "http_get", fake)
    monkeypatch.setattr(ss, "make_keychain", FakeKeychain)
    monkeypatch.delenv("MP_API_KEY", raising=False)
    monkeypatch.delenv("PMG_MAPI_KEY", raising=False)
    monkeypatch.setenv("RETICORE_STUDIO_DATA", str(tmp_path))
    return calls


@pytest.fixture()
def client(net):
    return TestClient(create_app())


def test_info(client):
    d = client.get("/api/structures/info").json()
    assert set(d["sources"]) == {"pubchem", "mp", "cod"}
    assert d["mp_key"] == ""
    assert d["scifinder_url"] == "https://scifinder-n.cas.org/"


@pytest.mark.parametrize("query, part", [
    ("water", "/compound/name/water/"),
    ("7732-18-5", "/compound/name/7732-18-5/"),
    ("CID 962", "/compound/cid/962/"),
    ("962", "/compound/cid/962/"),
    ("C8H10N4O2", "/compound/fastformula/C8H10N4O2/"),
    ("c1ccccc1", "/compound/smiles/"),
    ("smiles: CCO", "/compound/smiles/"),
])
def test_pubchem_query_kinds(client, net, query, part):
    r = client.post("/api/structures/search", json={"source": "pubchem", "query": query})
    assert r.status_code == 200, r.text
    assert part in net[-1][0]
    row = r.json()["results"][0]
    assert row["title"] == "Water" and row["formula"] == "H2O"
    assert row["meta"]["smiles"] == "O"


def test_pubchem_not_found(client):
    r = client.post("/api/structures/search", json={"source": "pubchem", "query": "nothing at all"})
    assert r.status_code == 200 and r.json()["results"] == []


def test_pubchem_fetch_with_cas(client):
    vm = client.post("/api/structures/fetch", json={"source": "pubchem", "id": "962"}).json()
    assert vm["natoms"] == 3 and vm["formula"] == "H2O"
    assert vm["origin"]["cas"] == "7732-18-5"     # the invalid-checksum synonym is skipped
    assert vm["notes"] == []


def test_mp_needs_key_and_keeps_it_out_of_the_page(client, net):
    r = client.post("/api/structures/search", json={"source": "mp", "query": "TiO2"})
    assert r.status_code == 400 and "API key" in r.json()["detail"]
    assert client.post("/api/structures/mp-key", json={"key": "short"}).status_code == 400
    r = client.post("/api/structures/mp-key", json={"key": "a" * 32, "remember": True}).json()
    assert r == {"mp_key": "keychain", "in_keychain": True}
    info = client.get("/api/structures/info").text
    assert "a" * 32 not in info
    rows = client.post("/api/structures/search", json={"source": "mp", "query": "TiO2"}).json()["results"]
    assert rows[0]["id"] == "mp-2657" and "P4_2/mnm" in rows[0]["title"]
    assert "formula=TiO2" in net[-1][0]
    client.post("/api/structures/search", json={"source": "mp", "query": "Fe-O"})
    assert "chemsys=Fe-O" in net[-1][0]
    vm = client.post("/api/structures/fetch", json={"source": "mp", "id": "mp-2657"}).json()
    assert vm["natoms"] == 6 and all(vm["pbc"]) and vm["cell"][2][2] == pytest.approx(2.97)
    assert client.delete("/api/structures/mp-key").json() == {"mp_key": ""}


def test_mp_bad_key(client):
    client.post("/api/structures/mp-key", json={"key": "b" * 32, "remember": False})
    r = client.post("/api/structures/search", json={"source": "mp", "query": "TiO2"})
    assert r.status_code == 401 and "did not accept" in r.json()["detail"]


def test_mp_key_from_environment(client, monkeypatch):
    monkeypatch.setenv("MP_API_KEY", "a" * 32)
    assert client.get("/api/structures/info").json()["mp_key"] == "environment"
    assert client.post("/api/structures/search", json={"source": "mp", "query": "mp-2657"}).status_code == 200


@pytest.mark.parametrize("query, param", [
    ("1000041", "id=1000041"), ("NaCl", "formula=Cl+Na"), ("C6 H6", "formula=C6+H6"), ("halite", "text=halite"),
])
def test_cod(client, net, query, param):
    rows = client.post("/api/structures/search", json={"source": "cod", "query": query}).json()["results"]
    assert param in net[-1][0]
    assert rows[0]["id"] == "1000041" and rows[0]["title"].startswith("Halite")


def test_cod_fetch(client):
    vm = client.post("/api/structures/fetch", json={"source": "cod", "id": "1000041"}).json()
    assert vm["formula"] == "ClNa" and all(vm["pbc"])


def test_bad_ids(client):
    assert client.post("/api/structures/fetch", json={"source": "cod", "id": "../x"}).status_code == 400
    assert client.post("/api/structures/fetch", json={"source": "pubchem", "id": "1/2"}).status_code == 400
    assert client.post("/api/structures/search", json={"source": "x", "query": "y"}).status_code == 400


def test_offline(client, monkeypatch):
    def down(url, headers=None, data=None):
        raise ConnectionError("Could not reach pubchem.ncbi.nlm.nih.gov: no route")
    monkeypatch.setattr(ss, "http_get", down)
    r = client.post("/api/structures/search", json={"source": "pubchem", "query": "water"})
    assert r.status_code == 502 and "internet" in r.json()["detail"]


def test_scifinder_setting(client, tmp_path):
    assert client.post("/api/structures/settings", json={"scifinder_url": "http://x.org"}).status_code == 400
    url = "https://scifinder-n-cas-org.proxy.example.edu/"
    assert client.post("/api/structures/settings", json={"scifinder_url": url}).json()["scifinder_url"] == url
    assert client.get("/api/structures/info").json()["scifinder_url"] == url
    assert os.path.exists(tmp_path / "structure-search.json")


def test_no_key_in_settings_file(client, tmp_path):
    client.post("/api/structures/mp-key", json={"key": "a" * 32, "remember": True})
    client.post("/api/structures/settings", json={"scifinder_url": "https://scifinder-n.cas.org/"})
    for p in tmp_path.rglob("*"):
        if p.is_file():
            assert "a" * 32 not in p.read_text(errors="ignore")


def test_plaintext_keyring_refused():
    from keyring.backends import fail

    class PlaintextKeyring:  # keyrings.alt.file.PlaintextKeyring, by name
        pass

    assert not ss.Keychain._is_safe(PlaintextKeyring(), fail)
    assert not ss.Keychain._is_safe(fail.Keyring(), fail)
