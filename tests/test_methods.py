# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Methods paragraph writer: file readers, paragraph, references and the API."""

import json
import re
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from reticore_studio.app import create_app
from reticore_studio.methods import detect_files, write_methods
from reticore_studio.methods import references as refs
from reticore_studio.methods.writer import FUNCTIONAL_TEXT, DISPERSION_TEXT, PSEUDO_KIND, PSEUDO_LIB, SOLVATION_TEXT, sci

DATA = Path(__file__).parent / "data" / "methods"


def read(*names, hints=None):
    return detect_files({n: (DATA / n).read_text(encoding="utf-8") for n in names}, hints)["settings"]


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


# ------------------------------------------------------------------ library


def test_library_is_complete():
    assert refs.check_library() == []
    lib = refs.library()
    assert len([k for k, v in lib.items() if v["type"] == "article"]) == 73
    dois = [v["doi"].lower() for v in lib.values() if v.get("doi")]
    assert len(dois) == len(set(dois)), "a DOI is listed twice"


def test_every_cited_key_exists():
    tables = [FUNCTIONAL_TEXT, DISPERSION_TEXT, PSEUDO_KIND, PSEUDO_LIB, SOLVATION_TEXT]
    keys = {k for t in tables for _, ks in t.values() for k in ks}
    src = (Path(refs.__file__).parent / "writer.py").read_text(encoding="utf-8")
    keys |= set(re.findall(r"'([a-z]+\d{4}[a-z0-9]*)'", src)) | set(re.findall(r'"([a-z]+\d{4}[a-z0-9]*)"', src))
    missing = sorted(k for k in keys if k not in refs.library())
    assert missing == []


def test_studio_reference_uses_concept_doi():
    r = refs.get("ullah2026studio")
    assert r["doi"] == "10.5281/zenodo.24967542"
    assert "Reticore Studio" in r["title"]


def test_known_dois():
    # spot checks against the Crossref records the library was built from
    assert refs.get("perdew1996pbe")["doi"] == "10.1103/PhysRevLett.77.3865"
    assert refs.get("grimme2011d3bj")["pages"] == "1456-1465"
    assert refs.get("kresse1999paw")["volume"] == "59"
    assert refs.get("weigend2005def2")["year"] == 2005


def test_bibtex_and_ris():
    bib = refs.export(["perdew1996pbe", "ullah2026studio"], "bib", {"ullah2026studio": "0.2.0"})
    assert "@article{perdew1996pbe," in bib and "pages     = {3865--3868}" in bib
    assert "@software{ullah2026studio," in bib and "version   = {0.2.0}" in bib
    assert bib.count("{") == bib.count("}")
    ris = refs.export(["perdew1996pbe"], "ris")
    assert ris.startswith("TY  - JOUR") and "DO  - 10.1103/PhysRevLett.77.3865" in ris and ris.rstrip().endswith("ER  -")
    assert refs.short_label("perdew1996pbe") == "Perdew et al., 1996"
    assert refs.short_label("vandevondele2007molopt") == "VandeVondele and Hutter, 2007"


def test_sci():
    assert sci(1e-5) == "10⁻⁵"
    assert sci(2e-6) == "2 × 10⁻⁶"
    assert sci(0.03) == "0.03"


# ------------------------------------------------------------------ readers


def test_vasp_inputs():
    s = read("INCAR", "KPOINTS", "POTCAR", "POSCAR")
    assert s["program"] == "vasp" and s["functional"] == "PBE"
    assert s["cutoff_ev"] == 520 and s["dispersion"] == "D3(0)"
    assert s["kpoints"] == [4, 4, 1] and s["kscheme"] == "Monkhorst-Pack"
    assert s["smearing"] == "mp" and s["sigma_ev"] == 0.1
    assert s["hubbard"] == {"Fe": 4.0}
    assert s["solvation"] == "VASPsol" and s["epsilon"] == 78.4
    assert s["tasks"] == ["opt"] and s["force_conv"] == "0.02 eV/Å"
    assert s["potcar"][0] == "PAW_PBE Fe_pv 02Aug2007"


def test_qe_output():
    s = read("qe_relax.out")
    assert s["program"] == "qe" and s["version"] == "7.2" and s["functional"] == "PBE"
    assert s["cutoff_ry"] == 45 and s["rho_cutoff_ry"] == 360
    assert s["pseudo_lib"] == "GBRV, pslibrary" and s["pseudo"] == "USPP, PAW"
    assert s["smearing"] == "gaussian" and s["sigma_ry"] == 0.01


def test_cp2k_input_and_output():
    s = read("cp2k.inp", "cp2k.out")
    assert s["version"] == "2024.1" and s["functional"] == "PBE"
    assert s["basis"] == "DZVP-MOLOPT-SR-GTH" and s["pseudo"] == "GTH"
    assert s["dispersion"] == "D3(0)" and s["kpoints"] == [2, 2, 2]
    assert s["tasks"] == ["cellopt"]


def test_orca_output():
    s = read("orca_tddft.out")
    assert s["version"] == "5.0.4" and s["functional"] == "B3LYP" and s["basis"] == "def2-TZVP"
    assert s["dispersion"] == "D3(BJ)" and s["ri"] == "RIJCOSX" and s["aux_basis"] == "def2/J"
    assert s["solvation"] == "CPCM" and s["solvent"] == "Water"
    assert set(s["tasks"]) == {"opt", "freq", "tddft"} and s["nroots"] == 5 and s["tda"] is True
    assert (s["charge"], s["multiplicity"]) == (0, 1)


def test_gaussian_output_wrapped_route():
    s = read("g16_smd.log")
    assert s["version"] == "16 Revision C.01"
    assert s["functional"] == "PBE0" and s["basis"] == "def2SVP" and s["dispersion"] == "D3(BJ)"
    assert s["solvation"] == "SMD" and s["solvent"] == "Acetonitrile"  # the route wraps inside "Solvent=..."
    assert (s["charge"], s["multiplicity"]) == (1, 2) and s["spin"]
    assert s["grid"] == "UltraFine"


def test_gamess_output():
    s = read("gamess.out")
    assert s["functional"] == "PBE0" and s["basis"] == "6-31G(d)"
    assert s["dispersion"] == "D3(0)" and s["solvation"] == "PCM"
    assert s["multiplicity"] == 3 and s["tasks"] == ["opt"]


# ------------------------------------------------------------------ paragraph


def test_vasp_paragraph_numeric():
    r = write_methods(read("INCAR", "KPOINTS", "POTCAR", "POSCAR"), studio_version="0.2.0")
    t = r["text"]
    assert t.startswith("Spin-polarised periodic density functional theory (DFT) calculations were carried out with the Vienna Ab initio Simulation Package (VASP) [1, 2].")
    assert "520 eV" in t and "4 × 4 × 1 Monkhorst–Pack k-point grid" in t and "10⁻⁶ eV" in t and "0.02 eV Å⁻¹" in t
    keys = [x["key"] for x in r["references"]]
    assert keys[:2] == ["kresse1996prb", "kresse1996cms"]
    for k in ("blochl1994paw", "kresse1999paw", "perdew1996pbe", "grimme2010d3", "dudarev1998ldau",
              "monkhorst1976kpoints", "methfessel1989smearing", "mathew2014vaspsol", "ullah2026studio"):
        assert k in keys
    assert "grimme2011d3bj" not in keys  # zero damping only
    # every number in the text points at a reference that exists
    nums = {int(n) for grp in re.findall(r"\[([\d,\s–]+)\]", t) for n in re.findall(r"\d+", grp)}
    assert nums <= set(range(1, len(keys) + 1))
    assert any("version 0.2.0" in x["text"] for x in r["references"] if x["key"] == "ullah2026studio")


def test_styles():
    s = read("orca_tddft.out")
    ay = write_methods(s, style="authoryear")["text"]
    assert "(Neese, 2022)" in ay and "(Grimme et al., 2010; Grimme et al., 2011)" in ay
    tex = write_methods(s, style="latex")["text"]
    assert "~\\cite{neese2022orca5}" in tex and "\\cite{bauernschmitt1996tddft}" in tex
    # Two papers by the same authors in the same year get a and b
    v = write_methods(read("INCAR"), style="authoryear")["text"]
    assert "(Kresse and Furthmüller, 1996a; Kresse and Furthmüller, 1996b)" in v


def test_latex_is_safe():
    tex = write_methods(read("INCAR", "KPOINTS", "POTCAR", "POSCAR"), style="latex")["text"]
    assert "$10^{-6}$" in tex and "\\AA$^{-1}$" in tex and "Fe\\_pv" in tex and "$U_\\mathrm{eff}$" in tex
    assert "⁻" not in tex and "×" not in tex


def test_orca_version_picks_the_right_paper():
    s = read("orca_tddft.out")
    for ver, key in (("6.0.1", "neese2025orca6"), ("5.0.4", "neese2022orca5"), ("4.2.1", "neese2012orca")):
        keys = [x["key"] for x in write_methods({**s, "version": ver})["references"]]
        assert keys[0] == key


def test_self_dispersion_functional_is_not_double_counted():
    r = write_methods({"program": "orca", "functional": "ωB97X-D3", "dispersion": "D3(BJ)", "basis": "def2-TZVP"})
    keys = [x["key"] for x in r["references"]]
    assert "lin2013wb97xd3" in keys and "grimme2011d3bj" not in keys


def test_unknown_items_are_flagged_not_invented():
    r = write_methods({"program": "orca", "functional": "MN15", "basis": "pcseg-1", "dispersion": "XDM"}, studio=False)
    assert "MN15" in r["text"] and len(r["references"]) == 1  # only the ORCA paper
    joined = " ".join(r["missing"])
    assert "MN15" in joined and "pcseg-1" in joined and "XDM" in joined


def test_heavy_elements_get_ecp_sentence():
    r = write_methods({"program": "orca", "functional": "PBE0", "basis": "def2-SVP", "elements": ["Pd", "Cl", "I"]})
    assert "Effective core potentials were used for Pd and I" in r["text"]
    assert "andrae1990ecp" in [x["key"] for x in r["references"]]
    assert any("I" in m and "effective core potential" in m for m in r["missing"])


def test_studio_inputs_for_every_program(client):
    por = client.get("/api/example/porphine").json()
    st = {k: por[k] for k in ("name", "symbols", "positions", "cell", "pbc")}
    box = client.post("/api/edit", json={"structure": st, "op": "set_cell", "args": {"cell": [20, 20, 15, 90, 90, 90]}}).json()
    pst = {k: box[k] for k in ("name", "symbols", "positions", "cell", "pbc")}
    for prog in ("vasp", "qe", "cp2k", "orca", "gaussian", "gamess"):
        s = pst if prog in ("vasp", "qe", "cp2k") else st
        opts = {"basis": "def2-SVP"} if prog == "gamess" else {}
        files = client.post("/api/inputs", json={"structure": s, "program": prog, "options": opts}).json()["files"]
        hints = {"basis": "def2-SVP"} if prog == "gamess" else {}
        found = client.post("/api/methods/read-text", json={"files": files, "hints": hints}).json()
        assert found["settings"]["program"] == prog, prog
        out = client.post("/api/methods/write", json={"settings": found["settings"]}).json()
        assert "Reticore Studio" in out["text"] and out["references"][-1]["key"] == "ullah2026studio"
        assert out["bibtex"].count("@") == len(out["references"])
        if prog in ("orca", "gaussian", "gamess"):
            assert "def2-SVP basis set" in out["text"], prog


def test_api_upload(client):
    files = [("files", (n, (DATA / n).read_bytes())) for n in ("INCAR", "KPOINTS", "POTCAR", "POSCAR")]
    r = client.post("/api/methods/read", files=files)
    assert r.status_code == 200, r.text
    assert r.json()["files"]["INCAR"] == "incar"
    w = client.post("/api/methods/write", json={"settings": r.json()["settings"], "style": "latex", "ase": True})
    assert w.status_code == 200
    assert "larsen2017ase" in [x["key"] for x in w.json()["references"]]
    bad = client.post("/api/methods/read", files=[("files", ("notes.txt", b"hello"))])
    assert bad.status_code == 400
    assert client.post("/api/methods/write", json={"settings": {}, "style": "apa"}).status_code == 400
    lib = client.get("/api/methods/library").json()["references"]
    assert len(lib) == len(refs.library())


def test_library_json_is_valid_utf8():
    raw = (Path(refs.__file__).parent / "references.json").read_text(encoding="utf-8")
    doc = json.loads(raw)
    assert "Crossref" in doc["_about"]
