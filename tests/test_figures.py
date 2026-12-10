# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Publication figures: readers, physics, styling and export."""

import base64
import io
import math
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient
from PIL import Image

from reticore_studio.app import create_app
from reticore_studio.figures import physics, readers
from reticore_studio.figures.style import JOURNALS, FigureStyle

DATA = Path(__file__).parent / "data" / "figures"


def files(*names):
    return [("files", (n, (DATA / n).read_bytes())) for n in names]


def uploads(*names):
    return [readers.Upload(n, (DATA / n).read_bytes()) for n in names]


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


# ------------------------------------------------------------------ physics


@pytest.mark.parametrize("shape", ["gaussian", "lorentzian"])
def test_broadening_keeps_area_and_fwhm(shape):
    x = np.linspace(-200, 200, 400001)
    y = physics.broaden(x, [0.0], [3.0], 2.0, shape)
    assert np.trapezoid(y, x) == pytest.approx(3.0, rel=5e-3 if shape == "lorentzian" else 1e-6)
    half = x[y >= y.max() / 2]
    assert half[-1] - half[0] == pytest.approx(2.0, abs=2e-3)


def test_uvvis_epsilon_integrates_to_oscillator_strength():
    e = np.linspace(0.5, 8, 200001)
    eps = physics.uvvis([3.0], [0.5], e, fwhm_ev=0.3)
    area_cm = np.trapezoid(eps, e * physics.EV_TO_CM1)
    assert area_cm * 4.319e-9 == pytest.approx(0.5, rel=1e-4)


def test_ir_epsilon_from_km_per_mol():
    nu = np.linspace(500, 3000, 250001)
    eps = physics.ir([1600.0], [100.0], nu, fwhm_cm=8, shape="gaussian")
    assert np.trapezoid(eps, nu) == pytest.approx(100 * 100 / math.log(10), rel=1e-4)


def test_raman_intensity_follows_activity_and_frequency():
    i = physics.raman_intensity([1000, 3000], [1.0, 1.0], laser_nm=532, T=298.15)
    assert i.max() == 1.0 and i[0] > i[1]  # same activity: lower frequency scatters more


def test_ev_nm():
    assert physics.ev_to_nm(physics.nm_to_ev(500.0)) == pytest.approx(500.0)
    assert physics.nm_to_ev(1239.841984) == pytest.approx(1.0)


# ------------------------------------------------------------------ readers


def test_vasprun_dos_bands_convergence():
    r = readers.read_files(uploads("vasprun.xml", "KPOINTS"))
    ds = r["datasets"]
    assert set(ds) == {"dos", "bands", "convergence"}
    assert ds["dos"]["efermi"] == 0.0
    assert set(ds["dos"]["pdos"]) == {"Fe", "N"}
    assert set(ds["dos"]["pdos"]["Fe"]) == {"s", "p", "d"}
    b = ds["bands"]
    assert b["labels"] == ["Γ", "X", "M"]
    assert b["unit"] == "Å⁻¹"
    # 2 pi |(0.5, 0, 0) . b| with b = 1/3 per A
    assert b["ticks"][1] == pytest.approx(2 * math.pi * 0.5 / 3, rel=1e-4)
    gap = readers.band_gap(b["bands"], 0.0)
    assert gap["gap"] == pytest.approx(1.2, abs=1e-3) and gap["direct"]
    c = ds["convergence"]
    assert c["energy"] == [-10.0, -10.2, -10.25]
    assert c["max_force"] == [0.5, 0.1, 0.01]


def test_doscar_needs_poscar_for_elements():
    with_pos = readers.read_files(uploads("DOSCAR", "POSCAR"))["datasets"]["dos"]
    assert with_pos["spin"] and with_pos["efermi"] == -1.0
    assert set(with_pos["pdos"]) == {"Fe", "N"}
    # lm-resolved spin columns are summed into l: d has 5 m components
    d_up = np.array(with_pos["pdos"]["Fe"]["d"][0])
    assert d_up.max() == pytest.approx(5 * 0.2, rel=1e-3)
    alone = readers.read_files(uploads("DOSCAR"))
    assert set(alone["datasets"]["dos"]["pdos"]) == {"atom1", "atom2"}
    assert any("POSCAR" in n for n in alone["notes"])


def test_doscar_column_layouts():
    assert readers._doscar_columns(6, True)[:2] == [("s", 0), ("s", 1)]
    assert readers._doscar_columns(18, True)[8] == ("d", 0)
    assert readers._doscar_columns(9, False)[3] == ("p", 0)
    assert readers._doscar_columns(36, False)[1] == (None, 0)  # noncollinear mx


def test_quantum_espresso_dos_pdos_bands():
    r = readers.read_files(uploads(
        "fen.pdos_tot", "fen.pdos_atm#1(Fe)_wfc#3(d)", "fen.dos", "fen.bands.gnu", "bands.out", "scf.out"))
    ds = r["datasets"]
    assert ds["dos"]["efermi"] == -1.0 and ds["dos"]["spin"]
    assert list(ds["dos"]["pdos"]) == ["Fe"]
    assert ds["bands"]["ticks"] == [0.0, 0.7105, 1.5]
    assert ds["bands"]["efermi"] == -1.0
    assert ds["convergence"]["energy"][0] == pytest.approx(-100.11 * readers.RY_EV)


def test_gaussian_vibrations_and_convergence():
    ds = readers.read_files(uploads("water_freq.log"))["datasets"]
    v = ds["vibrations"]
    assert v["freq"] == [1648.12, 3814.57, 3920.11]
    assert v["ir"][0] == pytest.approx(72.3456)
    assert v["raman"][1] == pytest.approx(105.6789)
    c = ds["convergence"]
    assert len(c["energy"]) == 2
    assert c["max_force"][0] == pytest.approx(0.012 * readers.HA_BOHR_TO_EV_A, rel=1e-4)


def test_orca_vibrations_flag_imaginary_modes():
    v = readers.read_files(uploads("water_orca.out"))["datasets"]["vibrations"]
    assert v["freq"] == [-150.0, 1639.2, 3800.0]
    assert v["imaginary"] == [-150.0]
    assert v["ir"] == [5.0, 63.45, 5.05]
    assert v["raman"] == [0.0, 1.234, 60.0]


def test_outcar_convergence():
    c = readers.read_files(uploads("OUTCAR"))["datasets"]["convergence"]
    assert c["energy"] == [-10.0, -10.2, -10.25]
    assert c["max_force"] == [0.5, 0.1, 0.01]
    assert c["force_threshold"] == pytest.approx(0.02)
    assert c["scf_threshold"] == pytest.approx(1e-6)
    assert c["scf"][-1] == pytest.approx([0.9, 0.1])


def test_points_csv_openframecat_columns():
    text = "framework,site,metal,dG_H,U_L_HER\nA,1,Fe,-0.3,-0.3\nB,2,Co,0.2,-0.2\n"
    d = readers.read_points_csv(text)
    assert d["x_key"] == "dG_H" and d["y_key"] == "U_L_HER"
    assert d["points"][1] == {"x": 0.2, "y": -0.2, "label": "B", "group": "Co"}


def test_nothing_to_plot():
    with pytest.raises(ValueError, match="nothing to plot"):
        readers.read_files([readers.Upload("notes.txt", b"hello")])


# ------------------------------------------------------------------ style


def test_journal_sizes():
    assert FigureStyle(journal="acs", width="double").size_mm()[0] == 177.8
    assert FigureStyle(journal="rsc").size_mm()[0] == 83.0
    assert FigureStyle(journal="elsevier", width="onehalf").size_mm()[0] == 140.0
    assert FigureStyle(journal="nature", width="custom", width_mm=120, height_mm=80).size_mm() == (120.0, 80.0)
    for j in JOURNALS.values():
        assert j["font_size"] >= j["min_font"]


def test_style_warnings():
    assert FigureStyle(journal="nature", font_size=4).warnings()
    assert FigureStyle(journal="acs").warnings() == []
    with pytest.raises(ValueError):
        FigureStyle.from_dict({"journal": "nope"})


# ------------------------------------------------------------------ API


def test_options(client):
    r = client.get("/api/figure/options").json()
    assert {"acs", "rsc", "elsevier", "wiley", "nature"} <= set(r["journals"])
    assert "okabe-ito" in r["palettes"] and r["formats"] == ["svg", "pdf", "png", "tiff"]
    assert set(r["kinds"]) == {"dos", "bands", "vibrations", "uvvis", "fed", "convergence", "volcano"}


def _render(client, kind, data, fmt="svg", **kw):
    r = client.post("/api/figure/render", json={"kind": kind, "data": data, "format": fmt, **kw})
    assert r.status_code == 200, r.text
    j = r.json()
    return j, base64.b64decode(j["content_b64"])


def test_read_and_render_every_dataset(client):
    sets = [("vasprun.xml", "KPOINTS"), ("DOSCAR", "POSCAR"), ("water_freq.log",), ("water_orca.out",), ("OUTCAR",),
            ("fen.pdos_tot", "fen.pdos_atm#1(Fe)_wfc#3(d)", "fen.dos", "fen.bands.gnu", "bands.out", "scf.out")]
    seen = set()
    for s in sets:
        r = client.post("/api/figure/read", files=files(*s))
        assert r.status_code == 200, r.text
        for kind, data in r.json()["datasets"].items():
            j, body = _render(client, kind, data)
            assert body.lstrip().startswith(b"<?xml") and b"<svg" in body
            seen.add(kind)
    assert seen == {"dos", "bands", "vibrations", "convergence"}


def test_dos_default_projections(client):
    d = client.post("/api/figure/read", files=files("DOSCAR", "POSCAR")).json()["datasets"]["dos"]
    assert "Fe:d" in d["default_projections"]


def test_export_formats(client):
    ex = {"excitations": [{"energy_ev": 3.0, "f_osc": 0.4}, {"energy_ev": 4.2, "f_osc": 0.1}]}
    _, pdf = _render(client, "uvvis", ex, "pdf")
    assert pdf.startswith(b"%PDF")
    j, png = _render(client, "uvvis", ex, "png", style={"journal": "acs", "dpi": 600})
    im = Image.open(io.BytesIO(png))
    assert abs(im.width - round(84.6 / 25.4 * 600)) <= 2
    j, tif = _render(client, "uvvis", ex, "tiff", name="spec")
    assert j["filename"] == "spec.tif"
    im = Image.open(io.BytesIO(tif))
    assert im.mode == "RGB" and im.info["compression"] == "tiff_lzw"
    assert round(im.info["dpi"][0]) == 600
    j, svg = _render(client, "uvvis", ex, "svg")
    assert b"<text" in svg  # text stays editable
    j, csv = _render(client, "uvvis", ex, "csv")
    assert csv.splitlines()[0].startswith(b"Wavelength (nm)")
    assert any("FWHM" in n for n in j["notes"])


def test_vibrations_options(client):
    data = client.post("/api/figure/read", files=files("water_orca.out")).json()["datasets"]["vibrations"]
    j, _ = _render(client, "vibrations", data, options={"mode": "raman", "fwhm": 12})
    assert any("imaginary" in n for n in j["notes"])
    _render(client, "vibrations", data, options={"ir_y": "epsilon", "shape": "gaussian", "scale": 0.965})
    _render(client, "vibrations", data, options={"ir_y": "transmittance"})


def test_bands_and_dos_options(client):
    ds = client.post("/api/figure/read", files=files("vasprun.xml", "KPOINTS")).json()["datasets"]
    j, _ = _render(client, "bands", ds["bands"], options={"efermi": 0.1, "tick_labels": ["G", "X", "M"]})
    assert any("1.200 eV (direct)" in n for n in j["notes"])
    _render(client, "dos", ds["dos"], options={"orientation": "vertical", "projections": ["Fe:d", "N:p"],
                                               "labels": {"Fe:d": "Fe 3d"}, "smear_fwhm": 0.2})
    _render(client, "dos", ds["dos"], style={"journal": "nature", "palette": "grey", "width": "double"})


def test_fed_figure(client):
    req = {"pathway": "HER", "energies": {"*": -100.0, "*H": -103.7}, "gas": {"H2": -6.77}}
    fed = client.post("/api/figure/fed", json=req).json()
    assert [d["label"] for d in fed["diagrams"]][0] == "U = 0 V"
    assert len(fed["diagrams"]) == 2
    at_ul = fed["diagrams"][1]["steps"]
    assert max(b - a for (_, a), (_, b) in zip(at_ul, at_ul[1:])) <= 1e-9  # all downhill at U_L
    j, _ = _render(client, "fed", fed, options={"state_labels": ["*", "*H", "* + 1/2 H2"]})
    assert any("RHE" in n for n in j["notes"])


def test_volcano_and_convergence(client):
    pts = [{"x": x, "y": -abs(x), "group": g} for x, g in [(-0.4, "Fe"), (-0.1, "Co"), (0.2, "Co"), (0.5, "Ni")]]
    j, _ = _render(client, "volcano", {"points": pts, "x_key": "dG_H", "y_key": "U_L_HER"})
    assert any("HER volcano" in n for n in j["notes"])
    j, _ = _render(client, "volcano", {"points": pts}, options={"line": "fit"})
    assert any("apex" in n for n in j["notes"])
    conv = client.post("/api/figure/read", files=files("OUTCAR")).json()["datasets"]["convergence"]
    _render(client, "convergence", conv, options={"scf_step": "all", "energy_unit": "eV"})


def test_bad_requests(client):
    r = client.post("/api/figure/render", json={"kind": "nope", "data": {}})
    assert r.status_code == 400
    r = client.post("/api/figure/read", files=[("files", ("x.txt", b"hi"))])
    assert r.status_code == 400 and "nothing to plot" in r.json()["detail"]
