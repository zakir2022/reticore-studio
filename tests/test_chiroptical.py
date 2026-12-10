# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Circular dichroism and optical rotation: parsers, curves and the API.

The output snippets below copy the layout of real ORCA 5, ORCA 6 and
Gaussian 16 outputs; the numbers in them are made up for the tests.
"""

import numpy as np
import pytest
from fastapi.testclient import TestClient

from reticore_studio import chiroptical as X
from reticore_studio.app import create_app

ORCA6 = """
                                    O   R   C   A
-------------------------------------------------------------------------------------------
                     CD SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS
-------------------------------------------------------------------------------------------
     Transition      Energy     Energy  Wavelength    R        MX        MY        MZ
                      (eV)      (cm-1)    (nm)   (1e40*cgs)   (au)      (au)      (au)
-------------------------------------------------------------------------------------------
  0-1A  ->  1-1A    4.278277   34506.3   289.8    9.10000   0.00000   0.00000   0.00000
  0-1A  ->  2-1A    6.103487   49227.6   203.1  -30.00000   0.00000   0.00000   0.00000

-------------------------------------------------------------------------------------------
                     CD SPECTRUM VIA TRANSITION VELOCITY DIPOLE MOMENTS
-------------------------------------------------------------------------------------------
     Transition      Energy     Energy  Wavelength    R        MX        MY        MZ
                      (eV)      (cm-1)    (nm)   (1e40*cgs)   (au)      (au)      (au)
-------------------------------------------------------------------------------------------
  0-1A  ->  1-1A    4.278277   34506.3   289.8    8.50000   0.00000   0.00000   0.00000
  0-1A  ->  2-1A    6.103487   49227.6   203.1  -28.00000   0.00000   0.00000   0.00000

FINAL SINGLE POINT ENERGY      -386.123456789
                             ****ORCA TERMINATED NORMALLY****
"""

ORCA5 = """
                             CD SPECTRUM
-------------------------------------------------------------------
State  Energy     Wavelength     R         MX        MY        MZ
       (cm-1)       (nm)     (1e40*cgs)   (au)      (au)      (au)
-------------------------------------------------------------------
   1   43166.7    231.7      5.00000  -0.00000   0.00000   0.00002
   2   46230.3    216.3     -7.00000   0.00000  -0.00000  -0.00002

"""

GAUSSIAN = """
 Rotatory Strengths (R) in cgs (10**-40 erg-esu-cm/Gauss)
       state          XX          YY          ZZ    R(velocity)    E-M Angle
         1        -0.1000      0.2000     -0.3000     12.3400       80.00
         2         0.0000     -0.0000      0.0000     -4.5600       95.00
 1/2[<0|r|b>*<b|rxdel|0> + (<0|rxdel|b>*<b|r|0>)*]
 Rotatory Strengths (R) in cgs (10**-40 erg-esu-cm/Gauss)
       state          XX          YY          ZZ     R(length)
         1        -0.0000     -0.0000      0.0000     11.0000
         2         0.0000     -0.0000     -0.0000     -4.0000

 Excited State   1:      Singlet-A      4.2000 eV  295.20 nm  f=0.0012  <S**2>=0.000
 Excited State   2:      Singlet-A      5.9000 eV  210.14 nm  f=0.0500  <S**2>=0.000
"""

ORCA_VCD = """
------------------------
VCD SPECTRUM CALCULATION
------------------------
Calculating the atomic axial tensor (analytic) ... done ( 0.151 sec)
---------------------------------
 Mode   Freq    VCD-Intensity
       (1/cm) (1E-44*esu^2*cm^2)
---------------------------------
    6     0.0          0.00
    7  1100.0         30.00
    8  1450.0        -20.00

"""

GAUSSIAN_VCD = """
                      1                      2                      3
                      A                      A                      A
 Frequencies --   1100.0000              1300.0000              1450.0000
 Red. masses --      1.0000                 1.0000                 1.0000
 Frc consts  --      1.0000                 1.0000                 1.0000
 IR Inten    --     10.0000                20.0000                30.0000
 Dip. str.   --      1.0000                 1.0000                 1.0000
 Rot. str.   --     30.0000                 5.0000               -20.0000
"""

OPTROT = """
 [Alpha] ( 5893.0 A) =       -12.34 deg.
"""


def test_orca6_prefers_velocity_gauge():
    r = X.read_ecd(ORCA6)
    assert r["program"] == "ORCA" and r["gauge"] == "velocity"
    t = r["transitions"]
    assert [x["R"] for x in t] == [8.5, -28.0]
    assert t[0]["energy_ev"] == pytest.approx(4.278277)
    assert t[0]["wavelength"] == pytest.approx(289.8)


def test_orca5_layout():
    r = X.read_ecd(ORCA5)
    assert [x["R"] for x in r["transitions"]] == [5.0, -7.0]
    assert r["transitions"][0]["energy_ev"] == pytest.approx(43166.7 / 8065.544)


def test_gaussian_ecd():
    r = X.read_ecd(GAUSSIAN)
    assert r["program"] == "Gaussian" and r["gauge"] == "velocity"
    assert [x["R"] for x in r["transitions"]] == [12.34, -4.56]
    assert r["transitions"][1]["f"] == 0.05


def test_vcd_parsers():
    o = X.read_vcd(ORCA_VCD)
    assert o["program"] == "ORCA" and [m["R"] for m in o["modes"]] == [30.0, -20.0]
    g = X.read_vcd(GAUSSIAN_VCD)
    assert g["program"] == "Gaussian" and [m["freq"] for m in g["modes"]] == [1100.0, 1300.0, 1450.0]
    assert [m["R"] for m in g["modes"]] == [30.0, 5.0, -20.0]


def test_optrot():
    assert X.read_optrot(OPTROT) == [{"wavelength": pytest.approx(589.3), "alpha": -12.34}]


def test_table():
    t = X.read_ecd_table("# E = -386.5 Eh\n# eV R f\n4.2 10.0 0.001\n300 -5\n")
    assert t["energy"] == -386.5
    assert t["transitions"][0]["R"] == 10.0 and t["transitions"][0]["f"] == 0.001
    assert t["transitions"][1]["energy_ev"] == pytest.approx(X.EV_NM / 300)


def test_ecd_curve_sign_area_and_mirror():
    tr = [{"energy_ev": 5.0, "R": 10.0}]
    x = np.linspace(150, 400, 4000)
    y = X.ecd_curve(tr, x, sigma_ev=0.3)
    assert y.max() > 0 and abs(y.min()) < 1e-9
    peak = x[np.argmax(y)]
    assert peak == pytest.approx(X.EV_NM / 5.0, abs=0.5)
    # the Stephens-Harada band integrates to R: R = 2.296e-39 * int(De/E dE)
    E = np.linspace(3.0, 7.0, 20001)
    yE = X.ecd_curve(tr, X.EV_NM / E, sigma_ev=0.3)
    trapz = getattr(np, "trapezoid", None) or np.trapz
    area = trapz(yE / E, E) * 2.296e-39
    assert area == pytest.approx(10.0e-40, rel=1e-3)
    # the enantiomer: every R negated gives the negated curve
    assert np.allclose(X.ecd_curve([{"energy_ev": 5.0, "R": -10.0}], x), -y)


def test_vcd_curve_and_average():
    v = np.linspace(1000, 1600, 3001)
    y = X.vcd_curve([{"freq": 1100.0, "R": 30.0}, {"freq": 1450.0, "R": -20.0}], v, gamma=6)
    assert y[np.argmin(abs(v - 1100))] > 0 and y[np.argmin(abs(v - 1450))] < 0
    scaled = X.vcd_curve([{"freq": 1100.0, "R": 30.0}], v, gamma=6, scale=0.98)
    assert v[np.argmax(scaled)] == pytest.approx(1078.0, abs=0.5)
    a = X.average([np.ones(3), 3 * np.ones(3)], [3, 1])
    assert np.allclose(a, 1.5)


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def test_api_qm_read_and_spectrum(client):
    r = client.post("/api/conformers/qm-read", files=[
        ("files", ("conf_01.out", ORCA6.encode())),
        ("files", ("conf_02.txt", b"# E = -386.12 Eh\n4.3 -6.0 0.001\n")),
    ]).json()["results"]
    assert r[0]["chiro"]["ecd"]["gauge"] == "velocity" and r[0]["energy"] == pytest.approx(-386.123456789)
    assert r[1]["program"] == "table" and r[1]["energy"] == -386.12
    items = [{"id": "conf_01", "weight": 0.7, "data": r[0]["chiro"]["ecd"]["transitions"]},
             {"id": "conf_02", "weight": 0.3, "data": r[1]["chiro"]["ecd"]["transitions"]}]
    s = client.post("/api/conformers/spectrum", json={"kind": "ecd", "items": items, "xmin": 180, "xmax": 400}).json()
    assert len(s["x"]) == len(s["average"]) == len(s["mirror"])
    assert np.allclose(s["mirror"], -np.array(s["average"]))
    assert [c["weight"] for c in s["conformers"]] == pytest.approx([0.7, 0.3])
    y = 0.7 * np.array(s["conformers"][0]["y"]) + 0.3 * np.array(s["conformers"][1]["y"])
    assert np.allclose(y, s["average"], atol=1e-4)
    assert client.post("/api/conformers/spectrum", json={"kind": "ecd", "items": []}).status_code == 400


def test_api_writes_chiroptical_jobs(client):
    import base64
    import io
    import zipfile

    res = client.post("/api/conformers/search", json={"smiles": "C[C@H](O)CC", "n_conf": 10}).json()
    confs = [{"id": c["id"], "positions": c["positions"]} for c in res["conformers"]][:2]

    def files(program, options):
        z = client.post("/api/conformers/qm", json={"name": "b", "symbols": res["symbols"], "conformers": confs,
                                                    "program": program, "options": options}).json()
        zf = zipfile.ZipFile(io.BytesIO(base64.b64decode(z["content_b64"])))
        return {n: zf.read(n).decode() for n in zf.namelist()}

    f = files("orca", {"ecd": True, "vcd": True, "nstates": 20})
    inp = next(v for k, v in f.items() if k.endswith("conf_01.inp"))
    assert "DoVCD true" in inp and "$new_job" in inp and "nroots 20" in inp
    assert "* xyzfile 0 1 conf_01.xyz" in inp and "CAM-B3LYP" in inp
    f = files("gaussian", {"ecd": True, "vcd": True, "optrot": True})
    gjf = next(v for k, v in f.items() if k.endswith("conf_01.gjf"))
    assert "Freq=VCD" in gjf and gjf.count("--Link1--") == 2
    assert "TD=(NStates=30)" in gjf and "Polar=OptRot CPHF=RdFreq" in gjf and "589.3nm" in gjf
    assert "Geom=Check Guess=Read" in gjf
    # ECD only, no optimisation: one Gaussian step with the coordinates
    f = files("gaussian", {"ecd": True, "opt": False, "freq": False})
    gjf = next(v for k, v in f.items() if k.endswith("conf_01.gjf"))
    assert "--Link1--" not in gjf and "TD=(NStates=30)" in gjf and "Geom=Check" not in gjf
