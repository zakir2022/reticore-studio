# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Write the small sample outputs used by tests/test_ts.py.

They are cut-down copies of the real formats (only the blocks the TS tab
reads), for HCN -> HNC isomerisation (Gaussian, ORCA) and an H atom hopping
between hollow sites on Cu(100) (VASP NEB with the VTST code).

    python tests/data/ts/make_samples.py
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent

# HCN -> HNC transition state (bent, H bridging C and N), Angstrom
TS = [("C", 0.0, -0.5800, 0.0), ("N", 0.0, 0.6050, 0.0), ("H", 1.1000, 0.1300, 0.0)]
# imaginary mode: H swings from C towards N (normalised Cartesian displacements)
MODE_IM = [(-0.07, 0.04, 0.0), (0.03, -0.05, 0.0), (0.60, 0.79, 0.0)]
MODE_2 = [(0.06, 0.62, 0.0), (-0.05, -0.53, 0.0), (-0.10, -0.55, 0.0)]
MODE_3 = [(-0.05, -0.01, 0.0), (-0.04, 0.01, 0.0), (0.99, -0.06, 0.0)]
FREQS = [-1185.62, 2047.31, 2621.87]
E_TS = -93.3741215
Z = {"H": 1, "C": 6, "N": 7}


def irc_curve(n_side=8):
    """Energies (relative, Hartree) and coordinates for a two-sided IRC."""
    xs = np.linspace(0, 1.6, n_side + 1)[1:]
    rev = -0.0172 * (1 - np.exp(-(xs / 0.75) ** 2))    # down to HCN-like side
    fwd = -0.0423 * (1 - np.exp(-(xs / 0.70) ** 2))    # down to HNC-like side (lower)
    return xs, rev, fwd


def gaussian_orientation(coords, title="Standard orientation:"):
    out = [f"                         {title}                         ",
           " ---------------------------------------------------------------------",
           " Center     Atomic      Atomic             Coordinates (Angstroms)",
           " Number     Number       Type             X           Y           Z",
           " ---------------------------------------------------------------------"]
    for k, (s, x, y, z) in enumerate(coords, 1):
        out.append(f" {k:6d}{Z[s]:11d}{0:12d}    {x:12.6f}{y:12.6f}{z:12.6f}")
    out.append(" ---------------------------------------------------------------------")
    return "\n".join(out)


def gaussian_log():
    L = [" Entering Gaussian System, Link 0=g16",
         " Copyright (c) 1988-2019, Gaussian, Inc.  All Rights Reserved.",
         " ----------------------------------------------------------------------",
         " #p B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ Opt=(TS,CalcFC,NoEigenTest) Freq",
         " ----------------------------------------------------------------------",
         gaussian_orientation(TS, "Input orientation:"),
         gaussian_orientation(TS),
         f" SCF Done:  E(RB3LYP) =  {E_TS + 0.0004:.9f}     A.U. after   12 cycles",
         "    -- Stationary point found.",
         gaussian_orientation(TS),
         f" SCF Done:  E(RB3LYP) =  {E_TS:.9f}     A.U. after    8 cycles",
         " ******    1 imaginary frequencies (negative Signs) ******",
         " Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering",
         " activities (A**4/AMU), depolarization ratios for plane and unpolarized",
         " incident light, reduced masses (AMU), force constants (mDyne/A),",
         " and normal coordinates:",
         "                      1                      2                      3",
         "                      A'                     A'                     A'",
         " Frequencies --" + "".join(f"{f:23.4f}" for f in FREQS),
         " Red. masses --" + "".join(f"{x:23.4f}" for x in (1.1012, 6.8340, 1.1530)),
         " Frc consts  --" + "".join(f"{x:23.4f}" for x in (0.9120, 16.8771, 4.6702)),
         " IR Inten    --" + "".join(f"{x:23.4f}" for x in (210.3, 18.7, 66.1)),
         "  Atom  AN      X      Y      Z        X      Y      Z        X      Y      Z"]
    for k, (s, *_x) in enumerate(TS):
        row = f" {k + 1:5d}{Z[s]:4d}"
        for m in (MODE_IM, MODE_2, MODE_3):
            row += "  " + "".join(f"{v:7.2f}" for v in m[k])
        L.append(row)
    L += [" ",
          " -------------------",
          " - Thermochemistry -",
          " -------------------",
          " Normal termination of Gaussian 16 at Tue Dec  8 10:00:00 2026.",
          " Entering Gaussian System, Link 0=g16",
          " ----------------------------------------------------------------------",
          " #p B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ IRC=(RCFC,MaxPoints=8,StepSize=20) Geom=AllCheck Guess=Read",
          " ----------------------------------------------------------------------",
          gaussian_orientation(TS, "Input orientation:")]
    xs, rev, fwd = irc_curve()
    h = np.array(TS[2][1:])
    cpos, npos = np.array(TS[0][1:]), np.array(TS[1][1:])
    for path, energies, target in ((1, fwd, npos + [0.0, 1.0, 0.0]), (2, rev, cpos + [0.0, -1.06, 0.0])):
        for k, (x, e) in enumerate(zip(xs, energies), 1):
            t = x / xs[-1]
            hk = (1 - t) * h + t * target
            geo = [TS[0], TS[1], ("H", *hk)]
            L.append(gaussian_orientation(geo, "Input orientation:"))
            L.append(f" SCF Done:  E(RB3LYP) =  {E_TS + e:.9f}     A.U. after    6 cycles")
            L.append(f" Point Number:{k:4d}          Path Number:   {path}")
            L.append(f"   CHANGE IN THE REACTION COORDINATE =    {0.2:.5f}")
            L.append(f"   NET REACTION COORDINATE UP TO THIS POINT =    {x:.5f}")
    L += [" IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC-IRC",
          " Reaction path calculation complete.",
          "",
          f" Energies reported relative to the TS energy of  {E_TS:.6f}",
          " --------------------------------------------------------------------------",
          " Summary of reaction path following",
          " --------------------------------------------------------------------------",
          "                         Energy    RxCoord"]
    rows = [(e, -x) for x, e in zip(xs[::-1], rev[::-1])] + [(0.0, 0.0)] + [(e, x) for x, e in zip(xs, fwd)]
    for k, (e, x) in enumerate(rows, 1):
        L.append(f" {k:5d}{e:24.5f}{x:10.5f}")
    L += [" --------------------------------------------------------------------------",
          f" Total number of points:    {len(rows) - 1}",
          " Total number of gradient calculations:    40",
          " Normal termination of Gaussian 16 at Tue Dec  8 10:20:00 2026."]
    return "\n".join(L) + "\n"


def orca_out():
    L = ["                                 *****************",
         "                                 * O   R   C   A *",
         "                                 *****************",
         "|  1> ! B3LYP D3BJ def2-SVP def2/J RIJCOSX OptTS Freq IRC TightSCF",
         "|  2> %geom Calc_Hess true Recalc_Hess 5 end",
         "",
         "                    ***********************HURRAY********************",
         "                    ***        THE OPTIMIZATION HAS CONVERGED     ***",
         "                    *************************************************",
         "",
         "---------------------------------",
         "CARTESIAN COORDINATES (ANGSTROEM)",
         "---------------------------------"]
    L += [f"  {s:<2s}{x:16.6f}{y:16.6f}{z:16.6f}" for s, x, y, z in TS]
    L += ["", f"FINAL SINGLE POINT ENERGY      {E_TS - 0.0611:.9f}", "",
          "-----------------------", "VIBRATIONAL FREQUENCIES", "-----------------------", "",
          "Scaling factor for frequencies =  1.000000000  (already applied!)", ""]
    allf = [0.0] * 6 + FREQS
    for k, f in enumerate(allf):
        tag = " ***imaginary mode***" if f < 0 else ""
        L.append(f"   {k:2d}:   {f:10.2f} cm**-1{tag}")
    L += ["", "", "------------", "NORMAL MODES", "------------", "",
          "These modes are the Cartesian displacements weighted by the diagonal matrix",
          "M(i,i)=1/sqrt(m[i]) where m[i] is the mass of the displaced atom",
          "Thus, these vectors are normalized but *not* orthogonal", ""]
    n3 = 9
    M = np.zeros((n3, n3))
    for c, m in zip((6, 7, 8), (MODE_IM, MODE_2, MODE_3)):
        M[:, c] = np.array(m).ravel()
    for start in range(0, n3, 6):
        cols = list(range(start, min(start + 6, n3)))
        L.append("                 " + "".join(f"{c:11d}" for c in cols))
        for r in range(n3):
            L.append(f"      {r:2d}   " + "".join(f"{M[r, c]:11.6f}" for c in cols))
    L += ["", "", "---------------------------------------------------------------",
          "                       IRC PATH SUMMARY",
          "---------------------------------------------------------------",
          "All gradients are in Eh/Bohr.", "",
          "Step        E(Eh)      dE(kcal/mol)  max(|G|)   RMS(G)"]
    xs, rev, fwd = irc_curve()
    e_ts = E_TS - 0.0611
    rows = list(rev[::-1]) + [0.0] + list(fwd)
    emin = min(rows)
    for k, e in enumerate(rows, 1):
        tag = " <= TS" if e == 0.0 else ""
        L.append(f"{k:4d}  {e_ts + e:16.6f} {(e - emin) * 627.509:12.6f}  {0.004 * abs(e) / 0.04 + 0.0001:9.6f} {0.0015:9.6f}{tag}")
    L += ["", "Timings for individual modules:", "                             ****ORCA TERMINATED NORMALLY****"]
    return "\n".join(L) + "\n"


def orca_neb_out():
    L = ["                                 * O   R   C   A *",
         "|  1> ! B3LYP D3BJ def2-SVP NEB-TS Freq",
         "",
         "---------------------------------------------------------------",
         "                         PATH SUMMARY FOR NEB-TS",
         "---------------------------------------------------------------",
         "All forces in Eh/Bohr. Global forces in Eh/Bohr.", "",
         "Image Dist.(Ang.)    E(Eh)   dE(kcal/mol)  max(|Fp|)  RMS(Fp)"]
    e0 = -93.3895
    ts_ = [(k / 9, e0 + 0.0402 * math.sin(math.pi * k / 9) ** 2 * (1 - 0.3 * k / 9) - 0.012 * k / 9) for k in range(10)]
    ci = max(range(10), key=lambda k: ts_[k][1])
    for k, (t, e) in enumerate(ts_):
        tag = "  <= CI" if k == ci else ""
        L.append(f"{k:4d}  {t * 2.1:8.3f}  {e:12.6f}  {(e - e0) * 627.509:9.2f}  {0.0012:9.5f} {0.0004:9.5f}{tag}")
    e_ts = ts_[ci][1] + 0.0004
    L.append(f"  TS  {ts_[ci][0] * 2.1 + 0.04:8.3f}  {e_ts:12.6f}  {(e_ts - e0) * 627.509:9.2f}  {0.00005:9.5f} {0.00002:9.5f}  <= TS")
    L += ["", "                             ****ORCA TERMINATED NORMALLY****"]
    return "\n".join(L) + "\n"


def vasp_neb(root: Path, n_images=5):
    """00 .. 06 with POSCAR/CONTCAR and OUTCAR lines written by VASP + VTST."""
    from ase.build import add_adsorbate, fcc100
    from ase.io import write

    slab = fcc100("Cu", size=(2, 2, 3), vacuum=6.0)
    a = 3.61 / math.sqrt(2)
    ini = slab.copy()
    add_adsorbate(ini, "H", 0.95, (a * 0.5, a * 0.5))
    fin = slab.copy()
    add_adsorbate(fin, "H", 0.95, (a * 1.5, a * 0.5))
    from ase.mep import NEB

    images = [ini] + [ini.copy() for _ in range(n_images)] + [fin]
    NEB(images, method="improvedtangent").interpolate()
    n = len(images)
    e_ini = -45.871234
    for k, im in enumerate(images):
        d = root / f"{k:02d}"
        d.mkdir(parents=True, exist_ok=True)
        t = k / (n - 1)
        # a symmetric hop: barrier 0.152 eV at the bridge site
        e = e_ini + 0.152 * math.sin(math.pi * t) ** 2 + 0.003 * t
        dEdt = 0.152 * math.pi * math.sin(2 * math.pi * t) + 0.003
        f_par = -dEdt / (a)  # along-band force, eV/A (path length ~ a)
        write(d / "POSCAR", im, format="vasp", direct=True, vasp5=True)
        write(d / "CONTCAR", im, format="vasp", direct=True, vasp5=True)
        lines = [" vasp.6.4.2 18Apr23 (build Dec 01 2026) complex", " POTCAR:    PAW_PBE Cu 22Jun2005", " POTCAR:    PAW_PBE H 15Jun2001"]
        for step in range(3):
            de = (2 - step) * 0.004
            lines += [f"  free  energy   TOTEN  =       {e + de - 0.0012:.8f} eV",
                      "",
                      f"  energy  without entropy=      {e + de:.8f}  energy(sigma->0) =      {e + de:.8f}"]
            if 0 < k < n - 1:
                lines += [f"  NEB: projections on to tangent (spring, REAL) :   {0.0001:.6f}  {f_par:.6f}",
                          f"  NEB: distance to prev, next image, angle between :     {a / (n - 1):.6f}    {a / (n - 1):.6f}  179.9",
                          f"  FORCES: max atom, RMS     {0.03 + (2 - step) * 0.02:.6f}    {0.01:.6f}"]
        (d / "OUTCAR").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    (HERE / "hcn_ts_irc.log").write_text(gaussian_log())
    (HERE / "hcn_optts_irc.out").write_text(orca_out())
    (HERE / "hcn_nebts.out").write_text(orca_neb_out())
    vasp_neb(HERE / "cu100_h_neb")
    print("written to", HERE)
