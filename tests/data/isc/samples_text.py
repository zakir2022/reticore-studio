# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Write Gaussian .log and ORCA SOC/ESD .out samples in the programs' layouts.

Energies, frequencies and zero-point energies come from the PySCF .fchk files
next to this script (see make_samples.py). The spin-orbit couplings and rate
constants are ILLUSTRATIVE values, not ORCA results; they only exercise the
readers. The line layouts follow the ORCA 6.1 manual excerpts (SOCME table,
"The calculated ... rate constant is" lines) and Gaussian 16 logs.

    python tests/data/isc/samples_text.py
"""

import math
import sys
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parents[2] / "src"))
from reticore_studio import photophys as pp  # noqa: E402

ORCA_HEAD = """
                                 *****************
                                 * O   R   C   A *
                                 *****************

                       Program Version 6.1.0 -  RELEASE  -

================================================================================
                                       INPUT FILE
================================================================================
NAME = {name}.inp
{echo}
                         ****END OF INPUT****
================================================================================
"""


def echo(inp: str) -> str:
    return "\n".join(f"|{i:3d}> {line}" for i, line in enumerate(inp.splitlines(), 1))


def gaussian_log(lab, route, f, td):
    freqs, _, ntr = pp.normal_modes(f.hessian, f.coords_bohr, f.masses)
    vib = freqs[ntr:]
    zpe = 0.5 * vib.sum() / pp.HARTREE_CM
    scf = f.energy if not td else f.energy - 0.1371
    blocks = []
    for i in range(0, len(vib), 3):
        chunk = vib[i:i + 3]
        blocks.append("".join(f"{i + k + 1:>22d}" for k in range(len(chunk))))
        blocks.append("".join(f"{'A':>22s}" for _ in chunk))
        blocks.append(" Frequencies --" + "".join(f"{v:>23.4f}" for v in chunk))
        blocks.append(" Red. masses --" + "".join(f"{1.2:>23.4f}" for _ in chunk))
    mult = f.multiplicity
    smeth = "UB3LYP" if mult == 3 else "RB3LYP"
    td_lines = ""
    if td:
        td_lines = (
            " Excitation energies and oscillator strengths:\n\n"
            f" Excited State   1:      Singlet-A\"     {(f.energy - scf) * pp.HARTREE_EV:.4f} eV  "
            f"{1239.84193 / ((f.energy - scf) * pp.HARTREE_EV):.2f} nm  f=0.0009  <S**2>=0.000\n"
            "       8 ->  9         0.70432\n"
            " This state for optimization and/or second-order correction.\n"
            f" Total Energy, E(TD-HF/TD-DFT) =  {f.energy:.9f}\n"
        )
    return f""" Entering Gaussian System, Link 0=g16
 Input=02.gjf
 ******************************************
 Gaussian 16:  ES64L-G16RevC.01  3-Jul-2019
                 9-Dec-2026
 ******************************************
 %nprocshared=8
 %mem=16GB
 ----------------------------------------------------------------------
 {route}
 ----------------------------------------------------------------------
 Symbolic Z-matrix:
 Charge =  0 Multiplicity = {mult}
 SCF Done:  E({smeth}) =  {scf:.9f}     A.U. after   11 cycles
{td_lines}         Item               Value     Threshold  Converged?
 Maximum Force            0.000004     0.000450     YES
 RMS     Force            0.000002     0.000300     YES
    -- Stationary point found.
 Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering
 activities (A**4/AMU), depolarization ratios for plane and unpolarized
 incident light, reduced masses (AMU), force constants (mDyne/A),
 and normal coordinates:
{chr(10).join(blocks)}

 -------------------
 - Thermochemistry -
 -------------------
 Temperature   298.150 Kelvin.  Pressure   1.00000 Atm.
 Zero-point correction=                           {zpe:.6f} (Hartree/Particle)
 Sum of electronic and zero-point Energies=           {f.energy + zpe:.6f}
 Normal termination of Gaussian 16 at Wed Dec  9 06:30:00 2026.
"""


def soc_out(name, inp, rows):
    body = [ORCA_HEAD.format(name=name, echo=echo(inp)),
            "-" * 80,
            "                CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS",
            "-" * 80,
            "     Root                          <T|HSO|S>  (Re, Im) cm-1",
            "   T      S             Z                     X                     Y",
            "-" * 80]
    for t, s, z, x, y in rows:
        body.append(f"   {t}      {s}    (   0.00 , {z:7.2f} )    (   0.00 , {x:7.2f} )    (  -0.00 , {y:7.2f} )")
    body += ["", "                             ****ORCA TERMINATED NORMALLY****", ""]
    return "\n".join(body)


def esd_out(name, inp, kind, rates, dele, temp=298.15):
    out = [ORCA_HEAD.format(name=name, echo=echo(inp))]
    for k in rates:
        out.append(f"""
          ***Everything is set, now computing the correlation function***

Homogeneous linewidth is:\t\t\t50.00 cm-1
Inhomogeneous linewidth is:\t\t\t250.00 cm-1
Number of points:\t\t\t\t32768
Temperature used:\t\t\t\t{temp:.2f} K
Adiabatic energy difference:\t\t\t{dele:.2f} cm-1
Calculating correlation function:\t\t...done
Last element of the correlation function:\t0.000000,-0.000000

The calculated {kind} rate constant is\t{k:.6e} s-1
with 98.40% from FC and 1.60% from HT

                      ****ORCA ESD FINISHED WITHOUT ERROR****
""")
    out.append("\n                             ****ORCA TERMINATED NORMALLY****\n")
    return "".join(out)


if __name__ == "__main__":
    F = {k: pp.read_fchk((HERE / f"{k}.fchk").read_text()) for k in ("S0", "S1", "T1")}
    routes = {
        "S0": "#p B3LYP/def2SVP EmpiricalDispersion=GD3BJ Opt Freq",
        "S1": "#p B3LYP/def2SVP EmpiricalDispersion=GD3BJ TD(NStates=10,Root=1) Opt Freq Geom=Check Gu\n ess=Read",
        "T1": "#p UB3LYP/def2SVP EmpiricalDispersion=GD3BJ Opt Freq Geom=Check",
    }
    for lab, tag in (("S0", "01_S0_opt_freq"), ("S1", "02_S1_opt_freq"), ("T1", "03_T1_opt_freq")):
        (HERE / f"{tag}.log").write_text(gaussian_log(lab, routes[lab], F[lab], lab == "S1"))

    s = pp.Settings(name="formaldehyde", nprocs=8)
    soc = pp.soc_inputs(s)
    # illustrative S-T couplings (cm-1, imaginary parts of Z, X, Y)
    t1_rows = [(1, 0, -0.02, 38.41, -52.77), (1, 1, -0.05, 0.86, -1.21), (1, 2, 0.11, -4.02, 3.90),
               (2, 0, -0.01, 0.12, -0.09), (2, 1, 0.31, -9.84, 12.66), (2, 2, 0.00, -0.06, 0.08)]
    s1_rows = [(1, 0, -0.03, 35.12, -49.03), (1, 1, -0.04, 0.79, -1.10), (1, 2, 0.09, -3.81, 3.66),
               (2, 0, -0.01, 0.10, -0.08), (2, 1, 0.28, -9.12, 11.95), (2, 2, 0.00, -0.05, 0.07)]
    (HERE / "04_soc_T1geom.out").write_text(soc_out("04_soc_T1geom", soc["04_soc_T1geom.inp"], t1_rows))
    (HERE / "04_soc_S1geom.out").write_text(soc_out("04_soc_S1geom", soc["04_soc_S1geom.inp"], s1_rows))

    lv = pp.levels_from_energies({k: F[k].energy for k in F})
    socme = {"isc_au": pp.read_orca_soc((HERE / "04_soc_T1geom.out").read_text())["socme_isc_au"],
             "risc_au": pp.read_orca_soc((HERE / "04_soc_S1geom.out").read_text())["socme_risc_au"]}
    esd = pp.esd_inputs(s, lv, socme)
    k_isc = 4.215e7
    k_risc = 1.3 * k_isc / 3 * math.exp(-lv["dEST_eV"] / (pp.KB_EV * 298.15))
    (HERE / "05_isc_S1_to_T1.out").write_text(
        esd_out("05_isc_S1_to_T1", esd["05_isc_S1_to_T1.inp"], "ISC", [k_isc], lv["dele_isc_cm"]))
    (HERE / "06_risc_T1_to_S1.out").write_text(
        esd_out("06_risc_T1_to_S1", esd["06_risc_T1_to_S1.inp"], "ISC", [k_risc], lv["dele_risc_cm"]))
    (HERE / "07_fluorescence_S1.out").write_text(
        esd_out("07_fluorescence_S1", esd["07_fluorescence_S1.inp"], "fluorescence", [2.84e5], lv["dele_fluor_cm"]))
    (HERE / "08_phosphorescence_T1.out").write_text(
        esd_out("08_phosphorescence_T1", esd["08_phosphorescence_T1.inp"], "phosphorescence",
                [8.91, 0.55, 284.0], lv["dele_phosp_cm"]))
    s.herzberg_teller = True
    ht = pp.esd_inputs(s, lv)
    (HERE / "05_isc_S1_to_T1_HT.out").write_text(
        esd_out("05_isc_S1_to_T1", ht["05_isc_S1_to_T1.inp"], "ISC", [1.2e7, 2.0e7, 1.1e7], lv["dele_isc_cm"]))
    print("written")
