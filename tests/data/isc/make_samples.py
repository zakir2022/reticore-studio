# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Make the formaldehyde sample files used by tests/test_photophys.py.

Needs PySCF and geomeTRIC (not dependencies of Reticore Studio). Geometries,
energies and Hessians are real B3LYP/def2-SVP results from PySCF: S0 and T1
(unrestricted) with analytic Hessians, S1 (TD-DFT root 1) with a Hessian from
central differences of analytic TD-DFT gradients. They are written in the
Gaussian .fchk layout, so the same code path reads them as a real Gaussian
run. The .log, SOC and ESD files are written by ``samples_text.py`` in the
Gaussian and ORCA output layouts, with values that are illustrative only.

    python tests/data/isc/make_samples.py
"""

from pathlib import Path

import numpy as np
from pyscf import dft, gto, tdscf
from pyscf.geomopt.geometric_solver import optimize

HERE = Path(__file__).parent
BASIS, XC = "def2-svp", "b3lyp"
START = """
C   0.000000   0.000000  -0.528000
O   0.000000   0.000000   0.680000
H   0.000000   0.940000  -1.110000
H   0.000000  -0.940000  -1.110000
"""
PUCKERED = """
C   0.000000   0.000000  -0.528000
O   0.000000   0.080000   0.680000
H   0.150000   0.940000  -1.110000
H  -0.150000  -0.940000  -1.110000
"""


def mol(geom, spin=0, unit="Angstrom"):
    return gto.M(atom=geom, basis=BASIS, spin=spin, unit=unit, verbose=0)


def s0():
    mf = dft.RKS(mol(START)).set(xc=XC)
    m = optimize(mf, maxsteps=100)
    mf = dft.RKS(m).set(xc=XC).run(conv_tol=1e-11)
    return m, mf.e_tot, mf.Hessian().kernel()


def t1():
    mf = dft.UKS(mol(PUCKERED, spin=2)).set(xc=XC)
    m = optimize(mf, maxsteps=100)
    mf = dft.UKS(m).set(xc=XC).run(conv_tol=1e-11)
    return m, mf.e_tot, mf.Hessian().kernel()


def s1():
    def td_for(m):
        mf = dft.RKS(m).set(xc=XC).run(conv_tol=1e-11)
        td = tdscf.TDDFT(mf).set(nstates=5)
        td.kernel()
        return td

    td = td_for(mol(PUCKERED))
    scanner = td.nuc_grad_method().as_scanner(state=1)
    m = scanner.optimizer(solver="geomeTRIC").kernel()
    td = td_for(m)
    e = float(td.e_tot[0])
    x0 = m.atom_coords()  # bohr
    n3, step = x0.size, 0.005
    h = np.zeros((n3, n3))
    for k in range(n3):
        g = []
        for sgn in (1, -1):
            x = x0.copy().ravel()
            x[k] += sgn * step
            mk = m.set_geom_(x.reshape(-1, 3), unit="Bohr", inplace=False)
            gk = td_for(mk).nuc_grad_method().kernel(state=1)
            g.append(np.asarray(gk).ravel())
        h[k] = (g[0] - g[1]) / (2 * step)
    h = 0.5 * (h + h.T)
    return m, e, h


def hess_matrix(h, n):
    h = np.asarray(h)
    if h.ndim == 4:  # PySCF layout (atom, atom, xyz, xyz)
        h = h.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    return h


def write_fchk(path, title, route, m, energy, hess, mult):
    from pyscf.data import elements

    n = m.natm
    z = [int(m.atom_charge(i)) for i in range(n)]
    masses = [elements.MASSES[i] for i in z]
    xyz = m.atom_coords().ravel()
    lt = hess_matrix(hess, n)[np.tril_indices(3 * n)]

    def ints(name, vals):
        out = [f"{name:<40s}   I   N={len(vals):12d}"]
        for i in range(0, len(vals), 6):
            out.append("".join(f"{v:12d}" for v in vals[i:i + 6]))
        return out

    def reals(name, vals):
        out = [f"{name:<40s}   R   N={len(vals):12d}"]
        for i in range(0, len(vals), 5):
            out.append("".join(f"{v:16.8E}" for v in vals[i:i + 5]))
        return out

    nel = sum(z)
    lines = [title, f"{'Freq':<10s}{route:<30s}{'def2SVP':>30s}",
             f"{'Number of atoms':<40s}   I{n:17d}",
             f"{'Info1-9':<40s}   I   N={9:12d}",
             "".join(f"{v:12d}" for v in (11, 13, 0, 0, 0, 110, 1, 18, -502)),
             "".join(f"{v:12d}" for v in ()),
             f"{'Charge':<40s}   I{0:17d}",
             f"{'Multiplicity':<40s}   I{mult:17d}",
             f"{'Number of electrons':<40s}   I{nel:17d}",
             f"{'Number of alpha electrons':<40s}   I{(nel + mult - 1) // 2:17d}",
             f"{'Number of beta electrons':<40s}   I{(nel - mult + 1) // 2:17d}",
             f"{'Route':<40s}   C   N={2:12d}",
             f"{'#p ' + route:<24s}"[:60]]
    lines = [x for x in lines if x != ""]
    lines += ints("Atomic numbers", z)
    lines += reals("Nuclear charges", [float(v) for v in z])
    lines += reals("Current cartesian coordinates", list(xyz))
    lines += reals("Real atomic weights", masses)
    lines.append(f"{'SCF Energy':<40s}   R{energy:27.15E}")
    lines.append(f"{'Total Energy':<40s}   R{energy:27.15E}")
    lines += reals("Cartesian Force Constants", list(lt))
    path.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    for lab, fn, mult, route in (("S0", s0, 1, "RB3LYP"), ("T1", t1, 3, "UB3LYP"), ("S1", s1, 1, "RB3LYP TD")):
        m, e, h = fn()
        write_fchk(HERE / f"{lab}.fchk", f"formaldehyde {lab} opt freq (PySCF B3LYP/def2-SVP, Gaussian fchk layout)",
                   route, m, e, h, mult)
        print(lab, e)
