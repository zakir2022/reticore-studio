# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Write the VASP- and CP2K-format sample runs used by test_aimd.py.

The positions and energies come from a short classical (EMT) Langevin run of
a small liquid Cu-Au alloy, written in the file layouts VASP and CP2K use for
MD output, so the readers can be tested without either program. The
Quantum ESPRESSO sample (qe_si8_svr.out) is a real pw.x run of the
qe_si8_svr.in input that the MD tab writes.

    python tests/data/aimd/make_samples.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from ase import units
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution

HERE = Path(__file__).parent
HARTREE = 27.211386245988
NSTEPS = 60
POTIM = 2.0  # fs


def run():
    atoms = bulk("Cu", "fcc", a=3.7, cubic=True) * (2, 2, 2)  # 32 atoms
    atoms.symbols[::4] = "Au"
    atoms.calc = EMT()
    rng = np.random.default_rng(7)
    MaxwellBoltzmannDistribution(atoms, temperature_K=2500, rng=rng)
    dyn = Langevin(atoms, POTIM * units.fs, temperature_K=2500, friction=0.02, rng=rng)
    frames = []
    for _ in range(NSTEPS):
        dyn.run(1)
        frames.append({
            "pos": atoms.positions.copy(),
            "epot": atoms.get_potential_energy(),
            "ekin": atoms.get_kinetic_energy(),
            "T": atoms.get_temperature(),
            "stress": atoms.get_stress(voigt=False) / units.GPa * 10,  # kbar, ASE sign (tensile > 0)
        })
    return atoms, frames


def write_vasp(atoms, frames):
    order = ["Cu", "Au"]
    idx = [i for el in order for i, s in enumerate(atoms.get_chemical_symbols()) if s == el]
    cell = np.array(atoms.cell)
    inv = np.linalg.inv(cell)
    counts = [sum(1 for s in atoms.get_chemical_symbols() if s == el) for el in order]
    lines = ["CuAu liquid", "           1"]
    lines += [f"   {v[0]:14.10f}  {v[1]:14.10f}  {v[2]:14.10f}" for v in cell]
    lines += ["   " + "   ".join(order), "   " + "   ".join(map(str, counts))]
    for k, f in enumerate(frames, 1):
        lines.append(f"Direct configuration= {k:5d}")
        frac = (f["pos"][idx] @ inv) % 1.0
        lines += [f"  {x:.8f}  {y:.8f}  {z:.8f}" for x, y, z in frac]
    (HERE / "XDATCAR").write_text("\n".join(lines) + "\n")

    osz = []
    for k, f in enumerate(frames, 1):
        osz.append("       N       E                     dE             d eps       ncg     rms          rms(c)")
        osz.append(f"RMM:   1    -0.{abs(int(f['epot'] * 1e4)):08d}E+02   -0.1E-04   -0.2E-05    80   0.3E-02    0.1E-02")
        tot = f["epot"] + f["ekin"]
        osz.append(
            f"{k:6d} T= {f['T']:6.0f}. E= {tot: .8E} F= {f['epot']: .8E} E0= {f['epot']: .8E}  "
            f"EK= {f['ekin']: .5E} SP= 0.00E+00 SK= 0.00E+00"
        )
    (HERE / "OSZICAR").write_text("\n".join(osz) + "\n")
    (HERE / "INCAR").write_text(
        f"IBRION = 0\nMDALGO = 2\nSMASS = 1.0\nPOTIM = {POTIM}\nTEBEG = 2500\nNSW = {NSTEPS}\nNBLOCK = 1\nISIF = 2\n"
    )

    # vasprun.xml with the elements VASP writes for an MD run
    vr = ['<?xml version="1.0" encoding="ISO-8859-1"?>', "<modeling>",
          ' <generator>\n  <i name="program" type="string">vasp </i>\n </generator>',
          " <incar>", f'  <i name="POTIM">      {POTIM:.8f}</i>', " </incar>",
          " <atominfo>", f"  <atoms>      {len(atoms)} </atoms>",
          '  <array name="atoms" >', '   <dimension dim="1">ion</dimension>',
          '   <field type="string">element</field>', '   <field type="int">atomtype</field>', "   <set>"]
    for i in idx:
        s = atoms[i].symbol
        vr.append(f"    <rc><c>{s:2s}</c><c>   {order.index(s) + 1}</c></rc>")
    vr += ["   </set>", "  </array>", " </atominfo>"]

    def struct(name, pos):
        out = [f' <structure name="{name}" >' if name else "  <structure>", "  <crystal>", '   <varray name="basis" >']
        out += [f"    <v> {v[0]:16.8f} {v[1]:16.8f} {v[2]:16.8f} </v>" for v in cell]
        out += ["   </varray>", f"   <i name=\"volume\"> {abs(np.linalg.det(cell)):16.8f} </i>", "  </crystal>",
                '  <varray name="positions" >']
        out += [f"   <v> {x:16.8f} {y:16.8f} {z:16.8f} </v>" for x, y, z in (pos[idx] @ inv) % 1.0]
        out += ["  </varray>", " </structure>" if name else "  </structure>"]
        return out

    vr += struct("initialpos", frames[0]["pos"])
    for f in frames:
        vr.append(" <calculation>")
        vr += ["  <scstep>", "   <energy>"] + [f'    <i name="{k}"> {f["epot"]:16.8f} </i>' for k in ("e_fr_energy", "e_wo_entrp", "e_0_energy")]
        vr += ["   </energy>", "  </scstep>"]
        vr += struct(None, f["pos"])
        vr.append('  <varray name="forces" >')
        vr += ["   <v>       0.00000000       0.00000000       0.00000000 </v>"] * len(idx)
        vr.append("  </varray>")
        vr.append('  <varray name="stress" >')
        vr += [f"   <v> {r[0]:16.8f} {r[1]:16.8f} {r[2]:16.8f} </v>" for r in -f["stress"]]
        vr.append("  </varray>")
        vr += ["  <energy>", f'   <i name="e_fr_energy"> {f["epot"]:16.8f} </i>',
               f'   <i name="e_wo_entrp"> {f["epot"]:16.8f} </i>', f'   <i name="e_0_energy"> {f["epot"]:16.8f} </i>',
               f'   <i name="kinetic"> {f["ekin"]:16.8f} </i>', '   <i name="lattice kinetic">      0.00000000 </i>',
               '   <i name="nosepot">      0.00000000 </i>', '   <i name="nosekinetic">      0.00000000 </i>',
               f'   <i name="total"> {f["epot"] + f["ekin"]:16.8f} </i>', "  </energy>", " </calculation>"]
    vr += struct("finalpos", frames[-1]["pos"])
    vr.append("</modeling>")
    (HERE / "vasprun.xml").write_text("\n".join(vr) + "\n")


def write_cp2k(atoms, frames):
    sy = atoms.get_chemical_symbols()
    cell = np.array(atoms.cell)
    xyz, ener, cel, st = [], [], [], []
    ener.append("#     Step Nr.          Time[fs]        Kin.[a.u.]          Temp[K]            Pot.[a.u.]        Cons Qty[a.u.]        UsedTime[s]")
    cel.append("#   Step   Time [fs]       Ax [Angstrom]       Ay [Angstrom]       Az [Angstrom]       Bx [Angstrom]       By [Angstrom]       Bz [Angstrom]       Cx [Angstrom]       Cy [Angstrom]       Cz [Angstrom]      Volume [Angstrom^3]")
    st.append("#   Step   Time [fs]         xx [bar]         xy [bar]         xz [bar]         yx [bar]         yy [bar]         yz [bar]         zx [bar]         zy [bar]         zz [bar]")
    for k, f in enumerate(frames):
        t = k * POTIM
        xyz.append(f"{len(sy):8d}")
        xyz.append(f" i = {k:8d}, time = {t:12.3f}, E = {f['epot'] / HARTREE:20.10f}")
        xyz += [f"{s:>4s} {p[0]:19.10f} {p[1]:19.10f} {p[2]:19.10f}" for s, p in zip(sy, f["pos"], strict=True)]
        ep, ek = f["epot"] / HARTREE, f["ekin"] / HARTREE
        ener.append(f"{k:10d} {t:20.6f} {ek:20.9f} {f['T']:20.9f} {ep:20.9f} {ep + ek:20.9f} {0.5:20.9f}")
        cel.append(f"{k:8d} {t:12.3f} " + " ".join(f"{x:19.10f}" for x in cell.ravel()) + f" {abs(np.linalg.det(cell)):19.10f}")
        st.append(f"{k:8d} {t:12.3f} " + " ".join(f"{-x * 1000:16.8f}" for x in f["stress"].ravel()))
    (HERE / "cuau-pos-1.xyz").write_text("\n".join(xyz) + "\n")
    (HERE / "cuau-1.ener").write_text("\n".join(ener) + "\n")
    (HERE / "cuau-1.cell").write_text("\n".join(cel) + "\n")
    (HERE / "cuau-1.stress").write_text("\n".join(st) + "\n")


if __name__ == "__main__":
    a, fr = run()
    write_vasp(a, fr)
    write_cp2k(a, fr)
