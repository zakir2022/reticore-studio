# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Siesta: write an fdf input and read Siesta output, .bands and .DOS files.

Keywords and defaults follow the Siesta 5 user manual (fdf entries in
``Docs/tex/sections`` of the Siesta source). Older Siesta 4.1 accepts the
same keywords except ``DFTD3`` and ``Charge.Mulliken`` (4.1 spells the
latter ``WriteMullikenPop 1``), which are only written when asked for.
"""

from __future__ import annotations

import re

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers

from . import _common as C

#: XC.functional / XC.authors pairs offered in the window (manual: XC.Functional, XC.Authors).
XC = {
    "PBE": ("GGA", "PBE", "PBE (GGA)"),
    "PBEsol": ("GGA", "PBEsol", "PBEsol (GGA, solids)"),
    "revPBE": ("GGA", "revPBE", "revPBE (GGA)"),
    "RPBE": ("GGA", "RPBE", "RPBE (GGA, adsorption)"),
    "BLYP": ("GGA", "BLYP", "BLYP (GGA)"),
    "LDA": ("LDA", "CA", "LDA (Ceperley-Alder, Perdew-Zunger)"),
    "vdW-DF1": ("VDW", "DRSLL", "vdW-DF1 (Dion et al., DRSLL)"),
    "vdW-DF2": ("VDW", "LMKLL", "vdW-DF2 (LMKLL)"),
    "VV10": ("VDW", "VV", "VV10 (Vydrov-Van Voorhis)"),
}
#: Functionals for which Siesta has built-in D3 parameters (manual: DFTD3.UseXCDefaults).
D3_DEFAULTS = {"PBE", "PBEsol", "revPBE", "RPBE", "BLYP"}

SCHEMA = [
    C.field("task", "Calculation", "select", "relax", [
        ("energy", "Single point (energy and forces)"),
        ("relax", "Relax atoms"),
        ("cellrelax", "Relax atoms and cell"),
    ]),
    C.field("xc", "Functional", "select", "PBE", [(k, v[2]) for k, v in XC.items()]),
    C.field("d3", "Grimme D3 dispersion", "check", False,
            help="Siesta 5 or newer, built with D3 support. Uses Siesta's D3 defaults for PBE, PBEsol, revPBE, RPBE and BLYP.",
            when={"xc": sorted(D3_DEFAULTS)}),
    C.field("basis", "Basis size", "select", "DZP", [
        ("SZ", "SZ (single zeta, quick tests)"), ("SZP", "SZP"), ("DZ", "DZ"),
        ("DZP", "DZP (Siesta default, recommended)"),
    ]),
    C.field("energy_shift", "PAO energy shift (Ry)", "number", 0.01, step=0.005, min=0.001,
            help="Confinement of the basis orbitals. 0.01 Ry is the Siesta default; smaller is more accurate."),
    C.field("mesh_cutoff", "Mesh cutoff (Ry)", "number", 300, step=50, min=50,
            help="Real-space grid. 300 Ry is the Siesta default; converge it for your system."),
    C.field("charge", "Total charge", "number", 0, step=1),
    C.field("multiplicity", "Spin multiplicity", "number", 1, step=1, min=1,
            help="1 = closed shell. Above 1 the run is spin polarised with the total spin fixed (Spin.Fix)."),
    C.field("spin", "Spin", "select", "auto", [
        ("auto", "Automatic (polarised if multiplicity > 1)"),
        ("non-polarized", "Non-polarised"),
        ("polarized", "Collinear spin polarised, free moment"),
    ]),
    C.field("kpts", "k-points", "text", "", placeholder="auto, e.g. 4 4 1",
            help="Monkhorst-Pack grid. Auto uses about 25 Å / lattice length, and 1 along vacuum."),
    C.field("temperature", "Electronic temperature (K)", "number", 300, step=50, min=0,
            help="Fermi-Dirac smearing. 300 K is the Siesta default."),
    C.field("vacuum", "Box vacuum for molecules (Å)", "number", 15, step=1, min=6,
            help="Siesta is always periodic: a molecule is placed in a box with this much empty space."),
    C.field("relax_method", "Optimiser", "select", "CG", [
        ("CG", "Conjugate gradients (default)"), ("Broyden", "Broyden"), ("FIRE", "FIRE"),
    ], when={"task": ["relax", "cellrelax"]}),
    C.field("max_force", "Force tolerance (eV/Å)", "number", 0.04, step=0.01, min=0.001,
            help="MD.MaxForceTol. 0.04 eV/Å is the Siesta default.", when={"task": ["relax", "cellrelax"]}),
    C.field("max_steps", "Max. relaxation steps", "number", 200, step=10, min=1,
            when={"task": ["relax", "cellrelax"]}),
    C.field("max_stress", "Stress tolerance (GPa)", "number", 1.0, step=0.1, min=0.01,
            help="MD.MaxStressTol. 1 GPa is the Siesta default.", when={"task": ["cellrelax"]}),
    C.field("bands", "Band structure", "check", False,
            help="Along the first high-symmetry path of the cell (periodic systems)."),
    C.field("pdos", "Density of states and PDOS", "check", True),
    C.field("mulliken", "Mulliken charges at the end", "check", True),
    C.field("dipole", "Dipole correction (slab)", "check", False,
            help="Slab.DipoleCorrection. For slabs with vacuum along c. Not with a net charge."),
    C.field("max_scf", "Max. SCF iterations", "number", 300, step=50, min=10),
    C.field("dm_tol", "SCF density-matrix tolerance", "number", 1e-4, step=1e-5,
            help="SCF.DM.Tolerance. 1e-4 is the Siesta default."),
    C.field("mix_weight", "Mixing weight", "number", 0.25, step=0.05, min=0.01,
            help="SCF.Mixer.Weight (Pulay). 0.25 is the Siesta default; lower it (0.05-0.1) for metals and magnetic systems."),
]

SPEC = {
    "label": "Siesta",
    "subtitle": "numerical orbitals, molecules and crystals",
    "periodic": False,
    "any": True,
    "schema": SCHEMA,
    "manual": "https://docs.siesta-project.org/projects/siesta/en/latest/reference/fdf-index.html",
}


def _species(atoms: Atoms) -> list[str]:
    seen = []
    for s in atoms.get_chemical_symbols():
        if s not in seen:
            seen.append(s)
    return seen


def write(atoms: Atoms, options: dict | None = None, name: str | None = None):
    """Return ``({filename: text}, notes)`` for a Siesta run of ``atoms``."""
    o = C.merged(SCHEMA, options)
    label = C.safe_label(name)
    notes: list[str] = []
    if len(atoms) == 0:
        raise ValueError("The structure has no atoms.")
    molecule = not atoms.pbc.any()
    work = C.boxed(atoms, float(o["vacuum"])) if molecule else atoms.copy()
    if molecule:
        notes.append(
            f"Siesta is periodic: the molecule sits in a {' x '.join(f'{x:.1f}' for x in work.cell.lengths())} Å box "
            "with the Gamma point only."
        )
    charge = int(float(o["charge"]))
    unpaired = C.unpaired_from(o, atoms)
    C.check_parity(atoms, charge, unpaired)
    xc_key = o["xc"]
    if xc_key not in XC:
        raise ValueError(f"Unknown functional {xc_key!r}")
    xc_f, xc_a, _ = XC[xc_key]
    d3 = C.as_bool(o["d3"])
    if d3 and xc_key not in D3_DEFAULTS:
        raise ValueError(
            "Siesta has built-in D3 parameters only for PBE, PBEsol, revPBE, RPBE and BLYP. "
            "The vdW-DF functionals already include dispersion."
        )
    task = o["task"]
    if task == "cellrelax" and molecule:
        raise ValueError("A cell relaxation needs a crystal, not a molecule in a box.")
    spin = o["spin"]
    if spin == "auto":
        spin = "polarized" if unpaired else "non-polarized"
    if spin == "non-polarized" and unpaired:
        raise ValueError("A multiplicity above 1 needs a spin-polarised run.")
    kpts = (1, 1, 1) if molecule else C.parse_kpts(o["kpts"], work)
    vac = C.vacuum_axes(work)
    if C.as_bool(o["dipole"]) and charge:
        raise ValueError("Siesta's slab dipole correction cannot be combined with a net charge.")

    species = _species(work)
    L: list[str] = []
    a = L.append
    a(f"# Siesta input written by Reticore Studio for {name or label}")
    a(f"# Run:  siesta < {label}.fdf > {label}.out   (MPI: mpirun -np 4 siesta < {label}.fdf > {label}.out)")
    a("# Pseudopotentials: put one file per species next to this file, named after the")
    a("# species label (" + ", ".join(f"{s}.psml or {s}.psf" for s in species[:3])
      + (", ..." if len(species) > 3 else "") + ").")
    a("# PseudoDojo PSML files (pseudo-dojo.org) match the functional chosen below.")
    a("")
    a(f"SystemName        {name or label}")
    a(f"SystemLabel       {label}")
    a("")
    a(f"NumberOfAtoms     {len(work)}")
    a(f"NumberOfSpecies   {len(species)}")
    a("%block ChemicalSpeciesLabel")
    for i, s in enumerate(species, 1):
        a(f"  {i:3d}  {atomic_numbers[s]:3d}  {s}")
    a("%endblock ChemicalSpeciesLabel")
    a("")
    a("LatticeConstant   1.0 Ang")
    a("%block LatticeVectors")
    for v in work.cell:
        a("  " + "  ".join(f"{x:14.8f}" for x in v))
    a("%endblock LatticeVectors")
    a("")
    a("AtomicCoordinatesFormat  Ang")
    a("%block AtomicCoordinatesAndAtomicSpecies")
    sym = work.get_chemical_symbols()
    for i, (r, s) in enumerate(zip(work.positions, sym, strict=True), 1):
        a("  " + "  ".join(f"{x:14.8f}" for x in r) + f"  {species.index(s) + 1:3d}   # {i:4d} {s}")
    a("%endblock AtomicCoordinatesAndAtomicSpecies")
    a("")
    a("# ---- basis and functional")
    a(f"PAO.BasisSize     {o['basis']}")
    a(f"PAO.EnergyShift   {float(o['energy_shift']):g} Ry")
    a(f"XC.functional     {xc_f}")
    a(f"XC.authors        {xc_a}")
    if d3:
        a("DFTD3             T          # Siesta 5+, built with D3 support")
        a("DFTD3.UseXCDefaults T")
    a("")
    a("# ---- electrons")
    a(f"Spin              {spin}")
    if charge:
        a(f"NetCharge         {charge}")
    if unpaired:
        a("Spin.Fix          T")
        a(f"Spin.Total        {unpaired}          # N(up) - N(down) = multiplicity - 1")
        metal = _first_metal(sym)
        if metal is not None:
            a("%block DM.InitSpin")
            a(f"  {metal + 1}  {float(unpaired):.1f}")
            a("%endblock DM.InitSpin")
    elif spin == "polarized":
        notes.append("Spin polarised with a free moment: Siesta starts from a ferromagnetic guess on every atom.")
    a(f"ElectronicTemperature  {float(o['temperature']):g} K")
    a(f"Mesh.Cutoff       {float(o['mesh_cutoff']):g} Ry")
    a("")
    a("# ---- Brillouin zone")
    a("%block kgrid.MonkhorstPack")
    for i in range(3):
        row = [0, 0, 0]
        row[i] = kpts[i]
        a(f"  {row[0]:3d} {row[1]:3d} {row[2]:3d}   0.0")
    a("%endblock kgrid.MonkhorstPack")
    a("")
    a("# ---- SCF")
    a(f"MaxSCFIterations  {int(float(o['max_scf']))}")
    a(f"SCF.DM.Tolerance  {float(o['dm_tol']):.1e}")
    a("SCF.Mixer.Method  Pulay")
    a(f"SCF.Mixer.Weight  {float(o['mix_weight']):g}")
    a("SCF.Mixer.History 6")
    if C.as_bool(o["dipole"]):
        a("Slab.DipoleCorrection  T")
        if not vac[2]:
            notes.append("Dipole correction is on, but there is no vacuum along c. It is meant for slabs.")
    a("")
    if task in ("relax", "cellrelax"):
        a("# ---- geometry optimisation")
        a(f"MD.TypeOfRun      {o['relax_method']}")
        a(f"MD.Steps          {int(float(o['max_steps']))}")
        a(f"MD.MaxForceTol    {float(o['max_force']):g} eV/Ang")
        if task == "cellrelax":
            a("MD.VariableCell   T")
            a(f"MD.MaxStressTol   {float(o['max_stress']):g} GPa")
        a("WriteCoorXmol     T")
        a("")
    a("# ---- output and analysis")
    a("WriteEigenvalues  T")
    if C.as_bool(o["mulliken"]):
        a("Charge.Mulliken   end        # Siesta 4.1: use  WriteMullikenPop 1")
    if C.as_bool(o["pdos"]):
        a("%block ProjectedDensityOfStates")
        a("  EF  -10.00  5.00  0.10  1500  eV")
        a("%endblock ProjectedDensityOfStates")
        if not molecule:
            dk = tuple(1 if vac[i] else max(1, 2 * kpts[i]) for i in range(3))
            a("%block PDOS.kgrid.MonkhorstPack")
            for i in range(3):
                row = [0, 0, 0]
                row[i] = dk[i]
                a(f"  {row[0]:3d} {row[1]:3d} {row[2]:3d}   0.0")
            a("%endblock PDOS.kgrid.MonkhorstPack")
    if C.as_bool(o["bands"]):
        if molecule or all(vac):
            notes.append("Band structure skipped: a molecule has no bands. The DOS shows its levels.")
        else:
            path = C.band_path(work)
            a("BandLinesScale    ReciprocalLatticeVectors")
            a("%block BandLines")
            for j, (lab, k) in enumerate(path):
                n = 1 if j == 0 else 30
                tag = "\\Gamma" if lab == "G" else lab
                a(f"  {n:3d}  {k[0]:9.5f} {k[1]:9.5f} {k[2]:9.5f}   {tag}")
            a("%endblock BandLines")
            notes.append("Band path: " + "-".join("Γ" if p[0] == "G" else p[0] for p in path)
                         + f". Bands go to {label}.bands.")
    text = "\n".join(L) + "\n"
    run = (
        "#!/bin/sh\n"
        "# Run Siesta. Put the pseudopotential files for "
        + ", ".join(species) + " in this folder first.\n"
        f"siesta < {label}.fdf > {label}.out\n"
    )
    notes.append(
        "Add one pseudopotential per species (" + ", ".join(species)
        + ") named like the species label, e.g. "
        + f"{species[0]}.psml. Use the same functional as the run."
    )
    return {f"{label}.fdf": text, "run_siesta.sh": run}, notes


def _first_metal(symbols: list[str]) -> int | None:
    for i, s in enumerate(symbols):
        z = atomic_numbers[s]
        if 21 <= z <= 30 or 39 <= z <= 48 or 57 <= z <= 80 or 89 <= z <= 103:
            return i
    return None


# =========================================================================== reading

_F = r"[-+]?\d+\.\d*(?:[EeDd][-+]?\d+)?"


def is_siesta_output(text: str) -> bool:
    return "WELCOME TO SIESTA" in text or bool(re.search(r"^Siesta Version\s*:", text, re.M))


def _blocks_after(text: str, header: str) -> list[list[str]]:
    """Lines following each occurrence of ``header`` up to the next blank line."""
    out = []
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if header in line:
            blk = []
            for nxt in lines[i + 1:]:
                if not nxt.strip():
                    break
                blk.append(nxt)
            out.append(blk)
    return out


def read_output(text: str) -> dict:
    """Parse a Siesta main output (``.out``). Energies in eV, forces in eV/Å."""
    res: dict = {"code": "siesta", "program": "Siesta", "messages": []}
    m = re.search(r"^Siesta Version\s*:\s*(\S+)", text, re.M)
    res["version"] = m.group(1) if m else None
    # SCF cycles: one list of (iscf, E_KS, FreeEng, Ef) per geometry step
    scf_runs, cur = [], []
    for line in text.splitlines():
        s = line.strip()
        mm = re.match(rf"scf:\s+(\d+)\s+({_F})\s+({_F})\s+({_F})\s+({_F})\s+({_F})", s)
        if mm:
            it = int(mm.group(1))
            if it == 1 and cur:
                scf_runs.append(cur)
                cur = []
            cur.append((it, float(mm.group(3)), float(mm.group(4)), float(mm.group(6))))
    if cur:
        scf_runs.append(cur)
    not_conv = text.count("SCF_NOT_CONV")
    res["scf_cycles"] = len(scf_runs)
    # Energy per geometry step (E_KS after each converged SCF)
    eks = [float(x) for x in re.findall(rf"^siesta: E_KS\(eV\)\s*=\s*({_F})", text, re.M)]
    # Final energy block
    fin = {}
    i = text.rfind("siesta: Final energy (eV):")
    if i >= 0:
        for line in text[i:].splitlines()[1:40]:
            mm = re.match(rf"siesta:\s+([A-Za-z0-9 .\-]+?)\s*=\s*({_F})\s*$", line.strip())
            if not mm:
                if fin:
                    break
                continue
            fin[mm.group(1).strip()] = float(mm.group(2))
    res["energy_components"] = fin or None
    free = [float(x) for x in re.findall(rf"^siesta: FreeEng\s*=\s*({_F})", text, re.M)]
    res["energy"] = fin.get("Total", eks[-1] if eks else None)
    res["free_energy"] = free[-1] if free else None
    fermi = fin.get("Fermi")
    if fermi is None and scf_runs:
        fermi = scf_runs[-1][-1][3]
    res["fermi_level"] = fermi
    spins = re.findall(rf"spin moment:.*\|S\|\s*=\s*\{{[^}}]*\}}\s*({_F})", text)
    if not spins:
        spins = re.findall(rf"spin moment: S\s*,\s*\{{S\}}\s*=\s*({_F})", text)
    res["magnetization"] = float(spins[-1]) if spins else None
    # Forces: "Max" lines after each force table
    fmax = [float(x) for x in re.findall(rf"^\s+Max\s+({_F})\s*$", text, re.M)]
    res["max_force"] = fmax[-1] if fmax else None
    # geometry steps
    steps = re.findall(r"Begin (\w+) opt\. move\s*=\s*(\d+)", text)
    res["n_ionic_steps"] = len(steps) if steps else (len(eks) or None)
    relaxed = "outcoor: Relaxed atomic coordinates" in text
    unrelaxed = "outcoor: Final (unrelaxed) atomic coordinates" in text
    finished = "Job completed" in text
    scf_ok = not_conv == 0 and bool(scf_runs)
    if steps:
        res["converged"] = bool(relaxed and finished and scf_ok)
        if unrelaxed:
            res["messages"].append("The relaxation stopped before the force tolerance was reached (final coordinates are unrelaxed).")
    else:
        res["converged"] = bool(finished and scf_ok)
    if not_conv:
        res["messages"].append(f"SCF did not converge in {not_conv} cycle(s) (SCF_NOT_CONV).")
    if not finished:
        res["messages"].append("No 'Job completed' line: the run stopped early or is still running.")
    res["atoms"] = _final_structure(text)
    stress = re.findall(rf"Stress tensor Voigt\[x,y,z,yz,xz,xy\] \(kbar\):\s+(.*)", text)
    if stress:
        res["stress_kbar"] = [float(x) for x in stress[-1].split()[:6]]
    # charts
    charts = []
    if len(eks) > 1:
        charts.append({
            "title": "Relaxation: energy per step", "xlabel": "geometry step", "ylabel": "E_KS - final (eV)",
            "series": [{"label": "E_KS", "x": list(range(len(eks))), "y": [e - eks[-1] for e in eks]}],
            "markers": True,
        })
        if len(fmax) > 1:
            # each step prints Max twice (total and constrained); keep one per step
            per = fmax[::2] if len(fmax) == 2 * len(eks) else fmax
            charts.append({
                "title": "Relaxation: largest force", "xlabel": "geometry step", "ylabel": "max force (eV/Å)",
                "series": [{"label": "max |F|", "x": list(range(len(per))), "y": per}], "markers": True,
                "logy": True,
            })
    if scf_runs:
        last = scf_runs[-1]
        if len(last) > 1:
            ref = last[-1][2]
            charts.append({
                "title": "Last SCF cycle", "xlabel": "SCF iteration", "ylabel": "|F - F_final| (eV)",
                "series": [{"label": "free energy", "x": [r[0] for r in last[:-1]],
                            "y": [max(abs(r[2] - ref), 1e-8) for r in last[:-1]]}],
                "markers": True, "logy": True,
            })
    res["charts"] = charts
    mull = _mulliken(text, res["atoms"])
    if mull:
        res["tables"] = [mull]
    return res


def _final_structure(text: str) -> Atoms | None:
    """Last coordinates (outcoor) with the last cell (outcell)."""
    cells = list(re.finditer(r"outcell: Unit cell vectors \(Ang\):\n((?:\s+" + _F + r"\s+" + _F + r"\s+" + _F + r"\n){3})", text))
    blocks = list(re.finditer(r"outcoor: ([^\n]*)atomic coordinates \((\w+)\):\s*\n", text, re.I))
    if not blocks:
        return None
    b = blocks[-1]
    unit = b.group(2).lower()
    rows = []
    for line in text[b.end():].splitlines():
        p = line.split()
        if len(p) < 6:
            break
        try:
            rows.append(([float(p[0]), float(p[1]), float(p[2])], p[5]))
        except ValueError:
            break
    if not rows:
        return None
    cell = None
    if cells:
        cell = np.array([[float(x) for x in ln.split()] for ln in cells[-1].group(1).strip().splitlines()])
    syms = [_symbol(s) for _, s in rows]
    xyz = np.array([r for r, _ in rows])
    if unit.startswith("frac"):
        if cell is None:
            return None
        return Atoms(syms, scaled_positions=xyz, cell=cell, pbc=True)
    if unit.startswith("bohr"):
        xyz = xyz * C.BOHR_ANG
    return Atoms(syms, positions=xyz, cell=cell, pbc=cell is not None)


def _symbol(label: str) -> str:
    """Element from a Siesta species label such as 'Fe_nc' or 'O.gga'."""
    m = re.match(r"([A-Z][a-z]?)", label)
    if not m or m.group(1) not in atomic_numbers:
        raise ValueError(f"Cannot tell the element of species label {label!r}")
    return m.group(1)


def _mulliken(text: str, atoms: Atoms | None) -> dict | None:
    """Total Mulliken populations per atom from the last 'mulliken:' block (spin summed)."""
    i = text.rfind("mulliken: Atomic and Orbital Populations")
    if i < 0:
        return None
    part = text[i:]
    end = part.find("mulliken: Qtot")
    part = part[: end if end > 0 else 20000]
    sections = re.split(r"mulliken: Spin (UP|DOWN)", part)
    pops: dict[int, float] = {}
    chunks = [sections[0]] if len(sections) == 1 else [sections[k] for k in range(2, len(sections), 2)]
    for ch in chunks:
        for line in ch.splitlines():
            p = line.split()
            if len(p) >= 2 and p[0].isdigit():
                try:
                    pops[int(p[0])] = pops.get(int(p[0]), 0.0) + float(p[1])
                except ValueError:
                    pass
    if not pops:
        return None
    rows = []
    for k in sorted(pops):
        el = atoms.get_chemical_symbols()[k - 1] if atoms is not None and k <= len(atoms) else ""
        rows.append([k, el, round(pops[k], 3)])
    return {"title": "Mulliken valence populations (electrons)", "columns": ["#", "El", "population"], "rows": rows}


def read_bands(text: str) -> dict:
    """Parse a Siesta ``.bands`` file (format in the manual, 'Format of the .bands file')."""
    toks = text.split()
    pos = 0

    def take(n=1):
        nonlocal pos
        out = toks[pos:pos + n]
        pos += n
        return out

    ef = float(take()[0])
    take(2)  # kmin kmax
    take(2)  # emin emax
    nb, ns, nk = (int(x) for x in take(3))
    ks, bands = [], np.zeros((ns, nk, nb))
    for ik in range(nk):
        ks.append(float(take()[0]))
        vals = [float(x) for x in take(nb * ns)]
        bands[:, ik, :] = np.array(vals).reshape(ns, nb)
    ticks = []
    if pos < len(toks):
        nlines = int(take()[0])
        for _ in range(nlines):
            kpos = float(take()[0])
            lab = toks[pos] if pos < len(toks) else ""
            pos += 1
            lab = lab.strip("'\"")
            ticks.append([kpos, "Γ" if lab in ("\\Gamma", "Gamma", "G") else lab])
    rel = bands - ef
    occ = rel[rel <= 0]
    emp = rel[rel > 0]
    gap = None
    if occ.size and emp.size:
        vbm, cbm = float(occ.max()), float(emp.min())
        # metal if any band crosses the Fermi level
        crossing = any(
            (b.min() < -1e-3 and b.max() > 1e-3) for s in range(ns) for b in rel[s].T
        )
        gap = 0.0 if crossing else cbm - vbm
    series = []
    for s in range(ns):
        for b in range(nb):
            series.append({"label": ("up" if s == 0 else "down") if ns == 2 else "", "x": ks,
                           "y": [round(float(v), 4) for v in rel[s, :, b]],
                           "color": 0 if s == 0 else 1})
    return {
        "code": "siesta", "program": "Siesta (bands)", "kind": "bands", "converged": True,
        "energy": None, "fermi_level": ef, "band_gap": gap, "n_bands": nb, "n_spins": ns,
        "messages": [],
        "charts": [{
            "title": "Band structure", "xlabel": "k path", "ylabel": "E - E_F (eV)",
            "series": series, "ylim": [-6, 6], "xticks": ticks, "hline": 0, "legend": False,
        }],
    }


def read_dos(text: str) -> dict:
    """Parse a Siesta ``.DOS`` file: energy, DOS up, DOS down (manual)."""
    rows = []
    for line in text.splitlines():
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        try:
            rows.append([float(x) for x in p])
        except ValueError:
            continue
    a = np.array(rows)
    if a.ndim != 2 or a.shape[1] < 2:
        raise ValueError("Not a Siesta .DOS file (expected columns: energy, DOS up, DOS down)")
    series = [{"label": "spin up" if a.shape[1] > 2 else "DOS", "x": a[:, 0].tolist(), "y": a[:, 1].tolist()}]
    if a.shape[1] > 2 and np.any(a[:, 2] != a[:, 1]):
        series.append({"label": "spin down", "x": a[:, 0].tolist(), "y": (-a[:, 2]).tolist()})
    return {
        "code": "siesta", "program": "Siesta (DOS)", "kind": "dos", "converged": True, "energy": None,
        "messages": ["Energies are as printed by Siesta: absolute, or relative to E_F when the block starts with EF."],
        "charts": [{"title": "Total density of states", "xlabel": "energy (eV)", "ylabel": "DOS (states/eV)",
                    "series": series, "vline": 0, "hline": 0}],
    }
