# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Schrödinger Jaguar: write a ``.in`` input and read Jaguar ``.out`` files.

Keywords follow the Jaguar command reference ("The gen Section of the Jaguar
Input File": molecular state, dftname, basis, geometry optimisation,
frequency, solvation, TDDFT and SCF keywords). The output reader was written
against real Jaguar 13.3 outputs.
"""

from __future__ import annotations

import re

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers

from . import _common as C

#: dftname values and the dispersion corrections Jaguar offers for each
#: (Jaguar command reference, "The dftname Keyword", tables 3-6).
FUNCTIONALS = {
    "B3LYP": ("B3LYP (hybrid GGA)", ["D3", "D3(BJ)", "D4"]),
    "PBE0": ("PBE0 (hybrid GGA)", ["D3", "D3(BJ)", "D4"]),
    "M06-2X": ("M06-2X (hybrid meta-GGA, main group)", ["D3"]),
    "M06": ("M06 (hybrid meta-GGA, transition metals)", ["D3", "D4"]),
    "wB97X-D": ("ωB97X-D (range separated, dispersion built in)", []),
    "CAM-B3LYP": ("CAM-B3LYP (range separated, excited states)", ["D3", "D3(BJ)", "D4"]),
    "r2SCAN": ("r2SCAN (meta-GGA)", ["D3(BJ)", "D4"]),
    "PBE": ("PBE (GGA)", ["D3", "D3(BJ)", "D4"]),
    "BP86": ("BP86 (GGA)", ["D3", "D3(BJ)", "D4"]),
    "HF": ("Hartree-Fock", []),
}

#: Basis sets (Jaguar "Basis Sets"; * / ** / + / ++ suffixes as in the reference).
BASES = [
    ("6-31G**", "6-31G** (Jaguar default, H-Kr)"),
    ("6-31+G**", "6-31+G** (diffuse, anions)"),
    ("6-311+G**", "6-311+G**"),
    ("LACVP**", "LACVP** (6-31G** + ECP for heavier atoms, metals)"),
    ("def2-SVP", "def2-SVP (ECP beyond Kr)"),
    ("def2-TZVP", "def2-TZVP (ECP beyond Kr)"),
    ("cc-pVDZ", "cc-pVDZ"),
    ("cc-pVTZ", "cc-pVTZ"),
]
#: Pople and Dunning sets above cover only up to Kr (Z = 36) in Jaguar's tables.
_LIGHT_ONLY = {"6-31G**", "6-31+G**", "6-311+G**", "cc-pVDZ", "cc-pVTZ"}

#: isolv values (Jaguar command reference, "Solvation Keywords", table 1).
SOLVATION = {"none": 0, "pbf": 2, "pcm": 7, "smd": 8}
SOLVENTS = [
    "water", "methanol", "ethanol", "acetonitrile", "dimethylsulfoxide", "N,N-dimethylformamide",
    "dichloromethane", "chloroform", "tetrahydrofuran", "toluene", "benzene", "acetone",
    "diethyl_ether", "n-hexane", "cyclohexane", "1,4-dioxane", "pyridine", "ethyl_ethanoate",
]

SCHEMA = [
    C.field("task", "Calculation", "select", "opt", [
        ("sp", "Single point energy"),
        ("opt", "Geometry optimisation (igeopt=1)"),
        ("optfreq", "Optimisation + frequencies"),
        ("freq", "Frequencies only (ifreq=1)"),
        ("ts", "Transition state search (igeopt=2)"),
    ]),
    C.field("functional", "Method", "select", "B3LYP", [(k, v[0]) for k, v in FUNCTIONALS.items()]),
    C.field("dispersion", "Dispersion", "select", "D3", [
        ("none", "none"), ("D3", "D3"), ("D3(BJ)", "D3(BJ)"), ("D4", "D4"),
    ], help="Appended to the functional, e.g. B3LYP-D3. Only the corrections Jaguar has for that functional are offered.",
        filter={"key": "functional", "allowed": {k: ["none", *v[1]] for k, v in FUNCTIONALS.items()}}),
    C.field("basis", "Basis set", "select", "6-31G**", BASES),
    C.field("charge", "Total charge (molchg)", "number", 0, step=1),
    C.field("multiplicity", "Spin multiplicity (multip)", "number", 1, step=1, min=1),
    C.field("reference", "Reference", "select", "auto", [
        ("auto", "Automatic (restricted if closed shell, unrestricted otherwise)"),
        ("restricted", "Restricted / restricted open-shell (iuhf=0)"),
        ("unrestricted", "Unrestricted (iuhf=1)"),
    ]),
    C.field("solvation", "Solvent model", "select", "none", [
        ("none", "Gas phase"), ("pbf", "PBF (Poisson-Boltzmann, isolv=2)"),
        ("pcm", "PCM (isolv=7)"), ("smd", "SMD (isolv=8)"),
    ]),
    C.field("solvent", "Solvent", "select", "water", SOLVENTS, when={"solvation": ["pbf", "pcm", "smd"]}),
    C.field("nroot", "Excited states (TDDFT roots)", "number", 0, step=1, min=0,
            help="itddft=1 with nroot states; 0 = none."),
    C.field("tda", "Tamm-Dancoff approximation", "check", False, when={"nroot": "nonzero"}),
    C.field("ir", "IR intensities", "check", True, when={"task": ["optfreq", "freq"]},
            help="irder=1. Jaguar sets it anyway for HF/DFT frequencies; written explicitly for clarity."),
    C.field("mulliken", "Mulliken charges", "check", True),
    C.field("maxitg", "Max. optimisation steps (maxitg)", "number", 100, step=10, min=1,
            when={"task": ["opt", "optfreq", "ts"]}, help="Jaguar default 100."),
    C.field("maxit", "Max. SCF iterations (maxit)", "number", 48, step=10, min=1,
            help="Jaguar default 48."),
    C.field("symmetry", "Use point-group symmetry", "check", True,
            help="Off writes isymm=0, useful when a structure should break symmetry."),
]

SPEC = {
    "label": "Jaguar",
    "subtitle": "Schrödinger, molecules",
    "periodic": False,
    "schema": SCHEMA,
    "manual": "https://learn.schrodinger.com/",
}


def dftname(functional: str, dispersion: str) -> str | None:
    """The Jaguar method keyword, or None for Hartree-Fock (no dftname)."""
    if functional not in FUNCTIONALS:
        raise ValueError(f"Unknown method {functional!r}")
    allowed = FUNCTIONALS[functional][1]
    if functional == "HF":
        if dispersion:
            raise ValueError("Jaguar's dispersion corrections are for DFT functionals, not Hartree-Fock.")
        return None
    if dispersion:
        if dispersion not in allowed:
            have = ", ".join(allowed) if allowed else "none (dispersion is built in or not parametrised)"
            raise ValueError(f"Jaguar offers {have} for {functional}, not {dispersion}.")
        return f"{functional}-{dispersion}"
    return functional


def write(atoms: Atoms, options: dict | None = None, name: str | None = None):
    """Return ``({filename: text}, notes)`` for a Jaguar job of ``atoms``."""
    o = C.merged(SCHEMA, options)
    label = C.safe_label(name)
    notes: list[str] = []
    if len(atoms) == 0:
        raise ValueError("The structure has no atoms.")
    if atoms.pbc.any():
        notes.append("Jaguar is a molecular code: the periodic cell is ignored and the atoms are treated as a cluster.")
    charge = int(float(o["charge"]))
    mult = int(float(o["multiplicity"]))
    if mult < 1:
        raise ValueError("Multiplicity must be 1 or more.")
    C.check_parity(atoms, charge, mult - 1)
    disp = o.get("dispersion") or ""
    if not (options or {}).get("dispersion") and disp not in FUNCTIONALS.get(o["functional"], ("", []))[1]:
        disp = ""  # the default D3 does not exist for this method; only an explicit choice is an error
    method = dftname(o["functional"], "" if disp == "none" else disp)
    basis = o["basis"]
    zmax = int(atoms.numbers.max())
    if basis in _LIGHT_ONLY and zmax > 36:
        raise ValueError(
            f"{basis} has no functions for elements heavier than Kr in Jaguar. "
            "Use LACVP**, def2-SVP or def2-TZVP, which add an effective core potential."
        )
    task = o["task"]
    gen: list[tuple[str, str]] = []
    if method:
        gen.append(("dftname", method))
    gen.append(("basis", basis))
    gen.append(("molchg", str(charge)))
    gen.append(("multip", str(mult)))
    ref = o["reference"]
    if ref == "restricted":
        gen.append(("iuhf", "0"))
    elif ref == "unrestricted":
        gen.append(("iuhf", "1"))
    if task in ("opt", "optfreq"):
        gen.append(("igeopt", "1"))
    elif task == "ts":
        gen.append(("igeopt", "2"))
        notes.append("Transition-state search: start from a guess close to the saddle point. Add ifreq=1 afterwards to confirm one imaginary mode.")
    if task in ("opt", "optfreq", "ts"):
        gen.append(("maxitg", str(int(float(o["maxitg"])))))
    if task in ("optfreq", "freq"):
        gen.append(("ifreq", "1"))
        if C.as_bool(o["ir"]):
            gen.append(("irder", "1"))
    solv = o["solvation"]
    if solv != "none":
        if solv not in SOLVATION:
            raise ValueError(f"Unknown solvent model {solv!r}")
        gen.append(("isolv", str(SOLVATION[solv])))
        gen.append(("solvent", o["solvent"]))
    nroot = int(float(o["nroot"] or 0))
    if nroot:
        gen.append(("itddft", "1"))
        gen.append(("nroot", str(nroot)))
        if C.as_bool(o["tda"]):
            gen.append(("itda", "1"))
    if C.as_bool(o["mulliken"]):
        gen.append(("mulken", "1"))
    if int(float(o["maxit"])) != 48:
        gen.append(("maxit", str(int(float(o["maxit"])))))
    if not C.as_bool(o["symmetry"]):
        gen.append(("isymm", "0"))
    lines = [f"{k}={v}" for k, v in gen]
    zmat = []
    counts: dict[str, int] = {}
    for s, r in zip(atoms.get_chemical_symbols(), atoms.positions, strict=True):
        counts[s] = counts.get(s, 0) + 1
        zmat.append(f"{s + str(counts[s]):<6s} {r[0]:18.10f} {r[1]:18.10f} {r[2]:18.10f}")
    text = (
        f"&gen\n" + "\n".join(lines) + "\n&\n"
        "&zmat\n" + "\n".join(zmat) + "\n&\n"
    )
    notes.append(f"Run with:  $SCHRODINGER/jaguar run {label}.in   (output: {label}.out)")
    if mult > 1 and ref == "auto":
        notes.append("Open shell: Jaguar runs it unrestricted (iuhf=2 default). Check <S**2> in the output for spin contamination.")
    return {f"{label}.in": text}, notes


# =========================================================================== reading

_F = r"[-+]?\d+\.\d*(?:[EeDd][-+]?\d+)?"


def is_jaguar_output(text: str) -> bool:
    return bool(re.search(r"Jaguar version\s+\d", text)) or "start of program pre" in text


def _geometry_after(text: str, header: str) -> list[Atoms]:
    """Every Cartesian geometry printed after ``header`` (angstroms)."""
    out = []
    for m in re.finditer(re.escape(header) + r"\s*\n\s+angstroms\s*\n\s+atom\s+x\s+y\s+z\s*\n", text):
        syms, xyz = [], []
        for line in text[m.end():].splitlines():
            p = line.split()
            if len(p) != 4:
                break
            try:
                xyz.append([float(p[1]), float(p[2]), float(p[3])])
            except ValueError:
                break
            mm = re.match(r"([A-Z][a-z]?)", p[0])
            el = mm.group(1) if mm else ""
            if el not in atomic_numbers:
                el = el[0]
            syms.append(el)
        if syms:
            out.append(Atoms(syms, positions=xyz))
    return out


def read_output(text: str) -> dict:
    """Parse a Jaguar output (``.out``). Energies in hartree and eV."""
    res: dict = {"code": "jaguar", "program": "Jaguar", "messages": []}
    m = re.search(r"Jaguar version\s+([\d.]+),\s*release\s*(\d+)", text)
    res["version"] = f"{m.group(1)} (release {m.group(2)})" if m else None
    scfe = re.findall(rf"SCFE: SCF energy:\s+(\S+)\s+({_F})\s+hartrees\s+iterations:\s+(\d+)", text)
    if scfe:
        res["method"] = scfe[-1][0]
        e_h = float(scfe[-1][1])
        res["energy_hartree"] = e_h
        res["energy"] = e_h * C.HARTREE_EV
    else:
        tot = re.findall(rf"\(N\)\s+Total energy\.+\s+({_F})", text)
        e_h = float(tot[-1]) if tot else None
        res["energy_hartree"] = e_h
        res["energy"] = e_h * C.HARTREE_EV if e_h is not None else None
    sol = re.findall(rf"Solvation energy\.*\s+({_F})", text)
    if sol:
        res["solvation_energy_hartree"] = float(sol[-1])
    gas = re.findall(rf"\(O\)\s+Gas phase energy\.+\s+({_F})", text)
    if gas:
        res["gas_phase_energy_hartree"] = float(gas[-1])
    # frontier orbitals
    homo = re.findall(rf"^\s*(Alpha |Beta )?HOMO energy:\s+({_F})", text, re.M)
    lumo = re.findall(rf"^\s*(Alpha |Beta )?LUMO energy:\s+({_F})", text, re.M)
    if homo:
        res["homo_hartree"] = {(k.strip().lower() or "total"): float(v) for k, v in homo[-2:]}
    if lumo:
        res["lumo_hartree"] = {(k.strip().lower() or "total"): float(v) for k, v in lumo[-2:]}
    s2 = re.findall(rf"<S\*\*2>\s*\.\.\.\s*({_F})", text)
    if s2:
        res["s_squared"] = float(s2[-1])
    # geometry optimisation
    steps = [float(x) for x in re.findall(rf"Geometry optimization step\s+\d+\s*\n\s*Total energy:\s+({_F})\s+hartrees", text)]
    res["n_ionic_steps"] = len(steps) or None
    gopt = bool(steps) or "start of program geopt" in text
    complete = "Geometry optimization complete" in text
    finished = bool(re.search(r"^Job \S+ completed on", text, re.M))
    scf_fail = bool(re.search(r"SCF failed to converge|failed to converge", text, re.I))
    if gopt:
        res["converged"] = complete and finished and not scf_fail
        if not complete:
            res["messages"].append("The geometry optimisation did not report 'Geometry optimization complete'.")
    else:
        res["converged"] = finished and not scf_fail and res["energy"] is not None
    if not finished:
        res["messages"].append("No 'Job ... completed' line: the run stopped early or is still running.")
    if scf_fail:
        res["messages"].append("Jaguar reports an SCF convergence failure.")
    gmax = [float(x) for x in re.findall(rf"gradient maximum:\s+({_F})", text)]
    if gmax:
        res["max_gradient_hartree_bohr"] = gmax[-1]
        res["max_force"] = gmax[-1] * C.HARTREE_EV / C.BOHR_ANG
    geos = (_geometry_after(text, "final geometry:") or _geometry_after(text, "new geometry:")
            or _geometry_after(text, "Symmetrized geometry:") or _geometry_after(text, "Input geometry:"))
    res["atoms"] = geos[-1] if geos else None
    charts, tables = [], []
    if len(steps) > 1:
        charts.append({
            "title": "Optimisation: energy per step", "xlabel": "step", "ylabel": "E - E_final (kcal/mol)",
            "series": [{"label": "energy", "x": list(range(1, len(steps) + 1)),
                        "y": [(e - steps[-1]) * 627.5094740631 for e in steps]}], "markers": True,
        })
        if len(gmax) > 1:
            charts.append({
                "title": "Optimisation: largest gradient", "xlabel": "step", "ylabel": "hartree/bohr",
                "series": [{"label": "gradient maximum", "x": list(range(1, len(gmax) + 1)), "y": gmax}],
                "markers": True, "logy": True,
            })
    # orbital energies (last block)
    orb = _orbitals(text)
    if orb:
        charts.append(orb)
    # frequencies
    freqs, ints = [], []
    for blk in re.finditer(r"^\s+frequencies\s+(.*)$", text, re.M):
        freqs += [float(x) for x in blk.group(1).split()]
    for blk in re.finditer(r"^\s+intensities\s+(.*)$", text, re.M):
        ints += [float(x) for x in blk.group(1).split()]
    if freqs:
        res["frequencies_cm1"] = freqs
        nimag = re.findall(r"Number of imaginary frequencies:\s+(\d+)", text)
        res["n_imaginary"] = int(nimag[-1]) if nimag else sum(f < 0 for f in freqs)
        if res["n_imaginary"]:
            res["messages"].append(f"{res['n_imaginary']} imaginary frequency(ies): not a minimum (fine for a transition state if exactly one).")
        if ints and len(ints) == len(freqs):
            res["ir_intensities_km_mol"] = ints
            x = np.linspace(0, max(4000.0, max(freqs) + 200), 2000)
            y = np.zeros_like(x)
            for f, i in zip(freqs, ints, strict=True):
                if f > 0:
                    y += i * (10.0 / np.pi) / ((x - f) ** 2 + 10.0 ** 2)  # Lorentzian, HWHM 10 cm-1
            charts.append({
                "title": "IR spectrum (Lorentzian, HWHM 10 cm⁻¹)", "xlabel": "wavenumber (cm⁻¹)",
                "ylabel": "intensity (arb.)", "series": [{"label": "IR", "x": np.round(x, 1).tolist(),
                                                          "y": np.round(y, 5).tolist()}],
                "sticks": [[f, i] for f, i in zip(freqs, ints, strict=True)], "xreverse": True,
            })
        tables.append({"title": "Vibrational frequencies", "columns": ["#", "cm⁻¹", "IR (km/mol)"],
                       "rows": [[k + 1, f, ints[k] if k < len(ints) else None] for k, f in enumerate(freqs)]})
    # thermochemistry
    thermo = {}
    zpe = re.findall(rf"zero point energy \(ZPE\):\s+({_F})\s+kcal/mol", text, re.I)
    if zpe:
        thermo["ZPE (kcal/mol)"] = float(zpe[-1])
    for key, pat in (("U total (hartree)", r"Total internal energy, Utot.*?:\s+(" + _F + r")"),
                     ("H total (hartree)", r"Total enthalpy, Htot.*?:\s+(" + _F + r")"),
                     ("G total (hartree)", r"Total Gibbs free energy, Gtot.*?:\s+(" + _F + r")")):
        mm = re.findall(pat, text)
        if mm:
            thermo[key] = float(mm[-1])
    if thermo:
        res["thermochemistry"] = thermo
        tables.append({"title": "Thermochemistry (298.15 K, 1 atm unless set otherwise)",
                       "columns": ["quantity", "value"], "rows": [[k, v] for k, v in thermo.items()]})
    # excited states
    exc = []
    for mm in re.finditer(rf"Excited State\s+(\d+):\s+({_F})\s+eV\s+({_F})\s+nm(.*?)(?=Excited State\s+\d+:|\Z)", text, re.S):
        f = re.search(rf"Oscillator strength, f=\s*({_F})", mm.group(4))
        exc.append({"index": int(mm.group(1)), "energy_ev": float(mm.group(2)),
                    "wavelength_nm": float(mm.group(3)), "f_osc": float(f.group(1)) if f else None,
                    "transitions": []})
    if exc:
        res["excitations"] = exc
    # Mulliken charges
    mull = _mulliken(text)
    if mull:
        tables.append(mull)
    dip = re.findall(rf"Dipole Moments \(Debye\).*?Tot=\s*({_F})", text, re.S)
    if not dip:
        dip = re.findall(rf"^\s*dipole moment.*?total\s*=?\s*({_F})", text, re.M | re.I)
    if dip:
        res["dipole_debye"] = float(dip[-1])
    res["charts"] = charts
    res["tables"] = tables
    return res


def _orbitals(text: str) -> dict | None:
    """Level diagram of the last 'Orbital energies' block (hartree -> eV)."""
    blocks = list(re.finditer(r"(Alpha |Beta )?Orbital energies(?:/symmetry label)?.*?\n((?:\s+" + _F + r"(?:\s+\w+)?.*\n)+)", text))
    if not blocks:
        return None
    homo = re.findall(rf"^\s*(?:Alpha )?HOMO energy:\s+({_F})", text, re.M)
    ref = float(homo[-1]) if homo else None
    last = blocks[-1].group(2)
    es = [float(x) for x in re.findall(_F, last)]
    if not es:
        return None
    ev = [e * C.HARTREE_EV for e in es]
    near = [v for v in ev if ref is None or abs(v - ref * C.HARTREE_EV) < 15]
    occ_cut = ref * C.HARTREE_EV if ref is not None else None
    return {
        "title": "Orbital energies near the gap", "xlabel": "", "ylabel": "energy (eV)", "levels": [
            {"e": round(v, 3), "occ": occ_cut is not None and v <= occ_cut + 1e-6} for v in near
        ],
    }


def _mulliken(text: str) -> dict | None:
    i = text.rfind("Atomic charges from Mulliken population analysis")
    if i < 0:
        return None
    labels, charges = [], []
    for line in text[i:].splitlines()[1:200]:
        p = line.split()
        if not p:
            continue
        if p[0] == "Atom":
            labels += p[1:]
        elif p[0] == "Charge":
            charges += [float(x) for x in p[1:]]
        elif p[0] == "sum":
            break
    if not charges or len(labels) != len(charges):
        return None
    return {"title": "Mulliken charges (e)", "columns": ["atom", "charge"],
            "rows": [[lab, q] for lab, q in zip(labels, charges, strict=True)]}
