# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""QuantumATK: write a plain ``atkpython`` script and read its results.

Every class, argument and default used in the script is taken from the
QuantumATK reference manual (docs.quantumatk.com/manual/Types/...):
MoleculeConfiguration, BulkConfiguration, UnitCell, LCAOCalculator,
PlaneWaveCalculator, NumericalAccuracyParameters, IterationControlParameters,
MonkhorstPackGrid, FermiDirac, GrimmeDFTD3, InitialSpin, OptimizeGeometry,
TotalEnergy, Forces, Bandstructure, DensityOfStates, MullikenPopulation,
DynamicalMatrix, VibrationalMode and nlsave. Element names are those of the
manual's "Atomic data" table, and LCAO basis sets use the documented
``BasisGGAPseudoDojo.<Element>_<Medium|High|Ultra>`` form.

The script saves everything to ``<name>.hdf5`` for NanoLab and also writes
``<name>_summary.json`` (energies, forces, geometry, bands, DOS, modes) that
Reticore Studio reads.
"""

from __future__ import annotations

import json
import re

import numpy as np
from ase import Atoms

from . import _common as C

#: QuantumATK element names (manual, "Atomic data", Table "Atomic data").
ATK_NAMES = dict(s.split(":") for s in (
    "H:Hydrogen He:Helium Li:Lithium Be:Beryllium B:Boron C:Carbon N:Nitrogen O:Oxygen F:Fluorine "
    "Ne:Neon Na:Sodium Mg:Magnesium Al:Aluminium Si:Silicon P:Phosphorus S:Sulfur Cl:Chlorine "
    "Ar:Argon K:Potassium Ca:Calcium Sc:Scandium Ti:Titanium V:Vanadium Cr:Chromium Mn:Manganese "
    "Fe:Iron Co:Cobalt Ni:Nickel Cu:Copper Zn:Zinc Ga:Gallium Ge:Germanium As:Arsenic Se:Selenium "
    "Br:Bromine Kr:Krypton Rb:Rubidium Sr:Strontium Y:Yttrium Zr:Zirconium Nb:Niobium Mo:Molybdenum "
    "Tc:Technetium Ru:Ruthenium Rh:Rhodium Pd:Palladium Ag:Silver Cd:Cadmium In:Indium Sn:Tin "
    "Sb:Antimony Te:Tellurium I:Iodine Xe:Xenon Cs:Caesium Ba:Barium La:Lanthanum Ce:Cerium "
    "Pr:Praseodymium Nd:Neodymium Pm:Promethium Sm:Samarium Eu:Europium Gd:Gadolinium Tb:Terbium "
    "Dy:Dysprosium Ho:Holmium Er:Erbium Tm:Thulium Yb:Ytterbium Lu:Lutetium Hf:Hafnium Ta:Tantalum "
    "W:Tungsten Re:Rhenium Os:Osmium Ir:Iridium Pt:Platinum Au:Gold Hg:Mercury Tl:Thallium Pb:Lead "
    "Bi:Bismuth Po:Polonium At:Astatine Rn:Radon Fr:Francium Ra:Radium Ac:Actinium Th:Thorium "
    "Pa:Protactinium U:Uranium Np:Neptunium Pu:Plutonium Am:Americium Cm:Curium"
).split())

#: Functional -> (non-polarised, spin-polarised) QuantumATK objects. All names
#: appear in the manual (GrimmeDFTD3 lists them as valid exchange_correlation values).
FUNCTIONALS = {
    "PBE": ("GGA.PBE", "SGGA.PBE", "PBE (GGA)"),
    "RPBE": ("GGA.RPBE", "SGGA.RPBE", "RPBE (GGA)"),
    "BLYP": ("GGA.BLYP", "SGGA.BLYP", "BLYP (GGA)"),
    "HSE06": ("HybridGGA.HSE06", "HybridSGGA.HSE06", "HSE06 (hybrid, band gaps)"),
    "PBE0": ("HybridGGA.PBE0", "HybridSGGA.PBE0", "PBE0 (hybrid)"),
    "B3LYP": ("HybridGGA.B3LYP", "HybridSGGA.B3LYP", "B3LYP (hybrid)"),
}

SCHEMA = [
    C.field("task", "Calculation", "select", "relax", [
        ("energy", "Single point (total energy, forces)"),
        ("relax", "Optimise atoms (OptimizeGeometry)"),
        ("cellrelax", "Optimise atoms and cell"),
    ]),
    C.field("method", "Calculator", "select", "lcao", [
        ("lcao", "LCAO (LCAOCalculator, fast, default)"),
        ("pw", "Plane waves (PlaneWaveCalculator, crystals only)"),
    ]),
    C.field("functional", "Functional", "select", "PBE", [(k, v[2]) for k, v in FUNCTIONALS.items()]),
    C.field("d3", "Grimme DFT-D3 dispersion", "check", False,
            help="GrimmeDFTD3(exchange_correlation=...) as correction_extension; parameters chosen for the functional."),
    C.field("basis", "LCAO basis (PseudoDojo)", "select", "Medium", [
        ("Medium", "Medium (QuantumATK default)"), ("High", "High"), ("Ultra", "Ultra"),
    ], when={"method": ["lcao"]}),
    C.field("mesh_cutoff", "Density mesh cutoff (Hartree)", "number", 75, step=5, min=20,
            help="NumericalAccuracyParameters(density_mesh_cutoff). Studio starts at 75 Ha; raise it for hard elements and test convergence.",
            when={"method": ["lcao"]}),
    C.field("wf_cutoff", "Wave-function cutoff (Hartree)", "number", 40, step=5, min=10,
            help="PlaneWaveCalculator(wave_function_cutoff). The density mesh is set to 4x this value.",
            when={"method": ["pw"]}),
    C.field("charge", "Total charge", "number", 0, step=1),
    C.field("multiplicity", "Spin multiplicity", "number", 1, step=1, min=1,
            help="Above 1 the run is spin polarised with fixed_spin_moment = multiplicity - 1."),
    C.field("spin", "Spin", "select", "auto", [
        ("auto", "Automatic (polarised if multiplicity > 1)"),
        ("unpolarized", "Non-polarised"),
        ("polarized", "Spin polarised, free moment (InitialSpin on metal atoms)"),
    ]),
    C.field("kpts", "k-points", "text", "", placeholder="auto, e.g. 4 4 1",
            help="MonkhorstPackGrid. Auto uses about 25 Å / lattice length, and 1 along vacuum."),
    C.field("temperature", "Electron temperature (K)", "number", 300, step=100, min=0,
            help="FermiDirac(T*Kelvin) occupation broadening. 300 K suits most systems; use more for hard-to-converge metals."),
    C.field("max_force", "Force tolerance (eV/Å)", "number", 0.05, step=0.01, min=0.001,
            help="OptimizeGeometry max_forces; 0.05 eV/Å is the QuantumATK default.",
            when={"task": ["relax", "cellrelax"]}),
    C.field("max_stress", "Stress tolerance (GPa)", "number", 0.1, step=0.05, min=0.001,
            help="max_stress; 0.1 GPa is the QuantumATK default.", when={"task": ["cellrelax"]}),
    C.field("max_steps", "Max. optimisation steps", "number", 200, step=10, min=1,
            when={"task": ["relax", "cellrelax"]}),
    C.field("bands", "Band structure (crystals)", "check", False),
    C.field("dos", "Density of states", "check", True),
    C.field("mulliken", "Mulliken populations", "check", True),
    C.field("vibrations", "Vibrational modes (molecules)", "check", False,
            help="DynamicalMatrix by finite differences, then VibrationalMode. Costs 6N extra force calculations."),
    C.field("scf_steps", "Max. SCF steps", "number", 100, step=50, min=10,
            help="IterationControlParameters(max_steps); 100 is the default."),
]

SPEC = {
    "label": "QuantumATK",
    "subtitle": "atkpython script, molecules and crystals",
    "periodic": False,
    "any": True,
    "schema": SCHEMA,
    "manual": "https://docs.quantumatk.com/manual/NLRefMan.html",
}


def _is_metal(sym: str) -> bool:
    from ase.data import atomic_numbers

    z = atomic_numbers[sym]
    return 21 <= z <= 30 or 39 <= z <= 48 or 57 <= z <= 80 or 89 <= z <= 103


def _vec(v) -> str:
    return "[" + ", ".join(f"{x:.8f}" for x in v) + "]"


def write(atoms: Atoms, options: dict | None = None, name: str | None = None):
    """Return ``({filename: text}, notes)`` for a QuantumATK job of ``atoms``."""
    o = C.merged(SCHEMA, options)
    label = C.safe_label(name)
    notes: list[str] = []
    if len(atoms) == 0:
        raise ValueError("The structure has no atoms.")
    syms = atoms.get_chemical_symbols()
    for s in set(syms):
        if s not in ATK_NAMES:
            raise ValueError(f"QuantumATK has no built-in element {s}.")
    bulk = bool(atoms.pbc.any())
    method = o["method"]
    task = o["task"]
    if method == "pw" and not bulk:
        raise ValueError("The QuantumATK plane-wave calculator is for crystals (BulkConfiguration). Use LCAO for molecules.")
    if task == "cellrelax" and not bulk:
        raise ValueError("A cell optimisation needs a crystal.")
    charge = int(float(o["charge"]))
    mult = int(float(o["multiplicity"]))
    unpaired = mult - 1
    C.check_parity(atoms, charge, unpaired)
    spin = o["spin"]
    if spin == "auto":
        spin = "polarized" if unpaired else "unpolarized"
    if spin == "unpolarized" and unpaired:
        raise ValueError("A multiplicity above 1 needs a spin-polarised run.")
    polarized = spin == "polarized"
    fkey = o["functional"]
    if fkey not in FUNCTIONALS:
        raise ValueError(f"Unknown functional {fkey!r}")
    xc = FUNCTIONALS[fkey][1 if polarized else 0]
    hybrid = xc.startswith("Hybrid")
    kpts = C.parse_kpts(o["kpts"], atoms) if bulk else (1, 1, 1)
    d3 = C.as_bool(o["d3"])
    bands = C.as_bool(o["bands"]) and bulk
    if C.as_bool(o["bands"]) and not bulk:
        notes.append("Band structure skipped: molecules have no bands. The DOS shows their levels.")
    vib = C.as_bool(o["vibrations"]) and not bulk
    if C.as_bool(o["vibrations"]) and bulk:
        notes.append("Vibrational modes are only set up for molecules here; use a phonon study in NanoLab for crystals.")
    temp = float(o["temperature"])
    out_h5 = f"{label}.hdf5"
    out_js = f"{label}_summary.json"

    L: list[str] = []
    a = L.append
    a(f"# QuantumATK script written by Reticore Studio for {name or label}")
    a(f"# Run:      atkpython {label}.py > {label}.log")
    a(f"# Parallel: mpiexec -n 8 atkpython {label}.py > {label}.log")
    a(f"# Results:  {out_h5} (NanoLab) and {out_js} (Reticore Studio > Results)")
    a("import json")
    a("import numpy")
    a("")
    a("# ------------------------------------------------------------------ structure")
    uniq = list(dict.fromkeys(syms))
    a("elements = [" + ", ".join(ATK_NAMES[s] for s in syms) + "]")
    a("cartesian_coordinates = [")
    for r in atoms.positions:
        a(f"    {_vec(r)},")
    a("] * Angstrom")
    if bulk:
        c = atoms.cell
        a(f"vector_a = {_vec(c[0])} * Angstrom")
        a(f"vector_b = {_vec(c[1])} * Angstrom")
        a(f"vector_c = {_vec(c[2])} * Angstrom")
        a("lattice = UnitCell(vector_a, vector_b, vector_c)")
        a("configuration = BulkConfiguration(")
        a("    bravais_lattice=lattice,")
        a("    elements=elements,")
        a("    cartesian_coordinates=cartesian_coordinates,")
        a(")")
    else:
        a("configuration = MoleculeConfiguration(")
        a("    elements=elements,")
        a("    cartesian_coordinates=cartesian_coordinates,")
        a(")")
    a("")
    a("# ------------------------------------------------------------------ calculator")
    a(f"exchange_correlation = {xc}")
    a(f"k_point_sampling = MonkhorstPackGrid(na={kpts[0]}, nb={kpts[1]}, nc={kpts[2]})")
    if method == "lcao":
        a("numerical_accuracy_parameters = NumericalAccuracyParameters(")
        a(f"    density_mesh_cutoff={float(o['mesh_cutoff']):g} * Hartree,")
    else:
        wf = float(o["wf_cutoff"])
        a("numerical_accuracy_parameters = NumericalAccuracyParameters(")
        a(f"    density_mesh_cutoff={4 * wf:g} * Hartree,")
    a("    k_point_sampling=k_point_sampling,")
    a(f"    occupation_method=FermiDirac({temp:g} * Kelvin),")
    a(")")
    a(f"iteration_control_parameters = IterationControlParameters(max_steps={int(float(o['scf_steps']))})")
    kw = [
        "exchange_correlation=exchange_correlation",
        "numerical_accuracy_parameters=numerical_accuracy_parameters",
        "iteration_control_parameters=iteration_control_parameters",
    ]
    if method == "lcao":
        size = o["basis"]
        if size not in ("Medium", "High", "Ultra"):
            raise ValueError("Basis must be Medium, High or Ultra")
        a("basis_set = [")
        for s in uniq:
            a(f"    BasisGGAPseudoDojo.{ATK_NAMES[s]}_{size},")
        a("]")
        kw.insert(0, "basis_set=basis_set")
    else:
        kw.insert(0, f"wave_function_cutoff={float(o['wf_cutoff']):g} * Hartree")
    if charge:
        kw.append(f"charge={charge:.1f}")
    if unpaired:
        kw.append(f"fixed_spin_moment={float(unpaired):.1f}")
    if d3:
        a(f"correction_extension = GrimmeDFTD3(exchange_correlation={xc})")
        kw.append("correction_extension=correction_extension")
    calc = "LCAOCalculator" if method == "lcao" else "PlaneWaveCalculator"
    a(f"calculator = {calc}(")
    for k in kw:
        a(f"    {k},")
    a(")")
    if polarized:
        spins = [1.0 if _is_metal(s) else 0.0 for s in syms] if any(_is_metal(s) for s in syms) else [1.0] * len(syms)
        a("# initial scaled spins (-1..1, fraction of the Hund's-rule moment)")
        a("initial_spin = InitialSpin(scaled_spins=[" + ", ".join(f"{x:.1f}" for x in spins) + "])")
        a("configuration.setCalculator(calculator, initial_spin=initial_spin)")
    else:
        a("configuration.setCalculator(calculator)")
    a(f"nlsave('{out_h5}', configuration)")
    a("")
    if task in ("relax", "cellrelax"):
        a("# ------------------------------------------------------------------ optimisation")
        a(f"max_forces = {float(o['max_force']):g} * eV / Angstrom")
        a("configuration = OptimizeGeometry(")
        a("    configuration,")
        a("    max_forces=max_forces,")
        if task == "cellrelax":
            a(f"    max_stress={float(o['max_stress']):g} * GPa,")
        a(f"    max_steps={int(float(o['max_steps']))},")
        a(f"    trajectory_filename='{out_h5}',")
        a("    trajectory_object_id='optimization_trajectory',")
        if bulk:
            a(f"    optimize_cell={task == 'cellrelax'},")
        a(")")
        a(f"nlsave('{out_h5}', configuration, object_id='optimized_configuration')")
        a("")
    a("# ------------------------------------------------------------------ analysis")
    a("total_energy = TotalEnergy(configuration)")
    a(f"nlsave('{out_h5}', total_energy)")
    a("forces = Forces(configuration)")
    a(f"nlsave('{out_h5}', forces)")
    a("f = forces.evaluate().inUnitsOf(eV / Angstrom)")
    a("summary = {")
    a("    'generator': 'reticore-studio quantumatk script',")
    a(f"    'task': '{task}', 'calculator': '{calc}', 'exchange_correlation': '{xc}',")
    a("    'energy_ev': float(total_energy.evaluate().inUnitsOf(eV)),")
    a("    'energy_components_ev': {k: float(v.inUnitsOf(eV)) for k, v in total_energy.components().items()},")
    a("    'scf_converged': bool(configuration.calculator().isConverged()),")
    a("    'forces_ev_ang': [[float(x) for x in row] for row in f],")
    a("    'max_force_ev_ang': float(max((sum(x * x for x in row)) ** 0.5 for row in f)),")
    a("    'symbols': [str(s) for s in configuration.symbols()],")
    a("    'positions_ang': [[float(x) for x in r] for r in configuration.cartesianCoordinates().inUnitsOf(Angstrom)],")
    if bulk:
        a("    'cell_ang': [[float(x) for x in v] for v in configuration.primitiveVectors().inUnitsOf(Angstrom)],")
    a("}")
    if task in ("relax", "cellrelax"):
        a("summary['optimization_converged'] = bool(summary['max_force_ev_ang'] <= float(max_forces.inUnitsOf(eV / Angstrom)))")
    spin_list = "[Spin.Up, Spin.Down]" if polarized else "[Spin.Up]"
    if bands:
        a("bandstructure = Bandstructure(configuration, points_per_segment=20)")
        a(f"nlsave('{out_h5}', bandstructure)")
        a("ef = bandstructure.fermiLevel().inUnitsOf(eV)")
        a("summary['fermi_level_ev'] = float(ef)")
        a("summary['bands_kpoints'] = [[float(x) for x in k] for k in bandstructure.kpoints()]")
        a(f"summary['bands_ev'] = [[[float(e) - ef for e in row] for row in bandstructure.evaluate(spin=s).inUnitsOf(eV)] for s in {spin_list}]")
        a("summary['valence_band_edge_ev'] = float(bandstructure.valenceBandEdge().inUnitsOf(eV))")
        a("summary['conduction_band_edge_ev'] = float(bandstructure.conductionBandEdge().inUnitsOf(eV))")
        a("summary['direct_gap_ev'] = float(bandstructure.directBandGap().inUnitsOf(eV))")
        a("summary['indirect_gap_ev'] = float(bandstructure.indirectBandGap().inUnitsOf(eV))")
    if C.as_bool(o["dos"]):
        dk = tuple(1 if k == 1 else 2 * k for k in kpts)
        if bulk:
            a(f"dos = DensityOfStates(configuration, kpoints=MonkhorstPackGrid({dk[0]}, {dk[1]}, {dk[2]}))")
        else:
            a("dos = DensityOfStates(configuration)")
        a(f"nlsave('{out_h5}', dos)")
        a("energies = numpy.linspace(-10.0, 6.0, 801) * eV   # relative to the Fermi level")
        a("summary['dos_energies_ev'] = [float(x) for x in energies.inUnitsOf(eV)]")
        a(f"summary['dos_per_ev'] = [[float(x) for x in dos.gaussianSpectrum(energies, spin=s, broadening=0.1 * eV).inUnitsOf(eV**-1)] for s in {spin_list}]")
    if C.as_bool(o["mulliken"]):
        a("mulliken_population = MullikenPopulation(configuration)")
        a(f"nlsave('{out_h5}', mulliken_population)")
        a("summary['mulliken_populations'] = [float(x) for x in mulliken_population.atoms(spin=Spin.Sum)]")
    if vib:
        a(f"dynamical_matrix = DynamicalMatrix(configuration, filename='{out_h5}', object_id='dynamical_matrix')")
        a("dynamical_matrix.update()")
        a("vibrational_mode = VibrationalMode(dynamical_matrix)")
        a(f"nlsave('{out_h5}', vibrational_mode)")
        a(f"summary['vibrational_energies_ev'] = [float(x) for x in vibrational_mode.evaluate().inUnitsOf(eV)]")
    a("")
    a("if processIsMaster():")
    a(f"    with open('{out_js}', 'w') as handle:")
    a("        json.dump(summary, handle, indent=1)")
    a("nlprint(total_energy)")
    text = "\n".join(L) + "\n"
    if hybrid and method == "lcao":
        notes.append("Hybrid functionals in LCAO are much slower than PBE; consider PBE geometry + hybrid single point.")
    if not bulk and C.as_bool(o["dos"]):
        notes.append("For a molecule the DOS is the Gaussian-broadened level spectrum (0.1 eV).")
    notes.append(f"Run with:  atkpython {label}.py > {label}.log, then open {out_js} in Results.")
    return {f"{label}.py": text}, notes


# =========================================================================== reading


def is_summary(text: str) -> bool:
    return '"generator": "reticore-studio quantumatk script"' in text


def read_summary(text: str) -> dict:
    d = json.loads(text)
    res: dict = {"code": "quantumatk", "program": "QuantumATK", "messages": []}
    res["energy"] = d.get("energy_ev")
    res["max_force"] = d.get("max_force_ev_ang")
    conv = bool(d.get("scf_converged"))
    if "optimization_converged" in d:
        if not d["optimization_converged"]:
            res["messages"].append("Optimisation ended above the force tolerance (max_steps reached?).")
        conv = conv and bool(d["optimization_converged"])
    if not d.get("scf_converged", True):
        res["messages"].append("The last SCF did not converge.")
    res["converged"] = conv
    res["method"] = f"{d.get('calculator')} / {d.get('exchange_correlation')}"
    if d.get("symbols") and d.get("positions_ang"):
        cell = d.get("cell_ang")
        res["atoms"] = Atoms(d["symbols"], positions=d["positions_ang"], cell=cell, pbc=cell is not None)
    else:
        res["atoms"] = None
    res["fermi_level"] = d.get("fermi_level_ev")
    if "indirect_gap_ev" in d:
        res["band_gap"] = d["indirect_gap_ev"]
        res["direct_gap"] = d.get("direct_gap_ev")
    charts, tables = [], []
    if d.get("bands_ev"):
        k = np.asarray(d["bands_kpoints"], float)
        # cumulative distance in fractional k-space as the x axis
        x = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(k, axis=0), axis=1))]) if len(k) > 1 else np.zeros(1)
        series = []
        for s, spin in enumerate(d["bands_ev"]):
            arr = np.asarray(spin, float)
            for b in range(arr.shape[1]):
                series.append({"label": "", "x": np.round(x, 5).tolist(), "y": np.round(arr[:, b], 4).tolist(), "color": s})
        charts.append({"title": "Band structure", "xlabel": "k path (fractional length)", "ylabel": "E - E_F (eV)",
                       "series": series, "ylim": [-6, 6], "hline": 0, "legend": False})
    if d.get("dos_per_ev"):
        e = d["dos_energies_ev"]
        ser = [{"label": "spin up" if len(d["dos_per_ev"]) > 1 else "DOS", "x": e, "y": d["dos_per_ev"][0]}]
        if len(d["dos_per_ev"]) > 1:
            ser.append({"label": "spin down", "x": e, "y": [-v for v in d["dos_per_ev"][1]]})
        charts.append({"title": "Density of states (Gaussian 0.1 eV)", "xlabel": "E - E_F (eV)",
                       "ylabel": "DOS (1/eV)", "series": ser, "vline": 0, "hline": 0})
    if d.get("vibrational_energies_ev"):
        cm = [v * C.EV_TO_CM1 for v in d["vibrational_energies_ev"]]
        res["frequencies_cm1"] = cm
        tables.append({"title": "Vibrational modes (the 6 lowest are translations/rotations, 5 for linear)",
                       "columns": ["#", "cm⁻¹"], "rows": [[i + 1, round(v, 1)] for i, v in enumerate(cm)]})
    if d.get("mulliken_populations") and res["atoms"] is not None:
        tables.append({"title": "Mulliken populations (electrons)", "columns": ["#", "El", "population"],
                       "rows": [[i + 1, s, round(p, 3)] for i, (s, p) in
                                enumerate(zip(res["atoms"].get_chemical_symbols(), d["mulliken_populations"], strict=False))]})
    if d.get("energy_components_ev"):
        tables.append({"title": "Energy components (eV)", "columns": ["term", "eV"],
                       "rows": [[k, round(v, 6)] for k, v in d["energy_components_ev"].items()]})
    res["charts"] = charts
    res["tables"] = tables
    return res


_F = r"[-+]?\d+\.\d*(?:[EeDd][-+]?\d+)?"


def is_atk_log(text: str) -> bool:
    return "QuantumATK" in text[:20000] and ("atkpython" in text[:20000] or "| Total Energy" in text or "Total energy" in text)


def read_log(text: str) -> dict:
    """Fallback for a QuantumATK log without the summary file: last 'Total energy' line."""
    m = re.findall(rf"Total (?:free )?energy\s*=\s*({_F})\s*eV", text, re.I)
    return {
        "code": "quantumatk", "program": "QuantumATK (log)", "energy": float(m[-1]) if m else None,
        "converged": False, "atoms": None, "charts": [], "tables": [],
        "messages": ["Read from the log only. Open the *_summary.json written next to it for the full analysis."],
    }
