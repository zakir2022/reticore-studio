# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Turn detected settings into a "Computational details" paragraph.

The paragraph is built from sentences that carry citation markers
(``{c:key1,key2}``). The markers are rendered at the end in the chosen style:
numbered ``[1, 2]``, author-year ``(Perdew et al., 1996)`` or LaTeX
``\\cite{key}``. Only keys from the checked library can be cited; anything the
library does not cover is listed under ``missing`` instead of being guessed.
"""

from __future__ import annotations

import math
import re

from . import references as refs

# ------------------------------------------------------------------ vocabulary

#: functional -> (phrase, citation keys)
FUNCTIONAL_TEXT = {
    "PBE": ("the Perdew–Burke–Ernzerhof (PBE) generalised gradient approximation", ["perdew1996pbe"]),
    "PBEsol": ("the PBEsol generalised gradient approximation", ["perdew2008pbesol"]),
    "RPBE": ("the RPBE generalised gradient approximation", ["hammer1999rpbe"]),
    "PBE0": ("the PBE0 hybrid functional", ["adamo1999pbe0"]),
    "B3LYP": ("the B3LYP hybrid functional", ["becke1993b3", "lee1988lyp", "stephens1994b3lyp"]),
    "BLYP": ("the BLYP generalised gradient approximation", ["becke1988b88", "lee1988lyp"]),
    "ωB97X-D": ("the range-separated hybrid functional ωB97X-D, which includes its own dispersion correction", ["chai2008wb97xd"]),
    "ωB97X-D3": ("the range-separated hybrid functional ωB97X-D3, which includes its own D3 dispersion correction", ["lin2013wb97xd3"]),
    "CAM-B3LYP": ("the range-separated hybrid functional CAM-B3LYP", ["yanai2004camb3lyp"]),
    "M06": ("the M06 hybrid meta-GGA functional", ["zhao2008m06"]),
    "M06-2X": ("the M06-2X hybrid meta-GGA functional", ["zhao2008m06"]),
    "M06-L": ("the M06-L meta-GGA functional", ["zhao2008m06"]),
    "TPSS": ("the TPSS meta-GGA functional", ["tao2003tpss"]),
    "TPSSh": ("the TPSSh hybrid meta-GGA functional", ["tao2003tpss", "staroverov2003tpssh"]),
    "SCAN": ("the SCAN meta-GGA functional", ["sun2015scan"]),
    "r²SCAN": ("the r²SCAN meta-GGA functional", ["furness2020r2scan"]),
    "r²SCAN-3c": ("the r²SCAN-3c composite method, which includes the D4 dispersion correction, a geometric counterpoise correction and the mTZVPP basis set", ["grimme2021r2scan3c"]),
    "HSE06": ("the screened hybrid functional HSE06", ["heyd2003hse", "heyd2006hseerratum", "krukau2006hse06"]),
    "HF": ("the Hartree–Fock method", []),
    "LDA": ("the local density approximation (LDA)", []),
}
#: functionals that already carry their own dispersion (and basis, for r2SCAN-3c)
SELF_DISPERSION = {"ωB97X-D", "ωB97X-D3", "r²SCAN-3c"}

DISPERSION_TEXT = {
    "D2": ("Grimme's D2 dispersion correction", ["grimme2006d2"]),
    "D3(0)": ("Grimme's D3 dispersion correction with zero damping", ["grimme2010d3"]),
    "D3(BJ)": ("Grimme's D3 dispersion correction with Becke–Johnson damping", ["grimme2010d3", "grimme2011d3bj"]),
    "D4": ("Grimme's D4 dispersion correction", ["caldeweyher2019d4"]),
    "TS": ("the Tkatchenko–Scheffler method", ["tkatchenko2009ts"]),
    "MBD": ("the many-body dispersion (MBD) method", ["tkatchenko2012mbd"]),
}

SMEARING_TEXT = {
    "gaussian": ("Gaussian smearing", []),
    "fermi": ("Fermi–Dirac smearing", []),
    "mp": ("Methfessel–Paxton smearing", ["methfessel1989smearing"]),
    "mv": ("Marzari–Vanderbilt cold smearing", ["marzari1999cold"]),
}

SOLVATION_TEXT = {
    "CPCM": ("the conductor-like polarisable continuum model (CPCM)", ["barone1998cpcm"]),
    "SMD": ("the SMD solvation model", ["marenich2009smd"]),
    "IEFPCM": ("the integral-equation-formalism polarisable continuum model (IEFPCM)", ["tomasi2005pcm"]),
    "PCM": ("the polarisable continuum model (PCM)", ["tomasi2005pcm"]),
    "VASPsol": ("the implicit solvation model of VASPsol", ["mathew2014vaspsol"]),
}

PSEUDO_LIB = {
    "pslibrary": ("from PSlibrary", ["dalcorso2014pslibrary"]),
    "SSSP": ("from the SSSP library", ["prandini2018sssp"]),
    "GBRV": ("from the GBRV library", ["garrity2014gbrv"]),
    "SG15": ("from the SG15 library", ["hamann2013oncv", "schlipf2015sg15"]),
    "ONCV": ("generated with the optimised norm-conserving Vanderbilt (ONCV) method", ["hamann2013oncv"]),
    "PseudoDojo": ("from the PseudoDojo library", ["hamann2013oncv", "vansetten2018dojo"]),
}
PSEUDO_KIND = {
    "PAW": ("projector augmented-wave (PAW) potentials", ["blochl1994paw"]),
    "USPP": ("ultrasoft pseudopotentials", ["vanderbilt1990uspp"]),
    "NC": ("norm-conserving pseudopotentials", []),
}

# 4d and 5d transition metals: the def2 ECPs for them are from Andrae et al. (1990)
_ANDRAE = set("Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg".split())
_Z = {s: i for i, s in enumerate(
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb "
    "Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn".split())}

PROGRAM_TEXT = {
    "vasp": ("the Vienna Ab initio Simulation Package (VASP{v})", lambda s: ["kresse1996prb", "kresse1996cms"]),
    "qe": ("Quantum ESPRESSO{v}", lambda s: ["giannozzi2009qe", "giannozzi2017qe"]),
    "cp2k": ("the Quickstep module of CP2K{v}", lambda s: ["kuhne2020cp2k", "vandevondele2005quickstep"]),
    "orca": ("ORCA{v}", lambda s: [_orca_key(s.get("version"))]),
    "gaussian": ("Gaussian {g}", lambda s: ["frisch2009g09" if str(s.get("gaussian_major") or s.get("version", "")).startswith("09") else "frisch2016g16"]),
    "gamess": ("GAMESS{v}", lambda s: ["barca2020gamess"]),
}


def _orca_key(version) -> str:
    major = re.match(r"(\d+)", str(version or ""))
    if major and int(major.group(1)) >= 6:
        return "neese2025orca6"
    if major and int(major.group(1)) == 5:
        return "neese2022orca5"
    return "neese2012orca"


# ------------------------------------------------------------------ numbers

_SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def sci(x: float) -> str:
    """1e-05 -> '10⁻⁵', 2e-6 -> '2 × 10⁻⁶', 0.03 -> '0.03'."""
    if x == 0:
        return "0"
    if 1e-3 <= abs(x) < 1e4:
        return f"{x:g}"
    exp = math.floor(math.log10(abs(x)))
    mant = round(x / 10**exp, 3)
    if mant == 10:
        mant, exp = 1, exp + 1
    pow_ = "10" + str(exp).translate(_SUP)
    return pow_ if mant == 1 else f"{mant:g} × {pow_}"


def _conv(value: str) -> str:
    """'1e-05 eV' -> '10⁻⁵ eV'; leaves keyword values alone."""
    m = re.match(r"\s*([-+]?[\d.]+(?:[eE][-+]?\d+)?)\s*(.*)$", str(value))
    if not m:
        return str(value)
    unit = m.group(2).replace("eV/Å", "eV Å⁻¹").replace("Ry/bohr", "Ry bohr⁻¹")
    return f"{sci(float(m.group(1)))} {unit}".strip()


def _grid(k) -> str:
    return " × ".join(str(int(x)) for x in k)


def _basis_name(b: str) -> str:
    b = b.strip()
    m = re.fullmatch(r"(?i)(ma-)?def2-?(svpd?|svp|tzvpp?d?|qzvpp?d?)", b)
    if m:
        return f"{(m.group(1) or '').lower()}def2-{_def2(m.group(2))}"
    return b


def _def2(s: str) -> str:
    s = s.lower()
    return {"svp": "SVP", "svpd": "SVPD", "tzvp": "TZVP", "tzvpp": "TZVPP", "tzvpd": "TZVPD", "tzvppd": "TZVPPD",
            "qzvp": "QZVP", "qzvpp": "QZVPP", "qzvpd": "QZVPD", "qzvppd": "QZVPPD"}.get(s, s.upper())


def _basis_refs(b: str) -> tuple[list[str], str]:
    """Citation keys for a basis set, and a note when the library has none."""
    u = b.upper()
    if "DEF2" in u:
        return ["weigend2005def2"], ""
    if u.startswith("6-311"):
        return ["krishnan1980pople"] + (["clark1983diffuse"] if "+" in u else []), ""
    if u.startswith("6-31"):
        keys = ["hehre1972pople"]
        if "*" in u or "(D" in u:
            keys.append("hariharan1973pople")
        if "+" in u:
            keys.append("clark1983diffuse")
        return keys, ""
    if "CC-P" in u:
        return ["dunning1989ccpvxz"] + (["kendall1992aug"] if u.startswith("AUG-") else []), ""
    if "MOLOPT" in u:
        return ["vandevondele2007molopt"], ""
    return [], f"Add the reference for the {b} basis set."


# ------------------------------------------------------------------ paragraph


def _join(items: list[str]) -> str:
    items = [i for i in items if i]
    if len(items) <= 2:
        return " and ".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def _c(keys) -> str:
    keys = [k for k in keys if k]
    return "{c:" + ",".join(keys) + "}" if keys else ""


def compose(s: dict, opts: dict | None = None) -> tuple[list[str], list[str], dict[str, str]]:
    """Sentences with citation markers, notes about missing details, and versions per key."""
    opts = opts or {}
    prog = (s.get("program") or "").lower()
    sentences: list[str] = []
    missing: list[str] = []
    versions: dict[str, str] = {}
    func = s.get("functional") or ""
    periodic = bool(s.get("periodic", prog in ("vasp", "qe")))
    molecular = prog in ("orca", "gaussian", "gamess") or not periodic
    spin = bool(s.get("spin")) or (s.get("multiplicity") or 1) > 1
    method = "Hartree–Fock" if func == "HF" else "density functional theory (DFT)"

    # 1. program
    if prog in PROGRAM_TEXT:
        phrase, keyfn = PROGRAM_TEXT[prog]
        ver = s.get("version")
        if prog == "gaussian":
            major = str(s.get("gaussian_major") or ("09" if str(ver or "").startswith("09") else "16"))
            rev = re.search(r"Revision\s+(\S+)", str(ver or ""))
            name = phrase.format(g=major + (f" (Revision {rev.group(1)})" if rev else ""))
            keys = keyfn(s)
            if rev:
                versions[keys[0]] = f"Revision {rev.group(1)}"
        else:
            vtxt = f", version {ver}" if ver and prog == "vasp" else (f" (version {ver})" if ver else "")
            name = phrase.format(v=vtxt)
            keys = keyfn(s)
        if not ver:
            missing.append("Program version: add it (read from an output file, or type it in).")
        kind = "Spin-polarised periodic" if (spin and periodic and not molecular) else ("Periodic" if periodic and not molecular else ("Unrestricted" if spin and func != "HF" else ""))
        lead = f"{kind} {method}".strip()
        lead = lead[0].upper() + lead[1:]
        sentences.append(f"{lead} calculations were carried out with {name}{_c(keys)}.")
    else:
        missing.append("Program: not recognised. Open an input or output file from VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian or GAMESS.")

    # 2. functional
    if func:
        if func in FUNCTIONAL_TEXT:
            phrase, keys = FUNCTIONAL_TEXT[func]
            if func != "HF":
                sentences.append(f"Exchange and correlation were described with {phrase}{_c(keys)}.")
            if func == "LDA":
                missing.append("Add the reference for the LDA parametrisation you used (it is not in the library).")
        else:
            sentences.append(f"Exchange and correlation were described with the {func} functional.")
            missing.append(f"Add the reference for the {func} functional (it is not in the library).")
    elif prog == "vasp":
        phrase, keys = FUNCTIONAL_TEXT["PBE"]
        sentences.append(f"Exchange and correlation were described with {phrase}{_c(keys)}.")
        missing.append("Functional: the INCAR has no GGA tag, so VASP takes it from the POTCAR files; PBE was assumed. Check it, or add the POTCAR or OUTCAR.")
    elif prog:
        missing.append("Exchange-correlation functional: not found in the files. Type it in.")

    # 3. basis, pseudopotentials and cutoffs
    els = s.get("elements") or []
    if prog == "vasp":
        pots = [t.split()[1] for t in s.get("potcar", []) if len(t.split()) > 1]
        potset = ""
        if s.get("potcar"):
            potset = " " + ("PBE" if s["potcar"][0].startswith("PAW_PBE") else s["potcar"][0].split()[0].replace("PAW_", "").replace("PAW", "LDA")) + "-based"
        which = f" ({', '.join(pots)})" if pots else ""
        cut = s.get("cutoff_ev")
        txt = (f"Core–valence interactions were described with the projector augmented-wave (PAW) method"
               f"{_c(['blochl1994paw', 'kresse1999paw'])}, using the{potset} PAW potentials supplied with VASP{which}")
        if cut:
            txt += f", and plane waves were included up to a kinetic energy cutoff of {cut:g} eV"
        else:
            missing.append("Plane-wave cutoff (ENCUT): not found.")
        sentences.append(txt + ".")
    elif prog == "qe":
        kinds = [k.strip() for k in str(s.get("pseudo") or "").split(",") if k.strip()]
        libs = [x.strip() for x in str(s.get("pseudo_lib") or "").split(",") if x.strip()]
        lib = ", ".join(libs)
        kphr = [PSEUDO_KIND[k][0].replace(" potentials", "").replace(" pseudopotentials", "") for k in kinds if k in PSEUDO_KIND]
        kkeys = [key for k in kinds for key in PSEUDO_KIND.get(k, ("", []))[1]]
        kphrase = (_join(kphr) + (" potentials" if kphr == ["projector augmented-wave (PAW)"] else " pseudopotentials")) if kphr else "pseudopotentials"
        lkeys = [key for x in libs for key in PSEUDO_LIB.get(x, ("", []))[1]]
        lphrase = _join([PSEUDO_LIB[x][0] for x in libs if x in PSEUDO_LIB])
        txt = f"Electron–ion interactions were described with {kphrase}{(' ' + lphrase) if lphrase else ''}{_c(list(dict.fromkeys(kkeys + lkeys)))}"
        if s.get("pseudo_files"):
            txt += f" ({', '.join(s['pseudo_files'])})"
        cw, cr = s.get("cutoff_ry"), s.get("rho_cutoff_ry")
        if cw:
            txt += f", with kinetic energy cutoffs of {cw:g} Ry for the wavefunctions"
            txt += f" and {cr:g} Ry for the charge density" if cr else ""
        else:
            missing.append("Wavefunction cutoff (ecutwfc): not found.")
        sentences.append(txt + ".")
        if not lib:
            missing.append("Pseudopotential library: name it (for example SSSP or PSlibrary) so it can be cited.")
    elif prog == "cp2k":
        basis = s.get("basis") or ""
        bkeys, _ = _basis_refs(basis) if basis else ([], "")
        txt = (f"Valence orbitals were expanded in {basis or 'Gaussian'} basis sets{_c(bkeys)} with an auxiliary plane-wave"
               f" basis")
        if s.get("cutoff_ry"):
            txt += f" cut off at {s['cutoff_ry']:g} Ry"
            if s.get("rel_cutoff_ry"):
                txt += f" (relative cutoff {s['rel_cutoff_ry']:g} Ry)"
        txt += ", and core electrons were described with Goedecker–Teter–Hutter pseudopotentials"
        txt += _c(["goedecker1996gth", "hartwigsen1998gth", "krack2005gth"]) + "."
        sentences.append(txt)
    elif molecular and func != "r²SCAN-3c":
        basis = s.get("basis") or ""
        if basis:
            b = _basis_name(basis)
            bkeys, note = _basis_refs(b)
            if note:
                missing.append(note)
            sentences.append(f"The {b} basis set{_c(bkeys)} was used for all atoms.")
            heavy = sorted({e for e in els if _Z.get(e, 0) > 36}, key=lambda e: _Z[e])
            if heavy and "DEF2" in b.upper():
                ecp = [e for e in heavy if e in _ANDRAE]
                sentences.append(f"Effective core potentials were used for {_join(heavy)}{_c(['andrae1990ecp'] if ecp else [])}.")
                other = [e for e in heavy if e not in _ANDRAE]
                if other:
                    missing.append(f"Add the def2 effective core potential reference for {_join(other)}.")
        else:
            missing.append("Basis set: not found in the files (GAMESS inputs from Studio write it atom by atom). Type it in.")
        if s.get("ri") == "RIJCOSX":
            aux = s.get("aux_basis") or "def2/J"
            sentences.append(f"The RIJCOSX approximation{_c(['neese2009cosx'])} was used with the {aux} auxiliary basis set"
                             f"{_c(['weigend2006def2j'] if 'DEF2/J' in aux.upper() else [])}.")
        elif s.get("ri") == "RI-J":
            aux = s.get("aux_basis") or "def2/J"
            sentences.append(f"The resolution-of-identity approximation for Coulomb integrals was used with the {aux} auxiliary basis set"
                             f"{_c(['weigend2006def2j'] if 'DEF2/J' in aux.upper() else [])}.")

    # 4. dispersion
    disp = s.get("dispersion") or ""
    if disp and func not in SELF_DISPERSION:
        if disp in DISPERSION_TEXT:
            phrase, keys = DISPERSION_TEXT[disp]
            sentences.append(f"Dispersion interactions were included with {phrase}{_c(keys)}.")
        else:
            sentences.append(f"Dispersion interactions were included with the {disp} correction.")
            missing.append(f"Add the reference for the {disp} dispersion correction.")

    # 5. DFT+U
    hub = s.get("hubbard") or {}
    if hub:
        parts = [f"{e} (U_eff = {u:g} eV)" for e, u in hub.items()]
        form = s.get("ldau_type", 2)
        if prog == "qe" or form == 2:
            sentences.append(f"On-site Coulomb interactions were treated with the simplified rotationally invariant DFT+U approach"
                             f"{_c(['dudarev1998ldau'])}, with {_join(parts)}.")
        else:
            sentences.append(f"A DFT+U correction was applied to {_join(parts)}.")
            missing.append("Add the reference for the DFT+U formulation used (LDAUTYPE).")
    elif s.get("hubbard_raw"):
        missing.append("DFT+U is switched on, but the U values could not be matched to elements. Type them in.")

    # 6. k-points and smearing
    if periodic and not molecular:
        k = s.get("kpoints")
        scheme = s.get("kscheme") or ""
        if scheme == "Gamma-only":
            sentences.append("The Brillouin zone was sampled at the Γ point only.")
        elif k:
            centre = "Γ-centred " if scheme.startswith("Gamma") else ""
            mp = "Monkhorst–Pack " if (scheme.startswith("Monkhorst") or scheme.startswith("Gamma")) else ""
            shift = " shifted" if "shifted" in scheme else ""
            sentences.append(f"The Brillouin zone was sampled with a{shift} {centre}{_grid(k)} {mp}k-point grid"
                             f"{_c(['monkhorst1976kpoints'] if mp else [])}.")
        else:
            missing.append("k-point grid: not found. Add the " + {"vasp": "KPOINTS file", "qe": "pw.x input file"}.get(prog, "input file") + ", or type it in.")
        sm = s.get("smearing")
        if sm == "tetrahedron":
            sentences.append(f"Occupations were treated with the tetrahedron method with Blöchl corrections{_c(['blochl1994tetra'])}.")
        elif sm in SMEARING_TEXT:
            phrase, keys = SMEARING_TEXT[sm]
            order = f" (order {s['mp_order']})" if sm == "mp" and s.get("mp_order") else ""
            if s.get("sigma_ry"):
                width = f" of width {s['sigma_ry']:g} Ry ({s['sigma_ry'] * 13.605693122994:.3g} eV)"
            elif s.get("sigma_ev"):
                width = f" of width {s['sigma_ev']:g} eV"
            else:
                width = ""
            text = f"{phrase}{order}{_c(keys)}{width} was applied to the electronic occupancies."
            sentences.append(text[0].upper() + text[1:])

    # 7. spin and charge (molecules)
    if molecular and prog:
        ch, mu = s.get("charge"), s.get("multiplicity")
        if ch is not None and mu is not None:
            chs = "neutral" if ch == 0 else f"charge {ch:+d}"
            state = {1: "singlet", 2: "doublet", 3: "triplet", 4: "quartet", 5: "quintet", 6: "sextet"}.get(mu, f"multiplicity {mu}")
            if ch == 0:
                sentences.append(f"The system was treated as a neutral {state}.")
            else:
                sentences.append(f"The system was treated as a {state} with a total {chs}.")

    # 8. solvation
    solv = s.get("solvation")
    if solv:
        solvent = s.get("solvent")
        if solv in SOLVATION_TEXT:
            phrase, keys = SOLVATION_TEXT[solv]
            if solv == "VASPsol" and s.get("electrolyte"):
                keys = keys + ["mathew2019vaspsol"]
            what = f" ({solvent})" if solvent else ""
            eps = f", with a relative permittivity of {s['epsilon']:g}" if s.get("epsilon") else ""
            sentences.append(f"Solvent effects{what} were included with {phrase}{_c(keys)}{eps}.")
        else:
            sentences.append(f"Solvent effects were included with the {solv} model.")
            missing.append(f"Add the reference for the {solv} solvation model.")

    # 9. what was computed and how tightly
    tasks = s.get("tasks") or []
    conv = []
    if s.get("scf_conv"):
        sc = str(s["scf_conv"])
        if sc.upper().startswith("EPS_SCF"):
            conv.append(f"the SCF was converged to EPS_SCF = {_conv(sc.split('=')[-1])}")
        elif re.match(r"\s*[\d.]", sc):
            conv.append(f"the electronic energy was converged to {_conv(sc)}")
        else:
            conv.append(f"tight SCF convergence criteria ({sc}) were used" if "TIGHT" in sc.upper() else f"the SCF convergence setting {sc} was used")
    if "cellopt" in tasks:
        what = "both the atomic positions and the lattice parameters were relaxed"
    elif "opt" in tasks:
        what = "the structures were fully optimised" if molecular else "the atomic positions were relaxed"
    else:
        what = ""
    if what and s.get("force_conv"):
        what += f" until the residual forces were below {_conv(s['force_conv'])}" if "eV/Å" in s["force_conv"] or "bohr" in s["force_conv"] else f" (criterion {s['force_conv']})"
    if what:
        conv.append(what)
    if conv:
        txt = " and ".join(conv)
        sentences.append(txt[0].upper() + txt[1:] + ".")
    if "freq" in tasks:
        sentences.append("Harmonic vibrational frequencies were calculated at the same level of theory to characterise the stationary points"
                         " and to obtain zero-point energies and thermal corrections.")
    if "tddft" in tasks:
        n = s.get("nroots")
        lowest = f"the lowest {n} excited states" if n else "the low-lying excited states"
        tda = s.get("tda")
        tail = f" within the Tamm–Dancoff approximation{_c(['hirata1999tda'])}" if tda else ""
        sentences.append(f"Vertical excitation energies of {lowest} were computed with time-dependent DFT (TD-DFT)"
                         f"{_c(['bauernschmitt1996tddft'])}{tail}.")
    if "md" in tasks:
        t = f" at {s['temperature']:g} K" if s.get("temperature") else ""
        dt = f" with a time step of {s['timestep_fs']:g} fs" if s.get("timestep_fs") else ""
        sentences.append(f"Ab initio molecular dynamics was run{t}{dt}.")
    if s.get("grid"):
        sentences.append(f"The {s['grid']} integration grid was used.")

    # 10. this program
    if opts.get("studio", True):
        sv = opts.get("studio_version")
        ase = f", which builds on the Atomic Simulation Environment{_c(['larsen2017ase'])}" if opts.get("ase") else ""
        sentences.append(f"Structures were prepared and the input files written with Reticore Studio"
                         f"{f' (version {sv})' if sv else ''}{_c(['ullah2026studio'])}{ase}.")
        if sv:
            versions["ullah2026studio"] = sv
    if s.get("warning"):
        missing.insert(0, s["warning"])
    return sentences, missing, versions


# ------------------------------------------------------------------ rendering

_MARK = re.compile(r"\{c:([^}]*)\}")


def _ranges(nums: list[int]) -> str:
    nums = sorted(set(nums))
    out, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        out.append(f"{nums[i]}–{nums[j]}" if j - i >= 2 else ", ".join(str(n) for n in nums[i:j + 1]))
        i = j + 1
    return ", ".join(out)


def render(sentences: list[str], style: str = "numeric") -> tuple[str, list[str], dict[str, str]]:
    text = " ".join(sentences)
    order: list[str] = []
    for m in _MARK.finditer(text):
        for k in m.group(1).split(","):
            if k and k not in order:
                refs.get(k)  # unknown keys fail loudly: the writer never cites outside the library
                order.append(k)

    labels = {k: refs.short_label(k) for k in order}
    seen: dict[str, list[str]] = {}
    for k in order:
        seen.setdefault(labels[k], []).append(k)
    for lab, ks in seen.items():
        if len(ks) > 1:
            for i, k in enumerate(ks):
                labels[k] = lab + "abcdefghij"[i]

    def sub(m):
        keys = [k for k in m.group(1).split(",") if k]
        if style == "latex":
            return "~\\cite{" + ",".join(keys) + "}"
        if style == "authoryear":
            return " (" + "; ".join(labels[k] for k in keys) + ")"
        return " [" + _ranges([order.index(k) + 1 for k in keys]) + "]"

    out = _MARK.sub(sub, text)
    out = re.sub(r" +([.,;])", r"\1", out)
    if style == "latex":
        out = to_latex(out)
    return out, order, labels


_SUP_BACK = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")


def to_latex(text: str) -> str:
    """Make the Unicode in the paragraph safe for a LaTeX manuscript."""
    text = re.sub(r"10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)", lambda m: "$10^{" + m.group(1).translate(_SUP_BACK) + "}$", text)
    text = text.replace(" × $10", " $\\times$ $10").replace("$ $", " ")
    reps = {
        "eV Å⁻¹": "eV\\,\\AA$^{-1}$", "Ry bohr⁻¹": "Ry\\,bohr$^{-1}$", "U_eff": "$U_\\mathrm{eff}$",
        " × ": " $\\times$ ", "Γ": "$\\Gamma$", "ω": "$\\omega$", "r²": "r$^2$", "–": "--",
        "%": "\\%",
    }
    for a, b in reps.items():
        text = text.replace(a, b)
    # underscores in names such as Fe_pv (but not the one in $U_\mathrm{eff}$)
    return re.sub(r"(?<!\$U)_", r"\\_", text)


def write_methods(settings: dict, style: str = "numeric", **opts) -> dict:
    """The paragraph, its reference list and BibTeX/RIS exports."""
    sentences, missing, versions = compose(settings, opts)
    text, order, labels = render(sentences, style)
    return {
        "text": text,
        "style": style,
        "references": [
            {"n": i, "key": k, "label": labels[k], "text": refs.plain(k, versions.get(k)),
             "doi": refs.get(k).get("doi", "")}
            for i, k in enumerate(order, 1)
        ],
        "bibtex": refs.export(order, "bib", versions),
        "ris": refs.export(order, "ris", versions),
        "missing": missing,
        "settings": settings,
    }
