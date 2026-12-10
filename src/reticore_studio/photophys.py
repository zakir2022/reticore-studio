# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Intersystem crossing (ISC) and reverse ISC (RISC) rates: Gaussian, then ORCA.

The usual study runs in four stages, and this module writes or reads every
file in it:

1. Gaussian: S0, S1 and T1 geometry optimisations with frequencies
   (S0 by DFT, S1 by TD-DFT, T1 by unrestricted DFT or by TD-DFT triplets).
   ``formchk`` turns each checkpoint into a formatted ``.fchk`` file.
2. Handoff: the ``.fchk`` files give the energies, geometries and Cartesian
   Hessians. :func:`hess_from_fchk` writes them as ORCA ``.hess`` files and
   :func:`xyz_from_fchk` as ``.xyz`` files, so ORCA needs no new frequency run.
3. ORCA SOC-TD-DFT: spin-orbit coupling matrix elements (SOCMEs) between S1
   and T1, at the T1 geometry (for ISC) and at the S1 geometry (for RISC),
   because ORCA_ESD wants everything at the geometry of the final state.
4. ORCA ESD(ISC): k_ISC (S1 -> T1) and k_RISC (T1 -> S1), plus optional
   ESD(FLUOR) and ESD(PHOSP) for the radiative rates.

Keywords follow the ORCA 6.1 manual (sections "Excited State Dynamics" and
"Intersystem Crossing Rates") and the Gaussian 16 manual. Everything here is
plain text in, plain text out, so it is easy to test.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass

import numpy as np

# ---------------------------------------------------------------- constants

HARTREE_CM = 219474.6313632  # cm-1 per hartree (CODATA 2018)
HARTREE_EV = 27.211386245988  # eV per hartree
BOHR_ANG = 0.529177210903  # angstrom per bohr
KB_EV = 8.617333262e-5  # eV/K
AMU_KG = 1.66053906660e-27
HARTREE_J = 4.3597447222071e-18
BOHR_M = 5.29177210903e-11
C_CM = 2.99792458e10  # speed of light in cm/s
#: sqrt(hartree / (bohr^2 amu)) in cm-1
AU_FREQ_CM = math.sqrt(HARTREE_J / (BOHR_M**2 * AMU_KG)) / (2 * math.pi * C_CM)

SYMBOLS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As "
    "Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb "
    "Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split()

# ---------------------------------------------------------------- level of theory

#: label -> (Gaussian keyword, ORCA keyword, dispersion in Gaussian, in ORCA, note)
FUNCTIONALS = {
    "B3LYP": ("B3LYP", "B3LYP/G", "GD3BJ", "D3BJ",
              "ORCA's B3LYP/G uses the same VWN(III) correlation as Gaussian's B3LYP."),
    "PBE0": ("PBE1PBE", "PBE0", "GD3BJ", "D3BJ", ""),
    "CAM-B3LYP": ("CAM-B3LYP", "CAM-B3LYP", "GD3BJ", "D3BJ", ""),
    "M06-2X": ("M062X", "M062X", "GD3", "D3ZERO", ""),
    "wB97X-D": ("wB97XD", "wB97X-D3", None, None,
                "Gaussian's wB97XD and ORCA's wB97X-D3 differ in the dispersion term; "
                "energies come from Gaussian and SOCMEs from ORCA, so the effect is small."),
}

#: label -> (Gaussian name, ORCA name)
BASES = {
    "def2-SVP": ("def2SVP", "def2-SVP"),
    "def2-TZVP": ("def2TZVP", "def2-TZVP"),
    "6-31G(d)": ("6-31G(d)", "6-31G(d)"),
    "6-311+G(d,p)": ("6-311+G(d,p)", "6-311+G(d,p)"),
}

#: label -> (Gaussian SCRF solvent, ORCA CPCM solvent)
SOLVENTS = {
    "none": (None, None),
    "water": ("Water", "Water"),
    "acetonitrile": ("Acetonitrile", "Acetonitrile"),
    "dichloromethane": ("Dichloromethane", "CH2Cl2"),
    "chloroform": ("Chloroform", "Chloroform"),
    "toluene": ("Toluene", "Toluene"),
    "tetrahydrofuran": ("TetraHydroFuran", "THF"),
    "dimethylsulfoxide": ("DiMethylSulfoxide", "DMSO"),
    "methanol": ("Methanol", "Methanol"),
    "ethanol": ("Ethanol", "Ethanol"),
    "hexane": ("n-Hexane", "Hexane"),
}


@dataclass
class Settings:
    """Everything the workflow needs to write its inputs."""

    name: str = "mol"
    charge: int = 0
    functional: str = "B3LYP"
    basis: str = "def2-SVP"
    dispersion: bool = True
    solvent: str = "none"
    t1_method: str = "udft"  # "udft" (ground-state triplet) or "tddft" (TD-DFT triplet root)
    nstates: int = 10
    nprocs: int = 8
    mem_gb: int = 16
    maxcore: int = 3000  # MB per core for ORCA
    temperature: float = 298.15
    herzberg_teller: bool = False
    fluorescence: bool = True
    phosphorescence: bool = True

    @classmethod
    def from_dict(cls, d: dict | None) -> "Settings":
        d = dict(d or {})
        s = cls()
        for k, v in d.items():
            if v in (None, "") or not hasattr(s, k):
                continue
            cur = getattr(s, k)
            if isinstance(cur, bool):
                v = v if isinstance(v, bool) else str(v).lower() in ("1", "true", "yes", "on")
            elif isinstance(cur, int):
                v = int(v)
            elif isinstance(cur, float):
                v = float(v)
            else:
                v = str(v)
            setattr(s, k, v)
        s.check()
        return s

    def check(self) -> None:
        if self.functional not in FUNCTIONALS:
            raise ValueError(f"Unknown functional {self.functional!r}; pick one of {', '.join(FUNCTIONALS)}")
        if self.basis not in BASES:
            raise ValueError(f"Unknown basis {self.basis!r}; pick one of {', '.join(BASES)}")
        if self.solvent not in SOLVENTS:
            raise ValueError(f"Unknown solvent {self.solvent!r}")
        if self.t1_method not in ("udft", "tddft"):
            raise ValueError("t1_method must be 'udft' or 'tddft'")
        if not re.fullmatch(r"[A-Za-z0-9_.-]{1,40}", self.name):
            raise ValueError("Use letters, digits, '-', '_' or '.' for the job name (up to 40)")
        if self.nstates < 3:
            raise ValueError("Ask for at least 3 excited states")
        if self.temperature <= 0:
            raise ValueError("Temperature must be above 0 K")

    # -- keyword pieces
    def gaussian_level(self, unrestricted: bool = False) -> str:
        func, _, gdisp, _, _ = FUNCTIONALS[self.functional]
        method = f"{'U' if unrestricted else ''}{func}/{BASES[self.basis][0]}"
        parts = [method]
        if self.dispersion and gdisp:
            parts.append(f"EmpiricalDispersion={gdisp}")
        solv = SOLVENTS[self.solvent][0]
        if solv:
            parts.append(f"SCRF=(PCM,Solvent={solv})")
        return " ".join(parts)

    def orca_level(self) -> str:
        _, func, _, odisp, _ = FUNCTIONALS[self.functional]
        parts = [func, BASES[self.basis][1]]
        if self.dispersion and odisp:
            parts.append(odisp)
        parts.append("TightSCF")
        solv = SOLVENTS[self.solvent][1]
        if solv:
            parts.append(f"CPCM({solv})")
        return " ".join(parts)

    def notes(self) -> list[str]:
        n = FUNCTIONALS[self.functional][4]
        return [n] if n else []


def options() -> dict:
    """Choices offered by the panel."""
    return {
        "functionals": list(FUNCTIONALS),
        "bases": list(BASES),
        "solvents": list(SOLVENTS),
        "defaults": Settings().__dict__,
    }


# ---------------------------------------------------------------- stage 1: Gaussian inputs

def _xyz_lines(symbols, positions) -> str:
    return "\n".join(f"{s:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(symbols, positions))


def gaussian_inputs(symbols: list[str], positions, s: Settings) -> dict[str, str]:
    """S0, S1 and T1 optimisation + frequency inputs, and a script that runs them."""
    if not symbols:
        raise ValueError("Load or build a molecule first")
    nel = sum(SYMBOLS.index(x) for x in symbols) - s.charge
    if nel % 2:
        raise ValueError(
            f"{nel} electrons with charge {s.charge}: S0, S1 and T1 need an even electron count. "
            "Change the charge."
        )
    head = f"%nprocshared={s.nprocs}\n%mem={s.mem_gb}GB\n"
    geom = _xyz_lines(symbols, positions)
    files = {}
    files["01_S0_opt_freq.gjf"] = (
        f"{head}%chk=S0.chk\n#p {s.gaussian_level()} Opt Freq\n\n"
        f"{s.name}: S0 optimisation and frequencies\n\n{s.charge} 1\n{geom}\n\n"
    )
    files["02_S1_opt_freq.gjf"] = (
        f"{head}%oldchk=S0.chk\n%chk=S1.chk\n"
        f"#p {s.gaussian_level()} TD(NStates={s.nstates},Root=1) Opt Freq Geom=Check Guess=Read\n\n"
        f"{s.name}: S1 (TD-DFT root 1) optimisation and frequencies, starting from S0\n\n{s.charge} 1\n\n"
    )
    if s.t1_method == "udft":
        files["03_T1_opt_freq.gjf"] = (
            f"{head}%oldchk=S0.chk\n%chk=T1.chk\n"
            f"#p {s.gaussian_level(unrestricted=True)} Opt Freq Geom=Check\n\n"
            f"{s.name}: T1 (unrestricted triplet) optimisation and frequencies, starting from S0\n\n"
            f"{s.charge} 3\n\n"
        )
    else:
        files["03_T1_opt_freq.gjf"] = (
            f"{head}%oldchk=S0.chk\n%chk=T1.chk\n"
            f"#p {s.gaussian_level()} TD(Triplets,NStates={s.nstates},Root=1) Opt Freq Geom=Check Guess=Read\n\n"
            f"{s.name}: T1 (TD-DFT triplet root 1) optimisation and frequencies, starting from S0\n\n"
            f"{s.charge} 1\n\n"
        )
    files["run_gaussian.sh"] = (
        "#!/bin/bash\n"
        "# Stage 1 of the ISC/RISC workflow. Runs the three jobs in order, because\n"
        "# S1 and T1 start from the S0 checkpoint, then writes the .fchk files that\n"
        "# Reticore Studio reads in stage 2. Use g09 instead of g16 if needed.\n"
        "set -e\n"
        "for job in 01_S0_opt_freq 02_S1_opt_freq 03_T1_opt_freq; do\n"
        "  g16 < \"$job.gjf\" > \"$job.log\"\n"
        "done\n"
        "formchk S0.chk S0.fchk\n"
        "formchk S1.chk S1.fchk\n"
        "formchk T1.chk T1.fchk\n"
        "echo 'Done. Load S0.fchk, S1.fchk and T1.fchk (and the three .log files) in Reticore Studio.'\n"
    )
    files["README.txt"] = README_GAUSSIAN.format(name=s.name, level=s.gaussian_level())
    return files


README_GAUSSIAN = """\
ISC / RISC workflow, stage 1 of 4: Gaussian ({name})

Level of theory: {level}

  01_S0_opt_freq.gjf  ground state S0, optimisation + frequencies
  02_S1_opt_freq.gjf  first singlet excited state S1 (TD-DFT), opt + freq
  03_T1_opt_freq.gjf  lowest triplet T1, opt + freq
  run_gaussian.sh     runs the three in order and calls formchk

Check before moving on:
  * every .log ends with "Normal termination";
  * no imaginary frequencies (Reticore Studio checks this when you load the .log);
  * S1 is the state you want (look at its orbitals in 02_S1_opt_freq.log).

Stage 2: load S0.fchk, S1.fchk and T1.fchk (and the .log files) in
Reticore Studio > Excited states. It converts the Hessians for ORCA and
writes the spin-orbit coupling inputs.
"""


# ---------------------------------------------------------------- Gaussian readers

@dataclass
class Fchk:
    title: str
    route: str
    charge: int
    multiplicity: int
    numbers: np.ndarray  # atomic numbers
    coords_bohr: np.ndarray  # (N, 3)
    masses: np.ndarray  # amu
    energy: float  # "Total Energy" in hartree (the excited state for TD runs)
    scf_energy: float | None
    hessian: np.ndarray | None  # (3N, 3N) hartree/bohr^2
    dipole_derivatives: np.ndarray | None  # (3N, 3)

    @property
    def symbols(self) -> list[str]:
        return [SYMBOLS[int(z)] for z in self.numbers]

    @property
    def coords_ang(self) -> np.ndarray:
        return self.coords_bohr * BOHR_ANG


_FCHK_HEAD = re.compile(r"^(\S.{0,40}?)\s{2,}([IRCHL])\s+(N=)?\s*(\S+)\s*$")


def read_fchk(text: str) -> Fchk:
    """Read the fields the workflow needs from a Gaussian formatted checkpoint."""
    lines = text.splitlines()
    if len(lines) < 3:
        raise ValueError("This is not a Gaussian .fchk file (too short)")
    title, route = lines[0].strip(), lines[1].strip()
    data: dict[str, object] = {}
    i = 2
    while i < len(lines):
        m = _FCHK_HEAD.match(lines[i])
        i += 1
        if not m:
            continue
        key, typ, arr, val = m.group(1).strip(), m.group(2), m.group(3), m.group(4)
        if not arr:
            data[key] = int(val) if typ == "I" else (float(val.replace("D", "E")) if typ == "R" else val)
            continue
        n = int(val)
        if typ in "CHL":  # text and logical arrays: skip their fixed-width lines
            i += math.ceil(n / (5 if typ in "CH" else 72))
            continue
        vals: list[str] = []
        while len(vals) < n and i < len(lines):
            vals.extend(lines[i].split())
            i += 1
        if typ == "I":
            data[key] = np.array([int(v) for v in vals[:n]])
        elif typ == "R":
            data[key] = np.array([float(v.replace("D", "E")) for v in vals[:n]])
    for need in ("Atomic numbers", "Current cartesian coordinates", "Total Energy"):
        if need not in data:
            raise ValueError(f"The .fchk file has no '{need}' field")
    z = np.asarray(data["Atomic numbers"], int)
    n = len(z)
    xyz = np.asarray(data["Current cartesian coordinates"], float).reshape(n, 3)
    masses = np.asarray(data.get("Real atomic weights", np.zeros(n)), float)
    if not masses.any():
        raise ValueError("The .fchk file has no atomic masses")
    hess = None
    if "Cartesian Force Constants" in data:
        lt = np.asarray(data["Cartesian Force Constants"], float)
        m3 = 3 * n
        if lt.size != m3 * (m3 + 1) // 2:
            raise ValueError("The Hessian in the .fchk file has the wrong size")
        hess = np.zeros((m3, m3))
        hess[np.tril_indices(m3)] = lt
        hess = hess + np.tril(hess, -1).T
    dd = None
    if "Dipole Derivatives" in data:
        dd = np.asarray(data["Dipole Derivatives"], float).reshape(3 * n, 3)
    return Fchk(
        title=title, route=route,
        charge=int(data.get("Charge", 0)), multiplicity=int(data.get("Multiplicity", 1)),
        numbers=z, coords_bohr=xyz, masses=masses,
        energy=float(data["Total Energy"]), scf_energy=data.get("SCF Energy"),
        hessian=hess, dipole_derivatives=dd,
    )


def read_gaussian_log(text: str) -> dict:
    """Energies and checks from a Gaussian optimisation + frequency log."""
    out: dict = {"program": "Gaussian"}
    scf = re.findall(r"SCF Done:\s+E\((\S+)\)\s+=\s+(-?\d+\.\d+)", text)
    td = re.findall(r"Total Energy, E\((?:TD-HF/TD-DFT|CIS|TD)\)\s+=\s+(-?\d+\.\d+)", text)
    if not scf and not td:
        raise ValueError("No 'SCF Done' line: this does not look like a Gaussian log")
    out["scf_method"] = scf[-1][0] if scf else None
    out["scf_energy"] = float(scf[-1][1]) if scf else None
    out["td_energy"] = float(td[-1]) if td else None
    out["energy"] = out["td_energy"] if td else out["scf_energy"]
    out["state"] = "excited (TD-DFT)" if td else "ground-state determinant"
    zpe = re.findall(r"Zero-point correction=\s+(-?\d+\.\d+)", text)
    out["zpe"] = float(zpe[-1]) if zpe else None
    route = re.search(r"^ #([^\n]*(?:\n [^-\n][^\n]*)*)", text, re.M)
    # Gaussian wraps the route at a fixed width, so the pieces join without a separator
    out["route"] = ("#" + "".join(x[1:] if i else x for i, x in enumerate(route.group(1).splitlines()))).strip() if route else None
    mult = re.findall(r"Charge =\s*(-?\d+)\s+Multiplicity =\s*(\d+)", text)
    if mult:
        out["charge"], out["multiplicity"] = int(mult[0][0]), int(mult[0][1])
    out["normal_termination"] = "Normal termination of Gaussian" in text
    out["stationary_point"] = "Stationary point found" in text
    freqs: list[float] = []
    # the last frequency section is the one of the converged geometry
    sections = text.split("Harmonic frequencies (cm**-1)")
    if len(sections) > 1:
        body = sections[-1].split("- Thermochemistry -")[0]
        for line in body.splitlines():
            if line.strip().startswith("Frequencies --"):
                freqs.extend(float(x) for x in line.split("--")[1].split())
    out["frequencies"] = freqs[:10]
    out["n_imaginary"] = sum(1 for f in freqs if f < 0) if freqs else None
    exc = re.findall(
        r"Excited State\s+(\d+):\s+(\S+)\s+(-?\d+\.\d+) eV\s+(-?\d+\.\d+) nm\s+f=(-?\d+\.\d+)", text
    )
    if exc:
        last: dict[int, dict] = {}
        for k, lab, ev, nm, f in exc:  # keep the last printing of each state
            last[int(k)] = {"index": int(k), "label": lab, "energy_ev": float(ev), "wavelength_nm": float(nm), "f_osc": float(f)}
        out["excited_states"] = [last[k] for k in sorted(last)][:20]
    warnings = []
    if not out["normal_termination"]:
        warnings.append("The job did not end with 'Normal termination'.")
    if freqs and out["n_imaginary"]:
        warnings.append(f"{out['n_imaginary']} imaginary frequency(ies): the geometry is not a minimum.")
    if not freqs:
        warnings.append("No frequencies found: run Opt Freq so ORCA_ESD gets a Hessian.")
    out["warnings"] = warnings
    return out


# ---------------------------------------------------------------- stage 2: Hessian handoff

def _tr_basis(coords: np.ndarray, masses: np.ndarray) -> np.ndarray:
    """Orthonormal translations and rotations in mass-weighted coordinates (3N, k)."""
    n = len(masses)
    sm = np.sqrt(masses)
    com = (masses[:, None] * coords).sum(0) / masses.sum()
    r = coords - com
    vecs = []
    for a in range(3):
        v = np.zeros((n, 3))
        v[:, a] = sm
        vecs.append(v.ravel())
    for a in range(3):
        axis = np.zeros(3)
        axis[a] = 1.0
        v = np.cross(axis, r) * sm[:, None]
        vecs.append(v.ravel())
    d = np.array(vecs).T
    u, sv, _ = np.linalg.svd(d, full_matrices=False)
    return u[:, sv > 1e-6 * sv.max()]


def normal_modes(hessian: np.ndarray, coords_bohr: np.ndarray, masses: np.ndarray):
    """Harmonic frequencies (cm-1, imaginary as negative) and Cartesian modes.

    Translations and rotations are projected out and listed first with zero
    frequency, the way ORCA writes them in a .hess file. Modes are columns,
    un-mass-weighted and normalised.
    """
    m3 = len(masses) * 3
    w = np.repeat(1.0 / np.sqrt(masses), 3)
    hm = hessian * w[:, None] * w[None, :]
    d = _tr_basis(coords_bohr, masses)
    p = np.eye(m3) - d @ d.T
    hp = p @ hm @ p
    hp = 0.5 * (hp + hp.T)
    vals, vecs = np.linalg.eigh(hp)
    overlap = ((d.T @ vecs) ** 2).sum(0)
    ntr = d.shape[1]
    tr_idx = np.argsort(-overlap)[:ntr]
    vib_idx = np.array([i for i in np.argsort(vals) if i not in set(tr_idx)], int)
    freqs = np.zeros(m3)
    modes = np.zeros((m3, m3))
    ev = vals[vib_idx]
    freqs[ntr:] = np.sign(ev) * np.sqrt(np.abs(ev)) * AU_FREQ_CM
    cart = vecs[:, vib_idx] * w[:, None]
    cart /= np.linalg.norm(cart, axis=0)
    modes[:, ntr:] = cart
    return freqs, modes, ntr


def _blocks(mat: np.ndarray, ncol: int = 5) -> str:
    rows, cols = mat.shape
    out = []
    for c0 in range(0, cols, ncol):
        cs = range(c0, min(c0 + ncol, cols))
        out.append(" " * 6 + "".join(f"{c:>19d}" for c in cs) + "    ")
        for r in range(rows):
            out.append(f"{r:>7d}    " + "".join(f"{mat[r, c]:19.10E}" for c in cs))
    return "\n".join(out)


def hess_from_fchk(f: Fchk) -> str:
    """An ORCA .hess file (geometry, Hessian, frequencies, modes) from a Gaussian .fchk."""
    if f.hessian is None:
        raise ValueError("This .fchk file has no Hessian ('Cartesian Force Constants'): run Freq in Gaussian")
    freqs, modes, _ = normal_modes(f.hessian, f.coords_bohr, f.masses)
    n = len(f.masses)
    m3 = 3 * n
    parts = [
        "",
        "$orca_hessian_file",
        "",
        "$act_atom",
        "  0",
        "",
        "$act_coord",
        "  0",
        "",
        "$act_energy",
        f"    {f.energy:20.12f}",
        "",
        "$hessian",
        str(m3),
        _blocks(f.hessian),
        "",
        "$vibrational_frequencies",
        str(m3),
        "\n".join(f"{i:>5d}  {v:16.6f}" for i, v in enumerate(freqs)),
        "",
        "$normal_modes",
        f"{m3} {m3}",
        _blocks(modes),
        "",
        "#",
        "# The atoms: label  mass x y z (in bohrs)",
        "#",
        "$atoms",
        str(n),
        "\n".join(
            f" {s:<2s} {m:12.5f} {x:18.12f} {y:18.12f} {z:18.12f}"
            for s, m, (x, y, z) in zip(f.symbols, f.masses, f.coords_bohr)
        ),
        "",
        "$actual_temperature",
        "  0.000000",
        "",
    ]
    if f.dipole_derivatives is not None:
        parts += [
            "$dipole_derivatives",
            str(m3),
            "\n".join(f"{a:16.8E} {b:16.8E} {c:16.8E}" for a, b, c in f.dipole_derivatives),
            "",
        ]
    parts += [
        "#",
        f"# Converted by Reticore Studio from a Gaussian .fchk file ({f.title[:60]})",
        "#",
        "",
        "$end",
        "",
    ]
    return "\n".join(parts)


def xyz_from_fchk(f: Fchk, comment: str) -> str:
    return f"{len(f.numbers)}\n{comment}\n{_xyz_lines(f.symbols, f.coords_ang)}\n"


def _same_molecule(a: Fchk, b: Fchk) -> bool:
    return len(a.numbers) == len(b.numbers) and bool(np.all(a.numbers == b.numbers))


def handoff(s0: Fchk, s1: Fchk, t1: Fchk, s: Settings, logs: dict[str, dict] | None = None) -> dict:
    """Stage 2: energies, checks, .hess/.xyz files and the ORCA SOC inputs."""
    for lab, f in (("S1", s1), ("T1", t1)):
        if not _same_molecule(s0, f):
            raise ValueError(f"The {lab} .fchk file is a different molecule from S0")
    if t1.multiplicity not in (1, 3):
        raise ValueError("The T1 .fchk file has neither singlet nor triplet multiplicity")
    logs = logs or {}
    warnings: list[str] = []
    freqs = {}
    for lab, f in (("S0", s0), ("S1", s1), ("T1", t1)):
        if f.hessian is None:
            raise ValueError(f"The {lab} .fchk file has no Hessian: run Opt Freq and formchk")
        fr, _, ntr = normal_modes(f.hessian, f.coords_bohr, f.masses)
        vib = fr[ntr:]
        freqs[lab] = [round(float(x), 2) for x in vib[:6]]
        n_imag = int((vib < -20).sum())
        if n_imag:
            warnings.append(f"{lab}: {n_imag} imaginary frequency(ies) below -20 cm-1. ORCA_ESD needs true minima; re-optimise first.")
        lg = logs.get(lab)
        if lg:
            warnings += [f"{lab} log: {w}" for w in lg.get("warnings", [])]
            if lg.get("energy") is not None and abs(lg["energy"] - f.energy) > 2e-5:
                warnings.append(
                    f"{lab}: the .log energy ({lg['energy']:.6f}) and .fchk energy ({f.energy:.6f}) differ. "
                    "Are they from the same job?"
                )
    if s1.energy <= s0.energy:
        warnings.append("E(S1) is not above E(S0): the S1 .fchk may hold a ground-state energy. Check that it came from the TD-DFT run.")
    energies = {"S0": s0.energy, "S1": s1.energy, "T1": t1.energy}
    levels = levels_from_energies(energies)
    s.charge = s0.charge
    files = {
        "S0.hess": hess_from_fchk(s0),
        "S1.hess": hess_from_fchk(s1),
        "T1.hess": hess_from_fchk(t1),
        "S0.xyz": xyz_from_fchk(s0, f"{s.name} S0 optimised (Gaussian)"),
        "S1.xyz": xyz_from_fchk(s1, f"{s.name} S1 optimised (Gaussian TD-DFT)"),
        "T1.xyz": xyz_from_fchk(t1, f"{s.name} T1 optimised (Gaussian)"),
    }
    files.update(soc_inputs(s))
    files["README.txt"] = README_SOC.format(name=s.name, **levels)
    zpe = {k: logs[k]["zpe"] for k in logs if logs[k].get("zpe") is not None}
    if len(zpe) == 3:
        levels["zpe_corrected"] = levels_from_energies(
            {k: energies[k] + zpe[k] for k in energies}
        )
    return {"energies": energies, "levels": levels, "frequencies": freqs, "warnings": warnings, "files": files,
            "notes": s.notes()}


def levels_from_energies(e: dict[str, float]) -> dict:
    s1 = (e["S1"] - e["S0"]) * HARTREE_EV
    t1 = (e["T1"] - e["S0"]) * HARTREE_EV
    dst = (e["S1"] - e["T1"])
    return {
        "S1_eV": s1, "T1_eV": t1, "dEST_eV": dst * HARTREE_EV,
        "dEST_cm": dst * HARTREE_CM,
        "dele_isc_cm": dst * HARTREE_CM,  # E(initial S1) - E(final T1)
        "dele_risc_cm": -dst * HARTREE_CM,  # E(initial T1) - E(final S1)
        "dele_fluor_cm": (e["S1"] - e["S0"]) * HARTREE_CM,
        "dele_phosp_cm": (e["T1"] - e["S0"]) * HARTREE_CM,
    }


README_SOC = """\
ISC / RISC workflow, stage 3 of 4: ORCA spin-orbit coupling ({name})

Adiabatic energies from Gaussian (no zero-point energy, as ORCA_ESD wants):
  S1 = {S1_eV:.3f} eV, T1 = {T1_eV:.3f} eV, dE(ST) = {dEST_eV:.3f} eV = {dEST_cm:.1f} cm-1

Files:
  S0.hess S1.hess T1.hess   Gaussian Hessians in ORCA .hess format
  S0.xyz  S1.xyz  T1.xyz    optimised geometries
  04_soc_T1geom.inp         S1-T1 SOCMEs at the T1 geometry (for ISC S1 -> T1)
  04_soc_S1geom.inp         S1-T1 SOCMEs at the S1 geometry (for RISC T1 -> S1)
  run_orca_soc.sh           runs both (set ORCA to the full path of orca)

ORCA_ESD evaluates everything at the geometry of the FINAL state, hence the
two SOC runs. Load both .out files in Reticore Studio for stage 4.
"""


def _pal(s: Settings) -> str:
    return f"%pal nprocs {s.nprocs} end\n%maxcore {s.maxcore}\n"


def soc_inputs(s: Settings) -> dict[str, str]:
    """SOC-TD-DFT single points between singlets and triplets."""
    files = {}
    for geom, purpose in (("T1", "ISC S1 -> T1"), ("S1", "RISC T1 -> S1")):
        files[f"04_soc_{geom}geom.inp"] = (
            f"# {s.name}: S-T spin-orbit coupling at the {geom} geometry, for {purpose}\n"
            f"! {s.orca_level()} RI-SOMF(1X)\n"
            f"{_pal(s)}"
            "%tddft\n"
            f"  nroots  {s.nstates}\n"
            "  tda     false\n"
            "  triplets true\n"
            "  dosoc   true\n"
            "end\n"
            f"* xyzfile {s.charge} 1 {geom}.xyz\n"
        )
    files["run_orca_soc.sh"] = (
        "#!/bin/bash\n"
        "# ORCA must be called with its full path for parallel runs.\n"
        "ORCA=${ORCA:-$(command -v orca)}\n"
        "set -e\n"
        "for job in 04_soc_T1geom 04_soc_S1geom; do\n"
        "  \"$ORCA\" \"$job.inp\" > \"$job.out\"\n"
        "done\n"
    )
    return files


# ---------------------------------------------------------------- ORCA readers

_SOC_ROW = re.compile(
    r"^\s*(\d+)\s+(\d+)\s+"
    r"\(\s*(-?\d+\.\d+)\s*,\s*(-?\d+\.\d+)\s*\)\s+"
    r"\(\s*(-?\d+\.\d+)\s*,\s*(-?\d+\.\d+)\s*\)\s+"
    r"\(\s*(-?\d+\.\d+)\s*,\s*(-?\d+\.\d+)\s*\)"
)


def read_orca_soc(text: str) -> dict:
    """The SOCME table between triplets and singlets from an ORCA SOC-TD-DFT output."""
    key = "CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS"
    i = text.rfind(key)
    if i < 0:
        raise ValueError("No 'CALCULATED SOCME BETWEEN TRIPLETS AND SINGLETS' table: was DOSOC TRUE set?")
    rows = []
    started = False
    for line in text[i:].splitlines()[1:]:
        m = _SOC_ROW.match(line)
        if m:
            started = True
            t, s_ = int(m.group(1)), int(m.group(2))
            v = [float(x) for x in m.groups()[2:]]
            z, x, y = complex(v[0], v[1]), complex(v[2], v[3]), complex(v[4], v[5])
            total = math.sqrt(abs(z) ** 2 + abs(x) ** 2 + abs(y) ** 2)
            rows.append({"T": t, "S": s_, "z": [z.real, z.imag], "x": [x.real, x.imag], "y": [y.real, y.imag],
                         "total_cm": total})
        elif started and line.strip() and not line.strip().startswith("-"):
            break
    if not rows:
        raise ValueError("The SOCME table is empty")
    out = {"program": "ORCA", "kind": "soc", "rows": rows}
    out.update(socme_for(rows, t=1, s=1))
    return out


def socme_for(rows: list[dict], t: int = 1, s: int = 1) -> dict:
    """Effective SOCME for the ESD input (ORCA 6.1 manual, ISC section).

    Singlet -> triplet (final state triplet): sum the three sublevels,
    SOCME = sqrt(|z|^2 + |x|^2 + |y|^2). Triplet -> singlet (final state
    singlet): average them, SOCME = sqrt((|z|^2 + |x|^2 + |y|^2) / 3).
    """
    for r in rows:
        if r["T"] == t and r["S"] == s:
            tot = r["total_cm"]
            return {
                "pair": f"T{t}-S{s}",
                "socme_total_cm": tot,
                "socme_isc_au": tot / HARTREE_CM,
                "socme_risc_au": tot / math.sqrt(3) / HARTREE_CM,
            }
    raise ValueError(f"No T{t}-S{s} row in the SOCME table")


_RATE = re.compile(r"The calculated\s+(.+?)\s+rate constant is\s*([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)\s*s-1")
_FCHT = re.compile(r"with\s+([\d.]+)%\s+from FC and\s+([\d.]+)%\s+from HT")


def _kind(word: str) -> str:
    w = word.lower()
    if "fluor" in w:
        return "fluorescence"
    if "phos" in w:
        return "phosphorescence"
    if "internal" in w:
        return "ic"
    if "isc" in w or "intersystem" in w:
        return "isc"
    return w


def read_orca_esd(text: str) -> dict:
    """Rate constants from an ORCA_ESD output (one per job when $NEW_JOB is used)."""
    rates = []
    for m in _RATE.finditer(text):
        after = text[m.end(): m.end() + 300]
        ft = _FCHT.search(after)
        rates.append({
            "kind": _kind(m.group(1)),
            "label": m.group(1),
            "rate": float(m.group(2)),
            "fc_percent": float(ft.group(1)) if ft else None,
            "ht_percent": float(ft.group(2)) if ft else None,
            "refractive_index_scaled": after.lstrip().startswith("*") or "*The rate is multiplied" in after[:200],
        })
    if not rates:
        raise ValueError("No 'The calculated ... rate constant is' line: did ORCA_ESD finish?")
    dele = re.findall(r"Adiabatic energy difference:\s+(-?[\d.]+)\s*cm-1", text)
    temp = re.findall(r"Temperature used:\s+([\d.]+)\s*K", text)
    upper = text.upper()
    direction = None
    m_i = re.search(r"ISCISHESS(?:IAN)?\s+\"?([^\"\s]+)", upper)
    if m_i:  # the initial-state Hessian names the direction when the files keep the workflow's names
        name = m_i.group(1).rsplit("/", 1)[-1]
        direction = "risc" if "T1" in name else "isc" if "S1" in name else None
    return {
        "program": "ORCA", "kind": "esd", "rates": rates,
        "adiabatic_cm": float(dele[-1]) if dele else None,
        "temperature": float(temp[-1]) if temp else None,
        "isc_direction": direction,
        "finished": "ORCA ESD FINISHED WITHOUT ERROR" in text or "ORCA TERMINATED NORMALLY" in text,
    }


def combine_rates(esd: dict, role: str) -> dict:
    """One rate for a step, following the sublevel rules of the ORCA manual.

    ``isc`` (final triplet): sum over the sublevel jobs. ``risc`` (final
    singlet) and ``phosphorescence`` (initial triplet): average them.
    ``fluorescence``: the single rate. A single ISC/RISC job written with an
    effective SOCME is already the observed rate.
    """
    want = {"isc": "isc", "risc": "isc", "fluorescence": "fluorescence", "phosphorescence": "phosphorescence"}[role]
    ks = [r["rate"] for r in esd["rates"] if r["kind"] == want]
    if not ks:
        raise ValueError(f"No {want} rate in this output")
    if len(ks) == 1:
        k, how = ks[0], "single job"
    elif role == "isc":
        k, how = float(sum(ks)), f"sum of {len(ks)} triplet sublevels"
    else:
        k, how = float(sum(ks) / len(ks)), f"average of {len(ks)} triplet sublevels"
    return {"role": role, "rate": k, "how": how, "parts": ks}


# ---------------------------------------------------------------- stage 4: ESD inputs

def esd_inputs(s: Settings, levels: dict, socme: dict | None = None) -> dict[str, str]:
    """ORCA_ESD inputs for ISC, RISC and (optionally) fluorescence and phosphorescence.

    Without Herzberg-Teller the SOCME comes from the SOC runs (``socme`` with
    ``isc_au`` and ``risc_au``), as in the manual's acetophenone example. With
    Herzberg-Teller each triplet sublevel is its own TD-DFT job (TROOTSSL 1, 0,
    -1), as in the manual's anthracene example, so no SOCME is needed.
    """
    files: dict[str, str] = {}
    temp = f"{s.temperature:g}"
    d_isc, d_risc = levels["dele_isc_cm"], levels["dele_risc_cm"]
    if s.herzberg_teller:
        def ht_job(ihess, fhess, dele, xyz, ssl):
            return (
                f"! {s.orca_level()} ESD(ISC) RI-SOMF(1X)\n{_pal(s)}"
                f"%TDDFT  NROOTS  {s.nstates}\n        SROOT   1\n        TROOT   1\n"
                f"        TROOTSSL {ssl}\n        TDA     FALSE\n        DOSOC   TRUE\nEND\n"
                f"%ESD    ISCISHESS       \"{ihess}\"\n        ISCFSHESS       \"{fhess}\"\n"
                f"        USEJ            TRUE\n        DOHT            TRUE\n"
                f"        TEMP            {temp}\n        DELE            {dele:.0f}\nEND\n"
                f"* XYZFILE {s.charge} 1 {xyz}\n"
            )
        files["05_isc_S1_to_T1.inp"] = (
            f"# {s.name}: k_ISC S1 -> T1 with Herzberg-Teller; the rate is the SUM of the three sublevel jobs\n"
            + "\n$NEW_JOB\n\n".join(ht_job("S1.hess", "T1.hess", d_isc, "T1.xyz", ssl) for ssl in (1, 0, -1))
        )
        files["06_risc_T1_to_S1.inp"] = (
            f"# {s.name}: k_RISC T1 -> S1 with Herzberg-Teller; the rate is the AVERAGE of the three sublevel jobs\n"
            + "\n$NEW_JOB\n\n".join(ht_job("T1.hess", "S1.hess", d_risc, "S1.xyz", ssl) for ssl in (1, 0, -1))
        )
    else:
        if not socme or socme.get("isc_au") is None or socme.get("risc_au") is None:
            raise ValueError("Load both SOC outputs first (or switch on Herzberg-Teller, which needs no SOCME)")

        def fc_job(title, ihess, fhess, dele, soc, xyz):
            return (
                f"# {s.name}: {title}\n"
                "! ESD(ISC) NOITER\n"
                f"{_pal(s)}"
                "%ESD\n"
                f"  ISCISHESS  \"{ihess}\"\n"
                f"  ISCFSHESS  \"{fhess}\"\n"
                "  USEJ       TRUE\n"
                f"  TEMP       {temp}\n"
                f"  DELE       {dele:.0f}\n"
                f"  SOCME      0.0, {soc:.4e}\n"
                "END\n"
                f"* XYZFILE {s.charge} 1 {xyz}\n"
            )
        files["05_isc_S1_to_T1.inp"] = fc_job(
            "k_ISC S1 -> T1 (SOCME summed over the T1 sublevels, at the T1 geometry)",
            "S1.hess", "T1.hess", d_isc, socme["isc_au"], "T1.xyz")
        files["06_risc_T1_to_S1.inp"] = fc_job(
            "k_RISC T1 -> S1 (SOCME averaged over the T1 sublevels, at the S1 geometry; DELE < 0 is uphill)",
            "T1.hess", "S1.hess", d_risc, socme["risc_au"], "S1.xyz")
    if s.fluorescence:
        files["07_fluorescence_S1.inp"] = (
            f"# {s.name}: radiative rate k_F S1 -> S0 (ground-state geometry, as ESD(FLUOR) wants)\n"
            f"! {s.orca_level()} ESD(FLUOR)\n{_pal(s)}"
            f"%TDDFT\n  NROOTS     {s.nstates}\n  IROOT      1\n  TDA        FALSE\nEND\n"
            "%ESD\n  GSHESSIAN  \"S0.hess\"\n  ESHESSIAN  \"S1.hess\"\n  DOHT       TRUE\n"
            f"  TEMP       {temp}\n  DELE       {levels['dele_fluor_cm']:.0f}\nEND\n"
            f"* XYZFILE {s.charge} 1 S0.xyz\n"
        )
    if s.phosphorescence:
        def ph(iroot):
            return (
                f"! {s.orca_level()} ESD(PHOSP) RI-SOMF(1X)\n{_pal(s)}"
                f"%TDDFT\n  NROOTS  {max(s.nstates, 10)}\n  DOSOC   TRUE\n  TDA     FALSE\n  IROOT   {iroot}\nEND\n"
                "%ESD    GSHESSIAN       \"S0.hess\"\n        TSHESSIAN       \"T1.hess\"\n"
                f"        DOHT            TRUE\n        TEMP            {temp}\n"
                f"        DELE            {levels['dele_phosp_cm']:.0f}\nEND\n"
                f"* XYZFILE {s.charge} 1 S0.xyz\n"
            )
        files["08_phosphorescence_T1.inp"] = (
            f"# {s.name}: radiative rate k_P T1 -> S0; the rate is the AVERAGE of the three sublevels (IROOT 1, 2, 3)\n"
            + "\n$NEW_JOB\n\n".join(ph(i) for i in (1, 2, 3))
        )
    jobs = [k[:-4] for k in sorted(files) if k.endswith(".inp")]
    files["run_orca_esd.sh"] = (
        "#!/bin/bash\n"
        "# Run in the folder that holds S0.hess, S1.hess, T1.hess and the .xyz files from stage 2.\n"
        "ORCA=${ORCA:-$(command -v orca)}\n"
        "set -e\n"
        f"for job in {' '.join(jobs)}; do\n"
        "  \"$ORCA\" \"$job.inp\" > \"$job.out\"\n"
        "done\n"
    )
    files["README.txt"] = README_ESD.format(
        name=s.name, dele_isc=d_isc, dele_risc=d_risc,
        soc=("Herzberg-Teller: each triplet sublevel is computed (TROOTSSL 1, 0, -1)" if s.herzberg_teller else
             f"SOCME (a.u.): ISC {socme['isc_au']:.4e}, RISC {socme['risc_au']:.4e}"),
    )
    return files


README_ESD = """\
ISC / RISC workflow, stage 4 of 4: ORCA_ESD rates ({name})

Copy these files next to S0.hess, S1.hess, T1.hess and the .xyz files from
stage 3, then run run_orca_esd.sh.

  DELE ISC  (S1 -> T1) = {dele_isc:.0f} cm-1
  DELE RISC (T1 -> S1) = {dele_risc:.0f} cm-1 (negative: uphill)
  {soc}

Rules from the ORCA manual: k_ISC sums the three triplet sublevels (final
state is a triplet); k_RISC averages them (final state is a singlet); the
phosphorescence rate averages the three sublevels. Reticore Studio applies
these rules when you load the .out files.

Check both Hessians have no imaginary frequencies and that USEJ (Duschinsky
rotation) is on: ISC rates depend strongly on it. ISC rates are very
sensitive to DELE, so also look at S1 -> T2 if T2 lies below S1 (El-Sayed).
"""


# ---------------------------------------------------------------- summary for the diagram

def summary(levels: dict, rates: dict, temperature: float = 298.15) -> dict:
    """Numbers for the Jablonski diagram, with a detailed-balance check.

    For S1 <-> T1 in equilibrium, k_RISC / k_ISC ~ (1/3) exp(-dE_ST / kT):
    the triplet has three sublevels and RISC is uphill by dE_ST. The check is
    approximate (it ignores the vibrational partition functions) but a large
    mismatch usually means a wrong DELE or SOCME in one of the two runs.
    """
    out = {"levels": levels, "rates": rates, "temperature": temperature, "checks": []}
    k_isc, k_risc = rates.get("isc"), rates.get("risc")
    dst = levels.get("dEST_eV")
    if k_isc and dst is not None:
        est = k_isc / 3.0 * math.exp(-dst / (KB_EV * temperature))
        out["risc_detailed_balance"] = est
        if k_risc:
            ratio = k_risc / est
            out["checks"].append({
                "name": "Detailed balance",
                "text": f"k_RISC / [k_ISC/3 · exp(-ΔE_ST/kT)] = {ratio:.2g}",
                "ok": 0.1 <= ratio <= 10,
            })
    if k_isc:
        out["tau_isc_ps"] = 1e12 / k_isc
    k_f = rates.get("fluorescence")
    if k_isc and k_f:
        out["phi_isc_upper"] = k_isc / (k_isc + k_f)
    if dst is not None:
        out["tadf_like"] = dst < 0.2
    return out

