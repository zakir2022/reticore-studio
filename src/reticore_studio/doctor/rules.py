# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The error doctor's knowledge: known failures, their causes and their fixes.

Every rule cites where its advice comes from: the program's own manual or
wiki, or an answer from the developers or experienced users on the
program's forum or mailing list. Keep it that way when adding a rule.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Callable

from . import editors as ed
from . import extract as ex

# ---------------------------------------------------------------- sources
SOURCES: dict[str, tuple[str, str]] = {
    # VASP
    "vasp-zbrent": ("VASP Forum: ZBRENT fatal error in bracketing, answer from the VASP team", "https://vasp.at/forum/viewtopic.php?p=7415"),
    "vasp-edddav": ("VASP Forum: on solving \"Error EDDDAV: Call to ZHEGV failed\"", "https://vasp.at/forum/viewtopic.php?p=19028"),
    "vasp-subspace": ("VASP Forum: Sub-Space-Matrix is not hermitian, answer from the VASP team", "https://vasp.at/forum/viewtopic.php?p=5376"),
    "vasp-sgrcon": ("VASP Forum: internal error in subroutine SGRCON, moderator answer", "https://vasp.at/forum/viewtopic.php?p=27388"),
    "vasp-zpotrf": ("VASP Forum: LAPACK: Routine ZPOTRF failed, answer from the VASP team", "https://vasp.at/forum/viewtopic.php?p=2254"),
    "vasp-difficult": ("VASP Wiki: Troubleshooting electronic convergence", "https://vasp.at/wiki/Difficult_to_converge_systems"),
    "vasp-algo": ("VASP Wiki: ALGO", "https://vasp.at/wiki/ALGO"),
    "vasp-nelm": ("VASP Wiki: NELM", "https://vasp.at/wiki/NELM"),
    "vasp-nbands": ("VASP Wiki: NBANDS", "https://vasp.at/wiki/NBANDS"),
    "vasp-symprec": ("VASP Wiki: SYMPREC", "https://vasp.at/wiki/SYMPREC"),
    "vasp-ibrion": ("VASP Wiki: IBRION", "https://vasp.at/wiki/IBRION"),
    "vasp-ediff": ("VASP Wiki: EDIFF", "https://vasp.at/wiki/EDIFF"),
    # Quantum ESPRESSO
    "qe-input": ("Quantum ESPRESSO: pw.x input description (INPUT_PW)", "https://www.quantum-espresso.org/Doc/INPUT_PW.html"),
    "qe-mixing": ("QE users list: convergence not achieved, lower mixing_beta", "https://lists.quantum-espresso.org/pipermail/users/2021-November/048228.html"),
    "qe-cholesky": ("QE users list: problems computing cholesky", "https://lists.quantum-espresso.org/pipermail/users/2021-April/047267.html"),
    "qe-bfgs": ("QE users list: bfgs history already reset, answer by P. Giannozzi", "https://lists.quantum-espresso.org/pipermail/users/2010-January/015485.html"),
    # CP2K
    "cp2k-conv": ("CP2K Manual: How to make a SCF run converge", "https://manual.cp2k.org/trunk/methods/dft/convergence.html"),
    "cp2k-metal": ("CP2K Forum: SCF not converged, switch OT to diagonalisation with smearing (M. Iannuzzi, M. Watkins)", "https://groups.google.com/g/cp2k/c/D0LCYMVZJgs"),
    "cp2k-cholesky": ("CP2K Forum: Cholesky decomposition failed", "https://groups.google.com/g/cp2k/c/rDcOuPSL2_k"),
    "cp2k-geo": ("CP2K Manual: MOTION / GEO_OPT", "https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/GEO_OPT.html"),
    # ORCA
    "orca-scf": ("ORCA Manual: Self-Consistent Field (SCF)", "https://orca-manual.mpi-muelheim.mpg.de/contents/essentialelements/scf.html"),
    "orca-scfconv": ("ORCA Manual: SCF convergence (detailed)", "https://faccts.de/docs/orca/6.0/manual/contents/detailed/scfconv.html"),
    "orca-opt": ("ORCA Manual: Geometry optimizations", "https://orca-manual.mpi-muelheim.mpg.de/contents/structurereactivity/optimizations.html"),
    # Gaussian
    "g-scf": ("Gaussian: SCF keyword", "https://gaussian.com/scf/"),
    "g-opt": ("Gaussian: Opt keyword", "https://gaussian.com/opt/"),
    "g-geom": ("Gaussian: Geom keyword", "https://gaussian.com/geom/"),
    "g-freq-faq": ("Gaussian FAQ: optimization finished but the frequency job says it is not converged", "https://gaussian.com/faq3/"),
    "g-l103": ("CCL: FormBX had a problem / linear bends in Gaussian optimizations", "https://server.ccl.net/chemistry/resources/messages/2014/09/03.002-dir/index.html"),
    "g-molspec": ("Gaussian: Molecule specification (charge and multiplicity)", "https://gaussian.com/molspec/"),
    "g-link0": ("Gaussian: Link 0 commands (%Mem)", "https://gaussian.com/link0/"),
    "g-input": ("Gaussian: Input file layout", "https://gaussian.com/input/"),
    # GAMESS
    "gms-docs": ("GAMESS documentation (INPUT.DOC)", "https://www.msg.chem.iastate.edu/GAMESS/documentation.html"),
    "gms-scf": ("GAMESS input: $SCF group", "https://myweb.liu.edu/~nmatsuna/gamess/input/SCF.html"),
    "gms-contrl": ("GAMESS input: $CONTRL group", "https://myweb.liu.edu/~nmatsuna/gamess/input/CONTRL.html"),
    "gms-statpt": ("GAMESS input: $STATPT group", "https://myweb.liu.edu/~nmatsuna/gamess/input/STATPT.html"),
    # Siesta
    "siesta-scf": ("Siesta docs: The self-consistent-field cycle", "https://docs.siesta-project.org/projects/siesta/en/latest/tutorials/basic/scf-convergence/"),
    "siesta-md": ("Siesta docs: Molecular dynamics and CG relaxations", "https://docs.siesta-project.org/projects/siesta/en/latest/tutorials/advanced/molecular-dynamics/index.html"),
    # Jaguar
    "jaguar-scf": ("Jaguar Command Reference: keywords for SCF methods (maxit, iacscf, vshift)", "https://learn.schrodinger.com/"),
    "jaguar-geopt": ("Jaguar Command Reference: geometry optimization keywords (maxitg, check_min)", "https://learn.schrodinger.com/"),
    # QuantumATK
    "qatk-iters": ("QuantumATK: Exceeded Maximum Number of Self-Consistent Iterations", "https://docs.quantumatk.com/intro/installation/troubleshooting/errors_iters.html"),
    "qatk-icp": ("QuantumATK manual: IterationControlParameters", "https://docs.quantumatk.com/manual/Types/IterationControlParameters/IterationControlParameters.html"),
    "qatk-opt": ("QuantumATK manual: OptimizeGeometry", "https://docs.quantumatk.com/manual/Types/OptimizeGeometry/OptimizeGeometry.html"),
}


# ---------------------------------------------------------------- data types
@dataclass
class Change:
    """One edit to one input file. ``kind`` names the file: INCAR, KPOINTS, POSCAR or input."""

    kind: str
    label: str
    apply: Callable[[str], str] | None = None
    new_file: tuple[str, str] | None = None  # (name, text) for a file the doctor writes itself


@dataclass
class Finding:
    id: str
    severity: str  # error | warning | info
    title: str
    cause: str
    advice: list[str]
    sources: list[str]
    evidence: list[tuple[int, str]] = field(default_factory=list)
    changes: list[Change] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "id": self.id,
            "severity": self.severity,
            "title": self.title,
            "cause": self.cause,
            "advice": self.advice,
            "evidence": [{"line": n, "text": t} for n, t in self.evidence],
            "changes": [{"file": c.kind if not c.new_file else c.new_file[0], "label": c.label} for c in self.changes],
            "sources": [{"title": SOURCES[s][0], "url": SOURCES[s][1]} for s in self.sources],
        }


class Context:
    def __init__(self, program: str, text: str, inputs: dict[str, str]):
        self.program = program
        self.text = text
        self.lines = text.splitlines()
        self.inputs = inputs  # kind -> text

    def find(self, pattern: str, flags: int = 0, limit: int = 3) -> list[tuple[int, str]]:
        rx = re.compile(pattern, flags)
        hits = []
        for i, line in enumerate(self.lines):
            if rx.search(line):
                hits.append((i + 1, line.rstrip()))
                if len(hits) >= limit:
                    break
        return hits

    def last(self, pattern: str, flags: int = 0) -> list[tuple[int, str]]:
        rx = re.compile(pattern, flags)
        for i in range(len(self.lines) - 1, -1, -1):
            if rx.search(self.lines[i]):
                return [(i + 1, self.lines[i].rstrip())]
        return []

    def inp(self, kind: str = "input") -> str:
        return self.inputs.get(kind, "")


RULES: dict[str, list[Callable[[Context], list[Finding]]]] = {p: [] for p in ex.PROGRAMS}


def rule(program: str):
    def deco(fn):
        RULES[program].append(fn)
        return fn
    return deco


def _num(s: str | None) -> float | None:
    if s is None:
        return None
    try:
        return float(re.sub(r"[dD]", "e", s.split()[0].strip("'\"")))
    except (ValueError, IndexError):
        return None


def incar(key: str, value: str) -> Change:
    return Change("INCAR", f"{key} = {value}", lambda t: ed.incar_set(t, key, value))


# ================================================================= VASP
@rule("vasp")
def vasp_zbrent(c: Context):
    ev = c.find(r"ZBRENT: fatal error")
    if not ev:
        return []
    return [Finding(
        "vasp-zbrent", "error", "ZBRENT: the line search of the relaxation failed",
        "The conjugate-gradient relaxation (IBRION = 2) could not bracket the energy minimum along its search "
        "direction. The VASP team says this usually means the structure is already close to converged and the "
        "forces are too noisy for the line search, or the first steps were unreasonable.",
        ["Copy CONTCAR to POSCAR and continue from the last structure, as VASP's own message suggests.",
         "If the forces in the last ionic steps are already small, switch to the RMM-DIIS optimizer (IBRION = 1) "
         "with ADDGRID = .TRUE. and tighter electronic convergence, as recommended on the VASP forum.",
         "If it failed in the first few steps, check the input geometry for atoms that are too close and use a smaller POTIM."],
        ["vasp-zbrent", "vasp-ibrion", "vasp-ediff"], ev,
        [incar("IBRION", "1"), incar("ADDGRID", ".TRUE."), incar("EDIFF", "1E-6")],
    )]


@rule("vasp")
def vasp_edddav(c: Context):
    ev = c.find(r"EDDDAV.*ZHEGV|Error EDDDAV|EDDDAV: Call to ZHEGV failed")
    if not ev:
        return []
    return [Finding(
        "vasp-edddav", "error", "EDDDAV: the Davidson diagonalisation failed (ZHEGV)",
        "The blocked-Davidson eigensolver could not diagonalise the subspace matrix. On the VASP forum the developers "
        "trace this to the diagonalisation itself, most often triggered by two atoms getting too close during a "
        "relaxation, and recommend switching the algorithm.",
        ["Switch the electronic algorithm (ALGO); the conjugate-gradient solver ALGO = All does not use the Davidson subspace step.",
         "Look at the last structures in XDATCAR: if two atoms are nearly on top of each other, restart from the second-to-last structure.",
         "Check INCAR, POSCAR and KPOINTS carefully; an oversized NBANDS has also been reported to trigger it."],
        ["vasp-edddav", "vasp-algo"], ev, [incar("ALGO", "All")],
    )]


@rule("vasp")
def vasp_subspace(c: Context):
    ev = c.find(r"Sub-Space-Matrix is not hermitian")
    if not ev or c.find(r"EDDDAV.*ZHEGV"):
        return []
    return [Finding(
        "vasp-subspace", "warning", "Sub-Space-Matrix is not hermitian",
        "The Davidson solver met a numerically bad subspace matrix. The VASP team names a bad geometry (atoms too close "
        "in the last ionic steps) as the usual cause, and a broken LAPACK build as the other.",
        ["Check the geometry of the last ionic steps; if it drifted badly, restart from an earlier structure.",
         "Try another relaxation algorithm (IBRION) or set POTIM explicitly to take smaller steps.",
         "If it appears on a simple, sane structure, the LAPACK library of your VASP build may be at fault."],
        ["vasp-subspace", "vasp-ibrion"], ev,
    )]


@rule("vasp")
def vasp_symmetry(c: Context):
    ev = c.find(r"internal error in subroutine (SGRCON|IBZKPT|PRICEL|RHOSYG|POSMAP)|inverse of rotation matrix was not found|"
                r"Found some non-integer element in rotation matrix")
    if not ev:
        return []
    ch = [Change("KPOINTS", "Gamma-centred k-point mesh", ed.kpoints_gamma), incar("SYMPREC", "1E-4")]
    return [Finding(
        "vasp-symmetry", "error", "VASP could not handle the symmetry of the cell or k-mesh",
        "VASP found symmetry operations that do not fit the k-point mesh or the positions in POSCAR. A VASP moderator "
        "solved the SGRCON case by using a Gamma-centred mesh, which is the recommended choice for hexagonal cells. "
        "When positions were written with few digits, a looser SYMPREC lets VASP recognise the symmetry consistently.",
        ["Use a Gamma-centred k-point mesh (KPOINTS line 3: Gamma).",
         "If POSCAR positions were written with few digits, loosen SYMPREC (default 1E-5) so the symmetry is found consistently.",
         "As a last resort switch symmetry off with ISYM = 0 (costs more k-points)."],
        ["vasp-sgrcon", "vasp-symprec"], ev, ch,
    )]


@rule("vasp")
def vasp_zpotrf(c: Context):
    ev = c.find(r"LAPACK: Routine ZPOTRF failed|ZPOTRF")
    if not ev:
        return []
    return [Finding(
        "vasp-zpotrf", "error", "ZPOTRF failed: the starting wavefunctions do not fit this run",
        "The Cholesky step on the wavefunction overlap failed. The VASP team explains that wavefunctions or charge "
        "read from an earlier run with a different k-mesh (for example collinear to non-collinear) are inconsistent "
        "with the new setup.",
        ["Start from scratch (ISTART = 0) or delete WAVECAR, so the old wavefunctions are not read.",
         "For spin-orbit runs, keep the same k-mesh in both steps (ISYM = 0 in both) or run the SOC step self-consistently."],
        ["vasp-zpotrf"], ev, [incar("ISTART", "0")],
    )]


@rule("vasp")
def vasp_bands(c: Context):
    ev = c.find(r"TOO FEW BANDS|Your highest band is occupied")
    if not ev:
        return []
    nb = re.search(r"NBANDS\s*=\s*(\d+)", c.text)
    cur = int(nb.group(1)) if nb else _num(ed.incar_get(c.inp("INCAR"), "NBANDS"))
    ch = [incar("NBANDS", str(int(cur * 1.3) + 1))] if cur else []
    return [Finding(
        "vasp-bands", "error", "Too few bands: the highest band is occupied",
        "VASP needs all occupied states plus at least one empty band. With an iterative solver the last bands are the "
        "least accurate, so when they are occupied the run is wrong or does not converge.",
        ["Raise NBANDS (about 30% more than now is a safe first step).",
         "Open f-shell systems may need up to NELECT/2 + 2*NIONS bands; RMM-DIIS (ALGO = Fast) needs more bands than Davidson."],
        ["vasp-nbands", "vasp-difficult"], ev, ch,
    )]


def _vasp_nelm(c: Context) -> tuple[int, list[tuple[int, str]]] | None:
    """Detect electronic steps that ran into NELM."""
    m = re.search(r"NELM\s*=\s*(\d+)", c.text)
    nelm = int(m.group(1)) if m else int(_num(ed.incar_get(c.inp("INCAR"), "NELM")) or 60)
    if c.find(r"electronic self-consistency was not achieved|EDIFF was not reached"):
        return nelm, c.find(r"electronic self-consistency was not achieved|EDIFF was not reached")
    # OUTCAR: "--- Iteration      1(  60)  ---"
    hits = [(i + 1, l.strip()) for i, l in enumerate(c.lines) if re.search(rf"Iteration\s+\d+\(\s*{nelm}\)", l)]
    if hits:
        return nelm, hits[-1:]
    # OSZICAR / stdout: count steps before each ionic summary "  1 F= ..."
    run, worst, where = 0, 0, None
    for i, l in enumerate(c.lines):
        s = re.match(r"^\s*(DAV|RMM|CG|SDA|DIS):\s+(\d+)", l)
        if s:
            run = int(s.group(2))
            continue
        if re.match(r"^\s*\d+\s+F=", l):
            if run >= nelm and run > worst:
                worst, where = run, (i, c.lines[i - 1].strip())
            run = 0
    if run >= nelm and run > worst:  # killed while still iterating
        worst, where = run, (len(c.lines), c.lines[-1].strip())
    if where:
        return nelm, [where]
    return None


@rule("vasp")
def vasp_scf(c: Context):
    hit = _vasp_nelm(c)
    if not hit:
        return []
    nelm, ev = hit
    ch = [incar("NELM", str(max(200, nelm * 2))), incar("ALGO", "All"), incar("AMIX", "0.1"), incar("BMIX", "0.0001")]
    if re.search(r"ISPIN\s*=\s*2", c.text) or (ed.incar_get(c.inp("INCAR"), "ISPIN") or "").startswith("2"):
        ch += [incar("AMIX_MAG", "0.4"), incar("BMIX_MAG", "0.0001")]
    return [Finding(
        "vasp-scf", "error", f"Electronic SCF did not converge within NELM = {nelm} steps",
        "At least one ionic step used all NELM electronic steps without reaching EDIFF, so its energy and forces "
        "are not converged. The VASP wiki's troubleshooting page lists, in order: switch ALGO, mix more slowly "
        "(smaller AMIX, linear mixing with tiny BMIX), make sure there are enough empty bands, and use smearing "
        "for partially occupied states.",
        ["Use the robust conjugate-gradient solver ALGO = All and allow more steps (NELM).",
         "Mix slowly: smaller AMIX and linear mixing with BMIX = 0.0001 (and AMIX_MAG / BMIX_MAG for spin-polarised runs).",
         "With partially occupied states use ISMEAR = -1 or 1 rather than the tetrahedron method.",
         "For DFT+U or meta-GGA, converge without them first and restart from that WAVECAR, as the wiki describes step by step."],
        ["vasp-difficult", "vasp-algo", "vasp-nelm"], ev, ch,
    )]


@rule("vasp")
def vasp_imag(c: Context):
    freqs = ex.vasp_imaginary(c.text)
    if not freqs:
        return []
    ev = c.find(r"f/i=", limit=4)
    ch = [incar("EDIFF", "1E-7")]
    pos = ex.vasp_displaced_poscar(c.text)
    if pos:
        ch.append(Change("POSCAR", "POSCAR displaced along the imaginary mode", new_file=("POSCAR", pos)))
    return [Finding(
        "vasp-imag", "warning", f"{len(freqs)} imaginary mode(s): largest {max(freqs):.1f}i cm-1",
        "The finite-difference Hessian has negative curvature, so this structure is a saddle point or was not fully "
        "relaxed. Small imaginary modes (below about 50 cm-1) are often numerical noise from loose EDIFF or EDIFFG.",
        ["Re-relax starting from the structure displaced along the imaginary mode (POSCAR below), with tighter EDIFFG.",
         "Tighten the electronic convergence of the phonon run; the VASP wiki notes that finite differences can need EDIFF = 1E-7.",
         "If the mode stays, the structure really is a saddle point: follow the mode to the lower-symmetry minimum."],
        ["vasp-ibrion", "vasp-ediff"], ev, ch,
    )]


# ================================================================= Quantum ESPRESSO
@rule("qe")
def qe_scf(c: Context):
    ev = c.find(r"convergence NOT achieved after\s+\d+\s+iterations")
    if not ev:
        return []
    beta = _num(ed.qe_get(c.inp(), "&ELECTRONS", "mixing_beta")) or 0.7
    steps = int(_num(ed.qe_get(c.inp(), "&ELECTRONS", "electron_maxstep")) or 100)
    ch = [Change("input", f"mixing_beta = {round(min(0.3, beta / 2), 3)}", lambda t, b=round(min(0.3, beta / 2), 3): ed.qe_set(t, "&ELECTRONS", "mixing_beta", b)),
          Change("input", f"electron_maxstep = {max(200, steps * 2)}", lambda t: ed.qe_set(t, "&ELECTRONS", "electron_maxstep", max(200, steps * 2)))]
    if re.search(r"slab|vacuum|surface", c.text[:5000], re.I) or "assume_isolated" in c.inp():
        ch.append(Change("input", "mixing_mode = 'local-TF'", lambda t: ed.qe_set(t, "&ELECTRONS", "mixing_mode", "local-TF")))
    return [Finding(
        "qe-scf", "error", "SCF convergence NOT achieved",
        "pw.x used all electron_maxstep iterations without reaching conv_thr. The usual fix on the QE users list is "
        "to mix more gently (smaller mixing_beta) and allow more iterations.",
        ["Lower mixing_beta (default 0.7) and raise electron_maxstep (default 100).",
         "For metals use occupations = 'smearing' with a small degauss.",
         "For slabs, surfaces and other inhomogeneous systems mixing_mode = 'local-TF' is designed for exactly this case.",
         "Check the cutoffs: too-low ecutwfc/ecutrho can make convergence erratic."],
        ["qe-input", "qe-mixing"], ev, ch,
    )]


@rule("qe")
def qe_cholesky(c: Context):
    ev = c.find(r"problems computing cholesky|S matrix not positive definite|cdiaghg|rdiaghg")
    if not ev:
        return []
    return [Finding(
        "qe-cholesky", "error", "Cholesky failure in the diagonalisation (cdiaghg / rdiaghg)",
        "The overlap matrix of the trial wavefunctions is not positive definite, so the Davidson solver stops. It "
        "usually points to overlapping atoms or a numerically delicate setup.",
        ["Use the slower but more stable conjugate-gradient diagonalisation (diagonalization = 'cg').",
         "Check the structure for atoms that are too close (units of the positions and cell!).",
         "Users on the QE list also report that fewer MPI processes or a different cutoff can avoid it."],
        ["qe-input", "qe-cholesky"], ev,
        [Change("input", "diagonalization = 'cg'", lambda t: ed.qe_set(t, "&ELECTRONS", "diagonalization", "cg"))],
    )]


@rule("qe")
def qe_bfgs(c: Context):
    ev = c.find(r"history already reset at previous step|bfgs failed after")
    if not ev:
        return []
    thr = _num(ed.qe_get(c.inp(), "&ELECTRONS", "conv_thr")) or 1e-6
    new = f"{thr / 100:.0e}".replace("e", "d")
    return [Finding(
        "qe-bfgs", "warning", "BFGS stopped: history already reset",
        "Paolo Giannozzi explains on the QE list that this typically happens very close to convergence, when the "
        "energy and forces are too noisy for BFGS because the SCF threshold is too loose.",
        ["Check the last forces: if they are already small, the structure is effectively relaxed.",
         "Otherwise tighten conv_thr so the forces are accurate enough for BFGS, then restart from the last positions."],
        ["qe-bfgs", "qe-input"], ev,
        [Change("input", f"conv_thr = {new}", lambda t: ed.qe_set(t, "&ELECTRONS", "conv_thr", new))] + _qe_positions(c),
    )]


def _qe_positions(c: Context) -> list[Change]:
    last = ex.qe_last_positions(c.text)
    if not last or "ATOMIC_POSITIONS" not in c.inp().upper():
        return []
    head, rows = last
    return [Change("input", "ATOMIC_POSITIONS from the last step", lambda t: ed.qe_replace_card(t, "ATOMIC_POSITIONS", head, rows))]


@rule("qe")
def qe_nstep(c: Context):
    ev = c.find(r"The maximum number of steps has been reached")
    if not ev:
        return []
    n = int(_num(ed.qe_get(c.inp(), "&CONTROL", "nstep")) or 50)
    return [Finding(
        "qe-nstep", "error", "Relaxation stopped at the maximum number of ionic steps",
        "The run used all nstep ionic steps (default 50 for relax) before the forces met forc_conv_thr.",
        ["Raise nstep and restart from the last ATOMIC_POSITIONS printed in the output."],
        ["qe-input"], ev,
        [Change("input", f"nstep = {max(200, n * 2)}", lambda t: ed.qe_set(t, "&CONTROL", "nstep", max(200, n * 2)))] + _qe_positions(c),
    )]


# ================================================================= CP2K
@rule("cp2k")
def cp2k_scf(c: Context):
    ev = c.find(r"SCF run NOT converged")
    if not ev:
        return []
    inp = c.inp()
    S = "FORCE_EVAL/DFT/SCF"
    if not inp or ed.cp2k_has(inp, S + "/OT"):
        ch = [Change("input", "SCF / MAX_SCF 30", lambda t: ed.cp2k_set(t, S, "MAX_SCF", "30")),
              Change("input", "SCF / OUTER_SCF / MAX_SCF 10", lambda t: ed.cp2k_set(t, S + "/OUTER_SCF", "MAX_SCF", "10")),
              Change("input", "SCF / OUTER_SCF / EPS_SCF (same as SCF)", lambda t: ed.cp2k_set(t, S + "/OUTER_SCF", "EPS_SCF", ed.cp2k_get(t, S, "EPS_SCF") or "1.0E-6"))]
        how = "With OT, the manual recommends a short inner loop (MAX_SCF about 16 to 32) inside an OUTER_SCF loop of 8 to 16."
    else:
        ch = [Change("input", "SCF / MAX_SCF 300", lambda t: ed.cp2k_set(t, S, "MAX_SCF", "300")),
              Change("input", "SCF / MIXING METHOD BROYDEN_MIXING", lambda t: ed.cp2k_set(t, S + "/MIXING", "METHOD", "BROYDEN_MIXING")),
              Change("input", "SCF / MIXING ALPHA 0.1", lambda t: ed.cp2k_set(t, S + "/MIXING", "ALPHA", "0.1")),
              Change("input", "SCF / SMEAR (Fermi-Dirac, 300 K)", lambda t: ed.cp2k_set(ed.cp2k_set(t, S + "/SMEAR", "METHOD", "FERMI_DIRAC"), S + "/SMEAR", "ELECTRONIC_TEMPERATURE", "[K] 300")),
              Change("input", "SCF / ADDED_MOS 100", lambda t: ed.cp2k_set(t, S, "ADDED_MOS", "100"))]
        how = "With diagonalisation, Broyden mixing with a small ALPHA plus smearing (and empty states for it) is the standard remedy."
    return [Finding(
        "cp2k-scf", "error", "SCF run NOT converged",
        "CP2K reached MAX_SCF without meeting EPS_SCF and aborted (unless IGNORE_CONVERGENCE_FAILURE is set). " + how,
        ["With OT: add an OUTER_SCF loop and keep the inner MAX_SCF short.",
         "OT converges poorly for metals: CP2K developers on the forum advise switching to DIAGONALIZATION with SMEAR and Broyden mixing.",
         "With Broyden mixing, lower ALPHA further if it still oscillates (a forum user needed 0.02).",
         "Make CUTOFF, REL_CUTOFF and EPS_DEFAULT accurate enough; a sloppy setup itself prevents convergence."],
        ["cp2k-conv", "cp2k-metal"], ev, ch,
    )]


@rule("cp2k")
def cp2k_cholesky(c: Context):
    ev = c.find(r"Cholesky decomposition failed|cholesky.*failed", re.I)
    if not ev:
        return []
    return [Finding(
        "cp2k-cholesky", "error", "Cholesky decomposition failed",
        "The overlap matrix is not numerically positive definite. On the CP2K forum this is most often traced to "
        "diffuse basis functions (near linear dependence) or atoms that are too close.",
        ["Check the geometry for overlapping atoms.",
         "Use a less diffuse basis (for example a MOLOPT-SR basis) or, with ADMM, a smaller AUX_FIT basis such as cFIT3.",
         "Most OT preconditioners use a Cholesky step; switching preconditioner or the OT CHOLESKY setting can avoid it."],
        ["cp2k-cholesky", "cp2k-conv"], ev,
    )]


@rule("cp2k")
def cp2k_geo(c: Context):
    ev = c.find(r"MAXIMUM NUMBER OF OPTIMIZATION STEPS REACHED", re.I)
    if not ev:
        return []
    n = int(_num(ed.cp2k_get(c.inp(), "MOTION/GEO_OPT", "MAX_ITER")) or 200)
    return [Finding(
        "cp2k-geo", "error", "Geometry optimisation hit MAX_ITER",
        "The optimiser used every step allowed by MOTION / GEO_OPT / MAX_ITER (default 200) before meeting the force criteria.",
        ["Raise MAX_ITER and restart from the last frame of the *-pos-1.xyz trajectory (or the .restart file)."],
        ["cp2k-geo"], ev,
        [Change("input", f"GEO_OPT / MAX_ITER {max(500, n * 2)}", lambda t: ed.cp2k_set(t, "MOTION/GEO_OPT", "MAX_ITER", str(max(500, n * 2))))],
    )]


# ================================================================= ORCA
@rule("orca")
def orca_scf(c: Context):
    ev = c.find(r"SCF NOT CONVERGED AFTER|This wavefunction IS NOT CONVERGED|SCF not fully converged", re.I)
    if not ev:
        return []
    mx = re.search(r"Maximum # iterations\s+MaxIter\s+\.+\s+(\d+)", c.text)
    cur = int(mx.group(1)) if mx else 125
    return [Finding(
        "orca-scf", "error", "SCF did not converge",
        "ORCA reached MaxIter SCF cycles without converging. Open-shell and transition-metal systems are the usual "
        "cases; the manual's first remedy is the SlowConv keyword, which picks damping and solver settings for "
        "difficult cases.",
        ["Add ! SlowConv (or ! VerySlowConv for very hard cases) and raise %scf MaxIter.",
         "Try ! KDIIS with SOSCF, or the trust-region solver ! TRAH, which ORCA can also switch on by itself (AutoTRAH).",
         "Keep 5 to 15 old Fock matrices in DIIS (%scf DIISMaxEq) and start SOSCF late (SOSCFStart 0.00033) for transition metals.",
         "Converge a smaller basis or a closed-shell cation first and read its orbitals with ! MORead."],
        ["orca-scf", "orca-scfconv"], ev,
        [Change("input", "! SlowConv", lambda t: ed.orca_add_keyword(t, "SlowConv")),
         Change("input", f"%scf MaxIter {max(500, cur * 2)}", lambda t: ed.orca_set_block(t, "scf", "MaxIter", str(max(500, cur * 2)))),
         Change("input", "%scf DIISMaxEq 15", lambda t: ed.orca_set_block(t, "scf", "DIISMaxEq", "15"))],
    )]


@rule("orca")
def orca_geom(c: Context):
    ev = c.find(r"optimization did not converge but reached the maximum number of", re.I)
    if not ev:
        return []
    ch = [Change("input", "%geom MaxIter 500", lambda t: ed.orca_set_block(t, "geom", "MaxIter", "500"))]
    atoms = ex.orca_last_geometry(c.text)
    if atoms:
        ch.append(Change("input", "coordinates from the last optimisation step", lambda t: ed.orca_set_geometry(t, atoms)))
    return [Finding(
        "orca-geom", "error", "Geometry optimisation reached the maximum number of cycles",
        "The optimiser stopped at %geom MaxIter without meeting the convergence criteria; ORCA warns to check the "
        "results carefully.",
        ["Restart from the last geometry with a larger %geom MaxIter.",
         "If the redundant-internal optimisation keeps failing, the manual suggests the Cartesian optimiser (! COPT): slower but stable.",
         "Computing an exact Hessian at the start (%geom Calc_Hess true end) helps floppy molecules and transition states."],
        ["orca-opt"], ev, ch,
    )]


@rule("orca")
def orca_imag(c: Context):
    imag, vec = ex.orca_imaginary(c.text)
    if not imag:
        return []
    ev = c.find(r"\*+\s*imaginary mode", limit=4)
    ch = [Change("input", "! TightOpt", lambda t: ed.orca_add_keyword(ed.orca_drop_keywords(t, ["LooseOpt", "NormalOpt"]), "TightOpt"))]
    atoms = ex.orca_last_geometry(c.text)
    if atoms and vec and len(vec) == len(atoms):
        moved = ex.displace(atoms, vec)
        ch.append(Change("input", f"coordinates displaced along mode {imag[0][0]} ({imag[0][1]:.1f} cm-1)", lambda t: ed.orca_set_geometry(t, moved)))
    return [Finding(
        "orca-imag", "warning", f"{len(imag)} imaginary frequency(ies): {', '.join(f'{f:.1f}' for _, f in imag[:4])} cm-1",
        "The Hessian has negative eigenvalues, so the structure is a saddle point, not a minimum (unless you wanted a "
        "transition state with exactly one). Small ones can also come from a loose optimisation or a coarse grid.",
        ["Displace the structure along the imaginary mode (done below, largest atom shift 0.1 Å) and re-optimise with ! TightOpt, then recompute frequencies.",
         "For small imaginary modes also use a finer integration grid (for example ! DefGrid3)."],
        ["orca-opt"], ev, ch,
    )]


@rule("orca")
def orca_mult(c: Context):
    ev = c.find(r"multiplicity \(\d+\) is (odd|even) and number of electrons \(\d+\) is (odd|even)", re.I)
    if not ev:
        return []
    m = re.search(r"number of electrons \((\d+)\)", ev[0][1])
    ne = int(m.group(1)) if m else 0
    mult = 2 if ne % 2 else 1
    return [Finding(
        "orca-mult", "error", "Charge and multiplicity do not fit the number of electrons",
        "An odd number of electrons needs an even multiplicity (doublet, quartet ...) and vice versa.",
        [f"With {ne} electrons the lowest possible multiplicity is {mult}. Check the charge on the * xyz line too."],
        ["orca-scf"], ev, [Change("input", f"multiplicity {mult}", lambda t: ed.orca_set_mult(t, mult))],
    )]


@rule("orca")
def orca_memory(c: Context):
    ev = c.find(r"not enough memory|Please increase MaxCore|insufficient memory", re.I)
    if not ev:
        return []
    cur = ed.orca_maxcore(c.inp()) or 1024
    return [Finding(
        "orca-memory", "error", "Not enough memory per core (%maxcore)",
        "%maxcore sets the memory, in MB, that each process may use; this step needed more.",
        ["Raise %maxcore, keeping %maxcore x number of processes below about 75% of the node's memory.",
         "Or run with fewer processes so each one can get more memory."],
        ["orca-scf"], ev, [Change("input", f"%maxcore {cur * 2}", lambda t: ed.orca_set_maxcore(t, cur * 2))],
    )]


@rule("orca")
def orca_keyword(c: Context):
    ev = c.find(r"UNRECOGNIZED OR DUPLICATED KEYWORD", re.I)
    if not ev:
        return []
    i = ev[0][0]
    bad = [l.strip() for l in c.lines[i:i + 6] if l.strip() and not l.strip().startswith("*")][:3]
    return [Finding(
        "orca-keyword", "error", "Unknown or duplicated keyword on the ! line",
        "ORCA did not recognise a keyword on the simple input line, or it appears twice.",
        ["Check the spelling of: " + "; ".join(bad) if bad else "Check the spelling of the keywords on the ! lines.",
         "Remove duplicates, and check that the method, basis and auxiliary basis names exist in your ORCA version."],
        ["orca-scf"], ev,
    )]


# ================================================================= Gaussian
@rule("gaussian")
def g_l502(c: Context):
    ev = c.find(r"Convergence failure -- run terminated|>>>>>>>>>> Convergence criterion not met")
    if not ev or not (c.find(r"l502\.exe|Lnk1e") or "Convergence failure" in ev[0][1]):
        return []
    return [Finding(
        "g-l502", "error", "l502: SCF convergence failure",
        "The SCF in link 502 ran out of cycles (64 by default) without converging. Gaussian's documentation calls "
        "the quadratically convergent SCF (SCF=QC, or XQC to fall back to it only when needed) the most reliable "
        "option for difficult cases.",
        ["Use SCF=XQC (adds QC steps only if the normal SCF fails) and allow more cycles with MaxCycle=512.",
         "Start from converged orbitals of a simpler calculation with Guess=Read.",
         "SCF=Fermi (temperature broadening with damping) or a level shift SCF=VShift help oscillating cases.",
         "For ROHF, where QC is not available, Gaussian suggests Use=L506."],
        ["g-scf"], ev,
        [Change("input", "SCF=(XQC,MaxCycle=512)", lambda t: ed.gaussian_option(ed.gaussian_option(t, "SCF", "XQC", drop=["QC", "YQC"]), "SCF", "MaxCycle", "512"))],
    )]


@rule("gaussian")
def g_steps(c: Context):
    ev = c.find(r"Number of steps exceeded|Optimization stopped\.")
    if not ev:
        return []
    ch = [Change("input", "Opt=(MaxCycles=200,CalcFC)", lambda t: ed.gaussian_option(ed.gaussian_option(t, "Opt", "MaxCycles", "200"), "Opt", "CalcFC", drop=["ReadFC", "CalcAll"]))]
    atoms = ex.gaussian_last_geometry(c.text)
    if atoms:
        ch.append(Change("input", "coordinates from the last optimisation step", lambda t: ed.gaussian_set_geometry(t, atoms)))
    return [Finding(
        "g-steps", "error", "Optimisation stopped: number of steps exceeded",
        "The Berny optimiser used all MaxCycles steps (by default the larger of 20 and twice the number of redundant "
        "internal coordinates) without converging.",
        ["Continue from the last geometry with more steps (Opt=MaxCycles=N); Opt=Restart from the checkpoint also works.",
         "Compute force constants at the first point (Opt=CalcFC), or read better ones from a frequency job (Opt=ReadFC).",
         "If it keeps oscillating, a smaller trust radius (Opt=MaxStep=10) can help."],
        ["g-opt"], ev, ch,
    )]


@rule("gaussian")
def g_l103(c: Context):
    ev = c.find(r"Linear angle in (Bend|Tors)|FormBX had a problem|Bend failed for angle|Tors failed for dihedral|New curvilinear step failed")
    if not ev:
        return []
    ch = [Change("input", "Opt=Cartesian", lambda t: ed.gaussian_option(t, "Opt", "Cartesian"))]
    atoms = ex.gaussian_last_geometry(c.text)
    if atoms:
        ch.append(Change("input", "coordinates from the last step", lambda t: ed.gaussian_set_geometry(t, atoms)))
    return [Finding(
        "g-l103", "error", "l103: internal coordinates broke (a bend became linear)",
        "During the optimisation an angle approached 180°, so the dihedrals defined through it are undefined and the "
        "redundant internal coordinates cannot be built (FormBX).",
        ["Restart from the last geometry so Gaussian builds a new set of internal coordinates (with a checkpoint: Geom=(Checkpoint,NewDefinition)).",
         "Optimising in Cartesian coordinates (Opt=Cartesian, used below) avoids internal coordinates altogether; it takes more steps but cannot break this way.",
         "Alternatively define the linear bends explicitly with the L(i,j,k,...) coordinates described under Opt."],
        ["g-l103", "g-geom", "g-opt"], ev, ch,
    )]


@rule("gaussian")
def g_mult(c: Context):
    ev = c.find(r"The combination of multiplicity\s+\d+\s+and\s+\d+\s+electrons is impossible")
    if not ev:
        return []
    m = re.search(r"and\s+(\d+)\s+electrons", ev[0][1])
    ne = int(m.group(1))
    mult = 2 if ne % 2 else 1
    return [Finding(
        "g-mult", "error", "l301: charge and multiplicity do not fit",
        "An odd number of electrons needs an even multiplicity and vice versa.",
        [f"With {ne} electrons the lowest possible multiplicity is {mult}; also check the charge."],
        ["g-molspec"], ev, [Change("input", f"multiplicity {mult}", lambda t: ed.gaussian_set_mult(t, mult))],
    )]


@rule("gaussian")
def g_memory(c: Context):
    ev = c.find(r"galloc:\s+could not allocate memory|Out-of-memory error|could not allocate memory", re.I)
    if not ev:
        return []
    return [Finding(
        "g-memory", "error", "Gaussian could not allocate the memory it was given",
        "%Mem asked for more memory than the job (or the queue) actually has available.",
        ["Set %Mem below the memory your job really gets (leave room for the operating system and for the processes of %NProcShared)."],
        ["g-link0"], ev,
    )]


@rule("gaussian")
def g_eof(c: Context):
    ev = c.find(r"End of file in ZSymb|End of file reading connectivity|End of file in GetChg")
    if not ev:
        return []
    return [Finding(
        "g-eof", "error", "Input ended too early (missing blank line)",
        "Gaussian reads sections separated by blank lines; the molecule section (or the connectivity) must be followed by a blank line.",
        ["End the file with a blank line after the coordinates (and after any extra sections)."],
        ["g-input"], ev, [Change("input", "blank line at the end", ed.gaussian_ensure_blank_end)],
    )]


@rule("gaussian")
def g_imag(c: Context):
    imag, vec = ex.gaussian_imaginary(c.text)
    if not imag:
        return []
    ev = c.find(r"imaginary frequencies \(negative Signs\)|Frequencies --\s+-", limit=2)
    ch = [Change("input", "Opt=(Tight,CalcFC)", lambda t: ed.gaussian_option(ed.gaussian_option(t, "Opt", "Tight"), "Opt", "CalcFC", drop=["ReadFC"])),
          Change("input", "Int=UltraFine", lambda t: ed.gaussian_option(t, "Int", "UltraFine"))]
    atoms = ex.gaussian_last_geometry(c.text)
    if atoms and vec and len(vec) == len(atoms):
        moved = ex.displace(atoms, vec)
        ch.append(Change("input", f"coordinates displaced along the {imag[0]:.1f} cm-1 mode", lambda t: ed.gaussian_set_geometry(t, moved)))
    return [Finding(
        "g-imag", "warning", f"{len(imag)} imaginary frequency(ies): {', '.join(f'{f:.1f}' for f in imag[:4])} cm-1",
        "The structure is a saddle point, not a minimum (unless this is a transition state with exactly one). "
        "Gaussian's FAQ adds that a flat surface or integration-grid noise can leave small spurious ones.",
        ["Displace along the imaginary mode (done below, largest atom shift 0.1 Å) and re-optimise with tight criteria.",
         "Use a fine grid consistently (Int=UltraFine, the default in Gaussian 16) for all jobs of a study."],
        ["g-freq-faq", "g-opt"], ev, ch,
    )]


@rule("gaussian")
def g_not_stationary(c: Context):
    if "Freq" not in c.text and "freq" not in c.text.lower()[:20000]:
        return []
    # the convergence table printed during the frequency job
    seg = c.text[c.text.rfind("Harmonic frequencies"):] if "Harmonic frequencies" in c.text else ""
    tables = list(re.finditer(r"Item\s+Value\s+Threshold\s+Converged\?\s*\n((?:.*\n){4})", seg))
    if not tables or "NO" not in tables[-1].group(1) or "Stationary point found" in seg:
        return []
    ev = c.last(r"Converged\?")
    return [Finding(
        "g-not-stationary", "warning", "The frequency job says the structure is not a stationary point",
        "After the optimisation, the frequency calculation's own convergence check failed. Gaussian's FAQ says such a "
        "structure is not reliable and can give wrong frequencies.",
        ["Re-optimise from the checkpoint with the exact force constants: Opt=ReadFC Freq Geom=AllCheck Guess=Read, "
         "until the frequency job also reports \"Stationary point found\".",
         "If it still fails, the surface may be very flat: use Int=UltraFine and Opt=Tight."],
        ["g-freq-faq"], ev,
        [Change("input", "Opt=ReadFC", lambda t: ed.gaussian_option(t, "Opt", "ReadFC", drop=["CalcFC"])),
         Change("input", "Geom=AllCheck Guess=Read", lambda t: ed.gaussian_option(ed.gaussian_option(t, "Geom", "AllCheck"), "Guess", "Read"))],
    )]


# ================================================================= GAMESS
@rule("gamess")
def gms_scf(c: Context):
    ev = c.find(r"SCF IS UNCONVERGED, TOO MANY ITERATIONS|SCF HAS NOT CONVERGED")
    if not ev:
        return []
    cur = int(_num(ed.gamess_get(c.inp(), "CONTRL", "MAXIT")) or 30)
    return [Finding(
        "gms-scf", "error", "SCF is unconverged: too many iterations",
        "The SCF used all MAXIT iterations ($CONTRL, default 30).",
        ["Allow more iterations ($CONTRL MAXIT, at most 200).",
         "Turn on the convergers of the $SCF group: Davidson damping (DAMP) and level shifting (SHIFT) with DIIS. Only one of DIIS or SOSCF may be on.",
         "For large or diffuse systems the docs suggest a tighter integral cutoff (raise ICUT by one)."],
        ["gms-contrl", "gms-scf", "gms-docs"], ev,
        [Change("input", "$CONTRL MAXIT=200", lambda t: ed.gamess_set(t, "CONTRL", "MAXIT", "200")),
         Change("input", "$SCF DIIS=.TRUE. SOSCF=.FALSE.", lambda t: ed.gamess_set(ed.gamess_set(t, "SCF", "DIIS", ".TRUE."), "SCF", "SOSCF", ".FALSE.")),
         Change("input", "$SCF DAMP=.TRUE. SHIFT=.TRUE.", lambda t: ed.gamess_set(ed.gamess_set(t, "SCF", "DAMP", ".TRUE."), "SCF", "SHIFT", ".TRUE."))],
    )]


@rule("gamess")
def gms_steps(c: Context):
    ev = c.find(r"FAILURE TO LOCATE STATIONARY POINT, TOO MANY STEPS TAKEN")
    if not ev:
        return []
    cur = int(_num(ed.gamess_get(c.inp(), "STATPT", "NSTEP")) or 50)
    return [Finding(
        "gms-steps", "error", "Failure to locate stationary point: too many steps",
        "The geometry search used all NSTEP steps ($STATPT, default 50 for minima and 20 for saddle points). GAMESS punches restart data to the .dat file when this happens.",
        ["Raise $STATPT NSTEP and restart from the last geometry (the $DATA in the .dat file)."],
        ["gms-statpt", "gms-docs"], ev,
        [Change("input", f"$STATPT NSTEP={max(200, cur * 2)}", lambda t: ed.gamess_set(t, "STATPT", "NSTEP", str(max(200, cur * 2))))],
    )]


@rule("gamess")
def gms_memory(c: Context):
    ev = c.find(r"MEMORY REQUEST EXCEEDS AVAILABLE MEMORY|INSUFFICIENT (DISTRIBUTED )?MEMORY|NOT ENOUGH MEMORY", re.I)
    if not ev:
        return []
    cur = int(_num(ed.gamess_get(c.inp(), "SYSTEM", "MWORDS")) or 50)
    return [Finding(
        "gms-memory", "error", "Not enough memory (MWORDS / MEMDDI)",
        "The job needs more replicated (MWORDS) or distributed (MEMDDI) memory than $SYSTEM gives it.",
        ["Raise $SYSTEM MWORDS (1 megaword = 8 MB); for MP2/CC gradients also MEMDDI. Run EXETYP=CHECK first to see what is required."],
        ["gms-docs"], ev, [Change("input", f"$SYSTEM MWORDS={cur * 2}", lambda t: ed.gamess_set(t, "SYSTEM", "MWORDS", str(cur * 2)))],
    )]


@rule("gamess")
def gms_imag(c: Context):
    ev = c.find(r"THIS IS NOT A STATIONARY POINT|\d+\.\d+ I\s*$", limit=3)
    if not ev:
        return []
    return [Finding(
        "gms-imag", "warning", "Imaginary frequencies (or not a stationary point)",
        "The Hessian shows imaginary modes (marked I), so the structure is a saddle point or not fully optimised.",
        ["Re-optimise with a tighter gradient criterion ($STATPT OPTTOL=1.0E-5), displaced along the imaginary mode.",
         "Ask for the Hessian at the end of the search ($STATPT HSSEND=.TRUE.) to confirm a minimum."],
        ["gms-statpt", "gms-docs"], ev, [Change("input", "$STATPT OPTTOL=1.0E-5", lambda t: ed.gamess_set(t, "STATPT", "OPTTOL", "1.0E-5"))],
    )]


# ================================================================= Siesta
@rule("siesta")
def siesta_scf(c: Context):
    ev = c.find(r"SCF did not converge|SCF_NOT_CONV", re.I)
    if not ev:
        return []
    cur = _num(ed.fdf_get(c.inp(), "SCF.Mixer.Weight") or ed.fdf_get(c.inp(), "DM.MixingWeight")) or 0.25
    new = round(min(0.1, cur / 2), 3)
    return [Finding(
        "siesta-scf", "error", "SCF did not converge in the maximum number of steps",
        "Siesta stopped because the SCF did not reach the DM / H tolerances within Max.SCF.Iterations.",
        ["Use Pulay or Broyden mixing with a longer history (SCF.Mixer.History) and a smaller SCF.Mixer.Weight.",
         "Allow more iterations (Max.SCF.Iterations).",
         "For metals, a higher ElectronicTemperature smooths the occupations."],
        ["siesta-scf"], ev,
        [Change("input", f"SCF.Mixer.Weight {new}", lambda t: ed.fdf_set(t, "SCF.Mixer.Weight", str(new), ("DM.MixingWeight",))),
         Change("input", "SCF.Mixer.History 8", lambda t: ed.fdf_set(t, "SCF.Mixer.History", "8", ("DM.NumberPulay",))),
         Change("input", "Max.SCF.Iterations 500", lambda t: ed.fdf_set(t, "Max.SCF.Iterations", "500", ("MaxSCFIterations",)))],
    )]


@rule("siesta")
def siesta_relax(c: Context):
    ev = c.find(r"outcoor: Final \(unrelaxed\) atomic coordinates")
    if not ev:
        return []
    mx = re.search(r"Maximum number of optimization moves\s*=\s*(\d+)", c.text)
    cur = int(mx.group(1)) if mx else 0
    ev = c.find(r"Maximum number of optimization moves") + ev
    new = max(200, cur * 4)
    ch = [Change("input", f"MD.NumCGsteps {new}", lambda t: ed.fdf_set(t, "MD.NumCGsteps", str(new), ("MD.Steps",)))]
    fin = ex.siesta_final_coords(c.text)
    inp = c.inp()
    if fin and re.search(r"%block\s+AtomicCoordinatesAndAtomicSpecies", inp, re.I):
        unit, rows = fin
        species = [l.split()[3] for l in re.search(r"%block\s+AtomicCoordinatesAndAtomicSpecies\s*\n(.*?)\n\s*%endblock", inp, re.I | re.S).group(1).splitlines() if len(l.split()) >= 4]
        if len(species) == len(rows):
            body = [f"{r.rsplit(None, 1)[0]}  {s}" for r, s in zip(rows, species)]
            ch.append(Change("input", f"coordinates from the last step ({unit})",
                             lambda t: ed.fdf_set(ed.fdf_replace_block(t, "AtomicCoordinatesAndAtomicSpecies", body), "AtomicCoordinatesFormat", unit)))
    else:
        ch.append(Change("input", "MD.UseSaveXV T (continue from the .XV file)", lambda t: ed.fdf_set(t, "MD.UseSaveXV", "T")))
    return [Finding(
        "siesta-relax", "error", f"Relaxation stopped after {cur or 'the maximum'} moves without converging",
        "Siesta prints \"Final (unrelaxed) atomic coordinates\" when the CG/FIRE/Broyden relaxation used every allowed "
        "move (MD.NumCGsteps, called MD.Steps in newer versions) before the forces fell below MD.MaxForceTol.",
        ["Allow more moves and continue from the last coordinates (or from the .XV file with MD.UseSaveXV)."],
        ["siesta-md"], ev, ch,
    )]


# ================================================================= Jaguar
@rule("jaguar")
def jaguar_scf(c: Context):
    ev = c.find(r"SCF.{0,40}(failed to converge|did not converge|not converged)|failed to converge.{0,20}SCF|ERROR.*convergence", re.I)
    if not ev:
        return []
    cur = int(_num(ed.jaguar_get(c.inp(), "maxit")) or 48)
    return [Finding(
        "jaguar-scf", "error", "SCF failed to converge",
        "Jaguar's SCF used maxit iterations (default 48) without converging.",
        ["Try iacscf=1 first (level shift that is lowered over 10 iterations, ultrafine accuracy); if that fails, iacscf=4.",
         "Raise maxit; a level shift vshift of 0.1 to 0.5 hartree or thermal smearing also help.",
         "Read orbitals of a related converged job in the &guess section (useful for radicals). Energies with iacscf=1 or 4 can only be compared with runs using the same value."],
        ["jaguar-scf"], ev,
        [Change("input", "iacscf=1", lambda t: ed.jaguar_set(t, "iacscf", "1")),
         Change("input", f"maxit={max(100, cur * 2)}", lambda t: ed.jaguar_set(t, "maxit", str(max(100, cur * 2))))],
    )]


@rule("jaguar")
def jaguar_geopt(c: Context):
    ev = c.find(r"(geometry optimization|geopt).{0,60}(not converge|maximum number|exceeded)", re.I)
    if not ev:
        return []
    cur = int(_num(ed.jaguar_get(c.inp(), "maxitg")) or 100)
    return [Finding(
        "jaguar-geopt", "error", "Geometry optimisation did not converge",
        "The optimiser used every allowed iteration (maxitg, default 100).",
        ["Raise maxitg and restart from the last geometry (the .01.in / restart file Jaguar writes)."],
        ["jaguar-geopt"], ev, [Change("input", f"maxitg={max(200, cur * 2)}", lambda t: ed.jaguar_set(t, "maxitg", str(max(200, cur * 2))))],
    )]


@rule("jaguar")
def jaguar_imag(c: Context):
    m = re.search(r"Number of imaginary frequencies:\s+(\d+)", c.text)
    if not m or int(m.group(1)) == 0:
        return []
    return [Finding(
        "jaguar-imag", "warning", f"{m.group(1)} imaginary frequency(ies)",
        "The structure is not a minimum.",
        ["Set check_min=1: Jaguar then perturbs the geometry along the negative Hessian eigenvalues and re-optimises automatically."],
        ["jaguar-geopt"], c.find(r"Number of imaginary frequencies"),
        [Change("input", "check_min=1", lambda t: ed.jaguar_set(t, "check_min", "1"))],
    )]


# ================================================================= QuantumATK
@rule("quantumatk")
def qatk_scf(c: Context):
    ev = c.find(r"Exceeded Maximum Number of Self-Consistent Iterations|did not converge", re.I)
    summ = ex.quantumatk_summary(c.text)
    if not ev and not (summ and summ.get("scf_converged") is False):
        return []
    if not ev:
        ev = c.find(r'"scf_converged"')
    ch = []
    for kw, val in (("max_steps", "200"), ("damping_factor", "0.05"), ("number_of_history_steps", "12")):
        ch.append(Change("input", f"IterationControlParameters({kw}={val})", lambda t, k=kw, v=val: ed.py_call_set(t, "IterationControlParameters", k, v)))
    return [Finding(
        "qatk-scf", "error", "Exceeded the maximum number of self-consistent iterations",
        "The SCF loop used all max_steps iterations (default 100). The QuantumATK manual's example for difficult "
        "convergence lowers the damping factor (default 0.1) and uses a shorter Pulay history.",
        ["Raise max_steps and restart from the saved state.",
         "Use IterationControlParameters(damping_factor=0.05, number_of_history_steps=12), the manual's setting for difficult cases."],
        ["qatk-iters", "qatk-icp"], ev, ch,
    )]


@rule("quantumatk")
def qatk_opt(c: Context):
    summ = ex.quantumatk_summary(c.text)
    if not (summ and summ.get("optimization_converged") is False):
        return []
    return [Finding(
        "qatk-opt", "warning", "Geometry optimisation did not reach max_forces",
        f"The largest remaining force is {summ.get('max_force_ev_ang', 0):.3f} eV/Å.",
        ["Allow more OptimizeGeometry steps and start from the last configuration saved in the .hdf5 trajectory."],
        ["qatk-opt"], c.find(r'"optimization_converged"'),
        [Change("input", "OptimizeGeometry(max_steps=500)", lambda t: ed.py_call_set(t, "OptimizeGeometry", "max_steps", "500"))],
    )]


# ---------------------------------------------------------------- normal end of run
NORMAL_END = {
    "vasp": r"General timing and accounting informations for this job|reached required accuracy",
    "qe": r"JOB DONE",
    "cp2k": r"PROGRAM ENDED AT",
    "orca": r"ORCA TERMINATED NORMALLY",
    "gaussian": r"Normal termination of Gaussian",
    "gamess": r"EXECUTION OF GAMESS TERMINATED NORMALLY",
    "siesta": r"Job completed|End of run",
    "jaguar": r"completed on|Job .* completed",
    "quantumatk": r'"scf_converged": true',
}


def all_rules() -> list[dict]:
    """Rule catalogue for the help panel: program, rule name and its sources."""
    out = []
    for prog, fns in RULES.items():
        for fn in fns:
            out.append({"program": ex.PROGRAMS[prog], "rule": fn.__name__})
    return out
