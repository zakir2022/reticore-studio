# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The Vibrations tab: normal modes, IR spectra and phonons.

Two halves:

* **Normal modes.** :func:`read_modes` reads the vibrational analysis from a
  Gaussian, ORCA, VASP (IBRION = 5-8), Quantum ESPRESSO (ph.x ``.dyn`` file)
  or Molden output and returns the equilibrium structure, one displacement
  vector per atom for each mode, the frequency in cm-1 (negative for an
  imaginary mode) and the IR intensity in km/mol when the output has it.
  For VASP and Quantum ESPRESSO the intensity is worked out from the Born
  effective charges when they were computed (``LEPSILON`` / ``epsil``).
  The window animates the mode and draws the spectrum from these numbers.

* **Phonons.** :func:`phonopy_setup` makes the displaced supercells for a
  finite-displacement phonopy run with VASP or Quantum ESPRESSO,
  :func:`phonopy_collect` turns the finished force calculations into force
  constants, a band structure along the standard path and a DOS, and
  :func:`read_band_yaml` plots a ``band.yaml`` that phonopy already wrote.
  Imaginary branches are flagged in all three.

Everything stays in eV, Angstrom and amu: the phonopy files this module
writes use those units, whatever the program that computes the forces.
"""

from __future__ import annotations

import base64
import io
import re
import tempfile
import zipfile
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.data import atomic_masses, atomic_numbers, chemical_symbols
from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from pydantic import BaseModel, Field

from .model import from_dict, to_dict, view_model

BOHR = 0.529177210903
THZ_TO_CM = 33.35640951981521
#: (e^2 / amu) -> km/mol for IR intensities from Born charges.
IR_KM_MOL = 42.2561
#: Below this (cm-1) a mode counts as imaginary rather than numerical noise.
IMAG_TOL_CM = 10.0

_FLOAT = r"[-+]?\d*\.\d+(?:[eEdD][-+]?\d+)?|[-+]?\d+(?:[eEdD][-+]?\d+)?"


def _floats(line: str) -> list[float]:
    return [float(x.replace("D", "E").replace("d", "e")) for x in re.findall(_FLOAT, line)]


# ---------------------------------------------------------------- results


def _mode_set(program, symbols, positions, freqs, vectors, intensities=None,
              cell=None, pbc=None, notes=None, labels=None) -> dict:
    """Normalise parsed modes into what the window draws.

    ``vectors`` are Cartesian displacements (any scale) with shape
    ``(nmodes, natoms, 3)``. Each is scaled so its largest atom moves by 1,
    which keeps the amplitude slider meaningful for every mode.
    """
    positions = np.asarray(positions, float).reshape(-1, 3)
    vectors = np.asarray(vectors, float).reshape(len(freqs), len(symbols), 3)
    atoms = Atoms(symbols=symbols, positions=positions,
                  cell=np.zeros((3, 3)) if cell is None else cell,
                  pbc=bool(pbc) if pbc is not None else cell is not None)
    modes = []
    for k, (f, v) in enumerate(zip(freqs, vectors)):
        big = float(np.linalg.norm(v, axis=1).max()) if len(v) else 0.0
        v = v / big if big > 0 else v
        inten = None
        if intensities is not None and intensities[k] is not None:
            inten = round(float(intensities[k]), 4)
        modes.append({
            "index": k + 1,
            "freq": round(float(f), 2),
            "imaginary": bool(f < 0),
            "ir": inten,
            "sym": (labels[k] if labels and k < len(labels) else None) or None,
            "vector": np.round(v, 5).tolist(),
        })
    n_imag = sum(1 for m in modes if m["freq"] < -IMAG_TOL_CM)
    messages = list(notes or [])
    if n_imag:
        messages.insert(0, (
            f"{n_imag} imaginary mode{'s' if n_imag > 1 else ''}: this is not a minimum. "
            "One is expected at a transition state; otherwise follow the mode (Push along mode) "
            "and optimise again."
        ))
    small = [m for m in modes if -IMAG_TOL_CM <= m["freq"] < 0]
    if small:
        messages.append(
            f"{len(small)} small imaginary value{'s' if len(small) > 1 else ''} above "
            f"-{IMAG_TOL_CM:.0f} cm-1, usually numerical noise from the grid or a loose optimisation."
        )
    return {
        "program": program,
        "structure": view_model(atoms, None),
        "modes": modes,
        "has_ir": any(m["ir"] is not None for m in modes),
        "n_imaginary": n_imag,
        "messages": messages,
    }


def _ir_from_born(born: np.ndarray, disp: np.ndarray) -> np.ndarray:
    """IR intensities (km/mol) from Born charges and per-unit-Q displacements.

    ``born[i]`` is the 3x3 tensor of atom i with Z[a, b] = dP_a / du_b, and
    ``disp`` has shape (nmodes, natoms, 3) in Angstrom per amu^(1/2)·Angstrom.
    """
    dpdq = np.einsum("iab,kib->ka", born, disp)
    return IR_KM_MOL * (dpdq**2).sum(axis=1)


def _per_unit_q(vectors: np.ndarray, masses: np.ndarray) -> np.ndarray:
    """Rescale displacement patterns so each is one unit of normal coordinate."""
    out = []
    sq = np.sqrt(masses)[:, None]
    for u in vectors:
        n = np.linalg.norm(u * sq)
        out.append(u / n if n > 0 else u)
    return np.asarray(out)


# ---------------------------------------------------------------- Gaussian


def read_gaussian(text: str) -> dict:
    start = text.rfind("Harmonic frequencies (cm**-1)")
    if start < 0:
        raise ValueError("No frequency analysis in this Gaussian output (run with Freq).")
    head, body = text[:start], text[start:]
    # geometry the modes refer to: the last standard orientation (input
    # orientation when NoSymm was used)
    block = None
    for key in ("Standard orientation:", "Input orientation:"):
        i = head.rfind(key)
        if i >= 0:
            block = head[i:]
            break
    if block is None:
        raise ValueError("No geometry before the frequencies in this Gaussian output.")
    lines = block.splitlines()
    numbers, positions = [], []
    for line in lines[5:]:
        if line.strip().startswith("---"):
            break
        p = line.split()
        numbers.append(int(p[1]))
        positions.append([float(x) for x in p[3:6]])
    nat = len(numbers)
    end = body.find("- Thermochemistry -")
    body = body[: end if end > 0 else None]
    freqs, ir, vecs, syms = [], [], [], []
    blines = body.splitlines()
    i = 0
    while i < len(blines):
        line = blines[i]
        if "Frequencies --" in line:
            f = _floats(line.split("--", 1)[1])
            freqs.extend(f)
            lab = blines[i - 1].split() if i else []
            ok = len(lab) == len(f) and not all(re.fullmatch(_FLOAT, x) for x in lab)
            syms.extend([(x[0] + x[1:].lower()) if ok and not x.startswith("?") else None for x in (lab if ok else f)])
            block_ir = [None] * len(f)
            j = i + 1
            while j < len(blines) and "Atom" not in blines[j]:
                if "IR Inten" in blines[j]:
                    block_ir = _floats(blines[j].split("--", 1)[1])
                j += 1
            ir.extend(block_ir)
            rows = [_floats(blines[j + 1 + a]) for a in range(nat)]
            for m in range(len(f)):
                vecs.append([r[2 + 3 * m: 5 + 3 * m] for r in rows])
            i = j + nat
        i += 1
    if not freqs:
        raise ValueError("Could not read the normal modes from this Gaussian output.")
    symbols = [chemical_symbols[z] for z in numbers]
    return _mode_set("Gaussian", symbols, positions, freqs, vecs,
                     ir if any(x is not None for x in ir) else None, labels=syms)


# ---------------------------------------------------------------- ORCA


def _orca_matrix(lines: list[str], n: int) -> np.ndarray:
    """Read ORCA's column-blocked n x n matrix (NORMAL MODES)."""
    mat = np.zeros((n, n))
    i = 0
    while i < len(lines):
        cols = lines[i].split()
        if cols and all(c.isdigit() for c in cols):
            idx = [int(c) for c in cols]
            off = 1
            if i + 1 < len(lines) and not re.match(r"^\s*\d+\s+[-\d.]", lines[i + 1]):
                off = 2  # ORCA 6 prints the irreps under the mode numbers
            for r in range(n):
                vals = lines[i + off + r].split()
                row = int(vals[0])
                mat[row, idx] = [float(v) for v in vals[1:1 + len(idx)]]
            if idx[-1] >= n - 1:
                break
            i += n + off
        else:
            i += 1
    return mat


def read_orca(text: str) -> dict:
    i = text.rfind("VIBRATIONAL FREQUENCIES")
    if i < 0:
        raise ValueError("No frequency analysis in this ORCA output (add Freq to the ! line).")
    head = text[:i]
    g = head.rfind("CARTESIAN COORDINATES (ANGSTROEM)")
    if g < 0:
        raise ValueError("No geometry before the frequencies in this ORCA output.")
    symbols, positions = [], []
    for line in head[g:].splitlines()[2:]:
        p = line.split()
        if len(p) != 4:
            break
        symbols.append(p[0].capitalize())
        positions.append([float(x) for x in p[1:]])
    n = 3 * len(symbols)
    tail = text[i:]
    freqs = np.zeros(n)
    irreps = [None] * n
    for m in re.finditer(r"^\s*(\d+):\s+(" + _FLOAT + r")\s+cm\*\*-1[ \t]*(\S*)", tail, re.M):
        k = int(m.group(1))
        if k < n:
            freqs[k] = float(m.group(2))
            if m.group(3) and m.group(3)[0].isdigit() and "-" in m.group(3):
                irreps[k] = m.group(3).split("-", 1)[1]
    nm = tail.find("NORMAL MODES")
    if nm < 0:
        raise ValueError("This ORCA output has frequencies but no NORMAL MODES block.")
    mat = _orca_matrix(tail[nm:].splitlines()[1:], n)
    ir = [None] * n
    s = tail.find("IR SPECTRUM")
    if s >= 0:
        for line in tail[s:].splitlines()[1:]:
            m = re.match(r"^\s*(\d+):\s+(" + _FLOAT + r")\s+(" + _FLOAT + r")\s+(" + _FLOAT + ")", line)
            if m and int(m.group(1)) < n:
                ir[int(m.group(1))] = float(m.group(4))
            elif ir.count(None) < n and not line.strip():
                break
    keep = [k for k in range(n) if abs(freqs[k]) > 1e-3]  # drop translations/rotations
    vecs = [mat[:, k].reshape(-1, 3) for k in keep]
    irk = [ir[k] for k in keep]
    return _mode_set("ORCA", symbols, positions, [freqs[k] for k in keep], vecs,
                     irk if any(x is not None for x in irk) else None,
                     labels=[irreps[k] for k in keep])


# ---------------------------------------------------------------- VASP


def _vasp_mode_blocks(lines: list[str], start: int, nat: int):
    freqs, pos, vecs = [], None, []
    i = start
    head = re.compile(r"^\s*\d+\s+f(/i)?\s*=.*?(" + _FLOAT + r")\s+cm-1")
    while i < len(lines):
        m = head.match(lines[i])
        if m:
            f = float(m.group(2))
            freqs.append(-f if m.group(1) else f)
            rows = [_floats(lines[i + 2 + a]) for a in range(nat)]
            if pos is None:
                pos = [r[:3] for r in rows]
            vecs.append([r[3:6] for r in rows])
            i += 2 + nat
            continue
        if freqs and lines[i].strip() and not lines[i].strip().startswith(("X", "-")):
            break
        i += 1
    return freqs, pos, vecs


def _vasp_header(text: str) -> tuple[list[str], np.ndarray]:
    """Species order and counts, and the cell, from an OUTCAR."""
    species = []
    for m in re.finditer(r"TITEL\s*=\s*\S+\s+([A-Z][a-z]?)", text):
        species.append(m.group(1))
    if not species:  # older or trimmed files: the POTCAR: lines (printed twice)
        found = [m.group(1) for m in re.finditer(r"POTCAR:\s*\S+\s+([A-Z][a-z]?)", text)]
        species = found[: len(found) // 2] if len(found) % 2 == 0 and found else found
    m = re.search(r"ions per type\s*=\s*([\d\s]+)\n", text)
    if not species or not m:
        raise ValueError("Could not read the atom types from this OUTCAR.")
    counts = [int(x) for x in m.group(1).split()]
    if len(counts) != len(species):
        raise ValueError("The POTCAR list and 'ions per type' in this OUTCAR do not agree.")
    symbols = [el for el, n in zip(species, counts) for _ in range(n)]
    i = text.find("direct lattice vectors")
    if i < 0:
        raise ValueError("No lattice vectors in this OUTCAR.")
    rows = text[i:].splitlines()[1:4]
    cell = np.array([_floats(r)[:3] for r in rows])
    return symbols, cell


def read_vasp_outcar(path: Path) -> dict:
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    starts = [k for k, l in enumerate(lines) if "Eigenvectors and eigenvalues of the dynamical matrix" in l]
    if not starts:
        raise ValueError(
            "No vibrational analysis in this OUTCAR. Run with IBRION = 5, 6, 7 or 8."
        )
    symbols, cell = _vasp_header(text)
    nat = len(symbols)
    freqs, pos, eig = _vasp_mode_blocks(lines, starts[-1] + 1, nat)
    if not freqs:
        raise ValueError("Could not read the modes from this OUTCAR.")
    masses = _vasp_masses(text, symbols)
    eig = np.asarray(eig)  # normalised eigenvectors of the mass-weighted matrix
    disp = eig / np.sqrt(masses)[None, :, None]
    notes = []
    born = _vasp_born(lines, nat)
    if born is not None:
        ir = _ir_from_born(born, disp)
    else:
        ir = None
        notes.append("No Born effective charges in this OUTCAR, so no IR intensities. "
                     "Run with LEPSILON = .TRUE. (IBRION = 7 or 8) to get them.")
    # VASP lists the modes from high to low frequency; show them low to high
    order = np.argsort(freqs)
    return _mode_set("VASP", symbols, pos, [freqs[k] for k in order], disp[order],
                     None if ir is None else ir[order], cell=cell, pbc=True, notes=notes)


def _vasp_masses(text: str, symbols: list[str]) -> np.ndarray:
    """Masses VASP used (POMASS, possibly changed in the INCAR), per atom."""
    species = list(dict.fromkeys(symbols))
    for m in re.finditer(r"POMASS\s*=\s*([\d.\s]+?)\n", text):
        vals = _floats(m.group(1))
        if len(vals) == len(species):
            table = dict(zip(species, vals))
            return np.array([table[s] for s in symbols])
    return np.array([atomic_masses[atomic_numbers[s]] for s in symbols])


def _vasp_born(lines: list[str], nat: int) -> np.ndarray | None:
    k = None
    for i, l in enumerate(lines):
        if l.strip().startswith("BORN EFFECTIVE CHARGES"):
            k = i
    if k is None:
        return None
    born = np.zeros((nat, 3, 3))
    i, a = k + 1, -1
    while i < len(lines) and a < nat:
        s = lines[i].split()
        if s and s[0] == "ion":
            a = int(s[1]) - 1
            if a >= nat:
                break
            for r in range(3):
                born[a, r] = _floats(lines[i + 1 + r])[1:4]
            if a == nat - 1:
                return born
            i += 4
            continue
        i += 1
    return None


# ---------------------------------------------------------------- Quantum ESPRESSO


def _qe_cell(ibrav: int, celldm: list[float], basis: list[list[float]] | None) -> np.ndarray:
    a = celldm[0] * BOHR
    if ibrav == 0:
        if basis is None:
            raise ValueError("ibrav = 0 but no basis vectors in the dynamical matrix file.")
        return np.asarray(basis) * a
    if ibrav == 1:
        return a * np.eye(3)
    if ibrav == 2:
        return a / 2 * np.array([[-1, 0, 1], [0, 1, 1], [-1, 1, 0]])
    if ibrav == 3:
        return a / 2 * np.array([[1, 1, 1], [-1, 1, 1], [-1, -1, 1]])
    if ibrav == 4:
        return a * np.array([[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [0, 0, celldm[2]]])
    if ibrav == 6:
        return a * np.diag([1, 1, celldm[2]])
    if ibrav == 8:
        return a * np.diag([1, celldm[1], celldm[2]])
    raise ValueError(f"ibrav = {ibrav} is not supported here; rerun pw.x with ibrav = 0.")


def read_qe_dyn(text: str) -> dict:
    lines = text.splitlines()
    head = lines[2].split()
    ntyp, nat, ibrav = int(head[0]), int(head[1]), int(head[2])
    celldm = [float(x) for x in head[3:9]]
    i = 3
    basis = None
    if lines[i].strip().startswith("Basis vectors"):
        basis = [_floats(lines[i + 1 + r]) for r in range(3)]
        i += 4
    names, masses = {}, {}
    for _ in range(ntyp):
        m = re.match(r"\s*(\d+)\s+'\s*([A-Za-z]+)\S*\s*'\s+(" + _FLOAT + ")", lines[i])
        names[int(m.group(1))] = m.group(2).capitalize()
        masses[int(m.group(1))] = float(m.group(3)) / 911.444243
        i += 1
    symbols, positions, mass = [], [], []
    alat = celldm[0] * BOHR
    for _ in range(nat):
        p = lines[i].split()
        t = int(p[1])
        el = names[t]
        el = el if el in atomic_numbers else re.sub(r"\d.*$", "", el)[:2].capitalize()
        symbols.append(el)
        mass.append(masses[t])
        positions.append([float(x) * alat for x in p[2:5]])
        i += 1
    cell = _qe_cell(ibrav, celldm, basis)
    d = text.rfind("Diagonalizing the dynamical matrix")
    if d < 0:
        raise ValueError("No 'Diagonalizing the dynamical matrix' block in this file.")
    q = re.search(r"q = \(\s*(" + _FLOAT + r")\s+(" + _FLOAT + r")\s+(" + _FLOAT + r")", text[d:])
    notes = []
    if q and any(abs(float(x)) > 1e-6 for x in q.groups()):
        notes.append("These modes are at q = ({}, {}, {}), not Gamma; only Gamma modes are IR active."
                     .format(*q.groups()))
    freqs, vecs = [], []
    dl = text[d:].splitlines()
    k = 0
    while k < len(dl):
        m = re.search(r"freq \(\s*\d+\) =\s*(" + _FLOAT + r") \[THz\] =\s*(" + _FLOAT + r") \[cm-1\]", dl[k])
        if m:
            freqs.append(float(m.group(2)))
            vecs.append([_floats(dl[k + 1 + a])[0::2][:3] for a in range(nat)])
            k += nat
        k += 1
    mass = np.asarray(mass)
    ir = None
    born = _qe_born(text, nat)
    vecs = np.asarray(vecs)
    if born is not None:
        ir = _ir_from_born(born, _per_unit_q(vecs, mass))
    else:
        notes.append("No effective charges in this file, so no IR intensities. "
                     "Set epsil = .true. in the ph.x input to get them.")
    return _mode_set("Quantum ESPRESSO", symbols, positions, freqs, vecs, ir,
                     cell=cell, pbc=True, notes=notes)


def _qe_born(text: str, nat: int) -> np.ndarray | None:
    i = text.find("Effective Charges E-U")
    if i < 0:
        return None
    born = np.zeros((nat, 3, 3))
    lines = text[i:].splitlines()
    a = -1
    for k, line in enumerate(lines):
        m = re.match(r"\s*atom #\s*(\d+)", line)
        if m:
            a = int(m.group(1)) - 1
            for r in range(3):
                born[a, r] = _floats(lines[k + 1 + r])[:3]
            if a == nat - 1:
                return born
    return None


# ---------------------------------------------------------------- Molden


def read_molden(text: str) -> dict:
    sec = {}
    cur = None
    for line in text.splitlines():
        m = re.match(r"\s*\[([^\]]+)\]", line)
        if m:
            cur = m.group(1).strip().upper()
            sec[cur] = []
        elif cur:
            sec[cur].append(line)
    if "FREQ" not in sec or "FR-NORM-COORD" not in sec:
        raise ValueError("This Molden file has no [FREQ] / [FR-NORM-COORD] sections.")
    freqs = [float(l.split()[0]) for l in sec["FREQ"] if l.strip()]
    symbols, positions = [], []
    for l in sec.get("FR-COORD", []):
        p = l.split()
        if len(p) >= 4:
            symbols.append(p[0].capitalize())
            positions.append([float(x) * BOHR for x in p[1:4]])
    vecs, cur = [], None
    for l in sec["FR-NORM-COORD"]:
        if l.strip().lower().startswith("vibration"):
            cur = []
            vecs.append(cur)
        elif l.strip() and cur is not None:
            cur.append(_floats(l)[:3])
    ir = [float(l.split()[0]) for l in sec.get("INT", []) if l.strip()] or None
    if ir is not None and len(ir) != len(freqs):
        ir = None
    return _mode_set("Molden", symbols, positions, freqs, vecs, ir)


# ---------------------------------------------------------------- dispatch


def read_modes(path: Path, text: str | None = None) -> dict:
    """Read normal modes from any supported output file."""
    if text is None:
        text = path.read_text(encoding="utf-8", errors="replace")
    name = path.name.lower()
    if "[Molden Format]" in text[:2000] or "[FR-NORM-COORD]" in text:
        return read_molden(text)
    if "O   R   C   A" in text or "* O R C A *" in text:
        return read_orca(text)
    if "Gaussian, Inc." in text or "Entering Gaussian System" in text:
        return read_gaussian(text)
    if "Dynamical matrix file" in text[:200] or "Diagonalizing the dynamical matrix" in text:
        return read_qe_dyn(text)
    if name.startswith("outcar") or "vasp." in text[:400] or "POTCAR:" in text[:20000]:
        return read_vasp_outcar(path)
    raise ValueError(
        "Not a frequency output I recognise. Open a Gaussian or ORCA frequency job, a VASP "
        "OUTCAR (IBRION 5-8), a ph.x .dyn file or a Molden file with [FR-NORM-COORD]."
    )


# ---------------------------------------------------------------- phonopy


def _phonopy():
    try:
        import phonopy  # noqa: F401
    except ImportError as exc:  # pragma: no cover - phonopy is a dependency
        raise HTTPException(400, "phonopy is not installed: pip install phonopy") from exc
    return phonopy


def _to_phonopy_atoms(atoms: Atoms):
    from phonopy.structure.atoms import PhonopyAtoms

    return PhonopyAtoms(symbols=atoms.get_chemical_symbols(), cell=np.asarray(atoms.cell),
                        scaled_positions=atoms.get_scaled_positions(), masses=atoms.get_masses())


def _to_ase(pa) -> Atoms:
    return Atoms(symbols=pa.symbols, cell=pa.cell, scaled_positions=pa.scaled_positions, pbc=True)


VASP_INCAR = {
    "PREC": "Accurate", "ENCUT": 520, "EDIFF": 1e-8, "IBRION": -1, "NSW": 0,
    "ISMEAR": 0, "SIGMA": 0.05, "LREAL": ".FALSE.", "ADDGRID": ".TRUE.",
    "LWAVE": ".FALSE.", "LCHARG": ".FALSE.", "ISYM": 0,
}


def _incar(extra: dict) -> str:
    d = {**VASP_INCAR, **{k.upper(): v for k, v in (extra or {}).items()}}
    return "".join(f"{k} = {v}\n" for k, v in d.items())


def _kpts_for(atoms: Atoms, density: float = 30.0) -> list[int]:
    """Gamma-centred mesh with about ``density`` k-points per reciprocal Angstrom."""
    rec = np.linalg.norm(atoms.cell.reciprocal(), axis=1)
    return [max(1, int(np.ceil(density * r))) for r in rec]


def phonopy_setup(atoms: Atoms, program: str, supercell: list[int], distance: float = 0.01,
                  options: dict | None = None) -> tuple[dict[str, bytes], dict]:
    """Displaced supercells for a finite-displacement phonon run."""
    from ase.io import write
    from phonopy import Phonopy

    _phonopy()
    opt = dict(options or {})
    if not atoms.pbc.any() or atoms.cell.rank < 3:
        raise ValueError("Phonons need a periodic crystal. Load a crystal or a slab with a full cell first.")
    program = program.lower()
    if program not in ("vasp", "qe"):
        raise ValueError("Phonon set-up is available for VASP and Quantum ESPRESSO.")
    sc = np.diag([int(x) for x in supercell])
    ph = Phonopy(_to_phonopy_atoms(atoms), supercell_matrix=sc)
    ph.generate_displacements(distance=float(distance), is_plusminus="auto")
    scells = ph.supercells_with_displacements
    files: dict[str, bytes] = {}
    buf = io.StringIO()
    with tempfile.TemporaryDirectory() as tmp:
        y = Path(tmp) / "phonopy_disp.yaml"
        ph.save(y)
        files["phonopy_disp.yaml"] = y.read_bytes().replace(b"\r\n", b"\n")
        spc = _to_ase(ph.supercell)
        kpts = opt.get("kpts") or _kpts_for(spc)
        width = max(3, len(str(len(scells))))
        for n, s in enumerate(scells, 1):
            a = _to_ase(s)
            tag = f"disp-{n:0{width}d}"
            if program == "vasp":
                write(buf := io.StringIO(), a, format="vasp", direct=True, sort=False)
                files[f"{tag}/POSCAR"] = buf.getvalue().encode()
                files[f"{tag}/INCAR"] = _incar(opt.get("incar")).encode()
                files[f"{tag}/KPOINTS"] = (
                    f"Gamma mesh\n0\nGamma\n{kpts[0]} {kpts[1]} {kpts[2]}\n0 0 0\n").encode()
            else:
                pseudo = {el: f"{el}.UPF" for el in sorted(set(a.get_chemical_symbols()))}
                p = Path(tmp) / f"{tag}.in"
                write(p, a, format="espresso-in", pseudopotentials=pseudo, kpts=tuple(kpts),
                      input_data={
                          "control": {"calculation": "scf", "tprnfor": True, "prefix": tag,
                                      "pseudo_dir": "./pseudo", "outdir": "./tmp"},
                          "system": {"ecutwfc": float(opt.get("ecutwfc", 60)),
                                     "ecutrho": float(opt.get("ecutrho", 480)),
                                     "occupations": "smearing", "smearing": "gaussian",
                                     "degauss": 0.005},
                          "electrons": {"conv_thr": 1e-10},
                      })
                files[f"{tag}.in"] = p.read_bytes().replace(b"\r\n", b"\n")
        files["README.txt"] = _readme(program, len(scells), sc.diagonal().tolist(), distance).encode()
        files["run_all.sh"] = _run_script(program, len(scells), width).encode()
    info = {
        "n_displacements": len(scells),
        "supercell_atoms": len(ph.supercell),
        "supercell": sc.diagonal().tolist(),
        "kpts": list(kpts),
    }
    return files, info


def _readme(program: str, n: int, sc: list[int], dist: float) -> str:
    out = "vasprun.xml in each disp-NNN folder" if program == "vasp" else "disp-NNN.out"
    return f"""Finite-displacement phonons with phonopy
=========================================

Supercell {sc[0]}x{sc[1]}x{sc[2]}, {n} displaced structure{'s' if n > 1 else ''}, displacement {dist} Angstrom.
phonopy_disp.yaml keeps the supercell and the displacements (in Angstrom).

1. {"Add POTCAR files from your VASP licence to every disp folder." if program == "vasp" else "Put the pseudopotentials named in each .in file in ./pseudo (or edit pseudo_dir)."}
   Check ENCUT / ecutwfc and the k-point mesh: the same settings as your relaxation,
   tight SCF convergence, and no symmetry changes between runs.
2. Run every displaced structure (run_all.sh does it one after another;
   on a cluster, submit them as separate jobs).
3. In Reticore Studio open Vibrations > Phonons > Read finished runs, pick
   phonopy_disp.yaml and all the {out} files together. The Studio matches each
   output to its displacement by its positions, so the file names do not matter.
   It draws the band structure and DOS, flags imaginary branches and writes
   FORCE_SETS and phonopy_params.yaml for further work with phonopy.
""" + ("""
   From the command line instead:
     phonopy -f disp-*/vasprun.xml
     phonopy -p --band auto
""" if program == "vasp" else "")


def _run_script(program: str, n: int, width: int) -> str:
    if program == "vasp":
        cmd = 'for d in disp-*/; do (cd "$d" && ${VASP:-mpirun vasp_std} > vasp.log); done'
    else:
        cmd = 'for f in disp-*.in; do ${PW:-mpirun pw.x} -in "$f" > "${f%.in}.out"; done'
    return f"#!/bin/sh\n# {n} single-point force calculations\nset -e\n{cmd}\n"


def _read_forces(path: Path):
    from ase.io import read

    name = path.name.lower()
    fmt = None
    if name.endswith(".xml"):
        fmt = "vasp-xml"
    elif name.startswith("outcar"):
        fmt = "vasp-out"
    elif name.endswith((".out", ".pwo", ".log")):
        fmt = "espresso-out"
    elif name.endswith((".xyz", ".extxyz")):
        fmt = "extxyz"
    atoms = read(path, index=-1, format=fmt)
    return atoms, atoms.get_forces()


def _match(ph, outputs: list[tuple[str, Atoms, np.ndarray]]) -> list[np.ndarray]:
    """Order force sets to follow phonopy's displacements, by atom positions."""
    cells = ph.supercells_with_displacements
    forces = [None] * len(cells)
    used: dict[int, str] = {}
    for name, atoms, f in outputs:
        best, err = None, np.inf
        for k, s in enumerate(cells):
            if len(s) != len(atoms):
                continue
            d = atoms.get_scaled_positions(wrap=False) - s.scaled_positions
            d -= np.round(d)
            e = float(np.abs(d @ s.cell).max())
            if e < err:
                best, err = k, e
        if best is None or err > 1e-3:
            raise ValueError(f"{name} does not match any displaced structure in phonopy_disp.yaml.")
        if best in used:
            raise ValueError(f"{name} and {used[best]} are the same displacement.")
        used[best] = name
        forces[best] = f
    missing = [k + 1 for k, f in enumerate(forces) if f is None]
    if missing:
        raise ValueError(
            f"Missing forces for displacement{'s' if len(missing) > 1 else ''} "
            f"{', '.join(map(str, missing[:12]))}{'…' if len(missing) > 12 else ''} "
            f"({len(outputs)} of {len(cells)} outputs given)."
        )
    return forces


def _band_path(atoms: Atoms, npoints: int = 51):
    """Standard path (ASE / Setyawan-Curtarolo) in phonopy's q-point lists."""
    bp = atoms.cell.bandpath(npoints=0)
    special = bp.special_points
    paths, labels, connections = [], [], []
    for seg in bp.path.split(","):
        names = re.findall(r"[A-Z][a-z0-9]*", seg)
        for a, b in zip(names[:-1], names[1:]):
            paths.append(np.linspace(special[a], special[b], npoints))
            labels.append((a, b))
            connections.append(True)
        if connections:
            connections[-1] = False
    return paths, labels, connections


def _pretty(label: str) -> str:
    return "Γ" if label == "G" else label


def phonon_plot(ph, structure: Atoms | None = None, mesh: int = 20) -> dict:
    """Band structure, DOS and Gamma modes from a phonopy object with force constants."""
    # q-points are in the reciprocal basis of phonopy's primitive cell
    unit = _to_ase(ph.primitive)
    paths, labels, conns = _band_path(unit)
    ph.run_band_structure(paths, path_connections=conns, labels=None)
    band = ph.band_structure
    bs = {"distances": band.distances, "frequencies": band.frequencies}
    segments, ticks = [], []
    for k, (d, f) in enumerate(zip(bs["distances"], bs["frequencies"])):
        segments.append({"x": np.round(d, 5).tolist(), "bands": np.round(f.T * THZ_TO_CM, 3).tolist()})
        a, b = labels[k]
        if not ticks or abs(ticks[-1]["x"] - round(float(d[0]), 5)) > 1e-6:
            ticks.append({"x": round(float(d[0]), 5), "label": _pretty(a)})
        elif ticks[-1]["label"] != _pretty(a):
            ticks[-1]["label"] = f"{ticks[-1]['label']}|{_pretty(a)}"
        ticks.append({"x": round(float(d[-1]), 5), "label": _pretty(b)})
    ph.run_mesh([mesh] * 3, is_gamma_center=True)
    ph.run_total_dos()
    td = ph.total_dos
    dos = {"frequency_points": np.asarray(td.frequency_points), "total_dos": np.asarray(td.dos)}
    fall = np.concatenate([np.asarray(f).ravel() for f in bs["frequencies"]]) * THZ_TO_CM
    fmin = float(fall.min())
    # Gamma modes for the animation
    ph.run_qpoints([[0, 0, 0]], with_eigenvectors=True)
    freqs, eig = ph.qpoints.frequencies[0], ph.qpoints.eigenvectors[0]
    masses = np.asarray(ph.primitive.masses)
    disp = (eig.T.real.reshape(len(freqs), -1, 3)) / np.sqrt(masses)[None, :, None]
    gamma = _mode_set("phonopy (Γ point)", list(ph.primitive.symbols), unit.positions,
                      freqs * THZ_TO_CM, disp, cell=np.asarray(unit.cell), pbc=True)
    return {
        "bands": {"segments": segments, "ticks": ticks, "unit": "cm-1"},
        "dos": {"x": np.round(dos["frequency_points"] * THZ_TO_CM, 3).tolist(),
                "y": np.round(dos["total_dos"] / THZ_TO_CM, 6).tolist()},
        "stability": _stability(fmin, segments),
        "gamma": gamma,
    }


def _stability(fmin: float, segments: list[dict]) -> dict:
    if fmin >= -IMAG_TOL_CM:
        msg = "No imaginary branches: the structure is dynamically stable."
        if fmin < -0.5:
            msg += f" (Lowest value {fmin:.1f} cm-1 near Γ is numerical noise.)"
        return {"stable": True, "min_freq": round(fmin, 2), "message": msg}
    return {
        "stable": False, "min_freq": round(fmin, 2),
        "message": (f"Imaginary branches down to {fmin:.0f} cm-1 (shown below zero): the structure "
                    "is dynamically unstable. Follow the soft mode or check the supercell size "
                    "and convergence."),
    }


def phonopy_collect(disp_yaml: Path, outputs: list[Path],
                    born: Path | None = None) -> tuple[dict, dict[str, bytes]]:
    """Force constants, bands and DOS from finished displacement runs.

    ``born`` is phonopy's BORN file (dielectric tensor and Born charges); with
    it the LO-TO splitting of polar crystals is included.
    """
    import phonopy
    from phonopy.file_IO import write_FORCE_SETS

    ph = phonopy.load(disp_yaml, produce_fc=False, log_level=0,
                      born_filename=str(born) if born else None)
    if outputs:
        sets = []
        for p in outputs:
            try:
                atoms, f = _read_forces(p)
            except Exception as exc:
                raise ValueError(f"Could not read forces from {p.name}: {exc}") from exc
            sets.append((p.name, atoms, f))
        forces = np.asarray(_match(ph, sets))
        if ph.calculator == "qe":  # phonopy_disp.yaml made by `phonopy --qe`: Ry/bohr
            forces *= BOHR / 13.605693122994
        ph.forces = forces
    elif ph.force_constants is None:
        try:
            have = ph.forces is not None
        except RuntimeError:  # phonopy raises when the dataset has no forces
            have = False
        if not have:
            raise ValueError("Give the finished force calculations together with phonopy_disp.yaml.")
    if ph.force_constants is None:
        ph.produce_force_constants()
    ph.symmetrize_force_constants()
    out = phonon_plot(ph)
    files = {}
    with tempfile.TemporaryDirectory() as tmp:
        if outputs:
            fs = Path(tmp) / "FORCE_SETS"
            write_FORCE_SETS(ph.dataset, filename=str(fs))
            files["FORCE_SETS"] = fs.read_bytes()
        pp = Path(tmp) / "phonopy_params.yaml"
        ph.save(pp)
        files["phonopy_params.yaml"] = pp.read_bytes()
    files["band.csv"] = _band_csv(out["bands"]).encode()
    files["dos.csv"] = ("frequency_cm-1,dos\n" + "".join(
        f"{x},{y}\n" for x, y in zip(out["dos"]["x"], out["dos"]["y"]))).encode()
    return out, files


def _band_csv(bands: dict) -> str:
    rows = ["distance,frequency_cm-1,branch"]
    for seg in bands["segments"]:
        for b, ys in enumerate(seg["bands"]):
            rows += [f"{x},{y},{b + 1}" for x, y in zip(seg["x"], ys)]
    return "\n".join(rows) + "\n"


def read_band_yaml(text: str, dos_text: str | None = None) -> dict:
    """Plot data from phonopy's band.yaml (and total_dos.dat if given)."""
    import yaml

    d = yaml.load(text, Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
    ph = d.get("phonon") or []
    if not ph:
        raise ValueError("No 'phonon' entries in this band.yaml.")
    nq = d.get("segment_nqpoint") or [len(ph)]
    labels = d.get("labels")
    segments, ticks, k = [], [], 0
    for s, n in enumerate(nq):
        pts = ph[k:k + n]
        k += n
        x = [p["distance"] for p in pts]
        bands = np.array([[b["frequency"] for b in p["band"]] for p in pts]).T * THZ_TO_CM
        segments.append({"x": np.round(x, 5).tolist(), "bands": np.round(bands, 3).tolist()})
        a = labels[s][0] if labels else pts[0].get("label", "")
        b = labels[s][1] if labels else pts[-1].get("label", "")
        a, b = _pretty(str(a).replace("$\\Gamma$", "G").replace("\\Gamma", "G")), _pretty(
            str(b).replace("$\\Gamma$", "G").replace("\\Gamma", "G"))
        if not ticks or abs(ticks[-1]["x"] - round(x[0], 5)) > 1e-6:
            ticks.append({"x": round(x[0], 5), "label": a})
        elif ticks[-1]["label"] != a:
            ticks[-1]["label"] = f"{ticks[-1]['label']}|{a}"
        ticks.append({"x": round(x[-1], 5), "label": b})
    fmin = min(min(min(b) for b in s["bands"]) for s in segments)
    out = {"bands": {"segments": segments, "ticks": ticks, "unit": "cm-1"},
           "stability": _stability(fmin, segments), "dos": None, "gamma": None}
    if dos_text:
        rows = [_floats(l) for l in dos_text.splitlines() if l.strip() and not l.lstrip().startswith("#")]
        rows = [r for r in rows if len(r) >= 2]
        out["dos"] = {"x": [round(r[0] * THZ_TO_CM, 3) for r in rows],
                      "y": [round(r[1] / THZ_TO_CM, 6) for r in rows]}
    return out


# ---------------------------------------------------------------- router


class StructureIn(BaseModel):
    name: str | None = None
    symbols: list[str]
    positions: list[list[float]]
    cell: list[list[float]] | None = None
    pbc: list[bool] | bool | None = None


class PhononSetupReq(BaseModel):
    structure: StructureIn
    program: str = "vasp"
    supercell: list[int] = Field(default_factory=lambda: [2, 2, 2])
    distance: float = 0.01
    options: dict = Field(default_factory=dict)


class DisplaceReq(BaseModel):
    structure: StructureIn
    vector: list[list[float]]
    amplitude: float = 0.2


def _zip(files: dict[str, bytes], folder: str) -> str:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for name, data in files.items():
            zf.writestr(f"{folder}/{name}", data)
    return base64.b64encode(buf.getvalue()).decode()


def _safe(name: str | None, default: str) -> str:
    return Path(name or default).name or default


def make_router() -> APIRouter:
    r = APIRouter()

    @r.post("/api/vib/modes")
    async def modes(file: UploadFile = File(...)):
        data = await file.read()
        fname = _safe(file.filename, "output")
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / fname
            p.write_bytes(data)
            try:
                out = read_modes(p, data.decode(errors="replace"))
            except Exception as exc:
                raise HTTPException(400, f"Could not read modes from {fname}: {exc}") from exc
        out["filename"] = fname
        out["structure"]["name"] = Path(fname).stem
        return out

    @r.post("/api/vib/displace")
    def displace(req: DisplaceReq):
        """The structure pushed along a mode, to restart an optimisation off a saddle point."""
        atoms = from_dict(req.structure.model_dump())
        v = np.asarray(req.vector, float).reshape(-1, 3)
        if v.shape != atoms.positions.shape:
            raise HTTPException(400, "The mode does not fit this structure.")
        atoms.positions = atoms.positions + req.amplitude * v
        return view_model(atoms, (req.structure.name or "structure") + "_displaced")

    @r.post("/api/phonons/setup")
    def setup(req: PhononSetupReq):
        atoms = from_dict(req.structure.model_dump())
        try:
            files, info = phonopy_setup(atoms, req.program, req.supercell, req.distance, req.options)
        except ValueError as exc:
            raise HTTPException(400, str(exc)) from exc
        stem = (req.structure.name or "structure").replace(" ", "_")
        folder = f"{stem}_phonons_{req.program.lower()}"
        return {"filename": f"{folder}.zip", "content_b64": _zip(files, folder), **info,
                "files": sorted(files)[:12]}

    @r.post("/api/phonons/collect")
    async def collect(files: list[UploadFile] = File(...)):
        with tempfile.TemporaryDirectory() as tmp:
            disp, born, outs = None, None, []
            for n, f in enumerate(files):
                fname = _safe(f.filename, f"out{n}")
                sub = Path(tmp) / f"{n:04d}"
                sub.mkdir()
                p = sub / fname
                p.write_bytes(await f.read())
                if fname.endswith((".yaml", ".yml")) and fname.startswith("phonopy"):
                    disp = p
                elif fname == "band.yaml":
                    raise HTTPException(400, "band.yaml goes in 'Plot band.yaml' below.")
                elif fname.upper() == "BORN":
                    born = p
                else:
                    outs.append(p)
            if disp is None:
                raise HTTPException(400, "Include phonopy_disp.yaml (or phonopy_params.yaml) with the outputs.")
            try:
                out, extra = phonopy_collect(disp, outs, born)
            except ValueError as exc:
                raise HTTPException(400, str(exc)) from exc
        out["download"] = {"filename": "phonopy_results.zip", "content_b64": _zip(extra, "phonopy_results")}
        out["n_outputs"] = len(outs)
        out["nac"] = born is not None
        return out

    @r.post("/api/phonons/plot")
    async def plot(band: UploadFile = File(...), dos: UploadFile | None = File(None)):
        text = (await band.read()).decode(errors="replace")
        dtext = (await dos.read()).decode(errors="replace") if dos is not None else None
        try:
            return read_band_yaml(text, dtext)
        except Exception as exc:
            raise HTTPException(400, f"Could not read {band.filename}: {exc}") from exc

    return r


__all__ = ["read_modes", "phonopy_setup", "phonopy_collect", "read_band_yaml", "make_router", "to_dict"]
