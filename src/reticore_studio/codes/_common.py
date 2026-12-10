# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Helpers shared by the Siesta, Jaguar and QuantumATK modules."""

from __future__ import annotations

import math

import numpy as np
from ase import Atoms

#: Hartree in eV and Bohr in Angstrom (CODATA 2018, the values ASE uses).
HARTREE_EV = 27.211386245988
BOHR_ANG = 0.529177210903
#: 1 eV in cm^-1.
EV_TO_CM1 = 8065.543937


def field(key, label, kind, default=None, options=None, help=None, when=None, **extra) -> dict:
    """One form field of a program's settings panel (rendered by studio.js)."""
    f = {"key": key, "label": label, "type": kind, "default": default}
    if options is not None:
        f["options"] = [list(o) if isinstance(o, (list, tuple)) else [o, o] for o in options]
    if help:
        f["help"] = help
    if when:
        f["when"] = when
    f.update(extra)
    return f


def defaults(schema: list[dict]) -> dict:
    return {f["key"]: f["default"] for f in schema}


def merged(schema: list[dict], options: dict | None) -> dict:
    """Schema defaults overridden by the non-empty values the window sent."""
    out = defaults(schema)
    for k, v in (options or {}).items():
        if v is None or v == "":
            continue
        out[k] = v
    return out


def as_bool(v) -> bool:
    if isinstance(v, str):
        return v.strip().lower() in ("1", "true", "yes", "on")
    return bool(v)


def vacuum_axes(atoms: Atoms, gap: float = 8.0) -> list[bool]:
    """True for each periodic axis along which the atoms leave a gap of more than ``gap`` Å.

    Such an axis is a vacuum direction (slab, wire or molecule in a box) and
    needs only one k-point.
    """
    out = [False, False, False]
    if not atoms.pbc.any() or len(atoms) == 0:
        return [True, True, True]
    frac = atoms.get_scaled_positions(wrap=True)
    lengths = atoms.cell.lengths()
    for ax in range(3):
        if not atoms.pbc[ax] or lengths[ax] <= 0:
            out[ax] = True
            continue
        f = np.sort(frac[:, ax])
        gaps = np.diff(np.concatenate([f, [f[0] + 1.0]]))
        out[ax] = float(gaps.max()) * lengths[ax] > gap
    return out


def kgrid(atoms: Atoms, density: float = 25.0) -> tuple[int, int, int]:
    """Gamma-centred grid with n_i = ceil(density / |a_i|) and 1 along vacuum axes."""
    vac = vacuum_axes(atoms)
    lengths = atoms.cell.lengths()
    return tuple(
        1 if (vac[i] or lengths[i] <= 0) else max(1, math.ceil(density / lengths[i]))
        for i in range(3)
    )


def parse_kpts(value, atoms: Atoms) -> tuple[int, int, int]:
    if value in (None, "", "auto"):
        return kgrid(atoms)
    if isinstance(value, str):
        parts = [p for p in value.replace("x", " ").replace(",", " ").split() if p]
    else:
        parts = list(value)
    k = tuple(int(p) for p in parts)
    if len(k) != 3 or min(k) < 1:
        raise ValueError("k-points must be three positive integers, e.g. 4 4 1")
    return k


def boxed(atoms: Atoms, vacuum: float) -> Atoms:
    """A copy of a molecule centred in an orthorhombic box with ``vacuum`` Å around it."""
    a = atoms.copy()
    a.pbc = True
    a.center(vacuum=vacuum / 2.0)
    return a


def unpaired_from(opts: dict, atoms: Atoms) -> int:
    """Number of unpaired electrons from 'multiplicity' (molecules) or 'unpaired'."""
    if opts.get("unpaired") not in (None, ""):
        return int(opts["unpaired"])
    mult = int(opts.get("multiplicity") or 1)
    return max(0, mult - 1)


def check_parity(atoms: Atoms, charge: int, unpaired: int) -> None:
    n = int(atoms.numbers.sum()) - int(charge)
    if n < 0:
        raise ValueError("The charge removes more electrons than the structure has.")
    if (n - unpaired) % 2:
        raise ValueError(
            f"{n} electrons cannot have {unpaired} unpaired electron(s) "
            f"(multiplicity {unpaired + 1}). Use an {'even' if n % 2 else 'odd'} multiplicity."
        )


def safe_label(name: str | None, fallback: str = "job") -> str:
    keep = "".join(c if (c.isalnum() or c in "-_") else "_" for c in (name or fallback))
    return keep.strip("_") or fallback


def band_path(atoms: Atoms, npoints: int = 30):
    """First continuous segment of ASE's high-symmetry path for this cell.

    Returns ``[(label, fractional_kpoint), ...]`` in reciprocal-lattice
    coordinates of the cell as given (ASE transforms its standard path to it).
    Vacuum axes are treated as non-periodic, so a slab gets a 2D path.
    """
    pbc = [not v for v in vacuum_axes(atoms)]
    bp = atoms.cell.bandpath(pbc=pbc, npoints=0)
    first = bp.path.split(",")[0]
    labels, i = [], 0
    while i < len(first):
        lab = first[i]
        i += 1
        while i < len(first) and (first[i].isdigit() or first[i].islower()):
            lab += first[i]
            i += 1
        labels.append(lab)
    sp = bp.special_points
    return [(lab, [float(x) for x in sp[lab]]) for lab in labels]
