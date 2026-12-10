# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Conversion between ASE ``Atoms`` and the JSON the interface works with.

The browser side keeps the current structure as a plain dictionary::

    {"symbols": [...], "positions": [[x, y, z], ...],
     "cell": [[...], [...], [...]], "pbc": [bool, bool, bool], "name": "..."}

and every endpoint that changes a structure returns a *view model*: that
dictionary plus bonds, formula and a validation report, so the 3D view can
be redrawn without any chemistry on the JavaScript side.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii
from ase.io import read, write

from reticore.io import validate

#: File types offered in the Open and Save dialogs: label -> (ASE format, extension).
FORMATS = {
    "CIF": ("cif", ".cif"),
    "XYZ": ("extxyz", ".xyz"),
    "VASP POSCAR": ("vasp", ".vasp"),
    "Quantum ESPRESSO input": ("espresso-in", ".pwi"),
    "Protein Data Bank": ("proteindatabank", ".pdb"),
    "Gaussian input": ("gaussian-in", ".gjf"),
}


def to_dict(atoms: Atoms, name: str | None = None) -> dict:
    return {
        "name": name or atoms.info.get("name") or atoms.get_chemical_formula(),
        "symbols": atoms.get_chemical_symbols(),
        "positions": np.round(atoms.positions, 6).tolist(),
        "cell": np.round(np.asarray(atoms.cell), 6).tolist(),
        "pbc": [bool(x) for x in atoms.pbc],
    }


def from_dict(d: dict) -> Atoms:
    atoms = Atoms(
        symbols=d["symbols"],
        positions=np.asarray(d["positions"], float).reshape(-1, 3),
        cell=np.asarray(d.get("cell") or np.zeros((3, 3)), float),
        pbc=d.get("pbc") or False,
    )
    if d.get("name"):
        atoms.info["name"] = d["name"]
    return atoms


def bonds(atoms: Atoms, mult: float = 1.15) -> tuple[list[list[int]], list[dict]]:
    """Bonds to draw, and image atoms for bonds that cross a cell face.

    A bond is any pair closer than ``mult`` x the sum of covalent radii (H-H
    excluded). Pairs inside the cell are returned as ``[i, j]``. A bond that
    crosses a cell face is drawn to a translucent copy ("ghost") of the
    partner on the other side, so molecules and linkers cut by the cell
    boundary still look whole, as in most crystal viewers.
    """
    n = len(atoms)
    if n < 2:
        return [], []
    from ase.neighborlist import neighbor_list

    cut = [mult * covalent_radii[z] for z in atoms.numbers]
    a = atoms
    if a.pbc.any() and a.cell.rank < 3:
        a = atoms.copy()
        a.pbc = False
    i, j, shift = neighbor_list("ijS", a, cut)
    keep = ~((a.numbers[i] == 1) & (a.numbers[j] == 1))
    i, j, shift = i[keep], j[keep], shift[keep]
    inside = ~shift.any(axis=1)
    pairs = [[int(x), int(y)] for x, y in zip(i[inside], j[inside]) if x < y]
    ghosts: dict[tuple, dict] = {}
    cell = np.asarray(a.cell)
    for x, y, s in zip(i[~inside], j[~inside], shift[~inside]):
        key = (int(y), *map(int, s))
        g = ghosts.setdefault(
            key,
            {
                "atom": int(y),
                "position": np.round(a.positions[y] + s @ cell, 5).tolist(),
                "bonded_to": [],
            },
        )
        g["bonded_to"].append(int(x))
    return pairs, list(ghosts.values())


def center_in_cell(atoms: Atoms) -> Atoms:
    """Move a molecule that is split across the cell edges back into one piece.

    For each periodic axis the largest empty gap along that axis is moved to
    the cell boundary, then the atoms are centred. A framework that fills the
    cell has no large gap and is returned unchanged.
    """
    if not atoms.pbc.any() or len(atoms) < 2:
        return atoms
    a = atoms.copy()
    f = a.get_scaled_positions(wrap=True)
    shift = np.zeros(3)
    for k in range(3):
        if not a.pbc[k]:
            continue
        x = np.sort(f[:, k])
        gaps = np.diff(np.append(x, x[0] + 1.0))
        g = int(np.argmax(gaps))
        if gaps[g] < 0.3:  # nothing to unwrap along this axis
            continue
        lo = x[(g + 1) % len(x)]  # first atom after the gap
        width = 1.0 - gaps[g]
        shift[k] = 0.5 - (lo + width / 2)
    if not shift.any():
        return atoms
    a.set_scaled_positions((f + shift) % 1.0)
    return a


def view_model(atoms: Atoms, name: str | None = None) -> dict:
    model = to_dict(atoms, name)
    model["bonds"], model["ghosts"] = bonds(atoms)
    model["formula"] = atoms.get_chemical_formula() if len(atoms) else ""
    model["natoms"] = len(atoms)
    model["electrons"] = int(atoms.numbers.sum())
    if len(atoms):
        try:
            v = validate(atoms).to_dict()
            if v.get("min_distance") is not None and not np.isfinite(v["min_distance"]):
                v["min_distance"] = None  # a single atom has no contacts
            model["validation"] = v
        except Exception as exc:  # validation must never block viewing
            model["validation"] = {"ok": False, "errors": [str(exc)], "warnings": []}
    else:
        model["validation"] = {"ok": True, "errors": [], "warnings": []}
    if atoms.pbc.any() and atoms.cell.rank == 3:
        model["lattice"] = {
            "a": float(atoms.cell.lengths()[0]),
            "b": float(atoms.cell.lengths()[1]),
            "c": float(atoms.cell.lengths()[2]),
            "alpha": float(atoms.cell.angles()[0]),
            "beta": float(atoms.cell.angles()[1]),
            "gamma": float(atoms.cell.angles()[2]),
            "volume": float(atoms.get_volume()),
        }
    return model


def read_upload(filename: str, data: bytes) -> Atoms:
    """Read a structure from uploaded bytes, guessing the format from the name."""
    safe = Path(filename).name or "structure"
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / safe
        p.write_bytes(data)
        fmt = None
        low = safe.lower()
        if low in ("poscar", "contcar") or low.endswith((".vasp", ".poscar")):
            fmt = "vasp"
        elif low.endswith((".gjf", ".com")):
            fmt = "gaussian-in"
        elif low.endswith((".pwi", ".in")) and b"ATOMIC_POSITIONS" in data:
            fmt = "espresso-in"
        elif low.endswith((".pwo", ".out")) and b"Program PWSCF" in data[:20000]:
            fmt = "espresso-out"
        atoms = read(p, index=-1, format=fmt)
    atoms.info["name"] = Path(safe).stem
    return atoms


def export(atoms: Atoms, fmt_label: str) -> tuple[str, bytes]:
    fmt, ext = FORMATS[fmt_label]
    name = (atoms.info.get("name") or "structure") + ext
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / name
        kw = {"direct": True, "sort": False} if fmt == "vasp" else {}
        write(p, atoms, format=fmt, **kw)
        return name, p.read_bytes()


# --------------------------------------------------------------------------- edits


def _element(symbol: str) -> str:
    s = symbol.strip().capitalize()
    if s not in atomic_numbers:
        raise ValueError(f"Unknown element {symbol!r}")
    return s


def edit(atoms: Atoms, op: str, args: dict) -> Atoms:
    """Apply one builder operation and return a new ``Atoms``."""
    a = atoms.copy()
    idx = [int(i) for i in args.get("indices", [])]
    if op == "set_element":
        el = _element(args["element"])
        for i in idx:
            a[i].symbol = el
    elif op == "delete":
        del a[sorted(set(idx))]
    elif op == "add_atom":
        el = _element(args["element"])
        if "attach_to" in args and args["attach_to"] is not None:
            a = _attach(a, int(args["attach_to"]), el)
        else:
            pos = np.asarray(args.get("position", [0, 0, 0]), float)
            a += Atoms(el, [pos])
    elif op == "add_hydrogens":
        a = add_hydrogens(a, idx or None)
    elif op == "move":
        v = np.asarray(args["vector"], float)
        sel = idx or list(range(len(a)))
        a.positions[sel] += v
    elif op == "set_distance":
        i, j = idx[:2]
        d = float(args["distance"])
        v = a.positions[j] - a.positions[i]
        a.positions[j] = a.positions[i] + v / np.linalg.norm(v) * d
    elif op == "supercell":
        n = [int(x) for x in args.get("repeat", [2, 2, 1])]
        if not a.pbc.any():
            raise ValueError("A supercell needs a periodic structure with a cell")
        a = a.repeat(n)
    elif op == "wrap":
        a.wrap()
    elif op == "center":
        if a.pbc.any():
            a.center()
        else:
            a.positions -= a.get_center_of_mass()
    elif op == "set_cell":
        cell = args["cell"]
        if len(cell) == 6:
            from ase.geometry import cellpar_to_cell

            cell = cellpar_to_cell(cell)
        a.set_cell(cell, scale_atoms=bool(args.get("scale_atoms", False)))
        a.pbc = args.get("pbc", [True, True, True])
    elif op == "box":
        vac = float(args.get("vacuum", 6.0))
        a.pbc = False
        a.center(vacuum=vac)
        a.pbc = args.get("pbc", [False, False, False])
    elif op == "remove_cell":
        a.set_cell(np.zeros((3, 3)))
        a.pbc = False
    else:
        raise ValueError(f"Unknown edit {op!r}")
    if "name" in atoms.info:
        a.info["name"] = atoms.info["name"]
    return a


def _neighbors(a: Atoms, i: int) -> np.ndarray:
    rad = covalent_radii[a.numbers]
    r = np.linalg.norm(a.positions - a.positions[i], axis=1)
    return np.nonzero((r > 0.4) & (r < 1.2 * (rad + rad[i])))[0]


def _unit(v) -> np.ndarray:
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    return v / n if n > 1e-9 else v


def _perpendicular(u: np.ndarray) -> np.ndarray:
    ref = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    return _unit(np.cross(u, ref))


def _rotate(v: np.ndarray, axis: np.ndarray, angle: float) -> np.ndarray:
    """Rodrigues rotation of ``v`` about unit ``axis``."""
    c, s = np.cos(angle), np.sin(angle)
    return v * c + np.cross(axis, v) * s + axis * np.dot(axis, v) * (1 - c)


def free_directions(bonds: list[np.ndarray], domains: int) -> list[np.ndarray]:
    """Unit vectors for the empty positions of an ideal VSEPR shape.

    ``bonds`` are unit vectors to the existing neighbours, ``domains`` is the
    total number of electron domains (4 tetrahedral, 3 trigonal, 2 linear).
    """
    k = len(bonds)
    m = domains - k
    if m <= 0:
        return []
    tet = np.arccos(-1 / 3)
    if k == 0:
        if domains == 2:
            return [np.array([0, 0, 1.0]), np.array([0, 0, -1.0])]
        if domains == 3:
            return [np.array([np.cos(t), np.sin(t), 0]) for t in np.arange(3) * 2 * np.pi / 3]
        z = np.array([0, 0, 1.0])
        p = _rotate(z, np.array([1.0, 0, 0]), tet)
        return [z] + [_rotate(p, z, t) for t in (0, 2 * np.pi / 3, 4 * np.pi / 3)]
    if k == 1:
        n = bonds[0]
        if domains == 2:
            return [-n]
        p = _perpendicular(n)
        ang = tet if domains == 4 else 2 * np.pi / 3
        first = _rotate(n, p, ang)
        step = 2 * np.pi / (domains - 1)
        return [_rotate(first, n, step * q) for q in range(domains - 1)]
    if k == 2:
        b = _unit(-(bonds[0] + bonds[1]))
        if np.linalg.norm(b) < 1e-6:  # linear neighbours
            b = _perpendicular(bonds[0])
        if domains == 3:
            return [b]
        c = _unit(np.cross(bonds[0], bonds[1]))
        if np.linalg.norm(c) < 1e-6:
            c = _unit(np.cross(b, bonds[0]))
        half = tet / 2
        return [_unit(b * np.cos(half) + c * np.sin(half)), _unit(b * np.cos(half) - c * np.sin(half))]
    v = _unit(-np.sum(bonds, axis=0))
    if np.linalg.norm(v) < 1e-6:
        v = _unit(np.cross(bonds[0], bonds[1]))
    return [v]


_MAX_BONDS = {"H": 1, "F": 1, "Cl": 1, "Br": 1, "I": 1, "O": 2, "S": 2, "Se": 2,
              "N": 3, "P": 3, "B": 3, "C": 4, "Si": 4, "Ge": 4}


def _hybrid(a: Atoms, i: int, nb: np.ndarray) -> tuple[int, int]:
    """Guess (electron domains, hydrogens to add) for main-group atom ``i``.

    The hybridisation comes from the geometry already there: a short bond or
    a ~120 degree angle means sp2, a straight line or very short bond means sp.
    """
    el = a[i].symbol
    vec = a.positions[nb] - a.positions[i]
    dist = np.linalg.norm(vec, axis=1)
    k = len(nb)
    domains = 4
    if el == "B":
        domains = 3
    elif k >= 2 and k <= 3:
        u = vec / dist[:, None]
        ang = np.degrees(np.arccos(np.clip(u[0] @ u[1], -1, 1)))
        if ang > 165:
            domains = 2
        elif ang > 113 and (k == 3 or el in ("C", "N")):
            # planar: sp2 (for k == 3, check the atom sits in its neighbours' plane)
            if k == 2 or abs(np.dot(_unit(np.cross(u[0], u[1])), u[2])) < 0.25:
                domains = 3
    elif k == 1:
        ref = covalent_radii[a.numbers[i]] + covalent_radii[a.numbers[nb[0]]]
        if dist[0] < 0.83 * ref:
            domains = 2
        elif dist[0] < 0.91 * ref:
            domains = 3
    valence = _MAX_BONDS.get(el, 0)
    # bonds used by multiple bonds: sp2 uses one, sp uses two
    multiple = {4: 0, 3: 1, 2: 2}[domains] if el in ("C", "N", "O", "S", "Si", "P") else 0
    n_h = max(0, valence - k - multiple)
    if el in ("N", "P") and domains == 4:
        n_h = max(0, 3 - k)
    return domains, n_h


def _attach(a: Atoms, i: int, el: str) -> Atoms:
    z = atomic_numbers[el]
    nb = _neighbors(a, i)
    bonds_u = [_unit(a.positions[j] - a.positions[i]) for j in nb]
    host = a[i].symbol
    if host in _MAX_BONDS and len(nb) < 4:
        domains = {"H": 1, "F": 1, "Cl": 1, "Br": 1, "I": 1}.get(host, 4)
        dirs = free_directions(bonds_u, max(domains, len(nb) + 1))
    else:
        dirs = [_unit(-np.sum(bonds_u, axis=0))] if bonds_u else [np.array([0, 0, 1.0])]
        if np.linalg.norm(dirs[0]) < 1e-6:
            dirs = [_perpendicular(bonds_u[0])]
    # take the free direction farthest from every other atom
    length = covalent_radii[a.numbers[i]] + covalent_radii[z]
    best, best_d = dirs[0], -1.0
    others = np.delete(a.positions, [i], axis=0)
    for d in dirs:
        pos = a.positions[i] + d * length
        clear = np.min(np.linalg.norm(others - pos, axis=1)) if len(others) else 9.0
        if clear > best_d:
            best, best_d = d, clear
    return a + Atoms(el, [a.positions[i] + best * length])


def add_hydrogens(a: Atoms, indices: list[int] | None = None) -> Atoms:
    """Saturate main-group atoms with hydrogens in ideal VSEPR positions.

    The number of hydrogens comes from the usual valence and the
    hybridisation suggested by the existing bond lengths and angles, so
    aromatic CH, carbonyl O and pyridine N get the right count.
    """
    out = a.copy()
    targets = indices if indices else range(len(a))
    for i in targets:
        el = a[i].symbol
        if el not in _MAX_BONDS or el == "H":
            continue
        nb = _neighbors(a, i)
        domains, n_h = _hybrid(a, i, nb)
        if n_h == 0:
            continue
        bonds_u = [_unit(a.positions[j] - a.positions[i]) for j in nb]
        dirs = free_directions(bonds_u, max(domains, len(nb) + n_h))[:n_h]
        length = covalent_radii[a.numbers[i]] + covalent_radii[1]
        out += Atoms(["H"] * len(dirs), [a.positions[i] + d * length for d in dirs])
    return out
