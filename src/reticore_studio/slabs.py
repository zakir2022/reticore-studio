# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Cut slabs from a bulk crystal by Miller index.

The cut is done in three steps, each of which a student can check:

1. The bulk is reduced to its standard conventional cell (for the Miller
   indices) and its primitive cell (for the smallest repeat unit).
2. An *oriented unit* is built: two lattice vectors in the (hkl) plane and a
   third that steps once through the stack of planes. Its volume equals the
   primitive cell's, so it holds exactly one formula unit of the primitive
   cell and stays stoichiometric.
3. The atomic planes of the unit are listed (each one a possible
   termination), the unit is shifted so the chosen plane is at the bottom,
   stacked ``layers`` times, and vacuum is added along the surface normal.

A "layer" in this module is one oriented unit (a stoichiometric block); an
"atomic plane" is a set of atoms at the same height. For fcc(111) the two are
the same; for rock salt (100) one layer holds one plane of Mg and O; for
wurtzite (0001) one layer holds two Zn and two O planes.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from functools import reduce
from math import gcd

import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms

#: Formal charges of common anions, for the Tasker polarity check.
ANION_CHARGES = {
    "O": -2, "S": -2, "Se": -2, "Te": -2, "N": -3, "P": -3, "F": -1, "Cl": -1, "Br": -1, "I": -1,
    "H": -1,  # only used when H is the sole anion (hydrides)
}
#: Usual cation charges, used when there is more than one cation species.
CATION_CHARGES = {
    "Li": 1, "Na": 1, "K": 1, "Rb": 1, "Cs": 1, "Ag": 1, "Be": 2, "Mg": 2, "Ca": 2, "Sr": 2, "Ba": 2,
    "Zn": 2, "Cd": 2, "Ni": 2, "Cu": 2, "Co": 2, "Fe": 3, "Mn": 2, "Al": 3, "Ga": 3, "In": 3, "Y": 3,
    "La": 3, "Sc": 3, "Ce": 4, "Ti": 4, "Zr": 4, "Hf": 4, "Sn": 4, "Si": 4, "Ge": 4, "V": 5, "Nb": 5,
    "Ta": 5, "Mo": 6, "W": 6, "Cr": 3, "Bi": 3, "Sb": 3, "Pb": 2,
}


# --------------------------------------------------------------------------- lattice helpers


def _spglib_cell(atoms: Atoms):
    return (np.asarray(atoms.cell), atoms.get_scaled_positions(wrap=True), atoms.numbers)


def standard_cells(atoms: Atoms, symprec: float = 1e-3) -> tuple[Atoms, Atoms, str | None]:
    """``(conventional, primitive, space_group)`` of a bulk crystal.

    Falls back to the cell as given when spglib finds no symmetry (for
    example a distorted or disordered structure).
    """
    try:
        import spglib

        cell = _spglib_cell(atoms)
        ds = spglib.get_symmetry_dataset(cell, symprec=symprec)
        conv = spglib.standardize_cell(cell, to_primitive=False, no_idealize=False, symprec=symprec)
        prim = spglib.standardize_cell(cell, to_primitive=True, no_idealize=False, symprec=symprec)
    except Exception:
        ds = conv = prim = None
    if conv is None or prim is None:
        a = atoms.copy()
        a.pbc = True
        return a, a.copy(), None

    def mk(c):
        lat, pos, num = c
        return Atoms(numbers=num, scaled_positions=pos, cell=lat, pbc=True)

    sg = f"{ds.international} ({ds.number})" if ds is not None else None
    return mk(conv), mk(prim), sg


def _int_vector(v: np.ndarray, max_den: int = 24) -> np.ndarray:
    """Smallest integer vector parallel to ``v`` (rational entries)."""
    fr = [Fraction(float(x)).limit_denominator(max_den) for x in v]
    den = reduce(lambda a, b: a * b // gcd(a, b), [f.denominator for f in fr], 1)
    ints = [int(f * den) for f in fr]
    g = reduce(gcd, [abs(i) for i in ints if i], 0) or 1
    return np.array([i // g for i in ints], int)


def reduce_hkl(hkl) -> tuple[int, int, int]:
    h = np.asarray(hkl, int)
    if h.shape != (3,) or not h.any():
        raise ValueError("Miller indices need three integers, not all zero, e.g. 1 1 1.")
    g = reduce(gcd, [abs(int(x)) for x in h if x])
    return tuple(int(x) // g for x in h)


def hkl_in(cell_from: np.ndarray, cell_to: np.ndarray, hkl) -> tuple[int, int, int]:
    """Miller indices of the same plane in another cell of the same lattice."""
    h = np.asarray(hkl, float)
    # plane normal (reciprocal vector) G = h . inv(A_from).T ; index in new cell: h_i' = G . a_i'
    G = h @ np.linalg.inv(cell_from).T
    return tuple(int(x) for x in _int_vector(np.asarray(cell_to) @ G))


def _ext_gcd(a: int, b: int) -> tuple[int, int]:
    """x, y with a*x + b*y = gcd(a, b)."""
    if b == 0:
        return (1 if a >= 0 else -1), 0
    x, y = _ext_gcd(b, a % b)
    return y, x - (a // b) * y


def _plane_basis(hkl) -> np.ndarray:
    """Integer matrix [u, v, w] with h.u = h.v = 0, h.w = 1 and det = +-1."""
    h = np.array(hkl, int)
    nz = [i for i in range(3) if h[i]]
    # a unimodular completion: find the 2D lattice of integer u with h.u = 0
    if len(nz) == 1:
        i = nz[0]
        e = np.eye(3, dtype=int)
        others = [j for j in range(3) if j != i]
        w = e[i] * (1 if h[i] > 0 else -1)
        return np.array([e[others[0]], e[others[1]], w])
    # general case: the shortest pair of integer vectors in the plane that spans it
    best = None
    r = max(3, int(np.abs(h).max()))
    rng = range(-r, r + 1)
    cands = [np.array((a, b, c)) for a in rng for b in rng for c in rng if (a, b, c) != (0, 0, 0)]
    plane = [c for c in cands if int(h @ c) == 0]
    plane.sort(key=lambda c: (abs(c).sum(), tuple(-c)))
    for i, u in enumerate(plane):
        for v in plane[i + 1:]:
            cr = np.cross(u, v)
            # u, v span the full 2D sublattice when |u x v| = h / gcd
            if np.array_equal(np.abs(cr), np.abs(h)):
                best = (u, v)
                break
        if best:
            break
    if best is None:
        raise ValueError(f"Could not find in-plane vectors for ({' '.join(map(str, hkl))}); use smaller indices.")
    u, v = best
    # w with h.w = 1: extended gcd over the three indices
    a, b, c = (int(x) for x in h)
    x1, y1 = _ext_gcd(a, b)
    g1 = a * x1 + b * y1
    x2, y2 = _ext_gcd(g1, c)
    w = np.array((x1 * x2, y1 * x2, y2))
    if int(h @ w) != 1:
        w = -w
    M = np.array([u, v, w])
    if round(np.linalg.det(M)) < 0:
        M[[0, 1]] = M[[1, 0]]
    return M


def _gauss_reduce(a: np.ndarray, b: np.ndarray, ia, ib):
    """Lagrange-Gauss reduction of a 2D lattice basis (vectors and integer twins)."""
    for _ in range(100):
        if np.dot(a, a) > np.dot(b, b):
            a, b, ia, ib = b, a, ib, ia
        m = round(np.dot(a, b) / np.dot(a, a))
        if m == 0:
            break
        b, ib = b - m * a, ib - m * ia
    # prefer an obtuse/120-degree pair like ASE's surfaces: keep as is
    return a, b, ia, ib


# --------------------------------------------------------------------------- data classes


@dataclass
class Plane:
    index: int
    height: float  # Å above the bottom of the oriented unit
    symbols: list[str]

    @property
    def label(self) -> str:
        from collections import Counter

        c = Counter(self.symbols)
        return "".join(f"{el}{n if n > 1 else ''}" for el, n in sorted(c.items()))

    def to_dict(self) -> dict:
        return {"index": self.index, "height": round(self.height, 4), "label": self.label,
                "natoms": len(self.symbols)}


@dataclass
class OrientedUnit:
    atoms: Atoms  # a1, a2 in the plane (z = 0), a3 steps through the stack (oblique)
    hkl: tuple[int, int, int]  # in the conventional cell
    hkl_primitive: tuple[int, int, int]
    spacing: float  # height of one unit along the normal, Å
    planes: list[Plane]
    space_group: str | None
    conventional: Atoms

    @property
    def area(self) -> float:
        return float(np.linalg.norm(np.cross(self.atoms.cell[0], self.atoms.cell[1])))

    @property
    def formula(self) -> str:
        return self.atoms.get_chemical_formula(mode="metal", empirical=True)

    def to_dict(self) -> dict:
        return {
            "hkl": list(self.hkl),
            "hkl_primitive": list(self.hkl_primitive),
            "space_group": self.space_group,
            "natoms": len(self.atoms),
            "formula": self.atoms.get_chemical_formula(mode="metal"),
            "area": round(self.area, 4),
            "spacing": round(self.spacing, 4),
            "a": round(float(np.linalg.norm(self.atoms.cell[0])), 4),
            "b": round(float(np.linalg.norm(self.atoms.cell[1])), 4),
            "gamma": round(float(self.atoms.cell.angles()[2]), 2),
            "planes": [p.to_dict() for p in self.planes],
            "conventional": {"a": [round(float(x), 4) for x in self.conventional.cell.lengths()],
                             "angles": [round(float(x), 2) for x in self.conventional.cell.angles()]},
        }


@dataclass
class SlabSpec:
    hkl: tuple[int, int, int]
    layers: int = 4
    vacuum: float = 15.0
    termination: int = 0
    symmetric: bool = False  # add one more plane of the bottom kind on top
    fix_bottom: int = 0  # atomic planes fixed from the bottom
    repeat: tuple[int, int] = (1, 1)

    @classmethod
    def from_dict(cls, d: dict) -> SlabSpec:
        return cls(
            hkl=reduce_hkl(d.get("hkl", (1, 1, 1))),
            layers=int(d.get("layers", 4)),
            vacuum=float(d.get("vacuum", 15.0)),
            termination=int(d.get("termination", 0)),
            symmetric=bool(d.get("symmetric", False)),
            fix_bottom=int(d.get("fix_bottom", 0)),
            repeat=tuple(int(x) for x in d.get("repeat", (1, 1)))[:2],
        )

    def label(self, formula: str) -> str:
        h = "".join(f"m{-x}" if x < 0 else str(x) for x in self.hkl)
        s = f"{formula}_{h}_t{self.termination}_L{self.layers:02d}_V{self.vacuum:g}"
        if self.symmetric:
            s += "_sym"
        if tuple(self.repeat) != (1, 1):
            s += f"_{self.repeat[0]}x{self.repeat[1]}"
        return s.replace(".", "p")

    def to_dict(self) -> dict:
        return {"hkl": list(self.hkl), "layers": self.layers, "vacuum": self.vacuum,
                "termination": self.termination, "symmetric": self.symmetric,
                "fix_bottom": self.fix_bottom, "repeat": list(self.repeat)}


@dataclass
class Slab:
    atoms: Atoms
    spec: SlabSpec
    unit: OrientedUnit
    planes_z: list[float]  # height of every atomic plane in the slab (Å, cell z)
    plane_of_atom: list[int]
    fixed: list[int]
    thickness: float
    stoichiometric: bool
    n_bulk: float | None  # slab atoms / primitive-cell atoms when stoichiometric
    excess: dict[str, float]  # atoms beyond n_bulk primitive cells (non-stoichiometric slabs)
    faces_equivalent: bool | None
    polarity: dict
    notes: list[str] = field(default_factory=list)

    @property
    def area(self) -> float:
        return float(np.linalg.norm(np.cross(self.atoms.cell[0], self.atoms.cell[1])))

    def to_dict(self) -> dict:
        return {
            "label": self.spec.label(self.unit.formula),
            "spec": self.spec.to_dict(),
            "natoms": len(self.atoms),
            "formula": self.atoms.get_chemical_formula(mode="metal"),
            "composition": _composition(self.atoms),
            "area": round(self.area, 5),
            "thickness": round(self.thickness, 4),
            "vacuum": round(float(self.atoms.cell[2][2]) - self.thickness, 4),
            "n_planes": len(self.planes_z),
            "planes_z": [round(z, 4) for z in self.planes_z],
            "plane_labels": self.plane_labels(),
            "fixed": self.fixed,
            "stoichiometric": self.stoichiometric,
            "n_bulk": None if self.n_bulk is None else round(self.n_bulk, 6),
            "excess": {k: round(v, 4) for k, v in self.excess.items()},
            "faces_equivalent": self.faces_equivalent,
            "polarity": self.polarity,
            "bottom": self.unit.planes[self.spec.termination % len(self.unit.planes)].label,
            "top": _top_label(self),
            "notes": self.notes,
        }


def _plane_labels(slab: Slab) -> list[str]:
    syms: dict[int, list[str]] = {}
    for i, p in enumerate(slab.plane_of_atom):
        syms.setdefault(p, []).append(slab.atoms[i].symbol)
    return [Plane(k, 0.0, syms.get(k, [])).label for k in range(len(slab.planes_z))]


Slab.plane_labels = _plane_labels


def _top_label(slab: Slab) -> str:
    top = max(range(len(slab.planes_z)), key=lambda k: slab.planes_z[k])
    syms = [slab.atoms[i].symbol for i, p in enumerate(slab.plane_of_atom) if p == top]
    return Plane(top, 0.0, syms).label


def _composition(atoms: Atoms) -> dict[str, int]:
    from collections import Counter

    return dict(sorted(Counter(atoms.get_chemical_symbols()).items()))


# --------------------------------------------------------------------------- planes


def _cluster_heights(z: np.ndarray, period: float | None, tol: float) -> tuple[list[float], np.ndarray]:
    """Group heights into planes (cyclic when ``period`` is given). Returns centres and labels."""
    order = np.argsort(z)
    labels = np.full(len(z), -1)
    groups: list[list[int]] = []
    for i in order:
        if groups and z[i] - z[groups[-1][-1]] <= tol:
            groups[-1].append(i)
        else:
            groups.append([i])
    if period is not None and len(groups) > 1:
        # the top group may wrap onto the bottom one
        if z[groups[0][0]] + period - z[groups[-1][-1]] <= tol:
            groups[0] = groups.pop() + groups[0]
    centres = []
    for k, g in enumerate(groups):
        zz = z[g].copy()
        if period is not None:
            ref = zz[-1]
            zz = np.where(zz - ref > period / 2, zz - period, zz)
            zz = np.where(ref - zz > period / 2, zz + period, zz)
        centres.append(float(np.mean(zz)))
        labels[g] = k
    if period is not None:
        centres = [c % period for c in centres]
        # renumber bottom-up
        idx = np.argsort(centres)
        remap = np.empty_like(idx)
        remap[idx] = np.arange(len(idx))
        labels = remap[labels]
        centres = [centres[i] for i in idx]
    return centres, labels


def oriented_unit(bulk: Atoms, hkl, tol: float = 0.25, symprec: float = 1e-3) -> OrientedUnit:
    """The smallest stoichiometric block of ``bulk`` with (hkl) as its bottom face.

    ``hkl`` refers to the standard conventional cell (as in textbooks:
    fcc (111), rutile (110), wurtzite (001) = (0001)).
    """
    if not np.all(bulk.pbc) or bulk.cell.rank < 3:
        raise ValueError("Cutting a slab needs a 3D periodic bulk crystal (a cell with three vectors).")
    hkl = reduce_hkl(hkl)
    conv, prim, sg = standard_cells(bulk, symprec)
    hp = reduce_hkl(hkl_in(conv.cell[:], prim.cell[:], hkl))
    M = _plane_basis(hp)
    L = np.asarray(prim.cell)
    a, b = M[0] @ L, M[1] @ L
    a, b, ia, ib = _gauss_reduce(a, b, M[0], M[1])
    w = M[2]
    if round(np.linalg.det(np.array([ia, ib, w]))) < 0:
        ia, ib, a, b = ib, ia, b, a
    c = w @ L
    n = np.cross(a, b)
    n /= np.linalg.norm(n)
    # shorten the stacking vector: remove in-plane components that are lattice vectors
    P2 = np.array([a, b])
    inplane = c - np.dot(c, n) * n
    coef = np.linalg.lstsq(P2.T, inplane, rcond=None)[0]
    shift = np.round(coef).astype(int)
    w = w - shift[0] * ia - shift[1] * ib
    c = w @ L
    T = np.array([ia, ib, w])
    cell = T @ L
    frac = prim.get_scaled_positions() @ np.linalg.inv(T)
    frac %= 1.0
    unit = Atoms(numbers=prim.numbers, scaled_positions=frac, cell=cell, pbc=True)
    # rotate to the standard frame: a along x, normal along z
    unit = _to_standard_frame(unit)
    d = float(unit.cell[2][2])
    if d <= 0:
        raise ValueError("Internal error: the stacking vector points below the plane.")
    z = unit.positions[:, 2] % d
    centres, labels = _cluster_heights(z, d, tol)
    planes = [Plane(k, centres[k], [unit[i].symbol for i in np.where(labels == k)[0]])
              for k in range(len(centres))]
    unit.set_array("plane", labels.astype(int))
    return OrientedUnit(unit, hkl, hp, d, planes, sg, conv)


def _to_standard_frame(atoms: Atoms) -> Atoms:
    a, b, c = np.asarray(atoms.cell)
    ex = a / np.linalg.norm(a)
    ez = np.cross(a, b)
    ez /= np.linalg.norm(ez)
    if np.dot(ez, c) < 0:
        raise ValueError("left-handed oriented cell")
    ey = np.cross(ez, ex)
    R = np.array([ex, ey, ez])
    out = atoms.copy()
    frac = out.get_scaled_positions(wrap=False)
    out.set_cell(np.asarray(atoms.cell) @ R.T, scale_atoms=False)
    out.set_scaled_positions(frac)
    return out


# --------------------------------------------------------------------------- slabs


def make_slab(bulk: Atoms, spec: SlabSpec | dict, tol: float = 0.25,
              unit: OrientedUnit | None = None) -> Slab:
    """Cut the slab described by ``spec`` from ``bulk``."""
    if isinstance(spec, dict):
        spec = SlabSpec.from_dict(spec)
    if spec.layers < 1:
        raise ValueError("A slab needs at least one layer.")
    if spec.layers > 60:
        raise ValueError("At most 60 layers.")
    if spec.vacuum < 0:
        raise ValueError("Vacuum cannot be negative.")
    unit = unit or oriented_unit(bulk, spec.hkl, tol)
    npl = len(unit.planes)
    t = spec.termination % npl
    d = unit.spacing
    u = unit.atoms.copy()
    labels = u.get_array("plane")
    z0 = unit.planes[t].height
    # shift so plane t sits at the bottom of the unit (fractional c in [0, 1))
    frac = u.get_scaled_positions(wrap=False)
    frac[:, 2] = (frac[:, 2] - (z0 - 1e-3 * d) / d) % 1.0
    frac[:, 2][frac[:, 2] > 1 - 1e-9] = 0.0
    u.set_scaled_positions(frac)
    new_labels = (labels - t) % npl  # plane 0 is now the bottom one
    u.set_array("plane", new_labels.astype(int))
    nrep = spec.layers + (1 if spec.symmetric else 0)
    stack = u.repeat((1, 1, nrep))
    stack_labels = np.concatenate([new_labels + k * npl for k in range(nrep)])
    if spec.symmetric:
        keep = stack_labels <= spec.layers * npl  # one extra plane, of the bottom kind
        stack = stack[keep]
        stack_labels = stack_labels[keep]
    # plane heights and a perpendicular cell
    z = stack.positions[:, 2]
    zmin = z.min()
    stack.positions[:, 2] -= zmin
    thickness = float(stack.positions[:, 2].max())
    a, b = stack.cell[0], stack.cell[1]
    height = thickness + spec.vacuum
    if spec.vacuum < 1e-6:
        height = thickness + d  # no vacuum: bulk-like stacking along z (for checks only)
    stack.set_cell([a, b, [0.0, 0.0, height]], scale_atoms=False)
    stack.positions[:, 2] += spec.vacuum / 2.0
    stack.wrap(pbc=(True, True, False))
    stack.pbc = True
    # renumber planes bottom-up within the slab
    uniq = sorted(set(stack_labels.tolist()))
    remap = {p: k for k, p in enumerate(uniq)}
    plane_of_atom = [remap[p] for p in stack_labels.tolist()]
    planes_z = []
    for k in range(len(uniq)):
        idx = [i for i, p in enumerate(plane_of_atom) if p == k]
        planes_z.append(float(np.mean(stack.positions[idx, 2])))
    nx, ny = spec.repeat
    if (nx, ny) != (1, 1):
        if nx < 1 or ny < 1 or nx * ny > 64:
            raise ValueError("In-plane repeat must be between 1x1 and 8x8.")
        stack = stack.repeat((nx, ny, 1))
        plane_of_atom = plane_of_atom * (nx * ny)
    # fixed planes
    nfix = max(0, min(spec.fix_bottom, len(planes_z) - 1))
    fixed = [i for i, p in enumerate(plane_of_atom) if p < nfix]
    if fixed:
        stack.set_constraint(FixAtoms(indices=fixed))
    stack.info["name"] = spec.label(unit.formula)
    stoich, nb, excess = stoichiometry(stack, unit.atoms)
    notes: list[str] = []
    if spec.fix_bottom and nfix < spec.fix_bottom:
        notes.append(f"Only {nfix} of {spec.fix_bottom} planes can be fixed; the top plane stays free.")
    slab = Slab(stack, spec, unit, planes_z, plane_of_atom, fixed, thickness, stoich, nb, excess,
                None, {}, notes)
    slab.faces_equivalent = faces_equivalent(stack)
    slab.polarity = polarity(slab)
    if spec.vacuum < 8:
        notes.append("Less than 8 Å of vacuum: the slab can feel its periodic image. 12–20 Å is usual.")
    return slab


def stoichiometry(slab: Atoms, unit: Atoms) -> tuple[bool, float | None, dict[str, float]]:
    """Is the slab a whole number of bulk units (or proportional for elements)?"""
    cs, cu = _composition(slab), _composition(unit)
    if set(cs) != set(cu):
        n = min(cs.get(el, 0) / cnt for el, cnt in cu.items())
        return False, None, {el: cs.get(el, 0) - n * cu.get(el, 0) for el in set(cs) | set(cu)}
    ratios = [cs[el] / cu[el] for el in cu]
    n = ratios[0]
    if np.allclose(ratios, n, atol=1e-9):
        return True, float(n), {}
    n = min(ratios)
    return False, None, {el: cs[el] - n * cu[el] for el in cu}


def faces_equivalent(slab: Atoms, symprec: float = 1e-2) -> bool | None:
    """True when a symmetry operation of the slab swaps its two faces."""
    try:
        import spglib

        ds = spglib.get_symmetry_dataset(_spglib_cell(slab), symprec=symprec)
    except Exception:
        return None
    if ds is None:
        return None
    return any(int(round(R[2][2])) == -1 for R in ds.rotations)


def formal_charges(symbols: list[str]) -> dict[str, int] | None:
    """Guess formal ionic charges, or None for metals and unknown cases."""
    from collections import Counter

    c = Counter(symbols)
    anions = [el for el in c if el in ANION_CHARGES and el != "H"]
    if not anions and "H" in c and len(c) > 1:
        anions = ["H"]
    cations = [el for el in c if el not in anions]
    if not anions or not cations:
        return None
    q = {el: ANION_CHARGES[el] for el in anions}
    neg = sum(q[el] * c[el] for el in anions)
    if len(cations) == 1:
        el = cations[0]
        val = -neg / c[el]
        if abs(val - round(val)) > 1e-6:
            return None
        q[el] = int(round(val))
        return q
    if all(el in CATION_CHARGES for el in cations):
        for el in cations:
            q[el] = CATION_CHARGES[el]
        if sum(q[el] * c[el] for el in c) == 0:
            return q
    return None


def polarity(slab: Slab) -> dict:
    """Tasker classification of the cut, from formal charges.

    Type 1: every plane is neutral. Type 2: charged planes, but the slab has
    no net dipole along the normal. Type 3 (polar): a dipole along the normal
    that grows with thickness; its surface energy diverges unless the surface
    reconstructs or is otherwise compensated.
    """
    q = formal_charges(slab.unit.atoms.get_chemical_symbols())
    if q is None:
        syms = set(slab.unit.atoms.get_chemical_symbols())
        if not syms & set(ANION_CHARGES):
            return {"kind": "nonpolar", "tasker": None,
                    "text": "A metal or covalent crystal: there are no ionic planes, so no polarity to check."}
        return {"kind": "unknown", "tasker": None,
                "text": "Formal ionic charges could not be assigned, so the polarity (Tasker type) was not checked."}
    sym = slab.atoms.get_chemical_symbols()
    z = slab.atoms.positions[:, 2]
    charge = np.array([q[s] for s in sym], float)
    plane_q = {}
    for i, p in enumerate(slab.plane_of_atom):
        plane_q[p] = plane_q.get(p, 0.0) + charge[i]
    net = float(charge.sum())
    zc = float(np.mean(slab.planes_z))
    dip = float(np.sum(charge * (z - zc))) / slab.area  # e/Å
    charged_planes = any(abs(v) > 1e-6 for v in plane_q.values())
    if not charged_planes:
        kind, t = "nonpolar", 1
        text = "Tasker type 1: every atomic plane is neutral. The cut is non-polar."
    elif abs(dip) < 1e-3 * max(1.0, slab.thickness) and abs(net) < 1e-6:
        kind, t = "nonpolar", 2
        text = ("Tasker type 2: the planes are charged, but the stack has no dipole along the normal. "
                "The cut is non-polar.")
    else:
        kind, t = "polar", 3
        text = ("Tasker type 3 (polar): the stack carries a dipole along the surface normal "
                f"(about {dip:.3f} e/Å per area, from formal charges). Its electrostatic energy grows "
                "with thickness, so γ from an unreconstructed slab is not meaningful. Real polar "
                "surfaces reconstruct, change stoichiometry or adsorb (e.g. H or OH). Try another "
                "termination or the symmetric option.")
    if abs(net) > 1e-6:
        text += f" With the formal charges the slab is not neutral (net {net:+.0f} e): it is non-stoichiometric."
    return {"kind": kind, "tasker": t, "text": text, "dipole_per_area": round(dip, 5),
            "charges": q, "plane_charges": [round(plane_q[k], 3) for k in sorted(plane_q)]}


def oriented_bulk(unit: OrientedUnit, repeat: tuple[int, int] = (1, 1)) -> Atoms:
    """The oriented unit as a bulk cell (same in-plane cell and k-mesh as the slabs)."""
    a = unit.atoms.copy()
    if "plane" in a.arrays:
        del a.arrays["plane"]
    if tuple(repeat) != (1, 1):
        a = a.repeat((repeat[0], repeat[1], 1))
    a.info["name"] = "bulk_" + "".join(f"m{-x}" if x < 0 else str(x) for x in unit.hkl)
    return a
