# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Polymer builder: chains and periodic 1D, 2D and 3D polymers from a repeat unit.

The repeat unit is a SMILES with its connection points marked: ``[*]`` at
the head and tail for a linear polymer (``[*]CC[*]`` is polyethylene). For a
2D or 3D polymer, label the pairs by direction with isotope numbers:
``[1*]`` ... ``[1*]`` joins along a, ``[2*]`` ... ``[2*]`` along b and
``[3*]`` ... ``[3*]`` along c. A unit drawn in the Structure view works too:
select one end atom per connection, in pairs (head, tail for a, then b, c).

For each direction the translation that carries the head onto the place
where the tail's next bond points is worked out from both ends and
averaged, so the new bond gets its proper length and the angles at both
ends are shared fairly. Of several RDKit conformers the most extended one
(for chains) or the one that closes best is kept.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii

from .reticular import BuildError, _rdkit, align_vec, bond_length, check


@dataclass
class Unit:
    symbols: list[str]
    positions: np.ndarray
    # per direction: ((head anchor, head dir), (tail anchor, tail dir), bond order)
    pairs: list[tuple]
    # per direction: the embedded length of the head's and the tail's
    # stand-in bond to a carbon, so sp3 and sp2 joins get their own lengths
    reach: list[tuple[float, float]] | None = None
    per_cell: int = 1

    def join_length(self, k: int) -> float:
        (h, _), (t, _), order = self.pairs[k]
        eh, et = self.symbols[h], self.symbols[t]
        if self.reach is None:
            return bond_length(eh, et, order)
        rc = covalent_radii[6]
        bh = self.reach[k][0] - rc + covalent_radii[atomic_numbers[et]]
        bt = self.reach[k][1] - rc + covalent_radii[atomic_numbers[eh]]
        return float((bh + bt) / 2)

    def translations(self) -> tuple[list[np.ndarray], list[float], list[float]]:
        """Translation per direction, its closure error (Å) and the bond length."""
        T, err, blen = [], [], []
        for k, ((h, uh), (t, ut), order) in enumerate(self.pairs):
            b = self.join_length(k)
            t1 = self.positions[t] + b * ut - self.positions[h]
            t2 = self.positions[t] - (self.positions[h] + b * uh)
            T.append((t1 + t2) / 2)
            err.append(float(np.linalg.norm(t1 - t2) / 2))
            blen.append(b)
        return T, err, blen


EXAMPLES = {
    "polyethylene": ("Polyethylene (PE)", "[*]CC[*]"),
    "ptfe": ("Polytetrafluoroethylene (PTFE)", "[*]C(F)(F)C(F)(F)[*]"),
    "polyacetylene": ("trans-Polyacetylene", "[*]C=C[*]"),
    "ppp": ("Poly(p-phenylene) (PPP)", "[*]c1ccc([*])cc1"),
    "ppv": ("Poly(p-phenylene vinylene) (PPV)", "[*]c1ccc(cc1)C=C[*]"),
    "polythiophene": ("Polythiophene", "[*]c1ccc(s1)-c1ccc([*])s1"),
    "pedot": ("PEDOT", "[*]c1sc(-c2sc([*])c3OCCOc23)c2OCCOc12"),
    "polyaniline": ("Polyaniline (leucoemeraldine)", "[*]Nc1ccc(cc1)[*]"),
    "peo": ("Poly(ethylene oxide) (PEO)", "[*]CCO[*]"),
    "nylon6": ("Nylon-6", "[*]NCCCCCC(=O)[*]"),
    "pet": ("Poly(ethylene terephthalate) (PET)", "[*]OC(=O)c1ccc(cc1)C(=O)OCC[*]"),
    "pvdf": ("PVDF (all-trans, beta phase)", "[*]CC(F)(F)[*]"),
    "pdy_2d": ("2D phenylene-butadiynylene sheet", "[1*]C#Cc1cc(C#C[2*])c(C#C[1*])cc1C#C[2*]"),
}


def _pairs_from_labels(labels: list[int]) -> dict[int, list[int]]:
    groups: dict[int, list[int]] = {}
    for k, lab in enumerate(labels):
        groups.setdefault(lab or 1, []).append(k)
    for lab, ks in groups.items():
        if len(ks) != 2:
            raise BuildError(f"Direction {lab} has {len(ks)} connection points; each direction needs exactly two (a head and a tail).")
    dims = sorted(groups)
    if dims != list(range(1, len(dims) + 1)):
        raise BuildError("Label the directions 1, 2, 3 in order: [1*] pairs for a, [2*] for b, [3*] for c.")
    return groups


def units_from_smiles(smiles: str, n_conf: int = 30, seed: int = 3) -> list[Unit]:
    """One Unit per embedded conformer."""
    Chem, AllChem = _rdkit()
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise BuildError(f"Could not read the SMILES '{smiles}'.")
    dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) < 2:
        raise BuildError("Mark the head and the tail of the repeat unit with [*], for example [*]CC[*].")
    labels = [mol.GetAtomWithIdx(d).GetIsotope() for d in dummies]
    groups = _pairs_from_labels(labels)
    rw = Chem.RWMol(mol)
    info = []
    for d in dummies:
        at = rw.GetAtomWithIdx(d)
        nbs = at.GetNeighbors()
        if len(nbs) != 1:
            raise BuildError("Each [*] must be bonded to exactly one atom.")
        bt = rw.GetBondBetweenAtoms(d, nbs[0].GetIdx()).GetBondType()
        order = 2 if bt == Chem.BondType.DOUBLE else 3 if bt == Chem.BondType.TRIPLE else 1
        info.append((d, nbs[0].GetIdx(), order))
        at.SetAtomicNum(6)
        at.SetIsotope(0)
        at.SetNoImplicit(False)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    mh = Chem.AddHs(m)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=n_conf, params=params))
    if not cids:
        raise BuildError("RDKit could not make a 3D structure from this SMILES.")
    try:
        AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=2000)
    except Exception:  # noqa: BLE001
        pass
    drop = set()
    for d, _a, _o in info:
        drop.add(d)
        drop.update(n.GetIdx() for n in mh.GetAtomWithIdx(d).GetNeighbors() if n.GetAtomicNum() == 1)
    keep = [i for i in range(mh.GetNumAtoms()) if i not in drop]
    new = {old: k for k, old in enumerate(keep)}
    symbols = [mh.GetAtomWithIdx(i).GetSymbol() for i in keep]
    units = []
    for cid in cids:
        xyz = mh.GetConformer(cid).GetPositions()
        pairs, reach = [], []
        for lab in sorted(groups):
            ends = []
            for k in groups[lab]:
                d, a, o = info[k]
                u = xyz[d] - xyz[a]
                ends.append((new[a], u / np.linalg.norm(u), o, float(np.linalg.norm(u))))
            (h, uh, o1, rh), (t, ut, o2, rt) = ends
            pairs.append(((h, uh), (t, ut), max(o1, o2)))
            reach.append((rh, rt))
        units.append(Unit(symbols, xyz[keep].copy(), pairs, reach))
    return units


def oligomer_smiles(smiles: str, k: int) -> str:
    """SMILES of k linear repeat units joined head to tail, with [*] left at
    the two ends (for chains whose repeat needs more than one unit, such as
    the zigzag of PEO or the alternating rings of PEDOT)."""
    if k == 1:
        return smiles
    Chem, _ = _rdkit()
    mol = Chem.MolFromSmiles(smiles)
    dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 2:
        raise BuildError("Only a linear repeat unit (one head, one tail) can be repeated.")
    h, t = dummies
    combo = mol
    n = mol.GetNumAtoms()
    for _ in range(k - 1):
        combo = Chem.CombineMols(combo, mol)
    rw = Chem.RWMol(combo)
    remove = []
    for i in range(k - 1):
        tail_dummy = i * n + t
        head_dummy = (i + 1) * n + h
        ta = rw.GetAtomWithIdx(tail_dummy).GetNeighbors()[0].GetIdx()
        ha = rw.GetAtomWithIdx(head_dummy).GetNeighbors()[0].GetIdx()
        bt = rw.GetBondBetweenAtoms(tail_dummy, ta).GetBondType()
        rw.AddBond(ta, ha, bt)
        remove += [tail_dummy, head_dummy]
    for idx in sorted(remove, reverse=True):
        rw.RemoveAtom(idx)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return Chem.MolToSmiles(m)


def units_for(smiles: str) -> list[Unit]:
    """Conformers of the repeat unit; for a linear polymer whose single unit
    cannot repeat by a pure translation, conformers of the dimer as well."""
    one = units_from_smiles(smiles)
    if len(one[0].pairs) != 1:
        return one
    best1 = min(sum(u.translations()[1]) for u in one)
    if best1 < 0.2:
        return one
    two = units_from_smiles(oligomer_smiles(smiles, 2))
    for u in two:
        u.per_cell = 2
    best2 = min(sum(u.translations()[1]) for u in two)
    return two if best2 < best1 - 0.1 else one


def unit_from_structure(atoms: Atoms, points: list[int]) -> Unit:
    """A repeat unit drawn in the Structure view: the selected atoms (in
    pairs, head then tail) stand in for the neighbouring units."""
    if len(points) < 2 or len(points) % 2:
        raise BuildError("Select the end atoms in pairs: head and tail for a (and then for b, c).")
    if len(points) > 6:
        raise BuildError("At most three directions (six end atoms).")
    pos = atoms.positions
    z = atoms.numbers
    keep = [i for i in range(len(atoms)) if i not in set(points)]
    new = {old: k for k, old in enumerate(keep)}
    ends = []
    for p in points:
        d = np.linalg.norm(pos[keep] - pos[p], axis=1)
        j = keep[int(np.argmin(d))]
        r = float(d.min())
        if r > 2.6:
            raise BuildError(f"Selected atom {p + 1} is not bonded to the unit.")
        order = 2 if (z[p] != 1 and r < 0.9 * (covalent_radii[z[p]] + covalent_radii[z[j]])) else 1
        ends.append((new[j], (pos[p] - pos[j]) / r, order))
    pairs = [((ends[k][0], ends[k][1]), (ends[k + 1][0], ends[k + 1][1]), max(ends[k][2], ends[k + 1][2]))
             for k in range(0, len(ends), 2)]
    return Unit([atoms.get_chemical_symbols()[i] for i in keep], pos[keep].copy(), pairs)


def _pick(units: list[Unit], dim: int) -> Unit:
    best, best_s = None, np.inf
    for u in units:
        T, err, _b = u.translations()
        s = sum(err)
        if dim == 1:
            s -= 0.15 * np.linalg.norm(T[0]) / u.per_cell    # prefer the extended chain
        else:
            M = np.array(T)
            vol = np.linalg.norm(np.cross(M[0], M[1])) if dim == 2 else abs(np.linalg.det(M))
            if vol < 1.0:
                continue
        if s < best_s:
            best, best_s = u, s
    if best is None:
        raise BuildError("The connection points do not span independent directions.")
    return best


def build_polymer(unit_or_units, *, mode: str = "periodic", units: int = 1, vacuum: float = 12.0,
                  interlayer: float | None = None, cap: str = "H", name: str = "polymer") -> tuple[Atoms, dict]:
    """Build the polymer. ``mode`` is "periodic" (an infinite polymer in a
    periodic cell, ``units`` repeat units per cell along a) or "chain" (a
    finite oligomer of ``units`` units, ends capped with ``cap``)."""
    pool = unit_or_units if isinstance(unit_or_units, list) else [unit_or_units]
    dim = len(pool[0].pairs)
    if mode == "chain" and dim != 1:
        raise BuildError("A finite chain needs a linear repeat unit (one head and one tail).")
    unit = _pick(pool, dim)
    units = max(1, min(int(units), 200))
    T, err, blen = unit.translations()
    warnings = []
    if max(err) > 0.35:
        warnings.append(f"The repeat unit closes on itself only approximately (mismatch {max(err):.2f} Å); "
                        "the bond angles at the joins are strained until the structure is relaxed.")

    # orient: a along x, b in the xy plane
    pos = unit.positions.copy()
    R = align_vec(T[0], np.array([1.0, 0, 0]))
    if dim >= 2:
        t1 = R @ T[1]
        ang = np.arctan2(t1[2], t1[1])
        c, s = np.cos(-ang), np.sin(-ang)
        R = np.array([[1, 0, 0], [0, c, -s], [0, s, c]]) @ R
    pos = pos @ R.T
    T = [R @ t for t in T]
    head_dirs = [R @ p[0][1] for p in unit.pairs]
    tail_dirs = [R @ p[1][1] for p in unit.pairs]
    syms = list(unit.symbols)
    nat = len(syms)

    if mode == "chain":
        allpos, allsym, conns = [], [], []
        for k in range(units):
            allpos.append(pos + k * T[0])
            allsym += syms
            if k:
                (h, _), (t, _), _o = unit.pairs[0]
                conns.append(((k - 1) * nat + t, k * nat + h, np.zeros(3), blen[0]))
        P = np.vstack(allpos)
        (h, _), (t, _), _o = unit.pairs[0]
        for idx, u in ((h, head_dirs[0]), (t + (units - 1) * nat, tail_dirs[0])):
            if cap:
                r = covalent_radii[atomic_numbers[allsym[idx]]] + covalent_radii[atomic_numbers[cap]]
                P = np.vstack([P, P[idx] + r * u])
                allsym.append(cap)
        P -= P.mean(axis=0)
        span = P.max(axis=0) - P.min(axis=0)
        atoms = Atoms(allsym, P + (span + vacuum) / 2, cell=np.diag(span + vacuum), pbc=False)
        atoms.info["name"] = f"{name}-{units}mer"
        rep = check(atoms, conns)
        rep["density"] = rep["pore_diameter"] = None
        rep.update({"dimension": 0, "units": units * unit.per_cell, "repeat_length": round(float(np.linalg.norm(T[0])), 3),
                    "closure_error": round(max(err), 3)})
        rep["warnings"] = warnings + rep["warnings"]
        atoms.pbc = False
        return atoms, rep

    # periodic cell
    a = T[0]
    if dim == 1:
        span = pos.max(axis=0) - pos.min(axis=0)
        b = np.array([0, span[1] + vacuum, 0])
        c = np.array([0, 0, span[2] + vacuum])
    elif dim == 2:
        b = T[1]
        span = pos[:, 2].max() - pos[:, 2].min()
        c = np.array([0, 0, interlayer if interlayer else span + vacuum])
    else:
        b, c = T[1], T[2]
    cell = np.array([a, b, c])
    if np.linalg.det(cell) < 0:
        cell[2] = -cell[2] if dim < 3 else cell[2]
        if np.linalg.det(cell) < 0:
            raise BuildError("The three directions are left-handed; swap the [2*] and [3*] labels.")
    if abs(np.linalg.det(cell)) < 1.0:
        raise BuildError("The connection directions are nearly parallel, so they do not make a cell.")
    # centre the unit in the non-periodic directions
    centre = 0.5 * cell.sum(axis=0)
    off = centre - pos.mean(axis=0)
    if dim == 1:
        off[0] = -pos[:, 0].min() + 0.2
    pos = pos + off
    atoms = Atoms(syms, pos, cell=cell, pbc=True)
    conns = []
    for k, ((h, _), (t, _), _o) in enumerate(unit.pairs):
        img = np.zeros(3)
        img[k] = 1
        conns.append((t, h, img, blen[k]))
    if units > 1:
        rep_ = [units, 1, 1]
        sup = atoms.repeat(rep_)
        nconns = []
        for r in range(units):
            for (t, h, img, b) in conns:
                nconns.append((t + r * nat, h + ((r + 1) % units if img[0] else r) * nat, img, b))
        atoms, conns = sup, nconns
    atoms.wrap()
    atoms.info["name"] = name
    rep = check(atoms, conns)
    if dim < 3:  # vacuum around a chain or sheet makes these meaningless
        rep["density"] = rep["pore_diameter"] = None
    rep.update({"dimension": dim, "units": units * unit.per_cell,
                "repeat_length": round(float(np.linalg.norm(T[0])), 3), "closure_error": round(max(err), 3)})
    rep["warnings"] = warnings + rep["warnings"]
    return atoms, rep
