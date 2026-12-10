# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Conformer search and stereochemistry for molecules, built on RDKit.

Everything here works on an RDKit molecule with explicit hydrogens. A
molecule comes either from a SMILES string or from a 3D structure loaded in
Studio (bonds and bond orders are perceived from the geometry, so the atom
order stays the same as in the viewer).

Conformer search
    ETKDG v3 embedding (random, knowledge-based torsions) or a systematic
    grid over the rotatable bonds, then MMFF94/MMFF94s or UFF minimisation,
    an energy window, and duplicate removal by heavy-atom RMSD with symmetry
    (so swapping two equivalent atoms is not a new conformer). Conformers are
    kept per stereoisomer: each embedded geometry is checked against the
    stereoisomer it was meant to be, and energies and Boltzmann populations
    are computed inside each stereoisomer, because stereoisomers do not
    interconvert by rotation about bonds.

Stereochemistry
    Stereocentres and stereo double bonds with CIP labels (R/S, E/Z, and
    r/s for pseudo-asymmetric centres) from the new CIP labeller, flags for
    the ones that are not set, stereoisomer enumeration, the relation of
    each isomer to the loaded one (same, enantiomer, diastereomer), the
    mirror image and inversion of a single centre.
"""

from __future__ import annotations

import itertools
import math
import random

import numpy as np

#: Gas constant in kcal/(mol K).
R_KCAL = 0.0019872043
#: kcal/mol per hartree.
HARTREE_KCAL = 627.509474

MAX_ATOMS = 400
MAX_ISOMERS = 32
MAX_CONFORMERS = 2000


def _rd():
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem
    except ImportError as exc:  # pragma: no cover - rdkit is a dependency
        raise ValueError("RDKit is not installed: pip install rdkit") from exc
    RDLogger.DisableLog("rdApp.*")
    return Chem, AllChem


# ------------------------------------------------------------------ molecules


def from_smiles(smiles: str):
    """Molecule with explicit hydrogens from a SMILES string (no coordinates)."""
    Chem, _ = _rd()
    smiles = (smiles or "").strip()
    if not smiles:
        raise ValueError("Type a SMILES string first, for example CC(O)C(=O)O for lactic acid.")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Could not read the SMILES {smiles!r}. Check brackets, ring numbers and charges.")
    if len(mol.GetAtoms()) == 0:
        raise ValueError("The SMILES has no atoms.")
    mol = Chem.AddHs(mol)
    if mol.GetNumAtoms() > MAX_ATOMS:
        raise ValueError(f"{mol.GetNumAtoms()} atoms is more than the {MAX_ATOMS} this search is meant for.")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def from_structure(symbols: list[str], positions, charge: int = 0):
    """Molecule from a 3D structure, keeping the atom order.

    Bonds and bond orders are worked out from the geometry and the total
    charge (RDKit's xyz2mol), and the stereochemistry is read from 3D.
    """
    Chem, _ = _rd()
    from rdkit.Chem import rdDetermineBonds
    from rdkit.Geometry import Point3D

    pos = np.asarray(positions, float).reshape(-1, 3)
    if len(symbols) == 0:
        raise ValueError("Load or build a molecule first.")
    if len(symbols) > MAX_ATOMS:
        raise ValueError(f"{len(symbols)} atoms is more than the {MAX_ATOMS} this search is meant for.")
    rw = Chem.RWMol()
    for s in symbols:
        a = Chem.Atom(s)
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    conf = Chem.Conformer(len(symbols))
    for i, p in enumerate(pos):
        conf.SetAtomPosition(i, Point3D(*map(float, p)))
    rw.AddConformer(conf, assignId=True)
    mol = rw.GetMol()
    try:
        rdDetermineBonds.DetermineBonds(mol, charge=int(charge))
    except Exception as exc:
        try:
            rdDetermineBonds.DetermineConnectivity(mol)
            rdDetermineBonds.DetermineBondOrders(mol, charge=int(charge), allowChargedFragments=True)
        except Exception:
            raise ValueError(
                "Could not work out the bonds of this structure"
                f"{' with charge ' + str(charge) if charge else ''}. Check the total charge and that "
                "every hydrogen is there (Add hydrogens), or type a SMILES instead."
            ) from exc
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    return mol


def from_molblock(molblock: str, positions=None):
    Chem, _ = _rd()
    from rdkit.Geometry import Point3D

    mol = Chem.MolFromMolBlock(molblock, removeHs=False)
    if mol is None:
        raise ValueError("The molecule could not be read back; run the search again.")
    if positions is not None:
        pos = np.asarray(positions, float).reshape(-1, 3)
        if len(pos) != mol.GetNumAtoms():
            raise ValueError("The structure does not match the molecule of the search.")
        conf = mol.GetConformer()
        for i, p in enumerate(pos):
            conf.SetAtomPosition(i, Point3D(*map(float, p)))
        Chem.AssignStereochemistryFrom3D(mol)
    return mol


def to_molblock(mol, conf_id: int = -1) -> str:
    Chem, _ = _rd()
    return Chem.MolToMolBlock(mol, confId=conf_id)


def positions(mol, conf_id: int = -1) -> list[list[float]]:
    return np.round(mol.GetConformer(conf_id).GetPositions(), 5).tolist()


def symbols(mol) -> list[str]:
    return [a.GetSymbol() for a in mol.GetAtoms()]


def smiles(mol) -> str:
    Chem, _ = _rd()
    return Chem.MolToSmiles(Chem.RemoveHs(mol))


def formal_charge(mol) -> int:
    Chem, _ = _rd()
    return int(Chem.GetFormalCharge(mol))


def multiplicity(mol) -> int:
    n = sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
    return n + 1


# ------------------------------------------------------------------ stereochemistry


def _canonical(mol) -> str:
    Chem, _ = _rd()
    m = Chem.RemoveHs(mol)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    return Chem.MolToSmiles(m)


def mirror_mol(mol):
    """The enantiomer as a graph: every tetrahedral centre inverted (E/Z kept)."""
    Chem, _ = _rd()
    m = Chem.Mol(mol)
    for a in m.GetAtoms():
        t = a.GetChiralTag()
        if t == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
            a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        elif t == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
            a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    return m


def relation(ref, other) -> str:
    """How ``other`` relates to ``ref``: same, enantiomer or diastereomer."""
    a, b = _canonical(ref), _canonical(other)
    if a == b:
        return "same"
    if b == _canonical(mirror_mol(ref)):
        return "enantiomer"
    return "diastereomer"


def is_chiral(mol) -> bool:
    """True if the molecule (as specified) differs from its mirror image."""
    return _canonical(mol) != _canonical(mirror_mol(mol))


def stereo_elements(mol) -> list[dict]:
    """Stereocentres and stereo double bonds, with CIP labels where set."""
    Chem, _ = _rd()
    from rdkit.Chem import rdCIPLabeler

    m = Chem.Mol(mol)
    try:
        rdCIPLabeler.AssignCIPLabels(m)
    except Exception:
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    out = []
    for si in Chem.FindPotentialStereo(m):
        specified = str(si.specified) == "Specified"
        if si.type == Chem.StereoType.Atom_Tetrahedral:
            a = m.GetAtomWithIdx(si.centeredOn)
            label = a.GetProp("_CIPCode") if a.HasProp("_CIPCode") else ""
            out.append({
                "kind": "centre",
                "atoms": [si.centeredOn],
                "element": a.GetSymbol(),
                "name": f"{a.GetSymbol()}{si.centeredOn + 1}",
                "label": label if specified else "",
                "specified": specified,
                "neighbours": [n.GetIdx() for n in a.GetNeighbors()],
            })
        elif si.type == Chem.StereoType.Bond_Double:
            b = m.GetBondWithIdx(si.centeredOn)
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            label = b.GetProp("_CIPCode") if b.HasProp("_CIPCode") else ""
            if not label and specified:
                st = b.GetStereo()
                label = {Chem.BondStereo.STEREOE: "E", Chem.BondStereo.STEREOZ: "Z",
                         Chem.BondStereo.STEREOTRANS: "E", Chem.BondStereo.STEREOCIS: "Z"}.get(st, "")
            ai, aj = m.GetAtomWithIdx(i), m.GetAtomWithIdx(j)
            out.append({
                "kind": "double bond",
                "atoms": [i, j],
                "element": "",
                "name": f"{ai.GetSymbol()}{i + 1}={aj.GetSymbol()}{j + 1}",
                "label": label if specified else "",
                "specified": specified,
                "neighbours": [],
            })
        else:
            # atropisomers and other kinds: listed so the user knows they exist
            out.append({
                "kind": str(si.type).replace("_", " ").lower(),
                "atoms": [int(si.centeredOn)],
                "element": "", "name": f"#{si.centeredOn + 1}",
                "label": "", "specified": specified, "neighbours": [],
            })
    return out


def stereo_report(mol) -> dict:
    els = stereo_elements(mol)
    unassigned = [e for e in els if not e["specified"]]
    n_total = 2 ** len(els) if els else 1
    chiral = is_chiral(mol) if not unassigned else None
    descriptor = ", ".join(f"{e['name']} {e['label']}" for e in els if e["specified"] and e["label"])
    if not els:
        summary = "No stereocentres or stereo double bonds: this molecule has a single stereoisomer."
    elif unassigned:
        summary = (f"{len(unassigned)} of {len(els)} stereo element{'s' if len(els) != 1 else ''} "
                   "not set. The conformer search will look at each possible stereoisomer separately.")
    elif chiral:
        summary = "Chiral: this molecule is not the same as its mirror image."
    else:
        summary = "Achiral (meso or no chirality): the mirror image is the same molecule."
    return {
        "elements": els,
        "unassigned": len(unassigned),
        "chiral": chiral,
        "descriptor": descriptor,
        "smiles": smiles(mol),
        "max_isomers": n_total,
        "summary": summary,
    }


def enumerate_isomers(mol, every: bool = False, limit: int = MAX_ISOMERS) -> list:
    """Stereoisomers of ``mol`` (graphs, no coordinates).

    ``every=False`` only fills in the stereo elements that are not set;
    ``every=True`` gives all stereoisomers of the constitution.
    """
    Chem, _ = _rd()
    import warnings

    with warnings.catch_warnings():
        # the Python module works on every RDKit since 2019; newer ones say it is deprecated
        warnings.simplefilter("ignore", DeprecationWarning)
        from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

    base = Chem.Mol(mol)
    base.RemoveAllConformers()
    opts = StereoEnumerationOptions(onlyUnassigned=not every, unique=True, maxIsomers=0)
    seen, out = set(), []
    # enumerate on the molecule with its hydrogens, so the atom order (and so
    # the numbering in the viewer) stays the same for every isomer
    for iso in EnumerateStereoisomers(base, options=opts):
        key = _canonical(iso)
        if key in seen:
            continue
        seen.add(key)
        out.append(Chem.Mol(iso))
        if len(out) >= limit:
            break
    return out


def mirror_positions(pos) -> list[list[float]]:
    """Mirror image of a 3D structure (reflection through the yz plane)."""
    p = np.asarray(pos, float).reshape(-1, 3).copy()
    p[:, 0] *= -1.0
    return np.round(p, 6).tolist()


def invert_centre(mol, atom: int, seed: int = 7):
    """The diastereomer (or enantiomer) with one stereocentre inverted, in 3D.

    The new isomer is embedded, minimised and fitted onto the old structure
    so it appears in the same place.
    """
    Chem, AllChem = _rd()
    from rdkit.Chem import rdMolAlign

    m = Chem.Mol(mol)
    a = m.GetAtomWithIdx(int(atom))
    t = a.GetChiralTag()
    if t == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
        a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    elif t == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
        a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    else:
        raise ValueError(f"{a.GetSymbol()}{atom + 1} is not a set stereocentre.")
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    new = Chem.Mol(m)
    new.RemoveAllConformers()
    cids = _embed(new, 8, seed)
    if not cids:
        raise ValueError("Could not build the inverted structure in 3D (a ring may forbid it).")
    energies = _optimise(new, "MMFF94")
    best = min(range(len(cids)), key=lambda k: energies[k][1])
    out = Chem.Mol(new, confId=cids[best])
    heavy = [x.GetIdx() for x in out.GetAtoms() if x.GetAtomicNum() > 1]
    if mol.GetNumConformers():
        rdMolAlign.AlignMol(out, mol, atomMap=list(zip(heavy, heavy)))
    return out


def embed_one(mol, seed: int = 7, ff: str = "MMFF94", n: int = 6):
    """One minimised 3D structure (the lowest of ``n`` tries) for a molecule without coordinates."""
    Chem, _ = _rd()
    m = Chem.Mol(mol)
    m.RemoveAllConformers()
    cids = _embed(m, n, seed)
    if not cids:
        raise ValueError("RDKit could not build this molecule in 3D.")
    en = _optimise(m, ff)
    best = min(range(len(cids)), key=lambda k: en[k][1])
    return Chem.Mol(m, confId=cids[best])


# ------------------------------------------------------------------ embedding and force fields


def _embed(mol, n: int, seed: int) -> list[int]:
    _, AllChem = _rd()
    p = AllChem.ETKDGv3()
    p.randomSeed = int(seed)
    p.pruneRmsThresh = -1.0
    p.numThreads = 0
    p.enforceChirality = True
    p.useSmallRingTorsions = True
    p.useMacrocycleTorsions = True
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=int(n), params=p))
    if not cids:
        p.useRandomCoords = True
        p.maxIterations = 2000
        cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=int(n), params=p))
    return cids


def force_field_for(mol, ff: str) -> str:
    """The force field that will really be used (UFF if MMFF lacks parameters)."""
    _, AllChem = _rd()
    if ff.upper().startswith("MMFF") and not AllChem.MMFFHasAllMoleculeParams(mol):
        return "UFF"
    return "UFF" if ff.upper() == "UFF" else ("MMFF94s" if ff.lower() == "mmff94s" else "MMFF94")


def _optimise(mol, ff: str, max_iters: int = 2000) -> list[tuple[int, float]]:
    """Minimise every conformer in place; [(not_converged, energy kcal/mol)]."""
    _, AllChem = _rd()
    used = force_field_for(mol, ff)
    if used == "UFF":
        res = AllChem.UFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=max_iters)
    else:
        res = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=max_iters, mmffVariant=used)
    return [(int(a), float(b)) for a, b in res]


def _ff_object(mol, ff: str, conf_id: int = -1):
    _, AllChem = _rd()
    used = force_field_for(mol, ff)
    if used == "UFF":
        return AllChem.UFFGetMoleculeForceField(mol, confId=conf_id), used
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=used)
    return AllChem.MMFFGetMoleculeForceField(mol, props, confId=conf_id), used


def ff_energy(mol, ff: str, conf_id: int = -1) -> float:
    f, _ = _ff_object(mol, ff, conf_id)
    return float(f.CalcEnergy())


# ------------------------------------------------------------------ rotatable bonds


def rotatable_bonds(mol) -> list[dict]:
    """Single, non-ring bonds between two atoms that each carry another heavy atom.

    Terminal rotors such as CH3, OH and NH2 are left out (they only move
    hydrogens); amide C-N bonds are left out of systematic scans because
    their barrier is high, but are listed for the torsion scan.
    """
    Chem, _ = _rd()
    amide = Chem.MolFromSmarts("[CX3](=[OX1])-[NX3]")
    amide_bonds = {frozenset((a, b)) for a, _, b in mol.GetSubstructMatches(amide)}
    out = []
    for b in mol.GetBonds():
        if b.GetBondType() != Chem.BondType.SINGLE or b.IsInRing():
            continue
        j, k = b.GetBeginAtom(), b.GetEndAtom()
        if j.GetAtomicNum() == 1 or k.GetAtomicNum() == 1:
            continue
        hj = [n.GetIdx() for n in j.GetNeighbors() if n.GetIdx() != k.GetIdx() and n.GetAtomicNum() > 1]
        hk = [n.GetIdx() for n in k.GetNeighbors() if n.GetIdx() != j.GetIdx() and n.GetAtomicNum() > 1]
        if not hj or not hk:
            continue
        # a bond next to a triple bond (linear) has no torsion
        if any(x.GetBondType() == Chem.BondType.TRIPLE for x in j.GetBonds()) or any(
            x.GetBondType() == Chem.BondType.TRIPLE for x in k.GetBonds()
        ):
            continue
        i, l = min(hj), min(hk)
        sym = lambda a: mol.GetAtomWithIdx(a).GetSymbol()  # noqa: E731
        out.append({
            "atoms": [i, j.GetIdx(), k.GetIdx(), l],
            "bond": [j.GetIdx(), k.GetIdx()],
            "name": f"{sym(j.GetIdx())}{j.GetIdx() + 1}–{sym(k.GetIdx())}{k.GetIdx() + 1}",
            "amide": frozenset((j.GetIdx(), k.GetIdx())) in amide_bonds,
        })
    return out


def dihedral(pos, idx) -> float:
    p = np.asarray(pos, float)
    b0, b1, b2 = p[idx[0]] - p[idx[1]], p[idx[2]] - p[idx[1]], p[idx[3]] - p[idx[2]]
    b1n = b1 / (np.linalg.norm(b1) or 1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    x = np.dot(v, w)
    y = np.dot(np.cross(b1n, v), w)
    return float(np.degrees(np.arctan2(y, x)))


# ------------------------------------------------------------------ Boltzmann


def boltzmann(rel_kcal, temperature: float = 298.15) -> list[float]:
    """Populations from relative energies (kcal/mol) at a temperature (K)."""
    e = np.asarray(rel_kcal, float)
    if e.size == 0:
        return []
    t = max(float(temperature), 1e-6)
    w = np.exp(-(e - e.min()) / (R_KCAL * t))
    return (w / w.sum()).tolist()


# ------------------------------------------------------------------ the search


def auto_count(n_rot: int) -> int:
    """Conformers to embed, after the usual rule of thumb (Ebejer et al. 2012)."""
    if n_rot <= 3:
        return 60
    if n_rot <= 7:
        return 150
    if n_rot <= 12:
        return 300
    return 600


def _systematic(mol, n_max: int, step: float, seed: int) -> tuple[list[int], str]:
    """Start structures on a grid of torsion angles over the rotatable bonds."""
    from rdkit.Chem import rdMolTransforms

    rot = [r for r in rotatable_bonds(mol) if not r["amide"]]
    start = _embed(mol, 4, seed)
    if not start:
        return [], ""
    _optimise(mol, "MMFF94")
    base_id = start[0]
    base = mol.GetConformer(base_id)
    values = list(np.arange(0.0, 360.0, step))
    n_grid = len(values) ** len(rot) if rot else 1
    note = ""
    if not rot:
        combos = [()]
        note = "No rotatable bonds: the ring and bond shapes come from ETKDG alone."
    elif n_grid <= n_max:
        combos = list(itertools.product(values, repeat=len(rot)))
    else:
        rng = random.Random(seed)
        combos = list({tuple(rng.choice(values) for _ in rot) for _ in range(n_max * 2)})[:n_max]
        note = (f"The full grid has {n_grid:,} points; {len(combos):,} of them were picked at random. "
                "Use a coarser step or the ETKDG search for a molecule this flexible.")
    from rdkit import Chem

    ids = []
    for combo in combos:
        c = Chem.Conformer(base)
        for r, ang in zip(rot, combo):
            try:
                rdMolTransforms.SetDihedralDeg(c, *r["atoms"], float(ang))
            except Exception:
                pass
        ids.append(mol.AddConformer(c, assignId=True))
    for cid in start:
        mol.RemoveConformer(cid)
    return [c.GetId() for c in mol.GetConformers()], note


def _rmsd_mol(mol, polar_h: bool = True):
    """Copy of ``mol`` (with its conformers) holding the atoms the RMSD is taken over.

    Heavy atoms always; with ``polar_h`` also hydrogens on N, O and S, whose
    orientation decides hydrogen bonds. Hydrogens on carbon follow the heavy
    atoms and are left out, as is usual.
    """
    Chem, _ = _rd()
    rw = Chem.RWMol(mol)
    drop = []
    for a in rw.GetAtoms():
        if a.GetAtomicNum() != 1:
            continue
        nb = [n.GetAtomicNum() for n in a.GetNeighbors()]
        if polar_h and nb and nb[0] in (7, 8, 16):
            continue
        drop.append(a.GetIdx())
    for i in sorted(drop, reverse=True):
        rw.RemoveAtom(i)
    m = rw.GetMol()
    try:
        m.UpdatePropertyCache(strict=False)
    except Exception:
        pass
    return m


def _best_rms(m, a: int, b: int) -> float:
    from rdkit.Chem import rdMolAlign

    try:
        return float(rdMolAlign.GetBestRMS(m, m, a, b, maxMatches=2000))
    except Exception:
        return float(rdMolAlign.AlignMol(m, m, a, b))


def _prune(mol, order: list[int], energies: dict[int, float], rms: float, max_keep: int,
           polar_h: bool = True) -> tuple[list[int], dict[int, int]]:
    """Greedy duplicate removal by RMSD with symmetry, lowest energy first.

    Returns the kept conformer ids and, for each dropped one, the kept
    conformer it duplicates.
    """
    m = _rmsd_mol(mol, polar_h)
    kept: list[int] = []
    dup_of: dict[int, int] = {}
    for cid in order:
        hit = None
        for k in kept:
            if abs(energies[cid] - energies[k]) > 2.5:
                # far apart in energy: different minima (an RMSD check would agree)
                continue
            if _best_rms(m, cid, k) < rms:
                hit = k
                break
        if hit is None:
            if len(kept) >= max_keep:
                continue
            kept.append(cid)
        else:
            dup_of[cid] = hit
    return kept, dup_of


def search(mol, *, method: str = "etkdg", n_conf: int | None = None, ff: str = "MMFF94",
           rms: float = 0.5, window: float = 10.0, temperature: float = 298.15,
           seed: int = 42, max_keep: int = 100, step: float = 120.0,
           stereo: str = "unset", include_input: bool = True, polar_h: bool = True) -> dict:
    """Conformer search, grouped by stereoisomer.

    ``stereo``: ``"as-is"`` searches the molecule as loaded (stereo elements
    that are not set are filled in each possible way), ``"all"`` searches
    every stereoisomer of the constitution.
    """
    Chem, _ = _rd()
    from rdkit.Chem import rdMolAlign
    from rdkit.Chem import rdMolDescriptors

    if mol.GetNumAtoms() > MAX_ATOMS:
        raise ValueError(f"{mol.GetNumAtoms()} atoms is more than the {MAX_ATOMS} this search is meant for.")
    if len(Chem.GetMolFrags(mol)) > 1:
        raise ValueError("The structure has more than one molecule. Search one molecule at a time "
                         "(delete the others, or check that every bond is there).")
    has_input = mol.GetNumConformers() > 0
    input_key = _canonical(mol)
    input_unset = any(not e["specified"] for e in stereo_elements(mol))
    every = stereo == "all"
    isomers = enumerate_isomers(mol, every=every)
    if not isomers:
        isomers = [Chem.Mol(mol)]
    notes = []
    if len(isomers) > 1:
        notes.append(f"{len(isomers)} stereoisomers, each searched on its own.")
    n_rot = rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol))
    n = int(n_conf) if n_conf else auto_count(n_rot)
    n = max(1, min(n, MAX_CONFORMERS))

    groups, conformers = [], []
    ref_heavy = None
    for gi, iso in enumerate(isomers):
        key = _canonical(iso)
        work = Chem.Mol(iso)
        work.RemoveAllConformers()
        sys_note = ""
        if method == "systematic":
            cids, sys_note = _systematic(work, n, step, seed + gi)
        else:
            cids = _embed(work, n, seed + gi)
        from_input = None
        if include_input and has_input and key == input_key:
            c = Chem.Conformer(mol.GetConformer())
            from_input = work.AddConformer(c, assignId=True)
            cids = list(cids) + [from_input]
        if sys_note:
            notes.append(sys_note)
        if not cids:
            notes.append(f"Isomer {gi + 1} ({smiles(iso)}) could not be built in 3D and was skipped.")
            continue
        res = _optimise(work, ff)
        used_ff = force_field_for(work, ff)
        ids = [c.GetId() for c in work.GetConformers()]
        energies = {cid: res[k][1] for k, cid in enumerate(ids)}
        unconverged = {cid for k, cid in enumerate(ids) if res[k][0]}
        # drop geometries whose stereo drifted away from the isomer they belong to
        bad = []
        for cid in ids:
            probe = Chem.Mol(work, confId=cid)
            Chem.AssignStereochemistryFrom3D(probe)
            if _canonical(probe) != key:
                bad.append(cid)
        for cid in bad:
            energies.pop(cid, None)
        if bad:
            notes.append(f"Isomer {gi + 1}: {len(bad)} geometr{'y' if len(bad) == 1 else 'ies'} changed "
                         "stereochemistry while minimising and were left out.")
        if not energies:
            continue
        e_min = min(energies.values())
        order = sorted((c for c in energies if energies[c] - e_min <= window), key=lambda c: energies[c])
        kept, dup_of = _prune(work, order, energies, rms, max_keep, polar_h)
        input_match = dup_of.get(from_input, from_input) if from_input is not None else None
        # align every kept conformer onto the lowest, by heavy atoms
        heavy_idx = [a.GetIdx() for a in work.GetAtoms() if a.GetAtomicNum() > 1]
        if len(heavy_idx) < 3:
            heavy_idx = list(range(work.GetNumAtoms()))
        best = kept[0]
        for cid in kept[1:]:
            rdMolAlign.AlignMol(work, work, prbCid=cid, refCid=best, atomMap=list(zip(heavy_idx, heavy_idx)))
        if ref_heavy is None:
            ref_heavy = (work, best)
        else:
            # put later isomers in the same frame as the first one
            for cid in kept:
                try:
                    rdMolAlign.AlignMol(work, ref_heavy[0], prbCid=cid, refCid=ref_heavy[1],
                                        atomMap=list(zip(heavy_idx, heavy_idx)))
                except Exception:
                    pass
        rel = [energies[c] - e_min for c in kept]
        pops = boltzmann(rel, temperature)
        rms_mol = _rmsd_mol(work, polar_h)
        rot = rotatable_bonds(work)
        report = stereo_report(Chem.Mol(work, confId=best))
        rel_to_input = relation(mol, iso) if not input_unset else "one of the possible isomers"
        group = {
            "index": gi,
            "smiles": smiles(iso),
            "descriptor": report["descriptor"] or "no stereo labels",
            "elements": report["elements"],
            "relation": rel_to_input,
            "chiral": is_chiral(iso),
            "force_field": used_ff,
            "embedded": len(ids),
            "within_window": len(order),
            "kept": len(kept),
            "e_min": e_min,
            "molblock": to_molblock(work, best),
            "rotors": rot,
        }
        groups.append(group)
        for k, cid in enumerate(kept):
            try:
                r_best = 0.0 if cid == best else _best_rms(rms_mol, cid, best)
            except Exception:
                r_best = float("nan")
            pos = positions(work, cid)
            conformers.append({
                "isomer": gi,
                "rank": k + 1,
                "energy": round(energies[cid], 4),
                "rel": round(rel[k], 4),
                "population": pops[k],
                "rmsd": round(r_best, 3),
                "converged": cid not in unconverged,
                "from_input": cid == input_match,
                "positions": pos,
                "torsions": [round(dihedral(pos, r["atoms"]), 1) for r in rot],
            })
    if not conformers:
        raise ValueError("No conformer could be built. " + " ".join(notes))

    # energies across stereoisomers (diastereomers are comparable, enantiomers equal)
    e_all = min(g["e_min"] for g in groups)
    for g in groups:
        g["rel_isomer"] = round(g["e_min"] - e_all, 4)
    # name conformers: isomer letter (when there are several) and rank
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdef"
    for g in groups:
        g["letter"] = letters[g["index"]] if len(groups) > 1 else ""
    for c in conformers:
        g = next(x for x in groups if x["index"] == c["isomer"])
        c["id"] = f"conf_{g['letter']}{c['rank']:02d}" if g["letter"] else f"conf_{c['rank']:02d}"
        c["rel_all"] = round(c["energy"] - e_all, 4)
    if groups and groups[0]["force_field"] == "UFF" and ff.upper().startswith("MMFF"):
        notes.append("MMFF94 has no parameters for some atoms here, so UFF was used.")
    return {
        "symbols": symbols(mol),
        "groups": groups,
        "conformers": conformers,
        "temperature": temperature,
        "settings": {"method": method, "n_conf": n, "ff": ff, "rms": rms, "window": window,
                     "seed": seed, "step": step, "stereo": stereo, "rotatable": n_rot,
                     "polar_h": polar_h},
        "notes": notes,
    }


# ------------------------------------------------------------------ torsion scan


def torsion_scan(mol, atoms: list[int], step: float = 15.0, ff: str = "MMFF94",
                 relax: bool = True) -> dict:
    """Energy along one dihedral, the rest of the molecule relaxed (or rigid)."""
    Chem, AllChem = _rd()
    from rdkit.Chem import rdMolTransforms

    if len(atoms) != 4:
        raise ValueError("A torsion needs four atoms.")
    i, j, k, l = map(int, atoms)
    bond = mol.GetBondBetweenAtoms(j, k)
    if bond is None:
        raise ValueError("The middle two atoms of the torsion must be bonded.")
    if bond.IsInRing():
        raise ValueError("That bond is in a ring; ring bonds cannot be turned freely.")
    work = Chem.Mol(mol)
    start = dihedral(positions(work), [i, j, k, l])
    n = max(2, int(round(360.0 / float(step))))
    step = 360.0 / n
    used = force_field_for(work, ff)

    def point(conf, ang):
        """Set the dihedral on a copy of ``conf``, relax the rest, return (energy, conformer)."""
        work.RemoveAllConformers()
        cid = work.AddConformer(Chem.Conformer(conf), assignId=True)
        rdMolTransforms.SetDihedralDeg(work.GetConformer(cid), i, j, k, l, float(ang))
        if relax:
            f, _ = _ff_object(work, ff, cid)
            if used == "UFF":
                f.UFFAddTorsionConstraint(i, j, k, l, False, float(ang), float(ang), 1.0e4)
            else:
                f.MMFFAddTorsionConstraint(i, j, k, l, False, float(ang), float(ang), 1.0e4)
            f.Initialize()
            f.Minimize(maxIts=2000)
        return ff_energy(work, ff, cid), Chem.Conformer(work.GetConformer(cid))

    # Each angle is reached three ways: from the starting structure, and step
    # by step from the point before, once each way round. The lowest of the
    # three is kept, which removes most of the jumps that come from the rest
    # of the molecule being stuck in another valley.
    best: dict[int, tuple[float, object]] = {}
    base = Chem.Conformer(work.GetConformer())
    for m in range(n):
        best[m] = point(base, start + m * step)
    for sign in (1, -1):
        conf = Chem.Conformer(work.GetConformer())
        for m in range(n):
            idx = (sign * m) % n
            e, conf = point(conf, start + sign * m * step)
            if idx not in best or e < best[idx][0]:
                best[idx] = (e, conf)
    out = []
    for idx in range(n):
        e, conf = best[idx]
        work.RemoveAllConformers()
        cid = work.AddConformer(conf, assignId=True)
        pos = positions(work, cid)
        out.append({"angle": round(dihedral(pos, [i, j, k, l]), 2), "energy": e, "positions": pos})
    out.sort(key=lambda p: p["angle"])
    e0 = min(p["energy"] for p in out)
    for p in out:
        p["rel"] = round(p["energy"] - e0, 4)
    lo = min(out, key=lambda p: p["rel"])
    barrier = max(p["rel"] for p in out)
    return {"atoms": [i, j, k, l], "force_field": used, "relaxed": relax, "points": out,
            "minimum": lo["angle"], "barrier": round(barrier, 3)}


# ------------------------------------------------------------------ QM energies read back


def read_qm_energy(text: str) -> dict:
    """Final electronic energy and, if there was a frequency job, the Gibbs energy (hartree)."""
    import re

    e = g = None
    prog = None
    if "O   R   C   A" in text or "* O R C A *" in text:
        prog = "ORCA"
        for m in re.finditer(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text):
            e = float(m.group(1))
        for m in re.finditer(r"Final Gibbs free energy\s+\.+\s+(-?\d+\.\d+)", text):
            g = float(m.group(1))
        ok = "ORCA TERMINATED NORMALLY" in text
        if "GEOMETRY OPTIMIZATION" in text and "THE OPTIMIZATION HAS CONVERGED" not in text:
            ok = False
        imag = len(re.findall(r"\*\*\*imaginary mode\*\*\*", text))
    elif "Gaussian, Inc." in text or "Entering Gaussian System" in text:
        prog = "Gaussian"
        for m in re.finditer(r"SCF Done:\s+E\([^)]*\)\s+=\s+(-?\d+\.\d+)", text):
            e = float(m.group(1))
        for m in re.finditer(r"Sum of electronic and thermal Free Energies=\s+(-?\d+\.\d+)", text):
            g = float(m.group(1))
        ok = text.rstrip().splitlines()[-1].lstrip().startswith("Normal termination") if text.strip() else False
        imag = 0
        m = re.search(r"\*\*\*\*\*\s+(\d+)\s+imaginary frequencies", text)
        if m:
            imag = int(m.group(1))
    else:
        raise ValueError("Not an ORCA or Gaussian output.")
    if e is None:
        raise ValueError(f"No final energy in this {prog} output.")
    return {"program": prog, "energy": e, "gibbs": g, "ok": ok, "imaginary": imag}
