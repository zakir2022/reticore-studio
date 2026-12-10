# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Reticular builder: periodic COFs and MOFs from a node, a linker and a net.

A *building block* is a molecule (or cluster) with connection points. Each
connection point is an anchor atom plus the direction in which it bonds to
the next block, and the order of that bond (1 or 2). Blocks come from the
bundled library (``data/builder_blocks.json`` for organic blocks embedded
from SMILES, and the metal clusters built in code below), from a SMILES
string with ``[*]`` marking the connection points, or from a structure the
user drew, with selected atoms standing in for the connection points.

A *net* is a periodic graph with an ideal embedding (vertex positions and
cell vectors, all edges of equal length), taken from the RCSR definitions:
sql, hcb, kgm, hxl (2D) and dia, pcu, fcu, srs (3D).

Assembly follows the usual top-down recipe (as in PORMAKE or pyCOFBuilder,
written here from scratch): scale the net so one edge fits a node, a linker
and a node; rotate every node onto its vertex so that its connection points
line up with the vertex's edges; put a linker on every edge, turned about
the edge so its connection bonds line up with the nodes' and nothing
overlaps; for 2D nets, stack the layers (AA, AB, ABC, serrated, inclined).
The result is a periodic cell with its bonds checked, ready for the
Calculation tab, where a DFT relaxation finishes the job.
"""

from __future__ import annotations

import itertools
import json
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.data import atomic_masses, atomic_numbers, covalent_radii, vdw_radii
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree

DATA = Path(__file__).parent / "data" / "builder_blocks.json"


class BuildError(ValueError):
    """A build request that cannot be satisfied; the message is for the user."""


# ====================================================================== blocks


@dataclass
class Block:
    """A building block: atoms plus connection points.

    ``conns`` holds one dict per connection point: ``anchor`` (atom index),
    ``dir`` (unit vector from the anchor towards the partner) and ``order``
    (bond order of the connection, 1 or 2).
    """

    key: str
    label: str
    symbols: list[str]
    positions: np.ndarray
    conns: list[dict]
    kind: str = "organic"          # organic | sbu
    note: str = ""
    metal: str | None = None       # element that may be swapped (SBUs)
    metals: list[str] = field(default_factory=list)

    @property
    def n(self) -> int:
        return len(self.conns)

    def copy(self) -> "Block":
        return Block(self.key, self.label, list(self.symbols), self.positions.copy(),
                     [dict(c, dir=np.array(c["dir"], float)) for c in self.conns],
                     self.kind, self.note, self.metal, list(self.metals))

    def with_metal(self, metal: str | None) -> "Block":
        if not metal or not self.metal or metal == self.metal:
            return self
        if metal not in atomic_numbers:
            raise BuildError(f"{metal} is not an element.")
        b = self.copy()
        b.symbols = [metal if s == self.metal else s for s in b.symbols]
        b.label = self.label.replace(self.metal, metal)
        b.metal = metal
        return b

    def anchor_pos(self, k: int) -> np.ndarray:
        return self.positions[self.conns[k]["anchor"]]

    def points(self, half: list[float] | float = 0.7) -> np.ndarray:
        """Connection points: halfway along each connection bond."""
        half = np.broadcast_to(np.asarray(half, float), (self.n,))
        return np.array([self.anchor_pos(k) + half[k] * np.asarray(c["dir"]) for k, c in enumerate(self.conns)])

    def anchor_normal(self, k: int) -> np.ndarray | None:
        """Normal of the plane through a connection's anchor, its neighbours
        and its bond direction (the plane of a carboxylate, an imine or an
        aromatic ring), or None when the anchor has no clear plane."""
        a = self.conns[k]["anchor"]
        p = self.positions
        d = np.linalg.norm(p - p[a], axis=1)
        z = [atomic_numbers[s] for s in self.symbols]
        nb = [i for i in range(len(p)) if i != a and d[i] < 1.2 * (covalent_radii[z[i]] + covalent_radii[z[a]])]
        vecs = [p[i] - p[a] for i in nb] + [np.asarray(self.conns[k]["dir"])]
        if len(vecs) < 2:
            return None
        u = np.array(vecs)
        u = u / np.linalg.norm(u, axis=1)[:, None]
        n = np.cross(u[0], u[1])
        if np.linalg.norm(n) < 0.2:
            return None
        return n / np.linalg.norm(n)

    def to_json(self) -> dict:
        return {
            "key": self.key, "label": self.label, "kind": self.kind, "note": self.note,
            "connectivity": self.n, "metal": self.metal, "metals": self.metals,
            "anchors": sorted({self.symbols[c["anchor"]] for c in self.conns}),
            "linkages": [k for k, (_l, keys) in LINKAGES.items() if self.key in keys],
            "orders": sorted({int(c["order"]) for c in self.conns}),
            "formula": Atoms(self.symbols).get_chemical_formula(),
        }


def _block_from_record(rec: dict) -> Block:
    return Block(
        key=rec["key"], label=rec["label"], symbols=rec["symbols"],
        positions=np.asarray(rec["positions"], float),
        conns=[{"anchor": c["anchor"], "dir": np.asarray(c["dir"], float), "order": c["order"]} for c in rec["conns"]],
        kind=rec.get("kind", "organic"), note=rec.get("note", ""),
    )


# ---------------------------------------------------------------- metal SBUs
#
# Metal clusters are built from their textbook geometry, with the
# carboxylate carbon as the anchor and the linker bond pointing outwards.

def _carboxylate(c_pos: np.ndarray, out: np.ndarray, inplane: np.ndarray, co: float = 1.26, oco: float = 125.0):
    """Positions of O, O for a carboxylate whose carbon is at ``c_pos``,
    whose C-R bond points along ``out`` and whose plane contains ``inplane``."""
    out = out / np.linalg.norm(out)
    w = inplane - np.dot(inplane, out) * out
    w /= np.linalg.norm(w)
    half = np.radians(oco / 2)
    return [c_pos - co * np.cos(half) * out + s * co * np.sin(half) * w for s in (1, -1)]


def _sbu_zn4o(metal: str = "Zn") -> Block:
    """M4O(CO2)6, the octahedral 6-c node of MOF-5 / IRMOF-n."""
    r_m, c_dist = 1.12, 3.59
    sym, pos = ["O"], [np.zeros(3)]
    for s in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]:
        sym.append(metal)
        pos.append(r_m * np.array(s, float))
    conns = []
    for axis in range(3):
        for sign in (1, -1):
            out = np.zeros(3)
            out[axis] = sign
            # the two metals on this face lie along +/-(e_j + e_k) or (e_j - e_k)
            m = [p for p in pos[1:] if np.sign(p[axis]) == sign]
            w = m[0] - m[1]
            c = c_dist * out
            sym.append("C")
            pos.append(c)
            conns.append({"anchor": len(pos) - 1, "dir": out.copy(), "order": 1})
            for o in _carboxylate(c, out, w):
                sym.append("O")
                pos.append(o)
    return Block("zn4o", f"{metal}4O(CO2)6 octahedron (MOF-5)", sym, np.array(pos), conns, "sbu",
                 "6-c octahedral cluster of MOF-5 and the IRMOF series; use with pcu.", metal, ["Zn", "Co", "Cd", "Be"])


def _sbu_paddlewheel(metal: str = "Cu") -> Block:
    """M2(CO2)4 paddlewheel, square 4-c (HKUST-1, Cu-BDC sheets, DMOF)."""
    zm, c_dist = 1.315, 2.52
    sym, pos = [metal, metal], [np.array([0, 0, zm]), np.array([0, 0, -zm])]
    conns = []
    for ang in (0, 90, 180, 270):
        t = np.radians(ang)
        out = np.array([np.cos(t), np.sin(t), 0.0])
        c = c_dist * out
        sym.append("C")
        pos.append(c)
        conns.append({"anchor": len(pos) - 1, "dir": out, "order": 1})
        for o in _carboxylate(c, out, np.array([0, 0, 1.0])):
            sym.append("O")
            pos.append(o)
    return Block("paddlewheel", f"{metal}2(CO2)4 paddlewheel", sym, np.array(pos), conns, "sbu",
                 "Square 4-c paddlewheel with open metal sites; use with sql (2D sheets) or as the square node of other nets.",
                 metal, ["Cu", "Zn", "Co", "Ni", "Fe", "Mo", "Ru"])


def _sbu_zr6(metal: str = "Zr") -> Block:
    """M6O4(OH)4(CO2)12, the 12-c cuboctahedral node of UiO-66."""
    d, s3, c_dist = 2.48, 1.243, 4.46
    sym, pos = [], []
    for axis in range(3):
        for sign in (1, -1):
            v = np.zeros(3)
            v[axis] = sign * d
            sym.append(metal)
            pos.append(v)
    for sx, sy, sz in itertools.product((1, -1), repeat=3):
        v = s3 * np.array([sx, sy, sz], float)
        sym.append("O")
        pos.append(v)
        if sx * sy * sz < 0:  # alternate mu3-O and mu3-OH
            sym.append("H")
            pos.append(v + 0.97 * v / np.linalg.norm(v))
    conns = []
    for i, j in itertools.combinations(range(3), 2):
        for si, sj in itertools.product((1, -1), repeat=2):
            out = np.zeros(3)
            out[i], out[j] = si, sj
            out /= np.linalg.norm(out)
            w = np.zeros(3)
            w[i], w[j] = si, -sj
            c = c_dist * out
            sym.append("C")
            pos.append(c)
            conns.append({"anchor": len(pos) - 1, "dir": out, "order": 1})
            for o in _carboxylate(c, out, w):
                sym.append("O")
                pos.append(o)
    return Block("zr6", f"{metal}6O4(OH)4(CO2)12 (UiO-66)", sym, np.array(pos), conns, "sbu",
                 "12-c cuboctahedral cluster of UiO-66, UiO-67 and relatives; use with fcu.", metal, ["Zr", "Hf", "Ce", "Th"])


SBUS = {"zn4o": _sbu_zn4o, "paddlewheel": _sbu_paddlewheel, "zr6": _sbu_zr6}


# ---------------------------------------------------------------- organic library
#
# SMILES with [*] at each connection point, written as the fragment that is
# left after the linking reaction: an amine becomes "N=[*]" and an aldehyde
# "C=[*]" (imine C=N), a boronic acid becomes the boron of a boroxine or a
# boronate ester, and a carboxylic acid becomes the bare ring carbon (the
# carboxylate belongs to the metal cluster).

ORGANIC = {
    # 3-connected
    "tapb": ("TAPB, tris(4-aminophenyl)benzene (amine)", "[*]=Nc1ccc(cc1)-c1cc(cc(c1)-c1ccc(N=[*])cc1)-c1ccc(N=[*])cc1",
             "Imine COF node: pair it with an aldehyde linker such as PDA-CHO."),
    "tfb": ("TFB, 1,3,5-triformylbenzene (aldehyde)", "[*]=Cc1cc(C=[*])cc(C=[*])c1",
            "Imine COF node: pair it with an amine linker or connect it straight to TAPB on hcb."),
    "tfpb": ("TFPB, tris(4-formylphenyl)benzene (aldehyde)", "[*]=Cc1ccc(cc1)-c1cc(cc(c1)-c1ccc(C=[*])cc1)-c1ccc(C=[*])cc1",
             "Aldehyde version of TAPB."),
    "tapa": ("TAPA, tris(4-aminophenyl)amine (amine)", "[*]=Nc1ccc(cc1)N(c1ccc(N=[*])cc1)c1ccc(N=[*])cc1",
             "Propeller-shaped amine node."),
    "boroxine": ("Boroxine B3O3 (COF-1)", "[*]B1OB([*])OB([*])O1",
                 "Self-condensed boronic acid ring; with the phenylene linker this is COF-1."),
    "hhtp": ("HHTP-boronate, triphenylene with three dioxaborole rings (COF-5)",
             "[*]B1Oc2cc3c(cc2O1)c1cc2OB([*])Oc2cc1c1cc2OB([*])Oc2cc31",
             "Boronate ester node; with phenylene this is COF-5."),
    "btc": ("Benzene-1,3,5-triyl (BTC core)", "[*]c1cc([*])cc([*])c1",
            "Tritopic core that bonds to carboxylate carbons of a metal cluster."),
    "triazine": ("Triphenyltriazine (TAPT core, amine)", "[*]=Nc1ccc(cc1)-c1nc(nc(n1)-c1ccc(N=[*])cc1)-c1ccc(N=[*])cc1",
                 "Triazine amine node (TAPT)."),
    "tp": ("Tp, triformylphloroglucinol (β-ketoenamine, keto form)", "O=C1C(=C[*])C(=O)C(=C[*])C(=O)C1=C[*]",
           "β-Ketoenamine node of TpPa-1: pair it with an amine linker written as N[*] (enamine N-H)."),
    "triazine_core": ("1,3,5-Triazine-2,4,6-triyl (CTF)", "[*]c1nc([*])nc([*])n1",
                      "Covalent triazine framework node: with phenylene this is CTF-1."),
    # 4-connected, square
    "tapp": ("TAPP, tetra(4-aminophenyl)porphyrin (amine)",
             "[*]=Nc1ccc(cc1)-c1c2ccc(n2)c(-c2ccc(N=[*])cc2)c2ccc([nH]2)c(-c2ccc(N=[*])cc2)c2ccc(n2)c(-c2ccc(N=[*])cc2)c2ccc1[nH]2",
             "Free-base porphyrin node of COF-366; place a metal in the N4 pocket afterwards in the Sites tab."),
    "tfpp": ("TFPP, tetra(4-formylphenyl)porphyrin (aldehyde)",
             "[*]=Cc1ccc(cc1)-c1c2ccc(n2)c(-c2ccc(C=[*])cc2)c2ccc([nH]2)c(-c2ccc(C=[*])cc2)c2ccc(n2)c(-c2ccc(C=[*])cc2)c2ccc1[nH]2",
             "Aldehyde version of TAPP."),
    "tfpy": ("TFPPy, tetra(4-formylphenyl)pyrene (aldehyde)",
             "[*]=Cc1ccc(cc1)-c1cc(-c2ccc(C=[*])cc2)c2ccc3c(-c4ccc(C=[*])cc4)cc(-c4ccc(C=[*])cc4)c4ccc1c2c34",
             "Pyrene node for sql and kgm COFs."),
    "etta": ("ETTA, tetra(4-aminophenyl)ethylene (amine)",
             "[*]=Nc1ccc(cc1)C(c1ccc(N=[*])cc1)=C(c1ccc(N=[*])cc1)c1ccc(N=[*])cc1",
             "Tetraphenylethylene node, typical for kgm COFs."),
    # 4-connected, tetrahedral
    "tam": ("TAM, tetrakis(4-aminophenyl)methane (amine)", "[*]=Nc1ccc(cc1)C(c1ccc(N=[*])cc1)(c1ccc(N=[*])cc1)c1ccc(N=[*])cc1",
            "Tetrahedral node of COF-300 (dia)."),
    "tfpm": ("TFPM, tetrakis(4-formylphenyl)methane (aldehyde)", "[*]=Cc1ccc(cc1)C(c1ccc(C=[*])cc1)(c1ccc(C=[*])cc1)c1ccc(C=[*])cc1",
             "Aldehyde version of TAM."),
    "adamantane": ("1,3,5,7-Adamantane-tetrayl", "[*]C12CC3(CC(C1)(CC(C3)(C2)[*])[*])[*]",
                   "Small rigid tetrahedral core."),
    # 2-connected linkers
    "pda_cho": ("PDA-CHO, terephthalaldehyde (aldehyde)", "[*]=Cc1ccc(C=[*])cc1", "The classic aldehyde linker."),
    "pda_nh2": ("PDA, p-phenylenediamine (amine)", "[*]=Nc1ccc(N=[*])cc1", "The classic amine linker."),
    "bpda_cho": ("Biphenyl-4,4'-dicarbaldehyde (aldehyde)", "[*]=Cc1ccc(cc1)-c1ccc(C=[*])cc1", "Longer aldehyde linker."),
    "bzd": ("Benzidine (amine)", "[*]=Nc1ccc(cc1)-c1ccc(N=[*])cc1", "Longer amine linker."),
    "dhta": ("DHTA, 2,5-dihydroxyterephthalaldehyde (aldehyde)", "[*]=Cc1cc(O)c(C=[*])cc1O",
             "Aldehyde linker with OH groups that lock the imine by hydrogen bonds."),
    "dhzd": ("Terephthalohydrazide (hydrazone)", "[*]=NNC(=O)c1ccc(cc1)C(=O)NN=[*]",
             "Hydrazone linker: pair it with an aldehyde node (TFB, TFPB)."),
    "deth": ("DETH, 2,5-diethoxyterephthalohydrazide (hydrazone, COF-42)", "[*]=NNC(=O)c1cc(OCC)c(cc1OCC)C(=O)NN=[*]",
             "The hydrazide of COF-42 and COF-43."),
    "hydrazine": ("Hydrazine N-N (azine)", "[*]=NN=[*]", "Azine linker: with TFB this is ACOF-1."),
    "pda_enamine": ("PDA, p-phenylenediamine (β-ketoenamine)", "[*]Nc1ccc(N[*])cc1",
                    "Amine linker in the enamine form, for Tp (TpPa-1)."),
    "bzd_enamine": ("Benzidine (β-ketoenamine)", "[*]Nc1ccc(cc1)-c1ccc(N[*])cc1", "Longer enamine linker (TpBD)."),
    "phenylene": ("1,4-Phenylene (BDC / BDBA)", "[*]c1ccc([*])cc1",
                  "Bonds through ring carbons: the BDC linker of MOF-5 and UiO-66, or BDBA in boronate COFs."),
    "phenylene_nh2": ("2-Amino-1,4-phenylene (NH2-BDC)", "[*]c1ccc([*])c(N)c1", "UiO-66-NH2 and IRMOF-3."),
    "biphenylene": ("4,4'-Biphenylene (BPDC)", "[*]c1ccc(cc1)-c1ccc([*])cc1", "IRMOF-10 and UiO-67."),
    "naphthalene": ("2,6-Naphthylene (NDC)", "[*]c1ccc2cc([*])ccc2c1", "IRMOF-8."),
    "ethynylene": ("Ethynylene (acetylenedicarboxylate core)", "[*]C#C[*]", "Very short linear linker."),
    "pyrazine": ("Pyrazine-2,5-diyl", "[*]c1cnc([*])cn1", "Short N-heterocyclic linker."),
}


#: COF and MOF linkage chemistries, and which blocks make each one.
LINKAGES = {
    "imine": ("Imine (C=N)", ["tapb", "tfb", "tfpb", "tapa", "triazine", "tapp", "tfpp", "tfpy", "etta", "tam", "tfpm",
                              "pda_cho", "pda_nh2", "bpda_cho", "bzd", "dhta"]),
    "hydrazone": ("Hydrazone (C=N-NH-C=O)", ["tfb", "tfpb", "tfpp", "tfpy", "tfpm", "dhzd", "deth"]),
    "azine": ("Azine (C=N-N=C)", ["tfb", "tfpb", "tfpp", "tfpy", "tfpm", "hydrazine"]),
    "ketoenamine": ("β-Ketoenamine (C=C-NH)", ["tp", "pda_enamine", "bzd_enamine"]),
    "boroxine": ("Boroxine (B3O3)", ["boroxine", "phenylene", "biphenylene"]),
    "boronate": ("Boronate ester (C2O2B)", ["hhtp", "phenylene", "biphenylene", "naphthalene"]),
    "triazine": ("Triazine (CTF)", ["triazine_core", "phenylene", "biphenylene", "naphthalene"]),
    "carboxylate": ("Metal carboxylate (MOF)", ["zn4o", "paddlewheel", "zr6", "btc", "phenylene", "phenylene_nh2",
                                                 "biphenylene", "naphthalene", "ethynylene", "pyrazine"]),
}


def _rdkit():
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem
    except ImportError as exc:  # pragma: no cover - rdkit is a dependency
        raise BuildError("Reading SMILES needs RDKit, which is not installed in this copy of Reticore Studio.") from exc
    RDLogger.DisableLog("rdApp.*")
    return Chem, AllChem


def embed_smiles(smiles: str, key: str = "custom", label: str | None = None, note: str = "",
                 n_conf: int = 24, seed: int = 7, planar_hint: bool | None = None) -> Block:
    """Embed a SMILES with [*] connection points into 3D and return a Block.

    Each [*] is swapped for a methyl (single bond) or methylene (double
    bond) carbon while the molecule is embedded and relaxed with MMFF, so
    the anchor gets the right hybridisation; the stand-in is then removed
    and the anchor-to-stand-in direction becomes the connection direction.
    Of several conformers the most symmetric one is kept (connection points
    at equal distance from the centre and, for planar cores, in one plane).
    """
    Chem, AllChem = _rdkit()
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise BuildError(f"Could not read the SMILES '{smiles}'.")
    dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if not dummies:
        raise BuildError("Mark each connection point in the SMILES with [*], for example [*]c1ccc([*])cc1.")
    info = []
    rw = Chem.RWMol(mol)
    for d in dummies:
        at = rw.GetAtomWithIdx(d)
        nbs = at.GetNeighbors()
        if len(nbs) != 1:
            raise BuildError("Each [*] must be bonded to exactly one atom.")
        bond = rw.GetBondBetweenAtoms(d, nbs[0].GetIdx())
        order = 2 if bond.GetBondType() == Chem.BondType.DOUBLE else 3 if bond.GetBondType() == Chem.BondType.TRIPLE else 1
        info.append((d, nbs[0].GetIdx(), order))
        at.SetAtomicNum(6)
        at.SetIsotope(0)
        at.SetNoImplicit(False)
        at.SetFormalCharge(0)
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
    except Exception:  # noqa: BLE001 - fall back to the ETKDG geometry
        pass
    # atoms to drop: the stand-in carbons and their hydrogens
    drop = set()
    for d, _a, _o in info:
        drop.add(d)
        drop.update(n.GetIdx() for n in mh.GetAtomWithIdx(d).GetNeighbors() if n.GetAtomicNum() == 1)
    keep = [i for i in range(mh.GetNumAtoms()) if i not in drop]
    newidx = {old: new for new, old in enumerate(keep)}
    symbols = [mh.GetAtomWithIdx(i).GetSymbol() for i in keep]
    best, best_score = None, np.inf
    for cid in cids:
        xyz = mh.GetConformer(cid).GetPositions()
        dirs = [(xyz[d] - xyz[a]) / np.linalg.norm(xyz[d] - xyz[a]) for d, a, _o in info]
        pts = np.array([xyz[a] + 0.7 * u for (d, a, _o), u in zip(info, dirs)])
        c = pts.mean(axis=0)
        r = np.linalg.norm(pts - c, axis=1)
        score = r.std() - 0.05 * r.mean()
        if len(pts) >= 3:
            sv = np.linalg.svd(pts - c, compute_uv=False)
            flat = sv[2] / max(sv[0], 1e-6)
            plan = planar_hint if planar_hint is not None else flat < 0.25
            if plan:
                score += 3 * flat
        if score < best_score:
            best_score, best = score, (xyz, dirs, c)
    xyz, dirs, c = best
    conns = [{"anchor": newidx[a], "dir": u, "order": o} for (d, a, o), u in zip(info, dirs)]
    pos = xyz[keep] - c
    return Block(key, label or smiles, symbols, pos, conns, "organic", note)


@lru_cache(maxsize=1)
def _library_records() -> dict:
    if DATA.exists():
        return {r["key"]: r for r in json.loads(DATA.read_text(encoding="utf-8"))["blocks"]}
    return {}


def library_block(key: str) -> Block:
    if key in SBUS:
        return SBUS[key]()
    rec = _library_records().get(key)
    if rec is not None:
        return _block_from_record(rec)
    if key in ORGANIC:
        label, smi, note = ORGANIC[key]
        return embed_smiles(smi, key, label, note)
    raise BuildError(f"Unknown building block '{key}'.")


def library() -> list[dict]:
    out = []
    for key in list(SBUS) + list(ORGANIC):
        try:
            out.append(library_block(key).to_json())
        except BuildError:
            continue
    return out


def block_from_structure(atoms: Atoms, points: list[int], label: str = "Drawn block") -> Block:
    """A block from a drawn structure: each selected atom stands in for the
    partner across a connection. It is removed, and its nearest bonded
    neighbour becomes the anchor (double bond if the distance is short)."""
    if not points:
        raise BuildError("Select the atoms that mark the connection points (for example one H at each end).")
    pos = atoms.positions
    z = atoms.numbers
    keep = [i for i in range(len(atoms)) if i not in set(points)]
    if not keep:
        raise BuildError("Every atom is selected; leave the block itself unselected.")
    newidx = {old: new for new, old in enumerate(keep)}
    conns = []
    for p in points:
        d = np.linalg.norm(pos[keep] - pos[p], axis=1)
        j = keep[int(np.argmin(d))]
        r = float(d.min())
        if r > 2.6:
            raise BuildError(f"Selected atom {p + 1} is not bonded to the block.")
        rsum = covalent_radii[z[p]] + covalent_radii[z[j]]
        order = 2 if (r < 0.9 * rsum and z[p] != 1) else 1
        conns.append({"anchor": newidx[j], "dir": (pos[p] - pos[j]) / r, "order": order})
    sym = [atoms.get_chemical_symbols()[i] for i in keep]
    b = Block("drawn", label, sym, pos[keep].copy(), conns, "organic", "Drawn in the Structure view.")
    b.positions -= b.points().mean(axis=0)
    return b


def resolve_block(spec: dict | None, atoms_from_dict=None) -> Block | None:
    """A block from an API spec: {"library": key} | {"smiles": s} |
    {"structure": {...}, "points": [...]}, with an optional "metal"."""
    if not spec:
        return None
    if spec.get("library"):
        b = library_block(spec["library"])
    elif spec.get("smiles"):
        b = embed_smiles(spec["smiles"].strip(), "smiles", spec.get("label") or spec["smiles"].strip())
    elif spec.get("structure") is not None:
        atoms = atoms_from_dict(spec["structure"])
        b = block_from_structure(atoms, list(spec.get("points") or []))
    else:
        raise BuildError("Choose a building block.")
    return b.with_metal(spec.get("metal"))


# ====================================================================== bonds

#: Lengths of the bond made at a connection (Å): (element, element, order).
BOND = {
    ("C", "N", 2): 1.28, ("C", "C", 1): 1.48, ("C", "C", 2): 1.34, ("C", "C", 3): 1.20,
    ("B", "C", 1): 1.56, ("B", "O", 1): 1.37, ("C", "N", 1): 1.36, ("C", "O", 1): 1.36,
    ("N", "N", 2): 1.25, ("N", "N", 1): 1.40, ("B", "N", 1): 1.42, ("C", "S", 1): 1.76,
}


def bond_length(e1: str, e2: str, order: int) -> float:
    key = (*sorted((e1, e2)), int(order))
    if key in BOND:
        return BOND[key]
    r = covalent_radii[atomic_numbers[e1]] + covalent_radii[atomic_numbers[e2]]
    return r * (1.0 if order == 1 else 0.87 if order == 2 else 0.78)


# ====================================================================== nets


@dataclass
class Net:
    key: str
    name: str
    dim: int
    cell: np.ndarray           # 3x3, unit edge length; for 2D the third row is a placeholder
    verts: np.ndarray          # cartesian vertex positions (n, 3)
    kinds: list[str]           # vertex kind per vertex, "A" or "B"
    coord: int
    note: str
    ab_shift: tuple[float, float] = (0.5, 0.5)    # 2D: fractional shift of the B layer
    examples: str = ""

    def to_json(self) -> dict:
        return {"key": self.key, "name": self.name, "dim": self.dim, "coordination": self.coord,
                "kinds": sorted(set(self.kinds)), "note": self.note, "examples": self.examples,
                "vertices": len(self.verts)}


def _net_from_frac(key, name, dim, cell, frac, kinds, coord, note, examples="", ab_shift=(0.5, 0.5)):
    cell = np.asarray(cell, float)
    if cell.shape == (2, 2):
        cell = np.array([[*cell[0], 0], [*cell[1], 0], [0, 0, 1]], float)
    frac = np.asarray(frac, float)
    if frac.shape[1] == 2:
        frac = np.hstack([frac, np.zeros((len(frac), 1))])
    return Net(key, name, dim, cell, frac @ cell, list(kinds), coord, note, ab_shift, examples)


def _primitive(cell_conv, frac_conv, kinds, prim_rows):
    """Vertices of a conventional cell folded into a primitive cell."""
    cc = np.asarray(cell_conv, float)
    pc = np.asarray(prim_rows, float) @ cc
    inv = np.linalg.inv(pc)
    out, out_k = [], []
    for f, k in zip(np.asarray(frac_conv, float), kinds):
        x = (f @ cc) @ inv
        x -= np.floor(x + 1e-6)
        if not any(np.allclose(x, y, atol=1e-4) for y in out):
            out.append(x)
            out_k.append(k)
    return pc, np.array(out), out_k


@lru_cache(maxsize=None)
def nets() -> dict[str, Net]:
    s3 = np.sqrt(3)
    hexa = lambda a: [[a, 0], [-a / 2, a * s3 / 2]]  # noqa: E731
    out = {}
    out["sql"] = _net_from_frac("sql", "sql (square)", 2, [[1, 0], [0, 1]], [[0, 0]], "A", 4,
                                "Square grid of 4-c square nodes.", "COF-366, Cu-BDC sheets", ab_shift=(0.5, 0.5))
    out["hcb"] = _net_from_frac("hcb", "hcb (honeycomb)", 2, hexa(s3), [[1 / 3, 2 / 3], [2 / 3, 1 / 3]], "AB", 3,
                                "Honeycomb of 3-c nodes, with hexagonal pores. The two vertices can hold different nodes.",
                                "COF-1, COF-5, TAPB-PDA, TAPB-TFB", ab_shift=(1 / 3, 2 / 3))
    out["kgm"] = _net_from_frac("kgm", "kgm (kagome)", 2, hexa(2.0), [[0.5, 0], [0, 0.5], [0.5, 0.5]], "AAA", 4,
                                "Kagome net of 4-c nodes: hexagonal and triangular pores.", "ETTA-PDA, Py-PDA kagome COFs",
                                ab_shift=(0.5, 0.0))
    out["hxl"] = _net_from_frac("hxl", "hxl (hexagonal)", 2, hexa(1.0), [[0, 0]], "A", 6,
                                "Triangular grid of 6-c hexagonal nodes.", "hexatopic COFs", ab_shift=(1 / 3, 2 / 3))
    a_d = 4 / s3  # conventional cubic edge giving unit edge length in dia
    fcc_prim = [[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]
    fcc = [[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]]
    conv = a_d * np.eye(3)
    pc, pf, pk = _primitive(conv, fcc + [list(np.add(f, .25)) for f in fcc], "AAAABBBB", fcc_prim)
    out["dia"] = _net_from_frac("dia", "dia (diamond)", 3, pc, pf, pk, 4,
                                "Diamond net of 4-c tetrahedral nodes.", "COF-300, COF-102 (ctn-like), MOF-ZIF analogues")
    out["dia"].conv = (conv, np.array(fcc + [list(np.add(f, .25)) for f in fcc]), list("AAAABBBB"))
    out["pcu"] = _net_from_frac("pcu", "pcu (primitive cubic)", 3, np.eye(3), [[0, 0, 0]], "A", 6,
                                "Primitive cubic net of 6-c octahedral nodes.", "MOF-5, IRMOF-8, IRMOF-10")
    a_f = np.sqrt(2)
    pc, pf, pk = _primitive(a_f * np.eye(3), fcc, "AAAA", fcc_prim)
    out["fcu"] = _net_from_frac("fcu", "fcu (face-centred cubic)", 3, pc, pf, pk, 12,
                                "Face-centred cubic net of 12-c cuboctahedral nodes.", "UiO-66, UiO-67")
    out["fcu"].conv = (a_f * np.eye(3), np.array(fcc, float), list("AAAA"))
    a_s = 1 / (np.sqrt(2) / 4)
    srs8 = [[1 / 8, 1 / 8, 1 / 8], [3 / 8, 7 / 8, 5 / 8], [7 / 8, 5 / 8, 3 / 8], [5 / 8, 3 / 8, 7 / 8]]
    srs_all = srs8 + [list(np.add(f, .5) % 1) for f in srs8]
    pc, pf, pk = _primitive(a_s * np.eye(3), srs_all, "A" * 8, [[-.5, .5, .5], [.5, -.5, .5], [.5, .5, -.5]])
    out["srs"] = _net_from_frac("srs", "srs (SrSi2, chiral)", 3, pc, pf, pk, 3,
                                "Chiral 3-c net; needs flat 3-c nodes.", "chiral 3D COFs and MOFs")
    out["srs"].conv = (a_s * np.eye(3), np.array(srs_all, float), list("A" * 8))
    return out


def net_edges(cell: np.ndarray, verts: np.ndarray, dim: int, coord: int):
    """All edges of an embedded net: for each vertex, the neighbours at the
    shortest distance, as (j, image shift, vector)."""
    rng = [-1, 0, 1]
    shifts = [np.array(s) for s in itertools.product(rng, rng, rng if dim == 3 else [0])]
    nbrs = []
    dmin = np.inf
    for i, p in enumerate(verts):
        for j, q in enumerate(verts):
            for s in shifts:
                d = np.linalg.norm(q + s @ cell - p)
                if d > 1e-6:
                    dmin = min(dmin, d)
    for i, p in enumerate(verts):
        lst = []
        for j, q in enumerate(verts):
            for s in shifts:
                v = q + s @ cell - p
                if abs(np.linalg.norm(v) - dmin) < 1e-4 * max(1, dmin):
                    lst.append((j, s.astype(int), v))
        if len(lst) != coord:
            raise RuntimeError(f"net vertex {i} has {len(lst)} neighbours, expected {coord}")
        nbrs.append(lst)
    return nbrs, dmin


# ====================================================================== geometry


def kabsch(P: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """Proper rotation R minimising |R P_i - Q_i| over rows."""
    H = P.T @ Q
    U, _S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)) or 1.0
    D = np.diag([1, 1, d])
    return Vt.T @ D @ U.T


def _frame(u, v):
    u = u / np.linalg.norm(u)
    w = np.cross(u, v)
    w /= np.linalg.norm(w)
    return np.array([u, np.cross(w, u), w]).T


def fit_rotations(P: np.ndarray, E: np.ndarray, tol: float = 0.08):
    """Rotations taking unit vectors P (a node's connection directions) onto
    unit vectors E (its vertex's edge directions), with the best assignment.

    Returns a list of (R, perm, rms), best first, with ``R @ P[k]`` close to
    ``E[perm[k]]``. Every solution within ``tol`` of the best is kept: a
    symmetric node fits its vertex several ways (for example a pinwheel-shaped
    planar node face up or face down), and the choice between them is made
    later so that neighbouring nodes match.
    """
    P = P / np.linalg.norm(P, axis=1)[:, None]
    E = E / np.linalg.norm(E, axis=1)[:, None]
    n = len(P)
    a = 0
    b = int(np.argmin([abs(np.dot(P[a], P[k])) if k != a else 9 for k in range(n)]))
    if n == 1 or abs(np.dot(P[a], P[b])) > 0.999:
        R = kabsch(P[:1], E[:1])
        return [(R, list(range(n)), float(np.linalg.norm(R @ P[0] - E[0])))]
    ang = np.dot(P[a], P[b])
    Fp = _frame(P[a], P[b])
    sols = []
    for i in range(n):
        for j in range(n):
            if i == j or abs(np.dot(E[i], E[j]) - ang) > 0.45:
                continue
            R0 = _frame(E[i], E[j]) @ Fp.T
            cost = -(P @ R0.T) @ E.T
            r, c = linear_sum_assignment(cost)
            perm = [0] * n
            for x, y in zip(r, c):
                perm[x] = y
            R = kabsch(P, E[perm])
            rms = float(np.sqrt(np.mean(np.sum((P @ R.T - E[perm]) ** 2, axis=1))))
            if not any(np.allclose(R, S, atol=1e-3) for S, _p, _r in sols):
                sols.append((R, perm, rms))
    if not sols:
        R = kabsch(P[:1], E[:1])
        return [(R, list(range(n)), np.inf)]
    sols.sort(key=lambda x: x[2])
    return [x for x in sols if x[2] <= sols[0][2] + tol][:48]


def fit_rotation(P: np.ndarray, E: np.ndarray):
    """The single best rotation of P onto E: (R, perm, rms)."""
    return fit_rotations(P, E)[0]


def rot_axis(axis: np.ndarray, theta: float) -> np.ndarray:
    axis = axis / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(theta) * K + (1 - np.cos(theta)) * K @ K


def align_vec(u: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Rotation taking direction u onto direction v."""
    u = u / np.linalg.norm(u)
    v = v / np.linalg.norm(v)
    c = np.dot(u, v)
    ax = np.cross(u, v)
    s = np.linalg.norm(ax)
    if s < 1e-8:
        if c > 0:
            return np.eye(3)
        perp = np.cross(u, [1, 0, 0])
        if np.linalg.norm(perp) < 1e-3:
            perp = np.cross(u, [0, 1, 0])
        return rot_axis(perp, np.pi)
    return rot_axis(ax, np.arctan2(s, c))


# ====================================================================== assembly


@dataclass
class Placed:
    symbols: list[str]
    positions: np.ndarray
    conn_anchor: list[int]      # global atom index per connection
    conn_dir: list[np.ndarray]
    conn_normal: list[np.ndarray | None]
    conn_order: list[int]


def _place(block: Block, R: np.ndarray, origin: np.ndarray, offset: int, center: np.ndarray) -> Placed:
    pos = (block.positions - center) @ R.T + origin
    normals = []
    for k in range(block.n):
        nrm = block.anchor_normal(k)
        normals.append(None if nrm is None else R @ nrm)
    return Placed(list(block.symbols), pos, [offset + c["anchor"] for c in block.conns],
                  [R @ np.asarray(c["dir"]) for c in block.conns], normals, [int(c["order"]) for c in block.conns])


def _image_shifts(cell: np.ndarray, pbc: list[bool]):
    rng = lambda p: [-1, 0, 1] if p else [0]  # noqa: E731
    return np.array([np.array(s) @ cell for s in itertools.product(*(rng(p) for p in pbc))])


def _min_dist_to(points: np.ndarray, tree: cKDTree | None) -> float:
    if tree is None or not len(points):
        return np.inf
    d, _ = tree.query(points)
    return float(np.min(d))


def build_framework(net_key: str, node_a: Block, node_b: Block | None = None, linker: Block | None = None, *,
                    stacking: str = "AA", interlayer: float | None = None, offset: float = 1.4, offset_dir: str = "a",
                    catenation: int = 1, conventional: bool = False, vacuum: float = 20.0,
                    name: str | None = None) -> tuple[Atoms, dict]:
    """Assemble a periodic framework. Returns (atoms, report)."""
    allnets = nets()
    if net_key not in allnets:
        raise BuildError(f"Unknown net '{net_key}'.")
    net = allnets[net_key]
    node_b = node_b or node_a
    blocks = {"A": node_a, "B": node_b}
    for k in sorted(set(net.kinds)):
        if blocks[k].n != net.coord:
            raise BuildError(f"{net.name} needs {net.coord}-connected nodes, but {blocks[k].label} has {blocks[k].n} connection points.")
    if linker is not None and linker.n != 2:
        raise BuildError(f"A linker needs exactly 2 connection points; {linker.label} has {linker.n}.")
    warnings: list[str] = []

    cell_u, verts_u, kinds = net.cell, net.verts, net.kinds
    if conventional and hasattr(net, "conv"):
        cc, cf, ck = net.conv
        cell_u, verts_u, kinds = cc, cf @ cc, ck
    nbrs, dmin = net_edges(cell_u, verts_u, net.dim, net.coord)

    # half bond lengths at each end of a connection
    def half(b1: Block, k1: int, b2: Block, k2: int) -> float:
        e1 = b1.symbols[b1.conns[k1]["anchor"]]
        e2 = b2.symbols[b2.conns[k2]["anchor"]]
        o1, o2 = b1.conns[k1]["order"], b2.conns[k2]["order"]
        if o1 != o2:
            warnings.append(f"Bond orders differ at a connection ({b1.label}: {o1}, {b2.label}: {o2}); using {max(o1, o2)}.")
        return bond_length(e1, e2, max(o1, o2)) / 2

    partner = {k: (linker if linker is not None else blocks["B" if k == "A" else "A"]) for k in "AB"}
    halfs = {k: [half(blocks[k], i, partner[k], 0) for i in range(blocks[k].n)] for k in "AB"}
    _chem_warnings(blocks, linker, net, warnings)

    pts = {k: blocks[k].points(halfs[k]) for k in "AB"}
    ctr = {k: pts[k].mean(axis=0) for k in "AB"}
    radius = {k: float(np.mean(np.linalg.norm(pts[k] - ctr[k], axis=1))) for k in "AB"}
    if linker is not None:
        lh = [half(linker, i, blocks["A"], 0) for i in range(2)]
        lpts = linker.points(lh)
        span = float(np.linalg.norm(lpts[1] - lpts[0]))
    else:
        span = 0.0
    edge_len = np.mean([radius[kinds[i]] + radius[kinds[j]] + span for i, lst in enumerate(nbrs) for (j, _s, _v) in lst])
    scale = edge_len / dmin
    cell = cell_u * scale
    if net.dim == 2:
        cell[2] = [0, 0, interlayer or 3.5]
    verts = verts_u * scale

    # ---- nodes: candidate orientations per vertex, then pick the set in
    # which neighbouring connection bonds line up best
    cands = []
    for i in range(len(verts)):
        E = np.array([v for (_j, _s, v) in nbrs[i]])
        cands.append(fit_rotations(pts[kinds[i]] - ctr[kinds[i]], E))
    choice = _orient(cands, nbrs, kinds, blocks, linker, lpts if linker is not None else None, net.dim)
    placed: list[Placed] = []
    vert_conn: list[dict] = []    # per vertex: edge index -> connection index
    natoms = 0
    fit_rms = []
    for i, p in enumerate(verts):
        b = blocks[kinds[i]]
        R, perm, rms = cands[i][choice[i]]
        fit_rms.append(rms)
        pl = _place(b, R, p, natoms, ctr[kinds[i]])
        placed.append(pl)
        natoms += len(b.symbols)
        vert_conn.append({perm[k]: k for k in range(b.n)})
    worst_fit = max(fit_rms)
    if worst_fit > 0.35:
        warnings.append(f"The nodes fit the {net.key} vertices poorly (mismatch {worst_fit:.2f}); "
                        "the node's shape may not suit this net.")

    starts = np.cumsum([0] + [len(pl.symbols) for pl in placed])
    pbc = [True, True, net.dim == 3]
    big = cell.copy()
    if net.dim == 2:
        big[2] = [0, 0, 1.0]

    def world_point(v: int, edge: int) -> np.ndarray:
        pl = placed[v]
        k = vert_conn[v][edge]
        a = pl.conn_anchor[k] - starts[v]
        return pl.positions[a] + halfs[kinds[v]][k] * pl.conn_dir[k]

    # ---- edges: each undirected edge once
    edges = []
    for i, lst in enumerate(nbrs):
        for e, (j, s, _v) in enumerate(lst):
            # reverse edge index on j
            back = next(f for f, (jj, ss, _vv) in enumerate(nbrs[j]) if jj == i and np.array_equal(ss, -s))
            if (i, e) < (j, back):
                edges.append((i, e, j, back, s))

    connections = []      # (global anchor i, global anchor j, image shift, target length)
    lk_placed: list[Placed] = []
    shifts_cart = _image_shifts(big, pbc)

    def tree_of(arrs):
        allp = np.vstack(arrs) if arrs else np.zeros((0, 3))
        if not len(allp):
            return None
        return cKDTree((allp[None, :, :] + shifts_cart[:, None, :]).reshape(-1, 3))

    node_tree = tree_of([pl.positions for pl in placed])
    for (i, e, j, back, s) in edges:
        ki, kj = vert_conn[i][e], vert_conn[j][back]
        Ti = world_point(i, e)
        Tj = world_point(j, back) + s @ cell
        gi, gj = placed[i].conn_anchor[ki], placed[j].conn_anchor[kj]
        if linker is None:
            target = halfs[kinds[i]][ki] + halfs[kinds[j]][kj]
            connections.append((gi, gj, s, target))
            continue
        best = None
        axis_t = Tj - Ti
        for swap in (False, True):
            order = [1, 0] if swap else [0, 1]
            L1, L2 = lpts[order[0]], lpts[order[1]]
            R1 = align_vec(L2 - L1, axis_t)
            mid_l = (L1 + L2) / 2
            mid_t = (Ti + Tj) / 2
            for t in np.linspace(0, 2 * np.pi, 72, endpoint=False):
                R = rot_axis(axis_t, t) @ R1
                pos = (linker.positions - mid_l) @ R.T + mid_t
                score = 0.0
                for end, (T_node, v_node, k_node) in zip(order, ((Ti, i, ki), (Tj, j, kj))):
                    d_l = R @ np.asarray(linker.conns[end]["dir"])
                    d_n = placed[v_node].conn_dir[k_node]
                    score += -np.dot(d_l, d_n)
                    n_l = linker.anchor_normal(end)
                    n_n = placed[v_node].conn_normal[k_node]
                    if n_l is not None and n_n is not None:
                        score += 0.8 * abs(np.dot(R @ n_l, n_n))
                    elif n_l is not None and net.dim == 2:
                        score += 0.8 * abs((R @ n_l)[2])
                anchors = [c["anchor"] for c in linker.conns]
                body = np.delete(pos, anchors, axis=0) if len(pos) > 2 else pos
                dmin_l = _min_dist_to(body, node_tree)
                if dmin_l < 1.6:
                    score -= 4 * (1.6 - dmin_l)
                if best is None or score > best[0]:
                    best = (score, R, mid_l, mid_t, order)
        _sc, R, mid_l, mid_t, order = best
        off = int(starts[-1] + sum(len(x.symbols) for x in lk_placed))
        pl = _place(linker, R, mid_t, off, mid_l)
        lk_placed.append(pl)
        la = pl.conn_anchor
        connections.append((gi, la[order[0]], np.zeros(3, int), halfs[kinds[i]][ki] + lh[order[0]]))
        connections.append((la[order[1]], gj, s.copy(), halfs[kinds[j]][kj] + lh[order[1]]))

    symbols = [x for pl in placed + lk_placed for x in pl.symbols]
    positions = np.vstack([pl.positions for pl in placed + lk_placed])
    # put the net's vertices in the middle of the cell rather than on its
    # corners, so nodes are drawn whole and only linkers cross the faces
    fc = np.linalg.solve(cell.T, verts.mean(axis=0))
    shift = np.array([0.5 - fc[0], 0.5 - fc[1], 0.5 - fc[2] if net.dim == 3 else 0.0]) @ cell
    positions = positions + shift
    layer = Atoms(symbols, positions, cell=cell, pbc=pbc)

    # ---- stacking (2D) and catenation (3D)
    if net.dim == 2:
        atoms, conns_all, stack_note = _stack(layer, connections, net, stacking, interlayer, offset, offset_dir, vacuum)
    else:
        atoms, conns_all, stack_note = _catenate(layer, connections, catenation)
    atoms.wrap()
    atoms.info["name"] = name or _default_name(net, node_a, node_b, linker)

    report = check(atoms, conns_all)
    report.update({
        "net": net.key, "dimension": net.dim, "stacking": stack_note,
        "edge_length": round(float(edge_len), 3),
        "node_fit": round(float(worst_fit), 3),
        "connections_made": len(conns_all),
    })
    report["warnings"] = list(dict.fromkeys(warnings + report["warnings"]))
    return atoms, report


def _linker_fit(lk: Block, lpts: np.ndarray, axis: np.ndarray, ui, ni, uj, nj, dim: int) -> float:
    """Best directional match of a linker between two connection bonds
    (ui, uj: the nodes' bond directions at the two ends), over the turn about
    the edge and which end goes where. No clash test; used to orient nodes."""
    best = -np.inf
    ts = np.linspace(0, 2 * np.pi, 36, endpoint=False)
    for order in ((0, 1), (1, 0)):
        L1, L2 = lpts[order[0]], lpts[order[1]]
        R1 = align_vec(L2 - L1, axis)
        for t in ts:
            R = rot_axis(axis, t) @ R1
            sc = 0.0
            for end, u, nn in ((order[0], ui, ni), (order[1], uj, nj)):
                sc -= float(np.dot(R @ np.asarray(lk.conns[end]["dir"]), u))
                m = lk.anchor_normal(end)
                if m is not None and nn is not None:
                    sc += 0.8 * abs(float(np.dot(R @ m, nn)))
            best = max(best, sc)
    return best


def _orient(cands, nbrs, kinds, blocks, linker, lpts, dim, sweeps: int = 4) -> list[int]:
    """Choose one orientation per vertex (iterated conditional modes) so that
    the connection bonds of neighbouring nodes point at each other."""
    n = len(cands)
    choice = [0] * n
    if all(len(c) == 1 for c in cands):
        return choice
    local = {}
    for k in "AB":
        b = blocks[k]
        local[k] = ([np.asarray(c["dir"]) for c in b.conns], [b.anchor_normal(q) for q in range(b.n)])

    def bond(i, ci, e):
        R, perm, _ = cands[i][ci]
        k = perm.index(e)
        dirs, norms = local[kinds[i]]
        return R @ dirs[k], (None if norms[k] is None else R @ norms[k])

    cache = {}

    def edge_score(i, ci, e, j, cj, back, vec):
        key = (i, ci, e, j, cj, back)
        if key not in cache:
            ui, ni = bond(i, ci, e)
            uj, nj = bond(j, cj, back)
            if linker is None:
                sc = -float(np.dot(ui, uj))
                if ni is not None and nj is not None:
                    sc += 0.8 * abs(float(np.dot(ni, nj)))
            else:
                sc = _linker_fit(linker, lpts, vec, ui, ni, uj, nj, dim)
            cache[key] = sc
        return cache[key]

    back_of = {}
    for i, lst in enumerate(nbrs):
        for e, (j, s, _v) in enumerate(lst):
            back_of[(i, e)] = next(f for f, (jj, ss, _vv) in enumerate(nbrs[j]) if jj == i and np.array_equal(ss, -s))
    for _ in range(sweeps):
        changed = False
        for i in range(n):
            best, best_c = -np.inf, choice[i]
            for ci in range(len(cands[i])):
                sc = -5 * (cands[i][ci][2] - cands[i][0][2])
                for e, (j, _s, v) in enumerate(nbrs[i]):
                    cj = ci if j == i else choice[j]
                    sc += edge_score(i, ci, e, j, cj, back_of[(i, e)], v)
                if sc > best + 1e-9:
                    best, best_c = sc, ci
            if best_c != choice[i]:
                choice[i], changed = best_c, True
        if not changed:
            break
    return choice


def _default_name(net, a, b, linker):
    parts = [a.key] + ([b.key] if b is not a and b.key != a.key else []) + ([linker.key] if linker else [])
    return "-".join(parts) + f"-{net.key}"


def _chem_warnings(blocks, linker, net, warnings):
    """Spot pairings that cannot come from a real reaction (amine with amine)."""
    def kinds_of(b):
        return {(b.symbols[c["anchor"]], c["order"]) for c in b.conns}
    a = kinds_of(blocks["A"])
    sides = [a, kinds_of(linker)] if linker is not None else [a, kinds_of(blocks["B"])]
    if ("N", 2) in sides[0] and ("N", 2) in sides[1]:
        warnings.append("Both sides connect through an imine N (two amines). For an imine COF pair an amine with an aldehyde (C=).")
    if ("C", 2) in sides[0] and ("C", 2) in sides[1] and all(s == {("C", 2)} for s in sides):
        warnings.append("Both sides connect through an aldehyde carbon (C=C). For an imine COF pair an aldehyde with an amine.")
    if linker is None and len(set(net.kinds)) == 1 and blocks["A"].conns and blocks["A"].symbols[blocks["A"].conns[0]["anchor"]] == "N":
        warnings.append("Nodes are connected straight to each other without a linker.")


# ---------------------------------------------------------------- stacking


STACKINGS = {
    "AA": "Eclipsed: every layer exactly on top of the one below (1 layer per cell).",
    "AB": "Staggered: every second layer shifted so a node sits over a pore (2 layers per cell).",
    "ABC": "Three staggered layers (3 layers per cell).",
    "serrated": "AA' zigzag: alternate layers slipped by the offset one way and back (2 layers per cell).",
    "inclined": "Every layer slipped by the offset in the same direction (1 layer per cell, tilted c axis).",
    "monolayer": "A single layer with vacuum above and below, for 2D-material calculations.",
}


NONMETALS = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Se", "Br", "I", "He", "Ne", "Ar", "Kr", "Xe"}


def _nonmetal(el: str) -> bool:
    return el in NONMETALS


def auto_interlayer(layer: Atoms, slip: np.ndarray, lo: float = 3.5) -> float:
    """Smallest interlayer distance (at least ``lo``) at which a copy of the
    layer slipped by ``slip`` sits on top without clashes: heavy atoms at
    least 2.5 Å apart, pairs with a hydrogen at least 1.9 Å. Flat aromatic
    sheets get 3.5 Å; paddlewheels and other thick layers get more room."""
    pos = layer.positions - [0, 0, layer.positions[:, 2].mean()]
    heavy = layer.numbers > 1
    cell = np.asarray(layer.cell)
    shifts = _image_shifts(cell, [True, True, False])
    img = (pos[None] + shifts[:, None]).reshape(-1, 3)
    img_heavy = np.tile(heavy, len(shifts))
    tree = cKDTree(img)
    d = lo
    while d < 15:
        top = pos + slip + [0, 0, d]
        ok = True
        for i, lst in enumerate(tree.query_ball_point(top, r=2.5)):
            for k in lst:
                if heavy[i] and img_heavy[k] or np.linalg.norm(img[k] - top[i]) < 1.9:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return round(d, 2)
        d += 0.05
    return round(d, 2)


def _stack(layer: Atoms, conns, net: Net, stacking: str, d: float | None, offset: float, offset_dir: str, vacuum: float):
    a, b = layer.cell[0], layer.cell[1]
    if offset_dir == "b":
        u = b / np.linalg.norm(b)
    elif offset_dir == "ab":
        u = (a + b) / np.linalg.norm(a + b)
    else:
        u = a / np.linalg.norm(a)
    sh = net.ab_shift[0] * a + net.ab_shift[1] * b
    if d is None:
        metallic = any(not _nonmetal(x) for x in layer.get_chemical_symbols())
        if metallic:
            slip = {"AB": sh, "ABC": sh, "serrated": offset * u, "inclined": offset * u}.get(stacking, np.zeros(3))
            d = auto_interlayer(layer, slip)
        else:
            d = 3.6   # the usual starting point for organic COF layers
    if stacking == "AA":
        shifts, c = [np.zeros(3)], np.array([0, 0, d])
    elif stacking == "AB":
        shifts, c = [np.zeros(3), sh], np.array([0, 0, 2 * d])
    elif stacking == "ABC":
        shifts, c = [np.zeros(3), sh, 2 * sh], np.array([0, 0, 3 * d])
    elif stacking == "serrated":
        shifts, c = [np.zeros(3), offset * u], np.array([0, 0, 2 * d])
    elif stacking == "inclined":
        shifts, c = [np.zeros(3)], np.array([0, 0, d]) + offset * u
    elif stacking == "monolayer":
        shifts, c = [np.zeros(3)], np.array([0, 0, vacuum])
    else:
        raise BuildError(f"Unknown stacking '{stacking}'.")
    n = len(layer)
    sym, pos, conns_all = [], [], []
    z0 = c[2] / len(shifts) / 2 if stacking != "monolayer" else vacuum / 2
    for k, s in enumerate(shifts):
        sym += layer.get_chemical_symbols()
        pos.append(layer.positions - [0, 0, layer.positions[:, 2].mean()] + s + [0, 0, z0 + k * d])
        for (i, j, img, t) in conns:
            conns_all.append((i + k * n, j + k * n, np.array([img[0], img[1], 0]), t))
    cell = np.array([a, b, c])
    atoms = Atoms(sym, np.vstack(pos), cell=cell, pbc=[True, True, True])
    note = f"{stacking}, {len(shifts)} layer{'s' if len(shifts) > 1 else ''} per cell"
    if stacking == "monolayer":
        note = f"monolayer, {vacuum:g} Å vacuum"
    else:
        note += f", interlayer {d:g} Å"
        if stacking in ("serrated", "inclined"):
            note += f", offset {offset:g} Å"
    return atoms, conns_all, note


def _catenate(frame: Atoms, conns, n: int):
    if n <= 1:
        return frame, list(conns), "single net"
    if n > 2:
        raise BuildError("Up to 2-fold interpenetration is supported.")
    best = None
    cell = np.asarray(frame.cell)
    shifts_cart = _image_shifts(cell, [True, True, True])
    tree = cKDTree((frame.positions[None] + shifts_cart[:, None]).reshape(-1, 3))
    for f in itertools.product([0, .25, .5, .75], repeat=3):
        if not any(f):
            continue
        s = np.array(f) @ cell
        d = _min_dist_to(frame.positions + s, tree)
        if best is None or d > best[0] + 1e-6:
            best = (d, s, f)
    d, s, f = best
    nat = len(frame)
    atoms = frame.copy()
    other = frame.copy()
    other.positions += s
    atoms += other
    conns_all = list(conns) + [(i + nat, j + nat, img, t) for (i, j, img, t) in conns]
    return atoms, conns_all, f"2-fold interpenetrated (second net shifted by {tuple(round(x, 2) for x in f)})"


# ====================================================================== checks


def check(atoms: Atoms, conns=()) -> dict:
    """Sanity checks for a built cell: connection bond lengths, overlaps
    between atoms that should not touch, density and a rough pore size."""
    pos = atoms.positions
    cell = np.asarray(atoms.cell)
    z = atoms.numbers
    warnings: list[str] = []
    # connection bonds (minimum image over neighbouring cells)
    shifts = _image_shifts(cell, list(atoms.pbc))
    devs, lens = [], []
    for (i, j, _img, t) in conns:
        dd = np.linalg.norm(pos[j] + shifts - pos[i], axis=1).min()
        lens.append(dd)
        devs.append(dd - t)
    bad_conn = int(sum(abs(x) > 0.25 for x in devs))
    if bad_conn:
        warnings.append(f"{bad_conn} of {len(devs)} new bonds are more than 0.25 Å from their ideal length; "
                        "relax the structure before production runs.")
    # overlaps: pairs closer than 0.75 x the sum of covalent radii
    tree = cKDTree((pos[None] + shifts[:, None]).reshape(-1, 3))
    rad = covalent_radii[z]
    close = tree.query_ball_point(pos, r=2.2)
    nimg = len(pos)
    overlaps = 0
    min_d = np.inf
    for i, lst in enumerate(close):
        for k in lst:
            j = k % nimg
            d = np.linalg.norm(tree.data[k] - pos[i])
            if d < 1e-6:
                continue
            min_d = min(min_d, d)
            if d < 0.75 * (rad[i] + rad[j]) and i < j:
                overlaps += 1
    if overlaps:
        warnings.append(f"{overlaps} pairs of atoms overlap (closer than 75% of a bond). "
                        "Try a longer linker, a larger interlayer distance or another stacking.")
    vol = float(abs(np.linalg.det(cell))) if atoms.cell.rank == 3 else None
    mass = float(atomic_masses[z].sum())
    density = mass / vol * 1.66054 if vol else None
    pore = _largest_sphere(atoms, tree) if vol else None
    return {
        "natoms": len(atoms), "formula": atoms.get_chemical_formula(),
        "new_bonds": len(devs),
        "new_bond_min": round(float(min(lens)), 3) if lens else None,
        "new_bond_max": round(float(max(lens)), 3) if lens else None,
        "new_bond_worst_dev": round(float(max(map(abs, devs))), 3) if devs else None,
        "overlaps": overlaps,
        "min_distance": round(float(min_d), 3) if np.isfinite(min_d) else None,
        "density": round(density, 3) if density else None,
        "pore_diameter": round(pore, 1) if pore else None,
        "ok": not overlaps and not bad_conn,
        "warnings": warnings,
    }


def _largest_sphere(atoms: Atoms, tree: cKDTree, spacing: float = 0.6) -> float | None:
    """Diameter of the largest sphere that fits between the atoms' van der
    Waals surfaces, found on a grid (a quick estimate of the largest cavity)."""
    cell = np.asarray(atoms.cell)
    lens = atoms.cell.lengths()
    n = np.maximum(2, np.ceil(lens / spacing).astype(int))
    if np.prod(n) > 400_000:
        n = np.maximum(2, (n * (400_000 / np.prod(n)) ** (1 / 3)).astype(int))
    g = np.stack(np.meshgrid(*[np.arange(k) / k for k in n], indexing="ij"), -1).reshape(-1, 3) @ cell
    vdw = np.nan_to_num(vdw_radii[atoms.numbers], nan=2.0)
    k = 8
    d, idx = tree.query(g, k=min(k, tree.n))
    free = (d - vdw[idx % len(atoms)]).min(axis=1)
    return float(2 * max(free.max(), 0))
