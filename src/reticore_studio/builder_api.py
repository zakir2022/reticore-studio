# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP endpoints for the Build tab: reticular frameworks (COFs, MOFs) and polymers.

Stateless like the rest of the API: each request carries the full recipe
and gets back a view model of the built cell plus a check report.
"""

from __future__ import annotations

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel, Field

from . import polymer as poly
from . import reticular as ret
from .model import from_dict, view_model

#: Ready-made recipes: name -> request fields (net, blocks, stacking, ...).
PRESETS = {
    "COF-1": {"kind": "COF", "net": "hcb", "node_a": "boroxine", "linker": "phenylene", "stacking": "AB",
              "note": "Boroxine rings joined by phenylene (Côté et al., Science 2005)."},
    "COF-5": {"kind": "COF", "net": "hcb", "node_a": "hhtp", "linker": "phenylene", "stacking": "AA",
              "note": "HHTP boronate ester with BDBA, eclipsed layers (Côté et al., Science 2005)."},
    "TAPB-PDA COF": {"kind": "COF", "net": "hcb", "node_a": "tapb", "linker": "pda_cho", "stacking": "AA",
                     "note": "Imine COF from TAPB and terephthalaldehyde."},
    "TAPB-TFB COF": {"kind": "COF", "net": "hcb", "node_a": "tapb", "node_b": "tfb", "linker": None, "stacking": "AA",
                     "note": "Two 3-c nodes joined directly by imine bonds."},
    "COF-42": {"kind": "COF", "net": "hcb", "node_a": "tfb", "linker": "deth", "stacking": "AA",
               "note": "Hydrazone COF from TFB and DETH (Uribe-Romo et al., JACS 2011)."},
    "ACOF-1": {"kind": "COF", "net": "hcb", "node_a": "tfb", "linker": "hydrazine", "stacking": "AA",
               "note": "Azine COF from TFB and hydrazine (Li et al., Chem. Commun. 2014)."},
    "TpPa-1": {"kind": "COF", "net": "hcb", "node_a": "tp", "linker": "pda_enamine", "stacking": "AA",
               "note": "β-Ketoenamine COF from Tp and PDA (Kandambeth et al., JACS 2012)."},
    "CTF-1": {"kind": "COF", "net": "hcb", "node_a": "triazine_core", "linker": "phenylene", "stacking": "AA",
              "note": "Covalent triazine framework from 1,4-dicyanobenzene (Kuhn et al., Angew. Chem. 2008)."},
    "COF-366": {"kind": "COF", "net": "sql", "node_a": "tapp", "linker": "pda_cho", "stacking": "AA",
                "note": "Porphyrin imine COF (Wan et al., Chem. Mater. 2011). Add Co in the Sites tab for COF-366-Co."},
    "ETTA-PDA kagome": {"kind": "COF", "net": "kgm", "node_a": "etta", "linker": "pda_cho", "stacking": "AA",
                        "note": "Tetraphenylethylene imine COF with hexagonal and triangular pores."},
    "COF-300": {"kind": "COF", "net": "dia", "node_a": "tam", "linker": "pda_cho", "catenation": 2,
                "note": "3D imine COF (Uribe-Romo et al., JACS 2009). The real crystal is 7-fold interpenetrated; this builds 1- or 2-fold."},
    "MOF-5": {"kind": "MOF", "net": "pcu", "node_a": "zn4o", "linker": "phenylene",
              "note": "Zn4O(BDC)3, IRMOF-1 (Li et al., Nature 1999)."},
    "IRMOF-10": {"kind": "MOF", "net": "pcu", "node_a": "zn4o", "linker": "biphenylene",
                 "note": "Zn4O(BPDC)3, the expanded MOF-5."},
    "UiO-66": {"kind": "MOF", "net": "fcu", "node_a": "zr6", "linker": "phenylene",
               "note": "Zr6O4(OH)4(BDC)6 (Cavka et al., JACS 2008), primitive cell."},
    "UiO-66-NH2": {"kind": "MOF", "net": "fcu", "node_a": "zr6", "linker": "phenylene_nh2",
                   "note": "Amino-functionalised UiO-66."},
    "UiO-67": {"kind": "MOF", "net": "fcu", "node_a": "zr6", "linker": "biphenylene", "note": "Zr6 with BPDC."},
    "Cu(BDC) sheet": {"kind": "MOF", "net": "sql", "node_a": "paddlewheel", "linker": "phenylene", "stacking": "AA",
                      "note": "2D Cu paddlewheel terephthalate layers."},
}


class Structure(BaseModel):
    name: str | None = None
    symbols: list[str]
    positions: list[list[float]]
    cell: list[list[float]] | None = None
    pbc: list[bool] | bool | None = None


class BlockSpec(BaseModel):
    library: str | None = None
    smiles: str | None = None
    structure: Structure | None = None
    points: list[int] = Field(default_factory=list)
    metal: str | None = None
    label: str | None = None


class FrameworkReq(BaseModel):
    net: str
    node_a: BlockSpec
    node_b: BlockSpec | None = None
    linker: BlockSpec | None = None
    stacking: str = "AA"
    interlayer: float | None = None
    offset: float = 1.4
    offset_dir: str = "a"
    catenation: int = 1
    conventional: bool = False
    vacuum: float = 20.0
    name: str | None = None


class PolymerReq(BaseModel):
    smiles: str | None = None
    structure: Structure | None = None
    points: list[int] = Field(default_factory=list)
    mode: str = "periodic"
    units: int = 1
    vacuum: float = 12.0
    interlayer: float | None = None
    cap: str = "H"
    name: str | None = None


def _spec(s: BlockSpec | None) -> dict | None:
    if s is None or not (s.library or s.smiles or s.structure):
        return None
    d = s.model_dump()
    if s.structure is not None:
        d["structure"] = s.structure.model_dump()
    return d


def _block(s: BlockSpec | None):
    return ret.resolve_block(_spec(s), from_dict)


def _clean(x):
    import numpy as np

    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, np.generic):
        return x.item()
    return x


def make_router() -> APIRouter:
    r = APIRouter(prefix="/api/build")

    @r.get("/options")
    def options():
        try:
            import rdkit  # noqa: F401

            has_rdkit = True
        except ImportError:
            has_rdkit = False
        return {
            "nets": [n.to_json() for n in ret.nets().values()],
            "blocks": ret.library(),
            "stackings": ret.STACKINGS,
            "linkages": {k: v[0] for k, v in ret.LINKAGES.items()},
            "presets": PRESETS,
            "polymers": {k: {"label": v[0], "smiles": v[1]} for k, v in poly.EXAMPLES.items()},
            "smiles": has_rdkit,
        }

    @r.post("/framework")
    def framework(req: FrameworkReq):
        try:
            a = _block(req.node_a)
            if a is None:
                raise ret.BuildError("Choose a node.")
            b = _block(req.node_b) if req.node_b else None
            lk = _block(req.linker) if req.linker else None
            atoms, report = ret.build_framework(
                req.net, a, b, lk, stacking=req.stacking, interlayer=req.interlayer, offset=req.offset,
                offset_dir=req.offset_dir, catenation=req.catenation, conventional=req.conventional,
                vacuum=req.vacuum, name=req.name or None)
        except ret.BuildError as exc:
            raise HTTPException(400, str(exc)) from exc
        return {"model": view_model(atoms), "report": _clean(report)}

    @r.post("/block")
    def block(spec: BlockSpec):
        """A single building block, for a look before building, with its
        connection points as markers."""
        try:
            b = _block(spec)
            if b is None:
                raise ret.BuildError("Choose a building block.")
        except ret.BuildError as exc:
            raise HTTPException(400, str(exc)) from exc
        from ase import Atoms

        atoms = Atoms(b.symbols, b.positions)
        atoms.info["name"] = b.label
        pts = b.points(0.7)
        return {"model": view_model(atoms), "block": b.to_json(),
                "points": [[round(float(x), 4) for x in p] for p in pts]}

    @r.post("/polymer")
    def polymer(req: PolymerReq):
        try:
            if req.smiles and req.smiles.strip():
                units = poly.units_for(req.smiles.strip())
            elif req.structure is not None:
                units = [poly.unit_from_structure(from_dict(req.structure.model_dump()), req.points)]
            else:
                raise ret.BuildError("Give the repeat unit as SMILES, or draw it and select its end atoms.")
            atoms, report = poly.build_polymer(units, mode=req.mode, units=req.units, vacuum=req.vacuum,
                                               interlayer=req.interlayer, cap=req.cap, name=req.name or "polymer")
        except ret.BuildError as exc:
            raise HTTPException(400, str(exc)) from exc
        return {"model": view_model(atoms), "report": _clean(report)}

    return r
