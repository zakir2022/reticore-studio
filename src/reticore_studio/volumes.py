# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Volumetric data for the Orbitals tab: cube files, VASP grids and maths on them.

Everything here works on one small data type, :class:`Volume`: a 3D grid of
values with the atoms it belongs to, kept in atomic units (bohr) like a
Gaussian cube file. Readers cover

* Gaussian cube files (``cubegen``, ``formchk`` + ``cubegen``, ORCA
  ``orca_plot`` and ``%plots``, PySCF ``cubegen``, Multiwfn, CP2K), including
  cubes that hold several orbitals at once (negative atom count);
* VASP CHGCAR, PARCHG, AECCAR0/1/2, CHGCAR_sum, CHG, LOCPOT and ELFCAR.

VASP charge grids store rho times the cell volume; they are divided by the
volume and converted to electrons per bohr^3, so a 0.001 a.u. density surface
means the same thing for a VASP and a Gaussian file. LOCPOT (eV) and ELFCAR
(dimensionless) are left as they are.

The page draws the isosurfaces with 3Dmol.js, which reads cube text, so
:func:`to_cube` writes every volume back out as a cube.
"""

from __future__ import annotations

import io
import math
import re
from dataclasses import dataclass, field

import numpy as np

BOHR = 0.529177210903          # angstrom per bohr
HARTREE_KCAL = 627.509474      # kcal/mol per hartree
HARTREE_EV = 27.211386245988

#: Kinds of grid the page knows how to draw.
KINDS = {
    "orbital": "Molecular orbital (signed)",
    "density": "Electron density",
    "esp": "Electrostatic potential",
    "partial": "Band-decomposed density (|psi|^2, VASP PARCHG)",
    "difference": "Density difference",
    "spin": "Spin density",
    "potential": "Local potential (VASP LOCPOT)",
    "elf": "Electron localisation function",
    "other": "Other grid",
}


def _symbols():
    from ase.data import chemical_symbols
    return chemical_symbols


def _numbers():
    from ase.data import atomic_numbers
    return atomic_numbers


@dataclass
class Volume:
    """A grid of values with its atoms, in bohr."""

    data: np.ndarray                 # shape (n1, n2, n3); index 3 runs fastest, as in a cube file
    origin: np.ndarray               # (3,) bohr
    axes: np.ndarray                 # (3, 3) bohr, one voxel step per row
    numbers: np.ndarray              # (natoms,) atomic numbers
    coords: np.ndarray               # (natoms, 3) bohr
    charges: np.ndarray | None = None  # nuclear (or ECP valence) charge column of a cube
    kind: str = "other"
    title: str = ""
    units: str = "a.u."
    label: str = ""                  # e.g. "HOMO", "MO 23", "LUMO+1"
    mo: int | None = None            # 1-based MO number when known
    energy: float | None = None      # orbital energy in eV when known
    cell: np.ndarray | None = None   # (3, 3) angstrom for periodic grids
    meta: dict = field(default_factory=dict)

    # -------------------------------------------------------------- geometry
    @property
    def shape(self) -> tuple[int, int, int]:
        return tuple(int(n) for n in self.data.shape)

    @property
    def dv(self) -> float:
        """Volume of one voxel in bohr^3."""
        return float(abs(np.linalg.det(self.axes)))

    def symbols(self) -> list[str]:
        cs = _symbols()
        return [cs[int(z)] if 0 < int(z) < len(cs) else "X" for z in self.numbers]

    def same_grid(self, other: "Volume", tol: float = 1e-4) -> bool:
        return (self.shape == other.shape and np.allclose(self.origin, other.origin, atol=tol)
                and np.allclose(self.axes, other.axes, atol=tol))

    def points(self) -> np.ndarray:
        """Cartesian coordinates (bohr) of every grid point, shape (N, 3), cube order."""
        n1, n2, n3 = self.shape
        i, j, k = np.meshgrid(np.arange(n1), np.arange(n2), np.arange(n3), indexing="ij")
        frac = np.stack([i.ravel(), j.ravel(), k.ravel()], axis=1).astype(float)
        return self.origin + frac @ self.axes

    def coarsened(self, max_points: int) -> "Volume":
        """Every s-th point along each axis so the grid has at most ``max_points``."""
        n = self.data.size
        if n <= max_points:
            return self
        s = int(math.ceil((n / max_points) ** (1 / 3)))
        v = Volume(**{**self.__dict__})
        v.data = np.ascontiguousarray(self.data[::s, ::s, ::s])
        v.axes = self.axes * s
        v.meta = {**self.meta, "coarsened": s}
        return v

    # -------------------------------------------------------------- numbers
    def stats(self) -> dict:
        d = self.data
        out = {"min": float(d.min()), "max": float(d.max()), "points": int(d.size),
               "integral": float(d.sum() * self.dv)}
        if self.kind in ("orbital", "difference", "spin"):
            out["norm"] = float((d * d).sum() * self.dv) if self.kind == "orbital" else None
        return out

    def edge_max(self) -> float:
        """Largest |value| on the faces of the box: surfaces drawn below it are cut by the box."""
        d = np.abs(self.data)
        if self.cell is not None:   # periodic grids have no edge
            return 0.0
        return float(max(d[0].max(), d[-1].max(), d[:, 0].max(), d[:, -1].max(), d[:, :, 0].max(), d[:, :, -1].max()))

    def suggest_isovalue(self) -> float:
        """A sensible first isovalue for the kind of grid."""
        d = self.data
        if self.kind == "orbital":
            # 0.03 a.u. is the usual choice for a normalised orbital; fall back to
            # the value that encloses 85% of |psi|^2 when the grid is not normalised
            norm = float((d * d).sum() * self.dv)
            if 0.5 < norm < 1.5:
                return 0.03
            return enclosing_isovalue(np.abs(d), d * d, 0.85)
        if self.kind == "density":
            return 0.001 if self.units == "a.u." else float(np.percentile(d, 90))
        if self.kind in ("partial", "spin"):
            w = np.abs(d)
            return enclosing_isovalue(w, w, 0.8)
        if self.kind == "difference":
            w = np.abs(d)
            return enclosing_isovalue(w, w, 0.6)
        if self.kind == "elf":
            return 0.75
        return float(np.percentile(np.abs(d), 95))


def enclosing_isovalue(values: np.ndarray, weights: np.ndarray, fraction: float) -> float:
    """Largest c such that the points with values >= c hold ``fraction`` of the weights."""
    v = values.ravel()
    w = weights.ravel()
    total = w.sum()
    if total <= 0 or not np.isfinite(total):
        return float(np.percentile(v, 95))
    order = np.argsort(v)[::-1]
    cum = np.cumsum(w[order])
    k = int(np.searchsorted(cum, fraction * total))
    k = min(k, v.size - 1)
    c = float(v[order[k]])
    # three significant figures read better on a slider
    return float(f"{c:.3g}") if c > 0 else c


# ===================================================================== cube files
_MO_LABEL = re.compile(r"(?<![a-z])(homo|lumo)(?:\s*([+-])\s*(\d+)|[_ ]?([mp])(\d+))?(?![a-z])", re.I)


def read_cube(text: str, name: str = "") -> list[Volume]:
    """Read a Gaussian cube file. Returns one volume per orbital (usually one)."""
    lines = text.splitlines()
    if len(lines) < 7:
        raise ValueError("This file is too short to be a cube file.")
    title = (lines[0].strip() + " " + lines[1].strip()).strip()
    try:
        head = lines[2].split()
        natoms = int(head[0])
        origin = np.array([float(x) for x in head[1:4]])
        nval = int(head[4]) if len(head) > 4 else 1
        n, axes = [], []
        for k in range(3):
            parts = lines[3 + k].split()
            n.append(int(parts[0]))
            axes.append([float(x) for x in parts[1:4]])
    except (ValueError, IndexError) as exc:
        raise ValueError("This does not look like a cube file (lines 3-6 should give the atom count, origin and grid).") from exc
    axes = np.array(axes)
    if any(x < 0 for x in n):
        # a negative point count means the axes are in angstrom
        axes = axes / BOHR
        origin = origin / BOHR
        n = [abs(x) for x in n]
    multi = natoms < 0
    natoms = abs(natoms)
    numbers, charges, coords = [], [], []
    for line in lines[6:6 + natoms]:
        p = line.split()
        numbers.append(int(float(p[0])))
        charges.append(float(p[1]))
        coords.append([float(x) for x in p[2:5]])
    pos = 6 + natoms
    mo_ids: list[int] = []
    rest = lines[pos:]
    if multi:
        # orbital list: "nmo i1 i2 ..." possibly over several lines
        tokens: list[str] = []
        idx = 0
        while True:
            tokens += rest[idx].split()
            idx += 1
            if len(tokens) >= 1 and len(tokens) >= int(tokens[0]) + 1:
                break
        nmo = int(tokens[0])
        mo_ids = [int(t) for t in tokens[1:1 + nmo]]
        rest = rest[idx:]
        nval = nmo
    flat = np.array(" ".join(rest).split(), dtype=float)
    npts = n[0] * n[1] * n[2]
    if flat.size < npts * nval:
        raise ValueError(f"The cube file is cut short: expected {npts * nval} values, found {flat.size}.")
    flat = flat[:npts * nval].reshape(npts, nval)
    kind, label, mo = _guess_kind(title, name)
    out = []
    for j in range(nval):
        v = Volume(
            data=np.ascontiguousarray(flat[:, j].reshape(n)),
            origin=origin, axes=axes,
            numbers=np.array(numbers, int), coords=np.array(coords, float).reshape(-1, 3),
            charges=np.array(charges, float), kind=kind, title=title,
        )
        if multi:
            v.kind, v.mo, v.label = "orbital", mo_ids[j], f"MO {mo_ids[j]}"
        else:
            v.label, v.mo = label, mo
        if v.kind == "esp":
            v.units = "a.u. (hartree/e)"
        out.append(v)
    return out


def _guess_kind(title: str, name: str) -> tuple[str, str, int | None]:
    t = f"{title} {name}".lower()
    label, mo = "", None
    m = _MO_LABEL.search(f"{name} {title}")
    if m:
        sign = m.group(2) or {"m": "-", "p": "+"}.get((m.group(4) or "").lower(), "")
        num = m.group(3) or m.group(5)
        label = m.group(1).upper() + (f"{sign}{num}" if sign and num and num != "0" else "")
    m2 = re.search(r"\bmo[ _=-]*(\d+)", t)
    if m2:
        mo = int(m2.group(1))
        label = label or f"MO {mo}"
    if re.search(r"potential|\besp\b|_esp|esp_|\.esp|mep|elpot|vpot", t):
        return "esp", label, mo
    if label or re.search(r"orbital|\bmo\b|mo coefficients|\bmo\d", t):
        return "orbital", label, mo
    if re.search(r"spin", t):
        return "spin", label, mo
    if re.search(r"diff|delta|drho|cdd", t):
        return "difference", label, mo
    if re.search(r"dens|rho|charge|eldens|\bscf\b", t):
        return "density", label, mo
    return "other", label, mo


def to_cube(v: Volume, comment: str = "") -> str:
    """Write a volume as Gaussian cube text (bohr). Orbitals keep their sign."""
    buf = io.StringIO()
    buf.write((v.title or "Reticore Studio").replace("\n", " ")[:78] + "\n")
    buf.write((comment or f"{KINDS.get(v.kind, v.kind)} {v.label}").strip()[:78] + "\n")
    n = v.shape
    charges = v.charges if v.charges is not None and len(v.charges) == len(v.numbers) else v.numbers
    buf.write(f"{len(v.numbers):5d}{v.origin[0]:12.6f}{v.origin[1]:12.6f}{v.origin[2]:12.6f}\n")
    for k in range(3):
        a = v.axes[k]
        buf.write(f"{n[k]:5d}{a[0]:12.6f}{a[1]:12.6f}{a[2]:12.6f}\n")
    for z, q, c in zip(v.numbers, charges, v.coords):
        buf.write(f"{int(z):5d}{float(q):12.6f}{c[0]:12.6f}{c[1]:12.6f}{c[2]:12.6f}\n")
    rows = v.data.reshape(n[0] * n[1], n[2])
    full, rem = divmod(n[2], 6)
    fmt6 = " ".join(["%12.5E"] * 6) + "\n"
    for row in rows:
        parts = [fmt6 * full % tuple(row[: 6 * full])] if full else []
        if rem:
            parts.append(" ".join(["%12.5E"] * rem) % tuple(row[6 * full:]) + "\n")
        buf.write("".join(parts))
    return buf.getvalue()


# ===================================================================== VASP grids
_VASP_KIND = [
    ("PARCHG", "partial"), ("AECCAR", "density"), ("CHGCAR", "density"), ("CHG", "density"),
    ("LOCPOT", "potential"), ("ELFCAR", "elf"),
]


def vasp_kind(name: str) -> str:
    up = name.upper()
    for key, kind in _VASP_KIND:
        if key in up:
            return kind
    return "density"


def looks_like_vasp(text: str) -> bool:
    lines = text.splitlines()
    if len(lines) < 9:
        return False
    try:
        float(lines[1].split()[0])
        for k in (2, 3, 4):
            [float(x) for x in lines[k].split()[:3]]
    except (ValueError, IndexError):
        return False
    return True


def read_vasp_grid(text: str, name: str = "CHGCAR", kind: str | None = None) -> list[Volume]:
    """Read a VASP volumetric file (CHGCAR format). The first block is the total;
    a spin-polarised file also gives the magnetisation density as a second volume."""
    lines = text.splitlines()
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[k].split()[:3]] for k in (2, 3, 4)])
    if scale < 0:  # a negative scale is the cell volume
        scale = (abs(scale) / abs(np.linalg.det(lat))) ** (1 / 3)
    lat = lat * scale
    pos = 5
    toks = lines[pos].split()
    if not all(t.lstrip("-").isdigit() for t in toks):
        species = [re.sub(r"[^A-Za-z].*$", "", t) for t in toks]
        pos += 1
        counts = [int(t) for t in lines[pos].split()]
    else:
        counts = [int(t) for t in toks]
        # VASP 4 file: species are on the comment line, if anywhere
        species = lines[0].split()[: len(counts)]
    pos += 1
    if lines[pos].strip()[:1].lower() == "s":  # selective dynamics
        pos += 1
    direct = lines[pos].strip()[:1].lower() not in ("c", "k")
    pos += 1
    nat = sum(counts)
    xyz = np.array([[float(x) for x in lines[pos + i].split()[:3]] for i in range(nat)])
    pos += nat
    cart = xyz @ lat if direct else xyz * scale
    nums = _numbers()
    symbols = []
    for s, c in zip(species, counts):
        symbols += [s] * c
    numbers = np.array([nums.get(s, 0) for s in symbols], int)

    kind = kind or vasp_kind(name)
    vol_ang = abs(float(np.linalg.det(lat)))
    blocks = []
    while pos < len(lines) and len(blocks) < 2:
        while pos < len(lines) and not lines[pos].split():
            pos += 1
        if pos >= len(lines):
            break
        try:
            grid = [int(x) for x in lines[pos].split()[:3]]
            if len(grid) != 3:
                raise ValueError
        except ValueError:
            pos += 1
            continue
        pos += 1
        npts = grid[0] * grid[1] * grid[2]
        vals: list[str] = []
        while len(vals) < npts and pos < len(lines):
            vals += lines[pos].split()
            pos += 1
        if len(vals) < npts:
            break
        arr = np.array(vals[:npts], float).reshape(grid[::-1]).transpose(2, 1, 0)  # x runs fastest in the file
        blocks.append((grid, np.ascontiguousarray(arr)))
        # skip augmentation occupancies (CHGCAR) until the next grid line
        while pos < len(lines):
            p = lines[pos].split()
            if len(p) == 3 and all(t.isdigit() for t in p) and [int(t) for t in p] == grid:
                break
            pos += 1
    if not blocks:
        raise ValueError(f"No grid data found in {name or 'this file'}.")
    out = []
    for b, (grid, arr) in enumerate(blocks):
        units = "a.u."
        if kind in ("density", "partial", "difference", "spin"):
            arr = arr / vol_ang * BOHR ** 3   # rho*V (e) -> e/bohr^3
            units = "e/bohr^3"
        elif kind == "potential":
            units = "eV"
        elif kind == "elf":
            units = ""
        axes = lat / np.array(grid)[:, None] / BOHR
        v = Volume(data=arr, origin=np.zeros(3), axes=axes, numbers=numbers,
                   coords=cart / BOHR, kind=kind if b == 0 else "spin",
                   title=lines[0].strip(), units=units, cell=lat,
                   label=(name.split("/")[-1] if b == 0 else "magnetisation"))
        if b == 0 and kind == "partial":
            m = re.search(r"PARCHG\.(\d+)", name.upper())
            if m:
                v.mo = int(m.group(1))
                v.label = f"band {v.mo}"
        out.append(v)
    return out


def read_volume(text: str, name: str = "") -> list[Volume]:
    """Read any supported grid, choosing the reader from the name and contents."""
    up = name.upper()
    if up.endswith((".CUBE", ".CUB")) or not looks_like_vasp(text):
        return read_cube(text, name)
    return read_vasp_grid(text, name)


# ===================================================================== maths
def resample(src: Volume, onto: Volume) -> np.ndarray:
    """Values of ``src`` at the grid points of ``onto`` (trilinear; 0 outside)."""
    if src.same_grid(onto):
        return src.data
    from scipy.ndimage import map_coordinates
    pts = onto.points()
    frac = np.linalg.solve(src.axes.T, (pts - src.origin).T)  # voxel coordinates in src
    periodic = src.cell is not None
    mode = "grid-wrap" if periodic else "constant"
    vals = map_coordinates(src.data, frac, order=1, mode=mode, cval=0.0)
    return vals.reshape(onto.shape)


def esp_on_density(density: Volume, esp: Volume, isovalue: float = 0.001) -> dict:
    """ESP values on the density isosurface: range for the colour bar."""
    pot = resample(esp, density)
    rho = density.data
    # points next to the surface: density within a factor of ~1.5 of the isovalue
    near = (rho > isovalue / 1.5) & (rho < isovalue * 1.5)
    if near.sum() < 20:
        near = np.abs(rho - isovalue) <= np.percentile(np.abs(rho - isovalue), 1)
    vals = pot[near]
    lo, hi = float(vals.min()), float(vals.max())
    p2, p98 = float(np.percentile(vals, 2)), float(np.percentile(vals, 98))
    out = {"min": lo, "max": hi, "p2": p2, "p98": p98, "points": int(near.sum()), "data": pot}
    if density.edge_max() >= isovalue:
        out["warning"] = ("The density surface reaches the edge of the cube box, so it is cut open there. "
                          "Make the cubes with a larger box (Gaussian cubegen picks one automatically; "
                          "ORCA: larger min/max in %plots; PySCF: margin=6 or more).")
    return out


def difference(whole: Volume, parts: list[Volume]) -> Volume:
    """Charge-density difference: whole minus the sum of the parts, on the whole's grid."""
    if not parts:
        raise ValueError("Add at least one fragment (A and B) to subtract.")
    d = whole.data.copy()
    for p in parts:
        if p.shape != whole.shape:
            raise ValueError(
                f"The grids differ ({'x'.join(map(str, p.shape))} vs {'x'.join(map(str, whole.shape))}). "
                "Run the fragments in the same cell with the same ENCUT/grid (VASP: set NGXF/NGYF/NGZF) "
                "or the same cube settings.")
        d -= p.data
    return Volume(data=d, origin=whole.origin, axes=whole.axes, numbers=whole.numbers,
                  coords=whole.coords, charges=whole.charges, kind="difference",
                  title="Density difference", units=whole.units, cell=whole.cell,
                  label="Δρ = AB − " + " − ".join(chr(65 + i) for i in range(len(parts))))


def planar_average(v: Volume, axis: int = 2) -> dict:
    """Plane-averaged profile along one grid axis and the charge displaced up to each plane.

    Returns positions in angstrom, the line density (electrons per angstrom along
    the axis) and its running integral Δq(z) in electrons.
    """
    n = v.shape[axis]
    step = float(np.linalg.norm(v.axes[axis])) * BOHR             # angstrom
    other = tuple(k for k in range(3) if k != axis)
    # electrons in each slab = sum * dV(bohr^3); divide by slab thickness for a line density
    slab = v.data.sum(axis=other) * v.dv
    line = slab / step
    z = np.arange(n) * step + float(v.origin @ v.axes[axis] / np.linalg.norm(v.axes[axis])) * BOHR
    return {"z": z.round(5).tolist(), "line": line.round(8).tolist(),
            "cumulative": np.cumsum(slab).round(8).tolist(), "step": step,
            "axis": "abc"[axis] if v.cell is not None else "xyz"[axis]}


# ===================================================================== for the page
def describe(v: Volume, max_points: int = 2_000_000) -> dict:
    """JSON for the page: atoms in angstrom, stats, a first isovalue and cube text."""
    show = v.coarsened(max_points)
    st = v.stats()
    out = {
        "kind": v.kind, "kind_label": KINDS.get(v.kind, v.kind), "label": v.label, "title": v.title,
        "units": v.units, "mo": v.mo, "energy": v.energy,
        "symbols": v.symbols(), "positions": (v.coords * BOHR).round(5).tolist(),
        "cell": None if v.cell is None else np.round(v.cell, 5).tolist(),
        "shape": list(v.shape), "shown_shape": list(show.shape),
        "coarsened": show.meta.get("coarsened", 1),
        "stats": st, "isovalue": v.suggest_isovalue(), "edge_max": v.edge_max(),
        # no trailing newline: 3Dmol.js would read it as one extra (NaN) value
        "cube": to_cube(show).rstrip(),
    }
    out.update({k: val for k, val in v.meta.items() if k in ("spin", "homo", "occupation", "source")})
    return out
