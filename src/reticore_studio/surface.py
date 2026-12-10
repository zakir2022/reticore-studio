# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Work functions and band alignment from slab calculations.

The Surface tab reads the electrostatic potential written by a slab
calculation, averages it over the planes normal to the surface, finds the
vacuum level and the Fermi level, and reports the work function

    Φ = V_vacuum − E_F

for each side of the slab. With a dipole correction (VASP ``LDIPOL``/
``IDIPOL``, Quantum ESPRESSO ``tefield``/``dipfield``) the two vacuum
regions sit at different potentials and the two faces get their own work
functions; the step between them gives the slab's dipole moment.

Files it reads:

* VASP ``LOCPOT`` (written with ``LVHAR = .TRUE.``: ionic + Hartree
  potential, in eV).
* Gaussian cube files, e.g. from Quantum ESPRESSO ``pp.x`` with
  ``plot_num = 11`` (V_bare + V_H) and ``output_format = 6``. pp.x writes
  potentials in Rydberg.
* The ``avg.dat`` written by Quantum ESPRESSO ``average.x`` (z in bohr,
  planar and macroscopic averages in Rydberg).

The band-alignment part takes band edges (or a metal's work function)
against the vacuum level for several materials, and works out band offsets,
heterojunction types and Schottky–Mott barriers.
"""

from __future__ import annotations

import gzip
import math
import re
from dataclasses import dataclass, field

import numpy as np
from ase import Atoms
from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from pydantic import BaseModel, Field

#: CODATA 2018
RY_EV = 13.605693122994
HA_EV = 27.211386245988
BOHR_A = 0.529177210903
#: vacuum permittivity in e / (V Å)
EPS0 = 0.0055263494
#: one e·Å in debye
EA_DEBYE = 4.80320471

UNITS = {"eV": 1.0, "Ry": RY_EV, "Ha": HA_EV}

#: Absolute potential of the standard hydrogen electrode (eV below vacuum),
#: and the water-oxidation potential 1.23 V above it.
SHE_VACUUM = -4.44
O2_H2O = 1.23
NERNST = 0.0591


# --------------------------------------------------------------------- reading


@dataclass
class Grid:
    """A potential on a 3D grid, with the structure that goes with it."""

    data: np.ndarray            # shape (n1, n2, n3), already in eV
    cell: np.ndarray            # 3x3, Å
    atoms: Atoms | None = None
    source: str = ""
    notes: list[str] = field(default_factory=list)


@dataclass
class Profile:
    """A potential averaged over planes, along the surface normal."""

    z: np.ndarray               # Å, along the normal, starting at 0
    v: np.ndarray               # eV, planar average
    length: float               # Å, period along the normal
    area: float | None = None   # Å², in-plane cell area
    atoms_z: np.ndarray | None = None   # atom heights along the normal, Å
    macro: np.ndarray | None = None     # macroscopic average if the file had one
    axis: int = 2
    atoms: Atoms | None = None
    source: str = ""
    notes: list[str] = field(default_factory=list)


def _text(data: bytes | str) -> str:
    if isinstance(data, str):
        return data
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return data.decode(errors="replace")


def _floats(text: str, count: int) -> np.ndarray:
    """Read ``count`` numbers from whitespace-separated text, quickly."""
    # Fortran may write 1.0D+01; numpy wants 1.0E+01
    if "D" in text[:2000] or "d" in text[:2000]:
        text = text.replace("D", "E").replace("d", "e")
    arr = np.array(text.split()[:count], dtype=float)
    if arr.size < count:
        raise ValueError(f"the file ends early: expected {count} grid values, found {arr.size}")
    return arr


def read_locpot(data: bytes | str) -> Grid:
    """Read a VASP LOCPOT (CHGCAR layout). Values are in eV.

    Only the first block is read; a spin-polarised LOCPOT repeats the grid
    for the second spin, and the electrostatic part is the same in both.
    """
    lines = _text(data).splitlines()
    if len(lines) < 10:
        raise ValueError("too short for a LOCPOT")
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[i].split()[:3]] for i in (2, 3, 4)])
    if scale < 0:  # a negative scale is the cell volume
        scale = (-scale / abs(np.linalg.det(lat))) ** (1 / 3)
    cell = lat * scale
    i = 5
    symbols: list[str] | None = None
    if not lines[i].split()[0].lstrip("-").isdigit():
        symbols = [s.split("/")[0].split("_")[0] for s in lines[i].split()]
        i += 1
    counts = [int(x) for x in lines[i].split()]
    i += 1
    if symbols is None:  # VASP 4: names only in the first line, if at all
        names = lines[0].split()
        symbols = names[: len(counts)] if len(names) >= len(counts) else ["X"] * len(counts)
    if lines[i].strip()[:1] in "sS":
        i += 1
    direct = lines[i].strip()[:1] in "dD"
    i += 1
    nat = sum(counts)
    pos = np.array([[float(x) for x in lines[i + k].split()[:3]] for k in range(nat)])
    i += nat
    while i < len(lines) and not lines[i].strip():
        i += 1
    dims = [int(x) for x in lines[i].split()[:3]]
    n = dims[0] * dims[1] * dims[2]
    body = "\n".join(lines[i + 1 : i + 2 + n // 5 + 2])
    flat = _floats(body, n)
    data3 = flat.reshape(dims[2], dims[1], dims[0]).transpose(2, 1, 0)  # x runs fastest

    syms = [s for s, c in zip(symbols, counts) for _ in range(c)]
    try:
        if direct:
            atoms = Atoms(syms, scaled_positions=pos, cell=cell, pbc=True)
        else:
            atoms = Atoms(syms, positions=pos * scale, cell=cell, pbc=True)
    except Exception:
        atoms = None
    return Grid(data3, cell, atoms, "VASP LOCPOT")


def read_cube(data: bytes | str, unit: str = "Ry") -> Grid:
    """Read a Gaussian cube file. ``unit`` is the unit of the values."""
    lines = _text(data).splitlines()
    head = lines[2].split()
    nat = int(head[0])
    origin = np.array([float(x) for x in head[1:4]])
    dims, vecs = [], []
    for k in range(3):
        p = lines[3 + k].split()
        dims.append(int(p[0]))
        vecs.append([float(x) for x in p[1:4]])
    vecs = np.array(vecs)
    to_a = BOHR_A if all(d > 0 for d in dims) else 1.0
    dims = [abs(d) for d in dims]
    cell = vecs * np.array(dims)[:, None] * to_a
    i = 6
    nums, pos = [], []
    for _ in range(abs(nat)):
        p = lines[i].split()
        nums.append(int(float(p[0])))
        pos.append([float(x) for x in p[2:5]])
        i += 1
    if nat < 0:  # orbital cube: one more line with the orbital numbers
        i += 1
    n = dims[0] * dims[1] * dims[2]
    flat = _floats("\n".join(lines[i:]), n)
    data3 = flat.reshape(dims) * UNITS[unit]  # z runs fastest: C order
    atoms = None
    if nums:
        try:
            atoms = Atoms(numbers=nums, positions=(np.array(pos) - origin) * to_a, cell=cell, pbc=True)
        except Exception:
            atoms = None
    return Grid(data3, cell, atoms, "cube file", [f"Cube values read as {unit}."])


def read_avg(data: bytes | str, unit: str = "Ry") -> Profile:
    """Read the ``avg.dat`` from Quantum ESPRESSO ``average.x``.

    Columns: z (bohr), planar average, macroscopic average (both in Ry).
    """
    rows = []
    for line in _text(data).splitlines():
        p = line.split()
        if len(p) >= 2:
            try:
                rows.append([float(x.replace("D", "E")) for x in p[:3]])
            except ValueError:
                continue
    if len(rows) < 20:
        raise ValueError("no columns of numbers found")
    arr = np.array(rows)
    z = arr[:, 0] * BOHR_A
    dz = float(np.median(np.diff(z)))
    v = arr[:, 1] * UNITS[unit]
    macro = arr[:, 2] * UNITS[unit] if arr.shape[1] >= 3 else None
    # average.x writes both ends of the period; drop the repeated last point
    if np.isclose(v[0], v[-1]) and len(v) > 2:
        z, v = z[:-1], v[:-1]
        macro = macro[:-1] if macro is not None else None
    return Profile(
        z=z - z[0], v=v, length=len(z) * dz, macro=macro, source="average.x output",
        notes=[f"Values read as {unit}; z read in bohr."],
    )


def sniff(name: str, data: bytes) -> str:
    """Guess the kind of potential file: locpot, cube or avg."""
    low = name.lower()
    head = _text(data[:4000])
    if "locpot" in low or "chgcar" in low or "parchg" in low:
        return "locpot"
    if low.endswith((".cube", ".cub")):
        return "cube"
    if low.endswith((".dat", ".avg", ".txt")) or "avg" in low:
        return "avg"
    lines = head.splitlines()
    # cube: line 3 starts with an integer atom count and three floats
    try:
        if len(lines[2].split()) >= 4 and int(lines[2].split()[0]) != 0 and len(lines[3].split()) == 4:
            return "cube"
    except (ValueError, IndexError):
        pass
    try:
        float(lines[1].split()[0])
        [float(x) for x in lines[2].split()[:3]]
        return "locpot"
    except (ValueError, IndexError):
        return "avg"


def read_potential(name: str, data: bytes, unit: str = "auto") -> Grid | Profile:
    kind = sniff(name, data)
    if kind == "locpot":
        g = read_locpot(data)
        if unit not in ("auto", "eV"):
            g.data = g.data * UNITS[unit]
            g.notes.append(f"Values scaled from {unit} to eV.")
        return g
    if kind == "cube":
        return read_cube(data, "Ry" if unit == "auto" else unit)
    return read_avg(data, "Ry" if unit == "auto" else unit)


# --------------------------------------------------------------------- averages


def normal_axis(cell: np.ndarray, atoms: Atoms | None = None) -> int:
    """The cell axis along the vacuum: the one with the largest empty gap."""
    if atoms is None or len(atoms) == 0:
        return int(np.argmax(np.linalg.norm(cell, axis=1)))
    best, axis = -1.0, 2
    frac = atoms.get_scaled_positions(wrap=True)
    for k in range(3):
        s = np.sort(frac[:, k])
        gaps = np.diff(np.append(s, s[0] + 1.0))
        g = gaps.max() * _height(cell, k)
        if g > best:
            best, axis = g, k
    return axis


def _height(cell: np.ndarray, axis: int) -> float:
    """Spacing between the lattice planes normal to ``axis`` (Å)."""
    a, b = [cell[k] for k in range(3) if k != axis]
    n = np.cross(a, b)
    return float(abs(np.dot(cell[axis], n)) / np.linalg.norm(n))


def planar_profile(grid: Grid, axis: int | None = None) -> Profile:
    """Average the grid over the planes normal to ``axis``."""
    if axis is None:
        axis = normal_axis(grid.cell, grid.atoms)
    others = tuple(k for k in range(3) if k != axis)
    v = grid.data.mean(axis=others)
    length = _height(grid.cell, axis)
    a, b = [grid.cell[k] for k in others]
    area = float(np.linalg.norm(np.cross(a, b)))
    n = len(v)
    z = np.arange(n) * length / n
    atoms_z = None
    if grid.atoms is not None and len(grid.atoms):
        atoms_z = grid.atoms.get_scaled_positions(wrap=True)[:, axis] * length
    notes = list(grid.notes)
    angle = _angle_to_plane(grid.cell, axis)
    if angle > 1.0:
        notes.append(
            f"The {'abc'[axis]} axis is {angle:.1f}° off the surface normal; "
            "distances are measured along the normal."
        )
    return Profile(z, v, length, area, atoms_z, None, axis, grid.atoms, grid.source, notes)


def _angle_to_plane(cell: np.ndarray, axis: int) -> float:
    a, b = [cell[k] for k in range(3) if k != axis]
    n = np.cross(a, b)
    c = cell[axis]
    cosang = abs(np.dot(c, n)) / (np.linalg.norm(c) * np.linalg.norm(n))
    return math.degrees(math.acos(min(1.0, cosang)))


def macro_average(v: np.ndarray, dz: float, window: float, window2: float | None = None) -> np.ndarray:
    """Macroscopic average: a periodic running mean over ``window`` Å.

    With ``window2`` the result is averaged a second time, which removes the
    oscillations of both materials at an interface with two periods.
    """
    out = np.asarray(v, float)
    for w in (window, window2):
        if not w or w <= 0:
            continue
        n = len(out)
        half = w / dz / 2  # half-width in grid steps
        if half < 0.5:
            continue
        # box of exactly w: full weight inside, fractional weight at the two edges
        m = np.minimum(np.arange(n), n - np.arange(n))
        kern = np.clip(half + 0.5 - m, 0.0, 1.0)
        kern /= kern.sum()
        out = np.real(np.fft.ifft(np.fft.fft(out) * np.fft.fft(kern)))
    return out


def layer_spacing(atoms_z: np.ndarray | None, tol: float = 0.5, max_gap: float = 4.5) -> float | None:
    """Typical distance between atomic layers, for the averaging window."""
    if atoms_z is None or len(atoms_z) < 2:
        return None
    z = np.sort(atoms_z)
    layers = [z[0]]
    for x in z[1:]:
        if x - layers[-1] > tol:
            layers.append(x)
    gaps = np.diff(layers)
    gaps = gaps[gaps < max_gap]
    if not len(gaps):
        return None
    return float(np.median(gaps))


# --------------------------------------------------------------------- vacuum


def _runs(mask: np.ndarray) -> list[tuple[int, int]]:
    """Contiguous True runs of a periodic mask, as (start, length)."""
    n = len(mask)
    if mask.all():
        return [(0, n)]
    if not mask.any():
        return []
    start = int(np.argmin(mask))  # begin the scan on a False point
    runs, cur = [], None
    for k in range(1, n + 1):
        i = (start + k) % n
        if mask[i]:
            if cur is None:
                cur = [i, 0]
            cur[1] += 1
        elif cur is not None:
            runs.append(tuple(cur))
            cur = None
    if cur is not None:
        runs.append(tuple(cur))
    return runs


def find_vacuum(z: np.ndarray, v: np.ndarray, length: float, slope_tol: float = 0.05,
                min_width: float = 1.5) -> list[dict]:
    """Flat, high regions of the planar average: the vacuum plateaus.

    Returns up to two plateaus, longest first. Each has its start and end
    (Å), the level (mean over the middle 60 %, eV) and the spread of the
    potential there (eV).
    """
    n = len(v)
    dz = length / n
    grad = (np.roll(v, -1) - np.roll(v, 1)) / (2 * dz)
    lo, hi = float(v.min()), float(v.max())
    high = v > hi - 0.3 * (hi - lo)
    best: list[dict] = []
    for tol in (slope_tol, slope_tol * 2, slope_tol * 4):
        mask = (np.abs(grad) < tol) & high
        runs = [r for r in _runs(mask) if r[1] * dz >= min_width]
        if runs:
            break
    runs.sort(key=lambda r: -r[1])
    for start, cnt in runs[:2]:
        idx = (start + np.arange(cnt)) % n
        cut = int(round(cnt * 0.2))
        core = idx[cut : cnt - cut] if cnt - 2 * cut >= 2 else idx
        best.append({
            "start": float(start * dz),
            "end": float(((start + cnt - 1) % n) * dz),
            "width": float(cnt * dz),
            "level": float(np.mean(v[core])),
            "spread": float(np.ptp(v[core])),
            "_start_i": int(start), "_n": int(cnt),
        })
    if len(best) == 2:
        # a second plateau that is only a short flat spot next to a long one
        # (e.g. a van der Waals gap) is not vacuum
        if best[1]["width"] < 0.25 * best[0]["width"] and abs(best[1]["level"] - best[0]["level"]) > 1.0:
            best = best[:1]
    return best


def _side_labels(plateaus: list[dict], n: int, dz: float) -> list[str]:
    """Which face each vacuum plateau belongs to.

    Walking along +normal from the end of a plateau, the slab comes next for
    the vacuum below the slab, and the other plateau (across the dipole
    step) comes next for the vacuum above it.
    """
    if len(plateaus) == 1:
        return ["both faces"]
    a, b = plateaus
    def gap_after(p, q):
        end = (p["_start_i"] + p["_n"]) % n
        return ((q["_start_i"] - end) % n) * dz
    if gap_after(a, b) < gap_after(b, a):
        return ["top face", "bottom face"]
    return ["bottom face", "top face"]


# --------------------------------------------------------------------- Fermi level


def read_fermi(text: str) -> dict:
    """Fermi level (eV) and dipole settings from a VASP or QE output."""
    out: dict = {"efermi": None, "program": None, "dipole": None, "note": None}
    m = re.findall(r"E-fermi\s*:\s*(-?\d+\.\d+)", text)
    if m:
        out.update(efermi=float(m[-1]), program="VASP")
        ld = re.search(r"LDIPOL\s*=\s*([TF])", text)
        idp = re.search(r"IDIPOL\s*=\s*(\d)", text)
        if ld:
            out["dipole"] = ld.group(1) == "T"
            if idp and out["dipole"]:
                out["dipole_axis"] = int(idp.group(1))
        return out
    m = re.findall(r'<i name="efermi">\s*(-?\d+\.\d+)', text)
    if m:
        out.update(efermi=float(m[-1]), program="VASP")
        return out
    m = re.findall(r"the Fermi energy is\s+(-?\d+\.\d+)\s*ev", text, re.I)
    if m:
        out.update(efermi=float(m[-1]), program="Quantum ESPRESSO")
    else:
        m = re.findall(r"the spin up/dw Fermi energies are\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", text, re.I)
        if m:
            up, dw = (float(x) for x in m[-1])
            out.update(efermi=max(up, dw), program="Quantum ESPRESSO",
                       note="Spin up/down Fermi levels differ; the higher one is used.")
        else:
            m = re.findall(r"highest occupied, lowest unoccupied level \(ev\):\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", text, re.I)
            if m:
                homo, lumo = (float(x) for x in m[-1])
                out.update(efermi=homo, program="Quantum ESPRESSO", vbm=homo, cbm=lumo,
                           note="Fixed occupations: the highest occupied level is used as E_F.")
            else:
                m = re.findall(r"highest occupied level \(ev\):\s+(-?\d+\.\d+)", text, re.I)
                if m:
                    out.update(efermi=float(m[-1]), program="Quantum ESPRESSO",
                               note="Fixed occupations: the highest occupied level is used as E_F.")
    if out["program"]:
        out["dipole"] = bool(re.search(r"Adding external electric field|dipole correction", text, re.I))
    return out


# --------------------------------------------------------------------- analysis


def analyse(z, v, length: float, efermi: float | None = None, window: float | None = None,
            window2: float | None = None, atoms_z=None, area: float | None = None,
            macro=None) -> dict:
    """Vacuum levels, work functions and the dipole step for one profile."""
    z = np.asarray(z, float)
    v = np.asarray(v, float)
    n = len(v)
    dz = length / n
    notes: list[str] = []
    atoms_z = None if atoms_z is None else np.asarray(atoms_z, float)

    auto = layer_spacing(atoms_z)
    if not window:
        window = auto
        if window:
            notes.append(f"Averaging window set to the layer spacing, {window:.3f} Å.")
    if window:
        macro = macro_average(v, dz, window, window2)
    elif macro is not None:
        macro = np.asarray(macro, float)
        notes.append("Macroscopic average taken from the file.")

    plateaus = find_vacuum(z, v, length)
    if not plateaus:
        raise ValueError(
            "No flat vacuum region was found. Check that this is a slab with "
            "vacuum along the chosen axis, and that the vacuum is thick enough (≥ 15 Å)."
        )
    labels = _side_labels(plateaus, n, dz)
    for p, lab in zip(plateaus, labels):
        p["side"] = lab
        if efermi is not None:
            p["work_function"] = p["level"] - efermi
        if p["spread"] > 0.05:
            notes.append(
                f"The vacuum on the {lab} is not quite flat (spread {p['spread']:.3f} eV): "
                "more vacuum, or a dipole correction, would help."
            )
        p.pop("_start_i"), p.pop("_n")

    out = {
        "z": np.round(z, 5).tolist(),
        "planar": np.round(v, 5).tolist(),
        "macro": None if macro is None else np.round(macro, 5).tolist(),
        "length": length,
        "window": window, "window2": window2, "auto_window": auto,
        "efermi": efermi,
        "plateaus": plateaus,
        "atoms_z": None if atoms_z is None else np.round(atoms_z, 4).tolist(),
        "notes": notes,
    }
    if len(plateaus) == 2:
        top = next(p for p in plateaus if p["side"].startswith("top"))
        bot = next(p for p in plateaus if p["side"].startswith("bottom"))
        dv = top["level"] - bot["level"]
        out["dipole_step"] = dv
        if area:
            mu = dv * area * EPS0  # e·Å
            out["dipole_moment"] = {"eA": mu, "debye": mu * EA_DEBYE, "area": area}
        if abs(dv) < 0.02:
            out["notes"].append("The two vacuum levels agree: the slab has no net dipole.")
    if efermi is not None:
        wfs = [p["work_function"] for p in plateaus]
        out["work_function"] = float(np.mean(wfs)) if len(wfs) == 2 and abs(wfs[0] - wfs[1]) < 0.02 else (wfs[0] if len(wfs) == 1 else None)
    if atoms_z is not None and len(atoms_z):
        # slab extent: the atoms, as one block around the periodic boundary
        s = np.sort(atoms_z % length)
        gaps = np.diff(np.append(s, s[0] + length))
        k = int(np.argmax(gaps))
        out["slab"] = {"bottom": float(s[(k + 1) % len(s)]), "top": float(s[k]),
                       "vacuum": float(gaps[k])}
        if gaps[k] < 15.0:
            out["notes"].append(
                f"Only {gaps[k]:.1f} Å of vacuum between the slab and its image; "
                "15–20 Å is safer for a flat vacuum level."
            )
    return out


def analyse_profile(p: Profile, efermi=None, window=None, window2=None) -> dict:
    res = analyse(p.z, p.v, p.length, efermi, window, window2, p.atoms_z, p.area, p.macro)
    res["axis"] = "abc"[p.axis]
    res["source"] = p.source
    res["notes"] = p.notes + res["notes"]
    return res


# --------------------------------------------------------------------- input flags


def slab_centre(atoms: Atoms, axis: int) -> float:
    """Fractional centre of the slab along ``axis``, across the periodic edge."""
    f = atoms.get_scaled_positions(wrap=True)[:, axis]
    s = np.sort(f)
    gaps = np.diff(np.append(s, s[0] + 1.0))
    k = int(np.argmax(gaps))
    lo = s[(k + 1) % len(s)]
    hi = s[k] if s[k] >= lo else s[k] + 1.0
    return float(((lo + hi) / 2) % 1.0)


def input_flags(atoms: Atoms | None, program: str = "vasp", axis: int | None = None,
                prefix: str = "slab") -> dict:
    """Input lines for a work-function run, with the dipole correction set up."""
    notes: list[str] = []
    centre = 0.5
    vac = None
    if atoms is not None and len(atoms) and atoms.pbc.any():
        if axis is None:
            axis = normal_axis(np.asarray(atoms.cell), atoms)
        centre = slab_centre(atoms, axis)
        f = np.sort(atoms.get_scaled_positions(wrap=True)[:, axis])
        vac = float(np.diff(np.append(f, f[0] + 1)).max() * _height(np.asarray(atoms.cell), axis))
        if vac < 15:
            notes.append(f"Only {vac:.1f} Å of vacuum: use 15–20 Å so the vacuum level is flat.")
    else:
        notes.append("No periodic slab loaded: the dipole centre is set to the cell middle.")
        if axis is None:
            axis = 2
    ax = "abc"[axis]
    if program == "vasp":
        dip = ["0.5", "0.5", "0.5"]
        dip[axis] = f"{centre:.4f}"
        text = "\n".join([
            "# Work function: write the electrostatic potential and correct the slab dipole",
            "PREC   = Accurate",
            "LVHAR  = .TRUE.     # LOCPOT holds ionic + Hartree potential (no xc); turns LVTOT off",
            "LDIPOL = .TRUE.     # correct the potential and forces for the slab dipole",
            f"IDIPOL = {axis + 1}           # dipole along the {ax} axis (surface normal)",
            f"DIPOL  = {' '.join(dip)}   # slab centre, fractional coordinates",
            "# optional: LVACPOTAV = .TRUE. prints the vacuum potential to OUTCAR",
            "#           (grep upper OUTCAR), in VASP versions that have this tag",
        ])
        notes += [
            "Read E_F from OUTCAR (E-fermi) of the same run.",
            "For a symmetric slab the dipole correction changes little, but it does no harm.",
            "Do not combine LVHAR with LVTOT: LVHAR switches LVTOT off.",
        ]
        return {"program": "VASP", "files": {"INCAR (add these lines)": text}, "notes": notes,
                "axis": ax, "centre": centre, "vacuum": vac}
    if program == "qe":
        eopreg = 0.05
        emax = (centre + 0.5) % 1.0
        # the field drops from emaxpos to emaxpos + eopreg; keep that inside (0, 1)
        emax = min(max(emax - eopreg / 2, 0.01), 0.99 - eopreg)
        pw = "\n".join([
            "&CONTROL",
            "  tefield  = .true.   ! needed for dipfield",
            "  dipfield = .true.   ! dipole correction (slab geometry only)",
            "/",
            "&SYSTEM",
            f"  edir    = {axis + 1}         ! along reciprocal vector b{axis + 1}: the surface normal",
            f"  emaxpos = {emax:.4f}    ! in the vacuum, away from the slab (crystal units)",
            f"  eopreg  = {eopreg:.2f}      ! width of the region where the sawtooth drops",
            "  eamp    = 0.0       ! no external field, only the dipole correction",
            "/",
        ])
        pp = "\n".join([
            "&INPUTPP",
            f"  prefix   = '{prefix}'",
            "  outdir   = './tmp'",
            "  filplot  = 'vbare_h.dat'",
            "  plot_num = 11        ! V_bare + V_H: electrostatic potential, no xc",
            "/",
            "&PLOT",
            "  iflag         = 3",
            "  output_format = 6    ! Gaussian cube: open it here",
            "  fileout       = 'potential.cube'",
            "/",
        ])
        avg = "\n".join([
            "1",
            "vbare_h.dat",
            "1.D0",
            "1000",
            f"{axis + 1}",
            "3.8           ! averaging window in bohr: the interlayer spacing",
        ])
        notes += [
            "Put emaxpos and the sawtooth region in the vacuum, where there is almost no charge.",
            "pp.x writes the potential in Rydberg; the Studio converts it to eV.",
            "Read E_F from the pw.x output of the same run (‘the Fermi energy is’).",
            "average.x (optional) writes avg.dat, which can also be opened here.",
        ]
        return {"program": "Quantum ESPRESSO",
                "files": {"pw.x input (add to the namelists)": pw, "pp.x input": pp,
                          "average.x input (optional)": avg},
                "notes": notes, "axis": ax, "centre": centre, "vacuum": vac}
    raise ValueError(f"Unknown program {program!r}: use vasp or qe")


# --------------------------------------------------------------------- band alignment


def redox_levels(pH: float = 0.0) -> dict:
    """Water reduction and oxidation levels against vacuum (eV) at a pH."""
    h = SHE_VACUUM + NERNST * pH
    return {"H+/H2": h, "O2/H2O": h - O2_H2O}


def band_alignment(materials: list[dict], pH: float | None = None) -> dict:
    """Band offsets, junction types and Schottky–Mott barriers.

    Each material is ``{"name", "kind": "semiconductor", "vbm", "cbm"}`` or
    ``{"name", "kind": "metal", "wf"}``, energies in eV against vacuum
    (band edges negative, work function positive).
    """
    mats = []
    for m in materials:
        name = str(m.get("name") or f"Material {len(mats) + 1}")
        kind = m.get("kind", "semiconductor")
        if kind == "metal":
            wf = float(m["wf"])
            if wf <= 0:
                raise ValueError(f"{name}: a work function is positive (eV)")
            mats.append({"name": name, "kind": "metal", "wf": wf, "ef": -wf})
        else:
            vbm, cbm = float(m["vbm"]), float(m["cbm"])
            if vbm > 0 or cbm > 0:
                raise ValueError(f"{name}: band edges are below the vacuum level, so negative (eV)")
            if cbm < vbm:
                raise ValueError(f"{name}: the CBM is below the VBM")
            mats.append({"name": name, "kind": "semiconductor", "vbm": vbm, "cbm": cbm,
                         "gap": cbm - vbm, "ip": -vbm, "ea": -cbm})
    pairs = []
    for i in range(len(mats)):
        for j in range(i + 1, len(mats)):
            a, b = mats[i], mats[j]
            if a["kind"] == b["kind"] == "semiconductor":
                dv, dc = b["vbm"] - a["vbm"], b["cbm"] - a["cbm"]
                if a["cbm"] < b["vbm"] or b["cbm"] < a["vbm"]:
                    typ, what = "III", "broken gap: electrons flow across without a barrier"
                elif (a["vbm"] <= b["vbm"] and a["cbm"] >= b["cbm"]) or (b["vbm"] <= a["vbm"] and b["cbm"] >= a["cbm"]):
                    inner = b if (a["vbm"] <= b["vbm"] and a["cbm"] >= b["cbm"]) else a
                    typ, what = "I", f"straddling: electrons and holes both gather in {inner['name']}"
                else:
                    e_side = a if a["cbm"] < b["cbm"] else b
                    h_side = a if a["vbm"] > b["vbm"] else b
                    typ, what = "II", f"staggered: electrons gather in {e_side['name']}, holes in {h_side['name']}"
                pairs.append({"a": a["name"], "b": b["name"], "kind": "heterojunction",
                              "dEv": dv, "dEc": dc, "type": typ, "detail": what})
            elif a["kind"] != b["kind"]:
                metal, semi = (a, b) if a["kind"] == "metal" else (b, a)
                phi_n = metal["wf"] - semi["ea"]
                phi_p = semi["ip"] - metal["wf"]
                if phi_n <= 0:
                    what = "Ohmic for electrons (no barrier)"
                elif phi_p <= 0:
                    what = "Ohmic for holes (no barrier)"
                elif phi_n < phi_p:
                    what = "n-type Schottky contact"
                else:
                    what = "p-type Schottky contact"
                pairs.append({"a": metal["name"], "b": semi["name"], "kind": "schottky",
                              "phi_n": phi_n, "phi_p": phi_p, "detail": what})
            else:
                pairs.append({"a": a["name"], "b": b["name"], "kind": "metal-metal",
                              "dwf": b["wf"] - a["wf"],
                              "detail": f"electrons flow from {a['name'] if a['wf'] < b['wf'] else b['name']} "
                                        "(lower work function) until the Fermi levels line up"})
    out: dict = {"materials": mats, "pairs": pairs,
                 "notes": ["Barriers use the Schottky–Mott rule: no interface dipole and no "
                           "Fermi-level pinning. Compute the interface itself for the real offset."]
                 if any(p["kind"] == "schottky" for p in pairs) else []}
    if pH is not None:
        out["redox"] = redox_levels(pH)
        out["pH"] = pH
        for m in mats:
            if m["kind"] == "semiconductor":
                r = out["redox"]
                m["splits_water"] = m["cbm"] > r["H+/H2"] and m["vbm"] < r["O2/H2O"]
    return out


# --------------------------------------------------------------------- HTTP API


# request bodies


class AnalyseReq(BaseModel):
    z: list[float]
    planar: list[float]
    length: float
    efermi: float | None = None
    window: float | None = None
    window2: float | None = None
    atoms_z: list[float] | None = None
    area: float | None = None


class SlabStructure(BaseModel):
    name: str | None = None
    symbols: list[str]
    positions: list[list[float]]
    cell: list[list[float]] | None = None
    pbc: list[bool] | bool | None = None


class FlagsReq(BaseModel):
    structure: SlabStructure | None = None
    program: str = "vasp"
    axis: str = "auto"


class AlignReq(BaseModel):
    materials: list[dict] = Field(default_factory=list)
    pH: float | None = None


def make_router():
    """Endpoints for the Surface tab, under ``/api/surface``."""
    from .model import from_dict, view_model

    router = APIRouter(prefix="/api/surface")

    def bad(exc: Exception) -> HTTPException:
        return HTTPException(400, str(exc))

    def opt_float(x) -> float | None:
        if x is None or str(x).strip() == "":
            return None
        return float(x)

    @router.post("/potential")
    async def potential(
        file: UploadFile = File(...),
        unit: str = Form("auto"),
        axis: str = Form("auto"),
        efermi: str = Form(""),
        window: str = Form(""),
        window2: str = Form(""),
    ):
        data = await file.read()
        name = file.filename or "LOCPOT"
        try:
            pot = read_potential(name, data, unit)
            if isinstance(pot, Grid):
                ax = None if axis == "auto" else "abc".index(axis)
                prof = planar_profile(pot, ax)
            else:
                prof = pot
            res = analyse_profile(prof, opt_float(efermi), opt_float(window), opt_float(window2))
        except HTTPException:
            raise
        except Exception as exc:
            raise HTTPException(400, f"Could not read {name}: {exc}") from exc
        res["filename"] = name
        res["area"] = prof.area
        res["structure"] = view_model(prof.atoms, name) if prof.atoms is not None else None
        return _json(res)


    @router.post("/analyse")
    def reanalyse(req: AnalyseReq):
        try:
            res = analyse(req.z, req.planar, req.length, req.efermi, req.window, req.window2,
                          req.atoms_z, req.area)
        except Exception as exc:
            raise bad(exc) from exc
        res["area"] = req.area
        return _json(res)

    @router.post("/fermi")
    async def fermi(file: UploadFile = File(...)):
        data = await file.read()
        out = read_fermi(_text(data))
        if out["efermi"] is None:
            raise HTTPException(400, f"No Fermi level found in {file.filename}. "
                                     "Use a VASP OUTCAR/vasprun.xml or a pw.x output.")
        return out



    @router.post("/flags")
    def flags(req: FlagsReq):
        try:
            atoms = from_dict(req.structure.model_dump()) if req.structure else None
            ax = None if req.axis == "auto" else "abc".index(req.axis)
            prefix = (req.structure.name if req.structure and req.structure.name else "slab")
            prefix = re.sub(r"\.(locpot|vasp|poscar|contcar|cif|cube|xyz|pwi|in)$", "", prefix, flags=re.I)
            prefix = re.sub(r"[^A-Za-z0-9_]+", "_", prefix)[:40] or "slab"
            return _json(input_flags(atoms, req.program, ax, prefix))
        except Exception as exc:
            raise bad(exc) from exc


    @router.post("/alignment")
    def alignment(req: AlignReq):
        try:
            return _json(band_alignment(req.materials, req.pH))
        except (KeyError, TypeError) as exc:
            raise HTTPException(400, f"Missing value: {exc}") from exc
        except Exception as exc:
            raise bad(exc) from exc

    return router


def _json(x):
    """numpy to Python, NaN and inf to None."""
    if isinstance(x, dict):
        return {str(k): _json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_json(v) for v in x]
    if isinstance(x, np.ndarray):
        return _json(x.tolist())
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (float, np.floating)):
        x = float(x)
        return x if math.isfinite(x) else None
    return x
