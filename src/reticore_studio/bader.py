# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Bader charges for the Orbitals tab.

Studio does not partition the density itself. It reads ``ACF.dat`` from the
Henkelman group's ``bader`` program (https://henkelmanlab.org/code/bader/,
a separate download), works out net atomic charges with the valence of each
element, and can run ``bader`` for you when it is installed on this computer.

Valence electrons (ZVAL) come from, in this order of preference:

* POTCAR or OUTCAR (VASP; ``ZVAL`` per species),
* the second column of a cube file (Gaussian and ORCA write the nuclear charge
  there, or the valence charge for atoms with an ECP),
* the atomic number (all-electron calculations).

Net charge = ZVAL - Bader population, so a positive number means the atom
lost electrons.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

BADER_URL = "https://henkelmanlab.org/code/bader/"
BADER_CITATION = [
    "W. Tang, E. Sanville, G. Henkelman, J. Phys.: Condens. Matter 21, 084204 (2009)",
    "E. Sanville, S. D. Kenny, R. Smith, G. Henkelman, J. Comput. Chem. 28, 899 (2007)",
    "G. Henkelman, A. Arnaldsson, H. Jónsson, Comput. Mater. Sci. 36, 354 (2006)",
    "M. Yu, D. R. Trinkle, J. Chem. Phys. 134, 064111 (2011)",
]


def parse_acf(text: str) -> dict:
    """Read ACF.dat. Returns atoms (index, x, y, z, population, min_dist, volume)
    and the totals printed at the bottom."""
    atoms = []
    totals: dict[str, float] = {}
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "-")):
            continue
        m = re.match(r"([A-Z ]+):\s*([-+0-9.Ee]+)", s)
        if m:
            totals[m.group(1).strip().lower().replace(" ", "_")] = float(m.group(2))
            continue
        p = s.split()
        if len(p) >= 5 and p[0].isdigit():
            try:
                vals = [float(x) for x in p[1:]]
            except ValueError:
                continue
            atoms.append({
                "index": int(p[0]), "x": vals[0], "y": vals[1], "z": vals[2],
                "population": vals[3],
                "min_dist": vals[4] if len(vals) > 4 else None,
                "volume": vals[5] if len(vals) > 5 else None,
            })
    if not atoms:
        raise ValueError("No atom rows found. Is this the ACF.dat written by bader?")
    return {"atoms": atoms, "totals": totals}


def _element_from_titel(t: str) -> str:
    # "PAW_PBE Fe_pv 06Sep2000" -> "Fe"; "PAW_PBE H1.25 07Sep2000" -> "H"
    parts = t.split()
    tok = parts[1] if len(parts) > 1 else parts[0]
    m = re.match(r"([A-Z][a-z]?)", tok)
    return m.group(1) if m else tok


def zval_from_potcar(text: str) -> list[tuple[str, float]]:
    """(element, ZVAL) for each species, in POTCAR order."""
    titels = re.findall(r"TITEL\s*=\s*(.+)", text)
    zvals = [float(x) for x in re.findall(r"ZVAL\s*=\s*([0-9.]+)", text)]
    if not titels or len(titels) != len(zvals):
        raise ValueError("Could not find TITEL and ZVAL for every species in this POTCAR.")
    return [(_element_from_titel(t), z) for t, z in zip(titels, zvals)]


def zval_from_outcar(text: str) -> list[tuple[str, float]]:
    """(element, ZVAL) for each species, from the OUTCAR header."""
    titels = re.findall(r"TITEL\s*=\s*(.+)", text)
    if not titels:
        titels = list(dict.fromkeys(re.findall(r"POTCAR:\s*(.+)", text)))
    # the line with every species' valence: "   ZVAL   =   8.00  6.00"
    zline = None
    for m in re.finditer(r"^\s*ZVAL\s*=\s*([0-9.\s]+)$", text, re.M):
        nums = m.group(1).split()
        if len(nums) == len(titels):
            zline = nums
    if zline is None:
        each = re.findall(r"ZVAL\s*=\s*([0-9.]+)", text)
        if len(each) >= len(titels):
            zline = each[: len(titels)]
    if not titels or zline is None:
        raise ValueError("Could not find the valence (ZVAL) of each species in this OUTCAR.")
    return [(_element_from_titel(t), float(z)) for t, z in zip(titels, zline)]


def zval_from_file(text: str, name: str = "") -> dict[str, float]:
    up = name.upper()
    if "OUTCAR" in up or "vasp.5" in text[:200].lower() or "vasp.6" in text[:200].lower():
        pairs = zval_from_outcar(text)
    else:
        try:
            pairs = zval_from_potcar(text)
        except ValueError:
            pairs = zval_from_outcar(text)
    return {el: z for el, z in pairs}


def net_charges(symbols: list[str], acf: dict, zval: dict[str, float]) -> dict:
    """Combine the structure, ACF.dat and valences into a table."""
    pops = [a["population"] for a in acf["atoms"]]
    if len(pops) != len(symbols):
        raise ValueError(f"ACF.dat has {len(pops)} atoms but the structure has {len(symbols)}. "
                         "Load the CHGCAR or cube file that bader was run on.")
    missing = sorted({s for s in symbols if s not in zval})
    if missing:
        raise ValueError(f"No valence (ZVAL) for {', '.join(missing)}. Add a POTCAR or OUTCAR, or type the values in.")
    rows = []
    for i, (s, a) in enumerate(zip(symbols, acf["atoms"])):
        q = zval[s] - a["population"]
        rows.append({"index": i + 1, "element": s, "zval": zval[s], "population": round(a["population"], 6),
                     "charge": round(q, 6), "volume": a["volume"], "min_dist": a["min_dist"]})
    charges = np.array([r["charge"] for r in rows])
    by_el: dict[str, list[float]] = {}
    for r in rows:
        by_el.setdefault(r["element"], []).append(r["charge"])
    summary = [{"element": el, "count": len(v), "mean": round(float(np.mean(v)), 4),
                "min": round(float(np.min(v)), 4), "max": round(float(np.max(v)), 4)} for el, v in by_el.items()]
    return {"rows": rows, "by_element": summary,
            "total_charge": round(float(charges.sum()), 4),
            "range": [float(charges.min()), float(charges.max())],
            "totals": acf["totals"]}


def to_csv(table: dict) -> str:
    lines = ["index,element,zval,bader_population,net_charge,atomic_volume,min_dist"]
    for r in table["rows"]:
        lines.append(",".join(str(x if x is not None else "") for x in (
            r["index"], r["element"], r["zval"], r["population"], r["charge"], r["volume"], r["min_dist"])))
    return "\n".join(lines) + "\n"


# ------------------------------------------------------------------ chgsum.pl
def _split_chgcar(text: str):
    """Header lines (up to and including the grid line), grid and the first block's raw values."""
    lines = text.splitlines()
    pos = 5
    if not all(t.lstrip("-").isdigit() for t in lines[pos].split()):
        pos += 1
    nat = sum(int(t) for t in lines[pos].split())
    pos += 1
    if lines[pos].strip()[:1].lower() == "s":
        pos += 1
    pos += 1 + nat
    while not lines[pos].split():
        pos += 1
    grid = [int(x) for x in lines[pos].split()[:3]]
    header = lines[: pos + 1]
    npts = grid[0] * grid[1] * grid[2]
    vals: list[str] = []
    k = pos + 1
    while len(vals) < npts:
        vals += lines[k].split()
        k += 1
    return header, grid, np.array(vals[:npts], float)


def chgsum(aeccar0: str, aeccar2: str) -> str:
    """CHGCAR_sum = AECCAR0 + AECCAR2, as the VTST script chgsum.pl writes it."""
    h0, g0, v0 = _split_chgcar(aeccar0)
    _h2, g2, v2 = _split_chgcar(aeccar2)
    if g0 != g2:
        raise ValueError(f"AECCAR0 and AECCAR2 grids differ ({g0} vs {g2}).")
    total = v0 + v2
    out = ["\n".join(h0)]
    rows = total.reshape(-1, 5) if total.size % 5 == 0 else None
    if rows is not None:
        out.append("\n".join(" ".join(f"{x:17.11E}" for x in r) for r in rows))
    else:
        full = total.size - total.size % 5
        out.append("\n".join(" ".join(f"{x:17.11E}" for x in r) for r in total[:full].reshape(-1, 5)))
        out.append(" ".join(f"{x:17.11E}" for x in total[full:]))
    return "\n".join(out) + "\n"


# ------------------------------------------------------------------ running bader
def bader_program() -> str | None:
    """Path of the Henkelman ``bader`` program if it is installed."""
    return shutil.which("bader") or shutil.which("bader.exe")


def run_bader(files: dict[str, bytes], main: str, ref: str | None = None, timeout: int = 900) -> dict:
    """Run ``bader main [-ref ref]`` in a scratch folder and return ACF.dat and the log."""
    exe = bader_program()
    if not exe:
        raise RuntimeError(f"The bader program is not installed. Download it from {BADER_URL} and put it on the PATH.")
    with tempfile.TemporaryDirectory() as tmp:
        for name, data in files.items():
            (Path(tmp) / Path(name).name).write_bytes(data)
        cmd = [exe, Path(main).name] + (["-ref", Path(ref).name] if ref else [])
        p = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True, timeout=timeout)
        acf = Path(tmp) / "ACF.dat"
        if not acf.exists():
            raise RuntimeError("bader did not write ACF.dat:\n" + (p.stdout + p.stderr)[-1500:])
        return {"acf": acf.read_text(encoding="utf-8"), "log": (p.stdout + p.stderr)[-4000:], "command": " ".join(["bader"] + cmd[1:])}
