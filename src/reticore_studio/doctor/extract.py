# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Read what the error doctor needs from an output file.

Which program wrote it, the input that some programs echo into their
output, the last geometry, and the imaginary vibrational modes.
"""

from __future__ import annotations

import json
import re

PROGRAMS = {
    "vasp": "VASP",
    "qe": "Quantum ESPRESSO",
    "cp2k": "CP2K",
    "orca": "ORCA",
    "gaussian": "Gaussian",
    "gamess": "GAMESS",
    "siesta": "Siesta",
    "jaguar": "Jaguar",
    "quantumatk": "QuantumATK",
}

Atom = tuple[str, float, float, float]

_SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
            "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
            "Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr").split()


def symbol(z: int) -> str:
    return _SYMBOLS[z] if 0 < z < len(_SYMBOLS) else "X"


# ---------------------------------------------------------------- which program
def detect_output(text: str, filename: str = "") -> str | None:
    name = filename.lower()
    head = text[:200000]
    if '"generator": "reticore-studio quantumatk script"' in head or "QuantumATK" in head or "ATKError" in head:
        return "quantumatk"
    if "Entering Gaussian System" in head or "Gaussian, Inc." in head or re.search(r"Error termination (request processed )?via Lnk1e|Error termination request processed by link 9999", text):
        return "gaussian"
    if re.search(r"\*\s+O\s+R\s+C\s+A\s+\*", head) or "ORCA TERMINATED" in text or "Program Version" in head and "ORCA" in head:
        return "orca"
    if "Program PWSCF" in head or "Program PHONON" in head or "Quantum ESPRESSO" in head:
        return "qe"
    if re.search(r"^\s*CP2K\|", head, re.M) or "PROGRAM STARTED AT" in head and "CP2K" in head:
        return "cp2k"
    if "GAMESS VERSION" in head or "INPUT CARD>" in head or "EXECUTION OF GAMESS" in text:
        return "gamess"
    if re.search(r"Siesta Version|^redata:|^siesta:", head, re.M | re.I):
        return "siesta"
    if re.search(r"Jaguar version|^\s*jaguar\b", head, re.M | re.I):
        return "jaguar"
    if re.search(r"^\s*vasp\.\d|POTCAR:|EDDDAV|ZBRENT|^\s*(DAV|RMM|CG):\s+\d", head, re.M) or name in ("outcar", "oszicar", "vasp.out") or name.startswith("outcar"):
        return "vasp"
    return None


def detect_input(text: str, filename: str = "") -> str | None:
    name = filename.lower().rsplit("/", 1)[-1]
    if name.startswith("incar") or name.startswith("kpoints") or name.startswith("poscar") or name.startswith("contcar"):
        return "vasp"
    if name.endswith((".gjf", ".com")):
        return "gaussian"
    if name.endswith(".fdf"):
        return "siesta"
    if name.endswith(".py"):
        return "quantumatk"
    if name.endswith(".inp") and "$CONTRL" in text.upper():
        return "gamess"
    if re.search(r"^\s*\$CONTRL\b", text, re.I | re.M):
        return "gamess"
    if re.search(r"^\s*&FORCE_EVAL\b", text, re.I | re.M):
        return "cp2k"
    if re.search(r"^\s*&(CONTROL|SYSTEM|ELECTRONS)\b", text, re.I | re.M):
        return "qe"
    if re.search(r"^\s*&gen\b", text, re.I | re.M):
        return "jaguar"
    if re.search(r"^\s*!", text, re.M) and re.search(r"^\s*\*\s*(xyz|int|gzmt|xyzfile)", text, re.I | re.M):
        return "orca"
    if re.search(r"^\s*#[pPnNtT]?\s", text, re.M):
        return "gaussian"
    if re.search(r"Configuration\(|Calculator\(", text):
        return "quantumatk"
    if re.search(r"^\s*(SystemLabel|%block)", text, re.I | re.M):
        return "siesta"
    if re.search(r"^\s*(ENCUT|IBRION|ISMEAR|EDIFF|ALGO|PREC|NSW)\s*=", text, re.I | re.M):
        return "vasp"
    return None


def vasp_input_kind(text: str, filename: str = "") -> str:
    name = filename.upper().rsplit("/", 1)[-1]
    for kind in ("INCAR", "KPOINTS", "POSCAR", "CONTCAR"):
        if name.startswith(kind):
            return "POSCAR" if kind == "CONTCAR" else kind
    lines = text.splitlines()
    if len(lines) > 2 and lines[2].strip()[:1].lower() in ("m", "g") and len(lines[1].split()) == 1:
        return "KPOINTS"
    if re.search(r"^\s*[A-Z_]+\s*=", text, re.M):
        return "INCAR"
    return "POSCAR"


# ---------------------------------------------------------------- echoed inputs
def echoed_input(program: str, text: str) -> tuple[str, str] | None:
    """Rebuild the input file from an output that prints it. Returns (filename, text)."""
    if program == "orca":
        m = re.search(r"INPUT FILE\s*\n=+\n(.*?)\*{4}END OF INPUT\*{4}", text, re.S)
        if m:
            name = re.search(r"NAME = (\S+)", m.group(1))
            body = [re.sub(r"^\|\s*\d+>\s?", "", l) for l in m.group(1).splitlines() if re.match(r"^\|\s*\d+>", l)]
            return (name.group(1) if name else "job.inp"), "\n".join(body).rstrip() + "\n"
    if program == "gamess":
        cards = [l.split("INPUT CARD>", 1)[1] for l in text.splitlines() if "INPUT CARD>" in l]
        if cards:
            return "job.inp", "\n".join(cards).rstrip() + "\n"
    if program == "siesta":
        m = re.search(r"\*+ Dump of input data file \*+\n(.*?)\n\*+ End of input data file", text, re.S)
        if m:
            label = re.search(r"^\s*SystemLabel\s+(\S+)", m.group(1), re.I | re.M)
            return f"{label.group(1) if label else 'siesta'}.fdf", m.group(1).rstrip() + "\n"
    if program == "gaussian":
        return gaussian_rebuild(text)
    return None


def gaussian_rebuild(text: str) -> tuple[str, str] | None:
    lines = text.splitlines()
    link0 = []
    for l in lines[:400]:
        s = l.strip()
        if re.match(r"^%(chk|mem|nproc|nprocshared|cpu|oldchk|rwf)\s*=", s, re.I) and s not in link0:
            link0.append(s)
    route, title, i = None, "", 0
    while i < len(lines):
        if lines[i].startswith(" #") and lines[i - 1].strip().startswith("---"):
            j, r = i, []
            while j < len(lines) and not lines[j].strip().startswith("---"):
                r.append(lines[j][1:] if lines[j].startswith(" ") else lines[j])
                j += 1
            route = "".join(r).strip()
            k = j + 1
            if k < len(lines) and lines[k].strip().startswith("---"):
                k += 1
            if k + 1 < len(lines) and lines[k + 1].strip().startswith("---"):
                title = lines[k].strip()
            break
        i += 1
    cm = re.search(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", text)
    atoms = gaussian_last_geometry(text)
    if not route or not cm or not atoms:
        return None
    body = link0 + [route, "", title or "restart", "", f"{cm.group(1)} {cm.group(2)}"]
    body += [f" {s:<3s}{x:15.8f}{y:15.8f}{z:15.8f}" for s, x, y, z in atoms]
    chk = next((l.split("=", 1)[1] for l in link0 if l.lower().startswith("%chk")), "job")
    return chk.rsplit(".", 1)[0] + ".gjf", "\n".join(body) + "\n\n"


# ---------------------------------------------------------------- geometries
def _orient_blocks(text: str, header: str) -> list[list[Atom]]:
    out = []
    for m in re.finditer(rf"{header}:?\s*\n\s*-+\n.*?\n.*?\n\s*-+\n(.*?)\n\s*-+", text, re.S):
        atoms = []
        for row in m.group(1).splitlines():
            t = row.split()
            if len(t) >= 6:
                atoms.append((symbol(int(t[1])), float(t[-3]), float(t[-2]), float(t[-1])))
        if atoms:
            out.append(atoms)
    return out


def gaussian_last_geometry(text: str) -> list[Atom] | None:
    for header in ("Input orientation", "Z-Matrix orientation", "Standard orientation"):
        blocks = _orient_blocks(text, header)
        if blocks:
            return blocks[-1]
    return None


def orca_last_geometry(text: str) -> list[Atom] | None:
    blocks = re.findall(r"CARTESIAN COORDINATES \(ANGSTROEM\)\s*\n-+\n(.*?)\n\s*\n", text, re.S)
    if not blocks:
        return None
    atoms = []
    for row in blocks[-1].splitlines():
        t = row.split()
        if len(t) == 4:
            atoms.append((t[0], float(t[1]), float(t[2]), float(t[3])))
    return atoms or None


def qe_last_positions(text: str) -> tuple[str, list[str]] | None:
    blocks = list(re.finditer(r"^(ATOMIC_POSITIONS.*)\n((?:[ \t]*[A-Za-z][\w]*[ \t]+[-\d.]+.*\n)+)", text, re.M))
    if not blocks:
        return None
    m = blocks[-1]
    return m.group(1).strip(), [l.rstrip() for l in m.group(2).splitlines() if l.strip()]


def siesta_final_coords(text: str) -> tuple[str, list[str]] | None:
    m = re.search(r"outcoor: Final \(unrelaxed\) atomic coordinates \((\w+)\):\s*\n(.*?)\n\s*\n", text, re.S)
    if not m:
        return None
    rows = []
    for row in m.group(2).splitlines():
        t = row.split()
        if len(t) >= 4:
            rows.append(f"  {float(t[0]):14.8f}{float(t[1]):14.8f}{float(t[2]):14.8f}  {t[3]}")
    unit = {"fractional": "Fractional", "ang": "Ang", "bohr": "Bohr"}.get(m.group(1).lower(), m.group(1))
    return unit, rows


# ---------------------------------------------------------------- vibrations
def gaussian_imaginary(text: str) -> tuple[list[float], list[list[float]] | None]:
    """Imaginary frequencies (cm-1, negative) and the displacement vector of the first one."""
    # keep the last frequency job only
    last = text.rfind("Harmonic frequencies (cm**-1)")
    seg = text[last:] if last >= 0 else text
    freqs = [float(v) for m in re.finditer(r"^\s*Frequencies --\s+(.*)$", seg, re.M) for v in m.group(1).split()]
    imag = [f for f in freqs if f < 0]
    if not imag:
        return [], None
    m = re.search(r"Frequencies --.*?\n.*?Atom\s+AN\s+X\s+Y\s+Z.*?\n((?:\s+\d+\s+\d+(?:\s+-?\d+\.\d+)+\n)+)", seg, re.S)
    vec = None
    if m:
        vec = []
        for row in m.group(1).splitlines():
            t = row.split()
            vec.append([float(t[2]), float(t[3]), float(t[4])])
    return imag, vec


def orca_imaginary(text: str) -> tuple[list[tuple[int, float]], list[list[float]] | None]:
    imag = [(int(m.group(1)), float(m.group(2)))
            for m in re.finditer(r"^\s*(\d+):\s+(-[\d.]+)\s+cm\*\*-1\s+\*+\s*imaginary mode", text, re.M)]
    if not imag:
        return [], None
    first = imag[0][0]
    seg = text[text.rfind("NORMAL MODES"):] if "NORMAL MODES" in text else ""
    cols: dict[int, list[float]] = {}
    header: list[int] = []
    for line in seg.splitlines()[1:]:
        t = line.split()
        if not t:
            continue
        if t[0] == "IR" or line.startswith("---") and cols:
            if cols:
                break
        if all(x.isdigit() for x in t):
            header = [int(x) for x in t]
            continue
        if header and t[0].isdigit() and len(t) == len(header) + 1:
            try:
                vals = [float(x) for x in t[1:]]
            except ValueError:
                continue
            for c, v in zip(header, vals):
                cols.setdefault(c, []).append(v)
    v = cols.get(first)
    if not v or len(v) % 3:
        return imag, None
    return imag, [v[i:i + 3] for i in range(0, len(v), 3)]


def displace(atoms: list[Atom], vec: list[list[float]], max_shift: float = 0.1) -> list[Atom]:
    """Move along a mode so the atom that moves most moves ``max_shift`` Å."""
    big = max((sum(c * c for c in d) ** 0.5 for d in vec), default=0.0) or 1.0
    s = max_shift / big
    return [(a[0], a[1] + s * d[0], a[2] + s * d[1], a[3] + s * d[2]) for a, d in zip(atoms, vec)]


def vasp_imaginary(text: str) -> list[float]:
    return [float(m.group(1)) for m in re.finditer(r"f/i=\s*[\d.]+ THz\s+[\d.]+ 2PiTHz\s+([\d.]+) cm-1", text)]


def vasp_displaced_poscar(text: str) -> str | None:
    """A POSCAR moved along the first imaginary mode of an OUTCAR from IBRION=5-8."""
    m = re.search(r"f/i=.*?\n\s*X\s+Y\s+Z\s+dx\s+dy\s+dz\s*\n((?:[ \t]*-?\d[^\n]*\n)+)", text)
    lat = re.findall(r"direct lattice vectors.*\n(.*)\n(.*)\n(.*)\n", text)
    ions = re.search(r"ions per type =\s+([\d\s]+)", text)
    names = re.findall(r"^\s*POTCAR:\s+\S+\s+(\w+)", text, re.M)
    if not (m and lat and ions and names):
        return None
    counts = [int(x) for x in ions.group(1).split()]
    seen = []
    for n in names:
        n = n.split("_")[0]
        if len(seen) < len(counts):
            seen.append(n)
    rows = [[float(x) for x in r.split()] for r in m.group(1).splitlines() if r.strip()]
    if len(rows) != sum(counts):
        return None
    symbols = [s for s, c in zip(seen, counts) for _ in range(c)]
    atoms = displace([(s, r[0], r[1], r[2]) for s, r in zip(symbols, rows)], [r[3:6] for r in rows])
    cell = [[float(x) for x in row.split()[:3]] for row in lat[-1]]
    out = ["displaced along the imaginary mode (error doctor)", "1.0"]
    out += [f"  {a:14.8f}{b:14.8f}{c:14.8f}" for a, b, c in cell]
    out += ["  " + "  ".join(seen), "  " + "  ".join(str(c) for c in counts), "Cartesian"]
    out += [f"  {x:14.8f}{y:14.8f}{z:14.8f}" for _, x, y, z in atoms]
    return "\n".join(out) + "\n"


def quantumatk_summary(text: str) -> dict | None:
    try:
        d = json.loads(text)
    except ValueError:
        return None
    return d if isinstance(d, dict) else None
