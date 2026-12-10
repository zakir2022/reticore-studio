# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Assemble a VASP POTCAR from the user's own licensed potential folder.

Reticore Studio never ships, bundles or downloads POTCAR data. It only reads
the folder the user points it at (for example ``.../potpaw_PBE.64``, which
holds one sub-folder per potential such as ``Fe_pv/POTCAR``), concatenates
the chosen files in POSCAR species order and checks the result.

The default choice per element is VASP's list of recommended PAW potentials
(VASP Wiki, "Choosing pseudopotentials", standard PBE potentials of
potpaw.64, valid since October 2026). Only the potential *names* are stored
here.
"""

from __future__ import annotations

import gzip
import json
import os
import re
from pathlib import Path

#: element -> recommended potential name (VASP Wiki, "Choosing pseudopotentials").
RECOMMENDED = {
    "H": "H", "He": "He", "Li": "Li_sv", "Be": "Be_sv", "B": "B", "C": "C", "N": "N", "O": "O",
    "F": "F", "Ne": "Ne", "Na": "Na_pv", "Mg": "Mg_pv", "Al": "Al", "Si": "Si", "P": "P", "S": "S",
    "Cl": "Cl", "Ar": "Ar", "K": "K_sv", "Ca": "Ca_sv", "Sc": "Sc_sv", "Ti": "Ti_sv", "V": "V_sv",
    "Cr": "Cr_pv", "Mn": "Mn_pv", "Fe": "Fe_pv", "Co": "Co_pv", "Ni": "Ni_pv", "Cu": "Cu_pv",
    "Zn": "Zn", "Ga": "Ga_d", "Ge": "Ge_d", "As": "As", "Se": "Se", "Br": "Br", "Kr": "Kr",
    "Rb": "Rb_sv", "Sr": "Sr_sv", "Y": "Y_sv", "Zr": "Zr_sv", "Nb": "Nb_sv", "Mo": "Mo_sv",
    "Tc": "Tc_pv", "Ru": "Ru_pv", "Rh": "Rh_pv", "Pd": "Pd", "Ag": "Ag", "Cd": "Cd", "In": "In_d",
    "Sn": "Sn_d", "Sb": "Sb", "Te": "Te", "I": "I", "Xe": "Xe", "Cs": "Cs_sv", "Ba": "Ba_sv",
    "La": "La", "Ce": "Ce", "Pr": "Pr_3", "Nd": "Nd_3", "Pm": "Pm_3", "Sm": "Sm_3", "Eu": "Eu_3",
    "Gd": "Gd_3", "Tb": "Tb_3", "Dy": "Dy_3", "Ho": "Ho_3", "Er": "Er_3", "Tm": "Tm_3",
    "Yb": "Yb_3", "Lu": "Lu_3", "Hf": "Hf_pv", "Ta": "Ta_pv", "W": "W_sv", "Re": "Re_pv",
    "Os": "Os_pv", "Ir": "Ir", "Pt": "Pt", "Au": "Au", "Hg": "Hg", "Tl": "Tl_d", "Pb": "Pb_d",
    "Bi": "Bi_d", "Po": "Po_d", "At": "At", "Rn": "Rn", "Fr": "Fr_sv", "Ra": "Ra_sv", "Ac": "Ac",
    "Th": "Th", "Pa": "Pa", "U": "U", "Np": "Np", "Pu": "Pu", "Am": "Am", "Cm": "Cm",
}

#: Advice shown next to the choice (VASP Wiki, "Choosing pseudopotentials").
ADVICE = [
    "The recommended potentials are a good default. Test other variants on a small model if the property is sensitive.",
    "Short-bonded dimers (H2O, O2, CO, N2, F2, P2, S2, Cl2): use the _h potentials (C_h, O_h, N_h, F_h, P_h, S_h, Cl_h).",
    "Do not use soft (_s) potentials for hybrid functionals or Hartree-Fock.",
    "Use the _GW potentials for GW, BSE and other calculations with many empty bands.",
    "Lanthanides: _3 (or _2) puts 4f electrons in the core; use the full-f potential if you need 4f magnetism.",
    "For volume or cell relaxations set ENCUT to at least 1.3 x the largest ENMAX.",
]


def settings_path() -> Path:
    """Where Studio keeps its settings (only the folder path, never POTCAR data)."""
    base = os.environ.get("APPDATA") or os.environ.get("XDG_CONFIG_HOME") or str(Path.home() / ".config")
    return Path(base) / "ReticoreStudio" / "settings.json"


def load_settings() -> dict:
    p = settings_path()
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def save_settings(**values) -> dict:
    cur = load_settings()
    cur.update(values)
    p = settings_path()
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(cur, indent=1), encoding="utf-8")
    return cur


def _potcar_file(folder: Path, name: str) -> Path | None:
    for cand in (folder / name / "POTCAR", folder / name / "POTCAR.gz"):
        if cand.is_file():
            return cand
    return None


def _read(path: Path) -> str:
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    return data.decode("ascii", errors="replace")


def available(folder: str | Path) -> dict[str, list[str]]:
    """Potentials found in ``folder``, grouped by element: {"Fe": ["Fe", "Fe_pv", "Fe_sv"], ...}."""
    root = Path(folder).expanduser()
    if not root.is_dir():
        raise ValueError(f"{root} is not a folder.")
    out: dict[str, list[str]] = {}
    for d in sorted(root.iterdir()):
        if not d.is_dir() or _potcar_file(root, d.name) is None:
            continue
        m = re.match(r"([A-Z][a-z]?)", d.name)
        if m:
            out.setdefault(m.group(1), []).append(d.name)
    if not out:
        raise ValueError(
            f"No POTCAR files in {root}. Choose the folder that holds one sub-folder per potential "
            "(e.g. potpaw_PBE.64 containing Fe_pv/POTCAR)."
        )
    return out


def header(text: str) -> dict:
    """TITEL, element, ENMAX, ZVAL and functional (LEXCH) of one POTCAR block."""
    def get(pat):
        m = re.search(pat, text)
        return m.group(1).strip() if m else None

    titel = get(r"TITEL\s*=\s*([^\n]+)")
    vrhfin = get(r"VRHFIN\s*=\s*([A-Za-z]+)")
    enmax = get(r"ENMAX\s*=\s*([-+0-9.]+)")
    zval = get(r"ZVAL\s*=\s*([-+0-9.]+)")
    lexch = get(r"LEXCH\s*=\s*(\w+)")
    name = titel.split()[1] if titel and len(titel.split()) > 1 else None
    el = vrhfin
    if not el and name:
        m = re.match(r"([A-Z][a-z]?)", name)
        el = m.group(1) if m else None
    return {"titel": titel, "name": name, "element": el,
            "enmax": float(enmax) if enmax else None, "zval": float(zval) if zval else None, "lexch": lexch}


def species_from_poscar(poscar: str) -> list[str]:
    """Species line (line 6) of a VASP 5 POSCAR."""
    lines = poscar.splitlines()
    if len(lines) < 7:
        raise ValueError("POSCAR is too short")
    sp = lines[5].split()
    if not sp or not all(re.fullmatch(r"[A-Z][a-z]?", s) for s in sp):
        raise ValueError("The POSCAR has no species line (VASP 5 format needed).")
    return sp


def build(folder: str | Path, species: list[str], choice: dict[str, str] | None = None,
          encut: float | None = None, cell_relax: bool = False) -> tuple[str, dict]:
    """Concatenate the POTCARs for ``species`` (POSCAR order) and check them.

    Returns ``(potcar_text, report)``. ``report`` lists each potential with its
    ENMAX and ZVAL and any warnings (element mismatch, mixed functionals,
    ENCUT below the largest ENMAX).
    """
    root = Path(folder).expanduser()
    choice = dict(choice or {})
    parts, rows, warnings = [], [], []
    for el in species:
        name = choice.get(el) or RECOMMENDED.get(el) or el
        path = _potcar_file(root, name)
        if path is None:
            raise ValueError(f"{name}/POTCAR not found in {root}.")
        txt = _read(path)
        h = header(txt)
        if h["element"] and h["element"] != el:
            raise ValueError(f"{name}/POTCAR is for {h['element']}, but the POSCAR species is {el}.")
        if not txt.endswith("\n"):
            txt += "\n"
        parts.append(txt)
        rows.append({"element": el, "potential": name, "titel": h["titel"], "enmax": h["enmax"],
                     "zval": h["zval"], "lexch": h["lexch"], "recommended": RECOMMENDED.get(el)})
        if name.endswith("_s") or "_s_" in name:
            warnings.append(f"{name} is a soft potential: fine for quick structures, not for hybrids or accurate energies.")
    lex = {r["lexch"] for r in rows if r["lexch"]}
    if len(lex) > 1:
        warnings.append("The potentials come from different functionals (LEXCH " + ", ".join(sorted(lex)) + "). Use one set.")
    enmaxes = [r["enmax"] for r in rows if r["enmax"]]
    top = max(enmaxes) if enmaxes else None
    if encut is not None and top is not None:
        if encut < top:
            warnings.append(f"ENCUT = {encut:g} eV is below the largest ENMAX ({top:g} eV). Raise ENCUT to at least {top:g} eV.")
        elif cell_relax and encut < 1.3 * top:
            warnings.append(f"For a cell/volume relaxation use ENCUT ≥ 1.3 × ENMAX = {1.3 * top:.0f} eV (now {encut:g} eV).")
    report = {"potentials": rows, "max_enmax": top, "encut": encut, "warnings": warnings,
              "order": species}
    return "".join(parts), report
