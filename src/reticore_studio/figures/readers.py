# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Read the data behind publication figures from calculation outputs.

Every reader returns plain dicts of lists, so the data can travel to the
window and back. Energies are in eV and absolute (not yet shifted); the
Fermi level found in the files is returned next to them and the plot does
the referencing, so the user can override it.

Supported files
---------------
* DOS / PDOS: ``vasprun.xml``; ``DOSCAR`` (with ``POSCAR``/``CONTCAR`` for
  element names); Quantum ESPRESSO ``dos.x`` output and ``projwfc.x``
  ``*.pdos_tot`` / ``*.pdos_atm#N(El)_wfc#M(l)`` files.
* Band structure: ``vasprun.xml`` (with ``KPOINTS`` for the labels);
  ``EIGENVAL`` (with ``POSCAR`` for the reciprocal lattice); QE ``bands.x``
  ``*.gnu`` or ``filband`` files (with the ``bands.x`` output for the
  high-symmetry points).
* IR / Raman: ORCA and Gaussian frequency outputs.
* UV-Vis: ORCA, Gaussian and GAMESS TD-DFT outputs.
* Convergence: VASP ``OUTCAR``/``OSZICAR``, ORCA, Gaussian, QE and CP2K.
"""

from __future__ import annotations

import io
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

HARTREE_EV = 27.211386245988
RY_EV = HARTREE_EV / 2.0
BOHR_A = 0.529177210903
HA_BOHR_TO_EV_A = HARTREE_EV / BOHR_A
RY_BOHR_TO_EV_A = RY_EV / BOHR_A

_F = r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?"
ORBITALS = ("s", "p", "d", "f")


def _num(s: str) -> float:
    return float(s.replace("D", "E").replace("d", "e"))


def _r(a, nd=5) -> list:
    return np.round(np.asarray(a, float), nd).tolist()


def _l_of(name: str) -> str | None:
    """Angular momentum letter of a VASP/QE orbital name (``dxy``, ``x2-y2``, ``p``...)."""
    n = name.strip().lower()
    if n.startswith("x2-y2") or n.startswith("dx2"):
        return "d"
    if n and n[0] in ORBITALS:
        return n[0]
    return None


# =========================================================================== files


class Upload:
    """One uploaded file: its name, its bytes and (lazily) its text."""

    def __init__(self, name: str, data: bytes):
        self.name = Path(name).name
        self.data = data
        self._text: str | None = None

    @property
    def text(self) -> str:
        if self._text is None:
            self._text = self.data.decode(errors="replace")
        return self._text

    @property
    def low(self) -> str:
        return self.name.lower()

    def head(self, n: int = 20000) -> str:
        return self.data[:n].decode(errors="replace")


def classify(u: Upload) -> str:
    """A short tag saying what kind of file this is."""
    low, head = u.low, u.head()
    if low.endswith(".xml") and "<modeling>" in head:
        return "vasprun"
    if low.startswith("doscar"):
        return "doscar"
    if low.startswith(("poscar", "contcar")) or low.endswith((".vasp", ".poscar")):
        return "poscar"
    if low.startswith("kpoints"):
        return "kpoints"
    if low.startswith("eigenval"):
        return "eigenval"
    if low.startswith("outcar"):
        return "outcar"
    if low.startswith("oszicar"):
        return "oszicar"
    if low.endswith(".csv"):
        return "csv"
    if ".pdos_" in low or re.search(r"pdos_(tot|atm)", low):
        return "qe-pdos"
    if low.endswith(".gnu"):
        return "qe-bands-gnu"
    if head.lstrip().startswith("&plot") and "nks" in head:
        return "qe-filband"
    first = head.lstrip().splitlines()[0] if head.strip() else ""
    if first.startswith("#") and "E (eV)" in first and "dos" in first.lower():
        return "qe-dos"
    if "O   R   C   A" in head or "* O R C A *" in head:
        return "orca"
    if "Gaussian, Inc." in head or "Entering Gaussian System" in head:
        return "gaussian"
    if "GAMESS" in head and ("EXECUTION OF GAMESS" in head or "GAMESS VERSION" in head):
        return "gamess"
    if "Program PWSCF" in head:
        return "qe-pw"
    if "Program BANDS" in head:
        return "qe-bandsx"
    if "CP2K|" in head or "**** **** ******  **  PROGRAM STARTED AT" in head:
        return "cp2k"
    return "unknown"


# =========================================================================== POSCAR / KPOINTS


def read_poscar(text: str) -> dict:
    """Lattice (rows, A), element list per atom, from a VASP 5 POSCAR/CONTCAR."""
    lines = text.splitlines()
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[i].split()[:3]] for i in (2, 3, 4)])
    if scale < 0:  # negative scale is the cell volume
        lat *= (abs(scale) / abs(np.linalg.det(lat))) ** (1 / 3)
    else:
        lat *= scale
    syms = lines[5].split()
    try:
        counts = [int(x) for x in lines[6].split()]
    except ValueError:
        counts = []
    if not counts or any(not s[0].isalpha() for s in syms):
        raise ValueError("POSCAR without element names (VASP 4 format); use a VASP 5 POSCAR or CONTCAR")
    atoms = [s.split("/")[0].split("_")[0] for s, n in zip(syms, counts) for _ in range(n)]
    return {"lattice": lat.tolist(), "atoms": atoms}


def _nice_label(s: str) -> str:
    s = s.strip().lstrip("!").strip().strip("$").replace("\\", "")
    if s.upper() in ("G", "GAMMA", "GM", "Γ"):
        return "Γ"
    s = s.replace("_", "")
    return s or "?"


def read_kpoints_labels(text: str) -> tuple[int, list[tuple[str, str]]] | None:
    """``(divisions, [(start, end), ...])`` from a line-mode KPOINTS file."""
    lines = text.splitlines()
    if len(lines) < 5 or not lines[2].strip().lower().startswith("l"):
        return None
    ndiv = int(lines[1].split()[0])
    pts = []
    for ln in lines[4:]:
        if not ln.strip():
            continue
        parts = ln.split("!")
        lab = parts[1] if len(parts) > 1 else (ln.split()[3] if len(ln.split()) > 3 else "?")
        pts.append(_nice_label(lab))
    segs = [(pts[i], pts[i + 1]) for i in range(0, len(pts) - 1, 2)]
    return ndiv, segs


# =========================================================================== vasprun.xml


def _varray(el) -> np.ndarray:
    return np.array([[float(x) for x in v.text.split()] for v in el.findall("v")])


def _set_rows(s) -> np.ndarray:
    return np.array([[float(x) for x in r.text.split()] for r in s.findall("r")])


def read_vasprun(data: bytes) -> dict:
    """DOS, bands and convergence from a vasprun.xml (last calculation wins)."""
    atoms: list[str] = []
    rec = None
    kpts = None
    divisions = None
    calc = None
    energies_ionic: list[float] = []
    max_forces: list[float] = []
    scf: list[list[float]] = []
    kopt = None
    efermi_top = None
    for _ev, el in ET.iterparse(io.BytesIO(data), events=("end",)):
        tag = el.tag
        if tag == "atominfo":
            arr = el.find("array[@name='atoms']")
            if arr is not None:
                atoms = [rc.find("c").text.strip() for rc in arr.find("set").findall("rc")]
            el.clear()
        elif tag == "kpoints" and kpts is None:
            kl = el.find("varray[@name='kpointlist']")
            if kl is not None:
                kpts = _varray(kl)
            gen = el.find("generation")
            if gen is not None and gen.get("param", "").lower().startswith("list"):
                d = gen.find("i[@name='divisions']")
                if d is not None:
                    divisions = int(float(d.text))
        elif tag == "varray" and el.get("name") == "rec_basis":
            rec = _varray(el)
        elif tag == "calculation":
            calc = el
            sc = el.findall("scstep")
            es = []
            for st in sc:
                e = st.find("energy/i[@name='e_0_energy']")
                if e is None:
                    e = st.find("energy/i[@name='e_fr_energy']")
                if e is not None:
                    es.append(float(e.text))
            scf.append(es)
            e0 = el.find("energy/i[@name='e_0_energy']")
            if e0 is None:
                e0 = el.find("energy/i[@name='e_fr_energy']")
            if e0 is not None:
                energies_ionic.append(float(e0.text))
            fo = el.find("varray[@name='forces']")
            if fo is not None:
                f = _varray(fo)
                if f.size:
                    max_forces.append(float(np.linalg.norm(f, axis=1).max()))
            ko = el.find("eigenvalues_kpoints_opt")
            if ko is not None:
                kopt = ko
        elif tag == "i" and el.get("name") == "efermi":
            efermi_top = float(el.text)
    out: dict = {}
    if calc is None:
        raise ValueError("no finished calculation in vasprun.xml")
    dos = calc.find("dos")
    efermi = None
    if dos is not None:
        ef = dos.find("i[@name='efermi']")
        efermi = float(ef.text) if ef is not None else efermi_top
        out["dos"] = _vasprun_dos(dos, atoms, efermi)
    eig = calc.find("eigenvalues")
    kp_for_bands = kpts
    div_for_bands = divisions
    if kopt is not None:  # KPOINTS_OPT run: the band path is here
        eig = kopt.find("eigenvalues")
        kk = kopt.find("kpoints")
        if kk is not None:
            kl = kk.find("varray[@name='kpointlist']")
            kp_for_bands = _varray(kl) if kl is not None else kp_for_bands
            gen = kk.find("generation")
            d = gen.find("i[@name='divisions']") if gen is not None else None
            div_for_bands = int(float(d.text)) if d is not None else None
    if eig is not None and kp_for_bands is not None:
        sets = eig.find("array/set")
        spins = sets.findall("set")
        bands = []
        occs = []
        for sp in spins[:2]:
            kk = [_set_rows(k) for k in sp.findall("set")]
            arr = np.array(kk)  # nk x nb x 2
            bands.append(arr[:, :, 0])
            occs.append(arr[:, :, 1])
        out["bands"] = _bands_dict(
            np.array(bands), kp_for_bands, rec, efermi, div_for_bands, occ=np.array(occs),
            source="vasprun.xml",
        )
    if energies_ionic:
        out["convergence"] = {
            "program": "VASP", "energy": _r(energies_ionic, 6),
            "max_force": _r(max_forces, 5) if len(max_forces) == len(energies_ionic) else None,
            "force_threshold": None, "scf": [_r(np.abs(np.diff(s)), 8) for s in scf if len(s) > 1],
            "scf_threshold": None, "source": "vasprun.xml",
        }
    out["atoms"] = atoms
    return out


def _vasprun_dos(dos, atoms: list[str], efermi: float | None) -> dict:
    tot = dos.find("total/array/set")
    tspins = tot.findall("set")
    nspin = len(tspins)
    e = None
    total = []
    for s in tspins[:2]:
        rows = _set_rows(s)
        e = rows[:, 0]
        total.append(rows[:, 1])
    pdos: dict[str, dict[str, list]] = {}
    part = dos.find("partial/array")
    if part is not None and atoms:
        fields = [f.text.strip() for f in part.findall("field")][1:]
        ls = [_l_of(f) for f in fields]
        ions = part.find("set").findall("set")
        acc: dict[str, dict[str, np.ndarray]] = {}
        for ia, ion in enumerate(ions):
            el = atoms[ia] if ia < len(atoms) else f"atom{ia + 1}"
            sp_sets = ion.findall("set")[:nspin]  # noncollinear: only the total (first) set
            for isp, s in enumerate(sp_sets):
                rows = _set_rows(s)[:, 1:]
                for j, l in enumerate(ls):
                    if l is None:
                        continue
                    a = acc.setdefault(el, {}).setdefault(l, np.zeros((nspin, rows.shape[0])))
                    a[isp] += rows[:, j]
        pdos = {el: {l: _r(v, 5) for l, v in d.items()} for el, d in acc.items()}
    return {
        "source": "vasprun.xml", "energy": _r(e, 4), "efermi": efermi, "spin": nspin == 2,
        "total": _r(total, 5), "pdos": pdos,
    }


# =========================================================================== bands helpers


def _bands_dict(
    eig: np.ndarray, kfrac: np.ndarray, rec: np.ndarray | None, efermi: float | None,
    divisions: int | None, occ: np.ndarray | None = None, labels=None, source: str = "",
    distances: np.ndarray | None = None, window: float = 12.0,
) -> dict:
    """eig: nspin x nk x nb (eV)."""
    nk = eig.shape[1]
    notes = []
    if distances is None:
        if rec is not None:
            cart = 2 * np.pi * kfrac @ rec  # 1/A including the 2 pi
            unit = "Å⁻¹"
        else:
            cart = kfrac
            unit = "fractional"
            notes.append("No reciprocal lattice was found, so k distances are in fractional units; add the POSCAR for true distances.")
        step = np.linalg.norm(np.diff(cart, axis=0), axis=1)
        breaks = []
        if divisions and nk % divisions == 0:
            for i in range(divisions, nk, divisions):
                step[i - 1] = 0.0
                breaks.append(i)
        else:
            breaks = [i + 1 for i, s in enumerate(step) if s < 1e-8]
        dist = np.concatenate([[0.0], np.cumsum(step)])
    else:
        dist = np.asarray(distances, float)
        unit = "2π/a"
        breaks = [i + 1 for i in range(nk - 1) if abs(dist[i + 1] - dist[i]) < 1e-8]
    ticks = [0.0] + [float(dist[b]) for b in breaks] + [float(dist[-1])]
    tick_labels = [""] * len(ticks)
    if labels:
        segs = labels
        if len(segs) == len(ticks) - 1:
            tick_labels = [segs[0][0]]
            for i in range(len(segs) - 1):
                a, b = segs[i][1], segs[i + 1][0]
                tick_labels.append(a if a == b else f"{a}|{b}")
            tick_labels.append(segs[-1][1])
        else:
            notes.append("The KPOINTS labels do not match the number of path segments; type the labels instead.")
    # keep bands that come near the window around E_F (or the middle of the spectrum)
    ref = efermi if efermi is not None else float(np.median(eig))
    keep = [b for b in range(eig.shape[2]) if eig[:, :, b].max() > ref - window and eig[:, :, b].min() < ref + window]
    return {
        "source": source, "distance": _r(dist, 5), "unit": unit, "efermi": efermi,
        "spin": eig.shape[0] == 2,
        "bands": [_r(eig[s][:, keep].T, 4) for s in range(eig.shape[0])],  # spin x band x k
        "ticks": _r(ticks, 5), "labels": tick_labels, "notes": notes,
        "occupied": _occupied_max(eig, occ) if occ is not None else None,
    }


def _occupied_max(eig, occ) -> float | None:
    m = occ > 0.5
    return float(eig[m].max()) if m.any() else None


def band_gap(bands: list, efermi: float) -> dict:
    """VBM, CBM and gap from ``bands`` (spin x band x k) relative to ``efermi``."""
    e = np.array([np.asarray(b, float) for b in bands])  # spin x band x k
    below = e <= efermi
    if not below.any() or below.all():
        return {"metal": False, "gap": None}
    vbm = e[below].max()
    cbm = e[~below].min()
    crossing = any(
        (b.min() < efermi - 1e-3) and (b.max() > efermi + 1e-3) for sp in e for b in sp
    )
    if crossing:
        return {"metal": True, "gap": 0.0, "vbm": float(vbm), "cbm": float(cbm)}
    iv = np.unravel_index(np.argmax(np.where(below, e, -np.inf)), e.shape)
    ic = np.unravel_index(np.argmin(np.where(~below, e, np.inf)), e.shape)
    return {
        "metal": False, "gap": float(cbm - vbm), "vbm": float(vbm), "cbm": float(cbm),
        "vbm_k": int(iv[2]), "cbm_k": int(ic[2]), "direct": int(iv[2]) == int(ic[2]),
    }


# =========================================================================== DOSCAR


_LM = ["s", "p", "p", "p", "d", "d", "d", "d", "d", "f", "f", "f", "f", "f", "f", "f"]


def read_doscar(text: str, atoms: list[str] | None = None) -> dict:
    lines = text.splitlines()
    nions = int(lines[0].split()[0])
    hdr = lines[5].split()
    nedos = int(float(hdr[2]))
    efermi = float(hdr[3])
    tot = np.array([[float(x) for x in ln.split()] for ln in lines[6:6 + nedos]])
    spin = tot.shape[1] == 5
    e = tot[:, 0]
    total = [tot[:, 1], tot[:, 2]] if spin else [tot[:, 1]]
    nspin = 2 if spin else 1
    pdos: dict = {}
    notes = []
    pos = 6 + nedos
    if len(lines) >= pos + nions * (nedos + 1):
        if atoms is None or len(atoms) != nions:
            if atoms is not None:
                notes.append("The POSCAR does not match the DOSCAR, so atoms are numbered instead of named.")
            atoms = [f"atom{i + 1}" for i in range(nions)]
            if not notes:
                notes.append("Add the POSCAR or CONTCAR to group the projected DOS by element.")
        acc: dict[str, dict[str, np.ndarray]] = {}
        for ia in range(nions):
            blk = np.array([[float(x) for x in ln.split()] for ln in lines[pos + 1:pos + 1 + nedos]])[:, 1:]
            pos += nedos + 1
            nc = blk.shape[1]
            cols = _doscar_columns(nc, spin)
            for j, (l, isp) in enumerate(cols):
                if l is None:
                    continue
                a = acc.setdefault(atoms[ia], {}).setdefault(l, np.zeros((nspin, nedos)))
                a[isp] += blk[:, j]
        pdos = {el: {l: _r(v, 5) for l, v in d.items()} for el, d in acc.items()}
    return {
        "source": "DOSCAR", "energy": _r(e, 4), "efermi": efermi, "spin": spin,
        "total": _r(total, 5), "pdos": pdos, "notes": notes,
    }


def _doscar_columns(nc: int, spin: bool) -> list[tuple[str | None, int]]:
    """``(l, spin index)`` for each projected column of a DOSCAR ion block."""
    if spin:
        if nc in (6, 8):        # LORBIT=10: s+ s- p+ p- d+ d- (f+ f-)
            return [(ORBITALS[i // 2], i % 2) for i in range(nc)]
        if nc in (18, 32):      # LORBIT=11: lm, up/down interleaved
            return [(_LM[i // 2], i % 2) for i in range(nc)]
    else:
        if nc in (3, 4):        # s p d (f)
            return [(ORBITALS[i], 0) for i in range(nc)]
        if nc in (9, 16):       # lm
            return [(_LM[i], 0) for i in range(nc)]
        if nc in (12,):         # noncollinear l: tot mx my mz per l
            return [(ORBITALS[i // 4] if i % 4 == 0 else None, 0) for i in range(nc)]
        if nc in (36, 64):      # noncollinear lm
            return [(_LM[i // 4] if i % 4 == 0 else None, 0) for i in range(nc)]
    raise ValueError(f"unrecognised DOSCAR projection with {nc} columns")


# =========================================================================== EIGENVAL


def read_eigenval(text: str) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """``(eig[spin, k, band], kfrac[k, 3], occ or None)``."""
    lines = text.splitlines()
    ispin = int(lines[0].split()[3])
    _nel, nk, nb = (int(float(x)) for x in lines[5].split()[:3])
    i = 6
    ks, eig, occ = [], [], []
    for _k in range(nk):
        while not lines[i].strip():
            i += 1
        ks.append([float(x) for x in lines[i].split()[:3]])
        i += 1
        rows = np.array([[float(x) for x in lines[i + b].split()] for b in range(nb)])
        i += nb
        eig.append(rows[:, 1:1 + ispin])
        occ.append(rows[:, 1 + ispin:1 + 2 * ispin] if rows.shape[1] >= 1 + 2 * ispin else None)
    eig = np.transpose(np.array(eig), (2, 0, 1))
    o = None if any(x is None for x in occ) else np.transpose(np.array(occ), (2, 0, 1))
    return eig, np.array(ks), o


# =========================================================================== Quantum ESPRESSO


def _qe_table(text: str) -> tuple[str, np.ndarray]:
    lines = text.splitlines()
    head = lines[0] if lines and lines[0].lstrip().startswith("#") else ""
    rows = [[float(x) for x in ln.split()] for ln in lines if ln.strip() and not ln.lstrip().startswith("#")]
    return head, np.array(rows)


def read_qe_dos(text: str) -> dict:
    head, t = _qe_table(text)
    m = re.search(rf"EFermi\s*=\s*({_F})", head)
    spin = "dosup" in head.lower()
    total = [t[:, 1], t[:, 2]] if spin else [t[:, 1]]
    return {
        "source": "dos.x", "energy": _r(t[:, 0], 4), "efermi": float(m.group(1)) if m else None,
        "spin": spin, "total": _r(total, 5), "pdos": {},
    }


def read_qe_pdos(files: list[Upload]) -> dict:
    total = None
    energy = None
    spin = False
    acc: dict[str, dict[str, np.ndarray]] = {}
    for u in files:
        head, t = _qe_table(u.text)
        hl = head.lower()
        sp = "up" in hl and "dw" in hl
        spin = spin or sp
        if energy is None:
            energy = t[:, 0]
        if "pdos_tot" in u.low:
            # E dos(E) pdos(E)  |  E dosup dosdw pdosup pdosdw
            total = [t[:, 1], t[:, 2]] if sp else [t[:, 1]]
            continue
        m = re.search(r"pdos_atm#\d+\(([A-Za-z]+)\d*\)_wfc#\d+\(([a-z])", u.name)
        if not m:
            continue
        el, l = m.group(1), m.group(2)
        cols = [t[:, 1], t[:, 2]] if sp else [t[:, 1]]
        a = acc.setdefault(el, {}).setdefault(l, np.zeros((len(cols), t.shape[0])))
        for i, c in enumerate(cols):
            a[i] += c
    if energy is None:
        raise ValueError("no projwfc.x pdos files")
    return {
        "source": "projwfc.x", "energy": _r(energy, 4), "efermi": None, "spin": spin,
        "total": _r(total, 5) if total is not None else None,
        "pdos": {el: {l: _r(v, 5) for l, v in d.items()} for el, d in acc.items()},
    }


def qe_fermi(text: str) -> float | None:
    m = re.findall(rf"the Fermi energy is\s+({_F})\s*ev", text, re.I)
    if m:
        return float(m[-1])
    m = re.findall(rf"highest occupied, lowest unoccupied level \(ev\):\s+({_F})\s+({_F})", text)
    if m:
        return float(m[-1][0])
    m = re.findall(rf"highest occupied level \(ev\):\s+({_F})", text)
    return float(m[-1]) if m else None


def read_qe_gnu(text: str) -> tuple[np.ndarray, np.ndarray]:
    """``(distance[k], eig[1, k, band])`` from a bands.x ``.gnu`` file."""
    blocks, cur = [], []
    for ln in text.splitlines():
        if not ln.strip():
            if cur:
                blocks.append(cur)
                cur = []
            continue
        cur.append([float(x) for x in ln.split()[:2]])
    if cur:
        blocks.append(cur)
    nk = len(blocks[0])
    blocks = [b for b in blocks if len(b) == nk]
    arr = np.array(blocks)  # band x k x 2
    return arr[0, :, 0], arr[:, :, 1].T[None, :, :]


def read_qe_filband(text: str) -> tuple[np.ndarray, np.ndarray]:
    m = re.search(r"nbnd\s*=\s*(\d+)\s*,\s*nks\s*=\s*(\d+)", text)
    nb, nk = int(m.group(1)), int(m.group(2))
    nums = [float(x) for x in re.findall(_F, text[text.index("/") + 1:])]
    per = 3 + nb
    arr = np.array(nums[: nk * per]).reshape(nk, per)
    k = arr[:, :3]
    step = np.linalg.norm(np.diff(k, axis=0), axis=1)
    dist = np.concatenate([[0.0], np.cumsum(step)])
    return dist, arr[:, 3:][None, :, :]


def qe_bandsx_ticks(text: str) -> list[float]:
    return [float(x) for x in re.findall(rf"high-symmetry point:.*x coordinate\s+({_F})", text)]


# =========================================================================== vibrations


def read_vibrations(u: Upload) -> dict:
    kind = classify(u)
    if kind == "gaussian":
        return _gaussian_vib(u.text)
    if kind == "orca":
        return _orca_vib(u.text)
    raise ValueError("IR and Raman spectra are read from ORCA or Gaussian frequency outputs")


def _gaussian_vib(text: str) -> dict:
    k = text.rfind("Harmonic frequencies (cm**-1)")
    if k < 0:
        raise ValueError("no frequency calculation in this Gaussian output")
    part = text[k:]
    end = part.find("- Thermochemistry -")
    part = part[: end if end > 0 else None]
    fr, ir, ra = [], [], []
    for ln in part.splitlines():
        s = ln.strip()
        if s.startswith("Frequencies --"):
            fr += [_num(x) for x in s.split("--")[1].split()]
        elif s.startswith("IR Inten    --") or s.startswith("IR Inten --"):
            ir += [_num(x) for x in s.split("--")[1].split()]
        elif s.startswith("Raman Activ --"):
            ra += [_num(x) for x in s.split("--")[1].split()]
    return _vib_dict("Gaussian", fr, ir, ra)


def _orca_vib(text: str) -> dict:
    k = text.rfind("VIBRATIONAL FREQUENCIES")
    if k < 0:
        raise ValueError("no frequency calculation in this ORCA output")
    freqs = {}
    for m in re.finditer(rf"^\s*(\d+):\s+({_F})\s+cm\*\*-1", text[k:k + 200000], re.M):
        freqs[int(m.group(1))] = float(m.group(2))
    ir = {}
    ki = text.rfind("IR SPECTRUM")
    if ki > 0:
        for ln in text[ki:].splitlines()[1:]:
            m = re.match(r"^\s*(\d+):\s+(.*)$", ln)
            if not m:
                if ir and not ln.strip():
                    break
                continue
            nums = [float(x) for x in re.findall(_F, m.group(2).split("(")[0])]
            if len(nums) >= 4:
                ir[int(m.group(1))] = nums[2]  # freq, eps, Int (km/mol), T**2
            elif len(nums) >= 2:
                ir[int(m.group(1))] = nums[1]  # ORCA 4: freq, T**2 (km/mol)
    ra = {}
    kr = text.rfind("RAMAN SPECTRUM")
    if kr > 0:
        for ln in text[kr:].splitlines()[1:]:
            m = re.match(rf"^\s*(\d+):\s+({_F})\s+({_F})", ln)
            if m:
                ra[int(m.group(1))] = float(m.group(3))
            elif ra and not ln.strip():
                break
    modes = sorted(i for i, f in freqs.items() if abs(f) > 1e-6)  # drop the zero translations/rotations
    fr = [freqs[i] for i in modes]
    return _vib_dict(
        "ORCA", fr, [ir.get(i, 0.0) for i in modes] if ir else [],
        [ra.get(i, 0.0) for i in modes] if ra else [],
    )


def _vib_dict(program, fr, ir, ra) -> dict:
    imag = [f for f in fr if f < 0]
    return {
        "program": program, "freq": _r(fr, 2),
        "ir": _r(ir, 4) if ir and len(ir) == len(fr) else None,
        "raman": _r(ra, 4) if ra and len(ra) == len(fr) else None,
        "imaginary": _r(imag, 2),
    }


# =========================================================================== convergence


def read_convergence(u: Upload, others: list[Upload] = ()) -> dict:
    kind = classify(u)
    t = u.text
    if kind == "outcar":
        return _outcar_conv(t, u)
    if kind == "oszicar":
        return _oszicar_conv(t)
    if kind == "orca":
        return _orca_conv(t)
    if kind == "gaussian":
        return _gaussian_conv(t)
    if kind == "qe-pw":
        return _qe_conv(t)
    if kind == "cp2k":
        return _cp2k_conv(t)
    raise ValueError("convergence plots read OUTCAR, OSZICAR, vasprun.xml, ORCA, Gaussian, QE or CP2K outputs")


def _conv(program, energy, max_force=None, fthr=None, scf=None, sthr=None, source="") -> dict:
    if not energy:
        raise ValueError(f"no energies found in this {program} output")
    mf = max_force if max_force and len(max_force) == len(energy) else None
    return {
        "program": program, "energy": _r(energy, 6), "max_force": _r(mf, 5) if mf else None,
        "force_threshold": fthr, "scf": [_r(s, 8) for s in (scf or []) if len(s)],
        "scf_threshold": sthr, "source": source,
    }


def _outcar_conv(t: str, u: Upload) -> dict:
    parts = t.split("FREE ENERGIE OF ION-ELECTRON SYSTEM")
    energy = []
    for p in parts[1:]:
        m = re.search(rf"energy\(sigma->0\)\s*=\s*({_F})", p)
        if m:
            energy.append(float(m.group(1)))
    # SCF: TOTEN of every electronic step, grouped by ionic step
    scf: dict[int, list[float]] = {}
    for m in re.finditer(rf"Iteration\s+(\d+)\(\s*(\d+)\)(.*?)free energy\s+TOTEN\s+=\s+({_F})", t, re.S):
        scf.setdefault(int(m.group(1)), []).append(float(m.group(4)))
    scf_d = [list(np.abs(np.diff(v))) for _k, v in sorted(scf.items())]
    forces = []
    for blk in re.findall(r"TOTAL-FORCE \(eV/Angst\)\s*\n\s*-+\n(.*?)\n\s*-+", t, re.S):
        f = np.array([[float(x) for x in ln.split()[3:6]] for ln in blk.strip().splitlines()])
        if f.size:
            forces.append(float(np.linalg.norm(f, axis=1).max()))
    ediffg = re.search(rf"EDIFFG\s*=\s*({_F})", t)
    ediff = re.search(rf"EDIFF\s*=\s*({_F})", t)
    fthr = -float(ediffg.group(1)) if ediffg and float(ediffg.group(1)) < 0 else None
    return _conv("VASP", energy, forces, fthr, scf_d, float(ediff.group(1)) if ediff else None, "OUTCAR")


def _oszicar_conv(t: str) -> dict:
    energy, scf, cur = [], [], []
    for ln in t.splitlines():
        m = re.match(rf"^\s*(?:DAV|RMM|CG|DIA):\s+\d+\s+({_F})\s+({_F})", ln)
        if m:
            cur.append(abs(_num(m.group(2))))
            continue
        m = re.match(rf"^\s*\d+\s+F=\s*({_F})\s+E0=\s*({_F})", ln)
        if m:
            energy.append(_num(m.group(2)))
            scf.append(cur[1:])
            cur = []
    return _conv("VASP", energy, None, None, scf, None, "OSZICAR")


def _orca_conv(t: str) -> dict:
    energy = [float(x) * HARTREE_EV for x in re.findall(rf"FINAL SINGLE POINT ENERGY\s+({_F})", t)]
    grad = [float(x) * HA_BOHR_TO_EV_A for x in re.findall(rf"MAX gradient\s+({_F})\s+{_F}", t)]
    thr = re.search(rf"MAX gradient\s+{_F}\s+({_F})", t)
    scf = []
    for blk in re.findall(r"SCF ITERATIONS\s*\n-+\n(.*?)\n\s*\n\s*\*{5,}", t, re.S):
        d = [abs(float(m.group(1))) * HARTREE_EV for m in re.finditer(rf"^\s*\d+\s+{_F}\s+({_F})", blk, re.M)]
        scf.append(d[1:])
    return _conv(
        "ORCA", energy, grad, float(thr.group(1)) * HA_BOHR_TO_EV_A if thr else None,
        scf, None, "ORCA output",
    )


def _gaussian_conv(t: str) -> dict:
    energy = [float(x) * HARTREE_EV for x in re.findall(rf"SCF Done:\s+E\(\S+\)\s+=\s+({_F})", t)]
    mf = [float(m.group(1)) * HA_BOHR_TO_EV_A for m in re.finditer(rf"Maximum Force\s+({_F})\s+{_F}\s+(?:YES|NO)", t)]
    thr = re.search(rf"Maximum Force\s+{_F}\s+({_F})", t)
    scf, cur = [], []
    for ln in t.splitlines():
        m = re.search(rf"\bE=\s*({_F})\s+Delta-E=\s*({_F})", ln)
        if m:
            cur.append(abs(_num(m.group(2))) * HARTREE_EV)
        elif "SCF Done:" in ln:
            scf.append(cur)
            cur = []
    return _conv(
        "Gaussian", energy, mf, float(thr.group(1)) * HA_BOHR_TO_EV_A if thr else None,
        scf, None, "Gaussian output",
    )


def _qe_conv(t: str) -> dict:
    energy = [float(x) * RY_EV for x in re.findall(rf"^!\s+total energy\s+=\s+({_F})\s+Ry", t, re.M)]
    forces = []
    for blk in re.findall(r"Forces acting on atoms.*?\n\n(.*?)\n\n", t, re.S):
        f = [[float(x) for x in m] for m in re.findall(rf"atom\s+\d+\s+type\s+\d+\s+force\s+=\s+({_F})\s+({_F})\s+({_F})", blk)]
        if f:
            forces.append(float(np.linalg.norm(np.array(f), axis=1).max()) * RY_BOHR_TO_EV_A)
    scf, cur = [], []
    for ln in t.splitlines():
        m = re.search(rf"estimated scf accuracy\s+<\s+({_F})\s+Ry", ln)
        if m:
            cur.append(float(m.group(1)) * RY_EV)
        elif ln.startswith("!"):
            scf.append(cur)
            cur = []
    thr = re.search(rf"forc_conv_thr\s*=\s*({_F})", t)
    cthr = re.search(rf"convergence threshold\s+=\s+({_F})", t)
    return _conv(
        "Quantum ESPRESSO", energy, forces, None if not thr else float(thr.group(1)) * RY_BOHR_TO_EV_A,
        scf, float(cthr.group(1)) * RY_EV if cthr else None, "pw.x output",
    )


def _cp2k_conv(t: str) -> dict:
    energy = [float(x) * HARTREE_EV for x in re.findall(rf"ENERGY\| Total FORCE_EVAL \( \w+ \) energy \[(?:a\.u\.|hartree)\]:\s+({_F})", t)]
    grad = [float(x) * HA_BOHR_TO_EV_A for x in re.findall(rf"Max\. gradient\s+=\s+({_F})", t)]
    thr = re.search(rf"Conv\. limit for gradients\s+=\s+({_F})", t)
    if grad and len(grad) == len(energy) - 1:
        grad = [float("nan")] + grad
    return _conv(
        "CP2K", energy, grad, float(thr.group(1)) * HA_BOHR_TO_EV_A if thr else None,
        None, None, "CP2K output",
    )


# =========================================================================== entry point


def read_files(files: list[Upload]) -> dict:
    """Work out what figures the uploaded files can make and read their data.

    Returns ``{"datasets": {kind: data}, "notes": [...], "files": {name: tag}}``.
    """
    tags = {u.name: classify(u) for u in files}
    by = lambda t: [u for u in files if tags[u.name] == t]  # noqa: E731
    one = lambda t: (by(t) or [None])[0]  # noqa: E731
    ds: dict = {}
    notes: list[str] = []

    poscar = one("poscar")
    pos = None
    if poscar is not None:
        try:
            pos = read_poscar(poscar.text)
        except Exception as exc:  # noqa: BLE001
            notes.append(f"{poscar.name}: {exc}")
    kp = one("kpoints")
    kplab = read_kpoints_labels(kp.text) if kp is not None else None

    vr = one("vasprun")
    if vr is not None:
        v = read_vasprun(vr.data)
        if "dos" in v:
            ds["dos"] = v["dos"]
        if "bands" in v:
            b = v["bands"]
            if kplab:
                b = _relabel(b, kplab[1])
            ds["bands"] = b
        if "convergence" in v and len(v["convergence"]["energy"]) > 1:
            ds["convergence"] = v["convergence"]

    dc = one("doscar")
    if dc is not None and "dos" not in ds:
        ds["dos"] = read_doscar(dc.text, pos["atoms"] if pos else None)

    ev = one("eigenval")
    if ev is not None and "bands" not in ds:
        eig, kf, occ = read_eigenval(ev.text)
        rec = np.linalg.inv(np.array(pos["lattice"])).T if pos else None
        ef = ds.get("dos", {}).get("efermi")
        ds["bands"] = _bands_dict(
            eig, kf, rec, ef, kplab[0] if kplab else None, occ=occ,
            labels=kplab[1] if kplab else None, source="EIGENVAL",
        )
        if ef is None:
            notes.append("EIGENVAL has no Fermi level: enter it, or add the DOSCAR of the self-consistent run.")

    pd = by("qe-pdos")
    qd = one("qe-dos")
    if pd:
        ds["dos"] = read_qe_pdos(pd)
        if qd is not None:
            q = read_qe_dos(qd.text)
            ds["dos"]["efermi"] = q["efermi"]
            if ds["dos"]["total"] is None:
                ds["dos"]["total"] = q["total"]
    elif qd is not None:
        ds["dos"] = read_qe_dos(qd.text)

    pw = [u for u in by("qe-pw")]
    ef_pw = None
    for u in pw:
        ef_pw = qe_fermi(u.text) or ef_pw
    if "dos" in ds and ds["dos"].get("efermi") is None and ef_pw is not None:
        ds["dos"]["efermi"] = ef_pw

    gnu, fb = one("qe-bands-gnu"), one("qe-filband")
    if gnu is not None or fb is not None:
        dist, eig = read_qe_gnu(gnu.text) if gnu is not None else read_qe_filband(fb.text)
        bx = one("qe-bandsx")
        ticks = qe_bandsx_ticks(bx.text) if bx is not None else []
        ef = ef_pw if ef_pw is not None else ds.get("dos", {}).get("efermi")
        b = _bands_dict(eig, np.zeros((eig.shape[1], 3)), None, ef, None, distances=dist, source="bands.x")
        if ticks:
            b["ticks"] = _r(ticks, 5)
            b["labels"] = [""] * len(ticks)
        elif fb is not None and gnu is None:
            b["unit"] = "2π/a"
        b["notes"] = [n for n in b["notes"] if "reciprocal" not in n]
        if ef is None:
            notes.append("Add the pw.x output of the SCF or NSCF run to read the Fermi level, or enter it.")
        if not ticks:
            notes.append("Add the bands.x output to place the high-symmetry points, or type their positions.")
        ds["bands"] = b

    for u in files:
        t = tags[u.name]
        if t in ("orca", "gaussian", "gamess"):
            if t != "gamess":
                try:
                    vib = read_vibrations(u)
                    if vib["freq"]:
                        ds["vibrations"] = vib
                except ValueError:
                    pass
            try:
                ex = _excitations(u)
                if ex:
                    ds["uvvis"] = {"program": t, "excitations": ex}
            except Exception:  # noqa: BLE001
                pass
        if t in ("outcar", "oszicar", "orca", "gaussian", "qe-pw", "cp2k") and "convergence" not in ds:
            try:
                c = read_convergence(u)
                if len(c["energy"]) >= 1:
                    ds["convergence"] = c
            except ValueError:
                pass

    c = one("csv")
    if c is not None:
        ds["volcano"] = read_points_csv(c.text)

    for k in ("dos", "bands"):
        if k in ds:
            notes += ds[k].pop("notes", [])
    if not ds:
        known = ", ".join(sorted({t for t in tags.values() if t != "unknown"})) or "none"
        raise ValueError(f"nothing to plot in these files (recognised: {known})")
    return {"datasets": ds, "notes": notes, "files": tags}


def read_points_csv(text: str) -> dict:
    """Points for a volcano/scaling plot from a CSV table.

    Columns named ``x`` and ``y`` (and optionally ``label``, ``group``) are
    used if present; otherwise the first two numeric columns are x and y and
    the first text column labels the points. An OpenFrameCat site table works
    as it is (``dG_H`` against ``U_L_HER``).
    """
    import csv

    rows = list(csv.DictReader(io.StringIO(text)))
    if not rows:
        raise ValueError("the CSV file has no rows")
    cols = list(rows[0])

    def numeric(c):
        ok = 0
        for r in rows:
            try:
                float(r[c])
                ok += 1
            except (TypeError, ValueError):
                pass
        return ok >= max(1, len(rows) // 2)

    low = {c.lower(): c for c in cols}
    if "dg_h" in low and any(c.lower().startswith("u_l_") for c in cols):
        xc, yc = low["dg_h"], next(c for c in cols if c.lower().startswith("u_l_"))
    elif "x" in low and "y" in low:
        xc, yc = low["x"], low["y"]
    else:
        nums = [c for c in cols if numeric(c)]
        if len(nums) < 2:
            raise ValueError("the CSV needs two numeric columns (x and y)")
        xc, yc = nums[:2]
    texts = [c for c in cols if c not in (xc, yc) and not numeric(c)]
    lc = low.get("label") or (texts[0] if texts else None)
    gc = low.get("group") or low.get("metal")

    def fl(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    pts = [{"x": fl(r[xc]), "y": fl(r[yc]), "label": r.get(lc, "") if lc else "",
            "group": r.get(gc, "") if gc else ""} for r in rows]
    return {"points": pts, "x_key": xc, "y_key": yc, "x_label": axis_label(xc), "y_label": axis_label(yc)}


def axis_label(key: str) -> str:
    """Readable axis titles for OpenFrameCat-style column names."""
    if key.startswith("dG_"):
        return f"Δ$G$(*{key[3:]}) (eV)"
    if key.startswith("U_L_"):
        return f"$U_\\mathrm{{L}}$({key[4:]}) (V vs RHE)"
    return key


def _relabel(b: dict, segs) -> dict:
    ticks = b["ticks"]
    if len(segs) == len(ticks) - 1:
        lab = [segs[0][0]]
        for i in range(len(segs) - 1):
            a, c = segs[i][1], segs[i + 1][0]
            lab.append(a if a == c else f"{a}|{c}")
        lab.append(segs[-1][1])
        b["labels"] = lab
    else:
        b.setdefault("notes", []).append(
            "The KPOINTS labels do not match the number of path segments; type the labels instead."
        )
    return b


def _excitations(u: Upload) -> list[dict]:
    import tempfile

    from reticore import molcalc

    reader = {"orca": molcalc.read_orca, "gaussian": molcalc.read_gaussian, "gamess": molcalc.read_gamess}[classify(u)]
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / u.name
        p.write_bytes(u.data)
        res = reader(p)
    return [
        {"energy_ev": e.energy_ev, "f_osc": e.f_osc or 0.0, "multiplicity": e.multiplicity}
        for e in res.excitations
    ]
