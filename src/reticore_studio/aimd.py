# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The MD tab: read ab initio molecular dynamics runs and analyse them.

Readers
    VASP      XDATCAR (also variable cell), OSZICAR, OUTCAR, vasprun.xml, INCAR
    CP2K      PROJECT-pos-1.xyz, PROJECT-1.ener, PROJECT-1.cell,
              PROJECT-1.stress, and the .inp (for a fixed cell)
    QE        pw.x output of calculation='md' or 'vc-md'
    other     extended XYZ or anything else ASE reads as a trajectory

Several files of one run are opened together (for example XDATCAR + OSZICAR
+ INCAR): positions come from the trajectory file, temperature, energies and
pressure from the log files.

Analysis
    traces     temperature, potential / conserved energy, pressure, volume
    start      equilibration time picked by the largest number of
               uncorrelated samples (Chodera, JCTC 12, 1799 (2016))
    averages   mean, standard deviation and the error of the mean from the
               statistical inefficiency of each trace after the start
    drift      slope of the conserved energy, meV/atom/ps
    RDF        g(r) and coordination number n(r) for every element pair
    MSD        per element, with all time origins (FFT), centre-of-mass drift
               removed; D from a straight-line fit, also in-plane and along z

Templates
    NVT / NVE inputs for VASP, CP2K and Quantum ESPRESSO with the thermostat
    keywords from each program's manual.

The server keeps the last few runs in memory so a new start time or RDF
range does not need the files again; the page keeps the run id.
"""

from __future__ import annotations

import base64
import io
import math
import re
import tempfile
import uuid
import xml.etree.ElementTree as ET
import zipfile
from collections import OrderedDict
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from pydantic import BaseModel, Field

from .model import from_dict

HARTREE = 27.211386245988  # eV
RYDBERG = HARTREE / 2
KB_EV = 8.617333262e-5  # eV/K
RY_TIME_FS = 0.048378  # Rydberg atomic unit of time in fs (pw.x dt)
#: 1 Å^2/fs = 1e-16 cm^2 / 1e-15 s = 0.1 cm^2/s
A2FS_TO_CM2S = 0.1

#: Labels and units of the traces the page can plot.
TRACES = {
    "temperature": ("Temperature", "K"),
    "potential": ("Potential energy", "eV"),
    "conserved": ("Conserved energy", "eV"),
    "kinetic": ("Kinetic energy", "eV"),
    "pressure": ("Pressure", "kbar"),
    "volume": ("Volume", "Å³"),
}


# ====================================================================== data


@dataclass
class Run:
    """One MD run: frames (positions) and per-step traces."""

    symbols: list[str]
    positions: np.ndarray  # (nf, N, 3) Å, as written (may be wrapped)
    cells: np.ndarray | None  # (nf, 3, 3) Å, or None for a molecule
    frame_time: np.ndarray  # (nf,) fs
    traces: dict[str, np.ndarray] = field(default_factory=dict)  # includes "time"
    program: str = ""
    files: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    dt_known: bool = True

    @property
    def periodic(self) -> bool:
        return self.cells is not None and abs(np.linalg.det(self.cells[0])) > 1e-6

    @property
    def nframes(self) -> int:
        return len(self.positions)


_CACHE: OrderedDict[str, Run] = OrderedDict()
_CACHE_SIZE = 4


def _remember(run: Run) -> str:
    key = uuid.uuid4().hex[:12]
    _CACHE[key] = run
    while len(_CACHE) > _CACHE_SIZE:
        _CACHE.popitem(last=False)
    return key


def _recall(key: str) -> Run:
    try:
        run = _CACHE[key]
    except KeyError:
        raise HTTPException(
            404, "This run is no longer in memory (the Studio was restarted). Open the files again."
        ) from None
    _CACHE.move_to_end(key)
    return run


# ====================================================================== readers

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"


def _f(s: str) -> float:
    return float(s.replace("D", "E").replace("d", "e"))


def read_xdatcar(text: str) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Frames of an XDATCAR. Handles a header before every frame (NpT runs)."""
    lines = text.splitlines()
    i, n = 0, len(lines)
    symbols: list[str] | None = None
    cell = None
    pos, cells = [], []
    while i < n:
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        low = line.lower()
        if low.startswith(("direct configuration", "cartesian configuration")) or low in ("direct", "cartesian"):
            if symbols is None or cell is None:
                raise ValueError("XDATCAR: configuration before the header")
            nat = len(symbols)
            block = np.array([[float(x) for x in lines[i + 1 + k].split()[:3]] for k in range(nat)])
            if low.startswith("cart"):
                block = np.linalg.solve(cell.T, block.T).T
            pos.append(block @ cell)
            cells.append(cell)
            i += 1 + nat
            continue
        # header: title, scale, 3 vectors, [species], counts
        scale = float(lines[i + 1].split()[0])
        vec = np.array([[float(x) for x in lines[i + 2 + k].split()[:3]] for k in range(3)])
        if scale < 0:  # a negative scale is the cell volume
            vec *= (-scale / abs(np.linalg.det(vec))) ** (1 / 3)
        else:
            vec *= scale
        cell = vec
        t1 = lines[i + 5].split()
        if all(t.isdigit() for t in t1):
            counts = [int(t) for t in t1]
            names = lines[i].split()[: len(counts)]
            i += 6
        else:
            names = [t.split("/")[0].split("_")[0] for t in t1]
            counts = [int(t) for t in lines[i + 6].split()]
            i += 7
        symbols = [s for s, c in zip(names, counts, strict=True) for _ in range(c)]
    if not pos:
        raise ValueError("XDATCAR has no configurations")
    return symbols, np.array(pos), np.array(cells)


def read_oszicar(text: str) -> dict[str, np.ndarray]:
    """MD lines of an OSZICAR: T, E (conserved), F (potential), EK."""
    rx = re.compile(
        rf"^\s*(\d+)\s+T=\s*({_NUM})\s+E=\s*({_NUM})\s+F=\s*({_NUM})\s+E0=\s*({_NUM})\s+EK=\s*({_NUM})",
        re.MULTILINE,
    )
    rows = [tuple(_f(x) for x in m.groups()) for m in rx.finditer(text)]
    if not rows:
        return {}
    a = np.array(rows)
    return {"step": a[:, 0], "temperature": a[:, 1], "conserved": a[:, 2], "potential": a[:, 3], "kinetic": a[:, 5]}


def _incar_value(text: str, tag: str) -> str | None:
    m = re.search(rf"^\s*{tag}\s*=\s*([^\s#!;]+)", text, re.MULTILINE | re.IGNORECASE)
    return m.group(1) if m else None


def read_incar(text: str) -> dict:
    out = {}
    for tag in ("POTIM", "NBLOCK", "TEBEG"):
        v = _incar_value(text, tag)
        if v is not None:
            try:
                out[tag] = float(v)
            except ValueError:
                pass
    return out


def read_outcar_md(text: str) -> tuple[dict, dict]:
    """Traces and run settings (POTIM, NBLOCK) from an OUTCAR."""
    settings = {}
    m = re.search(rf"POTIM\s*=\s*({_NUM})", text)
    if m:
        settings["POTIM"] = _f(m.group(1))
    m = re.search(r"NBLOCK\s*=\s*(\d+)", text)
    if m:
        settings["NBLOCK"] = float(m.group(1))
    tr = {}
    temp = [_f(x) for x in re.findall(rf"\(temperature\s+({_NUM})\s*K\)", text)]
    if temp:
        tr["temperature"] = np.array(temp)
    pot = [_f(x) for x in re.findall(rf"free  energy\s+TOTEN\s*=\s*({_NUM})", text)]
    if pot:
        tr["potential"] = np.array(pot)
    tot = [_f(x) for x in re.findall(rf"total energy\s+ETOTAL\s*=\s*({_NUM})", text)]
    if tot:
        tr["conserved"] = np.array(tot)
    ek = [_f(x) for x in re.findall(rf"kinetic energy EKIN\s*=\s*({_NUM})", text)]
    if ek:
        tr["kinetic"] = np.array(ek)
    pr = [_f(x) for x in re.findall(rf"total pressure\s*=\s*({_NUM})\s*kB", text)]
    if not pr:
        pr = [_f(x) for x in re.findall(rf"external pressure\s*=\s*({_NUM})\s*kB", text)]
    if pr:
        tr["pressure"] = np.array(pr)
    vol = [_f(x) for x in re.findall(rf"volume of cell\s*:\s*({_NUM})", text)]
    if len(vol) > 1:
        tr["volume"] = np.array(vol[1:])  # the first one is the starting cell
    return tr, settings


def read_vasprun(data: bytes) -> tuple[list[str], np.ndarray, np.ndarray, dict, dict]:
    """Frames, traces and settings from vasprun.xml (streamed)."""
    symbols: list[str] = []
    settings: dict = {}
    pos, cells, rows = [], [], []
    stress_p: list[float] = []
    cell = None
    depth_calc = 0
    for event, el in ET.iterparse(io.BytesIO(data), events=("start", "end")):
        tag = el.tag
        if event == "start":
            if tag == "calculation":
                depth_calc += 1
            continue
        if tag == "i" and el.get("name") in ("POTIM", "NBLOCK") and depth_calc == 0:
            try:
                settings[el.get("name")] = float(el.text)
            except (TypeError, ValueError):
                pass
        elif tag == "array" and el.get("name") == "atoms":
            symbols = [rc[0].text.strip() for rc in el.iter("rc")]
        elif tag == "varray" and el.get("name") == "basis" and depth_calc:
            cell = np.array([[float(x) for x in v.text.split()] for v in el.findall("v")])
        elif tag == "varray" and el.get("name") == "positions" and depth_calc:
            frac = np.array([[float(x) for x in v.text.split()] for v in el.findall("v")])
            pos.append(frac @ cell)
            cells.append(cell)
        elif tag == "varray" and el.get("name") == "stress" and depth_calc:
            s = np.array([[float(x) for x in v.text.split()] for v in el.findall("v")])
            stress_p.append(np.trace(s) / 3.0)
        elif tag == "calculation":
            depth_calc -= 1
            en = {}
            for e in el.findall("energy/i"):
                try:
                    en[e.get("name").strip()] = float(e.text)
                except (TypeError, ValueError):
                    pass
            rows.append(en)
            el.clear()
    if not pos:
        raise ValueError("vasprun.xml has no ionic steps")
    tr: dict[str, np.ndarray] = {}
    if rows and all("e_fr_energy" in r for r in rows):
        tr["potential"] = np.array([r["e_fr_energy"] for r in rows])
    if rows and all("kinetic" in r for r in rows):
        ek = np.array([r["kinetic"] for r in rows])
        tr["kinetic"] = ek
        ndof = max(3 * len(symbols) - 3, 1)
        tr["temperature"] = 2 * ek / (ndof * KB_EV)
    if rows and all("total" in r for r in rows):
        tr["conserved"] = np.array([r["total"] for r in rows])
    if len(stress_p) == len(rows):
        # vasprun "stress" (kB) is positive when compressed, like OUTCAR's
        # external pressure (ASE reads it as stress = -value)
        tr["pressure"] = np.array(stress_p)
    vols = np.array([abs(np.linalg.det(c)) for c in cells])
    if np.ptp(vols) > 1e-6:
        tr["volume"] = vols
    return symbols, np.array(pos), np.array(cells), tr, settings


def read_xyz_frames(text: str) -> tuple[list[str], np.ndarray, list[str]]:
    """Plain or CP2K XYZ trajectory; returns symbols, positions, comment lines."""
    lines = text.splitlines()
    i, n = 0, len(lines)
    symbols = None
    pos, comments = [], []
    while i < n:
        if not lines[i].strip():
            i += 1
            continue
        nat = int(lines[i].split()[0])
        comments.append(lines[i + 1] if i + 1 < n else "")
        block = lines[i + 2 : i + 2 + nat]
        if len(block) < nat:
            break  # a run cut off mid-frame
        sy = [b.split()[0] for b in block]
        xyz = np.array([[float(x) for x in b.split()[1:4]] for b in block])
        if symbols is None:
            symbols = sy
        pos.append(xyz)
        i += 2 + nat
    if not pos:
        raise ValueError("No frames in the XYZ file")
    return symbols, np.array(pos), comments


def read_cp2k_ener(text: str) -> dict[str, np.ndarray]:
    rows = []
    for line in text.splitlines():
        t = line.split()
        if not t or t[0].startswith("#"):
            continue
        try:
            rows.append([float(x) for x in t[:6]])
        except ValueError:
            continue
    if not rows:
        return {}
    a = np.array(rows)
    return {
        "step": a[:, 0], "time": a[:, 1], "kinetic": a[:, 2] * HARTREE,
        "temperature": a[:, 3], "potential": a[:, 4] * HARTREE, "conserved": a[:, 5] * HARTREE,
    }


def read_cp2k_cell(text: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Step, time and cell of every line of PROJECT-1.cell."""
    steps, times, cells = [], [], []
    for line in text.splitlines():
        t = line.split()
        if not t or t[0].startswith("#") or len(t) < 11:
            continue
        steps.append(float(t[0]))
        times.append(float(t[1]))
        cells.append(np.array([float(x) for x in t[2:11]]).reshape(3, 3))
    return np.array(steps), np.array(times), np.array(cells)


def read_cp2k_stress(text: str) -> dict[str, np.ndarray]:
    """Pressure (kbar) from PROJECT-1.stress (bar, 9 components)."""
    rows = []
    for line in text.splitlines():
        t = line.split()
        if not t or t[0].startswith("#") or len(t) < 11:
            continue
        rows.append([float(x) for x in t[:11]])
    if not rows:
        return {}
    a = np.array(rows)
    p = (a[:, 2] + a[:, 6] + a[:, 10]) / 3.0 / 1000.0
    return {"step": a[:, 0], "time": a[:, 1], "pressure": p}


def read_cp2k_inp_cell(text: str) -> np.ndarray | None:
    m = re.search(r"&CELL\b(.*?)&END\s+CELL", text, re.DOTALL | re.IGNORECASE)
    if not m:
        return None
    body = m.group(1)
    abc = re.search(rf"^\s*ABC\s*(?:\[[^\]]*\])?\s+({_NUM})\s+({_NUM})\s+({_NUM})", body, re.MULTILINE | re.IGNORECASE)
    if abc:
        a, b, c = (_f(x) for x in abc.groups())
        ang = re.search(rf"^\s*ALPHA_BETA_GAMMA\s*(?:\[[^\]]*\])?\s+({_NUM})\s+({_NUM})\s+({_NUM})", body, re.MULTILINE | re.IGNORECASE)
        if ang:
            from ase.geometry import cellpar_to_cell

            return np.array(cellpar_to_cell([a, b, c, *(_f(x) for x in ang.groups())]))
        return np.diag([a, b, c])
    vec = []
    for k in "ABC":
        mv = re.search(rf"^\s*{k}\s*(?:\[[^\]]*\])?\s+({_NUM})\s+({_NUM})\s+({_NUM})", body, re.MULTILINE | re.IGNORECASE)
        if not mv:
            return None
        vec.append([_f(x) for x in mv.groups()])
    return np.array(vec)


def read_qe_md(text: str, data: bytes, fname: str) -> Run:
    """pw.x output of an MD run: frames through ASE, traces from the log."""
    from ase.io import read

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "pw.out"
        p.write_bytes(data)
        frames = read(p, format="espresso-out", index=":")
    if not frames:
        raise ValueError("No structures in the pw.x output")
    tr: dict[str, np.ndarray] = {}
    temp = [_f(x) for x in re.findall(rf"^\s*temperature\s*=\s*({_NUM})\s*K", text, re.MULTILINE)]
    const = [_f(x) for x in re.findall(rf"Ekin \+ Etot \(const\)\s*=\s*({_NUM})\s*Ry", text)]
    ekin = [_f(x) for x in re.findall(rf"kinetic energy \(Ekin\)\s*=\s*({_NUM})\s*Ry", text)]
    etot = [_f(x) for x in re.findall(rf"^!\s*total energy\s*=\s*({_NUM})\s*Ry", text, re.MULTILINE)]
    press = [_f(x) for x in re.findall(rf"P=\s*({_NUM})", text)]
    times = [_f(x) for x in re.findall(rf"^\s*time\s*=\s*({_NUM})\s*pico-seconds", text, re.MULTILINE)]
    nsteps = len(temp)
    notes = []
    if nsteps:
        tr["temperature"] = np.array(temp)
        if len(const) >= nsteps:
            tr["conserved"] = np.array(const[:nsteps]) * RYDBERG
        if len(ekin) >= nsteps:
            tr["kinetic"] = np.array(ekin[:nsteps]) * RYDBERG
        if len(etot) >= nsteps:
            tr["potential"] = np.array(etot[:nsteps]) * RYDBERG
        if len(press) >= nsteps:
            tr["pressure"] = np.array(press[:nsteps])
    dt = None
    if len(times) >= 2:
        dt = (times[-1] - times[0]) / (len(times) - 1) * 1000.0
    else:
        m = re.search(rf"[Tt]ime step\s*=\s*({_NUM})", text)
        if m:
            dt = _f(m.group(1)) * RY_TIME_FS
    symbols = frames[0].get_chemical_symbols()
    pos = np.array([f.positions for f in frames])
    cells = np.array([np.array(f.cell) for f in frames])
    vols = np.array([abs(np.linalg.det(c)) for c in cells])
    if np.ptp(vols) > 1e-6:
        tr["volume"] = vols[1 : nsteps + 1] if len(vols) > nsteps else vols
    run = Run(symbols, pos, cells, np.zeros(len(pos)), tr, "Quantum ESPRESSO", [fname], notes)
    run._dt = dt  # type: ignore[attr-defined]
    return run


# ====================================================================== assembling a run


def _kind(name: str, head: str) -> str:
    low = name.lower()
    if "xdatcar" in low:
        return "xdatcar"
    if "oszicar" in low:
        return "oszicar"
    if "outcar" in low:
        return "outcar"
    if "incar" in low:
        return "incar"
    if low.endswith(".xml") or "vasprun" in low:
        return "vasprun"
    if low.endswith(".ener"):
        return "ener"
    if low.endswith(".cell"):
        return "cell"
    if low.endswith(".stress"):
        return "stress"
    if low.endswith((".inp", ".restart")):
        return "cp2kinp"
    if "Program PWSCF" in head or "PWSCF" in head[:4000]:
        return "qe"
    if low.endswith(".extxyz") or "Lattice=" in head[:2000]:
        return "ase"
    if low.endswith(".xyz"):
        return "xyz"
    if low.endswith(".traj"):
        return "ase"
    if "T=" in head and "E0=" in head:
        return "oszicar"
    if "Direct configuration" in head:
        return "xdatcar"
    return "ase"


def build_run(uploads: list[tuple[str, bytes]], dt_fs: float | None = None,
              cell_abc: list[float] | None = None) -> Run:
    """Put one run together from the files the user opened."""
    by: dict[str, tuple[str, bytes, str]] = {}
    for name, data in uploads:
        head = data[:200000].decode(errors="replace")
        k = _kind(name, head)
        if k in by:
            raise ValueError(f"Two {k} files ({by[k][0]} and {name}): open the files of one run at a time.")
        by[k] = (name, data, head)

    def txt(k: str) -> str:
        return by[k][1].decode(errors="replace")

    notes: list[str] = []
    settings: dict = {}
    traces: dict[str, np.ndarray] = {}
    run: Run | None = None
    program = ""

    # ---------------- VASP
    if "incar" in by:
        settings.update(read_incar(txt("incar")))
    if "outcar" in by:
        tr, st = read_outcar_md(txt("outcar"))
        for k, v in st.items():
            settings.setdefault(k, v)
        traces.update(tr)
        program = "VASP"
    if "vasprun" in by:
        sy, pos, cells, tr, st = read_vasprun(by["vasprun"][1])
        for k, v in st.items():
            settings.setdefault(k, v)
        traces.update(tr)
        run = Run(sy, pos, cells, np.zeros(len(pos)), program="VASP")
        settings.setdefault("NBLOCK", 1.0)  # vasprun stores every ionic step
        settings["_frames_every_step"] = True
    if "oszicar" in by:
        traces.update({k: v for k, v in read_oszicar(txt("oszicar")).items() if k != "step"})
        program = "VASP"
    if "xdatcar" in by:
        sy, pos, cells = read_xdatcar(txt("xdatcar"))
        run = Run(sy, pos, cells, np.zeros(len(pos)), program="VASP")
        settings.pop("_frames_every_step", None)
        vols = np.array([abs(np.linalg.det(c)) for c in cells])
        if np.ptp(vols) > 1e-6 and "volume" not in traces:
            traces["volume_frames"] = vols
    if "outcar" in by and run is None:
        from ase.io import read

        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "OUTCAR"
            p.write_bytes(by["outcar"][1])
            frames = read(p, format="vasp-out", index=":")
        run = Run(frames[0].get_chemical_symbols(), np.array([f.positions for f in frames]),
                  np.array([np.array(f.cell) for f in frames]), np.zeros(len(frames)), program="VASP")
        settings["_frames_every_step"] = True

    if program == "VASP" or (run is not None and run.program == "VASP"):
        program = "VASP"
        potim = dt_fs or settings.get("POTIM")
        if potim is None:
            potim = 1.0
            notes.append("POTIM not found (add the INCAR or OUTCAR, or type the time step): 1 fs assumed.")
        nblock = 1.0 if settings.get("_frames_every_step") else settings.get("NBLOCK", 1.0)
        if run is not None:
            run.frame_time = np.arange(run.nframes) * potim * nblock
        ns = max((len(v) for k, v in traces.items() if k != "volume_frames"), default=0)
        traces["time"] = np.arange(1, ns + 1) * potim
        if "volume_frames" in traces:
            vf = traces.pop("volume_frames")
            if run is not None and ns:
                traces["volume"] = np.interp(traces["time"], run.frame_time, vf)
        settings["dt"] = potim

    # ---------------- CP2K
    if any(k in by for k in ("ener", "cell", "stress", "cp2kinp")) or (
        "xyz" in by and re.search(r"i\s*=\s*\d+\s*,\s*time\s*=", by["xyz"][2][:4000])
    ):
        program = "CP2K"
        if "ener" in by:
            ener = read_cp2k_ener(txt("ener"))
            traces.update({k: v for k, v in ener.items() if k not in ("step",)})
        if "stress" in by:
            st = read_cp2k_stress(txt("stress"))
            if st and "time" in traces:
                traces["pressure"] = np.interp(traces["time"], st["time"], st["pressure"])
            elif st:
                traces["pressure"] = st["pressure"]
                traces.setdefault("time", st["time"])
        if "xyz" in by:
            sy, pos, comments = read_xyz_frames(txt("xyz"))
            ft = []
            for c in comments:
                m = re.search(rf"time\s*=\s*({_NUM})", c)
                ft.append(_f(m.group(1)) if m else np.nan)
            ft = np.array(ft)
            cells = None
            if "cell" in by:
                _st, ct, cc = read_cp2k_cell(txt("cell"))
                if len(cc):
                    idx = np.searchsorted(ct, np.nan_to_num(ft, nan=0.0) - 1e-6).clip(0, len(cc) - 1)
                    cells = cc[idx]
                    vols = np.array([abs(np.linalg.det(c)) for c in cc])
                    if np.ptp(vols) > 1e-6:
                        t_ref = traces.get("time", ct)
                        traces["volume"] = np.interp(t_ref, ct, vols)
            if cells is None and "cp2kinp" in by:
                c = read_cp2k_inp_cell(txt("cp2kinp"))
                if c is not None:
                    cells = np.repeat(c[None], len(pos), axis=0)
            if cells is None and cell_abc:
                cells = np.repeat(np.diag(cell_abc)[None], len(pos), axis=0)
            if cells is None:
                notes.append("No cell found: add PROJECT-1.cell or the .inp, or type the box lengths, for RDF and unwrapped MSD.")
            run = Run(sy, pos, cells, ft, program="CP2K")
            if np.isnan(ft).any():
                d = dt_fs or 0.5
                run.frame_time = np.arange(len(pos)) * d
                notes.append(f"Frame times not in the XYZ comments: {d} fs per frame assumed.")
        if "time" in traces:
            settings["dt"] = float(np.median(np.diff(traces["time"]))) if len(traces["time"]) > 1 else None

    # ---------------- Quantum ESPRESSO
    if "qe" in by:
        name, data, _ = by["qe"]
        run = read_qe_md(data.decode(errors="replace"), data, name)
        program = "Quantum ESPRESSO"
        dt = dt_fs or getattr(run, "_dt", None)
        if dt is None:
            dt = 20 * RY_TIME_FS
            notes.append("Time step not found in the output: pw.x default dt = 20 Ry a.u. (0.968 fs) assumed.")
        traces.update(run.traces)
        n = max((len(v) for v in traces.values()), default=0)
        traces["time"] = np.arange(1, n + 1) * dt
        run.frame_time = np.arange(run.nframes) * dt
        settings["dt"] = dt

    # ---------------- anything ASE reads
    if run is None and ("ase" in by or "xyz" in by):
        from ase.io import read

        k = "ase" if "ase" in by else "xyz"
        name, data, _ = by[k]
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / Path(name).name
            p.write_bytes(data)
            frames = read(p, index=":")
        if not isinstance(frames, list):
            frames = [frames]
        sy = frames[0].get_chemical_symbols()
        pos = np.array([f.positions for f in frames])
        cells = None
        if frames[0].pbc.any() and frames[0].cell.volume > 1e-6:
            cells = np.array([np.array(f.cell) for f in frames])
        elif cell_abc:
            cells = np.repeat(np.diag(cell_abc)[None], len(pos), axis=0)
        d = dt_fs or 1.0
        ft = np.arange(len(pos)) * d
        if all("time" in f.info for f in frames):
            ft = np.array([float(f.info["time"]) for f in frames])
        elif not dt_fs:
            notes.append("No frame times in the file: 1 fs per frame assumed (type the time between frames).")
        run = Run(sy, pos, cells, ft, program=program or "Trajectory")
        for key, src in (("potential", "energy"), ("temperature", "temperature")):
            if all(src in f.info for f in frames):
                traces[key] = np.array([float(f.info[src]) for f in frames])
        if traces:
            traces["time"] = ft

    if run is None:
        if traces:
            raise ValueError("These files hold energies but no positions: add the XDATCAR, -pos-1.xyz or trajectory file.")
        raise ValueError("No trajectory found in these files.")
    if run.nframes < 2:
        raise ValueError("The trajectory has only one frame.")

    # pad traces to one length
    if traces:
        lens = [len(v) for k, v in traces.items()]
        n = min(lens)
        if max(lens) != n:
            notes.append("Traces of different length were cut to the shortest.")
        traces = {k: np.asarray(v[:n], float) for k, v in traces.items()}
    run.traces = traces
    run.program = program or run.program
    run.files = [u[0] for u in uploads]
    run.notes = notes + run.notes
    if dt_fs is None and any("assumed" in x for x in notes):
        run.dt_known = False
    if cell_abc and run.cells is None:
        run.cells = np.repeat(np.diag(cell_abc)[None], run.nframes, axis=0)
    return run


# ====================================================================== statistics


def autocorrelation(x: np.ndarray) -> np.ndarray:
    """Normalised autocorrelation function (FFT)."""
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    if n < 2 or not np.any(x):
        return np.ones(1)
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    return acf / acf[0]


def statistical_inefficiency(x: np.ndarray, mintime: int = 3) -> float:
    """g = 1 + 2 sum (1 - t/N) C(t), cut where C first drops to zero (pymbar)."""
    n = len(x)
    if n < 3:
        return 1.0
    c = autocorrelation(x)
    g = 1.0
    for t in range(1, n - 1):
        if c[t] <= 0 and t > mintime:
            break
        g += 2.0 * c[t] * (1.0 - t / n)
    return max(g, 1.0)


def detect_equilibration(x: np.ndarray, ncand: int = 100) -> tuple[int, float, float]:
    """Start index t0 that maximises the effective sample size N_eff = (N - t0)/g.

    Chodera, J. Chem. Theory Comput. 12, 1799 (2016). Candidates are spread
    over the first 3/4 of the run. Returns (t0, g, N_eff).
    """
    x = np.asarray(x, float)
    n = len(x)
    if n < 10:
        return 0, 1.0, float(n)
    cands = np.unique(np.linspace(0, int(n * 0.75), min(ncand, int(n * 0.75) + 1)).astype(int))
    best = (0, 1.0, -1.0)
    for t0 in cands:
        g = statistical_inefficiency(x[t0:])
        neff = (n - t0) / g
        if neff > best[2]:
            best = (int(t0), g, neff)
    return best


def summary_stats(x: np.ndarray) -> dict:
    x = np.asarray(x, float)
    if len(x) < 2:
        return {"mean": float(x.mean()) if len(x) else None, "std": None, "sem": None, "g": None}
    g = statistical_inefficiency(x)
    return {"mean": float(x.mean()), "std": float(x.std(ddof=1)), "sem": float(x.std(ddof=1) / math.sqrt(len(x) / g)), "g": g}


def trace_analysis(run: Run, start_fs: float | None = None) -> dict:
    """Equilibration start, averages after it, and the NVE energy drift."""
    tr = run.traces
    out: dict = {"start_fs": 0.0, "auto": start_fs is None, "averages": {}, "basis": None}
    if "time" not in tr or len(tr["time"]) < 2:
        out["start_fs"] = float(start_fs or 0.0)
        return out
    t = tr["time"]
    if start_fs is None:
        t0s = []
        for key in ("potential", "temperature"):
            if key in tr and len(tr[key]) >= 10:
                i0, _g, _ne = detect_equilibration(tr[key])
                t0s.append((float(t[i0]), key))
        if t0s:
            t0, key = max(t0s)
            out["start_fs"] = t0 if t0 > t[0] else 0.0
            out["basis"] = [k for _, k in t0s]
    else:
        out["start_fs"] = float(start_fs)
    mask = t >= out["start_fs"]
    if mask.sum() < 2:
        mask = np.ones_like(t, bool)
    for key in TRACES:
        if key in tr:
            out["averages"][key] = summary_stats(tr[key][mask])
    if "conserved" in tr and mask.sum() > 2:
        tt = t[mask]
        slope = np.polyfit(tt, tr["conserved"][mask], 1)[0]  # eV/fs
        out["drift_meV_atom_ps"] = float(slope * 1000.0 * 1000.0 / len(run.symbols))
    out["analysed_ps"] = float((t[mask][-1] - t[mask][0]) / 1000.0) if mask.sum() > 1 else 0.0
    return out


# ====================================================================== structure analysis


def _frame_start(run: Run, start_fs: float) -> int:
    i = int(np.searchsorted(run.frame_time, start_fs - 1e-9))
    return min(i, run.nframes - 2)


def _pairs(symbols: list[str]) -> list[tuple[str, str]]:
    els = sorted(set(symbols), key=lambda e: (symbols.index(e)))
    return [(a, b) for i, a in enumerate(els) for b in els[i:]]


def rdf(run: Run, start_fs: float = 0.0, rmax: float | None = None, dr: float = 0.02,
        max_frames: int = 400, pairs: list[tuple[str, str]] | None = None) -> dict:
    """g(r) and running coordination number for each element pair."""
    if not run.periodic:
        raise ValueError("The RDF needs a periodic cell. Add the cell file or type the box lengths.")
    from ase import Atoms
    from ase.neighborlist import neighbor_list

    i0 = _frame_start(run, start_fs)
    idx = np.arange(i0, run.nframes)
    if len(idx) > max_frames:
        idx = idx[np.linspace(0, len(idx) - 1, max_frames).astype(int)]
    cell0 = run.cells[i0]
    vol0 = abs(np.linalg.det(cell0))
    heights = vol0 / np.linalg.norm(np.cross(cell0[[1, 2, 0]], cell0[[2, 0, 1]]), axis=1)
    if rmax is None:
        # neighbour lists see every image, so g(r) is still right past half the cell
        rmax = float(min(max(0.5 * heights.min(), 6.0), 10.0))
    rmax = float(min(max(rmax, 1.0), 15.0))
    nb = max(round(rmax / dr), 10)
    edges = np.linspace(0.0, rmax, nb + 1)
    r = 0.5 * (edges[1:] + edges[:-1])
    shell = 4.0 / 3.0 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    sym = np.array(run.symbols)
    pairs = pairs or _pairs(run.symbols)
    counts = {p: np.zeros(nb) for p in pairs}
    vol_sum = 0.0
    for k in idx:
        at = Atoms(run.symbols, positions=run.positions[k], cell=run.cells[k], pbc=True)
        ii, jj, dd = neighbor_list("ijd", at, rmax)
        other = ii != jj  # an atom's own periodic image sits exactly one lattice vector away: not a neighbour
        ii, jj, dd = ii[other], jj[other], dd[other]
        vol_sum += abs(np.linalg.det(run.cells[k]))
        si, sj = sym[ii], sym[jj]
        for a, b in pairs:
            sel = (si == a) & (sj == b)  # every a-b pair once, seen from the a atom
            counts[(a, b)] += np.histogram(dd[sel], bins=edges)[0]
    nfr = len(idx)
    vol = vol_sum / nfr
    out = []
    for a, b in pairs:
        na, nbb = int((sym == a).sum()), int((sym == b).sum())
        nb_eff = nbb - 1 if a == b else nbb
        if na == 0 or nb_eff <= 0:
            continue
        rho_b = nb_eff / vol
        g = counts[(a, b)] / (nfr * na * rho_b * shell)
        cn = np.cumsum(counts[(a, b)]) / (nfr * na)  # neighbours of an a atom within r
        peak = _first_peak(r, g)
        out.append({
            "pair": f"{a}-{b}", "a": a, "b": b, "r": np.round(r, 4).tolist(), "g": np.round(g, 4).tolist(),
            "cn": np.round(cn, 4).tolist(), **peak,
            "cn_first_shell": float(np.interp(peak["r_min"], r, cn)) if peak.get("r_min") else None,
        })
    half = float(0.5 * heights.min())
    note = None
    if rmax > half + 1e-6:
        note = (f"Past half the cell width ({half:.2f} Å) the neighbours are periodic images of the same "
                "few atoms, so read g(r) there with care.")
    return {"rmax": rmax, "dr": dr, "frames_used": int(nfr), "volume": float(vol), "pairs": out,
            "start_frame": int(i0), "half_cell": half, "note": note}


def _first_peak(r: np.ndarray, g: np.ndarray) -> dict:
    """First peak of g(r) and the minimum that closes the first shell.

    g is smoothed over about 0.15 Å first, so noise from a short run does not
    count as a minimum. The minimum is the lowest point between the first
    drop below g = 1 after the peak and the next rise above 1.
    """
    if not np.any(g > 0):
        return {"r_peak": None, "g_peak": None, "r_min": None}
    dr = float(r[1] - r[0]) if len(r) > 1 else 0.02
    w = max(1, round(0.075 / dr))
    x = np.arange(-3 * w, 3 * w + 1)
    ker = np.exp(-0.5 * (x / w) ** 2)
    sm = np.convolve(g, ker / ker.sum(), mode="same")
    above = np.where(sm > 1.0)[0]
    if not len(above):
        ip = int(np.argmax(sm))
    else:
        ip = int(above[0])
        while ip + 1 < len(sm) and sm[ip + 1] >= sm[ip]:
            ip += 1
    below = np.where(sm[ip:] < 1.0)[0]
    r_min = None
    if len(below):
        a = ip + int(below[0])
        back = np.where(sm[a:] > 1.0)[0]
        b = a + int(back[0]) if len(back) else len(sm) - 1
        im = a + int(np.argmin(sm[a : b + 1]))
        if im < len(r) - 1:
            r_min = float(r[im])
    return {"r_peak": float(r[ip]), "g_peak": float(sm[ip]), "r_min": r_min}


def unwrap(run: Run, start: int = 0) -> np.ndarray:
    """Continuous positions from frame `start` (removes jumps across the cell)."""
    pos = run.positions[start:]
    if not run.periodic:
        return pos.copy()
    cells = run.cells[start:]
    inv = np.linalg.inv(cells)
    frac = np.einsum("fni,fij->fnj", pos, inv)
    d = np.diff(frac, axis=0)
    d -= np.round(d)
    frac_u = np.concatenate([frac[:1], frac[:1] + np.cumsum(d, axis=0)], axis=0)
    return np.einsum("fni,fij->fnj", frac_u, cells)


def _msd_fft(x: np.ndarray) -> np.ndarray:
    """MSD of one coordinate series over all time origins (x: (nf, N))."""
    n = x.shape[0]
    d = x ** 2
    d = np.concatenate([d, np.zeros((1, x.shape[1]))])
    s2 = np.fft.irfft(np.abs(np.fft.rfft(x, 2 * n, axis=0)) ** 2, axis=0)[:n]
    s2 /= (n - np.arange(n))[:, None]
    q = 2 * d.sum(axis=0)
    s1 = np.zeros((n, x.shape[1]))
    for m in range(n):
        q = q - d[m - 1] - d[n - m]
        s1[m] = q / (n - m)
    return s1 - 2 * s2


def msd(run: Run, start_fs: float = 0.0, fit: tuple[float, float] = (0.1, 0.5),
        max_lag_frac: float = 0.5) -> dict:
    """MSD per element and diffusion coefficients."""
    from ase.data import atomic_masses, atomic_numbers

    i0 = _frame_start(run, start_fs)
    pos = unwrap(run, i0)
    nf = len(pos)
    if nf < 4:
        raise ValueError("Too few frames after the start time for an MSD.")
    sym = np.array(run.symbols)
    m = np.array([atomic_masses[atomic_numbers[s]] for s in run.symbols])
    com = (pos * m[None, :, None]).sum(axis=1) / m.sum()
    pos = pos - com[:, None, :]  # remove centre-of-mass drift
    t = run.frame_time[i0:] - run.frame_time[i0]
    dt = float(np.median(np.diff(t))) if nf > 1 else 1.0
    nlag = max(int(nf * max_lag_frac), 3)
    lag = np.arange(nlag) * dt
    per = [_msd_fft(pos[:, :, k])[:nlag] for k in range(3)]  # (nlag, N) each
    lo, hi = sorted(fit)
    i_lo, i_hi = max(int(lo * (nlag - 1)), 1), max(int(hi * (nlag - 1)), 2)
    out = []
    for el in sorted(set(run.symbols), key=run.symbols.index):
        sel = sym == el
        xyz = [p[:, sel].mean(axis=1) for p in per]
        tot = xyz[0] + xyz[1] + xyz[2]
        res = {"element": el, "count": int(sel.sum()), "msd": np.round(tot, 5).tolist(),
               "msd_xy": np.round(xyz[0] + xyz[1], 5).tolist(), "msd_z": np.round(xyz[2], 5).tolist()}
        tt, yy = lag[i_lo : i_hi + 1], tot[i_lo : i_hi + 1]
        if len(tt) >= 2 and np.ptp(tt) > 0:
            (s, c), cov = np.polyfit(tt, yy, 1, cov=True) if len(tt) > 2 else (np.polyfit(tt, yy, 1), np.zeros((2, 2)))
            s_err = float(math.sqrt(max(cov[0, 0], 0.0)))
            sxy = np.polyfit(tt, (xyz[0] + xyz[1])[i_lo : i_hi + 1], 1)[0]
            sz = np.polyfit(tt, xyz[2][i_lo : i_hi + 1], 1)[0]
            pos_t = (tt > 0) & (yy > 0)
            alpha = float(np.polyfit(np.log(tt[pos_t]), np.log(yy[pos_t]), 1)[0]) if pos_t.sum() > 2 else None
            res.update({
                "D_cm2_s": float(s / 6 * A2FS_TO_CM2S), "D_err_cm2_s": float(s_err / 6 * A2FS_TO_CM2S),
                "D_xy_cm2_s": float(sxy / 4 * A2FS_TO_CM2S), "D_z_cm2_s": float(sz / 2 * A2FS_TO_CM2S),
                "fit_slope_A2_ps": float(s * 1000.0), "fit_intercept_A2": float(c),
                "alpha": alpha,
            })
            if alpha is not None and alpha < 0.8:
                res["warning"] = ("MSD grows slower than linearly (caged or solid-like): D is an upper bound; "
                                  "run longer or move the fit window to later times.")
            elif alpha is not None and alpha > 1.3:
                res["warning"] = ("MSD still grows faster than linearly (ballistic regime): the run is too short "
                                  "for a diffusion coefficient; move the fit window later or run longer.")
        out.append(res)
    return {"lag_fs": np.round(lag, 4).tolist(), "fit_fs": [float(lag[i_lo]), float(lag[i_hi])],
            "elements": out, "frames_used": int(nf), "start_frame": int(i0),
            "unwrapped": bool(run.periodic), "dt_fs": dt}


def player_frames(run: Run, max_frames: int = 300, wrap: bool = True) -> dict:
    """A thinned copy of the trajectory for the 3D player."""
    idx = np.unique(np.linspace(0, run.nframes - 1, min(max_frames, run.nframes)).astype(int))
    frames = []
    for k in idx:
        p = run.positions[k]
        c = run.cells[k] if run.periodic else None
        if wrap and c is not None:
            f = np.linalg.solve(c.T, p.T).T
            p = (f % 1.0) @ c
        frames.append({"t": round(float(run.frame_time[k]), 3), "i": int(k),
                       "positions": np.round(p, 3).tolist(),
                       "cell": np.round(c, 4).tolist() if c is not None else None})
    return {"symbols": run.symbols, "frames": frames}


def describe(run: Run) -> dict:
    tr = run.traces
    return {
        "program": run.program, "files": run.files, "natoms": len(run.symbols),
        "formula": _formula(run.symbols), "nframes": run.nframes,
        "frame_dt_fs": float(np.median(np.diff(run.frame_time))) if run.nframes > 1 else None,
        "length_ps": float((run.frame_time[-1] - run.frame_time[0]) / 1000.0),
        "nsteps": len(tr.get("time", [])), "periodic": bool(run.periodic),
        "variable_cell": bool(run.periodic and np.ptp([abs(np.linalg.det(c)) for c in run.cells]) > 1e-6),
        "elements": sorted(set(run.symbols), key=run.symbols.index),
        "pairs": [f"{a}-{b}" for a, b in _pairs(run.symbols)],
        "notes": run.notes, "dt_known": run.dt_known,
    }


def _formula(symbols: list[str]) -> str:
    from collections import Counter

    c = Counter(symbols)
    return "".join(f"{e}{c[e] if c[e] > 1 else ''}" for e in sorted(c, key=symbols.index))


def traces_payload(run: Run, max_points: int = 4000) -> dict:
    tr = run.traces
    if "time" not in tr:
        return {}
    n = len(tr["time"])
    idx = np.arange(n) if n <= max_points else np.linspace(0, n - 1, max_points).astype(int)
    return {k: np.round(v[idx], 6).tolist() for k, v in tr.items()}


# ====================================================================== input templates

THERMOSTATS = {
    "vasp": {
        "NVT": {"csvr": "CSVR (Bussi), MDALGO = 5, VASP 6.4.3+", "nose": "Nosé-Hoover, MDALGO = 2",
                "nhc": "Nosé-Hoover chain, MDALGO = 4", "langevin": "Langevin, MDALGO = 3",
                "andersen": "Andersen, MDALGO = 1"},
        "NVE": {"none": "Microcanonical (MDALGO = 1, ANDERSEN_PROB = 0)"},
    },
    "cp2k": {
        "NVT": {"csvr": "CSVR (Bussi), the CP2K manual's general choice", "nose": "Nosé-Hoover chain (length 3)"},
        "NVE": {"none": "Microcanonical"},
    },
    "qe": {
        "NVT": {"svr": "Stochastic velocity rescaling (Bussi)", "nose": "Nosé-Hoover (pw.x 7 or newer)", "berendsen": "Berendsen",
                "andersen": "Andersen"},
        "NVE": {"none": "Microcanonical (temperature not controlled)"},
    },
}


class MDTemplateRequest(BaseModel):
    structure: dict
    program: str = "vasp"
    ensemble: str = "NVT"
    thermostat: str | None = None
    temperature: float = 300.0
    timestep_fs: float = 1.0
    steps: int = 10000
    tau_fs: float = 100.0  # thermostat time constant
    charge: int = 0
    unpaired: int = 0
    encut: float | None = None
    stress: bool = True


def _check_template(req: MDTemplateRequest) -> tuple[str, str, str]:
    prog = req.program.lower()
    if prog not in THERMOSTATS:
        raise ValueError(f"Unknown program {req.program!r}")
    ens = req.ensemble.upper()
    if ens not in THERMOSTATS[prog]:
        raise ValueError(f"Ensemble {req.ensemble} is not offered for {prog}")
    th = req.thermostat or next(iter(THERMOSTATS[prog][ens]))
    if th not in THERMOSTATS[prog][ens]:
        th = next(iter(THERMOSTATS[prog][ens]))
    if not (0 < req.timestep_fs <= 10):
        raise ValueError("The time step should be between 0 and 10 fs (0.5 fs with hydrogen, 1-2 fs without).")
    if req.steps < 1:
        raise ValueError("The number of steps must be positive.")
    if req.temperature <= 0 and ens == "NVT":
        raise ValueError("The temperature must be above 0 K.")
    return prog, ens, th


def md_templates(req: MDTemplateRequest) -> tuple[dict[str, str], list[str]]:
    """Input files for an AIMD run on the given structure."""
    prog, ens, th = _check_template(req)
    atoms = from_dict(req.structure)
    if not atoms.pbc.any() or atoms.cell.volume < 1e-6:
        raise ValueError("AIMD inputs need a periodic cell. Use Build > Put in a box or load a crystal first.")
    has_h = "H" in atoms.get_chemical_symbols()
    notes = []
    if has_h and req.timestep_fs > 0.5 and req.temperature >= 0:
        notes.append("The structure has hydrogen: 0.5 fs is the safe time step (or replace H by D and use 1 fs).")
    if prog == "vasp":
        files = _vasp_md(atoms, req, ens, th)
        notes.append("POTCAR is not included: concatenate the POTCARs in the species order of POSCAR.")
    elif prog == "cp2k":
        files = _cp2k_md(atoms, req, ens, th)
        notes.append("CP2K finds BASIS_MOLOPT, GTH_POTENTIALS and dftd3.dat in its data directory.")
    else:
        files = _qe_md(atoms, req, ens, th)
        notes.append("Put the pseudopotential files named in md.in next to it (or set pseudo_dir).")
    files["README_MD.txt"] = _md_readme(prog, ens, th, req)
    return files, notes


def _species_order(atoms):
    sy = atoms.get_chemical_symbols()
    order = sorted(set(sy), key=sy.index)
    idx = sorted(range(len(sy)), key=lambda i: (order.index(sy[i]), i))
    return atoms[idx], order


def _vasp_md(atoms, req: MDTemplateRequest, ens: str, th: str) -> dict[str, str]:
    from ase.io import write

    a, order = _species_order(atoms)
    buf = io.StringIO()
    write(buf, a, format="vasp", direct=True, sort=False)
    nsp = len(order)
    lines = [
        "# AIMD written by Reticore Studio",
        "# Electronic part: adjust ENCUT to your POTCARs (1.3 x ENMAX for NpT).",
        "SYSTEM  = AIMD",
        "PREC    = Normal",
        f"ENCUT   = {int(req.encut or 400)}",
        "EDIFF   = 1E-5",
        "ALGO    = Fast",
        "ISMEAR  = 0 ; SIGMA = 0.05",
        "LREAL   = Auto",
        "IVDW    = 12          # DFT-D3(BJ)",
        "MAXMIX  = 40          # keep the mixer history between MD steps",
        "NELMIN  = 4",
        "LWAVE   = .FALSE. ; LCHARG = .FALSE.",
    ]
    if req.unpaired:
        lines += ["ISPIN   = 2", f"NUPDOWN = {req.unpaired}"]
    if req.charge:
        lines.append(f"# charge {req.charge:+d}: set NELECT = (valence electrons of the POTCARs) - ({req.charge})")
    lines += [
        "",
        "# Molecular dynamics",
        "IBRION  = 0           # molecular dynamics",
        f"ISIF    = {2 if req.stress else 0}           # constant volume{', stress computed for the pressure' if req.stress else ''}",
        f"NSW     = {req.steps}",
        f"POTIM   = {req.timestep_fs:g}         # time step, fs",
        f"TEBEG   = {req.temperature:g}",
        "ISYM    = 0           # no symmetry in MD",
        "NBLOCK  = 1           # write every step to XDATCAR",
    ]
    if ens == "NVE":
        lines += ["MDALGO  = 1", "ANDERSEN_PROB = 0.0   # no collisions: NVE"]
    elif th == "csvr":
        lines += ["MDALGO  = 5           # CSVR thermostat (VASP 6.4.3 or newer)",
                  f"CSVR_PERIOD = {req.tau_fs:g}     # thermostat time scale, fs"]
    elif th == "nose":
        lines += ["MDALGO  = 2           # Nosé-Hoover",
                  "SMASS   = 1.0         # Nosé mass; tune so the thermostat period is close to a typical vibration"]
    elif th == "nhc":
        period = max(round(req.tau_fs / req.timestep_fs), 1)
        lines += ["MDALGO  = 4           # Nosé-Hoover chain",
                  "NHC_NCHAINS = 3",
                  f"NHC_PERIOD  = {period}       # in MD steps ({req.tau_fs:g} fs / POTIM)"]
    elif th == "langevin":
        gamma = 1000.0 / req.tau_fs  # ps^-1
        lines += ["MDALGO  = 3           # Langevin",
                  f"LANGEVIN_GAMMA = {' '.join(f'{gamma:g}' for _ in range(nsp))}   # ps^-1, one per species ({' '.join(order)})"]
    elif th == "andersen":
        prob = min(req.timestep_fs / req.tau_fs, 1.0)
        lines += ["MDALGO  = 1           # Andersen",
                  f"ANDERSEN_PROB = {prob:.4g}   # collision probability per atom and step (POTIM / tau)"]
    incar = "\n".join(lines) + "\n"
    kpoints = "Gamma point only (large AIMD cell)\n0\nGamma\n1 1 1\n0 0 0\n"
    return {"INCAR": incar, "POSCAR": buf.getvalue(), "KPOINTS": kpoints}


def _cp2k_md(atoms, req: MDTemplateRequest, ens: str, th: str) -> dict[str, str]:
    from reticore.calc.writers import write_cp2k

    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "md.inp"
        extra = "  STRESS_TENSOR ANALYTICAL\n" if req.stress else None
        write_cp2k(atoms, p, unpaired=req.unpaired, charge=req.charge, cutoff=int(req.encut or 400),
                   run_type="MD", project="aimd", extra=extra)
        text = p.read_text(encoding="utf-8")
    if not req.unpaired:
        text = text.replace("    UKS .TRUE.\n", "    UKS .FALSE.\n")
    text = text.replace("      SCF_GUESS ATOMIC\n", "      SCF_GUESS RESTART   # reuse the previous step's wavefunction\n")
    if ens == "NVE":
        thermo = ""
    elif th == "nose":
        thermo = f"""    &THERMOSTAT
      TYPE NOSE
      REGION GLOBAL
      &NOSE
        LENGTH 3
        TIMECON [fs] {req.tau_fs:g}
      &END NOSE
    &END THERMOSTAT
"""
    else:
        thermo = f"""    &THERMOSTAT
      TYPE CSVR
      REGION GLOBAL
      &CSVR
        TIMECON [fs] {req.tau_fs:g}
      &END CSVR
    &END THERMOSTAT
"""
    stress_print = """    &STRESS
      &EACH
        MD 1
      &END EACH
    &END STRESS
""" if req.stress else ""
    motion = f"""&MOTION
  &MD
    ENSEMBLE {ens}
    STEPS {req.steps}
    TIMESTEP [fs] {req.timestep_fs:g}
    TEMPERATURE [K] {req.temperature:g}
{thermo}  &END MD
  &PRINT
    &TRAJECTORY
      FORMAT XYZ
      &EACH
        MD 1
      &END EACH
    &END TRAJECTORY
    &CELL
      &EACH
        MD 1
      &END EACH
    &END CELL
{stress_print}    &RESTART
      BACKUP_COPIES 0
      &EACH
        MD 50
      &END EACH
    &END RESTART
  &END PRINT
&END MOTION
"""
    return {"md.inp": text + motion}


def _qe_md(atoms, req: MDTemplateRequest, ens: str, th: str) -> dict[str, str]:
    from ase.io import write

    dt = req.timestep_fs / RY_TIME_FS
    nraise = max(round(req.tau_fs / req.timestep_fs), 1)
    control = {"calculation": "md", "prefix": "aimd", "dt": round(dt, 4), "nstep": req.steps,
               "tprnfor": True, "tstress": bool(req.stress), "outdir": "./out"}
    system = {"ecutwfc": float(req.encut or 50), "ecutrho": float((req.encut or 50) * 8),
              "occupations": "smearing", "smearing": "gaussian", "degauss": 0.005,
              "vdw_corr": "dft-d3", "tot_charge": req.charge, "nosym": True}
    if req.unpaired:
        system.update({"nspin": 2, "tot_magnetization": req.unpaired})
    ions = {"ion_dynamics": "verlet", "pot_extrapolation": "second_order",
            "wfc_extrapolation": "second_order"}
    if ens == "NVE":
        ions.update({"ion_temperature": "initial", "tempw": req.temperature})
    elif th == "nose":
        ions.update({"ion_temperature": "nose", "tempw": req.temperature,
                     "fnosep": round(1000.0 / req.tau_fs, 4)})
    else:
        ions.update({"ion_temperature": th, "tempw": req.temperature, "nraise": nraise})
    data = {"control": control, "system": system, "electrons": {"conv_thr": 1e-8, "mixing_beta": 0.4},
            "ions": ions}
    sy = atoms.get_chemical_symbols()
    pps = {s: f"{s}.UPF" for s in set(sy)}
    buf = io.StringIO()
    write(buf, atoms, format="espresso-in", input_data=data, pseudopotentials=pps, kpts=None)
    # pw.x reads &CELL only for vc-md (and &FCP / &RISM only when switched on):
    # drop the empty namelists ASE writes so every pw.x version accepts the file
    text = re.sub(r"^&(CELL|FCP|RISM)\s*\n/\s*\n", "", buf.getvalue(), flags=re.MULTILINE)
    head = [f"! AIMD written by Reticore Studio: dt = {req.timestep_fs:g} fs = {dt:.4f} Ry a.u. (1 a.u. = 0.048378 fs)"]
    if ens == "NVT" and th != "nose":
        head.append(f"! nraise = {nraise}: thermostat time {req.tau_fs:g} fs = nraise * dt")
    if ens == "NVT" and th == "nose":
        head.append(f"! fnosep in THz = 1 / ({req.tau_fs:g} fs)")
    if ens == "NVE":
        head.append("! NVE: velocities start at tempw, then the temperature is not controlled")
    return {"md.in": "\n".join(head) + "\n" + text}


def _md_readme(prog: str, ens: str, th: str, req: MDTemplateRequest) -> str:
    label = THERMOSTATS[prog][ens][th]
    out = {
        "vasp": "XDATCAR (positions), OSZICAR (T, E, F), OUTCAR (pressure), vasprun.xml",
        "cp2k": "aimd-pos-1.xyz, aimd-1.ener, aimd-1.cell, aimd-1.stress",
        "qe": "the pw.x output (positions, temperature, energies, pressure)",
    }[prog]
    return (
        f"AIMD input written by Reticore Studio\n\n"
        f"Ensemble:   {ens}\nThermostat: {label}\nTemperature: {req.temperature:g} K\n"
        f"Time step:  {req.timestep_fs:g} fs\nSteps:      {req.steps} ({req.steps * req.timestep_fs / 1000:g} ps)\n"
        f"Thermostat time constant: {req.tau_fs:g} fs\n\n"
        "Good practice\n"
        "- Equilibrate in NVT first; run NVE from an equilibrated restart to check energy conservation.\n"
        "- Use 0.5 fs with hydrogen, 1-2 fs without.\n"
        "- A few ps is enough for the RDF of a liquid; diffusion needs tens of ps, and D from a small cell\n"
        "  is lower than the bulk value (finite-size effect, Yeh and Hummer 2004).\n\n"
        f"When the run is done, open {out} together in the MD tab.\n"
    )


# ====================================================================== CSV export


def csv_zip(run: Run, start_fs: float, rdf_res: dict | None, msd_res: dict | None) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        tr = run.traces
        if "time" in tr:
            keys = ["time"] + [k for k in TRACES if k in tr]
            rows = [",".join(["time_fs"] + [f"{k}_{TRACES[k][1].replace('Å³', 'A3')}" for k in keys[1:]])]
            for i in range(len(tr["time"])):
                rows.append(",".join(f"{tr[k][i]:.8g}" for k in keys))
            zf.writestr("traces.csv", "\n".join(rows) + "\n")
        if rdf_res and rdf_res["pairs"]:
            p0 = rdf_res["pairs"]
            head = ["r_A"] + [f"g_{p['pair']}" for p in p0] + [f"n_{p['pair']}" for p in p0]
            rows = [",".join(head)]
            for i, r in enumerate(p0[0]["r"]):
                rows.append(",".join([f"{r:.4f}"] + [f"{p['g'][i]:.5g}" for p in p0] + [f"{p['cn'][i]:.5g}" for p in p0]))
            zf.writestr("rdf.csv", "\n".join(rows) + "\n")
        if msd_res:
            els = msd_res["elements"]
            head = ["lag_fs"] + [f"msd_{e['element']}_A2" for e in els]
            rows = [",".join(head)]
            for i, t in enumerate(msd_res["lag_fs"]):
                rows.append(",".join([f"{t:.4f}"] + [f"{e['msd'][i]:.6g}" for e in els]))
            zf.writestr("msd.csv", "\n".join(rows) + "\n")
            lines = ["element,count,D_cm2_s,D_err_cm2_s,D_xy_cm2_s,D_z_cm2_s,alpha"]
            for e in els:
                lines.append(",".join(str(e.get(k, "")) for k in ("element", "count", "D_cm2_s", "D_err_cm2_s", "D_xy_cm2_s", "D_z_cm2_s", "alpha")))
            zf.writestr("diffusion.csv", "\n".join(lines) + "\n")
        zf.writestr("README.txt", (
            f"AIMD analysis from Reticore Studio\nFiles: {', '.join(run.files)}\n"
            f"Analysed from t = {start_fs:.1f} fs\n"
            "D from a straight-line fit of MSD(t) = 6 D t (D_xy: 4 D t, D_z: 2 D t), centre-of-mass drift removed.\n"
        ))
    return buf.getvalue()


# ====================================================================== API


class AnalyseRequest(BaseModel):
    id: str
    start_fs: float | None = None
    rmax: float | None = None
    dr: float = 0.02
    rdf_frames: int = 400
    fit_from: float = 0.1
    fit_to: float = 0.5
    what: list[str] = Field(default_factory=lambda: ["traces", "rdf", "msd"])


def _clean(x):
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, float) and not math.isfinite(x):
        return None
    if isinstance(x, (np.floating,)):
        return _clean(float(x))
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


def analyse(run: Run, req: AnalyseRequest) -> dict:
    out: dict = {}
    ta = trace_analysis(run, req.start_fs)
    out["equilibration"] = ta
    start = ta["start_fs"]
    if "rdf" in req.what:
        try:
            out["rdf"] = rdf(run, start, req.rmax, max(req.dr, 0.005), max(req.rdf_frames, 1))
        except ValueError as exc:
            out["rdf"] = {"error": str(exc)}
    if "msd" in req.what:
        try:
            out["msd"] = msd(run, start, (req.fit_from, req.fit_to))
        except ValueError as exc:
            out["msd"] = {"error": str(exc)}
    return out


def make_router() -> APIRouter:
    router = APIRouter(prefix="/api/aimd")

    @router.get("/info")
    def info():
        return {"thermostats": THERMOSTATS, "traces": {k: {"label": v[0], "unit": v[1]} for k, v in TRACES.items()}}

    @router.post("/open")
    async def open_run(files: list[UploadFile] = File(...), dt_fs: str = Form(""), cell: str = Form("")):
        uploads = [(Path(f.filename or "file").name, await f.read()) for f in files]
        try:
            dt = float(dt_fs) if dt_fs.strip() else None
            abc = [float(x) for x in cell.replace(",", " ").split()] if cell.strip() else None
            if abc is not None and len(abc) != 3:
                raise ValueError("Type the box as three lengths a b c in Å.")
            run = build_run(uploads, dt, abc)
            res = analyse(run, AnalyseRequest(id=""))
        except HTTPException:
            raise
        except Exception as exc:
            raise HTTPException(400, f"Could not read the run: {exc}") from exc
        key = _remember(run)
        return _clean({"id": key, "summary": describe(run), "traces": traces_payload(run),
                       "player": player_frames(run), **res})

    @router.post("/analyse")
    def analyse_run(req: AnalyseRequest):
        run = _recall(req.id)
        try:
            return _clean(analyse(run, req))
        except Exception as exc:
            raise HTTPException(400, str(exc)) from exc

    @router.get("/frames/{key}")
    def frames(key: str, wrap: bool = True, max_frames: int = 300):
        run = _recall(key)
        return _clean(player_frames(run, max(2, min(max_frames, 2000)), wrap))

    @router.post("/csv")
    def export_csv(req: AnalyseRequest):
        run = _recall(req.id)
        res = analyse(run, req)
        data = csv_zip(run, res["equilibration"]["start_fs"],
                       res.get("rdf") if "pairs" in res.get("rdf", {}) else None,
                       res.get("msd") if "elements" in res.get("msd", {}) else None)
        return {"filename": "aimd_analysis.zip", "content_b64": base64.b64encode(data).decode()}

    @router.post("/template")
    def template(req: MDTemplateRequest):
        try:
            files, notes = md_templates(req)
        except Exception as exc:
            raise HTTPException(400, str(exc)) from exc
        return {"files": files, "notes": notes}

    @router.post("/template/zip")
    def template_zip(req: MDTemplateRequest):
        try:
            files, _notes = md_templates(req)
        except Exception as exc:
            raise HTTPException(400, str(exc)) from exc
        stem = f"{(req.structure.get('name') or 'aimd').replace(' ', '_')}_{req.program}_{req.ensemble.lower()}"
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
            for name, text in files.items():
                zf.writestr(f"{stem}/{name}", text)
        return {"filename": f"{stem}.zip", "content_b64": base64.b64encode(buf.getvalue()).decode()}

    return router
