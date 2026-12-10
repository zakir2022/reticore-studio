# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Project notebook: every calculation Studio builds or reads, kept in a project.

A project is an ordinary folder. Its notebook is one SQLite file inside it
(``reticore-notebook.sqlite``), so the folder can be copied, zipped, synced or
put under version control and opened on another computer. Each entry keeps

* the structure (symbols, positions, cell),
* the program, its settings and the input files Studio wrote,
* output files that were read (up to :data:`MAX_STORED_OUTPUT` each),
* the key results: energy, HOMO-LUMO or band gap, Fermi level, forces,
  magnetisation, convergence,
* a status, tags and free-text notes,
* the cluster job it was submitted as (server, job id, folder), when the
  server connection is in use.

Entries can be searched, compared in a table and exported as a
reproducibility bundle: a zip with a README, a manifest, a CSV of the table
and one folder per calculation.
"""

from __future__ import annotations

import base64
import csv
import io
import json
import platform
import re
import sqlite3
import tempfile
import threading
import time
import zipfile
from pathlib import Path

from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from pydantic import BaseModel, Field

from . import __version__

DB_NAME = "reticore-notebook.sqlite"
SCHEMA_VERSION = 1
#: Output files larger than this are summarised but not copied into the notebook.
MAX_STORED_OUTPUT = 25 * 1024 * 1024
STATUSES = ("planned", "submitted", "running", "done", "failed")
HARTREE = 27.211386

PROGRAM_KEYS = {
    "vasp": "vasp", "quantum espresso": "qe", "qe": "qe", "pwscf": "qe", "espresso": "qe",
    "cp2k": "cp2k", "orca": "orca", "gaussian": "gaussian", "gamess": "gamess",
}

_SCHEMA = """
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS entries (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    created REAL NOT NULL,
    updated REAL NOT NULL,
    kind TEXT NOT NULL,                 -- input | result | job
    title TEXT NOT NULL DEFAULT '',
    program TEXT,
    formula TEXT,
    natoms INTEGER,
    periodic INTEGER,
    status TEXT NOT NULL DEFAULT 'planned',
    energy_ev REAL,
    gap_ev REAL,
    fermi_ev REAL,
    max_force REAL,
    magnetization REAL,
    converged INTEGER,
    tags TEXT NOT NULL DEFAULT '',
    notes TEXT NOT NULL DEFAULT '',
    structure_json TEXT,
    options_json TEXT,
    results_json TEXT,
    job_json TEXT
);
CREATE TABLE IF NOT EXISTS files (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    entry_id INTEGER NOT NULL REFERENCES entries(id) ON DELETE CASCADE,
    role TEXT NOT NULL,                 -- input | output
    name TEXT NOT NULL,
    size INTEGER NOT NULL,
    data BLOB,                          -- NULL when the file was too large to keep
    added REAL NOT NULL
);
CREATE INDEX IF NOT EXISTS files_entry ON files(entry_id);
"""

SUMMARY_COLS = (
    "id", "created", "updated", "kind", "title", "program", "formula", "natoms", "periodic",
    "status", "energy_ev", "gap_ev", "fermi_ev", "max_force", "magnetization", "converged",
    "tags", "notes", "job_json",
)


def program_key(name: str | None) -> str | None:
    if not name:
        return None
    low = str(name).strip().lower()
    for k, v in PROGRAM_KEYS.items():
        if low.startswith(k):
            return v
    return low


def split_tags(tags) -> list[str]:
    if isinstance(tags, str):
        tags = re.split(r"[,;]", tags)
    out = []
    for t in tags or []:
        t = str(t).strip()
        if t and t.lower() not in (x.lower() for x in out):
            out.append(t)
    return out


# ---------------------------------------------------------------- gaps from output text

_FLOAT = r"[-+]?\d+\.\d+(?:[eEdD][-+]?\d+)?"


def _f(s: str) -> float:
    return float(s.replace("D", "E").replace("d", "e"))


def extract_levels(text: str) -> dict:
    """HOMO-LUMO or band gap and Fermi level from an output, where it can be found.

    Best effort, last occurrence wins (the converged geometry). Returns eV values
    under ``gap_ev``, ``homo_ev``, ``lumo_ev``, ``fermi_ev``.
    """
    out: dict = {}
    # ORCA: ORBITAL ENERGIES table, columns NO OCC E(Eh) E(eV)
    blocks = list(re.finditer(r"ORBITAL ENERGIES\s*\n-+\s*\n(.*?)(?:\n\s*\n|\Z)", text, re.S))
    if blocks:
        homo = lumo = None
        for line in blocks[-1].group(1).splitlines():
            p = line.split()
            if len(p) >= 4 and p[0].isdigit():
                try:
                    occ, ev = float(p[1]), float(p[3])
                except ValueError:
                    continue
                if occ > 0.0:
                    homo = ev
                elif lumo is None:
                    lumo = ev
        if homo is not None and lumo is not None:
            out.update(homo_ev=homo, lumo_ev=lumo, gap_ev=lumo - homo)
            return out
    # Gaussian: Alpha occ./virt. eigenvalues in hartree
    occ = list(re.finditer(r"Alpha\s+occ\. eigenvalues --(.*)", text))
    if occ:
        last_occ = occ[-1]
        virt = re.search(r"Alpha virt\. eigenvalues --(.*)", text[last_occ.end():])
        nums = re.findall(_FLOAT, last_occ.group(1)) or re.findall(r"-?\d+\.\d+", last_occ.group(1))
        if virt and nums:
            vnums = re.findall(r"-?\d+\.\d+", virt.group(1))
            if vnums:
                homo, lumo = float(nums[-1]) * HARTREE, float(vnums[0]) * HARTREE
                out.update(homo_ev=homo, lumo_ev=lumo, gap_ev=lumo - homo)
                return out
    # Quantum ESPRESSO
    m = list(re.finditer(r"highest occupied, lowest unoccupied level \(ev\):\s*(" + _FLOAT + r")\s+(" + _FLOAT + ")", text))
    if m:
        homo, lumo = _f(m[-1].group(1)), _f(m[-1].group(2))
        out.update(homo_ev=homo, lumo_ev=lumo, gap_ev=lumo - homo)
    m = list(re.finditer(r"the Fermi energy is\s+(" + _FLOAT + ")", text))
    if m:
        out["fermi_ev"] = _f(m[-1].group(1))
    m = list(re.finditer(r"highest occupied level \(ev\):\s*(" + _FLOAT + ")", text))
    if m and "fermi_ev" not in out:
        out["homo_ev"] = _f(m[-1].group(1))
    # VASP OUTCAR: E-fermi, then band energies with occupations per k-point
    m = list(re.finditer(r"E-fermi\s*:\s*(" + _FLOAT + ")", text))
    if m:
        out["fermi_ev"] = _f(m[-1].group(1))
        tail = text[m[-1].end():]
        vbm, cbm = -1e9, 1e9
        for line in re.findall(r"^\s+\d+\s+(" + _FLOAT + r")\s+(" + _FLOAT + r")\s*$", tail, re.M):
            e, occ_ = _f(line[0]), _f(line[1])
            if occ_ > 0.5:
                vbm = max(vbm, e)
            else:
                cbm = min(cbm, e)
        if vbm > -1e8 and cbm < 1e8:
            out.update(vbm_ev=vbm, cbm_ev=cbm, gap_ev=max(0.0, cbm - vbm))
    # CP2K: HOMO - LUMO gap [eV]
    m = list(re.finditer(r"HOMO - LUMO gap \[eV\]\s*:\s*(" + _FLOAT + ")", text))
    if m:
        out["gap_ev"] = _f(m[-1].group(1))
    m = list(re.finditer(r"Fermi energy:\s*(" + _FLOAT + ")", text))
    if m and "fermi_ev" not in out:
        out["fermi_ev"] = _f(m[-1].group(1)) * HARTREE
    return out


# ---------------------------------------------------------------- the store

class Notebook:
    """One project's notebook (a SQLite file in the project folder)."""

    def __init__(self, folder: Path | str):
        self.folder = Path(folder).expanduser().resolve()
        self.folder.mkdir(parents=True, exist_ok=True)
        self.path = self.folder / DB_NAME
        self._lock = threading.RLock()
        self._db = sqlite3.connect(self.path, check_same_thread=False)
        self._db.row_factory = sqlite3.Row
        self._db.execute("PRAGMA foreign_keys = ON")
        with self._db:
            self._db.executescript(_SCHEMA)
            self._db.execute("INSERT OR IGNORE INTO meta VALUES ('schema', ?)", (str(SCHEMA_VERSION),))
            self._db.execute("INSERT OR IGNORE INTO meta VALUES ('name', ?)", (self.folder.name,))
            self._db.execute("INSERT OR IGNORE INTO meta VALUES ('created', ?)", (str(time.time()),))

    def close(self) -> None:
        with self._lock:
            self._db.close()

    # --------------------------------------------------- meta
    @property
    def name(self) -> str:
        return self.meta("name") or self.folder.name

    def meta(self, key: str) -> str | None:
        row = self._db.execute("SELECT value FROM meta WHERE key = ?", (key,)).fetchone()
        return row[0] if row else None

    def set_meta(self, key: str, value: str) -> None:
        with self._lock, self._db:
            self._db.execute("INSERT OR REPLACE INTO meta VALUES (?, ?)", (key, value))

    def info(self) -> dict:
        n = self._db.execute("SELECT COUNT(*) FROM entries").fetchone()[0]
        return {"name": self.name, "folder": str(self.folder), "file": str(self.path), "entries": n,
                "description": self.meta("description") or ""}

    # --------------------------------------------------- entries
    def add(self, data: dict) -> dict:
        now = time.time()
        structure = data.get("structure")
        results = data.get("results") or {}
        row = {
            "created": now, "updated": now,
            "kind": data.get("kind") or "input",
            "title": (data.get("title") or (structure or {}).get("name") or "").strip(),
            "program": program_key(data.get("program") or results.get("program") or results.get("code")),
            "formula": data.get("formula") or (result_formula(results) if results else None),
            "natoms": None, "periodic": None,
            "status": data.get("status") or "planned",
            "tags": ", ".join(split_tags(data.get("tags"))),
            "notes": data.get("notes") or "",
            "structure_json": json.dumps(structure) if structure else None,
            "options_json": json.dumps(data.get("options")) if data.get("options") is not None else None,
            "results_json": None,
            "job_json": json.dumps(data["job"]) if data.get("job") else None,
        }
        if structure:
            row["natoms"] = len(structure.get("symbols") or [])
            pbc = structure.get("pbc")
            row["periodic"] = int(any(pbc) if isinstance(pbc, list) else bool(pbc))
            if not row["formula"]:
                row["formula"] = _formula(structure)
        if row["status"] not in STATUSES:
            raise ValueError(f"Unknown status {row['status']!r}")
        with self._lock, self._db:
            cur = self._db.execute(
                f"INSERT INTO entries ({', '.join(row)}) VALUES ({', '.join('?' * len(row))})",
                tuple(row.values()),
            )
            eid = cur.lastrowid
            for name, text in (data.get("files") or {}).items():
                self._add_file(eid, "input", name, text.encode() if isinstance(text, str) else text)
        if results:
            self.set_results(eid, results, data.get("levels"))
        return self.get(eid)

    def _add_file(self, eid: int, role: str, name: str, data: bytes) -> None:
        keep = data if len(data) <= MAX_STORED_OUTPUT else None
        self._db.execute(
            "DELETE FROM files WHERE entry_id = ? AND role = ? AND name = ?", (eid, role, name)
        )
        self._db.execute(
            "INSERT INTO files (entry_id, role, name, size, data, added) VALUES (?, ?, ?, ?, ?, ?)",
            (eid, role, name, len(data), keep, time.time()),
        )

    def add_file(self, eid: int, role: str, name: str, data: bytes) -> None:
        self._need(eid)
        with self._lock, self._db:
            self._add_file(eid, role, Path(name).name, data)
            self._touch(eid)

    def set_results(self, eid: int, results: dict, levels: dict | None = None) -> dict:
        """Store a parsed result and copy its key numbers into the columns."""
        self._need(eid)
        res = {k: v for k, v in results.items() if k != "structure"}
        if levels:
            res["levels"] = levels
        lv = res.get("levels") or {}
        conv = res.get("converged")
        cols = {
            "results_json": json.dumps(res),
            "energy_ev": res.get("energy"),
            "gap_ev": lv.get("gap_ev"),
            "fermi_ev": lv.get("fermi_ev"),
            "max_force": res.get("max_force"),
            "magnetization": res.get("magnetization"),
            "converged": None if conv is None else int(bool(conv)),
            "status": "done" if conv else "failed",
        }
        prog = program_key(res.get("program") or res.get("code"))
        if prog:
            cols["program"] = prog
        formula = result_formula(results)
        if formula:
            cols["formula"] = formula
        final = results.get("structure")
        if final and final.get("symbols"):
            res["final_structure"] = {k: final.get(k) for k in ("name", "symbols", "positions", "cell", "pbc")}
            cols["results_json"] = json.dumps(res)
        with self._lock, self._db:
            sets = ", ".join(f"{k} = ?" for k in cols)
            self._db.execute(f"UPDATE entries SET {sets} WHERE id = ?", (*cols.values(), eid))
            if not self._db.execute("SELECT structure_json FROM entries WHERE id = ?", (eid,)).fetchone()[0] and final:
                self._db.execute(
                    "UPDATE entries SET structure_json = ?, natoms = ?, periodic = ? WHERE id = ?",
                    (json.dumps(res["final_structure"]), len(final["symbols"]),
                     int(any(final.get("pbc") or [False])) if isinstance(final.get("pbc"), list) else int(bool(final.get("pbc"))),
                     eid),
                )
            self._touch(eid)
        return self.get(eid)

    def update(self, eid: int, changes: dict) -> dict:
        self._need(eid)
        cols = {}
        for key in ("title", "notes", "status", "program"):
            if changes.get(key) is not None:
                cols[key] = changes[key]
        if "status" in cols and cols["status"] not in STATUSES:
            raise ValueError(f"Unknown status {cols['status']!r}")
        if changes.get("tags") is not None:
            cols["tags"] = ", ".join(split_tags(changes["tags"]))
        if changes.get("job") is not None:
            cur = self.get(eid).get("job") or {}
            cols["job_json"] = json.dumps({**cur, **changes["job"]}) if changes["job"] else None
        if changes.get("energy_ev") is not None:
            cols["energy_ev"] = float(changes["energy_ev"])
        if changes.get("gap_ev") is not None:
            cols["gap_ev"] = float(changes["gap_ev"])
        if cols:
            with self._lock, self._db:
                sets = ", ".join(f"{k} = ?" for k in cols)
                self._db.execute(f"UPDATE entries SET {sets} WHERE id = ?", (*cols.values(), eid))
                self._touch(eid)
        return self.get(eid)

    def delete(self, eid: int) -> None:
        self._need(eid)
        with self._lock, self._db:
            self._db.execute("DELETE FROM files WHERE entry_id = ?", (eid,))
            self._db.execute("DELETE FROM entries WHERE id = ?", (eid,))

    def _touch(self, eid: int) -> None:
        self._db.execute("UPDATE entries SET updated = ? WHERE id = ?", (time.time(), eid))

    def _need(self, eid: int) -> None:
        if not self._db.execute("SELECT 1 FROM entries WHERE id = ?", (eid,)).fetchone():
            raise KeyError(f"No notebook entry #{eid}")

    def get(self, eid: int) -> dict:
        row = self._db.execute("SELECT * FROM entries WHERE id = ?", (eid,)).fetchone()
        if row is None:
            raise KeyError(f"No notebook entry #{eid}")
        d = _summary(row)
        d["structure"] = json.loads(row["structure_json"]) if row["structure_json"] else None
        d["options"] = json.loads(row["options_json"]) if row["options_json"] else None
        d["results"] = json.loads(row["results_json"]) if row["results_json"] else None
        d["files"] = [
            {"id": f["id"], "role": f["role"], "name": f["name"], "size": f["size"], "stored": f["stored"]}
            for f in self._db.execute(
                "SELECT id, role, name, size, data IS NOT NULL AS stored FROM files WHERE entry_id = ? ORDER BY role, name",
                (eid,),
            )
        ]
        return d

    def file(self, fid: int) -> tuple[str, bytes | None]:
        row = self._db.execute("SELECT name, data FROM files WHERE id = ?", (fid,)).fetchone()
        if row is None:
            raise KeyError(f"No file #{fid}")
        return row["name"], row["data"]

    def files_of(self, eid: int) -> list[sqlite3.Row]:
        return self._db.execute(
            "SELECT role, name, size, data FROM files WHERE entry_id = ? ORDER BY role, name", (eid,)
        ).fetchall()

    def search(self, q: str = "", tag: str = "", status: str = "", program: str = "", kind: str = "") -> list[dict]:
        sql = f"SELECT {', '.join(SUMMARY_COLS)} FROM entries WHERE 1=1"
        args: list = []
        for word in q.split():
            like = f"%{word}%"
            if word.startswith("#") and word[1:].isdigit():
                sql += " AND id = ?"
                args.append(int(word[1:]))
                continue
            sql += (" AND (title LIKE ? OR notes LIKE ? OR tags LIKE ? OR formula LIKE ? OR program LIKE ?"
                    " OR status LIKE ? OR job_json LIKE ?"
                    " OR id IN (SELECT entry_id FROM files WHERE name LIKE ?))")
            args += [like] * 8
        if tag:
            sql += " AND (',' || REPLACE(LOWER(tags), ', ', ',') || ',') LIKE ?"
            args.append(f"%,{tag.lower()},%")
        for col, v in (("status", status), ("program", program), ("kind", kind)):
            if v:
                sql += f" AND {col} = ?"
                args.append(v)
        sql += " ORDER BY created DESC, id DESC"
        return [_summary(r) for r in self._db.execute(sql, args)]

    def tags(self) -> list[str]:
        seen: dict[str, str] = {}
        for (t,) in self._db.execute("SELECT tags FROM entries WHERE tags != ''"):
            for x in split_tags(t):
                seen.setdefault(x.lower(), x)
        return sorted(seen.values(), key=str.lower)

    def find_open(self, program: str | None, formula: str | None) -> dict | None:
        """The newest entry still waiting for its result, with this program and formula."""
        if not formula:
            return None
        row = self._db.execute(
            "SELECT id FROM entries WHERE formula = ? AND (program = ? OR ? IS NULL)"
            " AND status IN ('planned', 'submitted', 'running') AND results_json IS NULL"
            " ORDER BY created DESC LIMIT 1",
            (formula, program, program),
        ).fetchone()
        return self.get(row[0]) if row else None

    def find_job(self, server: str | None, path: str) -> dict | None:
        """The entry whose cluster job folder holds ``path``."""
        best = None
        for r in self._db.execute("SELECT id, job_json FROM entries WHERE job_json IS NOT NULL ORDER BY created DESC"):
            job = json.loads(r["job_json"])
            folder = (job.get("folder") or "").rstrip("/")
            if folder and (path == folder or path.startswith(folder + "/")):
                if server and job.get("server") and job["server"] != server:
                    continue
                if best is None or len(folder) > best[1]:
                    best = (r["id"], len(folder))
        return self.get(best[0]) if best else None

    # --------------------------------------------------- export
    def table_csv(self, ids: list[int] | None = None) -> str:
        rows = self._rows(ids)
        buf = io.StringIO()
        w = csv.writer(buf)
        w.writerow(["id", "title", "program", "formula", "atoms", "status", "converged", "energy_eV",
                    "rel_energy_eV", "gap_eV", "fermi_eV", "max_force_eV_A", "magnetisation_muB",
                    "tags", "job_server", "job_id", "job_folder", "created", "notes"])
        energies = [r["energy_ev"] for r in rows if r["energy_ev"] is not None]
        e0 = min(energies) if energies else None
        for r in rows:
            job = r["job"] or {}
            w.writerow([
                r["id"], r["title"], r["program"] or "", r["formula"] or "", r["natoms"] or "", r["status"],
                "" if r["converged"] is None else ("yes" if r["converged"] else "no"),
                _num(r["energy_ev"], 6), _num(None if r["energy_ev"] is None or e0 is None else r["energy_ev"] - e0, 6),
                _num(r["gap_ev"], 4), _num(r["fermi_ev"], 4), _num(r["max_force"], 4), _num(r["magnetization"], 3),
                r["tags"], job.get("server", ""), job.get("id", ""), job.get("folder", ""),
                time.strftime("%Y-%m-%d %H:%M", time.localtime(r["created"])), r["notes"].replace("\n", " "),
            ])
        return buf.getvalue()

    def _rows(self, ids: list[int] | None) -> list[dict]:
        if ids:
            out = []
            for i in ids:
                self._need(i)
                out.append(self.get(i))
            return out
        return [self.get(r["id"]) for r in sorted(self.search(), key=lambda r: r["id"])]

    def bundle(self, ids: list[int] | None = None) -> tuple[str, bytes]:
        """A reproducibility bundle: README, manifest, CSV and one folder per entry."""
        from .model import from_dict

        rows = self._rows(ids)
        stamp = time.strftime("%Y%m%d-%H%M")
        top = _safe(f"{self.name}-notebook-{stamp}")
        env = _environment()
        manifest = {"project": self.name, "exported": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
                    "software": env, "entries": []}
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
            for r in rows:
                folder = f"{r['id']:03d}_{_safe(r['title'] or r['formula'] or 'entry')}"
                if r["program"]:
                    folder += f"_{r['program']}"
                base = f"{top}/calculations/{folder}"
                files_out = []
                for f in self.files_of(r["id"]):
                    if f["data"] is None:
                        files_out.append({"role": f["role"], "name": f["name"], "size": f["size"], "included": False})
                        continue
                    sub = "inputs" if f["role"] == "input" else "outputs"
                    zf.writestr(f"{base}/{sub}/{f['name']}", f["data"])
                    files_out.append({"role": f["role"], "name": f"{sub}/{f['name']}", "size": f["size"], "included": True})
                for label, s in (("structure", r["structure"]), ("final_structure", (r["results"] or {}).get("final_structure"))):
                    if not s:
                        continue
                    try:
                        atoms = from_dict(s)
                        with tempfile.TemporaryDirectory() as tmp:
                            p = Path(tmp) / f"{label}.xyz"
                            atoms.write(p, format="extxyz")
                            zf.writestr(f"{base}/{label}.xyz", p.read_bytes())
                            if atoms.pbc.any():
                                p = Path(tmp) / f"{label}.cif"
                                atoms.write(p, format="cif")
                                zf.writestr(f"{base}/{label}.cif", p.read_bytes())
                    except Exception:
                        zf.writestr(f"{base}/{label}.json", json.dumps(s, indent=1))
                record = {k: r[k] for k in ("id", "title", "kind", "program", "formula", "natoms", "status",
                                            "converged", "energy_ev", "gap_ev", "fermi_ev", "max_force",
                                            "magnetization", "job")}
                record["tags"] = split_tags(r["tags"])
                record["created"] = time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(r["created"]))
                record["settings"] = r["options"]
                record["folder"] = f"calculations/{folder}"
                record["files"] = files_out
                zf.writestr(f"{base}/entry.json", json.dumps({**record, "results": r["results"]}, indent=1, default=str))
                zf.writestr(f"{base}/notes.md", _entry_notes(r))
                manifest["entries"].append(record)
            zf.writestr(f"{top}/notebook.csv", self.table_csv([r["id"] for r in rows]) if rows else "")
            zf.writestr(f"{top}/manifest.json", json.dumps(manifest, indent=1, default=str))
            zf.writestr(f"{top}/README.md", _readme(self, rows, env))
        return f"{top}.zip", buf.getvalue()


def _summary(row: sqlite3.Row) -> dict:
    d = {k: row[k] for k in SUMMARY_COLS if k != "job_json"}
    d["converged"] = None if d["converged"] is None else bool(d["converged"])
    d["periodic"] = None if d["periodic"] is None else bool(d["periodic"])
    d["job"] = json.loads(row["job_json"]) if row["job_json"] else None
    return d


def result_formula(res: dict) -> str | None:
    """The formula of a parsed result, from the result or its final geometry."""
    if res.get("formula"):
        return res["formula"]
    s = res.get("structure") or {}
    return s.get("formula") or (_formula(s) if s.get("symbols") else None)


def _formula(structure: dict) -> str:
    try:
        from ase import Atoms

        return Atoms(symbols=structure["symbols"]).get_chemical_formula()
    except Exception:
        return ""


def _num(x, d):
    return "" if x is None else f"{x:.{d}f}"


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_")[:60] or "entry"


def _environment() -> dict:
    env = {"reticore-studio": __version__, "python": platform.python_version(),
           "platform": f"{platform.system()} {platform.release()}"}
    for pkg in ("reticore", "ase", "numpy", "framegap", "frameflaw", "mxhetero", "openframecat"):
        try:
            from importlib.metadata import version

            env[pkg] = version(pkg)
        except Exception:
            pass
    return env


def _entry_notes(r: dict) -> str:
    lines = [f"# #{r['id']} {r['title'] or r['formula'] or 'Calculation'}", ""]
    lines.append(f"* Program: {r['program'] or '-'}")
    lines.append(f"* Formula: {r['formula'] or '-'} ({r['natoms'] or '?'} atoms)")
    lines.append(f"* Status: {r['status']}")
    if r["energy_ev"] is not None:
        lines.append(f"* Energy: {r['energy_ev']:.6f} eV")
    if r["gap_ev"] is not None:
        lines.append(f"* Gap: {r['gap_ev']:.3f} eV")
    if r["tags"]:
        lines.append(f"* Tags: {r['tags']}")
    if r["job"]:
        j = r["job"]
        lines.append(f"* Cluster job: {j.get('id', '?')} on {j.get('server', '?')}, folder `{j.get('folder', '?')}`")
    lines += ["", "## Notes", "", r["notes"] or "_No notes._", ""]
    return "\n".join(lines)


def _readme(nb: Notebook, rows: list[dict], env: dict) -> str:
    out = [
        f"# {nb.name}: calculation notebook",
        "",
        f"Exported from Reticore Studio {env['reticore-studio']} on {time.strftime('%Y-%m-%d %H:%M')}.",
        "",
    ]
    if nb.meta("description"):
        out += [nb.meta("description"), ""]
    out += [
        "## What is in this bundle",
        "",
        "* `notebook.csv`: one row per calculation with the key results (energies in eV,"
        " `rel_energy_eV` relative to the lowest energy in the bundle).",
        "* `manifest.json`: the same, machine-readable, with the program settings and file list.",
        "* `calculations/<id>_<name>_<program>/`: for each calculation",
        "  * `structure.xyz` (and `.cif` for periodic cells): the structure the inputs were made from,",
        "  * `final_structure.*`: the last geometry read from the output, when there is one,",
        "  * `inputs/`: the input files exactly as Reticore Studio wrote them,",
        "  * `outputs/`: the output files that were read (very large files are listed but not included),",
        "  * `entry.json`: settings, parsed results and the cluster job, if any,",
        "  * `notes.md`: the notes and tags.",
        "",
        "Pseudopotentials (VASP POTCAR, Quantum ESPRESSO UPF files) are not included, because"
        " their licences do not allow it. Add your own: POSCAR lists the elements in order and"
        " pw.in names the UPF files.",
        "",
        "## Calculations",
        "",
        "| # | Title | Program | Formula | Status | Energy (eV) | Gap (eV) | Tags |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        out.append(
            f"| {r['id']} | {r['title'] or '-'} | {r['program'] or '-'} | {r['formula'] or '-'} | {r['status']} | "
            f"{_num(r['energy_ev'], 4) or '-'} | {_num(r['gap_ev'], 3) or '-'} | {r['tags'] or ''} |"
        )
    out += ["", "## Software", ""]
    out += [f"* {k}: {v}" for k, v in env.items()]
    out += [
        "",
        "## How to reproduce",
        "",
        "1. Install the software versions above (`pip install reticore-studio==<version>` brings the matching reticore).",
        "2. Run each calculation from its `inputs/` folder with the program named in `notebook.csv`,"
        " adding the pseudopotentials named in the settings.",
        "3. Compare your energies and gaps with `notebook.csv`.",
        "",
    ]
    return "\n".join(out)


# ---------------------------------------------------------------- which project is open

class Projects:
    """Remembers the open project and the recent ones, in the Studio data folder."""

    def __init__(self, data_dir: Path, default: Path | None = None):
        self.settings = Path(data_dir) / "notebook.json"
        import os

        env = os.environ.get("RETICORE_STUDIO_PROJECT")
        self.default = Path(default or env or Path.home() / "Reticore Projects" / "My project")
        self._nb: Notebook | None = None
        self._lock = threading.Lock()

    def _load(self) -> dict:
        try:
            return json.loads(self.settings.read_text(encoding="utf-8"))
        except Exception:
            return {}

    def _save(self, d: dict) -> None:
        self.settings.parent.mkdir(parents=True, exist_ok=True)
        self.settings.write_text(json.dumps(d, indent=1))

    def current(self) -> Notebook:
        with self._lock:
            if self._nb is None:
                folder = self._load().get("current") or str(self.default)
                try:
                    self._nb = Notebook(folder)
                except Exception:
                    self._nb = Notebook(self.default)
                self._remember(self._nb)
            return self._nb

    def open(self, folder: str, name: str | None = None) -> Notebook:
        nb = Notebook(folder)
        if name:
            nb.set_meta("name", name)
        with self._lock:
            if self._nb is not None and self._nb.path != nb.path:
                self._nb.close()
            self._nb = nb
            self._remember(nb)
        return nb

    def _remember(self, nb: Notebook) -> None:
        d = self._load()
        recent = [p for p in d.get("recent", []) if p != str(nb.folder)]
        d["current"] = str(nb.folder)
        d["recent"] = [str(nb.folder), *recent][:12]
        if "auto" not in d:
            d["auto"] = True
        self._save(d)

    def recent(self) -> list[dict]:
        out = []
        for p in self._load().get("recent", []):
            exists = (Path(p) / DB_NAME).exists()
            out.append({"folder": p, "name": Path(p).name, "exists": exists})
        return out

    @property
    def auto(self) -> bool:
        return bool(self._load().get("auto", True))

    @auto.setter
    def auto(self, on: bool) -> None:
        d = self._load()
        d["auto"] = bool(on)
        self._save(d)


# ---------------------------------------------------------------- HTTP API

class ProjectReq(BaseModel):
    folder: str
    name: str | None = None
    description: str | None = None


class EntryReq(BaseModel):
    kind: str = "input"
    title: str | None = None
    program: str | None = None
    structure: dict | None = None
    options: dict | None = None
    files: dict[str, str] = Field(default_factory=dict)
    results: dict | None = None
    job: dict | None = None
    status: str | None = None
    tags: list[str] | str | None = None
    notes: str | None = None
    link: bool = False


class UpdateReq(BaseModel):
    title: str | None = None
    notes: str | None = None
    status: str | None = None
    program: str | None = None
    tags: list[str] | str | None = None
    job: dict | None = None
    energy_ev: float | None = None
    gap_ev: float | None = None


class IdsReq(BaseModel):
    ids: list[int] = Field(default_factory=list)


class JobReq(BaseModel):
    server: str | None = None
    id: str | None = None
    folder: str | None = None
    program: str | None = None
    name: str | None = None
    scheduler: str | None = None
    submitted: float | None = None
    structure: dict | None = None
    options: dict | None = None
    files: dict[str, str] = Field(default_factory=dict)


class SettingsReq(BaseModel):
    auto: bool


def _b64(name: str, data: bytes) -> dict:
    return {"filename": name, "content_b64": base64.b64encode(data).decode()}


def make_router(projects: Projects | None = None) -> APIRouter:
    if projects is None:
        from .tools import data_dir

        projects = Projects(data_dir())
    router = APIRouter()

    def guard(fn, *a, **kw):
        try:
            return fn(*a, **kw)
        except KeyError as exc:
            raise HTTPException(404, str(exc).strip("'\"")) from exc
        except (ValueError, OSError, sqlite3.Error) as exc:
            raise HTTPException(400, str(exc)) from exc

    def state(nb: Notebook) -> dict:
        return {"project": nb.info(), "recent": projects.recent(), "auto": projects.auto,
                "tags": nb.tags(), "statuses": list(STATUSES)}

    @router.get("/api/notebook")
    def overview():
        return guard(lambda: state(projects.current()))

    @router.post("/api/notebook/project")
    def open_project(req: ProjectReq):
        def work():
            folder = req.folder.strip()
            if not folder:
                raise ValueError("Give the project folder")
            nb = projects.open(folder, req.name)
            if req.description is not None:
                nb.set_meta("description", req.description)
            return state(nb)

        return guard(work)

    @router.post("/api/notebook/settings")
    def settings(req: SettingsReq):
        projects.auto = req.auto
        return {"auto": projects.auto}

    @router.get("/api/notebook/entries")
    def entries(q: str = "", tag: str = "", status: str = "", program: str = "", kind: str = ""):
        return guard(lambda: {"entries": projects.current().search(q, tag, status, program, kind)})

    @router.get("/api/notebook/entries/{eid}")
    def entry(eid: int):
        return guard(projects.current().get, eid)

    @router.post("/api/notebook/entries")
    def add(req: EntryReq):
        def work():
            nb = projects.current()
            data = req.model_dump()
            res = data.get("results")
            if req.link and res:
                # a result for a calculation already in the notebook: attach it there
                hit = nb.find_open(program_key(res.get("program") or res.get("code")), result_formula(res))
                if hit:
                    out = nb.set_results(hit["id"], res)
                    out["linked"] = True
                    return out
            return nb.add(data)

        return guard(work)

    @router.patch("/api/notebook/entries/{eid}")
    def update(eid: int, req: UpdateReq):
        return guard(projects.current().update, eid, req.model_dump(exclude_unset=True))

    @router.delete("/api/notebook/entries/{eid}")
    def delete(eid: int):
        guard(projects.current().delete, eid)
        return {"ok": True}

    @router.post("/api/notebook/entries/{eid}/output")
    async def attach_output(eid: int, file: UploadFile = File(...), parse: bool = Form(True)):
        """Keep an output file with an entry; read its results unless ``parse`` is false."""
        data = await file.read()
        fname = Path(file.filename or "output").name
        nb = projects.current()
        guard(nb.add_file, eid, "output", fname, data)
        levels = extract_levels(data[:MAX_STORED_OUTPUT].decode(errors="replace"))
        if not parse:
            if levels:
                cur = nb.get(eid).get("results")
                if cur is not None:
                    guard(nb.set_results, eid, cur, levels)
                else:
                    guard(nb.update, eid, {"gap_ev": levels.get("gap_ev")} if levels.get("gap_ev") is not None else {})
            return guard(nb.get, eid)
        from .app import _parse_result  # late import: app imports this module

        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / fname
            p.write_bytes(data)
            try:
                res = _parse_result(p, fname, data[:400000].decode(errors="replace"))
            except Exception as exc:
                raise HTTPException(400, f"Kept {fname}, but could not read results from it: {exc}") from exc
        res["filename"] = fname
        return guard(nb.set_results, eid, res, levels)

    @router.post("/api/notebook/levels")
    async def levels(file: UploadFile = File(...)):
        data = await file.read()
        return extract_levels(data[:MAX_STORED_OUTPUT].decode(errors="replace"))

    @router.post("/api/notebook/job")
    def job(req: JobReq):
        """Record a job submitted from Studio: attach it to the matching entry or make one."""
        def work():
            nb = projects.current()
            info = {k: v for k, v in req.model_dump().items()
                    if k not in ("structure", "options", "files") and v is not None}
            s = req.structure or {}
            formula = _formula(s) if s.get("symbols") else None
            hit = nb.find_open(program_key(req.program), formula)
            if hit and not hit.get("job"):
                return nb.update(hit["id"], {"job": info, "status": "submitted"})
            return nb.add({"kind": "job", "title": req.name or s.get("name"), "program": req.program,
                           "structure": s or None, "options": req.options, "files": req.files, "job": info,
                           "status": "submitted"})

        return guard(work)

    @router.post("/api/notebook/job-result")
    def job_result(body: dict):
        """A result read from a server folder: attach it to the job whose folder holds it."""
        def work():
            nb = projects.current()
            hit = nb.find_job(body.get("server"), body.get("path") or "")
            if not hit:
                return {"matched": False}
            res = body.get("results") or {}
            out = nb.set_results(hit["id"], res)
            return {"matched": True, "entry": out}

        return guard(work)

    @router.post("/api/notebook/csv")
    def table(req: IdsReq):
        nb = projects.current()
        text = guard(nb.table_csv, req.ids or None)
        return _b64(f"{_safe(nb.name)}-notebook.csv", text.encode())

    @router.post("/api/notebook/bundle")
    def bundle(req: IdsReq):
        nb = projects.current()
        name, data = guard(nb.bundle, req.ids or None)
        return _b64(name, data)

    @router.get("/api/notebook/files/{fid}")
    def get_file(fid: int):
        name, data = guard(projects.current().file, fid)
        if data is None:
            raise HTTPException(404, f"{name} was too large to keep in the notebook")
        return _b64(name, data)

    return router
