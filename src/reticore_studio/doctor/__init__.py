# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Error doctor: read a failed calculation, explain why it failed and fix the input.

``diagnose(output_text, output_name, inputs)`` returns the findings (cause,
evidence lines, what to change, sources) and corrected copies of the input
files. When no input is given, programs that echo their input into the
output (ORCA, Gaussian, GAMESS, Siesta) get a rebuilt and corrected input
anyway; for the others the doctor lists the lines to add.
"""

from __future__ import annotations

import difflib
import re
from pathlib import Path

from . import extract as ex
from .rules import NORMAL_END, RULES, SOURCES, Context, all_rules

__all__ = ["diagnose", "examples", "example", "SOURCES", "all_rules"]

EXAMPLES = Path(__file__).parent / "examples"


def _diff(a: str, b: str) -> list[dict]:
    out = []
    for op in difflib.ndiff(a.splitlines(), b.splitlines()):
        tag = op[:1]
        if tag == "?":
            continue
        out.append({"op": {" ": "=", "+": "+", "-": "-"}[tag], "text": op[2:]})
    return out


def _input_kind(program: str, name: str, text: str) -> str:
    return ex.vasp_input_kind(text, name) if program == "vasp" else "input"


def diagnose(output: str, output_name: str = "output", inputs: list[tuple[str, str]] | None = None) -> dict:
    inputs = [(n, t) for n, t in (inputs or []) if t and t.strip()]
    program = ex.detect_output(output, output_name)
    if program is None:
        for n, t in inputs:
            program = ex.detect_input(t, n) or program
    if program is None:
        return {"program": None, "program_label": None, "filename": output_name, "status": "unknown",
                "summary": "This file does not look like output from VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian, "
                           "GAMESS, Siesta, Jaguar or QuantumATK.", "findings": [], "files": [], "snippet": []}

    files: dict[str, dict] = {}
    for n, t in inputs:
        kind = _input_kind(program, n, t)
        files[kind] = {"name": n, "original": t, "text": t, "rebuilt": False}
    if "input" not in files and program != "vasp":
        echoed = ex.echoed_input(program, output)
        if echoed:
            files["input"] = {"name": echoed[0], "original": echoed[1], "text": echoed[1], "rebuilt": True}

    ctx = Context(program, output, {k: f["original"] for k, f in files.items()})
    findings = []
    for fn in RULES[program]:
        findings.extend(fn(ctx))
    order = {"error": 0, "warning": 1, "info": 2}
    findings.sort(key=lambda f: order[f.severity])

    snippet: list[dict] = []
    new_files: list[dict] = []
    for f in findings:
        for ch in f.changes:
            if ch.new_file:
                new_files.append({"name": ch.new_file[0], "original": "", "corrected": ch.new_file[1],
                                  "rebuilt": False, "new": True, "diff": [{"op": "+", "text": l} for l in ch.new_file[1].splitlines()]})
            elif ch.kind in files and ch.apply:
                try:
                    files[ch.kind]["text"] = ch.apply(files[ch.kind]["text"])
                except Exception:  # an editor must never break the diagnosis
                    snippet.append({"file": ch.kind, "label": ch.label})
            else:
                snippet.append({"file": ch.kind, "label": ch.label})

    out_files = []
    for kind, f in files.items():
        out_files.append({"name": f["name"], "kind": kind, "original": f["original"], "corrected": f["text"],
                          "changed": f["text"] != f["original"], "rebuilt": f["rebuilt"], "new": False,
                          "diff": _diff(f["original"], f["text"])})
    out_files += new_files

    normal = bool(re.search(NORMAL_END[program], output))
    errors = [f for f in findings if f.severity == "error"]
    if errors:
        status = "failed"
        summary = f"{len(errors)} problem{'s' if len(errors) > 1 else ''} found" + \
                  (f" and {len(findings) - len(errors)} warning{'s' if len(findings) - len(errors) > 1 else ''}" if len(findings) > len(errors) else "")
    elif findings:
        status = "warning"
        summary = f"{len(findings)} warning{'s' if len(findings) > 1 else ''}; the run itself finished" if normal else \
                  f"{len(findings)} warning{'s' if len(findings) > 1 else ''}"
    elif normal:
        status, summary = "ok", "The run finished normally and none of the known failure messages appear."
    else:
        status = "stopped"
        summary = ("The output stops without any known error message. A run that ends like this was usually killed "
                   "from outside: the queue's time or memory limit, or a crashed node. Check the scheduler's log.")
    return {
        "program": program,
        "program_label": ex.PROGRAMS[program],
        "filename": output_name,
        "status": status,
        "summary": summary,
        "findings": [f.as_dict() for f in findings],
        "files": out_files,
        "snippet": snippet,
    }


def examples() -> list[dict]:
    out = []
    for p in sorted(EXAMPLES.glob("*")):
        if p.is_dir():
            meta = (p / "about.txt").read_text(encoding="utf-8").strip() if (p / "about.txt").exists() else p.name
            out.append({"name": p.name, "about": meta})
    return out


def example(name: str) -> dict:
    d = EXAMPLES / name
    if not d.is_dir() or "/" in name or name.startswith("."):
        raise KeyError(name)
    outs = sorted(d.glob("output*")) or sorted(p for p in d.iterdir() if p.name not in ("about.txt",) and not p.name.startswith("input"))
    out = outs[0]
    # a trailing "_" keeps example scripts (.py_) out of Python's and PyInstaller's way
    inputs = [(p.name.split("input.", 1)[-1].rstrip("_"), p.read_text(encoding="utf-8")) for p in sorted(d.glob("input*"))]
    oname = out.name.split("output.", 1)[-1] if out.name.startswith("output.") else out.name
    return {"output_name": oname, "output": out.read_text(encoding="utf-8"), "inputs": [{"name": n, "text": t} for n, t in inputs]}
