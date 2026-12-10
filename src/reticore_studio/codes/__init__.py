# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Input builders and output readers for Siesta, Jaguar and QuantumATK, plus the
VASP POTCAR assembler.

Each code module exposes ``SPEC`` (label and form schema for the window),
``write(atoms, options, name) -> (files, notes)`` and readers for its outputs.
"""

from __future__ import annotations

from pathlib import Path

from . import jaguar, potcar, quantumatk, siesta

#: Programs added by this package, keyed as in the Calculation panel.
CODES = {"siesta": siesta, "jaguar": jaguar, "quantumatk": quantumatk}


def specs() -> dict:
    return {k: m.SPEC for k, m in CODES.items()}


def write(program: str, atoms, options: dict | None, name: str | None):
    return CODES[program].write(atoms, options or {}, name)


def detect(fname: str, text: str) -> str | None:
    """Which reader handles this file, or None if it is not one of ours."""
    low = Path(fname).name.lower()
    if low.endswith(".bands") and text.strip():
        return "siesta-bands"
    if low.endswith(".dos") and not low.endswith(".pdos"):
        return "siesta-dos"
    if quantumatk.is_summary(text):
        return "quantumatk"
    if jaguar.is_jaguar_output(text):
        return "jaguar"
    if siesta.is_siesta_output(text):
        return "siesta"
    if low.endswith(".log") and quantumatk.is_atk_log(text):
        return "quantumatk-log"
    return None


def read(kind: str, text: str) -> dict:
    return {
        "siesta": siesta.read_output,
        "siesta-bands": siesta.read_bands,
        "siesta-dos": siesta.read_dos,
        "jaguar": jaguar.read_output,
        "quantumatk": quantumatk.read_summary,
        "quantumatk-log": quantumatk.read_log,
    }[kind](text)
