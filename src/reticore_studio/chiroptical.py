# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Chiroptical spectra: electronic and vibrational circular dichroism and
optical rotation, read from ORCA and Gaussian outputs, broadened into curves
and Boltzmann-averaged over conformers.

Units follow the programs: rotatory strengths in 10^-40 esu^2 cm^2 (cgs)
for ECD, 10^-44 esu^2 cm^2 for VCD, specific rotation in deg dm^-1 (g/mL)^-1.

ECD (P. J. Stephens, N. Harada, Chirality 22, 229 (2010)) with a Gaussian
band of half-width sigma at 1/e (eV):

    De(E) = 1/(2.296e-39 sqrt(pi) sigma) * sum_i dE_i R_i exp(-((E - dE_i)/sigma)^2)

VCD with Lorentzian bands of half-width gamma (cm-1):

    De(v) = v / 2.296e-39 * sum_i R_i * (gamma/pi) / ((v - v_i)^2 + gamma^2)

both in L mol^-1 cm^-1, with R in esu^2 cm^2.
"""

from __future__ import annotations

import math
import re

import numpy as np

#: 2.296e-39 is (3 hc 1000 ln10)/(32 pi^3 N_A) in cgs, the usual prefactor.
_K = 2.296e-39
#: eV * nm
EV_NM = 1239.841984

_NUM = r"[-+]?\d+\.\d*(?:[EeDd][-+]?\d+)?|[-+]?\d+"


def _floats(s: str) -> list[float]:
    return [float(x.replace("D", "E").replace("d", "e")) for x in re.findall(_NUM, s)]


# ------------------------------------------------------------------ ECD


def _orca_cd_block(lines: list[str], start: int) -> list[dict]:
    """Rows of one ORCA 'CD SPECTRUM' block (ORCA 4-5 and 6 layouts)."""
    out = []
    i = start + 1
    # skip the header up to and including the second dashed line
    dashes = 0
    while i < len(lines) and dashes < 2:
        if lines[i].strip().startswith("---"):
            dashes += 1
        i += 1
    while i < len(lines):
        s = lines[i].strip()
        if not s or s.startswith("---"):
            break
        # ORCA 6 starts each row with the transition, e.g. "0-1A  ->  1-1A"
        s = re.sub(r"^\S+\s*->\s*\S+", "", s)
        nums = _floats(s)
        row = None
        # find the (cm-1, nm) pair: their product is 1e7
        for k in range(len(nums) - 2):
            if nums[k] > 0 and nums[k + 1] > 0 and abs(nums[k] * nums[k + 1] / 1e7 - 1) < 0.01:
                row = {"wavelength": nums[k + 1], "R": nums[k + 2]}
                # ORCA 6 gives the energy in eV just before cm-1: use it when present
                if k >= 1 and 0 < nums[k - 1] < 50 and abs(nums[k - 1] * 8065.544 / nums[k] - 1) < 0.01:
                    row["energy_ev"] = nums[k - 1]
                else:
                    row["energy_ev"] = nums[k] / 8065.544
                break
        if row is None:
            break
        out.append(row)
        i += 1
    return out


def read_ecd(text: str) -> dict | None:
    """ECD transitions (energy eV, wavelength nm, R in 1e-40 cgs) from ORCA or Gaussian.

    The velocity-gauge rotatory strengths are used when the output has them
    (they do not depend on where the origin is); otherwise the length gauge.
    The last TD-DFT run in the file is taken.
    """
    lines = text.splitlines()
    # ---- ORCA
    blocks = [(i, l) for i, l in enumerate(lines) if "CD SPECTRUM" in l and "MCD" not in l]
    if blocks:
        last_len = last_vel = None
        for i, l in blocks:
            rows = _orca_cd_block(lines, i)
            if not rows:
                continue
            if "VELOCITY" in l:
                last_vel = rows
            else:
                last_len = rows
        rows, gauge = (last_vel, "velocity") if last_vel else (last_len, "length")
        if rows:
            return {"program": "ORCA", "gauge": gauge, "transitions": rows}
    # ---- Gaussian
    states = []
    for m in re.finditer(r"Excited State\s+(\d+):\s+\S+\s+(" + _NUM + r")\s+eV\s+(" + _NUM + r")\s+nm\s+f=(" + _NUM + r")", text):
        n = int(m.group(1))
        if n == 1:
            states = []
        states.append({"energy_ev": float(m.group(2)), "wavelength": float(m.group(3)), "f": float(m.group(4))})
    if states:
        best = {}
        for gauge in ("velocity", "length"):
            for m in re.finditer(r"state\s+XX\s+YY\s+ZZ\s+R\(" + gauge + r"\)[^\n]*\n((?:\s+\d+\s+[^\n]*\n)+)", text):
                rs = {}
                for row in m.group(1).splitlines():
                    nums = _floats(row)
                    if len(nums) >= 5:
                        rs[int(nums[0])] = nums[4]
                best[gauge] = rs
        gauge = "velocity" if best.get("velocity") else "length" if best.get("length") else None
        if gauge:
            rs = best[gauge]
            rows = [dict(s, R=rs.get(k + 1, 0.0)) for k, s in enumerate(states)]
            return {"program": "Gaussian", "gauge": gauge, "transitions": rows}
    return None


def read_ecd_table(text: str) -> dict | None:
    """A plain table from any other program: energy (eV) or wavelength (nm), R (1e-40 cgs), optional f.

    Lines starting with # are comments; a comment "# E = -386.123 Eh" gives
    the conformer's energy in hartree. A first column above 50 is taken as
    nm. One row per transition.
    """
    rows = []
    energy = None
    m = re.search(r"#\s*E\s*=\s*(" + _NUM + r")", text)
    if m:
        energy = float(m.group(1))
    for line in text.splitlines():
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        nums = _floats(s.replace(",", " "))
        if len(nums) < 2:
            continue
        x, r = nums[0], nums[1]
        ev = EV_NM / x if x > 50 else x
        row = {"energy_ev": ev, "wavelength": EV_NM / ev, "R": r}
        if len(nums) > 2:
            row["f"] = nums[2]
        rows.append(row)
    return {"program": "table", "gauge": "as given", "transitions": rows, "energy": energy} if rows else None


# ------------------------------------------------------------------ VCD


def read_vcd(text: str) -> dict | None:
    """Vibrational rotational strengths (freq cm-1, R in 1e-44 cgs) from ORCA or Gaussian."""
    lines = text.splitlines()
    idx = [i for i, l in enumerate(lines) if "VCD SPECTRUM" in l]
    if idx:
        rows = []
        i = idx[-1]
        # header: Mode Freq VCD-Intensity, units line, dashes, then rows
        while i < len(lines) and "Mode" not in lines[i]:
            i += 1
        i += 1
        while i < len(lines) and not lines[i].strip().startswith("---"):
            i += 1
        i += 1
        while i < len(lines):
            nums = _floats(lines[i])
            if len(nums) < 3 or not lines[i].strip():
                break
            if nums[1] > 0:
                rows.append({"freq": nums[1], "R": nums[2]})
            i += 1
        if rows:
            return {"program": "ORCA", "modes": rows}
    freqs, rots, irs = [], [], []
    for l in lines:
        s = l.strip()
        if s.startswith("Frequencies --"):
            freqs += _floats(s.split("--", 1)[1])
        elif s.startswith("Rot. str.") and "--" in s:
            rots += _floats(s.split("--", 1)[1])
        elif s.startswith("IR Inten") and "--" in s:
            irs += _floats(s.split("--", 1)[1])
    if rots and len(rots) == len(freqs):
        return {"program": "Gaussian", "modes": [{"freq": f, "R": r} for f, r in zip(freqs, rots) if f > 0]}
    return None


# ------------------------------------------------------------------ optical rotation


def read_optrot(text: str) -> list[dict]:
    """Specific rotations [alpha] (deg) at each wavelength (nm) from Gaussian Polar=OptRot."""
    out = []
    for m in re.finditer(r"\[Alpha\]\s*\(\s*(" + _NUM + r")\s*A\)\s*=\s*(" + _NUM + r")\s*deg", text):
        out.append({"wavelength": float(m.group(1)) / 10.0, "alpha": float(m.group(2))})
    # keep the last value at each wavelength (a later step supersedes an earlier one)
    last = {}
    for r in out:
        last[round(r["wavelength"], 1)] = r
    return list(last.values())


def read_all(text: str) -> dict:
    """Every chiroptical property found in one output."""
    out = {}
    ecd = read_ecd(text)
    if ecd:
        out["ecd"] = ecd
    vcd = read_vcd(text)
    if vcd:
        out["vcd"] = vcd
    orot = read_optrot(text)
    if orot:
        out["optrot"] = orot
    return out


# ------------------------------------------------------------------ curves


def ecd_curve(transitions: list[dict], x_nm: np.ndarray, sigma_ev: float = 0.3, shift_ev: float = 0.0) -> np.ndarray:
    """De (L mol-1 cm-1) on a wavelength grid from ECD transitions."""
    E = EV_NM / np.asarray(x_nm, float)
    y = np.zeros_like(E)
    s = max(float(sigma_ev), 1e-3)
    for t in transitions:
        e0 = float(t["energy_ev"]) + shift_ev
        y += e0 * float(t["R"]) * 1e-40 * np.exp(-(((E - e0) / s) ** 2))
    return y / (_K * math.sqrt(math.pi) * s)


def uv_curve(transitions: list[dict], x_nm: np.ndarray, sigma_ev: float = 0.3, shift_ev: float = 0.0) -> np.ndarray | None:
    """Absorption e (L mol-1 cm-1) from oscillator strengths, same band shape, if they are known."""
    if not transitions or any("f" not in t for t in transitions):
        return None
    E = EV_NM / np.asarray(x_nm, float)
    s = max(float(sigma_ev), 1e-3)
    y = np.zeros_like(E)
    # e(E) = 1.3062974e8 * f / sigma(cm-1) * exp(-((E-E0)/sigma)^2) with sigma in cm-1
    s_cm = s * 8065.544
    for t in transitions:
        e0 = float(t["energy_ev"]) + shift_ev
        y += 1.3062974e8 * float(t["f"]) / s_cm * np.exp(-(((E - e0) / s) ** 2))
    return y


def vcd_curve(modes: list[dict], x_cm: np.ndarray, gamma: float = 6.0, scale: float = 1.0) -> np.ndarray:
    """De (L mol-1 cm-1) on a wavenumber grid from vibrational rotational strengths."""
    v = np.asarray(x_cm, float)
    g = max(float(gamma), 0.1)
    y = np.zeros_like(v)
    for m in modes:
        v0 = float(m["freq"]) * scale
        y += float(m["R"]) * 1e-44 * (g / math.pi) / ((v - v0) ** 2 + g * g)
    return v * y / _K


def average(curves: list[np.ndarray], weights: list[float]) -> np.ndarray:
    w = np.asarray(weights, float)
    w = w / w.sum() if w.sum() > 0 else np.full(len(curves), 1.0 / max(len(curves), 1))
    return np.tensordot(w, np.asarray(curves), axes=1)
