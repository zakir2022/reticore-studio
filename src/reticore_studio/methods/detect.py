# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Read calculation inputs and outputs into a flat dictionary of settings.

Each reader gets the file text and fills only the keys it is sure of. Values
are plain JSON types, so the window can show them, let the user correct them,
and send them back to the writer.

Keys (all optional):

``program`` vasp, qe, cp2k, orca, gaussian or gamess; ``version``;
``periodic``; ``tasks`` (list of sp, opt, cellopt, freq, md, tddft);
``nroots``; ``tda``; ``functional``; ``dispersion`` (D2, D3(0), D3(BJ), D4,
TS, MBD); ``basis``; ``ri`` (RIJCOSX, RI-J); ``aux_basis``; ``pseudo`` (PAW,
GTH, USPP, NC); ``pseudo_lib`` (pslibrary, SSSP, GBRV, SG15, ONCV,
PseudoDojo); ``potcar`` (list of POTCAR titles); ``cutoff_ev``; ``cutoff_ry``;
``rho_cutoff_ry``; ``rel_cutoff_ry``; ``kpoints`` ([n1, n2, n3]);
``kscheme`` (Gamma, Monkhorst-Pack, Gamma-only); ``smearing`` (gaussian, mp,
mv, fermi, tetrahedron); ``sigma_ev``; ``spin``; ``charge``; ``multiplicity``;
``hubbard`` ({element: U in eV}); ``solvation`` (CPCM, SMD, IEFPCM, PCM,
VASPsol, SCCS); ``solvent``; ``epsilon``; ``scf_conv``; ``force_conv``;
``grid``; ``elements``.
"""

from __future__ import annotations

import re
from pathlib import PurePath

# ------------------------------------------------------------------ helpers


def _num(s) -> float | None:
    try:
        return float(str(s).strip().rstrip(".").replace("d", "e").replace("D", "e"))
    except (TypeError, ValueError):
        return None


def _int(s) -> int | None:
    v = _num(s)
    return int(v) if v is not None else None


def _add_task(out: dict, *tasks: str) -> None:
    lst = out.setdefault("tasks", [])
    for t in tasks:
        if t not in lst:
            lst.append(t)


#: Spellings of functionals in the six programs -> the name used in the text.
FUNCTIONALS = {
    "PBE": "PBE", "PE": "PBE", "GGA_X_PBE": "PBE",
    "PBE0": "PBE0", "PBE1PBE": "PBE0", "PBEH": "PBE0",
    "B3LYP": "B3LYP", "B3LYP/G": "B3LYP", "B3LYPV1R": "B3LYP",
    "BLYP": "BLYP", "B88LYP": "BLYP",
    "WB97X-D": "ωB97X-D", "WB97XD": "ωB97X-D",
    "WB97X-D3": "ωB97X-D3",
    "CAM-B3LYP": "CAM-B3LYP", "CAMB3LYP": "CAM-B3LYP",
    "M06": "M06", "M062X": "M06-2X", "M06-2X": "M06-2X", "M06L": "M06-L", "M06-L": "M06-L",
    "TPSS": "TPSS", "TPSSH": "TPSSh", "TPSSTPSS": "TPSS", "TPSSHTPSS": "TPSSh",
    "R2SCAN-3C": "r²SCAN-3c", "R2SCAN": "r²SCAN", "SCAN": "SCAN",
    "HSE06": "HSE06", "HSEH1PBE": "HSE06", "HSE": "HSE06",
    "PBESOL": "PBEsol", "PS": "PBEsol", "RPBE": "RPBE", "RP": "RPBE",
    "HF": "HF", "RHF": "HF", "UHF": "HF",
}


def canon_functional(name: str) -> str:
    key = name.strip().upper().replace("Ω", "W")
    return FUNCTIONALS.get(key, name.strip())


def _pseudo_lib(names: list[str]) -> str:
    """Guess the Quantum ESPRESSO pseudopotential library (or libraries) from the file names."""
    libs = []
    for n in names:
        lib = _one_lib(n)
        if lib and lib not in libs:
            libs.append(lib)
    return ", ".join(libs)


def _one_lib(name: str) -> str:
    low = name.lower()
    if re.search(r"_v1(\.\d+)?\.uspp", low):
        return "GBRV"
    if "sssp" in low:
        return "SSSP"
    if "_psl" in low or "pslibrary" in low or re.search(r"kjpaw_psl|rrkjus_psl", low):
        return "pslibrary"
    if "gbrv" in low:
        return "GBRV"
    if "sg15" in low:
        return "SG15"
    if "dojo" in low or "nc-sr" in low or "nc-fr" in low:
        return "PseudoDojo"
    if "oncv" in low:
        return "ONCV"
    return ""


def _pseudo_kind(names: list[str]) -> str:
    kinds = []
    for n in names:
        low = n.lower()
        if "paw" in low:
            k = "PAW"
        elif "rrkjus" in low or "uspp" in low or "gbrv" in low or "van" in low:
            k = "USPP"
        elif "oncv" in low or "sg15" in low or "nc-" in low or "_nc" in low:
            k = "NC"
        else:
            continue
        if k not in kinds:
            kinds.append(k)
    return ", ".join(kinds)


# ------------------------------------------------------------------ VASP

_VASP_GGA = {"PE": "PBE", "PS": "PBEsol", "RP": "RPBE", "91": "PW91", "RE": "revPBE", "AM": "AM05"}
_VASP_IVDW = {"1": "D2", "10": "D2", "11": "D3(0)", "12": "D3(BJ)", "13": "D4", "2": "TS", "20": "TS", "21": "TS", "202": "MBD", "263": "MBD", "4": "dDsC"}
_VASP_SMEAR = {"0": "gaussian", "-1": "fermi", "-4": "tetrahedron", "-5": "tetrahedron"}


def _incar_dict(text: str) -> dict[str, str]:
    tags: dict[str, str] = {}
    for raw in text.splitlines():
        line = re.split(r"[#!]", raw, maxsplit=1)[0]
        for part in line.split(";"):
            if "=" in part:
                k, v = part.split("=", 1)
                k = k.strip().upper()
                if re.fullmatch(r"[A-Z_0-9]+", k):
                    tags[k] = v.strip()
    return tags


def _apply_incar(tags: dict[str, str], out: dict, elements: list[str] | None = None) -> None:
    out.update(program="vasp", periodic=True)
    if "ENCUT" in tags:
        out["cutoff_ev"] = _num(tags["ENCUT"].split()[0])
    gga = tags.get("GGA", "").upper().strip()
    meta = tags.get("METAGGA", "").upper().strip()
    if meta in ("SCAN", "R2SCAN", "RSCAN"):
        out["functional"] = {"SCAN": "SCAN", "R2SCAN": "r²SCAN", "RSCAN": "rSCAN"}[meta]
    elif tags.get("LHFCALC", "").upper().strip(".") in ("TRUE", "T"):
        hfscreen = _num(tags.get("HFSCREEN", "0")) or 0
        out["functional"] = "HSE06" if abs(hfscreen - 0.2) < 1e-6 else ("HSE03" if hfscreen else "PBE0")
    elif gga and gga != "--":
        out["functional"] = _VASP_GGA.get(gga, gga)
    ivdw = tags.get("IVDW", "").strip()
    if ivdw and ivdw != "0":
        out["dispersion"] = _VASP_IVDW.get(ivdw, f"IVDW={ivdw}")
    elif tags.get("LUSE_VDW", "").upper().strip(".") in ("TRUE", "T"):
        out["dispersion"] = "vdW-DF"
    if tags.get("ISPIN", "1").strip() == "2":
        out["spin"] = True
    ism = tags.get("ISMEAR", "").split()[0] if tags.get("ISMEAR") else ""
    if ism:
        out["smearing"] = _VASP_SMEAR.get(ism, "mp" if (_int(ism) or 0) > 0 else ism)
        if out["smearing"] == "mp":
            out["mp_order"] = _int(ism)
    if "SIGMA" in tags and out.get("smearing") != "tetrahedron":
        out["sigma_ev"] = _num(tags["SIGMA"].split()[0])
    if "EDIFF" in tags:
        out["scf_conv"] = f"{_num(tags['EDIFF'].split()[0]):g} eV"
    if "EDIFFG" in tags:
        v = _num(tags["EDIFFG"].split()[0])
        if v is not None:
            out["force_conv"] = f"{abs(v):g} eV/Å" if v < 0 else f"{v:g} eV (energy)"
    ibrion = _int(tags.get("IBRION", "-1").split()[0])
    nsw = _int(tags.get("NSW", "0").split()[0]) or 0
    isif = _int(tags.get("ISIF", "2").split()[0])
    if ibrion in (5, 6, 7, 8):
        _add_task(out, "freq")
    elif ibrion == 0 and nsw > 0:
        _add_task(out, "md")
        if "TEBEG" in tags:
            out["temperature"] = _num(tags["TEBEG"].split()[0])
        if "POTIM" in tags:
            out["timestep_fs"] = _num(tags["POTIM"].split()[0])
    elif nsw > 0 and ibrion in (1, 2, 3):
        _add_task(out, "cellopt" if isif in (3, 4, 5, 6, 7) else "opt")
    else:
        _add_task(out, "sp")
    if tags.get("LDAU", "").upper().strip(".") in ("TRUE", "T"):
        uu = [_num(x) for x in tags.get("LDAUU", "").split()]
        jj = [_num(x) for x in tags.get("LDAUJ", "").split()] or [0.0] * len(uu)
        out["ldau_type"] = _int(tags.get("LDAUTYPE", "2").split()[0])
        els = elements or out.get("elements") or []
        if els and len(els) == len(uu):
            out["hubbard"] = {
                e: round((u or 0) - (j or 0), 3) for e, u, j in zip(els, uu, jj) if (u or 0) - (j or 0)
            }
        else:
            out["hubbard_raw"] = tags.get("LDAUU", "")
    if tags.get("LSOL", "").upper().strip(".") in ("TRUE", "T"):
        out["solvation"] = "VASPsol"
        if "EB_K" in tags:
            out["epsilon"] = _num(tags["EB_K"].split()[0])
        if "LAMBDA_D_K" in tags:
            out["electrolyte"] = True
    if "NUPDOWN" in tags:
        out["nupdown"] = _num(tags["NUPDOWN"].split()[0])


def read_incar(text: str, out: dict) -> None:
    _apply_incar(_incar_dict(text), out)


def read_kpoints(text: str, out: dict) -> None:
    lines = [ln.strip() for ln in text.splitlines()]
    if len(lines) < 4:
        return
    n = _int(lines[1].split()[0]) if lines[1] else None
    if n == 0:
        style = lines[2][:1].upper()
        grid = [_int(x) for x in lines[3].split()[:3]]
        if style in ("G", "M") and all(grid):
            out["kpoints"] = grid
            out["kscheme"] = "Gamma" if style == "G" else "Monkhorst-Pack"
        elif style == "A":
            out["kscheme"] = f"automatic (length {lines[3].split()[0]})"
    out.update(program="vasp", periodic=True)


def read_potcar(text: str, out: dict) -> None:
    titles = re.findall(r"TITEL\s*=\s*(.+)", text)
    if titles:
        _potcar_titles([t.strip() for t in titles], out)


def _potcar_titles(titles: list[str], out: dict) -> None:
    out["potcar"] = titles
    out["pseudo"] = "PAW"
    out["elements"] = [t.split()[1].split("_")[0] for t in titles if len(t.split()) > 1]
    if "functional" not in out and titles:
        out["functional_from_potcar"] = "PBE" if titles[0].startswith("PAW_PBE") else (
            "LDA" if titles[0].split()[0] in ("PAW", "PAW_LDA") else "")
    out.update(program="vasp", periodic=True)


def read_poscar(text: str, out: dict) -> None:
    lines = text.splitlines()
    if len(lines) > 6 and all(re.fullmatch(r"[A-Z][a-z]?", w) for w in lines[5].split()):
        out.setdefault("elements", lines[5].split())


def read_outcar(text: str, out: dict) -> None:
    m = re.search(r"^\s*vasp\.(\d+\.\d+(?:\.\d+)?)", text, re.M)
    if m:
        out["version"] = m.group(1)
    titles = re.findall(r"^\s*POTCAR:\s+(PAW\S*\s+\S+(?:\s+\S+)?)", text, re.M)
    seen = list(dict.fromkeys(t.strip() for t in titles))
    if seen:
        _potcar_titles(seen, out)
    tags: dict[str, str] = {}
    for key, pat in {
        "ENCUT": r"ENCUT\s*=\s*([\d.]+)", "EDIFF": r"EDIFF\s*=\s*([\dEe.+-]+)",
        "EDIFFG": r"EDIFFG\s*=\s*([\dEe.+-]+)", "ISPIN": r"ISPIN\s*=\s*(\d)",
        "IBRION": r"IBRION\s*=\s*(-?\d+)", "NSW": r"NSW\s*=\s*(\d+)", "ISIF": r"ISIF\s*=\s*(\d)",
        "ISMEAR": r"ISMEAR\s*=\s*(-?\d+)", "SIGMA": r"SIGMA\s*=\s*([\d.]+)",
        "IVDW": r"\bIVDW\s*=\s*(\d+)", "GGA": r"\bGGA\s*=\s*(\S+)", "METAGGA": r"\bMETAGGA\s*=\s*(\S+)",
        "LHFCALC": r"LHFCALC\s*=\s*(\S+)", "HFSCREEN": r"HFSCREEN\s*=\s*([\d.]+)",
        "LDAU": r"LDAU\s*=\s*(\S+)", "LDAUTYPE": r"LDAUTYPE\s*=\s*(\d)",
    }.items():
        mm = re.search(pat, text)
        if mm:
            tags[key] = mm.group(1)
    for key in ("LDAUU", "LDAUJ"):
        mm = re.search(rf"^\s*{key}\s*=\s*([\d.\s-]+)$", text, re.M)
        if mm:
            tags[key] = mm.group(1)
    if tags.get("GGA", "").strip() == "--":
        tags.pop("GGA")
    if tags.get("METAGGA", "").upper() in ("F", "--", "NONE"):
        tags.pop("METAGGA")
    _apply_incar(tags, out, out.get("elements"))
    mm = re.search(r"generate k-points for:\s+(\d+)\s+(\d+)\s+(\d+)", text)
    if mm:
        out["kpoints"] = [int(x) for x in mm.groups()]
    if re.search(r"^\s*vasp\.\S+.*gamma-only", text, re.M | re.I):
        out["kscheme"] = "Gamma-only"
        out.pop("kpoints", None)


def read_vasprun(text: str, out: dict) -> None:
    m = re.search(r'<i name="version" type="string">\s*([^<\s]+)', text)
    if m:
        out["version"] = m.group(1)
    tags = {
        k.upper(): v.strip()
        for k, v in re.findall(r'<i (?:type="\w+" )?name="(\w+)"(?: type="\w+")?>([^<]*)</i>', text.split("</incar>")[0])
    }
    titles = re.findall(r"<c>\s*(PAW\S*\s+[^<]+?)\s*</c>", text)
    if titles:
        _potcar_titles(list(dict.fromkeys(titles)), out)
    _apply_incar({k: v for k, v in tags.items() if v not in ("--",)}, out, out.get("elements"))
    gen = re.search(r'<generation param="([^"]+)">\s*<v type="int" name="divisions">\s*([\d\s]+)</v>', text)
    if gen:
        out["kscheme"] = "Gamma" if gen.group(1).lower().startswith("gamma") else "Monkhorst-Pack"
        out["kpoints"] = [int(x) for x in gen.group(2).split()[:3]]


# ------------------------------------------------------------------ Quantum ESPRESSO

_QE_VDW = {
    "dft-d": "D2", "grimme-d2": "D2", "dft-d2": "D2", "d2": "D2",
    "dft-d3": "D3(0)", "grimme-d3": "D3(0)", "d3": "D3(0)",
    "ts": "TS", "ts-vdw": "TS", "tkatchenko-scheffler": "TS",
    "mbd": "MBD", "many-body dispersion": "MBD", "mbd_vdw": "MBD", "xdm": "XDM",
}
_QE_SMEAR = {"gaussian": "gaussian", "gauss": "gaussian", "methfessel-paxton": "mp", "m-p": "mp", "mp": "mp",
             "marzari-vanderbilt": "mv", "cold": "mv", "m-v": "mv", "mv": "mv", "fermi-dirac": "fermi", "f-d": "fermi", "fd": "fermi"}
RY_EV = 13.605693122994


def _nml(text: str) -> dict[str, str]:
    vals = {}
    for k, v in re.findall(r"^\s*([A-Za-z_][\w()]*)\s*=\s*([^,\n!]+)", text, re.M):
        vals[k.lower()] = v.strip().strip("'\"")
    return vals


def read_pw_in(text: str, out: dict) -> None:
    v = _nml(text)
    out.update(program="qe", periodic=True)
    if "ecutwfc" in v:
        out["cutoff_ry"] = _num(v["ecutwfc"])
    if "ecutrho" in v:
        out["rho_cutoff_ry"] = _num(v["ecutrho"])
    if "input_dft" in v:
        out["functional"] = canon_functional(v["input_dft"])
    vdw = v.get("vdw_corr", "").lower()
    if vdw:
        d = _QE_VDW.get(vdw, vdw)
        ver = v.get("dftd3_version")
        if d == "D3(0)" and ver in ("4", "6"):
            d = "D3(BJ)"
        elif d == "D3(0)" and ver == "2":
            d = "D2"
        out["dispersion"] = d
    if v.get("nspin") == "2":
        out["spin"] = True
    if v.get("occupations", "").lower() == "smearing":
        out["smearing"] = _QE_SMEAR.get(v.get("smearing", "gaussian").lower(), v.get("smearing", "gaussian"))
        if "degauss" in v:
            out["sigma_ry"] = _num(v["degauss"])
    elif v.get("occupations", "").lower().startswith("tetrahedra"):
        out["smearing"] = "tetrahedron"
    if "conv_thr" in v:
        out["scf_conv"] = f"{_num(v['conv_thr']):g} Ry"
    if "forc_conv_thr" in v:
        out["force_conv"] = f"{_num(v['forc_conv_thr']):g} Ry/bohr"
    calc = v.get("calculation", "scf").lower()
    _add_task(out, {"relax": "opt", "vc-relax": "cellopt", "md": "md", "vc-md": "md"}.get(calc, "sp"))
    if "tot_charge" in v:
        out["charge"] = _num(v["tot_charge"])
    hub = dict(re.findall(r"hubbard_u\((\d+)\)\s*=\s*([\d.]+)", text, re.I))
    species = re.search(r"ATOMIC_SPECIES\s*\n((?:\s*[A-Z][\w]*\s+[\d.]+\s+\S+\s*\n?)+)", text)
    names = []
    if species:
        rows = [ln.split() for ln in species.group(1).strip().splitlines() if ln.split()]
        names = [r[2] for r in rows]
        out["elements"] = [re.match(r"[A-Z][a-z]?", r[0]).group(0) for r in rows]
        if hub:
            out["hubbard"] = {out["elements"][int(i) - 1]: _num(u) for i, u in hub.items() if _num(u)}
    hub2 = re.findall(r"^\s*U\s+([A-Z][a-z]?)-\S+\s+([\d.]+)", text, re.M)  # QE 7.1+ HUBBARD card
    if hub2:
        out["hubbard"] = {e: _num(u) for e, u in hub2}
    _qe_pseudos(names, out)
    k = re.search(r"K_POINTS\s*\(?\s*(\w+)\s*\)?\s*\n\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d)\s+(\d)\s+(\d)", text, re.I)
    if k and k.group(1).lower() == "automatic":
        out["kpoints"] = [int(k.group(i)) for i in (2, 3, 4)]
        shifted = any(int(k.group(i)) for i in (5, 6, 7))
        out["kscheme"] = "Monkhorst-Pack (shifted)" if shifted else "Monkhorst-Pack"
    elif re.search(r"K_POINTS\s*\(?\s*gamma", text, re.I):
        out["kscheme"] = "Gamma-only"
    if re.search(r"&RISM", text, re.I) and re.search(r"trism\s*=\s*\.true\.", text, re.I):
        out["solvation"] = "RISM"


def _qe_pseudos(names: list[str], out: dict) -> None:
    if not names:
        return
    out["pseudo_files"] = names
    lib = _pseudo_lib(names)
    if lib:
        out["pseudo_lib"] = lib
    kind = _pseudo_kind(names)
    if kind:
        out["pseudo"] = kind
    if "functional" not in out:
        low = names[0].lower()
        for tag, fn in (("pbesol", "PBEsol"), ("pbe", "PBE"), ("pz", "LDA (PZ)"), ("blyp", "BLYP")):
            if re.search(rf"(^|[._-]){tag}([._-]|$)", low):
                out["functional_from_pseudo"] = fn
                break


def read_pw_out(text: str, out: dict) -> None:
    out.update(program="qe", periodic=True)
    m = re.search(r"Program PWSCF v\.?\s*([\w.]+)", text)
    if m:
        out["version"] = m.group(1).rstrip(".")
    m = re.search(r"Exchange-correlation\s*=\s*(\S+)", text)
    if m and m.group(1).upper() not in ("SLA", "PZ"):
        out.setdefault("functional", canon_functional(m.group(1)))
    m = re.search(r"kinetic-energy cutoff\s*=\s*([\d.]+)\s*Ry", text)
    if m:
        out["cutoff_ry"] = _num(m.group(1))
    m = re.search(r"charge density cutoff\s*=\s*([\d.]+)\s*Ry", text)
    if m:
        out["rho_cutoff_ry"] = _num(m.group(1))
    m = re.search(r"convergence threshold\s*=\s*([\dEe.+-]+)", text)
    if m:
        out["scf_conv"] = f"{_num(m.group(1)):g} Ry"
    if "Starting magnetic structure" in text or "LSDA" in text or "spin-polarized" in text.lower():
        out["spin"] = True
    if re.search(r"Carrying out vdW-DF|DFT-D3 Dispersion", text):
        if "DFT-D3" in text:
            out.setdefault("dispersion", "D3(BJ)" if re.search(r"BJ damping|Becke-Johnson", text) else "D3(0)")
    elif "Dispersion Correction" in text or "DFT-D" in text:
        out.setdefault("dispersion", "D2")
    m = re.search(r"number of k points=\s*(\d+)", text)
    if m:
        out["nk_irreducible"] = int(m.group(1))
    files = re.findall(r"PseudoPot\.\s*#\s*\d+\s+for\s+\w+\s+read from file:\s*\n\s*(\S+)", text)
    m = re.search(r"(Gaussian|Methfessel-Paxton|Marzari-Vanderbilt|Fermi-Dirac) smearing, width \(Ry\)=\s*([\d.]+)", text)
    if m:
        out["smearing"] = {"Gaussian": "gaussian", "Methfessel-Paxton": "mp", "Marzari-Vanderbilt": "mv",
                           "Fermi-Dirac": "fermi"}[m.group(1)]
        out["sigma_ry"] = _num(m.group(2))
    _qe_pseudos([PurePath(f).name for f in files], out)
    if "BFGS Geometry Optimization" in text:
        _add_task(out, "opt")
    else:
        _add_task(out, "sp")


# ------------------------------------------------------------------ CP2K

_CP2K_VDW = {"DFTD2": "D2", "DFTD3": "D3(0)", "DFTD3(BJ)": "D3(BJ)", "DFTD4": "D4"}


def read_cp2k(text: str, out: dict) -> None:
    out.update(program="cp2k")
    m = re.search(r"CP2K\| version string:\s+CP2K version\s+(\S+)", text)
    if m:
        out["version"] = m.group(1)
    body = text
    m = re.search(r"&XC_FUNCTIONAL\s+(\w+)", body, re.I)
    if m and m.group(1).upper() not in ("NO_SHORTCUT", "NONE"):
        out["functional"] = canon_functional(m.group(1))
    elif re.search(r"&XC_FUNCTIONAL\s*\n\s*&PBE\b", body, re.I):
        out["functional"] = "PBE"
    if re.search(r"^\s*&HF\b", body, re.I | re.M) and out.get("functional") == "PBE":
        frac = re.search(r"FRACTION\s+([\d.]+)", body, re.I)
        out["functional"] = "PBE0" if not frac or abs(_num(frac.group(1)) - 0.25) < 1e-6 else out["functional"]
    m = re.search(r"^\s*TYPE\s+(DFTD[234](?:\(BJ\))?)", body, re.I | re.M)
    if m:
        out["dispersion"] = _CP2K_VDW.get(m.group(1).upper(), m.group(1))
    bases = sorted(set(re.findall(r"^\s*BASIS_SET\s+(?:ORB\s+)?(\S+)", body, re.I | re.M)) - {"BASIS_SET_FILE_NAME"})
    if bases:
        out["basis"] = ", ".join(bases)
    pots = sorted(set(re.findall(r"^\s*POTENTIAL\s+(GTH\S*)", body, re.I | re.M)))
    if pots:
        out["pseudo"] = "GTH"
    m = re.search(r"^\s*CUTOFF\s+([\d.]+)", body, re.I | re.M)
    if m:
        out["cutoff_ry"] = _num(m.group(1))
    m = re.search(r"^\s*REL_CUTOFF\s+([\d.]+)", body, re.I | re.M)
    if m:
        out["rel_cutoff_ry"] = _num(m.group(1))
    m = re.search(r"^\s*EPS_SCF\s+([\dEe.+-]+)", body, re.I | re.M)
    if m:
        out["scf_conv"] = f"EPS_SCF = {_num(m.group(1)):g}"
    m = re.search(r"^\s*RUN_TYPE\s+(\w+)", body, re.I | re.M)
    if m:
        rt = m.group(1).upper()
        _add_task(out, {"GEO_OPT": "opt", "GEOMETRY_OPTIMIZATION": "opt", "CELL_OPT": "cellopt", "MD": "md",
                        "MOLECULAR_DYNAMICS": "md", "VIBRATIONAL_ANALYSIS": "freq"}.get(rt, "sp"))
    if re.search(r"^\s*(UKS|LSD|UNRESTRICTED_KOHN_SHAM)\s+(\.TRUE\.|T|TRUE)?\s*$", body, re.I | re.M):
        out["spin"] = True
    m = re.search(r"^\s*MULTIPLICITY\s+(\d+)", body, re.I | re.M)
    if m:
        out["multiplicity"] = int(m.group(1))
    m = re.search(r"^\s*CHARGE\s+(-?\d+)", body, re.I | re.M)
    if m:
        out["charge"] = int(m.group(1))
    m = re.search(r"^\s*PERIODIC\s+(\w+)", body, re.I | re.M)
    out["periodic"] = not (m and m.group(1).upper() == "NONE")
    m = re.search(r"SCHEME\s+MONKHORST-PACK\s+(\d+)\s+(\d+)\s+(\d+)", body, re.I)
    if m:
        out["kpoints"] = [int(x) for x in m.groups()]
        out["kscheme"] = "Monkhorst-Pack"
    elif out["periodic"]:
        out["kscheme"] = "Gamma-only"
    if re.search(r"^\s*&SCCS\b", body, re.I | re.M):
        out["solvation"] = "SCCS"
        m = re.search(r"DIELECTRIC_CONSTANT\s+([\d.]+)", body, re.I)
        if m:
            out["epsilon"] = _num(m.group(1))
    if re.search(r"^\s*&DFT_PLUS_U\b|^\s*PLUS_U_METHOD", body, re.I | re.M):
        out["hubbard_raw"] = "DFT+U (see &DFT_PLUS_U)"


# ------------------------------------------------------------------ ORCA

_ORCA_SOLV = re.compile(r"\b(CPCM|SMD|CPCMC|ALPB|DDCOSMO)\s*\(\s*([^)]+)\)", re.I)


def read_orca_input(text: str, out: dict) -> None:
    out.update(program="orca", periodic=False)
    kw = " ".join(ln.strip()[1:] for ln in text.splitlines() if ln.strip().startswith("!"))
    toks = kw.split()
    for t in toks:
        tu = t.upper()
        if tu in FUNCTIONALS or tu.replace("-", "") in ("WB97XD3", "WB97XD"):
            out.setdefault("functional", canon_functional("WB97X-D3" if tu.replace("-", "") == "WB97XD3" else t))
        elif re.fullmatch(r"(MA-|MA)?DEF2-[A-Z]+(\(-F\))?|(AUG-)?CC-P[CW]?V[DTQ5]Z|6-31\+{0,2}G\S*|6-311\+{0,2}G\S*|DEF2-?SVP|SVP|TZVP", tu):
            out.setdefault("basis", t)
        elif tu in ("D3BJ", "D3", "D3ZERO", "D4", "D2"):
            # In ORCA 'D3' means D3(BJ) since version 4; D3ZERO selects zero damping.
            out["dispersion"] = {"D3BJ": "D3(BJ)", "D3": "D3(BJ)", "D3ZERO": "D3(0)", "D4": "D4", "D2": "D2"}[tu]
        elif tu in ("RIJCOSX", "RIJK", "RI-J", "RIJONX", "RI"):
            out["ri"] = "RIJCOSX" if tu == "RIJCOSX" else "RI-J"
        elif re.fullmatch(r"DEF2/J|DEF2/JK|DEF2-[A-Z]+/C", tu):
            out["aux_basis"] = t
        elif re.fullmatch(r"(VERY|EXTREME)?TIGHTSCF|TIGHTSCF|NORMALSCF|LOOSESCF", tu):
            out["scf_conv"] = t
        elif re.fullmatch(r"(DEF)?GRID\d|FINALGRID\d", tu):
            out["grid"] = t
        elif tu in ("OPT", "TIGHTOPT", "VERYTIGHTOPT", "LOOSEOPT", "COPT"):
            _add_task(out, "opt")
            if tu != "OPT":
                out["opt_level"] = t
        elif tu in ("FREQ", "NUMFREQ", "OPTFREQ"):
            _add_task(out, "freq")
            if tu == "OPTFREQ":
                _add_task(out, "opt")
        elif tu in ("UKS", "UHF"):
            out["spin"] = True
    if out.get("functional") in ("ωB97X-D3", "ωB97X-D", "r²SCAN-3c"):
        out.pop("dispersion", None)
    m = _ORCA_SOLV.search(kw)
    if m:
        out["solvation"] = {"CPCMC": "CPCM", "DDCOSMO": "ddCOSMO"}.get(m.group(1).upper(), m.group(1).upper())
        out["solvent"] = m.group(2).strip()
    if re.search(r"^\s*%cpcm\b[\s\S]*?\bsmd\s+true", text, re.I | re.M):
        out["solvation"] = "SMD"
        mm = re.search(r'SMDsolvent\s+"([^"]+)"', text, re.I)
        if mm:
            out["solvent"] = mm.group(1)
    td = re.search(r"%tddft([\s\S]*?)\bend\b", text, re.I)
    if td or re.search(r"\bTDDFT\b", kw, re.I):
        _add_task(out, "tddft")
        nr = re.search(r"nroots\s+(\d+)", td.group(1) if td else "", re.I)
        if nr:
            out["nroots"] = int(nr.group(1))
        tda = re.search(r"\btda\s+(\w+)", td.group(1) if td else "", re.I)
        out["tda"] = not (tda and tda.group(1).lower() in ("false", "f"))
    m = re.search(r"^\s*\*\s*(?:xyz|xyzfile|int|gzmt)\s+(-?\d+)\s+(\d+)", text, re.I | re.M)
    if m:
        out["charge"], out["multiplicity"] = int(m.group(1)), int(m.group(2))
        if out["multiplicity"] > 1:
            out["spin"] = True
    if not out.get("tasks"):
        _add_task(out, "sp")


def read_orca_output(text: str, out: dict) -> None:
    m = re.search(r"Program Version\s+(\d+\.\d+(?:\.\d+)?)", text)
    if m:
        out["version"] = m.group(1)
    echo = "\n".join(re.findall(r"^\|\s*\d+>\s?(.*)$", text, re.M))
    if echo:
        read_orca_input(echo, out)
    out.update(program="orca", periodic=False)
    els = re.findall(r"^\s*([A-Z][a-z]?)\s+-?\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+\s*$", text[:200000], re.M)
    if els:
        out.setdefault("elements", sorted(set(els)))


# ------------------------------------------------------------------ Gaussian

_G_DISP = {"GD3BJ": "D3(BJ)", "GD3": "D3(0)", "GD2": "D2", "PFD": "D2"}


def _gaussian_route(route: str, out: dict) -> None:
    out.update(program="gaussian", periodic=False)
    r = route.strip()
    r = re.sub(r"^#\s*[pPnNtT]?\s*", "", r)
    for tok in re.findall(r"\S+=\([^)]*\)|\S+", r):
        tu = tok.upper()
        if "/" in tok and "=" not in tok.split("/")[0]:
            meth, _, basis = tok.partition("/")
            mu = meth.upper()
            if mu.startswith(("U", "R", "RO")) and mu.lstrip("UR").lstrip("O") in FUNCTIONALS and mu not in FUNCTIONALS:
                if mu.startswith("U"):
                    out["spin"] = True
                meth = meth.lstrip("UuRr").lstrip("Oo") if not mu.startswith("RO") else meth[2:]
            out["functional"] = canon_functional(meth)
            out["basis"] = basis
        elif tu.startswith("EMPIRICALDISPERSION="):
            out["dispersion"] = _G_DISP.get(tu.split("=", 1)[1].strip("()"), tu.split("=", 1)[1])
        elif tu.startswith("SCRF"):
            opts = tu.split("=", 1)[1].strip("()") if "=" in tu else ""
            parts = [p.strip() for p in opts.split(",") if p.strip()]
            model = "IEFPCM"
            for p in parts:
                if p in ("SMD", "CPCM", "IEFPCM", "PCM"):
                    model = p
                elif p.startswith("SOLVENT="):
                    out["solvent"] = tok.split("=")[-1].strip("()").split(",")[0]
            out["solvation"] = model
            if not out.get("solvent"):
                out["solvent"] = "water"
        elif tu == "OPT" or tu.startswith("OPT=") or tu.startswith("OPT("):
            _add_task(out, "opt")
            if "TIGHT" in tu:
                out["opt_level"] = "tight"
            if "TS" in tu.split("=", 1)[-1].replace("(", ",").replace(")", "").split(","):
                _add_task(out, "ts")
        elif tu == "FREQ" or tu.startswith("FREQ"):
            _add_task(out, "freq")
        elif tu.startswith("TD") and (tu == "TD" or tu.startswith(("TD=", "TD("))):
            _add_task(out, "tddft")
            m = re.search(r"NSTATES=(\d+)", tu)
            out["nroots"] = int(m.group(1)) if m else 3
            out["tda"] = False
        elif tu.startswith("TDA"):
            _add_task(out, "tddft")
            m = re.search(r"NSTATES=(\d+)", tu)
            out["nroots"] = int(m.group(1)) if m else 3
            out["tda"] = True
        elif tu.startswith("SCF=") and "TIGHT" in tu:
            out["scf_conv"] = "SCF=Tight"
        elif tu.startswith("INT=") or tu.startswith("INTEGRAL="):
            g = re.search(r"(ULTRAFINE|SUPERFINE|FINEGRID|GRID=\w+)", tu)
            if g:
                out["grid"] = {"ULTRAFINE": "UltraFine", "SUPERFINE": "SuperFine", "FINEGRID": "FineGrid"}.get(
                    g.group(1), g.group(1))
        elif tu.upper() in FUNCTIONALS and "functional" not in out:
            out["functional"] = canon_functional(tok)
    if out.get("functional") == "ωB97X-D":
        out.pop("dispersion", None)
    if not out.get("tasks"):
        _add_task(out, "sp")


def read_gaussian_input(text: str, out: dict) -> None:
    lines = text.splitlines()
    i = next((k for k, ln in enumerate(lines) if ln.strip().startswith("#")), None)
    if i is None:
        return
    route = []
    while i < len(lines) and lines[i].strip():
        route.append(lines[i].strip())
        i += 1
    _gaussian_route(" ".join(route), out)
    # blank, title, blank, charge mult
    rest = [ln for ln in lines[i:]]
    blanks = 0
    for ln in rest:
        if not ln.strip():
            blanks += 1
            continue
        if blanks >= 2:
            m = re.match(r"\s*(-?\d+)\s+(\d+)", ln)
            if m:
                out["charge"], out["multiplicity"] = int(m.group(1)), int(m.group(2))
                if out["multiplicity"] > 1:
                    out["spin"] = True
            break


def read_gaussian_output(text: str, out: dict) -> None:
    m = re.search(r"Gaussian (\d\d):\s+\S+-G\d\dRev([A-Z]\.\d+)", text)
    if m:
        out["version"] = f"{m.group(1)} Revision {m.group(2)}"
        out["gaussian_major"] = m.group(1)
    m = re.search(r"^\s*-{5,}\s*\n\s*(#[^\n]*(?:\n\s+[^-\n][^\n]*)*)\n\s*-{5,}", text, re.M)
    if m:
        # Gaussian wraps the route at a fixed width, even inside a keyword
        route = "".join(ln[1:] if ln.startswith(" ") else ln for ln in m.group(1).splitlines())
        _gaussian_route(route, out)
    m = re.search(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", text)
    if m:
        out["charge"], out["multiplicity"] = int(m.group(1)), int(m.group(2))
        if out["multiplicity"] > 1:
            out["spin"] = True
    out.update(program="gaussian", periodic=False)


# ------------------------------------------------------------------ GAMESS

_GAMESS_GBASIS = {"N31": "6-31G", "N311": "6-311G", "STO": "STO-3G", "CCD": "cc-pVDZ", "CCT": "cc-pVTZ",
                  "ACCD": "aug-cc-pVDZ", "ACCT": "aug-cc-pVTZ"}


def _groups(text: str) -> dict[str, str]:
    return {g.upper(): body for g, body in re.findall(r"\$(\w+)\s+([\s\S]*?)\$END", text, re.I)}


def read_gamess(text: str, out: dict) -> None:
    out.update(program="gamess", periodic=False)
    m = re.search(r"GAMESS VERSION\s*=\s*([^*\n]+?)\s*\*", text)
    if m:
        out["version"] = m.group(1).strip().replace("(", "").replace(")", "")
    grp = _groups(text)
    c = grp.get("CONTRL", "")
    kv = dict((k.upper(), v) for k, v in re.findall(r"(\w+)=([^\s$]+)", c))
    if "DFTTYP" in kv and kv["DFTTYP"].upper() != "NONE":
        out["functional"] = canon_functional(kv["DFTTYP"])
    elif kv.get("SCFTYP"):
        out.setdefault("functional", "HF")
    if kv.get("SCFTYP", "").upper() in ("UHF", "ROHF"):
        out["spin"] = True
    rt = kv.get("RUNTYP", "ENERGY").upper()
    _add_task(out, {"OPTIMIZE": "opt", "HESSIAN": "freq", "SADPOINT": "ts"}.get(rt, "sp"))
    if kv.get("TDDFT", "").upper() == "EXCITE":
        _add_task(out, "tddft")
        t = dict((k.upper(), v) for k, v in re.findall(r"(\w+)=([^\s$]+)", grp.get("TDDFT", "")))
        out["nroots"] = _int(t.get("NSTATE", "1"))
        out["tda"] = t.get("TAMMD", ".FALSE.").upper().strip(".") in ("TRUE", "T")
    if "ICHARG" in kv:
        out["charge"] = _int(kv["ICHARG"])
    if "MULT" in kv:
        out["multiplicity"] = _int(kv["MULT"])
    d = dict((k.upper(), v) for k, v in re.findall(r"(\w+)=([^\s$]+)", grp.get("DFT", "")))
    if d.get("DC", "").upper().strip(".") in ("TRUE", "T"):
        out["dispersion"] = {"3": "D3(0)", "4": "D3(BJ)"}.get(d.get("IDCVER", "3"), "D2")
    p = dict((k.upper(), v) for k, v in re.findall(r"(\w+)=([^\s$]+)", grp.get("PCM", "")))
    if p:
        out["solvation"] = "SMD" if p.get("SMD", "").upper().strip(".") in ("TRUE", "T") else "PCM"
        if p.get("SOLVNT"):
            out["solvent"] = p["SOLVNT"].lower() if len(p["SOLVNT"]) > 4 else p["SOLVNT"]
    b = dict((k.upper(), v) for k, v in re.findall(r"(\w+)=([^\s$]+)", grp.get("BASIS", "")))
    if b.get("GBASIS"):
        g = b["GBASIS"].upper()
        name = _GAMESS_GBASIS.get(g, b["GBASIS"])
        if g in ("N31", "N311") and b.get("NDFUNC", "0") != "0":
            name += "(d" + (",p" if b.get("NPFUNC", "0") != "0" else "") + ")"
        if b.get("DIFFSP", "").upper().strip(".") in ("TRUE", "T"):
            name = name.replace("G", "+G", 1)
        out["basis"] = name
    elif re.search(r"\$DATA[\s\S]*?\n\s*S\s+\d+\s*\n", text):
        out.setdefault("basis_inline", True)


# ------------------------------------------------------------------ dispatch


def sniff(name: str, text: str) -> str | None:
    """Which reader fits this file. ``None`` if none does."""
    low = PurePath(name).name.lower()
    head = text[:20000]
    if low.startswith("incar"):
        return "incar"
    if low.startswith("kpoints"):
        return "kpoints"
    if low.startswith("potcar") or "TITEL" in head[:4000]:
        return "potcar"
    if low.startswith(("poscar", "contcar")) or low.endswith(".vasp"):
        return "poscar"
    if low.startswith("outcar") or re.search(r"^\s*vasp\.\d", head, re.M):
        return "outcar"
    if low.endswith(".xml") and "<modeling>" in head:
        return "vasprun"
    if "O   R   C   A" in head or "* O R C A *" in head:
        return "orca_out"
    if "Entering Gaussian System" in head or "Gaussian, Inc." in head:
        return "gaussian_out"
    if "GAMESS" in head and ("GAMESS VERSION" in head or "EXECUTION OF GAMESS" in head):
        return "gamess"
    if "Program PWSCF" in head:
        return "pw_out"
    if "CP2K|" in head:
        return "cp2k"
    if re.search(r"&FORCE_EVAL|&GLOBAL", head, re.I):
        return "cp2k"
    if re.search(r"&CONTROL|&SYSTEM", head, re.I) and "ATOMIC_SPECIES" in text.upper():
        return "pw_in"
    if re.search(r"\$CONTRL", head, re.I):
        return "gamess"
    if re.search(r"^\s*!", head, re.M) and re.search(r"^\s*\*\s*(xyz|xyzfile|int|gzmt)\b", head, re.I | re.M):
        return "orca_in"
    if re.search(r"^\s*#[pPnNtT]?\s", head, re.M) or low.endswith((".gjf", ".com")):
        return "gaussian_in"
    return None


READERS = {
    "incar": read_incar, "kpoints": read_kpoints, "potcar": read_potcar, "poscar": read_poscar,
    "outcar": read_outcar, "vasprun": read_vasprun, "pw_in": read_pw_in, "pw_out": read_pw_out,
    "cp2k": read_cp2k, "orca_in": read_orca_input, "orca_out": read_orca_output,
    "gaussian_in": read_gaussian_input, "gaussian_out": read_gaussian_output, "gamess": read_gamess,
}

# Read the structure files first so later readers can match per-element tags (LDAUU) to elements.
_ORDER = ["poscar", "potcar", "incar", "kpoints", "pw_in", "cp2k", "orca_in", "gaussian_in", "gamess",
          "vasprun", "outcar", "pw_out", "orca_out", "gaussian_out"]


def detect_files(files: dict[str, str], hints: dict | None = None) -> dict:
    """Read every recognised file and merge what they say.

    Returns ``{"settings": {...}, "files": {name: reader or None}}``.
    """
    kinds = {name: sniff(name, text) for name, text in files.items()}
    settings: dict = {}
    programs = set()
    for kind in _ORDER:
        for name, k in kinds.items():
            if k != kind:
                continue
            part: dict = {"elements": settings["elements"]} if settings.get("elements") else {}
            READERS[k](files[name], part)
            programs.add(part.get("program"))
            for key, val in part.items():
                if key == "tasks":
                    for t in val:
                        if t == "sp" and len(settings.get("tasks", [])) and "sp" not in settings["tasks"]:
                            continue
                        _add_task(settings, t)
                elif val not in (None, "", [], {}):
                    # outputs come last and know the version; inputs set the rest first
                    if key in ("version",) or key not in settings:
                        settings[key] = val
    if settings.get("tasks") and len(settings["tasks"]) > 1 and "sp" in settings["tasks"]:
        settings["tasks"].remove("sp")
    programs.discard(None)
    if len(programs) > 1:
        settings["warning"] = "Files from more than one program were given: " + ", ".join(sorted(programs))
    if "functional" not in settings:
        for k in ("functional_from_potcar", "functional_from_pseudo"):
            if settings.get(k):
                settings["functional"] = settings[k]
                break
    for k in ("functional_from_potcar", "functional_from_pseudo"):
        settings.pop(k, None)
    # What the window knows but the files do not say (for example the basis set
    # of a GAMESS input, which is written out atom by atom).
    for key, val in (hints or {}).items():
        if val in (None, "", [], {}):
            continue
        if key == "functional":
            val = canon_functional(str(val))
        if key == "basis" and settings.get("program") not in (None, "orca", "gaussian", "gamess"):
            continue
        if key == "elements" or key not in settings:
            settings[key] = val
    if settings.get("basis"):
        settings.pop("basis_inline", None)
    return {"settings": settings, "files": kinds}
