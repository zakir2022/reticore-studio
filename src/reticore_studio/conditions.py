# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Reaction conditions shared by every input builder.

One set of conditions (temperature, pressure, solvent, electrolyte, pH and
electrode potential) is mapped onto each program's own keywords after its
input files are written. Every keyword written here was checked against the
program's manual; the manual is named in :data:`REFS` and shown in the
window's tooltips. When a program has no keyword for a condition, nothing is
written and a note says so, so an input never carries a keyword the program
does not know.

Units: temperature in K, gas pressure in atm (the unit Gaussian, ORCA and
Jaguar use for thermochemistry), hydrostatic cell pressure in GPa, electrolyte
concentration in mol/L, potential in V against SHE or RHE.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

# --------------------------------------------------------------------------- constants

K_B = 8.617333262e-5  # eV/K
LN10 = math.log(10.0)
#: kT ln(10) at 298.15 K as used by reticore.che (eV); the diagram is rescaled from it.
CHE_KT_LN10 = 0.0591
#: Absolute potential of the standard hydrogen electrode (V), Trasatti 1986 / IUPAC.
SHE_ABSOLUTE = 4.44

#: Manuals each mapping was checked against. Keys are used in :func:`support`.
REFS = {
    "gaussian_freq": ("Gaussian 16 manual: Freq, Temperature= and Pressure= (K, atm)", "https://gaussian.com/freq/"),
    "gaussian_scrf": ("Gaussian 16 manual: SCRF (PCM, CPCM, SMD; Solvent=)", "https://gaussian.com/scrf/"),
    "orca_thermo": ("ORCA 6.1 manual 4.7 Thermochemistry: %freq Temp (K), Pressure (atm)",
                    "https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/thermochemistry.html"),
    "orca_solv": ("ORCA 6.0 manual 7.50 Implicit solvation: ! CPCM(solvent), %cpcm smd true SMDsolvent",
                  "https://www.faccts.de/docs/orca/6.0/manual/contents/detailed/solvationmodels.html"),
    "gamess_pcm": ("GAMESS input manual: $PCM SOLVNT, IEF=-10 (C-PCM), IEF=-3 (IEF-PCM)",
                   "https://www.msg.chem.iastate.edu/gamess/documentation.html"),
    "gamess_force": ("GAMESS input manual: $FORCE TEMP(1), $STATPT HSSEND (thermochemistry at 1 atm only)",
                     "https://www.msg.chem.iastate.edu/gamess/documentation.html"),
    "vasp_pstress": ("VASP wiki: PSTRESS (kB) with ISIF=3", "https://www.vasp.at/wiki/index.php/PSTRESS"),
    "vasp_md": ("VASP wiki: TEBEG / TEEND (K), molecular dynamics with IBRION=0",
                "https://www.vasp.at/wiki/index.php/TEBEG"),
    "vaspsol": ("VASPsol (Mathew, Hennig et al.): LSOL, EB_K, TAU, LAMBDA_D_K", "https://github.com/henniggroup/VASPsol"),
    "vaspsolpp": ("VASPsol++ README: ISOL=2, C_MOLAR, EFERMI_ref (constant potential)",
                  "https://github.com/VASPsol/VASPsol"),
    "vasp_nelect": ("VASP wiki: NELECT", "https://www.vasp.at/wiki/index.php/NELECT"),
    "qe_pw": ("Quantum ESPRESSO INPUT_PW: press (kbar), tempw (K), assume_isolated='esm', esm_bc, "
              "lgcscf/gcscf_mu (eV), lfcp + &FCP fcp_mu (eV)", "https://www.quantum-espresso.org/Doc/INPUT_PW.html"),
    "environ": ("Environ input reference: environ.in, environ_type, env_static_permittivity, "
                "env_electrolyte_ntyp, cion, zion, temperature; run pw.x --environ",
                "https://environ.readthedocs.io/en/latest/input/environ_input.html"),
    "cp2k_sccs": ("CP2K input reference: FORCE_EVAL/DFT/SCCS (RELATIVE_PERMITTIVITY, ANDREUSSI RHO_MAX/RHO_MIN)",
                  "https://manual.cp2k.org/trunk/CP2K_INPUT/FORCE_EVAL/DFT/SCCS.html"),
    "cp2k_cell": ("CP2K input reference: MOTION/CELL_OPT EXTERNAL_PRESSURE (bar)",
                  "https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/CELL_OPT.html"),
    "cp2k_md": ("CP2K input reference: MOTION/MD ENSEMBLE, TEMPERATURE (K), THERMOSTAT TYPE CSVR",
                "https://manual.cp2k.org/trunk/CP2K_INPUT/MOTION/MD.html"),
    "cp2k_vib": ("CP2K input reference: VIBRATIONAL_ANALYSIS THERMOCHEMISTRY, TC_TEMPERATURE (K), TC_PRESSURE (Pa)",
                 "https://manual.cp2k.org/trunk/CP2K_INPUT/VIBRATIONAL_ANALYSIS.html"),
    "siesta": ("Siesta manual: MD.TargetPressure (GPa) with MD.VariableCell; MD.TargetTemperature",
               "https://docs.siesta-project.org/projects/siesta/en/latest/"),
    "jaguar_thermo": ("Jaguar command reference, gen section: ifreq, tmpini (K), press (atm)", None),
    "jaguar_solv": ("Jaguar command reference, solvation keywords: isolv=7 (PCM), 8 (SMD), solvent", None),
    "atk_opt": ("QuantumATK manual: OptimizeGeometry target_stress (a single value is the external pressure)",
                "https://docs.quantumatk.com/manual/Types/OptimizeGeometry/OptimizeGeometry.html"),
    "che": ("Computational hydrogen electrode: Norskov et al., J. Phys. Chem. B 108, 17886 (2004); "
            "SHE at 4.44 V vs vacuum: Trasatti, Pure Appl. Chem. 58, 955 (1986)", None),
}

#: Solvents offered in the panel: static permittivity (Gaussian SCRF table) and each program's name.
#: ``None`` means the program has no built-in parameters for that solvent.
SOLVENTS = {
    "water": dict(label="Water", eps=78.3553, gaussian="Water", orca="water", gamess="WATER", jaguar="water"),
    "acetonitrile": dict(label="Acetonitrile", eps=35.688, gaussian="Acetonitrile", orca="acetonitrile",
                         gamess=None, jaguar="acetonitrile"),
    "methanol": dict(label="Methanol", eps=32.613, gaussian="Methanol", orca="methanol", gamess="CH3OH",
                     jaguar="methanol"),
    "ethanol": dict(label="Ethanol", eps=24.852, gaussian="Ethanol", orca="ethanol", gamess="C2H5OH",
                    jaguar="ethanol"),
    "dmso": dict(label="DMSO", eps=46.826, gaussian="DiMethylSulfoxide", orca="dmso", gamess="DMSO",
                 jaguar="dimethylsulfoxide"),
    "dmf": dict(label="DMF", eps=37.219, gaussian="N,N-DiMethylFormamide", orca="dmf", gamess=None,
                jaguar="N,N-dimethylformamide"),
    "thf": dict(label="THF", eps=7.4257, gaussian="TetraHydroFuran", orca="thf", gamess="THF",
                jaguar="tetrahydrofuran"),
    "dichloromethane": dict(label="Dichloromethane", eps=8.93, gaussian="DiChloroMethane", orca="ch2cl2",
                            gamess="CH2CL2", jaguar="dichloromethane"),
    "chloroform": dict(label="Chloroform", eps=4.7113, gaussian="Chloroform", orca="chloroform",
                       gamess="CHCL3", jaguar="chloroform"),
    "toluene": dict(label="Toluene", eps=2.3741, gaussian="Toluene", orca="toluene", gamess="TOLUENE",
                    jaguar="toluene"),
    "benzene": dict(label="Benzene", eps=2.2706, gaussian="Benzene", orca="benzene", gamess="BENZENE",
                    jaguar="benzene"),
    "acetone": dict(label="Acetone", eps=20.493, gaussian="Acetone", orca="acetone", gamess="ACETONE",
                    jaguar="acetone"),
    "heptane": dict(label="n-Heptane", eps=1.9113, gaussian="Heptane", orca="heptane", gamess="C7H16",
                    jaguar=None),
    "chlorobenzene": dict(label="Chlorobenzene", eps=5.6968, gaussian="ChloroBenzene", orca="chlorobenzene",
                          gamess="C6H5CL", jaguar=None),
}

MOLECULAR = ("gaussian", "orca", "gamess", "jaguar")
PERIODIC = ("vasp", "qe", "cp2k", "siesta", "quantumatk")

#: Implicit-solvent models each molecular program can write.
MOLECULAR_MODELS = {
    "gaussian": ("pcm", "cpcm", "smd"),
    "orca": ("cpcm", "smd"),
    "gamess": ("pcm", "cpcm"),
    "jaguar": ("pcm", "smd"),
}

#: Constant-potential methods per program.
CP_METHODS = {
    "vasp": {"vaspsolpp": "VASPsol++ constant potential (EFERMI_ref)",
             "nelect": "Grand-canonical NELECT scan (any VASPsol build)"},
    "qe": {"gcscf": "Grand-canonical SCF (lgcscf, ESM vacuum-slab-metal)",
           "fcp": "Fictitious charge particle (lfcp, ESM vacuum-slab-metal)"},
}

# --------------------------------------------------------------------------- the conditions


@dataclass
class Conditions:
    temperature: float = 298.15
    pressure: float = 1.0  # atm, gas-phase thermochemistry
    thermo: bool = False  # add frequencies + thermochemistry at T, P (molecular codes)
    cell_pressure: float | None = None  # GPa, relax the cell under this hydrostatic pressure
    solvent: str = "none"
    model: str = "smd"  # molecular: pcm | cpcm | smd
    electrolyte: float = 0.0  # mol/L of a 1:1 salt
    pH: float = 0.0
    U: float = 0.0
    reference: str = "SHE"  # SHE | RHE
    constant_potential: bool = False
    cp_method: str = ""
    she_absolute: float = SHE_ABSOLUTE
    nelect_steps: list[float] = field(default_factory=lambda: [-1.0, -0.5, 0.0, 0.5, 1.0])

    @classmethod
    def from_dict(cls, d: dict | None) -> Conditions:
        d = dict(d or {})
        c = cls()
        for key in ("temperature", "pressure", "electrolyte", "pH", "U", "she_absolute"):
            if d.get(key) not in (None, ""):
                setattr(c, key, float(d[key]))
        if d.get("cell_pressure") not in (None, ""):
            c.cell_pressure = float(d["cell_pressure"])
        for key in ("thermo", "constant_potential"):
            setattr(c, key, bool(d.get(key, False)))
        for key in ("solvent", "model", "reference", "cp_method"):
            if d.get(key):
                setattr(c, key, str(d[key]))
        if d.get("nelect_steps"):
            steps = d["nelect_steps"]
            if isinstance(steps, str):
                steps = [x for x in re.split(r"[\s,;]+", steps.strip()) if x]
            c.nelect_steps = [float(x) for x in steps]
        c.solvent = c.solvent.lower()
        c.model = c.model.lower()
        c.reference = c.reference.upper()
        c.check()
        return c

    def check(self) -> None:
        if self.temperature <= 0:
            raise ValueError("Temperature must be above 0 K.")
        if self.pressure <= 0:
            raise ValueError("Gas pressure must be above 0 atm.")
        if self.solvent != "none" and self.solvent not in SOLVENTS:
            raise ValueError(f"Unknown solvent {self.solvent!r}")
        if self.model not in ("pcm", "cpcm", "smd"):
            raise ValueError(f"Unknown solvent model {self.model!r}")
        if self.electrolyte < 0:
            raise ValueError("Electrolyte concentration cannot be negative.")
        if self.reference not in ("SHE", "RHE"):
            raise ValueError("Potential reference must be SHE or RHE.")
        if not self.nelect_steps:
            raise ValueError("Give at least one NELECT offset.")

    # ---- derived quantities

    @property
    def kT_ln10(self) -> float:
        return K_B * self.temperature * LN10

    @property
    def U_SHE(self) -> float:
        """Electrode potential on the SHE scale (RHE = SHE + kT ln10 pH)."""
        return self.U - self.kT_ln10 * self.pH if self.reference == "RHE" else self.U

    @property
    def fermi_target(self) -> float:
        """Target Fermi level (eV, vacuum or bulk-electrolyte reference) for potential U."""
        return -(self.U_SHE + self.she_absolute)

    @property
    def eps(self) -> float | None:
        return SOLVENTS[self.solvent]["eps"] if self.solvent != "none" else None

    def debye_length(self) -> float | None:
        """Debye screening length (Å) of a 1:1 electrolyte in the chosen solvent."""
        if self.electrolyte <= 0 or self.eps is None:
            return None
        eps0, kb, e, na = 8.8541878128e-12, 1.380649e-23, 1.602176634e-19, 6.02214076e23
        n = 2 * self.electrolyte * 1000 * na  # ions per m^3
        return math.sqrt(eps0 * self.eps * kb * self.temperature / (n * e * e)) * 1e10

    def fed_arguments(self) -> tuple[float, float]:
        """``(U, pH)`` to hand to reticore.che so the diagram is at this temperature.

        reticore.che uses kT ln10 at 298 K; scaling pH by kT(T)/kT(298) gives the exact
        pH shift at T. On the RHE scale the pH terms cancel, so the diagram is drawn
        at U(SHE) = U(RHE) - kT ln10 pH.
        """
        return self.U_SHE, self.pH * self.kT_ln10 / CHE_KT_LN10


# --------------------------------------------------------------------------- support table


def _row(ok: bool | str, how: str, ref: str | None = None) -> dict:
    status = ok if isinstance(ok, str) else ("yes" if ok else "no")
    out = {"status": status, "how": how}
    if ref:
        out["ref"], out["url"] = REFS[ref]
    return out


def support(program: str) -> dict:
    """What each condition turns into for ``program``: status, keyword and manual reference."""
    p = program.lower()
    fed = _row(True, "U, pH and T go to the free-energy diagram (computational hydrogen electrode).", "che")
    rows: dict[str, dict] = {"fed": fed}
    if p == "gaussian":
        rows["thermo"] = _row(True, "Freq Temperature=T Pressure=P (K, atm)", "gaussian_freq")
        rows["solvent"] = _row(True, "SCRF=(PCM|CPCM|SMD,Solvent=name)", "gaussian_scrf")
    elif p == "orca":
        rows["thermo"] = _row(True, "! Freq and %freq Temp T Pressure P end", "orca_thermo")
        rows["solvent"] = _row(True, '! CPCM(name); SMD adds %cpcm smd true SMDsolvent "name" end. No IEF-PCM.',
                               "orca_solv")
    elif p == "gamess":
        rows["thermo"] = _row("partial", "RUNTYP=HESSIAN (or HSSEND after an optimisation) and $FORCE TEMP(1)=T. "
                                         "GAMESS has no pressure keyword: thermochemistry is at 1 atm.", "gamess_force")
        rows["solvent"] = _row("partial", "$PCM SOLVNT=name with IEF=-10 (C-PCM) or IEF=-3 (IEF-PCM). "
                                          "SMD and solvents without built-in data (acetonitrile, DMF) are not written.",
                               "gamess_pcm")
    elif p == "jaguar":
        rows["thermo"] = _row(True, "ifreq=1 tmpini=T press=P (K, atm)", "jaguar_thermo")
        rows["solvent"] = _row(True, "isolv=7 (PCM) or 8 (SMD) and solvent=name", "jaguar_solv")
    elif p == "vasp":
        rows["cell_pressure"] = _row(True, "ISIF=3 and PSTRESS = 10 x P(GPa) kB", "vasp_pstress")
        rows["md"] = _row(True, "TEBEG = TEEND = T when the run is MD (IBRION=0)", "vasp_md")
        rows["solvent"] = _row(True, "VASPsol: LSOL=.TRUE., EB_K=epsilon (needs a VASPsol build)", "vaspsol")
        rows["electrolyte"] = _row(True, "LAMBDA_D_K = Debye length (VASPsol) or C_MOLAR (VASPsol++)", "vaspsol")
        rows["constant_potential"] = _row(True, "VASPsol++ EFERMI_ref, or a NELECT scan for the grand-canonical "
                                                "energy", "vaspsolpp")
    elif p == "qe":
        rows["cell_pressure"] = _row(True, "calculation='vc-relax' with press = 10 x P(GPa) kbar", "qe_pw")
        rows["md"] = _row(True, "tempw = T when calculation='md'", "qe_pw")
        rows["solvent"] = _row(True, "Environ: environ.in, run pw.x --environ", "environ")
        rows["electrolyte"] = _row(True, "Environ env_electrolyte_ntyp=2, cion, zion=1", "environ")
        rows["constant_potential"] = _row(True, "ESM vacuum-slab-metal with lgcscf/gcscf_mu or lfcp/&FCP fcp_mu",
                                          "qe_pw")
    elif p == "cp2k":
        rows["cell_pressure"] = _row(True, "RUN_TYPE CELL_OPT and &CELL_OPT EXTERNAL_PRESSURE (bar)", "cp2k_cell")
        rows["md"] = _row(True, "&MD ENSEMBLE NVT TEMPERATURE T, CSVR thermostat, when RUN_TYPE MD", "cp2k_md")
        rows["thermo"] = _row("partial", "TC_TEMPERATURE, TC_PRESSURE when RUN_TYPE VIBRATIONAL_ANALYSIS",
                              "cp2k_vib")
        rows["solvent"] = _row("partial", "&SCCS RELATIVE_PERMITTIVITY (electrostatic part only)", "cp2k_sccs")
        rows["electrolyte"] = _row(False, "The SCCS model has no electrolyte; not written.", "cp2k_sccs")
        rows["constant_potential"] = _row(False, "No constant-potential setup is written for CP2K.")
    elif p == "siesta":
        rows["cell_pressure"] = _row("partial", "MD.TargetPressure P GPa, only with 'Relax atoms and cell'", "siesta")
        rows["md"] = _row("partial", "MD.TargetTemperature for Nose/Anneal runs", "siesta")
        rows["solvent"] = _row(False, "Siesta has no implicit solvent model; not written.")
        rows["constant_potential"] = _row(False, "Not available in Siesta; not written.")
    elif p == "quantumatk":
        rows["cell_pressure"] = _row("partial", "OptimizeGeometry(target_stress=P*GPa), only with "
                                                "'Optimise atoms and cell'", "atk_opt")
        rows["solvent"] = _row(False, "Implicit solvent is not written into the QuantumATK script.")
        rows["constant_potential"] = _row(False, "Not written for QuantumATK.")
    for key in ("thermo", "cell_pressure", "md", "solvent", "electrolyte", "constant_potential"):
        rows.setdefault(key, _row(False, _NOT_APPLICABLE.get((key, p in MOLECULAR), "Not available for this program.")))
    rows["models"] = list(MOLECULAR_MODELS.get(p, ()))
    rows["cp_methods"] = CP_METHODS.get(p, {})
    rows["solvents"] = [k for k, v in SOLVENTS.items() if p not in v or v[p] is not None]
    return rows


_NOT_APPLICABLE = {
    ("cell_pressure", True): "Molecules have no cell. Use Pressure for thermochemistry instead.",
    ("md", True): "No molecular dynamics in this builder.",
    ("electrolyte", True): "The molecular solvent models here have no electrolyte.",
    ("constant_potential", True): "Molecular codes cannot hold an electrode potential. U and pH still "
                                  "shift the free-energy diagram.",
    ("thermo", False): "Thermochemistry is done with the free-energy corrections, not in this input.",
}


def summary() -> dict:
    """Everything the window needs to draw the panel."""
    return {
        "solvents": {k: {"label": v["label"], "eps": v["eps"]} for k, v in SOLVENTS.items()},
        "support": {p: support(p) for p in (*MOLECULAR, *PERIODIC)},
        "refs": {k: {"text": t, "url": u} for k, (t, u) in REFS.items()},
        "she_absolute": SHE_ABSOLUTE,
    }


# --------------------------------------------------------------------------- text helpers


def _find(files: dict[str, str], *suffixes: str, exact: str | None = None) -> str | None:
    if exact and exact in files:
        return exact
    for name in files:
        if name.lower().endswith(suffixes):
            return name
    return None


def _set_incar(text: str, key: str, value) -> str:
    v = value if isinstance(value, str) else (f"{value:g}" if isinstance(value, float) else str(value))
    pat = re.compile(rf"^\s*{key}\s*=.*$", re.M)
    if pat.search(text):
        return pat.sub(f"{key} = {v}", text, count=1)
    # keep MAGMOM last, as the writer does
    m = re.search(r"^MAGMOM\s*=", text, re.M)
    if m:
        return text[: m.start()] + f"{key} = {v}\n" + text[m.start():]
    return text.rstrip("\n") + f"\n{key} = {v}\n"


def _incar_get(text: str, key: str) -> str | None:
    m = re.search(rf"^\s*{key}\s*=\s*([^\s#!]+)", text, re.M)
    return m.group(1) if m else None


_QE_ORDER = ("CONTROL", "SYSTEM", "ELECTRONS", "IONS", "CELL", "FCP", "RISM")


def _qe_value(v) -> str:
    if isinstance(v, bool):
        return ".true." if v else ".false."
    if isinstance(v, str):
        return f"'{v}'"
    return f"{v:g}" if isinstance(v, float) else str(v)


def _qe_get(text: str, namelist: str, key: str) -> str | None:
    m = re.search(rf"&{namelist}\b(.*?)^\s*/", text, re.S | re.M | re.I)
    if not m:
        return None
    k = re.search(rf"^\s*{key}\s*=\s*(\S+)", m.group(1), re.M | re.I)
    return k.group(1).strip("'\"") if k else None


def _qe_set(text: str, namelist: str, key: str, value) -> str:
    """Set ``key`` in namelist ``&namelist``, creating the namelist in its proper place if needed."""
    line = f"   {key:<16s} = {_qe_value(value)}"
    m = re.search(rf"^&{namelist}\b.*?$(.*?)^\s*/\s*$", text, re.S | re.M | re.I)
    if m:
        body = m.group(1)
        pat = re.compile(rf"^\s*{re.escape(key)}\s*=.*$", re.M | re.I)
        new = pat.sub(line, body, count=1) if pat.search(body) else body + line + "\n"
        if not new.startswith("\n"):
            new = "\n" + new
        return text[: m.start(1)] + new + text[m.end(1):]
    block = f"&{namelist}\n{line}\n/\n"
    later = _QE_ORDER[_QE_ORDER.index(namelist) + 1:] if namelist in _QE_ORDER else ()
    for nxt in later:
        n = re.search(rf"^&{nxt}\b", text, re.M | re.I)
        if n:
            return text[: n.start()] + block + text[n.start():]
    first_card = re.search(r"^(ATOMIC_SPECIES|K_POINTS|CELL_PARAMETERS|ATOMIC_POSITIONS)", text, re.M)
    pos = first_card.start() if first_card else len(text)
    return text[:pos] + block + text[pos:]


def _qe_center_slab(text: str) -> tuple[str, list[str]]:
    """ESM wants c along z and the slab centred at z = 0: shift the Cartesian positions."""
    notes: list[str] = []
    cp = re.search(r"^CELL_PARAMETERS\s+angstrom\s*\n((?:.*\n){3})", text, re.M | re.I)
    ap = re.search(r"^ATOMIC_POSITIONS\s+angstrom\s*\n((?:[A-Za-z].*\n?)+)", text, re.M | re.I)
    if not (cp and ap):
        raise ValueError("ESM needs Cartesian positions and an explicit cell in pw.in.")
    cell = [[float(x) for x in ln.split()[:3]] for ln in cp.group(1).strip().splitlines()]
    if abs(cell[0][2]) > 1e-6 or abs(cell[1][2]) > 1e-6 or abs(cell[2][0]) > 1e-6 or abs(cell[2][1]) > 1e-6:
        raise ValueError("ESM needs the slab in the a-b plane with c along z. Rotate the cell first.")
    rows = ap.group(1).rstrip("\n").splitlines()
    zs = [float(r.split()[3]) for r in rows]
    shift = -(min(zs) + max(zs)) / 2
    out = []
    for r in rows:
        f = r.split()
        f[3] = f"{float(f[3]) + shift:.10f}"
        out.append("  ".join(f))
    notes.append(f"ESM: positions shifted by {shift:+.3f} Å along z so the slab is centred at z = 0, as ESM requires.")
    new = "\n".join(out) + "\n"
    return text[: ap.start(1)] + new + text[ap.end(1):], notes


def _set_fdf(text: str, key: str, value: str) -> str:
    pat = re.compile(rf"^\s*{re.escape(key)}\s+.*$", re.M | re.I)
    line = f"{key:<17s} {value}"
    if pat.search(text):
        return pat.sub(line, text, count=1)
    return text.rstrip("\n") + "\n" + line + "\n"


# --------------------------------------------------------------------------- per-program mappings


def apply(program: str, files: dict[str, str], cond: Conditions | dict | None) -> tuple[dict[str, str], list[str]]:
    """Write ``cond`` into the already written input ``files`` of ``program``.

    Returns the new files and notes for the window. Raises ``ValueError`` when a
    request cannot be written correctly, so a wrong input is never produced.
    """
    c = cond if isinstance(cond, Conditions) else Conditions.from_dict(cond)
    p = program.lower()
    files = dict(files)
    fn = _APPLY.get(p)
    notes: list[str] = []
    if fn is not None:
        notes += fn(files, c)
    if c.constant_potential and p not in CP_METHODS:
        raise ValueError(support(p)["constant_potential"]["how"])
    if p in MOLECULAR and c.cell_pressure:
        notes.append("Cell pressure ignored: a molecule has no cell.")
    if c.pH or c.U:
        notes.append(f"U = {c.U:g} V vs {c.reference} and pH {c.pH:g} are used in the free-energy diagram "
                     "(Results tab).")
    return files, notes


def _solvent_name(c: Conditions, prog: str) -> str:
    name = SOLVENTS[c.solvent][prog]
    if name is None:
        raise ValueError(f"{SOLVENTS[c.solvent]['label']} has no built-in parameters in {prog.upper()}. "
                         "Pick another solvent.")
    return name


def _check_model(c: Conditions, prog: str, label: str) -> None:
    if c.model not in MOLECULAR_MODELS[prog]:
        allowed = ", ".join(m.upper() for m in MOLECULAR_MODELS[prog])
        raise ValueError(f"{label} cannot write {c.model.upper()} here; choose {allowed}.")


def _thermo_note(c: Conditions, notes: list[str]) -> None:
    if not c.thermo and (abs(c.temperature - 298.15) > 1e-6 or abs(c.pressure - 1.0) > 1e-9):
        notes.append("T and P only enter the thermochemistry: tick 'Thermochemistry at T and P' to write them.")


def _gaussian(files: dict[str, str], c: Conditions) -> list[str]:
    notes: list[str] = []
    name = _find(files, ".gjf", ".com")
    if name is None:
        return notes
    lines = files[name].split("\n")
    i = next(k for k, ln in enumerate(lines) if ln.lstrip().startswith("#"))
    route = lines[i]
    if c.solvent != "none":
        _check_model(c, "gaussian", "Gaussian")
        model = {"pcm": "PCM", "cpcm": "CPCM", "smd": "SMD"}[c.model]
        route += f" SCRF=({model},Solvent={_solvent_name(c, 'gaussian')})"
    if c.thermo:
        if not re.search(r"\bFreq\b", route, re.I):
            route += " Freq"
        route += f" Temperature={c.temperature:.2f} Pressure={c.pressure:g}"
    else:
        _thermo_note(c, notes)
    lines[i] = route
    files[name] = "\n".join(lines)
    return notes


def _orca(files: dict[str, str], c: Conditions) -> list[str]:
    notes: list[str] = []
    name = _find(files, ".inp")
    if name is None:
        return notes
    text = files[name]
    lines = text.split("\n")
    i = next(k for k, ln in enumerate(lines) if ln.startswith("!"))
    blocks: list[str] = []
    if c.solvent != "none":
        _check_model(c, "orca", "ORCA")
        sname = _solvent_name(c, "orca")
        lines[i] += f" CPCM({sname})"
        if c.model == "smd":
            blocks += ["%cpcm", "  smd true", f'  SMDsolvent "{sname}"', "end"]
    if c.thermo:
        if not re.search(r"\b(Num)?Freq\b", lines[i], re.I):
            lines[i] += " Freq"
        blocks += ["%freq", f"  Temp {c.temperature:.2f}", f"  Pressure {c.pressure:g}", "end"]
    else:
        _thermo_note(c, notes)
    if blocks:
        j = next(k for k, ln in enumerate(lines) if ln.startswith("* xyz") or ln.startswith("*xyz"))
        lines[j:j] = blocks
    files[name] = "\n".join(lines)
    return notes


def _gamess(files: dict[str, str], c: Conditions) -> list[str]:
    """The $PCM group itself is written by reticore (with radii); this adds the model and thermochemistry."""
    notes: list[str] = []
    name = _find(files, ".inp")
    if name is None:
        return notes
    text = files[name]
    if c.solvent != "none":
        if " $PCM " not in text:
            notes.append("GAMESS drops PCM for unrestricted TD-DFT, so no solvent was written.")
        else:
            ief = {"cpcm": -10, "pcm": -3}[c.model]
            text = text.replace(" $PCM ", f" $PCM IEF={ief} ", 1)
    if c.thermo:
        if "RUNTYP=OPTIMIZE" in text:
            text = re.sub(r"(\$STATPT\b)", r"\1 HSSEND=.TRUE.", text, count=1)
        else:
            text = re.sub(r"RUNTYP=\w+", "RUNTYP=HESSIAN", text, count=1)
        text = text.replace(" $DATA", f" $FORCE TEMP(1)={c.temperature:.2f} $END\n $DATA", 1)
        if abs(c.pressure - 1.0) > 1e-9:
            notes.append("GAMESS has no pressure keyword: its thermochemistry is at 1 atm.")
    else:
        _thermo_note(c, notes)
    files[name] = text
    return notes


def gamess_solvent(cond: Conditions | dict | None) -> str | None:
    """The ``solvent`` argument for reticore's GAMESS writer (it adds $PCM and the radii)."""
    c = cond if isinstance(cond, Conditions) else Conditions.from_dict(cond)
    if c.solvent == "none":
        return None
    if c.model == "smd":
        raise ValueError("SMD is not written for GAMESS here; choose C-PCM or IEF-PCM.")
    return _solvent_name(c, "gamess")


def _jaguar(files: dict[str, str], c: Conditions) -> list[str]:
    notes: list[str] = []
    name = _find(files, ".in")
    if name is None:
        return notes
    text = files[name]
    m = re.search(r"&gen\n(.*?)\n&\n", text, re.S)
    if not m:
        return notes
    gen = [ln for ln in m.group(1).split("\n") if ln.strip()]

    def put(key: str, value: str) -> None:
        for k, ln in enumerate(gen):
            if ln.split("=")[0].strip().lower() == key:
                gen[k] = f"{key}={value}"
                return
        gen.append(f"{key}={value}")

    if c.solvent != "none":
        _check_model(c, "jaguar", "Jaguar")
        put("isolv", {"pcm": "7", "smd": "8"}[c.model])
        put("solvent", _solvent_name(c, "jaguar"))
    if c.thermo:
        put("ifreq", "1")
        put("tmpini", f"{c.temperature:.2f}")
        put("press", f"{c.pressure:g}")
    else:
        _thermo_note(c, notes)
    files[name] = text[: m.start(1)] + "\n".join(gen) + text[m.end(1):]
    return notes


def _vasp(files: dict[str, str], c: Conditions) -> list[str]:
    notes: list[str] = []
    if "INCAR" not in files:
        return notes
    t = files["INCAR"]
    if c.cell_pressure:
        t = _set_incar(t, "ISIF", 3)
        t = _set_incar(t, "PSTRESS", round(c.cell_pressure * 10, 6))
        notes.append(f"Cell relaxed under {c.cell_pressure:g} GPa: ISIF = 3, PSTRESS = {c.cell_pressure * 10:g} kB. "
                     "Raise ENCUT by about 30% against Pulay stress.")
    if _incar_get(t, "IBRION") == "0":
        t = _set_incar(t, "TEBEG", round(c.temperature, 2))
        t = _set_incar(t, "TEEND", round(c.temperature, 2))
    cp = c.constant_potential
    if cp and c.cp_method not in CP_METHODS["vasp"]:
        raise ValueError("Choose a constant-potential method for VASP.")
    if c.solvent != "none" or cp:
        if c.solvent == "none":
            raise ValueError("Constant potential in VASP needs an implicit electrolyte: pick a solvent.")
        t = _set_incar(t, "LSOL", ".TRUE.")
        t = _set_incar(t, "EB_K", round(c.eps, 4))
        if c.solvent != "water":
            t = _set_incar(t, "TAU", 0)
            notes.append("TAU = 0: VASPsol's cavitation term is fitted for water, so only electrostatics are kept "
                         "for other solvents.")
        pp = cp and c.cp_method == "vaspsolpp"
        if pp:
            if c.electrolyte <= 0:
                raise ValueError("VASPsol++ constant potential needs an electrolyte (C_MOLAR > 0).")
            t = _set_incar(t, "ISOL", 2)
            t = _set_incar(t, "C_MOLAR", c.electrolyte)
            t = _set_incar(t, "SOLTEMP", round(c.temperature, 2))
            t = _set_incar(t, "EFERMI_ref", round(c.fermi_target, 4))
            notes.append(f"VASPsol++ holds E_F at {c.fermi_target:.3f} eV (U = {c.U_SHE:.3f} V vs SHE, "
                         f"SHE at {c.she_absolute:g} V vs vacuum). Needs a VASP build with the VASPsol++ patch.")
        elif c.electrolyte > 0:
            t = _set_incar(t, "LAMBDA_D_K", round(c.debye_length(), 3))
            notes.append(f"Debye length {c.debye_length():.2f} Å for {c.electrolyte:g} M 1:1 salt at "
                         f"{c.temperature:g} K.")
        if not pp:
            notes.append("VASPsol needs a VASP build with the VASPsol patch. Converge in vacuum first "
                         "(LWAVE = .TRUE.), then restart with ISTART = 1 and LSOL on.")
        if cp and c.cp_method == "nelect":
            if c.electrolyte <= 0:
                raise ValueError("A NELECT scan needs an electrolyte (Debye screening) to compensate the charge.")
            files["run_nelect_scan.sh"] = _nelect_script(c)
            notes.append("run_nelect_scan.sh runs one job per NELECT offset; fit the grand energy "
                         "E - N*mu(e) to U and read it at your potential. U = -(E_F + FERMI_SHIFT) - "
                         f"{c.she_absolute:g} V vs SHE (FERMI_SHIFT is printed by VASPsol).")
    files["INCAR"] = t
    return notes


def _nelect_script(c: Conditions) -> str:
    steps = " ".join(f"{x:g}" for x in c.nelect_steps)
    return f"""#!/bin/sh
# Grand-canonical NELECT scan with VASPsol (Reticore Studio).
# Needs POTCAR in this folder. Each offset runs in its own folder; the neutral
# electron count is read from the ZVAL of each POTCAR and the counts in POSCAR.
set -e
VASP=${{VASP:-vasp_std}}
counts=$(sed -n '7p' POSCAR)
zvals=$(grep ZVAL POTCAR | awk '{{print $6}}')
N0=$(printf '%s\\n%s\\n' "$counts" "$zvals" | awk 'NR==1{{for(i=1;i<=NF;i++)n[i]=$i}} NR==2{{for(i=1;i<=NF;i++)s+=n[i]*$i}} END{{print s}}')
echo "neutral NELECT = $N0;  U(SHE) = -(E_F + FERMI_SHIFT) - {c.she_absolute:g}"
for dn in {steps}; do
  d="nelect_$dn"
  mkdir -p "$d"
  cp POSCAR KPOINTS POTCAR "$d"/
  NEL=$(awk -v a="$N0" -v b="$dn" 'BEGIN{{print a+b}}')
  sed '/^NELECT/d' INCAR > "$d"/INCAR
  echo "NELECT = $NEL" >> "$d"/INCAR
  (cd "$d" && $VASP > vasp.out)
  ef=$(grep E-fermi "$d"/OUTCAR | tail -1 | awk '{{print $3}}')
  fs=$(grep FERMI_SHIFT "$d"/OUTCAR | tail -1 | awk '{{print $NF}}')
  e=$(grep 'free  energy   TOTEN' "$d"/OUTCAR | tail -1 | awk '{{print $5}}')
  echo "$dn $NEL $e $ef ${{fs:-0}}" >> nelect_scan.dat
done
echo "columns: dN NELECT E(eV) E_F(eV) FERMI_SHIFT(eV) -> nelect_scan.dat"
"""


def _environ_in(c: Conditions) -> str:
    lines = ["&ENVIRON", "   verbose = 0", "   environ_thr = 0.1"]
    if c.solvent == "water":
        lines.append("   environ_type = 'water'")
    else:
        lines += ["   environ_type = 'input'", f"   env_static_permittivity = {c.eps:g}"]
    if c.electrolyte > 0:
        lines += ["   env_electrolyte_ntyp = 2", f"   cion(1) = {c.electrolyte:g}", f"   cion(2) = {c.electrolyte:g}",
                  "   zion(1) = 1.0", "   zion(2) = -1.0", f"   temperature = {c.temperature:g}"]
    lines += ["/", "&BOUNDARY", "   solvent_mode = 'electronic'", "/", "&ELECTROSTATIC", "   tol = 1.d-11", "/", ""]
    return "\n".join(lines)


def _qe(files: dict[str, str], c: Conditions) -> list[str]:
    notes: list[str] = []
    name = _find(files, "pw.in", exact="pw.in")
    if name is None:
        return notes
    t = files[name]
    calc = (_qe_get(t, "CONTROL", "calculation") or "scf").lower()
    if c.cell_pressure:
        if calc not in ("vc-relax", "vc-md"):
            calc = "vc-relax"
            t = _qe_set(t, "CONTROL", "calculation", calc)
        t = _qe_set(t, "CELL", "press", round(c.cell_pressure * 10, 6))
        notes.append(f"Cell relaxed under {c.cell_pressure:g} GPa: calculation = 'vc-relax', press = "
                     f"{c.cell_pressure * 10:g} kbar. Raise ecutwfc for converged stresses.")
    if calc in ("md", "vc-md"):
        t = _qe_set(t, "IONS", "tempw", round(c.temperature, 2))
    if c.constant_potential:
        if c.cp_method not in CP_METHODS["qe"]:
            raise ValueError("Choose a constant-potential method for Quantum ESPRESSO.")
        if c.solvent != "none":
            raise ValueError("Constant potential in Quantum ESPRESSO uses ESM, which is not combined with Environ "
                             "here. Clear the solvent, or set up ESM-RISM by hand (trism).")
        t, n = _qe_center_slab(t)
        notes += n
        t = _qe_set(t, "SYSTEM", "assume_isolated", "esm")
        t = _qe_set(t, "SYSTEM", "esm_bc", "bc3")
        mu = round(c.fermi_target, 4)
        if c.cp_method == "gcscf":
            t = _qe_set(t, "SYSTEM", "lgcscf", True)
            t = _qe_set(t, "SYSTEM", "gcscf_mu", mu)
        else:
            if calc not in ("relax", "md"):
                t = _qe_set(t, "CONTROL", "calculation", "relax")
                notes.append("FCP needs calculation = 'relax' or 'md': switched to 'relax'.")
            t = _qe_set(t, "CONTROL", "lfcp", True)
            t = _qe_set(t, "FCP", "fcp_mu", mu)
        notes.append(f"Constant potential: target Fermi energy {mu:.3f} eV for U = {c.U_SHE:.3f} V vs SHE "
                     f"(SHE at {c.she_absolute:g} V vs vacuum). Check the ESM potential reference in your output.")
    elif c.solvent != "none":
        files["environ.in"] = _environ_in(c)
        notes.append("Environ solvent: run  pw.x --environ < pw.in  with environ.in in the same folder "
                     "(Quantum ESPRESSO compiled with Environ).")
        if c.solvent != "water":
            notes.append("environ_type = 'input' with the solvent's permittivity: electrostatics only, "
                         "no cavitation or pressure terms.")
    files[name] = t
    return notes


_SCCS = """    &SCCS
      RELATIVE_PERMITTIVITY {eps:g}
      METHOD ANDREUSSI
      &ANDREUSSI
        RHO_MAX 0.005
        RHO_MIN 0.0001
      &END ANDREUSSI
    &END SCCS
"""


def _cp2k(files: dict[str, str], c: Conditions) -> list[str]:
    notes: list[str] = []
    name = _find(files, ".inp")
    if name is None:
        return notes
    t = files[name]
    run = re.search(r"RUN_TYPE\s+(\S+)", t)
    run_type = run.group(1).upper() if run else "ENERGY"
    motion: list[str] = []
    if c.cell_pressure:
        if run_type != "CELL_OPT":
            t = re.sub(r"RUN_TYPE\s+\S+", "RUN_TYPE CELL_OPT", t, count=1)
            run_type = "CELL_OPT"
        bar = c.cell_pressure * 1e4
        motion += ["  &CELL_OPT", f"    EXTERNAL_PRESSURE {bar:g}", "  &END CELL_OPT"]
        notes.append(f"Cell relaxed under {c.cell_pressure:g} GPa: RUN_TYPE CELL_OPT, EXTERNAL_PRESSURE {bar:g} bar.")
    if run_type == "MD":
        if re.search(r"^\s*&MD\b", t, re.M):
            if re.search(r"^\s*TEMPERATURE\s", t, re.M):
                t = re.sub(r"^(\s*)TEMPERATURE\s+\S+", rf"\g<1>TEMPERATURE {c.temperature:g}", t, count=1, flags=re.M)
            else:
                t = re.sub(r"^(\s*)&MD\b.*$", rf"\g<0>\n\g<1>  TEMPERATURE {c.temperature:g}", t, count=1, flags=re.M)
        else:
            motion += ["  &MD", "    ENSEMBLE NVT", f"    TEMPERATURE {c.temperature:g}", "    &THERMOSTAT",
                       "      TYPE CSVR", "    &END THERMOSTAT", "  &END MD"]
    if run_type == "VIBRATIONAL_ANALYSIS":
        block = (f"&VIBRATIONAL_ANALYSIS\n  THERMOCHEMISTRY .TRUE.\n  TC_TEMPERATURE {c.temperature:g}\n"
                 f"  TC_PRESSURE {c.pressure * 101325:g}\n&END VIBRATIONAL_ANALYSIS\n")
        if "&VIBRATIONAL_ANALYSIS" not in t:
            t = t.rstrip("\n") + "\n" + block
    if motion:
        if "&MOTION" in t:
            t = t.replace("&END MOTION", "\n".join(motion) + "\n&END MOTION", 1)
        else:
            t = t.rstrip("\n") + "\n&MOTION\n" + "\n".join(motion) + "\n&END MOTION\n"
    if c.solvent != "none":
        t = t.replace("  &END DFT", _SCCS.format(eps=c.eps) + "  &END DFT", 1)
        notes.append("SCCS writes the electrostatic solvation only (ALPHA, BETA, GAMMA left at 0). "
                     "SCCS is mainly for isolated systems; check it suits your periodic model.")
        if c.electrolyte > 0:
            notes.append("CP2K's SCCS has no electrolyte: the concentration was not written.")
    files[name] = t
    return notes


def _siesta(files: dict[str, str], c: Conditions) -> list[str]:
    notes: list[str] = []
    name = _find(files, ".fdf")
    if name is None:
        return notes
    t = files[name]
    if c.cell_pressure:
        if re.search(r"^\s*MD\.VariableCell\s+T", t, re.M | re.I):
            t = _set_fdf(t, "MD.TargetPressure", f"{c.cell_pressure:g} GPa")
        else:
            notes.append("Siesta: choose 'Relax atoms and cell' to apply the cell pressure; it was not written.")
    m = re.search(r"^\s*MD\.TypeOfRun\s+(\S+)", t, re.M | re.I)
    if m and m.group(1).lower() in ("nose", "anneal", "noseparrinellorahman", "verlet", "parrinellorahman"):
        t = _set_fdf(t, "MD.InitialTemperature", f"{c.temperature:g} K")
        if m.group(1).lower() != "verlet":
            t = _set_fdf(t, "MD.TargetTemperature", f"{c.temperature:g} K")
    if c.solvent != "none":
        notes.append("Siesta has no implicit solvent: the solvent was not written.")
    files[name] = t
    return notes


def _quantumatk(files: dict[str, str], c: Conditions) -> list[str]:
    notes: list[str] = []
    name = _find(files, ".py")
    if name is None:
        return notes
    t = files[name]
    if c.cell_pressure:
        if "optimize_cell=True" in t:
            t = t.replace("    optimize_cell=True,", f"    optimize_cell=True,\n    target_stress={c.cell_pressure:g} * GPa,", 1)
        else:
            notes.append("QuantumATK: choose 'Optimise atoms and cell' on a crystal to apply the cell pressure; "
                         "it was not written.")
    if c.solvent != "none":
        notes.append("QuantumATK: implicit solvent is not written into the script.")
    files[name] = t
    return notes


_APPLY = {
    "gaussian": _gaussian,
    "orca": _orca,
    "gamess": _gamess,
    "jaguar": _jaguar,
    "vasp": _vasp,
    "qe": _qe,
    "cp2k": _cp2k,
    "siesta": _siesta,
    "quantumatk": _quantumatk,
}
