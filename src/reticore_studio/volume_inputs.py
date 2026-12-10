# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""What to add to a Gaussian, ORCA or VASP job so it writes the grids the Orbitals tab reads.

Each function returns ``{"files": {name: text}, "notes": [...]}``. The text is
complete and commented, so it can be pasted or saved next to the job as is.
Commands and keywords were checked against the program manuals (December 2026):

* Gaussian ``cubegen``: ``cubegen nprocs kind fchkfile cubefile npts format [cubefile2]``;
  ``npts = -1`` with a second cube file reuses that cube's grid, so the ESP lands
  on exactly the density grid.
* ORCA ``%plots``: MO numbers count from 0; operator 0 is alpha (or restricted),
  1 is beta. ORCA 6.1+ writes the ESP with ``orca_plot`` (plot type 43).
* VASP: ``LPARD`` with ``IBAND``/``KPUSE``/``LSEPB`` writes PARCHG files
  (|psi|^2, no sign); ``LAECHG`` writes AECCAR0/AECCAR2 for Bader;
  ``LVHAR`` writes the electrostatic part of LOCPOT.
"""

from __future__ import annotations

from ase.data import atomic_numbers


def electrons(symbols: list[str], charge: int = 0, multiplicity: int = 1) -> dict:
    n = sum(atomic_numbers.get(s, 0) for s in symbols) - int(charge)
    unpaired = int(multiplicity) - 1
    if (n - unpaired) % 2:
        raise ValueError(f"{n} electrons cannot have multiplicity {multiplicity}.")
    na = (n + unpaired) // 2
    nb = n - na
    return {"electrons": n, "alpha": na, "beta": nb, "restricted": unpaired == 0}


def _orbital_list(homo: int, below: int, above: int) -> list[tuple[str, int]]:
    """[(label, 1-based MO number)] for HOMO-below ... LUMO+above."""
    out = []
    for k in range(below, 0, -1):
        out.append((f"HOMO-{k}", homo - k))
    out.append(("HOMO", homo))
    out.append(("LUMO", homo + 1))
    for k in range(1, above + 1):
        out.append((f"LUMO+{k}", homo + 1 + k))
    return [(lab, n) for lab, n in out if n >= 1]


def gaussian(name: str, symbols: list[str], charge: int = 0, multiplicity: int = 1,
             below: int = 1, above: int = 1, esp: bool = True, grid: str = "medium") -> dict:
    e = electrons(symbols, charge, multiplicity)
    npts = {"coarse": "-2", "medium": "-3", "fine": "-4", "80": "0"}.get(grid, "-3")
    lines = [
        "#!/bin/sh",
        f"# Cube files for Reticore Studio from {name}.chk (Gaussian 09/16).",
        "# Run in the job folder after the calculation has finished.",
        f"# Grid: {grid} ({'80^3 points' if npts == '0' else {'-2': '3', '-3': '6', '-4': '12'}[npts] + ' points per bohr'}).",
        f"# {e['electrons']} electrons, {'closed shell' if e['restricted'] else 'open shell'}: "
        f"HOMO = MO {e['alpha']}" + ("" if e["restricted"] else f" (alpha), MO {e['beta']} (beta)"),
        "set -e",
        f"formchk {name}.chk {name}.fchk",
        "",
        "# frontier orbitals (signed, both phases)",
    ]
    for lab, n in _orbital_list(e["alpha"], below, above):
        tag = lab.lower().replace("+", "p").replace("-", "m")
        lines.append(f"cubegen 0 MO={n} {name}.fchk {name}_{tag}.cube {npts} h    # {lab}")
    lines += [
        "",
        "# total SCF density (for the ESP map and for Bader)",
        f"cubegen 0 Density=SCF {name}.fchk {name}_density.cube {npts} h",
    ]
    if esp:
        lines += [
            "",
            "# electrostatic potential on exactly the density grid (npts = -1 + second cube file)",
            f"cubegen 0 Potential=SCF {name}.fchk {name}_esp.cube -1 h {name}_density.cube",
        ]
    lines += ["", "# Bader (optional, Henkelman bader program): bader " + f"{name}_density.cube", ""]
    notes = [
        f"Keep %chk={name}.chk in the Gaussian input; nothing else in the route needs to change.",
        "In Studio: Orbitals tab, Open orbitals… with the HOMO/LUMO cubes, and Open ESP… with the density and ESP cubes.",
        "Open shell: use AMO=n and BMO=n in place of MO=n for the alpha and beta orbitals.",
        "A finer grid (fine) is better for Bader and for publication pictures, but the files are larger.",
    ]
    return {"files": {f"{name}_cubes.sh": "\n".join(lines)}, "notes": notes}


def orca(name: str, symbols: list[str], charge: int = 0, multiplicity: int = 1,
         below: int = 1, above: int = 1, points: int = 100) -> dict:
    e = electrons(symbols, charge, multiplicity)
    block = [
        f"# Add to {name}.inp (ORCA 5/6). MO numbers count from 0; the last argument is",
        "# the operator: 0 = alpha (or restricted), 1 = beta.",
        "%plots",
        f"  dim1 {points}",
        f"  dim2 {points}",
        f"  dim3 {points}",
        "  Format Gaussian_Cube",
    ]
    for lab, n in _orbital_list(e["alpha"], below, above):
        tag = lab.lower().replace("+", "p").replace("-", "m")
        block.append(f'  MO("{name}_{tag}.cube", {n - 1}, 0);   # {lab}')
    if not e["restricted"]:
        block.append(f'  MO("{name}_homo_beta.cube", {e["beta"] - 1}, 1);   # beta HOMO')
        block.append(f'  SpinDens("{name}_spin.cube");')
    block += [f'  ElDens("{name}_density.cube");', "end", ""]
    esp = [
        "# Electrostatic potential cube (ORCA 6.1 or newer), from the finished job:",
        f"#   orca_plot {name}.gbw -i",
        "#   4  -> number of grid intervals: the same as dim1-3 above (e.g. 100 100 100)",
        "#   1  -> type of plot: 43 (Electrostatic Potential)",
        f"#         density file when asked: {name}.scfp",
        "#   5  -> output format: 7 (3D Gaussian cube)",
        "#   11 -> generate the plot; writes " + f"{name}.scfp.esp.cube",
        "#   1  -> type of plot: 2 ((scf) electron density), then 11 again for the matching density cube",
        "#   12 -> exit",
        "# Studio re-grids the ESP onto the density grid if the two boxes differ.",
        "",
        "# Orbitals without re-running: orca_2mkl " + f"{name} -molden  (gives {name}.molden.input)",
        "",
    ]
    notes = [
        f"{e['electrons']} electrons: HOMO is MO {e['alpha'] - 1} in ORCA's 0-based numbering.",
        "The %plots block makes the cubes at the end of the run; no extra program is needed.",
        "Bader on ORCA densities: run bader on the ElDens cube.",
    ]
    return {"files": {f"{name}_plots.inp": "\n".join(block), f"{name}_esp_steps.txt": "\n".join(esp)}, "notes": notes}


def vasp(name: str, nelect: float | None = None, below: int = 1, above: int = 1,
         spin: bool = False) -> dict:
    files: dict[str, str] = {}
    if nelect:
        homo = int(round(nelect)) // 2 if not spin else int(round(nelect))
        bands = [n for _lab, n in _orbital_list(homo, below, above)]
        iband = " ".join(str(b) for b in bands)
        band_note = f"# NELECT = {nelect:g}: band {homo} is the HOMO / VBM at the k-point in KPUSE."
    else:
        iband = "<HOMO band> <LUMO band>"
        band_note = "# HOMO band = NELECT/2 (non-spin-polarised); read NELECT from the OUTCAR of the SCF run."
    files["INCAR.parchg"] = "\n".join([
        "# Band-decomposed densities (PARCHG) for HOMO/LUMO pictures.",
        "# Second run in a copy of the converged job folder (WAVECAR from the SCF run).",
        band_note,
        "ISTART = 1          ! read WAVECAR",
        "NSW = 0 ; IBRION = -1",
        "LPARD = .TRUE.",
        f"IBAND = {iband}",
        "KPUSE = 1           ! the k-point(s) to use; 1 = Gamma for a molecule or a Gamma-only run",
        "LSEPB = .TRUE.      ! one PARCHG file per band",
        "LSEPK = .FALSE.",
        "LWAVE = .FALSE. ; LCHARG = .FALSE.",
        "# PARCHG holds |psi|^2, so it has no sign: Studio draws it in one colour.",
        "",
    ])
    files["INCAR.bader"] = "\n".join([
        "# Add to the INCAR of the SCF run for Bader charges.",
        "LAECHG = .TRUE.     ! writes AECCAR0 (core) and AECCAR2 (valence)",
        "LCHARG = .TRUE.     ! writes CHGCAR",
        "# Use a fine FFT grid: raise NGXF/NGYF/NGZF (e.g. to 2x the default in the OUTCAR)",
        "# until the Bader core charge stops changing.",
        "",
    ])
    files["bader.sh"] = "\n".join([
        "#!/bin/sh",
        "# Bader charges after the VASP run (Henkelman group bader program).",
        "# Download bader from https://henkelmanlab.org/code/bader/ and chgsum.pl from the VTST scripts,",
        "# or use Studio's 'Make CHGCAR_sum' button instead of chgsum.pl.",
        "set -e",
        "chgsum.pl AECCAR0 AECCAR2          # writes CHGCAR_sum",
        "bader CHGCAR -ref CHGCAR_sum       # writes ACF.dat, BCF.dat, AVF.dat",
        "# Then in Studio: Orbitals tab > Bader charges > open ACF.dat with CHGCAR and POTCAR (or OUTCAR).",
        "",
    ])
    files["INCAR.cdd"] = "\n".join([
        "# Charge-density difference: three single points AB, A and B in the SAME cell,",
        "# atoms at the SAME positions (A and B are AB with the other part deleted).",
        "# Keep ENCUT, PREC and the FFT grid identical so the CHGCAR grids match:",
        "#   copy NGXF, NGYF, NGZF from the AB OUTCAR into all three INCARs.",
        "NSW = 0 ; IBRION = -1",
        "LCHARG = .TRUE.",
        "ISPIN = 1           ! or keep the spin setting of AB in all three",
        "# Then in Studio: Orbitals tab > Density difference > open AB, A and B CHGCARs.",
        "",
    ])
    files["INCAR.esp"] = "\n".join([
        "# Electrostatic potential on the density (VASP): add to the SCF INCAR.",
        "LVHAR = .TRUE.      ! LOCPOT = Hartree + ionic potential (no exchange-correlation)",
        "LCHARG = .TRUE.",
        "# Then open CHGCAR as the density and LOCPOT as the potential (eV).",
        "",
    ])
    notes = [
        "PARCHG is a density, not a signed orbital. For two-colour lobes use a molecular code (Gaussian or ORCA cube files).",
        "Bader needs the fine grid; check that the total electron count in ACF.dat matches NELECT.",
    ]
    return {"files": files, "notes": notes}
