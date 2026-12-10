# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Transition states: NEB/CI-NEB for VASP, TS searches and IRC for Gaussian and ORCA.

Three parts, each free of any web code so it can be tested on its own:

* **VASP NEB setup.** Takes the initial and final structures, lines the final
  one up with the initial one across periodic boundaries, interpolates the
  images (IDPP or linear), checks them (atom order, cell, close contacts,
  image spacing) and writes the ``00 .. NN`` folders with an INCAR for the
  VTST tools (``IBRION = 3``, ``POTIM = 0``, ``IOPT``, ``LCLIMB``).
* **VASP NEB results.** Reads the image folders (OUTCAR, CONTCAR) or a
  ``neb.dat`` from ``nebbarrier.pl`` and gives the energy profile with a cubic
  spline that uses the forces along the band, as ``nebspline.pl`` does, plus
  the forward and reverse barriers.
* **Molecular TS.** Writes Gaussian ``Opt=(TS|QST2|QST3)`` + ``Freq`` jobs
  followed by an ``IRC`` link, and ORCA ``OptTS`` or ``NEB-TS`` jobs with
  ``Freq`` and ``IRC``. Reads the outputs back: imaginary modes (with frames
  to animate them), the IRC profile and the NEB path summary.

Keywords follow the VTST tools documentation (theory.cm.utexas.edu/vtsttools),
the VASP wiki (NEB, IMAGES, SPRING), the Gaussian 16 manual (Opt, IRC) and the
ORCA 6.1 manual (NEB, IRC).
"""

from __future__ import annotations

import io
import math
import re
from dataclasses import asdict, dataclass, field

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, chemical_symbols, covalent_radii

HARTREE_EV = 27.211386245988
HARTREE_KCAL = 627.509474
HARTREE_KJ = 2625.499639
EV_KCAL = HARTREE_KCAL / HARTREE_EV
EV_KJ = HARTREE_KJ / HARTREE_EV

FUNCTIONALS = ["B3LYP", "PBE0", "M06-2X", "wB97X-D", "TPSSh", "PBE", "BP86", "r2SCAN-3c", "PBEh-3c"]
BASES = ["def2-SVP", "def2-TZVP", "6-31G(d)", "6-31+G(d,p)", "6-311+G(d,p)", "cc-pVDZ", "cc-pVTZ"]
SOLVENTS = ["", "water", "acetonitrile", "methanol", "ethanol", "dmso", "thf", "dichloromethane", "toluene", "chloroform"]
#: VTST optimizers (IOPT) offered for NEB. IBRION = 3 and POTIM = 0 switch VASP's own off.
IOPT = {1: "LBFGS", 2: "CG", 3: "Quick-Min", 7: "FIRE"}
#: Functionals that carry their own basis and dispersion (ORCA composite methods).
COMPOSITE = {"r2SCAN-3c", "PBEh-3c"}


# =============================================================================
# shared helpers
# =============================================================================

def xyz_block(symbols, positions, comment="") -> str:
    lines = [str(len(symbols)), comment.replace("\n", " ")]
    for s, p in zip(symbols, positions):
        lines.append(f"{s:<3s}{p[0]:14.8f}{p[1]:14.8f}{p[2]:14.8f}")
    return "\n".join(lines) + "\n"


def multi_xyz(frames, symbols, comments=None) -> str:
    comments = comments or [""] * len(frames)
    return "".join(xyz_block(symbols, f, c) for f, c in zip(frames, comments))


def _safe(name: str, default="ts") -> str:
    out = re.sub(r"[^A-Za-z0-9_.-]", "_", name or "").strip("._")[:40]
    return out or default


def _mic_vectors(d: np.ndarray, cell: np.ndarray, pbc) -> np.ndarray:
    """Shortest periodic images of the vectors ``d`` (N x 3)."""
    pbc = np.broadcast_to(np.asarray(pbc, bool), (3,))
    if not pbc.any() or abs(np.linalg.det(cell)) < 1e-8:
        return d
    frac = np.linalg.solve(cell.T, d.T).T
    frac[:, pbc] -= np.round(frac[:, pbc])
    return frac @ cell


def _min_contacts(atoms: Atoms, factor: float = 0.6, limit: int = 5):
    """Pairs closer than ``factor`` x the sum of covalent radii (and the shortest pair)."""
    from ase.neighborlist import neighbor_list

    n = len(atoms)
    if n < 2:
        return None, []
    a = atoms
    if a.pbc.any() and a.cell.rank < 3:
        a = atoms.copy()
        a.pbc = False
    i, j, d = neighbor_list("ijd", a, 3.0)
    keep = i < j
    i, j, d = i[keep], j[keep], d[keep]
    if not len(d):
        return None, []
    k = int(np.argmin(d))
    shortest = (int(i[k]), int(j[k]), float(d[k]))
    rsum = covalent_radii[a.numbers[i]] + covalent_radii[a.numbers[j]]
    bad = np.where(d < factor * rsum)[0]
    bad = bad[np.argsort(d[bad])][:limit]
    sym = a.get_chemical_symbols()
    return shortest, [
        {"i": int(i[b]), "j": int(j[b]), "pair": f"{sym[i[b]]}{i[b] + 1}–{sym[j[b]]}{j[b] + 1}",
         "d": round(float(d[b]), 3), "min_ok": round(float(factor * rsum[b]), 3)}
        for b in bad
    ]


# =============================================================================
# VASP NEB / CI-NEB setup
# =============================================================================

@dataclass
class NebSettings:
    name: str = "neb"
    images: int = 5
    climb: bool = True
    spring: float = -5.0
    iopt: int = 3
    interpolation: str = "idpp"       # idpp | linear
    encut: float = 450.0
    ediff: float = 1e-6
    ediffg: float = -0.05
    nsw: int = 300
    ispin: int = 1
    ismear: int = 0
    sigma: float = 0.05
    gga: str = "PE"
    ivdw: int = 12                    # 12 = D3(BJ); 0 = none
    kpoints: str = "1 1 1"
    nprocs_per_image: int = 16

    @classmethod
    def from_dict(cls, d: dict) -> "NebSettings":
        keys = cls.__dataclass_fields__
        s = cls(**{k: v for k, v in (d or {}).items() if k in keys and v not in (None, "")})
        s.images = int(s.images)
        if not 1 <= s.images <= 32:
            raise ValueError("Use between 1 and 32 intermediate images")
        s.iopt = int(s.iopt)
        if s.iopt not in IOPT:
            raise ValueError(f"IOPT must be one of {sorted(IOPT)}")
        if s.interpolation not in ("idpp", "linear"):
            raise ValueError("Interpolation must be idpp or linear")
        kp = s.kpoints.split()
        if len(kp) != 3 or not all(x.isdigit() and int(x) > 0 for x in kp):
            raise ValueError("k-points must be three positive whole numbers, e.g. 3 3 1")
        s.name = _safe(s.name, "neb")
        return s


def align_final(initial: Atoms, final: Atoms) -> tuple[Atoms, list[int]]:
    """Move atoms of ``final`` to the periodic image closest to ``initial``.

    Without this an atom that crossed a cell face between the two relaxations
    is pulled straight through the cell by the interpolation.
    Returns the shifted copy and the atoms that were moved.
    """
    out = final.copy()
    if not initial.pbc.any():
        return out, []
    d = final.positions - initial.positions
    dm = _mic_vectors(d, np.asarray(initial.cell), initial.pbc)
    moved = np.where(np.linalg.norm(d - dm, axis=1) > 1e-6)[0]
    out.positions = initial.positions + dm
    return out, [int(k) for k in moved]


def check_endpoints(initial: Atoms, final: Atoms) -> list[str]:
    """Hard errors that make an NEB impossible."""
    errs = []
    if len(initial) != len(final):
        errs.append(f"The initial structure has {len(initial)} atoms and the final one {len(final)}. They must be the same atoms.")
        return errs
    si, sf = initial.get_chemical_symbols(), final.get_chemical_symbols()
    diff = [k for k in range(len(si)) if si[k] != sf[k]]
    if diff:
        k = diff[0]
        errs.append(f"The atoms are in a different order: atom {k + 1} is {si[k]} in the initial structure and {sf[k]} in the final one "
                    f"({len(diff)} atoms differ). Write both structures with the same atom order.")
    if bool(initial.pbc.any()) != bool(final.pbc.any()):
        errs.append("One structure is periodic and the other is not.")
    return errs


def interpolate(initial: Atoms, final: Atoms, n: int, method: str = "idpp") -> list[Atoms]:
    """``n`` intermediate images between the end points (end points included)."""
    images = [initial.copy() for _ in range(n + 1)] + [final.copy()]
    if initial.constraints:
        for im in images:
            im.set_constraint(initial.constraints)
    from ase.mep import NEB

    neb = NEB(images, method="improvedtangent")
    try:
        neb.interpolate(method=method, mic=bool(initial.pbc.any()))
    except Exception:
        if method == "linear":
            raise
        neb.interpolate(method="linear", mic=bool(initial.pbc.any()))
        images[0].info["idpp_failed"] = True
    return images


def image_report(images: list[Atoms]) -> dict:
    """The checks shown before an NEB is written."""
    first = images[0]
    cell, pbc = np.asarray(first.cell), first.pbc
    steps, rows = [], []
    for k, im in enumerate(images):
        shortest, bad = _min_contacts(im)
        step = None
        if k:
            d = _mic_vectors(im.positions - images[k - 1].positions, cell, pbc)
            step = float(np.sqrt((d ** 2).sum()))
            steps.append(step)
        rows.append({
            "image": f"{k:02d}", "step": None if step is None else round(step, 3),
            "shortest": None if shortest is None else round(shortest[2], 3),
            "shortest_pair": None if shortest is None else f"{im.get_chemical_symbols()[shortest[0]]}{shortest[0] + 1}–{im.get_chemical_symbols()[shortest[1]]}{shortest[1] + 1}",
            "clashes": bad,
        })
    d_all = _mic_vectors(images[-1].positions - first.positions, cell, pbc)
    per_atom = np.linalg.norm(d_all, axis=1)
    order = np.argsort(per_atom)[::-1][:5]
    sym = first.get_chemical_symbols()
    total = float(np.sqrt((d_all ** 2).sum()))
    return {
        "rows": rows,
        "path_length": round(total, 3),
        "mean_step": round(float(np.mean(steps)), 3) if steps else None,
        "max_step": round(float(np.max(steps)), 3) if steps else None,
        "movers": [{"atom": f"{sym[k]}{k + 1}", "d": round(float(per_atom[k]), 3)} for k in order if per_atom[k] > 0.05],
        "suggested_images": max(1, int(math.ceil(total / 0.8)) - 1) if total > 0 else 1,
    }


def neb_warnings(initial: Atoms, final: Atoms, report: dict, moved: list[int], s: NebSettings) -> list[str]:
    w = []
    if initial.pbc.any():
        if not np.allclose(np.asarray(initial.cell), np.asarray(final.cell), atol=1e-3):
            w.append("The cells of the initial and final structures differ. A standard NEB keeps the cell fixed (the initial cell is used); relax both end points in the same cell.")
    if moved:
        w.append(f"{len(moved)} atom(s) crossed a cell face between the end points; they were moved to the nearest image of the initial position so they do not travel through the cell.")
    if report["path_length"] < 0.05:
        w.append("The end points are almost identical; there is no path to follow.")
    if report["max_step"] and report["max_step"] > 1.0:
        w.append(f"The largest step between neighbouring images is {report['max_step']:.2f} Å. Consider about {report['suggested_images']} images (≈0.8 Å apart).")
    clash = [r for r in report["rows"] if r["clashes"]]
    if clash:
        w.append("Atoms come too close in image(s) " + ", ".join(r["image"] for r in clash) + ". Try IDPP interpolation, more images, or move the clashing atoms (VTST nebavoid.pl).")
    if not s.climb:
        w.append("Climbing image is off: the highest image will lie near, not on, the saddle point. Turn LCLIMB on for the barrier.")
    if initial.info.get("idpp_failed"):
        w.append("IDPP interpolation failed, the images were interpolated linearly.")
    return w


def write_poscar(atoms: Atoms, comment: str) -> str:
    """POSCAR text in the element order of the first structure (same for every image)."""
    from ase.io import write

    buf = io.StringIO()
    a = atoms.copy()
    a.info.pop("idpp_failed", None)
    if not a.pbc.any() or a.cell.rank < 3:
        raise ValueError("VASP needs a periodic cell. Put the molecule in a box first (Structure > Cell).")
    write(buf, a, format="vasp", direct=True, sort=False, vasp5=True)
    text = buf.getvalue()
    return comment.replace("\n", " ") + "\n" + text.split("\n", 1)[1]


def neb_incar(s: NebSettings) -> str:
    lines = [
        f"SYSTEM = {s.name} {'CI-NEB' if s.climb else 'NEB'}",
        "",
        "# electronic",
        "PREC = Accurate",
        f"ENCUT = {s.encut:g}",
        f"EDIFF = {s.ediff:.0E}".replace("E-0", "E-"),
        f"ISMEAR = {s.ismear}",
        f"SIGMA = {s.sigma:g}",
        f"ISPIN = {s.ispin}",
        f"GGA = {s.gga}",
        "LREAL = Auto",
        "ALGO = Fast",
        "NELM = 200",
    ]
    if s.ivdw:
        lines.append(f"IVDW = {s.ivdw}")
    lines += [
        "",
        "# nudged elastic band (VTST)",
        "ICHAIN = 0",
        f"IMAGES = {s.images}",
        f"SPRING = {s.spring:g}",
        f"LCLIMB = {'.TRUE.' if s.climb else '.FALSE.'}",
        "",
        "# VTST optimizer: IBRION = 3 and POTIM = 0 switch VASP's own optimizer off",
        "IBRION = 3",
        "POTIM = 0",
        f"IOPT = {s.iopt}    # {IOPT[s.iopt]}",
        f"EDIFFG = {s.ediffg:g}",
        f"NSW = {s.nsw}",
        "",
        "# output",
        "LWAVE = .FALSE.",
        "LCHARG = .FALSE.",
    ]
    return "\n".join(lines) + "\n"


def neb_job(s: NebSettings) -> str:
    n = s.nprocs_per_image * s.images
    return f"""#!/bin/bash
# {s.name}: {'CI-NEB' if s.climb else 'NEB'} with {s.images} images.
# Run from this folder (the one holding INCAR, KPOINTS, POTCAR and 00 .. {s.images + 1:02d}).
# VASP must be compiled with the VTST code. The number of cores must be a
# multiple of IMAGES; here {s.nprocs_per_image} per image.
#SBATCH --job-name={s.name}
#SBATCH --ntasks={n}
#SBATCH --time=48:00:00

mpirun -np {n} vasp_std > vasp.out

# Afterwards (VTST scripts): nebresults.pl   or load this folder in
# Reticore Studio > TS > NEB results. Copy the end-point OUTCARs into 00 and {s.images + 1:02d}
# first, so the energies of the end points are known.
"""


def neb_readme(s: NebSettings, order: list[str], warnings: list[str]) -> str:
    last = s.images + 1
    w = "\n".join(f"- {x}" for x in warnings) or "- none"
    return f"""# {s.name}: {'climbing-image ' if s.climb else ''}nudged elastic band for VASP

Folders 00 and {last:02d} hold the relaxed end points; 01 .. {last - 1:02d} hold the
{s.interpolation.upper()}-interpolated images. INCAR and KPOINTS are shared.

Before running:

1. Add a POTCAR with the elements in this order: {' '.join(order)}
   (e.g. `cat .../{order[0]}/POTCAR ... > POTCAR`).
2. Copy the OUTCAR of each end-point relaxation into 00/ and {last:02d}/.
   VASP does not compute the end points; the scripts and the Studio read
   their energies from there.
3. Check the INCAR (ENCUT, ISPIN, MAGMOM, IVDW) matches the end-point runs.
   The energies are only comparable with identical settings.

Settings: IMAGES = {s.images}, SPRING = {s.spring:g}, LCLIMB = {'.TRUE.' if s.climb else '.FALSE.'},
IBRION = 3, POTIM = 0, IOPT = {s.iopt} ({IOPT[s.iopt]}), EDIFFG = {s.ediffg:g}.
A common route is a few hundred steps of Quick-Min or FIRE without the
climbing image, then a restart (CONTCAR -> POSCAR in each image) with
LCLIMB = .TRUE. and LBFGS.

Checks found:
{w}

References: VTST tools, https://theory.cm.utexas.edu/vtsttools/neb ;
G. Henkelman, B. P. Uberuaga, H. Jónsson, J. Chem. Phys. 113, 9901 (2000);
S. Smidstrup et al., J. Chem. Phys. 140, 214106 (2014) (IDPP).
"""


def neb_setup(initial: Atoms, final: Atoms, s: NebSettings) -> dict:
    errs = check_endpoints(initial, final)
    if errs:
        raise ValueError(" ".join(errs))
    if not initial.pbc.any():
        raise ValueError("The VASP NEB needs periodic structures. For a molecule use the Gaussian or ORCA TS search below.")
    final_al, moved = align_final(initial, final)
    final_al.cell = initial.cell
    images = interpolate(initial, final_al, s.images, s.interpolation)
    report = image_report(images)
    warns = neb_warnings(initial, final, report, moved, s)
    # one element order for every POSCAR: the order the atoms already have
    order = []
    for sym in initial.get_chemical_symbols():
        if not order or order[-1] != sym:
            order.append(sym)
    files = {}
    for k, im in enumerate(images):
        files[f"{k:02d}/POSCAR"] = write_poscar(im, f"{s.name} image {k:02d}")
    files["INCAR"] = neb_incar(s)
    files["KPOINTS"] = f"Gamma-centred\n0\nGamma\n{s.kpoints}\n0 0 0\n"
    files["run_neb.sh"] = neb_job(s)
    files["README.md"] = neb_readme(s, order, warns)
    sym = initial.get_chemical_symbols()
    return {
        "files": files,
        "report": report,
        "warnings": warns,
        "potcar_order": order,
        "movie": multi_xyz([im.positions for im in images], sym, [f"image {k:02d}" for k in range(len(images))]),
        "cell": np.asarray(initial.cell).round(6).tolist(),
    }


# =============================================================================
# VASP NEB results
# =============================================================================

_E_SIGMA0 = re.compile(r"energy\(sigma->0\)\s*=\s*(-?\d+\.\d+)")
_TOTEN = re.compile(r"free\s+energy\s+TOTEN\s*=\s*(-?\d+\.\d+)")
_TANGENT = re.compile(r"projections on to tangent \(spring, REAL\)\s*:?\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)")
_NEBDIST = re.compile(r"NEB: distance to prev, next image, angle between\s*:?\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)")
_FMAX = re.compile(r"FORCES: max atom, RMS\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)")


def read_outcar_neb(text: str) -> dict:
    """Last energy, force along the band and largest atomic force of one image."""
    e = _E_SIGMA0.findall(text) or _TOTEN.findall(text)
    t = _TANGENT.findall(text)
    d = _NEBDIST.findall(text)
    f = _FMAX.findall(text)
    return {
        "energy": float(e[-1]) if e else None,
        "tangent_force": float(t[-1][1]) if t else None,
        "dist_prev": float(d[-1][0]) if d else None,
        "dist_next": float(d[-1][1]) if d else None,
        "fmax": float(f[-1][0]) if f else None,
        "steps": len(e),
    }


def read_neb_dat(text: str) -> dict:
    """``neb.dat`` from nebbarrier.pl: image, distance, energy, force, image."""
    rows = []
    for line in text.splitlines():
        p = line.split()
        if len(p) < 4:
            continue
        try:
            rows.append([float(x) for x in p[:4]])
        except ValueError:
            continue
    if len(rows) < 2:
        raise ValueError("neb.dat needs at least two rows: image, distance, energy, force")
    a = np.array(rows)
    return {"s": a[:, 1].tolist(), "energy": a[:, 2].tolist(), "force": a[:, 3].tolist(),
            "labels": [f"{int(x):02d}" for x in a[:, 0]], "source": "neb.dat"}


def _read_poscar_text(text: str) -> Atoms | None:
    from ase.io import read

    try:
        return read(io.StringIO(text), format="vasp")
    except Exception:
        return None


def read_neb_files(files: dict[str, str], endpoint_energies: dict | None = None) -> dict:
    """Profile from a NEB run folder: ``{"00/OUTCAR": text, "01/CONTCAR": text, ...}``.

    Paths may carry a leading folder (``myrun/03/OUTCAR``). ``endpoint_energies``
    fills in end points that have no OUTCAR: ``{"first": E, "last": E}`` in eV.
    """
    for name, text in files.items():
        if name.rsplit("/", 1)[-1].lower() == "neb.dat":
            return read_neb_dat(text)
    img: dict[int, dict] = {}
    for name, text in files.items():
        parts = [p for p in name.replace("\\", "/").split("/") if p]
        if len(parts) < 2 or not re.fullmatch(r"\d{2,3}", parts[-2]):
            continue
        k, kind = int(parts[-2]), parts[-1].upper()
        slot = img.setdefault(k, {})
        if kind.startswith("OUTCAR"):
            slot.update(read_outcar_neb(text))
        elif kind in ("CONTCAR", "POSCAR"):
            at = _read_poscar_text(text)
            if at is not None and (kind == "CONTCAR" or "atoms" not in slot):
                slot["atoms"] = at
    if len(img) < 3:
        raise ValueError("Found fewer than three image folders (00, 01, 02, …). Open the whole NEB folder, a .zip of it, or neb.dat.")
    keys = sorted(img)
    if keys != list(range(keys[0], keys[0] + len(keys))):
        raise ValueError(f"Image folders are not consecutive: {', '.join(f'{k:02d}' for k in keys)}")
    endpoint_energies = endpoint_energies or {}
    first, last = keys[0], keys[-1]
    for k, which in ((first, "first"), (last, "last")):
        if endpoint_energies.get(which) not in (None, ""):
            img[k]["energy"] = float(endpoint_energies[which])
    missing = [f"{k:02d}" for k in keys if img[k].get("energy") is None]
    if missing:
        ends = [m for m in missing if int(m) in (first, last)]
        if ends and len(ends) == len(missing):
            raise ValueError(f"No energy for end point(s) {', '.join(ends)}. Copy the end-point OUTCARs into those folders, or type their energies.")
        raise ValueError(f"No OUTCAR energy for image(s) {', '.join(missing)}")
    # distances along the band, from the structures when every image has one
    s = [0.0]
    unit = "Å"
    atoms = [img[k].get("atoms") for k in keys]
    movie = None
    if all(a is not None for a in atoms):
        cell, pbc = np.asarray(atoms[0].cell), atoms[0].pbc
        frames = [atoms[0].positions]
        for a, b in zip(atoms, atoms[1:]):
            d = _mic_vectors(b.positions - a.positions, cell, pbc)
            s.append(s[-1] + float(np.sqrt((d ** 2).sum())))
            frames.append(frames[-1] + d)  # unwrapped, so the movie is smooth
        movie = multi_xyz(frames, atoms[0].get_chemical_symbols(), [f"image {k:02d} E = {img[k]['energy']:.6f} eV" for k in keys])
    elif all(img[k].get("dist_prev") is not None for k in keys[1:-1]):
        # OUTCARs only: VTST prints the distance to the previous image
        for k in keys[1:-1]:
            s.append(s[-1] + img[k]["dist_prev"])
        last_step = img[keys[-2]].get("dist_next") or img[keys[-2]]["dist_prev"]
        s.append(s[-1] + last_step)
    else:
        s = [float(i) for i in range(len(keys))]
        unit = "image"
    force = [img[k].get("tangent_force") or 0.0 for k in keys]
    force[0] = force[-1] = 0.0
    return {
        "s": s, "energy": [img[k]["energy"] for k in keys], "force": force,
        "labels": [f"{k:02d}" for k in keys], "fmax": [img[k].get("fmax") for k in keys],
        "steps": [img[k].get("steps", 0) for k in keys], "movie": movie,
        "distance_unit": unit,
        "source": "folder",
    }


def hermite_spline(s, e, dEds, n_per=40):
    """Cubic Hermite curve through (s, e) with slopes dE/ds = -F, as nebspline.pl."""
    xs, ys = [], []
    for k in range(len(s) - 1):
        h = s[k + 1] - s[k]
        if h <= 0:
            continue
        for t in np.linspace(0, 1, n_per, endpoint=False):
            h00, h10 = 2 * t ** 3 - 3 * t ** 2 + 1, t ** 3 - 2 * t ** 2 + t
            h01, h11 = -2 * t ** 3 + 3 * t ** 2, t ** 3 - t ** 2
            xs.append(s[k] + t * h)
            ys.append(h00 * e[k] + h10 * h * dEds[k] + h01 * e[k + 1] + h11 * h * dEds[k + 1])
    xs.append(s[-1])
    ys.append(e[-1])
    return np.array(xs), np.array(ys)


def neb_profile(data: dict) -> dict:
    """Barriers and curves from ``read_neb_files`` / ``read_neb_dat`` output."""
    s = np.asarray(data["s"], float)
    e_abs = np.asarray(data["energy"], float)
    e = e_abs - e_abs[0]
    f = np.asarray(data.get("force") or np.zeros_like(e), float)
    if data.get("distance_unit", "Å") != "image" and np.any(f != 0):
        slopes = -f          # F is the force along the band, so dE/ds = -F (as nebspline.pl)
    else:
        slopes = np.gradient(e, s) if len(e) > 2 else np.zeros_like(e)
    xs, ys = hermite_spline(s.tolist(), e.tolist(), slopes.tolist())
    k_top = int(np.argmax(e))
    k_spl = int(np.argmax(ys))
    top = max(float(ys[k_spl]), float(e[k_top]))
    out = {
        "points": [{"label": lab, "s": round(float(x), 4), "E": round(float(y), 5), "E_abs": float(a),
                    "F": round(float(ff), 4), "fmax": (data.get("fmax") or [None] * len(e))[i]}
                   for i, (lab, x, y, a, ff) in enumerate(zip(data["labels"], s, e, e_abs, f))],
        "spline": {"x": np.round(xs, 4).tolist(), "y": np.round(ys, 5).tolist()},
        "barrier_forward": round(top - float(e[0]), 4),
        "barrier_reverse": round(top - float(e[-1]), 4),
        "reaction_energy": round(float(e[-1] - e[0]), 4),
        "highest_image": data["labels"][k_top],
        "highest_image_energy": round(float(e[k_top]), 4),
        "spline_max_s": round(float(xs[k_spl]), 4),
        "spline_max_E": round(float(ys[k_spl]), 4),
        "units": {"energy": "eV", "distance": data.get("distance_unit", "Å")},
        "interior_minima": [data["labels"][k] for k in range(1, len(e) - 1) if e[k] < e[k - 1] and e[k] < e[k + 1]],
        "movie": data.get("movie"),
        "source": data.get("source"),
    }
    out["kcal"] = {"forward": round(out["barrier_forward"] * EV_KCAL, 2), "reverse": round(out["barrier_reverse"] * EV_KCAL, 2), "reaction": round(out["reaction_energy"] * EV_KCAL, 2)}
    out["kj"] = {"forward": round(out["barrier_forward"] * EV_KJ, 1), "reverse": round(out["barrier_reverse"] * EV_KJ, 1), "reaction": round(out["reaction_energy"] * EV_KJ, 1)}
    out["neb_dat"] = "".join(f"{i:4d} {p['s']:12.6f} {p['E']:12.6f} {p['F']:12.6f} {i:4d}\n" for i, p in enumerate(out["points"]))
    out["spline_dat"] = "".join(f"{x:12.6f} {y:12.6f}\n" for x, y in zip(out["spline"]["x"], out["spline"]["y"]))
    notes = []
    if out["interior_minima"]:
        notes.append(f"Image(s) {', '.join(out['interior_minima'])} lie in a local minimum: the path has an intermediate. Split it into two NEBs.")
    if data["labels"][k_top] in (data["labels"][0], data["labels"][-1]):
        notes.append("The highest point is an end point: there is no barrier on this path (or the end points are not relaxed).")
    fm = [x for x in (data.get("fmax") or [])[1:-1] if x is not None]
    if fm and max(fm) > 0.1:
        notes.append(f"The largest atomic force on an image is {max(fm):.3f} eV/Å; the band may not be converged.")
    out["notes"] = notes
    return out


# =============================================================================
# Gaussian / ORCA TS inputs
# =============================================================================

@dataclass
class TsSettings:
    name: str = "ts"
    program: str = "gaussian"         # gaussian | orca
    mode: str = "ts"                  # gaussian: ts | qst2 | qst3 ; orca: optts | nebts
    functional: str = "B3LYP"
    basis: str = "def2-SVP"
    dispersion: bool = True
    solvent: str = ""
    charge: int = 0
    multiplicity: int = 1
    irc: bool = True
    irc_points: int = 30              # Gaussian MaxPoints / ORCA MaxIter
    irc_step: int = 10                # Gaussian StepSize, 0.01 bohr
    irc_lqa: bool = False
    recalc_hess: int = 5              # ORCA Recalc_Hess / Gaussian RecalcFC
    neb_images: int = 8
    preopt: bool = False
    nprocs: int = 8
    mem_gb: int = 16
    maxcore: int = 2000

    @classmethod
    def from_dict(cls, d: dict) -> "TsSettings":
        keys = cls.__dataclass_fields__
        s = cls(**{k: v for k, v in (d or {}).items() if k in keys and v is not None})
        s.program = s.program.lower()
        s.mode = s.mode.lower()
        modes = {"gaussian": ("ts", "qst2", "qst3"), "orca": ("optts", "nebts")}
        if s.program not in modes:
            raise ValueError("Program must be gaussian or orca")
        if s.mode not in modes[s.program]:
            raise ValueError(f"For {s.program} the TS search is one of: {', '.join(modes[s.program])}")
        for k in ("charge", "multiplicity", "irc_points", "irc_step", "recalc_hess", "neb_images", "nprocs", "mem_gb", "maxcore"):
            setattr(s, k, int(getattr(s, k)))
        if s.multiplicity < 1:
            raise ValueError("Multiplicity must be 1 or more")
        s.name = _safe(s.name)
        return s

    def needs(self) -> list[str]:
        return {"ts": ["guess"], "qst2": ["reactant", "product"], "qst3": ["reactant", "product", "guess"],
                "optts": ["guess"], "nebts": ["reactant", "product"]}[self.mode]


#: Gaussian spells the Karlsruhe basis sets without the hyphen.
G_BASIS = {"def2-SVP": "Def2SVP", "def2-TZVP": "Def2TZVP"}
#: Functionals with no Becke-Johnson damping parameters: zero-damping D3 instead.
D3_ZERO = {"M06-2X"}


def _g_route(s: TsSettings) -> str:
    if s.functional in COMPOSITE:
        raise ValueError(f"{s.functional} is an ORCA composite method; choose another functional for Gaussian")
    level = f"{s.functional}/{G_BASIS.get(s.basis, s.basis)}"
    extra = []
    if s.dispersion and s.functional not in ("wB97X-D",):
        extra.append("EmpiricalDispersion=" + ("GD3" if s.functional in D3_ZERO else "GD3BJ"))
    if s.solvent:
        extra.append(f"SCRF=(PCM,Solvent={s.solvent})")
    return " ".join([level, *extra])


def _g_geom(symbols, positions) -> str:
    return "".join(f" {sy:<3s}{p[0]:14.8f}{p[1]:14.8f}{p[2]:14.8f}\n" for sy, p in zip(symbols, positions))


def gaussian_ts_input(s: TsSettings, mols: dict) -> str:
    """One .gjf: TS search + Freq, then (Link1) IRC from the checkpoint force constants."""
    route = _g_route(s)
    head = f"%nprocshared={s.nprocs}\n%mem={s.mem_gb}GB\n%chk={s.name}.chk\n"
    cm = f"{s.charge} {s.multiplicity}\n"
    if s.mode == "ts":
        opt = f"Opt=(TS,CalcFC,NoEigenTest{f',RecalcFC={s.recalc_hess}' if s.recalc_hess else ''},MaxCycles=100)"
        body = f"{s.name} TS search from a guess\n\n{cm}{_g_geom(*mols['guess'])}\n"
    else:
        opt = f"Opt=({s.mode.upper()},CalcFC,MaxCycles=100)"
        body = f"{s.name} reactant\n\n{cm}{_g_geom(*mols['reactant'])}\n{s.name} product\n\n{cm}{_g_geom(*mols['product'])}\n"
        if s.mode == "qst3":
            body += f"{s.name} TS guess\n\n{cm}{_g_geom(*mols['guess'])}\n"
    text = f"{head}#p {route} {opt} Freq\n\n{body}"
    if s.irc:
        alg = ",LQA" if s.irc_lqa else ""
        text += (f"--Link1--\n{head}#p {route} IRC=(RCFC,MaxPoints={s.irc_points},StepSize={s.irc_step}{alg}) "
                 f"Geom=AllCheck Guess=Read\n\n")
    return text


def _orca_level(s: TsSettings) -> str:
    if s.functional in COMPOSITE:
        kw = [s.functional]
    else:
        f = {"wB97X-D": "wB97X-D3"}.get(s.functional, s.functional)
        kw = [f, s.basis]
        if s.dispersion and f not in ("wB97X-D3",):
            kw.append("D3ZERO" if f in D3_ZERO else "D3BJ")
        if s.basis.startswith("def2"):
            kw.append("def2/J")
            kw.append("RIJCOSX")
    if s.solvent:
        kw.append(f"CPCM({s.solvent})")
    return " ".join(kw)


def orca_ts_input(s: TsSettings) -> str:
    jobs = ["OptTS" if s.mode == "optts" else "NEB-TS", "Freq"]
    if s.irc:
        jobs.append("IRC")
    lines = [f"# {s.name}: {'TS optimisation from a guess' if s.mode == 'optts' else 'NEB-TS from reactant and product'}" + (", then IRC" if s.irc else ""),
             f"! {_orca_level(s)} {' '.join(jobs)} TightSCF",
             "", f"%pal nprocs {s.nprocs} end", f"%maxcore {s.maxcore}", ""]
    if s.mode == "optts":
        lines += ["%geom", "  Calc_Hess true", f"  Recalc_Hess {s.recalc_hess}" if s.recalc_hess else "  Recalc_Hess 0", "  MaxIter 100", "end", ""]
    else:
        lines += ["%neb", '  NEB_End_XYZFile "product.xyz"', f"  NImages {s.neb_images}", f"  PreOpt {'true' if s.preopt else 'false'}"]
        if s.__dict__.get("_has_guess"):
            lines.append('  NEB_TS_XYZFile "ts_guess.xyz"')
        lines += ["end", ""]
    if s.irc:
        lines += ["%irc", f"  MaxIter {s.irc_points}", "  Direction both", "end", ""]
    start = "ts_guess.xyz" if s.mode == "optts" else "reactant.xyz"
    lines.append(f"* xyzfile {s.charge} {s.multiplicity} {start}")
    return "\n".join(lines) + "\n"


def ts_inputs(s: TsSettings, mols: dict) -> dict:
    """mols: role -> (symbols, positions). Returns the files of the job folder."""
    need = s.needs()
    missing = [r for r in need if r not in mols]
    if missing:
        raise ValueError(f"This TS search needs the {', '.join(missing)} structure" + ("s" if len(missing) > 1 else ""))
    ref = mols[need[0]][0]
    for r in need[1:] + [x for x in mols if x not in need]:
        if list(mols[r][0]) != list(ref):
            raise ValueError(f"The {r} structure has different atoms or a different atom order from the {need[0]}. "
                             "QST2/QST3 and NEB need the same atoms in the same order.")
    nel = sum(atomic_numbers[x] for x in ref) - s.charge
    if (nel + s.multiplicity - 1) % 2:
        raise ValueError(f"Charge {s.charge} and multiplicity {s.multiplicity} are impossible with {nel} electrons")
    files = {}
    if s.program == "gaussian":
        files[f"{s.name}.gjf"] = gaussian_ts_input(s, mols)
    else:
        s.__dict__["_has_guess"] = s.mode == "nebts" and "guess" in mols
        files[f"{s.name}.inp"] = orca_ts_input(s)
        for role, fname in (("guess", "ts_guess.xyz"), ("reactant", "reactant.xyz"), ("product", "product.xyz")):
            if role in mols and (role in need or s.__dict__["_has_guess"]):
                files[fname] = xyz_block(*mols[role], f"{s.name} {role}")
    files["README.md"] = ts_readme(s)
    return files


def ts_readme(s: TsSettings) -> str:
    if s.program == "gaussian":
        what = {
            "ts": "Opt=(TS,CalcFC,NoEigenTest): a Berny saddle-point search from your guess, with the exact Hessian at the start" + (f" and every {s.recalc_hess} steps (RecalcFC)" if s.recalc_hess else "") + ".",
            "qst2": "Opt=(QST2,CalcFC): the synchronous transit-guided quasi-Newton search from the reactant and product (same atom order).",
            "qst3": "Opt=(QST3,CalcFC): as QST2, with your TS guess as the third structure.",
        }[s.mode]
        run = f"g16 < {s.name}.gjf > {s.name}.log    (then formchk {s.name}.chk if you want the .fchk)"
        irc = (f"The second job (--Link1--) runs IRC=(RCFC,MaxPoints={s.irc_points},StepSize={s.irc_step}{',LQA' if s.irc_lqa else ''}) "
               "from the optimised TS, reading its force constants from the checkpoint, in both directions.") if s.irc else "No IRC was requested."
        ref = "Gaussian 16 manual: Opt (https://gaussian.com/opt/) and IRC (https://gaussian.com/irc/)."
    else:
        what = {
            "optts": "OptTS with the exact Hessian at the start (Calc_Hess true)" + (f", recomputed every {s.recalc_hess} steps (Recalc_Hess)" if s.recalc_hess else "") + ".",
            "nebts": f"NEB-TS: an IDPP path with {s.neb_images} images, a climbing-image NEB, then a TS optimisation from the climbing image.",
        }[s.mode]
        run = f"$(which orca) {s.name}.inp > {s.name}.out     (ORCA needs the full path when run in parallel)"
        irc = (f"Freq then IRC (MaxIter {s.irc_points}, both directions) follow in the same run; the IRC uses the Freq Hessian. "
               f"Trajectories: {s.name}_IRC_Full_trj.xyz, {s.name}_IRC_F.xyz, {s.name}_IRC_B.xyz.") if s.irc else "No IRC was requested."
        ref = "ORCA 6.1 manual: Nudged Elastic Band and Intrinsic Reaction Coordinate (https://www.faccts.de/docs/orca/6.1/manual/)."
    return f"""# {s.name}: transition-state search ({s.program.capitalize()})

{what}

Run: {run}

{irc}

Check the result in Reticore Studio > TS > Check a TS and IRC: there must be
exactly one imaginary frequency, it should move the atoms along the reaction,
and the two IRC ends should be the reactant and the product.

Reference: {ref}
"""


# =============================================================================
# Reading Gaussian and ORCA outputs
# =============================================================================

@dataclass
class TsResult:
    program: str
    symbols: list = field(default_factory=list)
    positions: list = field(default_factory=list)
    energy: float | None = None                 # Hartree
    frequencies: list = field(default_factory=list)
    modes: list = field(default_factory=list)   # N x 3 per mode, same order as frequencies
    converged: bool | None = None
    job: str = ""
    irc: dict | None = None
    neb: dict | None = None
    trajectory: dict | None = None

    def n_imag(self) -> int:
        return sum(1 for f in self.frequencies if f < 0)


def _floats(s):
    return [float(x) for x in s.split()]


def _g_orientation_blocks(lines):
    """(line index, kind, symbols, positions) of each orientation table."""
    out = []
    for k, line in enumerate(lines):
        if "Standard orientation:" in line or "Input orientation:" in line:
            kind = "standard" if "Standard" in line else "input"
            sym, pos = [], []
            j = k + 5
            while j < len(lines) and not lines[j].lstrip().startswith("----"):
                p = lines[j].split()
                if len(p) >= 6:
                    z = int(p[1])
                    sym.append(chemical_symbols[z] if z > 0 else "X")
                    pos.append([float(p[3]), float(p[4]), float(p[5])])
                j += 1
            out.append((k, kind, sym, pos))
    return out


def read_gaussian(text: str) -> TsResult:
    lines = text.splitlines()
    r = TsResult("gaussian")
    routes = re.findall(r"^\s*#[pPnNtT]?\s.*$", text, flags=re.M)
    r.job = " | ".join(x.strip() for x in routes[:2])
    blocks = _g_orientation_blocks(lines)
    hf = [k for k, line in enumerate(lines) if "Harmonic frequencies" in line]
    # geometry: the orientation the frequencies refer to, else the last one
    if hf and blocks:
        before = [b for b in blocks if b[0] < hf[-1]]
        std = [b for b in before if b[1] == "standard"]
        b = (std or before or blocks)[-1]
    elif blocks:
        b = blocks[-1]
    else:
        b = None
    if b:
        r.symbols, r.positions = b[2], b[3]
    # energy of the TS: the last SCF before the frequencies (IRC points follow them)
    cut = sum(len(x) + 1 for x in lines[:hf[-1]]) if hf else len(text)
    scf = re.findall(r"SCF Done:\s+E\([^)]*\)\s*=\s*(-?\d+\.\d+)", text[:cut]) or \
        re.findall(r"SCF Done:\s+E\([^)]*\)\s*=\s*(-?\d+\.\d+)", text)
    if scf:
        r.energy = float(scf[-1])
    if "Stationary point found" in text:
        r.converged = True
    elif "Optimization stopped" in text or "Number of steps exceeded" in text:
        r.converged = False
    if hf:
        n = len(r.symbols)
        k = hf[-1]
        freqs, modes = [], []
        while k < len(lines):
            line = lines[k]
            if line.lstrip().startswith("Frequencies --"):
                fs = _floats(line.split("--")[1])
                cols = [[] for _ in fs]
                j = k + 1
                while j < len(lines) and not lines[j].lstrip().startswith("Atom"):
                    j += 1
                j += 1
                for _ in range(n):
                    p = lines[j].split()
                    vals = [float(x) for x in p[2:]]
                    for c in range(len(fs)):
                        cols[c].append(vals[3 * c:3 * c + 3])
                    j += 1
                freqs += fs
                modes += cols
                k = j
                continue
            if "Thermochemistry" in line or "- Thermochemistry -" in line or line.strip().startswith("Normal termination"):
                break
            k += 1
        r.frequencies, r.modes = freqs, modes
    # IRC summary (Gaussian 09/16)
    m = list(re.finditer(r"Summary of reaction path following", text))
    if m:
        seg = text[m[-1].end():].splitlines()
        ref = re.findall(r"Energies reported relative to the TS energy of\s+(-?\d+\.\d+)", text)
        pts = []
        for line in seg[1:]:
            if "Total number of points" in line:
                break
            p = line.split()
            if len(p) == 3 and p[0].isdigit():
                try:
                    pts.append((int(p[0]), float(p[1]), float(p[2])))
                except ValueError:
                    pass
        if pts:
            e_ts = float(ref[-1]) if ref else None
            r.irc = {"x": [p[2] for p in pts], "dE": [p[1] for p in pts], "E_ts": e_ts, "x_unit": "amu½·bohr", "source": "Gaussian IRC summary"}
            # geometries of the IRC points: the last orientation printed before each converged point
            geos = _gaussian_irc_geometries(lines, blocks)
            if geos and len(geos) == len(pts):
                r.irc["frames"] = geos
    return r


def _gaussian_irc_geometries(lines, blocks):
    """Best effort: one geometry per IRC point, ordered as in the summary table."""
    marks = []
    for k, line in enumerate(lines):
        mm = re.search(r"Point Number:\s*(\d+)\s+Path Number:\s*(\d+)", line)
        if mm:
            marks.append((k, int(mm.group(1)), int(mm.group(2))))
    if not marks:
        return None
    pts = {}
    for k, num, path in marks:
        prev = [b for b in blocks if b[0] < k and b[1] == "input"] or [b for b in blocks if b[0] < k]
        if prev:
            pts[(path, num)] = prev[-1][3]
    paths = sorted({p for p, _ in pts})
    if not paths:
        return None
    # summary table: reverse path (path 2) from its far end to the TS, then path 1 outward
    ts = [b for b in blocks if b[0] < marks[0][0]]
    out = []
    if len(paths) > 1:
        out += [pts[(paths[1], n)] for n in sorted((n for p, n in pts if p == paths[1]), reverse=True)]
    if ts:
        out.append(ts[-1][3])
    out += [pts[(paths[0], n)] for n in sorted(n for p, n in pts if p == paths[0])]
    return out


def _orca_block(lines, start_pat):
    idx = [k for k, line in enumerate(lines) if start_pat in line]
    return idx


def read_orca(text: str) -> TsResult:
    lines = text.splitlines()
    r = TsResult("orca")
    km = re.findall(r"^\|\s*\d+>\s*!(.*)$", text, flags=re.M)
    r.job = " ".join(x.strip() for x in km)
    vf_line = next((k for k, line in enumerate(lines) if "VIBRATIONAL FREQUENCIES" in line), len(lines))
    geo_blocks = [k for k in _orca_block(lines, "CARTESIAN COORDINATES (ANGSTROEM)") if k < vf_line] or \
        _orca_block(lines, "CARTESIAN COORDINATES (ANGSTROEM)")
    for k in reversed(geo_blocks):
        sym, pos = [], []
        j = k + 2
        while j < len(lines) and lines[j].strip():
            p = lines[j].split()
            if len(p) == 4:
                sym.append(p[0])
                pos.append([float(x) for x in p[1:]])
            j += 1
        if sym:
            r.symbols, r.positions = sym, pos
            break
    vib = text.find("VIBRATIONAL FREQUENCIES")
    e = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text[:vib] if vib > 0 else text) or \
        re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    if e:
        r.energy = float(e[-1])
    if "THE OPTIMIZATION HAS CONVERGED" in text or "HURRAY" in text:
        r.converged = True
    elif "OptTS" in r.job or "NEB-TS" in r.job.upper() or "OPTTS" in r.job.upper():
        r.converged = False if "The optimization did not converge" in text else None
    vf = _orca_block(lines, "VIBRATIONAL FREQUENCIES")
    if vf:
        freqs = []
        j = vf[-1] + 1
        started = False
        while j < len(lines):
            mm = re.match(r"\s*(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1", lines[j])
            if mm:
                freqs.append(float(mm.group(2)))
                started = True
            elif started and not lines[j].strip():
                break
            j += 1
        nm = [k for k in _orca_block(lines, "NORMAL MODES") if k > vf[-1]]
        n3 = len(freqs)
        modes = np.zeros((n3, n3))
        if nm and n3:
            j = nm[0] + 1
            while j < len(lines) and not re.match(r"\s+\d+(\s+\d+)*\s*$", lines[j]):
                j += 1
            while j < len(lines):
                head = lines[j].split()
                if not head or not all(x.isdigit() for x in head):
                    break
                cols = [int(x) for x in head]
                for row in range(n3):
                    p = lines[j + 1 + row].split()
                    for c, v in zip(cols, p[1:]):
                        modes[row, c] = float(v)
                j += 1 + n3
                if cols[-1] >= n3 - 1:
                    break
        # drop the six (five) zero translations/rotations
        keep = [k for k, f in enumerate(freqs) if abs(f) > 1e-6]
        r.frequencies = [freqs[k] for k in keep]
        r.modes = [modes[:, k].reshape(-1, 3).tolist() for k in keep]
    # IRC
    m = _orca_block(lines, "IRC PATH SUMMARY")
    if m:
        pts, ts_i = [], None
        for line in lines[m[-1] + 1:]:
            p = line.split()
            if p and p[0].isdigit() and len(p) >= 5:
                try:
                    pts.append((int(p[0]), float(p[1]), float(p[2])))
                except ValueError:
                    continue
                if "<= TS" in line:
                    ts_i = len(pts) - 1
            elif pts and not line.strip():
                break
            elif pts and line.startswith("---"):
                break
        if pts:
            e_ts = pts[ts_i][1] if ts_i is not None else max(p[1] for p in pts)
            r.irc = {"x": [p[0] for p in pts], "dE": [p[1] - e_ts for p in pts], "E_ts": e_ts, "x_unit": "step",
                     "ts_index": ts_i, "source": "ORCA IRC PATH SUMMARY"}
    # NEB path summary (NEB, NEB-CI, NEB-TS)
    m = [k for k in _orca_block(lines, "PATH SUMMARY") if "IRC" not in lines[k]]
    if m:
        k0 = m[-1]
        dist = False
        rows, ts_row, ci = [], None, None
        for line in lines[k0 + 1:]:
            if "Dist." in line:
                dist = True
            p = line.split()
            if not p:
                if rows:
                    break
                continue
            if p[0].isdigit() or p[0] == "TS":
                try:
                    vals = [float(x) for x in p[1:6 if dist else 5]]
                except ValueError:
                    continue
                d, e = (vals[0], vals[1]) if dist else (None, vals[0])
                if p[0] == "TS":
                    ts_row = {"E": e, "dist": d}
                else:
                    rows.append({"image": int(p[0]), "E": e, "dist": d})
                    if "<= CI" in line:
                        ci = int(p[0])
            elif rows and line.startswith("---"):
                break
        if rows:
            r.neb = {"rows": rows, "ts": ts_row, "ci": ci, "has_dist": dist}
    return r


def read_xyz_trajectory(text: str) -> dict:
    """Multi-frame XYZ (ORCA *_trj.xyz, NEB movie.xyz). Energies are read from the comment lines when present."""
    lines = text.splitlines()
    frames, comments, energies, symbols = [], [], [], None
    k = 0
    while k < len(lines):
        if not lines[k].strip():
            k += 1
            continue
        try:
            n = int(lines[k].split()[0])
        except (ValueError, IndexError):
            raise ValueError("Not an XYZ file")
        com = lines[k + 1] if k + 1 < len(lines) else ""
        sym, pos = [], []
        for line in lines[k + 2:k + 2 + n]:
            p = line.split()
            sym.append(p[0])
            pos.append([float(x) for x in p[1:4]])
        if len(sym) != n:
            raise ValueError("Truncated XYZ frame")
        symbols = symbols or sym
        frames.append(pos)
        comments.append(com)
        mm = re.search(r"\bE(?:nergy)?\s*[=:]?\s*(-?\d+\.\d+)", com)
        energies.append(float(mm.group(1)) if mm else None)
        k += 2 + n
    if not frames:
        raise ValueError("No frames in this XYZ file")
    return {"symbols": symbols, "frames": frames, "comments": comments,
            "energies": energies if all(e is not None for e in energies) else None}


def mode_frames(positions, mode, amplitude=0.5, n=20) -> list:
    """Frames of one normal mode, scaled so the largest atomic swing is ``amplitude`` Å."""
    p = np.asarray(positions, float)
    v = np.asarray(mode, float).reshape(-1, 3)
    big = np.linalg.norm(v, axis=1).max()
    if big == 0:
        return [p.tolist()]
    v = v / big * amplitude
    return [(p + math.sin(2 * math.pi * k / n) * v).round(6).tolist() for k in range(n)]


def displaced(positions, mode, step=0.1):
    """Geometries pushed by ±``step`` Å (largest atom) along a mode: restart points off a saddle."""
    p = np.asarray(positions, float)
    v = np.asarray(mode, float).reshape(-1, 3)
    v = v / (np.linalg.norm(v, axis=1).max() or 1.0) * step
    return (p + v).round(6).tolist(), (p - v).round(6).tolist()


def irc_profile(irc: dict, unit_from="hartree") -> dict:
    """Barriers from an IRC: TS at 0, the lowest point on each side is the end."""
    x = list(irc["x"])
    dE = np.asarray(irc["dE"], float)
    ts = irc.get("ts_index")
    if ts is None:
        ts = int(np.argmax(dE))
    left, right = dE[:ts + 1], dE[ts:]
    fac = HARTREE_KCAL if unit_from == "hartree" else EV_KCAL
    out = {
        "x": x, "dE_kcal": (dE * fac).round(3).tolist(), "ts_index": ts, "x_unit": irc.get("x_unit"),
        "first_end_kcal": round(float(dE[0] * fac), 2), "last_end_kcal": round(float(dE[-1] * fac), 2),
        "barrier_from_first_kcal": round(float(-dE[0] * fac), 2), "barrier_from_last_kcal": round(float(-dE[-1] * fac), 2),
        "points": len(x), "both_sides": ts not in (0, len(x) - 1),
    }
    notes = []
    if not out["both_sides"]:
        notes.append("Only one direction of the IRC is in this file.")
    if len(left) > 1 and np.any(np.diff(left) < -1e-6):
        notes.append("The energy is not rising monotonically towards the TS on the first side; check the IRC steps.")
    if len(right) > 1 and np.any(np.diff(right) > 1e-6):
        notes.append("The energy is not falling monotonically after the TS on the second side; check the IRC steps.")
    out["notes"] = notes
    out["csv"] = "point,reaction_coordinate,dE_kcal_mol\n" + "".join(f"{i + 1},{xx},{e:.4f}\n" for i, (xx, e) in enumerate(zip(x, out["dE_kcal"])))
    return out


def verdict(r: TsResult) -> dict:
    """Is this a first-order saddle point?"""
    imag = [f for f in r.frequencies if f < 0]
    if not r.frequencies:
        return {"ok": None, "n_imag": 0, "text": "No frequencies in this file. Run Freq on the optimised TS to confirm it."}
    if len(imag) == 1:
        small = abs(imag[0]) < 50
        return {"ok": not small, "n_imag": 1,
                "text": f"One imaginary frequency ({imag[0]:.1f} cm⁻¹): a first-order saddle point." +
                        (" It is very small; make sure it is the reaction mode and not numerical noise (tighter grid / SCF)." if small else
                         " Animate it to check that it moves the atoms along the reaction, then follow it with the IRC.")}
    if not imag:
        return {"ok": False, "n_imag": 0, "text": "No imaginary frequency: this is a minimum, not a transition state."}
    return {"ok": False, "n_imag": len(imag),
            "text": f"{len(imag)} imaginary frequencies ({', '.join(f'{f:.1f}' for f in imag)} cm⁻¹): a higher-order saddle point. "
                    "Push the geometry along the extra mode(s) (Save displaced geometry) and optimise the TS again."}


def summarize(r: TsResult) -> dict:
    """JSON for the page."""
    out = {
        "program": r.program, "job": r.job, "energy": r.energy, "converged": r.converged,
        "symbols": r.symbols, "positions": r.positions,
        "frequencies": [round(f, 2) for f in r.frequencies],
        "modes": r.modes[:12],
        "verdict": verdict(r) if r.frequencies or r.job else None,
    }
    if r.irc:
        out["irc"] = irc_profile(r.irc)
        if r.irc.get("frames"):
            out["irc"]["movie"] = multi_xyz(r.irc["frames"], r.symbols or [], [f"IRC point {i + 1}" for i in range(len(r.irc["frames"]))])
    if r.neb:
        rows = r.neb["rows"]
        e0 = rows[0]["E"]
        out["neb"] = {
            "rows": [{**x, "dE_kcal": round((x["E"] - e0) * HARTREE_KCAL, 2)} for x in rows],
            "ts": None if not r.neb["ts"] else {**r.neb["ts"], "dE_kcal": round((r.neb["ts"]["E"] - e0) * HARTREE_KCAL, 2)},
            "ci": r.neb["ci"],
            # the optimised TS when NEB-TS found one, else the highest image
            "barrier_kcal": round(((r.neb["ts"]["E"] if r.neb["ts"] else max(x["E"] for x in rows)) - e0) * HARTREE_KCAL, 2),
            "has_dist": r.neb["has_dist"],
        }
    return out


def read_output(name: str, text: str) -> dict:
    """Pick the reader for an uploaded Gaussian/ORCA output or XYZ trajectory."""
    low = name.lower()
    head = text[:20000]
    if low.endswith(".xyz"):
        t = read_xyz_trajectory(text)
        out = {"type": "trajectory", "name": name, "symbols": t["symbols"], "frames": len(t["frames"]),
               "movie": multi_xyz(t["frames"], t["symbols"], t["comments"])}
        if t["energies"] and len(t["energies"]) > 1:
            e = np.asarray(t["energies"])
            k = int(np.argmax(e))
            out["irc"] = irc_profile({"x": list(range(1, len(e) + 1)), "dE": (e - e[k]).tolist(), "ts_index": k, "x_unit": "frame"})
        return out
    if "Gaussian, Inc." in head or "Entering Gaussian System" in head:
        return {"type": "gaussian", "name": name, **summarize(read_gaussian(text))}
    if "O   R   C   A" in head or "* O R C A *" in head or "VIBRATIONAL FREQUENCIES" in text or "IRC PATH SUMMARY" in text:
        return {"type": "orca", "name": name, **summarize(read_orca(text))}
    raise ValueError("Not a Gaussian log, an ORCA output, or an XYZ trajectory")


def options() -> dict:
    return {
        "functionals": FUNCTIONALS, "bases": BASES, "solvents": SOLVENTS,
        "iopt": {str(k): v for k, v in IOPT.items()},
        "neb_defaults": asdict(NebSettings()),
        "ts_defaults": asdict(TsSettings()),
        "modes": {
            "gaussian": {"ts": "Opt=TS from a guess", "qst2": "QST2: reactant + product", "qst3": "QST3: reactant + product + guess"},
            "orca": {"optts": "OptTS from a guess", "nebts": "NEB-TS: reactant + product"},
        },
    }
