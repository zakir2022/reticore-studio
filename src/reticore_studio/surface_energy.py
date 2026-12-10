# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Surface energies from slab calculations, layer convergence and Wulff shapes.

The surface energy of a slab with two faces of area A each is

    γ = (E_slab − n·E_bulk) / 2A

where n is the number of bulk units in the slab. This holds only when

* the slab is stoichiometric (a whole number of bulk units),
* both faces are the same (otherwise γ is their average), and
* the cut is not polar (Tasker type 3 surfaces have no finite γ without
  reconstruction).

This module checks each condition and says which one fails instead of
returning a number that means nothing. It also gives:

* the linear fit E_slab(n) = n·ε + 2Aγ (Fiorentini and Methfessel, J. Phys.:
  Condens. Matter 8 (1996) 6525), which removes the drift of γ with
  thickness that a slightly inconsistent bulk energy causes;
* the relaxed energy of one face when the bottom planes are fixed, from a
  relaxed and a static run of the same slab;
* γ against the chemical potential for non-stoichiometric slabs of a binary
  compound, between its two stability limits;
* the Wulff shape from the γ of several facets.
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np
from ase import Atoms

#: 1 eV/Å² in J/m².
EV_A2_TO_J_M2 = 16.021766208

#: Elements the classroom EMT potential covers (ASE's effective-medium theory).
EMT_METALS = ("Al", "Cu", "Ag", "Au", "Ni", "Pd", "Pt")


def j_m2(x: float | None) -> float | None:
    return None if x is None else x * EV_A2_TO_J_M2


def _r(x, d=6):
    return None if x is None else round(float(x), d)


# --------------------------------------------------------------------------- one slab


def bulk_energy_per_unit(bulk_jobs: list[dict], unit_natoms: int, hkl=None) -> tuple[float | None, str]:
    """Energy of one oriented (primitive) unit from the bulk jobs.

    Prefers the bulk job cut for the same facet (same in-plane cell and k-mesh
    as its slabs); otherwise any bulk job, scaled per atom.
    """
    have = [b for b in bulk_jobs if b.get("energy") is not None and b.get("natoms")]
    if not have:
        return None, "no bulk energy"
    same = [b for b in have if hkl is not None and list(b.get("hkl") or []) == list(hkl)]
    b = (same or have)[0]
    e = float(b["energy"]) * unit_natoms / int(b["natoms"])
    src = f"bulk job {b.get('label', '')}".strip()
    if not same and hkl is not None:
        src += " (cut for another facet; a bulk cut for this facet is more consistent)"
    return e, src


def gamma_entry(job: dict, e_bulk: float | None, refs: dict | None = None,
                unit_composition: dict | None = None) -> dict:
    """Surface energy of one slab job, or the reason there is none.

    ``job`` carries the slab's ``natoms``, ``composition``, ``area`` (Å²),
    ``stoichiometric``, ``n_bulk``, ``faces_equivalent``, ``polarity``,
    ``fix_bottom``, ``energy`` and optionally ``energy_static`` (eV).
    """
    out = {"label": job.get("label"), "gamma": None, "gamma_J": None, "flags": [], "reason": None}
    E = job.get("energy")
    A = float(job["area"])
    if E is None:
        out["reason"] = "no slab energy yet"
        return out
    pol = job.get("polarity") or {}
    if pol.get("kind") == "polar":
        out["reason"] = ("polar cut (Tasker type 3): the slab's dipole makes its energy grow with "
                         "thickness, so there is no finite γ for this unreconstructed termination")
        return out
    if e_bulk is None:
        out["reason"] = "needs the bulk energy"
        return out
    if not job.get("stoichiometric"):
        line = gamma_vs_mu(job, e_bulk, refs or {}, unit_composition or {})
        if line is None:
            out["reason"] = ("non-stoichiometric slab: γ depends on the chemical potential of the "
                             "excess element. Give the reference energies of the elements "
                             "(per atom) to get γ(Δμ), or use a stoichiometric termination")
        else:
            out["mu_line"] = line
            out["reason"] = "non-stoichiometric slab: γ depends on Δμ (see the γ(Δμ) line)"
        return out
    n = float(job["n_bulk"])
    g = (float(E) - n * e_bulk) / (2 * A)
    out["n_bulk"] = n
    nfix = int(job.get("fix_bottom") or 0)
    es = job.get("energy_static")
    if nfix and es is not None:
        g_un = (float(es) - n * e_bulk) / (2 * A)
        g_rel = (float(E) - n * e_bulk) / A - g_un
        out.update(gamma=g_rel, gamma_unrelaxed=g_un, gamma_mixed=g,
                   relaxation=g_rel - g_un)
        out["flags"].append("relaxed face: γ_relaxed = (E_relaxed − nE_bulk)/A − γ_unrelaxed")
    else:
        out["gamma"] = g
        if nfix:
            out["flags"].append("bottom planes fixed and no static run: this γ mixes a relaxed top "
                                "face with a bulk-like bottom face, so it lies between the "
                                "relaxed and unrelaxed values")
    if job.get("faces_equivalent") is False:
        out["flags"].append("the two faces differ: γ is their average, (γ_top + γ_bottom)/2")
    out["gamma_J"] = j_m2(out["gamma"])
    if out.get("gamma_unrelaxed") is not None:
        out["gamma_unrelaxed_J"] = j_m2(out["gamma_unrelaxed"])
    if out["gamma"] is not None and out["gamma"] < 0:
        out["flags"].append("negative γ: the bulk energy does not match the slab settings, or the "
                            "slab is not converged")
    return out


def gamma_vs_mu(job: dict, e_bulk_unit: float, refs: dict, unit_comp: dict) -> dict | None:
    """γ(Δμ_X) for a non-stoichiometric slab of a binary compound A_xB_y.

    Grand-canonical form: γ = [E_slab − N_A μ_A − N_B μ_B] / 2A with
    x μ_A + y μ_B = E_bulk (per formula unit). Taking B as the element in
    excess, γ is linear in Δμ_B = μ_B − E_B(ref) and Δμ_B runs from
    ΔH_f / y (B-poor) to 0 (B-rich).
    """
    if len(unit_comp) != 2:
        return None
    comp = job.get("composition") or {}
    (A_el, xa), (B_el, yb) = sorted(unit_comp.items())
    from math import gcd

    g = gcd(int(xa), int(yb))
    x, y = xa // g, yb // g
    e_fu = e_bulk_unit / g  # energy per formula unit A_xB_y
    NA, NB = comp.get(A_el, 0), comp.get(B_el, 0)
    excess_B = NB - y * NA / x  # B atoms beyond stoichiometry (can be negative)
    if abs(excess_B) < 1e-9:
        return None
    if excess_B < 0:  # swap so the line is in the element in excess
        A_el, B_el, x, y, NA, NB = B_el, A_el, y, x, NB, NA
        excess_B = NB - y * NA / x
    if B_el not in refs or refs.get(B_el) is None:
        return None
    EB = float(refs[B_el])
    area = float(job["area"])
    E = float(job["energy"])
    base = (E - NA / x * e_fu - excess_B * EB) / (2 * area)  # γ at Δμ_B = 0 (B-rich)
    slope = -excess_B / (2 * area)
    lo = None
    if refs.get(A_el) is not None:
        dHf = e_fu - x * float(refs[A_el]) - y * EB
        lo = dHf / y
    xs = [lo if lo is not None else -2.0, 0.0]
    return {
        "element": B_el, "excess": round(excess_B, 4),
        "gamma_rich": base, "slope": slope,
        "range": [_r(xs[0], 4), 0.0], "range_known": lo is not None,
        "points": [[_r(v, 4), _r(base + slope * v)] for v in xs],
        "points_J": [[_r(v, 4), _r(j_m2(base + slope * v))] for v in xs],
        "formation_enthalpy": None if lo is None else _r(lo * y, 4),
        "text": (f"γ(Δμ_{B_el}) = {base:.4f} {'-' if slope < 0 else '+'} {abs(slope):.4f}·Δμ_{B_el} eV/Å²"
                 + (f", Δμ_{B_el} from {lo:.2f} eV ({B_el}-poor) to 0 ({B_el}-rich)" if lo is not None
                    else f"; give E({A_el}) too for the stability range")),
    }


# --------------------------------------------------------------------------- series and fits


def _series_key(job: dict, vary: str) -> tuple:
    s = job.get("spec") or {}
    keys = ["hkl", "termination", "symmetric", "fix_bottom", "repeat", "layers", "vacuum"]
    keys.remove(vary)
    return tuple((k, tuple(s[k]) if isinstance(s.get(k), list) else s.get(k)) for k in keys)


def linear_fit(points: list[tuple[float, float]], area: float) -> dict | None:
    """Fit E_slab = n·ε + 2Aγ to (n, E) points. Needs two or more different n."""
    pts = sorted(points)
    ns = np.array([p[0] for p in pts], float)
    es = np.array([p[1] for p in pts], float)
    if len(set(ns.round(6))) < 2:
        return None
    slope, icpt = np.polyfit(ns, es, 1)
    res = es - (slope * ns + icpt)
    g = icpt / (2 * area)
    return {"eps_bulk": float(slope), "gamma": float(g), "gamma_J": j_m2(float(g)),
            "rms_residual": float(np.sqrt(np.mean(res ** 2))), "npoints": len(pts),
            "warning": None if len(pts) >= 3 else "two points only: the fit is exact, so it cannot show scatter"}


def analyse(jobs: list[dict], refs: dict | None = None, tol_J: float = 0.01) -> dict:
    """γ for every slab job, layer and vacuum series, fits and convergence."""
    slabs = [j for j in jobs if j.get("kind", "slab") == "slab"]
    bulks = [j for j in jobs if j.get("kind") == "bulk"]
    rows = []
    for j in slabs:
        un = int(j.get("unit_natoms") or 0)
        eb, src = bulk_energy_per_unit(bulks, un, (j.get("spec") or {}).get("hkl")) if un else (None, "")
        r = gamma_entry(j, eb, refs, j.get("unit_composition"))
        r["bulk_source"] = src
        r["e_bulk_unit"] = eb
        rows.append(r)
    by_label = {r["label"]: r for r in rows}

    series = []
    for vary, xname in (("layers", "layers"), ("vacuum", "vacuum")):
        groups = defaultdict(list)
        for j in slabs:
            groups[_series_key(j, vary)].append(j)
        for key, members in groups.items():
            xs = {(j.get("spec") or {}).get(vary) for j in members}
            if len(xs) < 2:
                continue
            members.sort(key=lambda j: (j.get("spec") or {}).get(vary))
            spec0 = members[0].get("spec") or {}
            pts = []
            for j in members:
                r = by_label[j["label"]]
                pts.append({"x": (j.get("spec") or {}).get(vary), "label": j["label"],
                            "gamma": _r(r["gamma"]), "gamma_J": _r(r["gamma_J"]),
                            "energy": j.get("energy"), "n": j.get("n_bulk")})
            s = {"vary": xname, "hkl": spec0.get("hkl"), "termination": spec0.get("termination"),
                 "symmetric": spec0.get("symmetric"),
                 "fixed": {k: v for k, v in key}, "points": pts, "fit": None}
            have = [p for p in pts if p["gamma"] is not None]
            if have:
                last = have[-1]["gamma_J"]
                conv_at = None
                for k in range(len(have)):
                    if all(abs(p["gamma_J"] - last) <= tol_J for p in have[k:]):
                        conv_at = have[k]["x"]
                        break
                s["converged_at"] = conv_at if len(have) >= 2 and conv_at != have[-1]["x"] else None
                s["change_last"] = _r(have[-1]["gamma_J"] - have[-2]["gamma_J"]) if len(have) >= 2 else None
            if vary == "layers":
                ok = [j for j in members if j.get("energy") is not None and j.get("stoichiometric")
                      and (j.get("polarity") or {}).get("kind") != "polar"]
                if len(ok) >= 2:
                    area = float(ok[0]["area"])
                    fit = linear_fit([(float(j["n_bulk"]), float(j["energy"])) for j in ok], area)
                    if fit:
                        r0 = by_label[ok[0]["label"]]
                        eb = r0.get("e_bulk_unit")
                        if eb is not None:
                            fit["bulk_mismatch"] = fit["eps_bulk"] - eb
                            fit["drift_per_layer_J"] = j_m2(fit["bulk_mismatch"] / (2 * area))
                        if any(j.get("fix_bottom") for j in ok):
                            fit["warning"] = ((fit["warning"] + "; ") if fit["warning"] else "") + \
                                "slabs with fixed planes: the intercept mixes a relaxed and a frozen face"
                        if any(j.get("faces_equivalent") is False for j in ok):
                            fit["note"] = "the two faces differ: the fit gives their average γ"
                    s["fit"] = fit
            series.append(s)
    # per-facet summary: best γ (fit if available, else the thickest slab)
    facets = {}
    for j in slabs:
        spec = j.get("spec") or {}
        k = (tuple(spec.get("hkl") or []), spec.get("termination"), spec.get("symmetric"))
        facets.setdefault(k, []).append(j)
    summary = []
    for (hkl, term, sym), members in facets.items():
        fit = next((s["fit"] for s in series if s["vary"] == "layers" and s["fit"]
                    and tuple(s["hkl"]) == hkl and s["termination"] == term and s["symmetric"] == sym), None)
        best = None
        for j in sorted(members, key=lambda j: ((j.get("spec") or {}).get("layers", 0),
                                                (j.get("spec") or {}).get("vacuum", 0))):
            r = by_label[j["label"]]
            if r["gamma"] is not None:
                best = (j, r)
        item = {"hkl": list(hkl), "termination": term, "symmetric": sym,
                "bottom": members[0].get("bottom"), "top": members[0].get("top")}
        if fit:
            item.update(gamma=fit["gamma"], gamma_J=fit["gamma_J"], source="linear fit")
        elif best:
            item.update(gamma=best[1]["gamma"], gamma_J=best[1]["gamma_J"],
                        source=f"thickest slab ({best[0]['label']})")
        else:
            reasons = {by_label[j["label"]]["reason"] for j in members if by_label[j["label"]]["reason"]}
            item.update(gamma=None, gamma_J=None, source=None, reason="; ".join(sorted(reasons)))
        summary.append(item)
    return {"rows": rows, "series": series, "facets": summary}


# --------------------------------------------------------------------------- Wulff shape


def equivalent_hkls(conv: Atoms, hkl, symprec: float = 1e-3) -> list[tuple[int, int, int]]:
    """All Miller indices related to ``hkl`` by the point group of ``conv``."""
    try:
        import spglib

        ds = spglib.get_symmetry_dataset((np.asarray(conv.cell), conv.get_scaled_positions(), conv.numbers),
                                         symprec=symprec)
        rots = ds.rotations if ds is not None else [np.eye(3, dtype=int)]
    except Exception:
        rots = [np.eye(3, dtype=int)]
    h = np.array(hkl, int)
    out = set()
    for W in rots:
        hp = h @ np.linalg.inv(W)
        out.add(tuple(int(round(x)) for x in hp))
    return sorted(out, reverse=True)


def wulff(conv: Atoms, facets: list[tuple[tuple[int, int, int], float]], symprec: float = 1e-3) -> dict:
    """Wulff polyhedron: the inner envelope of planes at distance γ along each normal.

    ``facets`` are ``(hkl, γ)`` pairs with hkl in the conventional cell and
    γ > 0 in any unit. Returns vertices (scaled so the largest distance is
    1), one polygon per facet that shows, and the area fraction of each
    family.
    """
    from scipy.spatial import ConvexHull, HalfspaceIntersection

    fams = []
    for hkl, g in facets:
        if g is None or not np.isfinite(g) or g <= 0:
            raise ValueError(f"γ of ({' '.join(map(str, hkl))}) must be positive for a Wulff shape.")
        fams.append((tuple(int(x) for x in hkl), float(g)))
    if not fams:
        raise ValueError("Give γ for at least one facet.")
    recip = np.linalg.inv(np.asarray(conv.cell)).T
    gmax = max(g for _, g in fams)
    planes = []  # (normal, distance, family index, hkl)
    seen = set()
    for k, (hkl, g) in enumerate(fams):
        for hp in equivalent_hkls(conv, hkl, symprec):
            n = np.array(hp, float) @ recip.T
            n /= np.linalg.norm(n)
            key = tuple(np.round(n, 5))
            if key in seen:
                continue
            seen.add(key)
            planes.append((n, g / gmax, k, hp))
    A = np.array([p[0] for p in planes])
    b = -np.array([p[1] for p in planes])
    # bound the shape when the facets do not close it (e.g. only (001))
    if np.linalg.matrix_rank(A) < 3 or not _closed(A):
        raise ValueError("These facets do not enclose a solid. Add facets with other orientations "
                         "(for a cubic crystal (100) alone is enough; for others add more families).")
    hs = HalfspaceIntersection(np.hstack([A, b[:, None]]), np.zeros(3))
    pts = hs.intersections
    hull = ConvexHull(pts)
    verts = pts[hull.vertices]
    # faces: for each plane, the hull vertices on it, ordered around their centre
    polys = []
    area = defaultdict(float)
    total = 0.0
    for n, d, k, hp in planes:
        on = [i for i, v in enumerate(verts) if abs(np.dot(n, v) - d) < 1e-6 * max(1.0, d)]
        if len(on) < 3:
            continue
        P = verts[on]
        c = P.mean(axis=0)
        u = P[0] - c
        u /= np.linalg.norm(u)
        w = np.cross(n, u)
        ang = np.arctan2((P - c) @ w, (P - c) @ u)
        order = [on[i] for i in np.argsort(ang)]
        Q = verts[order]
        a = 0.5 * abs(np.dot(n, sum(np.cross(Q[i], Q[(i + 1) % len(Q)]) for i in range(len(Q)))))
        if a < 1e-9:
            continue
        polys.append({"family": int(k), "hkl": [int(x) for x in hp], "vertices": [int(i) for i in order],
                      "area": float(a), "normal": n.round(6).tolist()})
        area[k] += a
        total += a
    fam_out = []
    for k, (hkl, g) in enumerate(fams):
        fam_out.append({"hkl": list(hkl), "gamma": g, "area_fraction": float(area[k] / total) if total else 0.0,
                        "multiplicity": len({tuple(p["hkl"]) for p in polys if p["family"] == k}),
                        "shows": bool(area[k] > 1e-9)})
    vol = hull.volume
    # surface energy per volume^(2/3) relative to a sphere of the same volume (shape factor)
    gbar = sum(area[k] * fams[k][1] / gmax for k in area) / total if total else None
    return {
        "vertices": verts.round(6).tolist(),
        "faces": polys,
        "families": fam_out,
        "volume": float(vol),
        "area": float(total),
        "mean_gamma_scaled": None if gbar is None else float(gbar),
        "sphericity": float((np.pi ** (1 / 3) * (6 * vol) ** (2 / 3)) / total) if total else None,
    }


def _closed(A: np.ndarray) -> bool:
    """True when the normals surround the origin (no open direction)."""
    from scipy.optimize import linprog

    # an open direction d has A d <= 0 for all rows; look for one with sum(d) bounded
    for s in np.vstack([np.eye(3), -np.eye(3)]):
        res = linprog(-s, A_ub=A, b_ub=np.zeros(len(A)), bounds=[(-1, 1)] * 3, method="highs")
        if res.status == 0 and -res.fun > 1e-9:
            return False
    return True


# --------------------------------------------------------------------------- classroom EMT


def emt_supported(symbols) -> bool:
    return set(symbols) <= set(EMT_METALS)


def emt_energy(atoms: Atoms, relax: bool, fmax: float = 0.02, steps: int = 300) -> dict:
    """Energy with ASE's EMT potential (a toy model for fcc metals, not DFT)."""
    from ase.calculators.emt import EMT
    from ase.optimize import BFGS

    a = atoms.copy()
    a.calc = EMT()
    nsteps = 0
    converged = True
    if relax:
        opt = BFGS(a, logfile=None)
        converged = bool(opt.run(fmax=fmax, steps=steps))
        nsteps = opt.nsteps
    return {"energy": float(a.get_potential_energy()), "converged": converged, "steps": nsteps,
            "positions": a.positions.tolist()}
