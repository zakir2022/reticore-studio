# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""QTAIM topology and NCI analysis of a molecular electron density.

Bader's quantum theory of atoms in molecules (QTAIM): find the critical points
of rho (where the gradient vanishes), classify them by the signs of the
Hessian eigenvalues, trace the bond paths, and report the usual descriptors
at each bond critical point. NCI: the reduced density gradient (RDG) against
sign(lambda2)*rho, on a grid, for scatter plots and coloured isosurfaces.

Everything is in atomic units; positions are Bohr. The density comes from
:mod:`reticore_studio.wavefunction`.

References
----------
* R. F. W. Bader, Atoms in Molecules: A Quantum Theory, Oxford, 1990.
* E. Espinosa, E. Molins, C. Lecomte, Chem. Phys. Lett. 285, 170 (1998):
  E_HB = V(r_BCP)/2.
* S. Emamian, T. Lu, H. Kruse, H. Emamian, J. Comput. Chem. 40, 2868 (2019):
  BE ~ -223.08 rho(BCP) + 0.7423 kcal/mol for neutral hydrogen bonds.
* E. Espinosa, I. Alkorta, J. Elguero, E. Molins, J. Chem. Phys. 117, 5529
  (2002): closed-shell, intermediate and shared-shell regions from |V|/G.
* E. R. Johnson et al., J. Am. Chem. Soc. 132, 6498 (2010): NCI index.
"""

from __future__ import annotations

import math

import numpy as np

from .wavefunction import BOHR, Wavefunction

HARTREE_KCAL = 627.5094740631
HARTREE_KJ = 2625.4996394799

#: Covalent radii (Angstrom), Cordero et al. 2008; others default to 1.5.
COVALENT = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
    "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "Ar": 1.06, "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22,
    "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16, "Rb": 2.20, "Sr": 1.95,
    "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
    "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Pb": 1.46,
}
#: van der Waals radii (Angstrom), Bondi 1964 / Mantina 2009; others 2.0.
VDW = {
    "H": 1.20, "He": 1.40, "Li": 1.82, "Be": 1.53, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52,
    "F": 1.47, "Ne": 1.54, "Na": 2.27, "Mg": 1.73, "Al": 1.84, "Si": 2.10, "P": 1.80, "S": 1.80,
    "Cl": 1.75, "Ar": 1.88, "K": 2.75, "Ca": 2.31, "Ga": 1.87, "Ge": 2.11, "As": 1.85, "Se": 1.90,
    "Br": 1.85, "Kr": 2.02, "I": 1.98, "Xe": 2.16,
}
#: Acceptor/donor elements for the hydrogen-bond label.
HB_PARTNERS = {"N", "O", "F", "S", "Cl", "Br", "I", "P", "Se"}

CP_TYPES = {-3: "(3,-3)", -1: "(3,-1)", 1: "(3,+1)", 3: "(3,+3)"}
CP_NAMES = {-3: "NCP", -1: "BCP", 1: "RCP", 3: "CCP"}


def _rcov(s):
    return COVALENT.get(s, 1.5) / BOHR


def _rvdw(s):
    return VDW.get(s, 2.0) / BOHR


# ---------------------------------------------------------------------------
# critical points


def _newton(wf: Wavefunction, x0: np.ndarray, max_iter: int = 60, max_step: float = 0.3):
    """Newton-Raphson on grad(rho) = 0 from many starts at once.

    Returns the converged points and a mask of which converged."""
    x = np.array(x0, float)
    alive = np.ones(len(x), bool)
    done = np.zeros(len(x), bool)
    for _ in range(max_iter):
        idx = np.where(alive & ~done)[0]
        if not len(idx):
            break
        rho, g, H = wf.density_derivs(x[idx])
        w, v = np.linalg.eigh(H)
        w = np.where(np.abs(w) < 1e-10, 1e-10, w)
        gp = np.einsum("nkj,nk->nj", v, g)          # gradient in the eigenbasis
        step = -np.einsum("nkj,nj->nk", v, gp / w)
        ln = np.linalg.norm(step, axis=1)
        scale = np.minimum(1.0, max_step / np.maximum(ln, 1e-300))
        step *= scale[:, None]
        x[idx] += step
        gn = np.linalg.norm(g, axis=1)
        conv = (gn < 1e-8) | ((ln < 1e-7) & (gn < 1e-5))
        done[idx[conv]] = True
        dead = rho < 1e-9
        alive[idx[dead & ~conv]] = False
    # final check on the converged ones
    ok = np.where(done)[0]
    if len(ok):
        rho, g, _ = wf.density_derivs(x[ok])
        bad = (np.linalg.norm(g, axis=1) > 1e-5) | (rho < 1e-8)
        done[ok[bad]] = False
    return x, done


def _seeds(wf: Wavefunction, pair_scale: float = 1.0, max_tuples: int = 6000):
    """Start points: nuclei, midpoints of atom pairs, centres of triangles and
    tetrahedra of atoms close enough to interact (as Multiwfn does)."""
    R = wf.coords
    sym = wf.symbols
    n = len(R)
    seeds = [R + 1e-4]
    d = np.linalg.norm(R[:, None] - R[None], axis=2)
    lim = np.array([[pair_scale * (_rvdw(a) + _rvdw(b)) + 1.0 for b in sym] for a in sym])
    close = (d < lim) & ~np.eye(n, dtype=bool)
    pairs = np.argwhere(np.triu(close, 1))
    if len(pairs):
        seeds.append(0.5 * (R[pairs[:, 0]] + R[pairs[:, 1]]))
        # also a third and two thirds along: helps long, curved contacts
        seeds.append(R[pairs[:, 0]] + (R[pairs[:, 1]] - R[pairs[:, 0]]) * 0.4)
        seeds.append(R[pairs[:, 0]] + (R[pairs[:, 1]] - R[pairs[:, 0]]) * 0.6)
    # triangles and tetrahedra from short (covalent-ish) contacts
    rc = np.array([[1.6 * (_rcov(a) + _rcov(b)) + 1.5 for b in sym] for a in sym])
    near = (d < np.maximum(rc, lim)) & ~np.eye(n, dtype=bool)
    nb = [set(np.where(near[i])[0]) for i in range(n)]
    tri = []
    for i in range(n):
        for j in nb[i]:
            if j <= i:
                continue
            for k in nb[i] & nb[j]:
                if k > j:
                    tri.append((i, j, k))
        if len(tri) > max_tuples:
            break
    if tri:
        t = np.array(tri[:max_tuples])
        seeds.append(R[t].mean(axis=1))
    quad = []
    for (i, j, k) in tri:
        for m in nb[i] & nb[j] & nb[k]:
            if m > k:
                quad.append((i, j, k, m))
        if len(quad) > max_tuples:
            break
    if quad:
        q = np.array(quad[:max_tuples])
        seeds.append(R[q].mean(axis=1))
    return np.vstack(seeds)


def _unique(points: np.ndarray, tol: float = 0.02):
    keep = []
    for i, p in enumerate(points):
        if all(np.linalg.norm(p - points[j]) > tol for j in keep):
            keep.append(i)
    return points[keep]


def find_critical_points(wf: Wavefunction, extra_seeds=None, pair_scale: float = 1.0,
                         random_seeds: int = 0, rng_seed: int = 7) -> list[dict]:
    """Search for all critical points of rho. Returns a list of dicts with the
    position (Bohr), signature, type and the nearest atom for nuclear CPs."""
    seeds = _seeds(wf, pair_scale)
    if extra_seeds is not None and len(extra_seeds):
        seeds = np.vstack([seeds, extra_seeds])
    if random_seeds:
        rng = np.random.default_rng(rng_seed)
        R = wf.coords
        pick = rng.integers(0, len(R), random_seeds)
        seeds = np.vstack([seeds, R[pick] + rng.normal(0, 1.6, (random_seeds, 3))])
    x, ok = _newton(wf, seeds)
    pts = _unique(x[ok])
    if not len(pts):
        return []
    rho, g, H = wf.density_derivs(pts)
    w = np.linalg.eigvalsh(H)
    out = []
    for p, r, ev in zip(pts, rho, w):
        if np.any(np.abs(ev) < 1e-9):
            continue  # degenerate, not a proper (3, s) CP
        sig = int(np.sum(np.sign(ev)))
        dist = np.linalg.norm(wf.coords - p, axis=1)
        a = int(np.argmin(dist))
        cp = {"pos": p, "signature": sig, "type": CP_TYPES[sig], "kind": CP_NAMES[sig], "rho": float(r)}
        if sig == -3:
            if dist[a] < 0.3:
                cp["atom"] = a
                cp["pos"] = p
            else:
                cp["kind"] = "NNA"
        out.append(cp)
    # every nucleus is an attractor: add any the search missed (e.g. tiny basis on H)
    have = {c.get("atom") for c in out if c["signature"] == -3}
    for a in range(wf.natom):
        if a not in have:
            out.append({"pos": wf.coords[a].copy(), "signature": -3, "type": "(3,-3)", "kind": "NCP",
                        "atom": a, "rho": float(wf.density(wf.coords[a:a + 1])[0]), "assumed": True})
    order = {"NCP": 0, "NNA": 1, "BCP": 2, "RCP": 3, "CCP": 4}
    out.sort(key=lambda c: (order[c["kind"]], c.get("atom", 0), -c["rho"]))
    return out


# ---------------------------------------------------------------------------
# bond paths


def trace_bond_paths(wf: Wavefunction, bcps: list[dict], attractors: np.ndarray,
                     step: float = 0.04, max_steps: int = 2500, capture: float = 0.12):
    """Follow grad(rho) uphill from each BCP in both directions (along the
    eigenvector of the positive Hessian eigenvalue) to the attractors.

    Returns for each BCP: (end attractor index a, end attractor index b,
    path points as an (m, 3) array running from a through the BCP to b)."""
    if not bcps:
        return []
    P = np.array([c["pos"] for c in bcps])
    _, _, H = wf.density_derivs(P)
    w, v = np.linalg.eigh(H)
    e3 = v[:, :, 2]
    starts = np.vstack([P + 0.02 * e3, P - 0.02 * e3])
    n = len(starts)
    x = starts.copy()
    paths = [[P[i % len(P)].copy(), starts[i].copy()] for i in range(n)]
    end = -np.ones(n, int)
    active = np.ones(n, bool)
    for _ in range(max_steps):
        idx = np.where(active)[0]
        if not len(idx):
            break
        # midpoint (RK2) step along the normalised gradient
        _, g1 = wf.density_grad(x[idx])
        n1 = np.linalg.norm(g1, axis=1)
        stalled = n1 < 1e-12
        u1 = g1 / np.maximum(n1, 1e-300)[:, None]
        xm = x[idx] + 0.5 * step * u1
        _, g2 = wf.density_grad(xm)
        u2 = g2 / np.maximum(np.linalg.norm(g2, axis=1), 1e-300)[:, None]
        x[idx] = x[idx] + step * u2
        dist = np.linalg.norm(x[idx][:, None, :] - attractors[None], axis=2)
        near = dist.min(axis=1)
        which = dist.argmin(axis=1)
        for k, i in enumerate(idx):
            paths[i].append(x[i].copy())
            if near[k] < capture:
                end[i] = which[k]
                paths[i].append(attractors[which[k]].copy())
                active[i] = False
            elif stalled[k]:
                active[i] = False
    out = []
    m = len(P)
    for i in range(m):
        a, b = end[i], end[i + m]
        pa = np.array(paths[i][::-1])
        pb = np.array(paths[i + m][1:])
        out.append((int(a), int(b), np.vstack([pa, pb])))
    return out


# ---------------------------------------------------------------------------
# properties


def cp_properties(wf: Wavefunction, pos: np.ndarray) -> dict:
    rho, g, H, G = wf.density_derivs(pos[None], kinetic=True)
    rho, g, H, G = float(rho[0]), g[0], H[0], float(G[0])
    lam = np.linalg.eigvalsh(H)
    lap = float(lam.sum())
    V = 0.25 * lap - 2.0 * G       # local virial theorem
    K = G - 0.25 * lap
    Hd = G + V
    eps = float(lam[0] / lam[1] - 1.0) if abs(lam[1]) > 1e-12 else float("inf")
    return {
        "rho": rho, "grad_norm": float(np.linalg.norm(g)), "laplacian": lap,
        "lambda1": float(lam[0]), "lambda2": float(lam[1]), "lambda3": float(lam[2]),
        "G": G, "K": K, "V": V, "H": Hd,
        "V_over_G": abs(V) / G if G > 0 else float("inf"),
        "G_over_rho": G / rho if rho > 0 else float("nan"),
        "H_over_rho": Hd / rho if rho > 0 else float("nan"),
        "ellipticity": eps,
        "eta": abs(lam[0]) / lam[2] if lam[2] > 0 else float("nan"),
    }


def classify(props: dict) -> str:
    """Espinosa et al. 2002: |V|/G < 1 closed-shell, 1-2 intermediate,
    > 2 shared-shell (equivalently the signs of the Laplacian and H)."""
    r = props["V_over_G"]
    if r > 2.0:
        return "shared-shell (covalent)"
    if r > 1.0:
        return "intermediate (partly covalent)"
    return "closed-shell (non-covalent)"


def analyse(wf: Wavefunction, *, random_seeds: int = 0, pair_scale: float = 1.0,
            hbond_all: bool = False) -> dict:
    """Full QTAIM analysis: critical points, bond paths and properties."""
    cps = find_critical_points(wf, pair_scale=pair_scale, random_seeds=random_seeds)
    # a second pass if the Poincare-Hopf sum is off: more random starts
    def ph(cps):
        c = {k: sum(1 for x in cps if x["kind"] == k) for k in ("NCP", "NNA", "BCP", "RCP", "CCP")}
        return c, c["NCP"] + c["NNA"] - c["BCP"] + c["RCP"] - c["CCP"]
    counts, s = ph(cps)
    if s != 1 and random_seeds == 0:
        more = find_critical_points(wf, extra_seeds=np.array([c["pos"] for c in cps]),
                                    pair_scale=pair_scale * 1.3, random_seeds=60 * wf.natom)
        counts2, s2 = ph(more)
        if abs(s2 - 1) <= abs(s - 1):
            cps, counts, s = more, counts2, s2
    sym = wf.symbols
    att_idx = [i for i, c in enumerate(cps) if c["signature"] == -3]
    attractors = np.array([cps[i]["pos"] for i in att_idx])
    att_label = []
    for i in att_idx:
        c = cps[i]
        att_label.append(f"{sym[c['atom']]}{c['atom'] + 1}" if "atom" in c else f"NNA{len(att_label) + 1}")
    bcp_idx = [i for i, c in enumerate(cps) if c["signature"] == -1]
    paths = trace_bond_paths(wf, [cps[i] for i in bcp_idx], attractors)
    for i, c in enumerate(cps):
        c.update(cp_properties(wf, c["pos"]))
        c["index"] = i + 1
        if "atom" in c:
            c["label"] = f"{sym[c['atom']]}{c['atom'] + 1}"
    for i, (a, b, path) in zip(bcp_idx, paths):
        c = cps[i]
        c["path"] = path
        if a >= 0 and b >= 0 and a != b:
            ia, ib = sorted([a, b], key=lambda k: (cps[att_idx[k]].get("atom", 1e9)))
            c["atoms"] = [cps[att_idx[ia]].get("atom"), cps[att_idx[ib]].get("atom")]
            c["label"] = f"{att_label[ia]}–{att_label[ib]}"
            seg = np.linalg.norm(np.diff(path, axis=0), axis=1)
            c["path_length"] = float(seg.sum())
            # nucleus-nucleus distance (with Gaussian basis sets the H
            # attractor sits up to ~0.1 bohr off the nucleus, as there is no cusp)
            na, nb = c["atoms"]
            ra = wf.coords[na] if na is not None else attractors[ia]
            rb = wf.coords[nb] if nb is not None else attractors[ib]
            c["distance"] = float(np.linalg.norm(ra - rb))
        else:
            c["label"] = "unassigned"
        c["interaction"] = classify(c)
        _hbond(c, sym, wf.coords, hbond_all)
    return {"cps": cps, "counts": counts, "poincare_hopf": s, "ok": s == 1}


def _hbond(c: dict, sym: list[str], R: np.ndarray, hbond_all: bool):
    atoms = c.get("atoms")
    c["hbond"] = False
    if not atoms or None in atoms:
        return
    a, b = atoms
    ea, eb = sym[a], sym[b]
    d = np.linalg.norm(R[a] - R[b])
    covalent = d < 1.25 * (_rcov(ea) + _rcov(eb))
    is_hb = (not covalent) and (("H" == ea and eb in HB_PARTNERS) or ("H" == eb and ea in HB_PARTNERS))
    c["hbond"] = bool(is_hb)
    if is_hb or (hbond_all and not covalent and c["V_over_G"] < 2.0):
        c["E_espinosa"] = 0.5 * c["V"] * HARTREE_KCAL           # kcal/mol, negative
        c["BE_emamian"] = -223.08 * c["rho"] + 0.7423            # kcal/mol, neutral H-bonds


# ---------------------------------------------------------------------------
# NCI


RDG_CONST = 1.0 / (2.0 * (3.0 * math.pi ** 2) ** (1.0 / 3.0))


def nci_grid(wf: Wavefunction, spacing: float = 0.2, margin: float = 3.0,
             rho_cut: float = 0.05, max_points: int = 2_000_000, atoms=None):
    """RDG and sign(lambda2)*rho on a box grid around the molecule (or the
    listed atoms). Returns origin, spacing, shape and both grids (Bohr, au)."""
    R = wf.coords if atoms is None or not len(atoms) else wf.coords[list(atoms)]
    lo = R.min(axis=0) - margin
    hi = R.max(axis=0) + margin
    h = float(spacing)
    while True:
        shape = np.floor((hi - lo) / h).astype(int) + 1
        if int(np.prod(shape)) <= max_points:
            break
        h *= 1.15
    axes = [lo[k] + h * np.arange(shape[k]) for k in range(3)]
    X, Y, Z = np.meshgrid(*axes, indexing="ij")
    pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
    rho = np.zeros(len(pts))
    grad = np.zeros((len(pts), 3))
    # skip points far from every atom (rho is negligible there)
    far = np.min(np.linalg.norm(pts[:, None, :] - wf.coords[None, :, :], axis=2), axis=1) > 7.0 if len(pts) * wf.natom < 3e8 else np.zeros(len(pts), bool)
    # visit the grid in 12x12x12 tiles so each chunk is compact in space and
    # the evaluator can skip primitives that vanish over the whole chunk
    ijk = np.stack(np.meshgrid(*[np.arange(n) for n in shape], indexing="ij"), -1).reshape(-1, 3) // 12
    order = np.lexsort((ijk[:, 2], ijk[:, 1], ijk[:, 0]))
    sel = order[~far[order]]
    block = 1728
    # pass 1: rho and its gradient everywhere (cheap)
    for k in range(0, len(sel), block):
        ii = sel[k:k + block]
        rho[ii], grad[ii] = wf.density_grad(pts[ii])
    gn = np.linalg.norm(grad, axis=1)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        s = RDG_CONST * gn / np.power(np.maximum(rho, 1e-30), 4.0 / 3.0)
    s = np.where((rho < 1e-12) | far, 100.0, s)
    # pass 2: the Hessian (for lambda2) only where the RDG is low enough to
    # matter for the plot or the isosurface; elsewhere use -rho, which is
    # right in bonding and nuclear regions and ~0 far out
    lam2 = -np.ones(len(pts))
    want = (s < 3.0) & (rho < max(rho_cut, 0.05) * 1.5) & ~far
    need = order[want[order]]
    for k in range(0, len(need), block):
        ii = need[k:k + block]
        _, _, H = wf.density_derivs(pts[ii])
        lam2[ii] = np.linalg.eigvalsh(H)[:, 1]
    s_vis = np.where(rho > rho_cut, 100.0, s)
    s_vis = np.minimum(s_vis, 100.0)
    sl2r = np.sign(lam2) * rho
    return {
        "origin": lo, "spacing": h, "shape": shape.tolist(),
        "rdg": np.minimum(s, 100.0).reshape(shape), "rdg_visible": s_vis.reshape(shape),
        "sl2r": sl2r.reshape(shape), "rho": rho.reshape(shape),
    }


def nci_scatter(grid: dict, s_max: float = 2.0, x_max: float = 0.05, n_max: int = 9000, seed: int = 3):
    s = grid["rdg"].ravel()
    x = grid["sl2r"].ravel()
    m = (s < s_max) & (np.abs(x) < x_max)
    idx = np.where(m)[0]
    if len(idx) > n_max:
        idx = np.random.default_rng(seed).choice(idx, n_max, replace=False)
    return x[idx], s[idx], int(m.sum())


def nci_regions(grid: dict, s_iso: float = 0.5, lo: float = -0.05, hi: float = 0.05):
    """Rough summary of the low-RDG regions by sign(lambda2)*rho: strong
    attraction (< -0.02), van der Waals (-0.01 to 0.01), steric (> 0.01)."""
    s = grid["rdg_visible"].ravel()
    x = grid["sl2r"].ravel()
    m = s < s_iso
    vol = grid["spacing"] ** 3
    xs = x[m]
    return {
        "points": int(m.sum()),
        "volume_bohr3": float(m.sum() * vol),
        "attractive": float(np.sum(xs < -0.01) * vol),
        "vdw": float(np.sum(np.abs(xs) <= 0.01) * vol),
        "repulsive": float(np.sum(xs > 0.01) * vol),
        "min_sl2r": float(xs.min()) if len(xs) else None,
        "max_sl2r": float(xs.max()) if len(xs) else None,
    }


def cube_text(wf: Wavefunction, grid: dict, data: np.ndarray, comment: str) -> str:
    """Gaussian cube file (Bohr) of one grid."""
    o = grid["origin"]
    h = grid["spacing"]
    nx, ny, nz = grid["shape"]
    lines = [f"Reticore Studio: {comment}", "Outer loop x, middle y, inner z",
             f"{wf.natom:5d} {o[0]:12.6f} {o[1]:12.6f} {o[2]:12.6f}",
             f"{nx:5d} {h:12.6f} {0:12.6f} {0:12.6f}",
             f"{ny:5d} {0:12.6f} {h:12.6f} {0:12.6f}",
             f"{nz:5d} {0:12.6f} {0:12.6f} {h:12.6f}"]
    for z, q, r in zip(wf.atnums, wf.charges, wf.coords):
        lines.append(f"{int(z):5d} {q:12.6f} {r[0]:12.6f} {r[1]:12.6f} {r[2]:12.6f}")
    flat = np.asarray(data, float).reshape(nx * ny, nz)
    body = []
    for row in flat:
        for k in range(0, nz, 6):
            body.append(" ".join(f"{v:12.5E}" for v in row[k:k + 6]))
    return "\n".join(lines + body) + "\n"


# ---------------------------------------------------------------------------
# tables


CSV_COLUMNS = [
    ("index", "CP"), ("kind", "Kind"), ("type", "Type"), ("label", "Between"),
    ("x", "x (Å)"), ("y", "y (Å)"), ("z", "z (Å)"),
    ("rho", "rho (au)"), ("laplacian", "Laplacian (au)"),
    ("lambda1", "lambda1"), ("lambda2", "lambda2"), ("lambda3", "lambda3"),
    ("G", "G (au)"), ("V", "V (au)"), ("H", "H (au)"), ("V_over_G", "|V|/G"),
    ("G_over_rho", "G/rho"), ("ellipticity", "Ellipticity"),
    ("distance", "Distance (Å)"), ("path_length", "Bond path (Å)"),
    ("interaction", "Interaction"), ("hbond", "H-bond"),
    ("E_espinosa", "E_HB Espinosa (kcal/mol)"), ("BE_emamian", "BE Emamian (kcal/mol)"),
]


def table_rows(result: dict) -> list[dict]:
    rows = []
    for c in result["cps"]:
        r = {k: c.get(k) for k, _ in CSV_COLUMNS}
        r["x"], r["y"], r["z"] = (float(v) * BOHR for v in c["pos"])
        if c["kind"] == "NCP":
            r["label"] = c.get("label") or ""
        if r.get("distance") is not None:
            r["distance"] = c["distance"] * BOHR
        if r.get("path_length") is not None:
            r["path_length"] = c["path_length"] * BOHR
        if c["signature"] != -1:
            r["ellipticity"] = None
            r["interaction"] = None
            r["hbond"] = None
        rows.append(r)
    return rows


def to_csv(rows: list[dict]) -> str:
    import csv
    import io

    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow([h for _, h in CSV_COLUMNS])
    for r in rows:
        out = []
        for k, _ in CSV_COLUMNS:
            v = r.get(k)
            if v is None:
                out.append("")
            elif isinstance(v, float):
                out.append(f"{v:.6g}" if math.isfinite(v) else "")
            else:
                out.append(str(v))
        w.writerow(out)
    return buf.getvalue()
