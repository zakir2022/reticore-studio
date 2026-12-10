# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Gaussian-basis wavefunctions: read .fchk, .wfn, .wfx and Molden files and
evaluate orbitals and the electron density (with gradient and Hessian) at any
points.

Every format is turned into one internal form: a list of Cartesian Gaussian
primitives ``x^a y^b z^c exp(-alpha r^2)`` (unnormalised, centred on an atom)
and orbital coefficients over those primitives. Pure (spherical) functions are
expanded into Cartesian primitives, so the evaluator only needs one kind of
function. Everything is in atomic units (Bohr, Hartree).

Only numpy is needed. The readers follow the conventions of Gaussian
(fchk/wfn/wfx), ORCA (``orca_2aim`` .wfx/.wfn, ``orca_2mkl -molden``),
PySCF, Psi4, Molpro and Turbomole (Molden). For Molden files the primitive
normalisation is checked against the orbital norms and fixed when a program
wrote it differently, the same check other readers (Multiwfn, IOData) make.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

BOHR = 0.529177210903  # Angstrom per Bohr

_SYMBOLS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
    "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr"
).split()
_Z = {s.lower(): i for i, s in enumerate(_SYMBOLS)}


def symbol(z: int) -> str:
    return _SYMBOLS[int(z)] if 0 < int(z) < len(_SYMBOLS) else "X"


def atomic_number(sym: str) -> int:
    s = re.sub(r"[^A-Za-z]", "", sym).lower()
    if s in _Z:
        return _Z[s]
    if s[:2] in _Z:
        return _Z[s[:2]]
    if s[:1] in _Z:
        return _Z[s[:1]]
    raise ValueError(f"unknown element {sym!r}")


# ---------------------------------------------------------------------------
# Cartesian and pure angular functions


def cart_order_xyz(l: int) -> list[tuple[int, int, int]]:
    """Order used for l >= 4 by Gaussian and in .wfn/.wfx: x outer, y inner, both rising."""
    out = []
    for a in range(l + 1):
        for b in range(l - a + 1):
            out.append((a, b, l - a - b))
    return out


def _parse_cart(names: list[str]) -> list[tuple[int, int, int]]:
    return [(n.count("x"), n.count("y"), n.count("z")) for n in names]


#: Cartesian component order of Gaussian (fchk) shells.
FCHK_CART = {
    0: [(0, 0, 0)],
    1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
    2: _parse_cart(["xx", "yy", "zz", "xy", "xz", "yz"]),
    3: _parse_cart(["xxx", "yyy", "zzz", "xyy", "xxy", "xxz", "xzz", "yzz", "yyz", "xyz"]),
}
#: Cartesian component order in Molden files.
MOLDEN_CART = {
    **FCHK_CART,
    4: _parse_cart(["xxxx", "yyyy", "zzzz", "xxxy", "xxxz", "xyyy", "yyyz", "xzzz", "yzzz",
                    "xxyy", "xxzz", "yyzz", "xxyz", "xyyz", "xyzz"]),
}


def _wfn_types() -> list[tuple[int, int, int]]:
    """Primitive type codes 1..56 of .wfn/.wfx files (s to h), index 0 unused."""
    t = [(0, 0, 0), (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    t += FCHK_CART[2] + FCHK_CART[3]
    # f in wfn: XXX YYY ZZZ XXY XXZ YYZ XYY XZZ YZZ XYZ
    t[11:21] = _parse_cart(["xxx", "yyy", "zzz", "xxy", "xxz", "yyz", "xyy", "xzz", "yzz", "xyz"])
    t += MOLDEN_CART[4]          # g as documented by AIMAll: XXXX YYYY ZZZZ XXXY ...
    t += cart_order_xyz(5)       # h: ZZZZZ YZZZZ YYZZZ ... XXXXX
    return t


WFN_TYPES = _wfn_types()


def solid_harmonic(l: int, m: int) -> dict[tuple[int, int, int], float]:
    """Real solid harmonic S_lm as a polynomial {(a, b, c): coefficient}.

    m > 0 is the cosine (``c|m|``) and m < 0 the sine (``s|m|``) function, as
    in Helgaker, Jorgensen and Olsen, eq. 6.4.47 (no Condon-Shortley phase).
    The overall scale does not matter here because every function is
    normalised afterwards.
    """
    am = abs(m)
    vm = 0.0 if m >= 0 else 0.5
    poly: dict[tuple[int, int, int], float] = {}
    for t in range((l - am) // 2 + 1):
        for u in range(t + 1):
            v = vm
            while v <= math.floor(am / 2 - vm) + vm + 1e-9:
                c = ((-1) ** int(round(t + v - vm)) * 0.25 ** t * math.comb(l, t)
                     * math.comb(l - t, am + t) * math.comb(t, u) * math.comb(am, int(round(2 * v))))
                key = (int(round(2 * t + am - 2 * (u + v))), int(round(2 * (u + v))), l - 2 * t - am)
                poly[key] = poly.get(key, 0.0) + c
                v += 1.0
    return {k: v for k, v in poly.items() if abs(v) > 1e-14}


def pure_order(l: int) -> list[int]:
    """m order of Gaussian/Molden pure shells: 0, +1, -1, +2, -2, ..."""
    out = [0]
    for k in range(1, l + 1):
        out += [k, -k]
    return out


def _dfact(n: int) -> float:
    """(n)!! with (-1)!! = 1."""
    r = 1.0
    while n > 1:
        r *= n
        n -= 2
    return r


def _gauss_moment(n: int, p: float) -> float:
    """Integral of x^n exp(-p x^2) over the real line."""
    if n % 2:
        return 0.0
    return _dfact(n - 1) / (2 * p) ** (n // 2) * math.sqrt(math.pi / p)


def _norm2(exps, coefs, poly) -> float:
    """<f|f> for f = sum_k coefs_k * poly(x,y,z) * exp(-exps_k r^2), one centre."""
    s = 0.0
    for ak, dk in zip(exps, coefs):
        for al, dl in zip(exps, coefs):
            p = ak + al
            for (a, b, c), u in poly.items():
                for (a2, b2, c2), w in poly.items():
                    s += dk * dl * u * w * _gauss_moment(a + a2, p) * _gauss_moment(b + b2, p) * _gauss_moment(c + c2, p)
    return s


# ---------------------------------------------------------------------------
# Shell lists from contracted basis sets (fchk, Molden)


@dataclass
class Shell:
    center: int
    l: int
    exps: np.ndarray
    coefs: np.ndarray
    pure: bool
    cart: list[tuple[int, int, int]] | None = None   # component order if Cartesian
    pure_signs: list[float] | None = None            # optional sign per pure component


def _expand_shells(shells: list[Shell], prim_norm: str = "normalized", cart_norm: str = "each"):
    """Expand contracted shells into AO -> primitive coefficient lists.

    prim_norm: "normalized" if the contraction coefficients multiply normalised
    primitives (the usual convention), "raw" if they already include the
    primitive normalisation.
    cart_norm: "each" normalises every Cartesian component on its own;
    "axis" uses the x^l factor for all components of a shell.
    Returns (ao_index, prim_key, coefficient) arrays and the primitive keys.
    """
    keys: dict[tuple, int] = {}
    rows, cols, vals = [], [], []
    ao = 0
    for sh in shells:
        exps = np.asarray(sh.exps, float)
        d = np.asarray(sh.coefs, float).copy()
        if prim_norm == "normalized":
            d = d * exps ** ((2 * sh.l + 3) / 4.0)
        if sh.pure and sh.l >= 2:
            comps = []
            for k, m in enumerate(pure_order(sh.l)):
                poly = solid_harmonic(sh.l, m)
                sign = sh.pure_signs[k] if sh.pure_signs else 1.0
                comps.append((poly, sign))
        else:
            order = sh.cart or cart_order_xyz(sh.l)
            comps = [({c: 1.0}, 1.0) for c in order]
        axis_n = None
        if cart_norm == "axis" and not (sh.pure and sh.l >= 2):
            axis_n = _norm2(exps, d, {(sh.l, 0, 0): 1.0})
        for poly, sign in comps:
            n2 = axis_n if axis_n is not None else _norm2(exps, d, poly)
            scale = sign / math.sqrt(n2)
            for (a, b, c), u in poly.items():
                for alpha, dk in zip(exps, d):
                    key = (sh.center, float(alpha), a, b, c)
                    j = keys.setdefault(key, len(keys))
                    rows.append(ao)
                    cols.append(j)
                    vals.append(scale * u * dk)
            ao += 1
    prims = sorted(keys, key=keys.get)
    return np.array(rows, int), np.array(cols, int), np.array(vals, float), prims, ao


def _ao_to_prim(c_ao: np.ndarray, rows, cols, vals, nprim) -> np.ndarray:
    """MO coefficients over AOs (nmo, nao) -> over primitives (nmo, nprim)."""
    out = np.zeros((c_ao.shape[0], nprim))
    np.add.at(out.T, cols, (c_ao[:, rows] * vals).T)
    return out


# ---------------------------------------------------------------------------
# Analytic overlap of Cartesian primitives (only used for checks)


def _os_1d(la_max, lb_max, A, B, a, b):
    """1D overlap table S[i, j] (i <= la_max, j <= lb_max) for arrays of pairs."""
    p = a + b
    P = (a * A + b * B) / p
    PA, PB = P - A, P - B
    S = np.zeros((la_max + 2, lb_max + 2) + p.shape)
    S[0, 0] = np.sqrt(np.pi / p) * np.exp(-a * b / p * (A - B) ** 2)
    inv2p = 0.5 / p
    for i in range(la_max + 1):
        for j in range(lb_max + 1):
            if i == 0 and j == 0:
                continue
            if i > 0:
                v = PA * S[i - 1, j]
                if i > 1:
                    v = v + (i - 1) * inv2p * S[i - 2, j]
                if j > 0:
                    v = v + j * inv2p * S[i - 1, j - 1]
            else:
                v = PB * S[i, j - 1]
                if j > 1:
                    v = v + (j - 1) * inv2p * S[i, j - 2]
            S[i, j] = v
    return S


def overlap_quadratic(prim_xyz, prim_exp, prim_l, coef, block=384) -> np.ndarray:
    """diag(C S C^T): the norm of each row of ``coef`` over the primitives."""
    n = len(prim_exp)
    out = np.zeros(coef.shape[0])
    lmax = int(prim_l.max()) if n else 0
    for i0 in range(0, n, block):
        I = slice(i0, min(n, i0 + block))
        for j0 in range(0, n, block):
            J = slice(j0, min(n, j0 + block))
            a = prim_exp[I][:, None]
            b = prim_exp[J][None, :]
            S = np.ones((I.stop - I.start, J.stop - J.start))
            for k in range(3):
                A = prim_xyz[I, k][:, None]
                B = prim_xyz[J, k][None, :]
                T = _os_1d(lmax, lmax, A + 0 * b, B + 0 * a, a + 0 * b, b + 0 * a)
                la = prim_l[I, k][:, None] + 0 * prim_l[J, k][None, :]
                lb = prim_l[J, k][None, :] + 0 * prim_l[I, k][:, None]
                S = S * np.take_along_axis(
                    T.reshape(T.shape[0] * T.shape[1], *T.shape[2:]),
                    (la * T.shape[1] + lb)[None], 0)[0]
            out += np.einsum("ip,pq,iq->i", coef[:, I], S, coef[:, J])
    return out


# ---------------------------------------------------------------------------
# The wavefunction


@dataclass
class Wavefunction:
    atnums: np.ndarray            # (natom,)
    coords: np.ndarray            # (natom, 3) Bohr
    charges: np.ndarray           # nuclear (effective) charges
    prim_center: np.ndarray       # (nprim,) atom index
    prim_exp: np.ndarray          # (nprim,)
    prim_l: np.ndarray            # (nprim, 3) Cartesian powers
    mo_coef: np.ndarray           # (nmo, nprim)
    mo_occ: np.ndarray
    mo_energy: np.ndarray
    mo_spin: np.ndarray           # 0 alpha (or restricted), 1 beta
    fmt: str = ""
    title: str = ""
    notes: list[str] = field(default_factory=list)
    dens_coef: np.ndarray | None = None   # optional density factorisation
    dens_w: np.ndarray | None = None
    prim_xyz: np.ndarray = field(init=False)

    def __post_init__(self):
        self.atnums = np.asarray(self.atnums, int)
        self.coords = np.asarray(self.coords, float).reshape(-1, 3)
        self.charges = np.asarray(self.charges, float)
        self.prim_l = np.asarray(self.prim_l, int).reshape(-1, 3)
        self.prim_center = np.asarray(self.prim_center, int)
        self.prim_exp = np.asarray(self.prim_exp, float)
        self.prim_xyz = self.coords[self.prim_center]
        self.mo_coef = np.asarray(self.mo_coef, float).reshape(-1, len(self.prim_exp))
        self.mo_occ = np.asarray(self.mo_occ, float)
        self.mo_energy = np.asarray(self.mo_energy, float)
        self.mo_spin = np.asarray(self.mo_spin, int)
        self._dens_from_mos = self.dens_coef is None
        if self.dens_coef is None:
            keep = np.abs(self.mo_occ) > 1e-10
            self.dens_coef = self.mo_coef[keep]
            self.dens_w = self.mo_occ[keep]
        # drop primitives no density orbital uses (keeps MOs exact too)
        used = np.any(self.mo_coef != 0, axis=0) | np.any(self.dens_coef != 0, axis=0)
        if not used.all():
            self.prim_center = self.prim_center[used]
            self.prim_exp = self.prim_exp[used]
            self.prim_l = self.prim_l[used]
            self.prim_xyz = self.prim_xyz[used]
            self.mo_coef = self.mo_coef[:, used]
            self.dens_coef = self.dens_coef[:, used]

    # ------------------------------------------------------------ info
    @property
    def symbols(self) -> list[str]:
        return [symbol(z) for z in self.atnums]

    @property
    def natom(self) -> int:
        return len(self.atnums)

    @property
    def nmo(self) -> int:
        return len(self.mo_occ)

    @property
    def nprim(self) -> int:
        return len(self.prim_exp)

    @property
    def nelec(self) -> float:
        """Number of electrons (exact integral when the density comes from a
        density matrix, whose natural pseudo-orbitals are not orthonormal)."""
        if getattr(self, "_nelec", None) is None:
            self._nelec = float(self.dens_w.sum()) if self._dens_from_mos else self.electron_count()
        return self._nelec

    def homo(self, spin: int = 0) -> int | None:
        idx = [i for i in range(self.nmo) if self.mo_spin[i] == spin and self.mo_occ[i] > 0.5]
        if not idx:
            return None
        return max(idx, key=lambda i: self.mo_energy[i])

    def lumo(self, spin: int = 0) -> int | None:
        idx = [i for i in range(self.nmo) if self.mo_spin[i] == spin and self.mo_occ[i] < 0.5]
        if not idx:
            return None
        return min(idx, key=lambda i: self.mo_energy[i])

    def mo_norms(self, which: str = "density") -> np.ndarray:
        """<phi|phi> of the density orbitals (or ``"mo"`` for every MO)."""
        c = self.dens_coef if which == "density" else self.mo_coef
        return overlap_quadratic(self.prim_xyz, self.prim_exp, self.prim_l, c)

    def electron_count(self) -> float:
        """Integral of the density, computed analytically."""
        return float(np.dot(self.dens_w, self.mo_norms("density")))

    # ------------------------------------------------------------ evaluation
    def _chunk(self) -> int:
        return max(64, min(8192, int(4e6 // max(1, self.nprim))))

    def _groups(self):
        """Primitives grouped by centre and exponent, so each exponential is
        computed once per shell rather than once per Cartesian component."""
        if getattr(self, "_grp", None) is None:
            grp: dict[int, dict[float, list[int]]] = {}
            for i, (c, a) in enumerate(zip(self.prim_center, self.prim_exp)):
                grp.setdefault(int(c), {}).setdefault(float(a), []).append(i)
            self._grp = [(c, self.coords[c], [(a, np.array(m), self.prim_l[m]) for a, m in d.items()])
                         for c, d in grp.items()]
            self._lmax = int(self.prim_l.max()) if self.nprim else 0
        return self._grp

    def _prims(self, pts: np.ndarray, deriv: int, cutoff: float = 46.0):
        """Primitive values (P, n) and optionally gradients (3, P, n), Hessians (6, P, n).

        Primitives whose exponential is below exp(-cutoff) at every point of
        the chunk are skipped (left at zero)."""
        npt = len(pts)
        P = self.nprim
        val = np.zeros((P, npt))
        g = np.zeros((3, P, npt)) if deriv >= 1 else None
        hh = np.zeros((6, P, npt)) if deriv >= 2 else None
        groups = self._groups()
        L = self._lmax + 3
        for _c, A, members in groups:
            d = pts - A
            r2 = np.einsum("nk,nk->n", d, d)
            r2min = float(r2.min())
            pw = np.empty((3, L + 2, npt))      # pw[k, j] = d_k^(j-2), j-2 from -2 to L-1
            pw[:, 0] = 0.0
            pw[:, 1] = 0.0
            pw[:, 2] = 1.0
            for j in range(3, L + 2):
                pw[:, j] = pw[:, j - 1] * d.T
            for alpha, idx, ls in members:
                if alpha * r2min > cutoff:
                    continue
                e = np.exp(-alpha * r2)
                for i, (a, b, c) in zip(idx, ls):
                    f0 = (pw[0, a + 2], pw[1, b + 2], pw[2, c + 2])
                    val[i] = f0[0] * f0[1] * f0[2] * e
                    if deriv == 0:
                        continue
                    f1 = (a * pw[0, a + 1] - 2 * alpha * pw[0, a + 3],
                          b * pw[1, b + 1] - 2 * alpha * pw[1, b + 3],
                          c * pw[2, c + 1] - 2 * alpha * pw[2, c + 3])
                    ex = [f0[1] * f0[2] * e, f0[0] * f0[2] * e, f0[0] * f0[1] * e]
                    g[0, i] = f1[0] * ex[0]
                    g[1, i] = f1[1] * ex[1]
                    g[2, i] = f1[2] * ex[2]
                    if deriv == 1:
                        continue
                    f2 = [n * (n - 1) * pw[k, n] - 2 * alpha * (2 * n + 1) * pw[k, n + 2] + 4 * alpha * alpha * pw[k, n + 4]
                          for k, n in enumerate((a, b, c))]
                    hh[0, i] = f2[0] * ex[0]
                    hh[1, i] = f2[1] * ex[1]
                    hh[2, i] = f2[2] * ex[2]
                    hh[3, i] = f1[0] * f1[1] * f0[2] * e
                    hh[4, i] = f1[0] * f0[1] * f1[2] * e
                    hh[5, i] = f0[0] * f1[1] * f1[2] * e
        return val, g, hh

    def mo_values(self, points, index) -> np.ndarray:
        pts = np.atleast_2d(np.asarray(points, float))
        single = np.isscalar(index) or np.ndim(index) == 0
        idx = [int(index)] if single else [int(i) for i in index]
        c = self.mo_coef[idx]
        out = np.empty((len(idx), len(pts)))
        n = self._chunk()
        for s in range(0, len(pts), n):
            v, _, _ = self._prims(pts[s:s + n], 0)
            out[:, s:s + n] = c @ v
        return out[0] if single else out

    def density(self, points) -> np.ndarray:
        pts = np.atleast_2d(np.asarray(points, float))
        out = np.empty(len(pts))
        n = self._chunk()
        for s in range(0, len(pts), n):
            v, _, _ = self._prims(pts[s:s + n], 0)
            phi = self.dens_coef @ v
            out[s:s + n] = self.dens_w @ (phi * phi)
        return out

    def density_derivs(self, points, kinetic: bool = False):
        """rho (n,), gradient (n, 3), Hessian (n, 3, 3) and, with ``kinetic``,
        the positive-definite kinetic energy density G (n,)."""
        pts = np.atleast_2d(np.asarray(points, float))
        npt = len(pts)
        rho = np.empty(npt)
        grad = np.empty((npt, 3))
        hess = np.empty((npt, 3, 3))
        G = np.empty(npt)
        w = self.dens_w[:, None]
        n = self._chunk()
        pairs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
        for s in range(0, npt, n):
            v, g, hh = self._prims(pts[s:s + n], 2)
            phi = self.dens_coef @ v
            gp = [self.dens_coef @ g[k] for k in range(3)]
            rho[s:s + n] = (w * phi * phi).sum(0)
            for k in range(3):
                grad[s:s + n, k] = 2 * (w * phi * gp[k]).sum(0)
            for q, (i, j) in enumerate(pairs):
                hp = self.dens_coef @ hh[q]
                val = 2 * (w * (gp[i] * gp[j] + phi * hp)).sum(0)
                hess[s:s + n, i, j] = val
                hess[s:s + n, j, i] = val
            G[s:s + n] = 0.5 * (w * (gp[0] ** 2 + gp[1] ** 2 + gp[2] ** 2)).sum(0)
        if kinetic:
            return rho, grad, hess, G
        return rho, grad, hess

    def density_grad(self, points):
        """rho (n,) and gradient (n, 3) only (cheaper, for path following)."""
        pts = np.atleast_2d(np.asarray(points, float))
        npt = len(pts)
        rho = np.empty(npt)
        grad = np.empty((npt, 3))
        w = self.dens_w[:, None]
        n = self._chunk()
        for s in range(0, npt, n):
            v, g, _ = self._prims(pts[s:s + n], 1)
            phi = self.dens_coef @ v
            rho[s:s + n] = (w * phi * phi).sum(0)
            for k in range(3):
                grad[s:s + n, k] = 2 * (w * phi * (self.dens_coef @ g[k])).sum(0)
        return rho, grad

    def summary(self) -> dict:
        return {
            "format": self.fmt,
            "title": self.title,
            "natom": self.natom,
            "nmo": self.nmo,
            "nprim": self.nprim,
            "electrons": round(self.nelec, 6),
            "ecp_core_electrons": int(round(float((self.atnums - self.charges).sum()))),
            "homo": self.homo(0),
            "lumo": self.lumo(0),
            "notes": list(self.notes),
        }


# ---------------------------------------------------------------------------
# Readers

_NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")


def _floats(text: str) -> list[float]:
    return [float(x.replace("D", "E").replace("d", "e")) for x in _NUM.findall(text)]


def _guess_spins(occ, energy) -> np.ndarray:
    """Spin of each MO in a .wfn file: open-shell files list alpha then beta."""
    spin = np.zeros(len(occ), int)
    if len(occ) and np.all(occ <= 1.0 + 1e-6) and np.any(occ > 0):
        # a second block starts where the orbital energy drops back
        for i in range(1, len(occ)):
            if energy[i] < energy[i - 1] - 1e-6:
                spin[i:] = 1
                break
    return spin


def read_wfn(text: str) -> Wavefunction:
    lines = text.splitlines()
    title = lines[0].strip()
    head = lines[1]
    m = re.search(r"(\d+)\s+MOL\s+ORBITALS\s+(\d+)\s+PRIMITIVES\s+(\d+)\s+NUCLEI", head, re.I)
    if not m:
        raise ValueError("not a .wfn file (second line should give MOL ORBITALS, PRIMITIVES, NUCLEI)")
    nmo, nprim, nat = map(int, m.groups())
    i = 2
    atnums, coords, charges = [], [], []
    rx = re.compile(r"^\s*([A-Za-z]+)\s*\d*\s+\(CENTRE\s*\d+\)(.*)CHARGE\s*=\s*(\S+)", re.I)
    for _ in range(nat):
        mm = rx.match(lines[i])
        if not mm:
            raise ValueError(f"could not read the atom line: {lines[i]!r}")
        sym, xyz, q = mm.groups()
        q = float(q.replace("D", "E"))
        try:
            zn = atomic_number(sym)
        except ValueError:
            zn = int(round(q))
        atnums.append(zn)
        coords.append(_floats(xyz)[:3])   # 3F12.8: numbers can touch
        charges.append(q)
        i += 1

    def ints(tag):
        nonlocal i
        vals = []
        while len(vals) < nprim:
            ln = lines[i]
            if not ln.upper().startswith(tag):
                raise ValueError(f"expected {tag} in the .wfn file")
            rest = ln[len(tag):].rstrip()
            toks = rest.split()
            if any(len(t) > 3 for t in toks) and len(rest) % 3 == 0:
                toks = [rest[k:k + 3] for k in range(0, len(rest), 3)]
            elif any(len(t) > 3 for t in toks):
                rest = rest.rjust(((len(rest) + 2) // 3) * 3)
                toks = [rest[k:k + 3] for k in range(0, len(rest), 3)]
            vals += [int(t) for t in toks if t.strip()]
            i += 1
        return vals

    centers = ints("CENTRE ASSIGNMENTS")
    types = ints("TYPE ASSIGNMENTS")
    exps: list[float] = []
    while len(exps) < nprim:
        ln = lines[i]
        if not ln.upper().startswith("EXPONENTS"):
            raise ValueError("expected EXPONENTS in the .wfn file")
        exps += _floats(ln[9:])
        i += 1
    occ, ene, coef = [], [], []
    for _ in range(nmo):
        while not lines[i].strip().upper().startswith("MO"):
            i += 1
        hl = lines[i]
        mo = re.search(r"OCC\s*NO\s*=\s*(\S+)", hl, re.I)
        me = re.search(r"ENERGY\s*=\s*(\S+)", hl, re.I)
        occ.append(float(mo.group(1).replace("D", "E")) if mo else 0.0)
        ene.append(float(me.group(1).replace("D", "E")) if me else 0.0)
        i += 1
        c: list[float] = []
        while len(c) < nprim:
            c += _floats(lines[i])
            i += 1
        coef.append(c[:nprim])
    if max(types) >= len(WFN_TYPES):
        raise ValueError("this .wfn file uses functions above h, which are not supported")
    occ_a, ene_a = np.array(occ), np.array(ene)
    return Wavefunction(
        atnums=atnums, coords=coords, charges=charges,
        prim_center=np.array(centers) - 1, prim_exp=exps,
        prim_l=[WFN_TYPES[t] for t in types], mo_coef=coef,
        mo_occ=occ_a, mo_energy=ene_a, mo_spin=_guess_spins(occ_a, ene_a),
        fmt="wfn", title=title)


def _wfx_blocks(text: str) -> dict[str, str]:
    out = {}
    for m in re.finditer(r"<([^/<>][^<>]*)>(.*?)</\1>", text, re.S):
        out.setdefault(m.group(1).strip(), m.group(2))
    return out


def read_wfx(text: str) -> Wavefunction:
    text = re.sub(r"<!--.*?-->", "", text, flags=re.S)
    b = _wfx_blocks(text)
    if "Number of Primitives" not in b:
        raise ValueError("not a .wfx file")
    nat = int(b["Number of Nuclei"].split()[0])
    atnums = [int(x) for x in b["Atomic Numbers"].split()]
    charges = _floats(b.get("Nuclear Charges", " ".join(map(str, atnums))))
    coords = np.array(_floats(b["Nuclear Cartesian Coordinates"])).reshape(nat, 3)
    centers = [int(x) for x in b["Primitive Centers"].split()]
    types = [int(x) for x in b["Primitive Types"].split()]
    exps = _floats(b["Primitive Exponents"])
    occ = np.array(_floats(b["Molecular Orbital Occupation Numbers"]))
    ene = np.array(_floats(b.get("Molecular Orbital Energies", "0 " * len(occ))))
    spins_txt = b.get("Molecular Orbital Spin Types", "")
    spins = []
    for ln in spins_txt.splitlines():
        s = ln.strip().lower()
        if not s:
            continue
        spins.append(1 if s == "beta" else 0)
    if len(spins) != len(occ):
        spins = list(_guess_spins(occ, ene))
    block = b["Molecular Orbital Primitive Coefficients"]
    parts = re.split(r"<MO Number>\s*\d+\s*</MO Number>", block)[1:]
    coef = [_floats(p) for p in parts]
    nprim = int(b["Number of Primitives"].split()[0])
    coef = [c[:nprim] for c in coef]
    wf = Wavefunction(
        atnums=atnums, coords=coords, charges=charges,
        prim_center=np.array(centers) - 1, prim_exp=exps,
        prim_l=[WFN_TYPES[t] for t in types], mo_coef=coef,
        mo_occ=occ, mo_energy=ene, mo_spin=spins, fmt="wfx",
        title=b.get("Title", "").strip())
    if "Additional Electron Density Function (EDF)" in text:
        wf.notes.append("This file has an EDF block for ECP core density, which is not added; "
                        "critical points near ECP atoms are approximate.")
    return wf


def _fchk_fields(text: str) -> dict[str, object]:
    out: dict[str, object] = {}
    lines = text.splitlines()
    i = 2
    while i < len(lines):
        ln = lines[i]
        i += 1
        if len(ln) < 44 or ln[0] == " ":
            continue
        name = ln[:40].strip()
        typ = ln[43]
        rest = ln[44:].strip()
        if rest.startswith("N="):
            n = int(rest[2:])
            vals: list = []
            if typ in "IR":
                while len(vals) < n and i < len(lines):
                    toks = lines[i].split()
                    vals += [int(t) for t in toks] if typ == "I" else [float(t.replace("D", "E")) for t in toks]
                    i += 1
                out[name] = np.array(vals, int if typ == "I" else float)
            else:
                # character/logical arrays: skip their lines
                while i < len(lines) and lines[i].startswith(" "):
                    i += 1
        else:
            try:
                out[name] = int(rest) if typ == "I" else float(rest.replace("D", "E")) if typ == "R" else rest
            except ValueError:
                out[name] = rest
    return out


def _from_shells(shells, atnums, coords, charges, c_blocks, fmt, title, candidates, dens=None):
    """Build a Wavefunction from contracted shells, trying normalisation
    conventions until the occupied orbitals come out normalised."""
    best = None
    for prim_norm, cart_norm, fix in candidates:
        rows, cols, vals, prims, nao = _expand_shells(fix(shells) if fix else shells, prim_norm, cart_norm)
        P = len(prims)
        c_all, occ, ene, spin = c_blocks
        if c_all.shape[1] != nao:
            raise ValueError(f"basis has {nao} functions but the orbitals have {c_all.shape[1]}")
        cp = _ao_to_prim(c_all, rows, cols, vals, P)
        kw = {}
        if dens is not None:
            w, u = np.linalg.eigh(dens)
            keep = np.abs(w) > 1e-10
            kw = {"dens_coef": _ao_to_prim(u[:, keep].T, rows, cols, vals, P), "dens_w": w[keep]}
        wf = Wavefunction(
            atnums=atnums, coords=coords, charges=charges,
            prim_center=[p[0] for p in prims], prim_exp=[p[1] for p in prims],
            prim_l=[p[2:] for p in prims], mo_coef=cp, mo_occ=occ, mo_energy=ene,
            mo_spin=spin, fmt=fmt, title=title, **kw)
        # check the norms of a few occupied orbitals
        occ_idx = np.where(occ > 1e-6)[0]
        sample = occ_idx[np.linspace(0, len(occ_idx) - 1, min(len(occ_idx), 12)).astype(int)] if len(occ_idx) else np.arange(min(4, len(occ)))
        norms = overlap_quadratic(wf.prim_xyz, wf.prim_exp, wf.prim_l, wf.mo_coef[sample])
        err = float(np.max(np.abs(norms - 1))) if len(norms) else 0.0
        if best is None or err < best[0]:
            best = (err, wf, (prim_norm, cart_norm, fix))
        if err < 1e-4:
            break
    err, wf, conv = best
    if err > 1e-3:
        wf.notes.append(f"Orbital normalisation is off by up to {err:.2g}; the file may use a "
                        "convention this reader does not know.")
    return wf


def read_fchk(text: str) -> Wavefunction:
    f = _fchk_fields(text)
    if "Shell types" not in f:
        raise ValueError("not a formatted checkpoint (.fchk) file")
    atnums = f["Atomic numbers"]
    coords = np.asarray(f["Current cartesian coordinates"]).reshape(-1, 3)
    charges = f.get("Nuclear charges", atnums.astype(float))
    types = f["Shell types"]
    nprim = f["Number of primitives per shell"]
    s2a = f["Shell to atom map"] - 1
    exps = f["Primitive exponents"]
    cc = f["Contraction coefficients"]
    spc = f.get("P(S=P) Contraction coefficients")
    shells: list[Shell] = []
    k = 0
    for t, n, a in zip(types, nprim, s2a):
        e, c = exps[k:k + n], cc[k:k + n]
        if t == -1:
            shells.append(Shell(a, 0, e, c, False, FCHK_CART[0]))
            shells.append(Shell(a, 1, e, spc[k:k + n], False, FCHK_CART[1]))
        else:
            l = abs(int(t))
            pure = t < -1
            cart = FCHK_CART.get(l) if l <= 3 else cart_order_xyz(l)
            shells.append(Shell(a, l, e, c, pure, None if pure else cart))
        k += n
    nbas = int(f["Number of basis functions"])
    nmo = int(f.get("Number of independent functions", nbas))
    na = int(f["Number of alpha electrons"])
    nb = int(f["Number of beta electrons"])
    ca = np.asarray(f["Alpha MO coefficients"]).reshape(nmo, nbas)
    ea = np.asarray(f["Alpha Orbital Energies"])
    if "Beta MO coefficients" in f:
        cb = np.asarray(f["Beta MO coefficients"]).reshape(nmo, nbas)
        eb = np.asarray(f["Beta Orbital Energies"])
        c_all = np.vstack([ca, cb])
        occ = np.r_[(np.arange(nmo) < na).astype(float), (np.arange(nmo) < nb).astype(float)]
        ene = np.r_[ea, eb]
        spin = np.r_[np.zeros(nmo, int), np.ones(nmo, int)]
    else:
        c_all = ca
        occ = (np.arange(nmo) < na).astype(float) + (np.arange(nmo) < nb).astype(float)
        ene = ea
        spin = np.zeros(nmo, int)
    dens = None
    notes = []
    post = [key for key in f if key.startswith("Total ") and key.endswith(" Density")
            and key != "Total SCF Density" and isinstance(f[key], np.ndarray)]
    if post:
        tri = np.asarray(f[post[0]])
        dens = np.zeros((nbas, nbas))
        dens[np.tril_indices(nbas)] = tri
        dens = dens + np.tril(dens, -1).T
        notes.append(f"Using the {post[0][6:-8]} density from the file (not the SCF orbitals).")
    candidates = [("normalized", "each", None), ("normalized", "axis", None)]
    wf = _from_shells(shells, atnums, coords, charges, (c_all, occ, ene, spin), "fchk",
                      text.splitlines()[0].strip(), candidates, dens)
    wf.notes += notes
    return wf


def _orca_fix(shells: list[Shell]) -> list[Shell]:
    out = []
    for sh in shells:
        signs = None
        if sh.pure and sh.l >= 3:
            signs = []
            for m in pure_order(sh.l):
                signs.append(-1.0 if abs(m) in (3, 4) else 1.0)
        out.append(Shell(sh.center, sh.l, sh.exps, sh.coefs, sh.pure, sh.cart, signs))
    return out


def read_molden(text: str) -> Wavefunction:
    txt = text.replace("\r", "")
    sections: dict[str, list[str]] = {}
    flags = set()
    cur = None
    for ln in txt.splitlines():
        s = ln.strip()
        m = re.match(r"^\[([^\]]+)\](.*)$", s)
        if m:
            name = m.group(1).strip().lower()
            cur = name
            sections.setdefault(cur, [])
            if name in ("5d", "5d7f", "5d10f", "7f", "9g", "10f", "6d", "15g"):
                flags.add(name)
            if m.group(2).strip():
                sections[cur].append("#unit " + m.group(2).strip())
            continue
        if cur is not None:
            sections[cur].append(ln)
    if "gto" not in sections or "mo" not in sections:
        raise ValueError("not a Molden file with [GTO] and [MO] sections")
    title = " ".join(x.strip() for x in sections.get("title", []) if x.strip())
    pure_d = bool(flags & {"5d", "5d7f", "5d10f"})
    pure_f = bool(flags & {"5d", "5d7f", "7f"})
    pure_g = "9g" in flags
    # atoms
    atom_lines = sections.get("atoms", [])
    unit = "angs"
    atnums, coords = [], []
    for ln in atom_lines:
        if ln.startswith("#unit"):
            unit = ln.split()[1].lower()
            continue
        t = ln.split()
        if len(t) >= 6:
            atnums.append(int(t[2]))
            coords.append([float(v.replace("D", "E")) for v in t[3:6]])
    coords = np.array(coords, float)
    if unit.startswith("ang"):
        coords = coords / BOHR
    charges = np.array(atnums, float)
    # basis
    shells: list[Shell] = []
    lines = [ln for ln in sections["gto"] if ln.strip()]
    i = 0
    atom = -1
    lmap = {"s": 0, "p": 1, "d": 2, "f": 3, "g": 4, "h": 5, "i": 6}
    while i < len(lines):
        t = lines[i].split()
        if len(t) >= 1 and t[0].isdigit() and (len(t) == 1 or t[1] == "0"):
            atom = int(t[0]) - 1
            i += 1
            continue
        kind = t[0].lower()
        n = int(float(t[1]))
        rows = [_floats(lines[i + 1 + j]) for j in range(n)]
        e = np.array([r[0] for r in rows])
        if kind == "sp":
            shells.append(Shell(atom, 0, e, np.array([r[1] for r in rows]), False, MOLDEN_CART[0]))
            shells.append(Shell(atom, 1, e, np.array([r[2] for r in rows]), False, MOLDEN_CART[1]))
        else:
            l = lmap[kind]
            pure = (l == 2 and pure_d) or (l == 3 and pure_f) or (l >= 4 and pure_g) or l >= 5
            cart = None if pure else MOLDEN_CART.get(l, cart_order_xyz(l))
            shells.append(Shell(atom, l, e, np.array([r[1] for r in rows]), pure, cart))
        i += 1 + n
    # orbitals
    occ, ene, spin, coefs = [], [], [], []
    cur_c: dict[int, float] | None = None
    meta = {"occ": 0.0, "ene": 0.0, "spin": 0}
    for ln in sections["mo"]:
        s = ln.strip()
        if not s:
            continue
        if "=" in s:
            if cur_c is not None and not cur_c.get("_open", False):
                coefs.append(cur_c)
                occ.append(meta["occ"])
                ene.append(meta["ene"])
                spin.append(meta["spin"])
                cur_c = None
                meta = {"occ": 0.0, "ene": 0.0, "spin": 0}
            key, _, v = s.partition("=")
            key = key.strip().lower()
            v = v.strip()
            if key.startswith("ene"):
                meta["ene"] = float(v.replace("D", "E"))
            elif key.startswith("occ"):
                meta["occ"] = float(v.replace("D", "E"))
            elif key.startswith("spin"):
                meta["spin"] = 1 if v.lower().startswith("beta") else 0
            continue
        t = s.split()
        if cur_c is None:
            cur_c = {}
        cur_c[int(t[0])] = float(t[1].replace("D", "E"))
    if cur_c:
        coefs.append(cur_c)
        occ.append(meta["occ"])
        ene.append(meta["ene"])
        spin.append(meta["spin"])
    nao = max(max(c) for c in coefs)
    c_all = np.zeros((len(coefs), nao))
    for k, c in enumerate(coefs):
        for j, v in c.items():
            c_all[k, j - 1] = v
    is_orca = "orca" in txt[:2000].lower()
    if is_orca:
        candidates = [("raw", "each", _orca_fix), ("normalized", "each", _orca_fix)]
    else:
        candidates = [("normalized", "each", None), ("normalized", "axis", None),
                      ("raw", "each", None), ("raw", "each", _orca_fix)]
    return _from_shells(shells, atnums, coords, charges,
                        (c_all, np.array(occ), np.array(ene), np.array(spin)),
                        "molden (ORCA)" if is_orca else "molden", title, candidates)


def load_bytes(data: bytes, filename: str) -> Wavefunction:
    text = data.decode("utf-8", errors="replace")
    name = filename.lower()
    if name.endswith((".fchk", ".fch", ".fck")):
        return read_fchk(text)
    if name.endswith(".wfx"):
        return read_wfx(text)
    if name.endswith(".wfn"):
        return read_wfn(text)
    if "molden" in name or name.endswith((".mold", ".molf", ".input")):
        return read_molden(text)
    # sniff
    head = text[:4000]
    if "<Number of Nuclei>" in head or "<Keywords>" in head:
        return read_wfx(text)
    if "[Molden Format]" in head or "[GTO]" in text:
        return read_molden(text)
    if "Number of atoms" in head and "Shell types" in text:
        return read_fchk(text)
    if re.search(r"MOL\s+ORBITALS", head):
        return read_wfn(text)
    raise ValueError("unknown wavefunction format: use .wfn, .wfx, .fchk or .molden")


def load(path) -> Wavefunction:
    p = Path(path)
    return load_bytes(p.read_bytes(), p.name)
