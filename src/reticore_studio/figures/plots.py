# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Publication figures drawn from the data the readers return.

Each ``plot_*`` function takes ``(data, opts, style)`` and returns
``(fig, table, notes)``: the matplotlib figure, the plotted numbers as
columns (for the CSV export, so every figure can be reproduced), and
plain-language notes for the window (Fermi level used, gap, broadening).
"""

from __future__ import annotations

import math

import numpy as np
from matplotlib.ticker import AutoMinorLocator, MaxNLocator

from . import physics
from .readers import band_gap
from .style import FigureStyle, new_figure, panel_label, styled

ORB_ORDER = ("s", "p", "d", "f")


def _f(opts: dict, key: str, default=None):
    v = opts.get(key, default)
    if v is None or v == "":
        return default
    return float(v)


def _label(opts: dict, key: str, default: str) -> str:
    v = opts.get(key)
    return default if v is None or str(v).strip() == "" else str(v)


def _legend(ax, style: FigureStyle, **kw):
    if style.legend and ax.get_legend_handles_labels()[0]:
        ax.legend(**{"loc": "best", **kw})


def _note_box(ax, text: str, style: FigureStyle, loc: str = "best"):
    """Small text box placed like a legend (``loc='best'`` avoids the data)."""
    from matplotlib.lines import Line2D

    old = ax.get_legend()
    lg = ax.legend([Line2D([], [], ls="none")], [text], loc=loc, handlelength=0, handletextpad=0,
                   fontsize=style.fs - 1 if style.fs - 1 >= style.preset["min_font"] else style.fs, frameon=False)
    if old is not None:
        ax.add_artist(old)
    ax.add_artist(lg)
    return lg


def _efermi(data: dict, opts: dict, notes: list[str]) -> float:
    ef = _f(opts, "efermi")
    if ef is not None:
        notes.append(f"Energies are referenced to the Fermi level you gave, E_F = {ef:.3f} eV.")
        return ef
    if data.get("efermi") is not None:
        ef = float(data["efermi"])
        notes.append(f"Energies are referenced to the Fermi level in the file, E_F = {ef:.3f} eV.")
        return ef
    notes.append("No Fermi level was found, so energies are absolute. Enter E_F to reference them.")
    return 0.0


# =========================================================================== DOS


def plot_dos(data: dict, opts: dict, style: FigureStyle):
    notes: list[str] = []
    e_abs = np.asarray(data["energy"], float)
    ref = opts.get("reference", "fermi")
    ef = _efermi(data, opts, notes) if ref == "fermi" else 0.0
    e = e_abs - ef
    lo, hi = _f(opts, "emin", -6.0), _f(opts, "emax", 4.0)
    spin = bool(data.get("spin"))
    mirror = spin and opts.get("spin_mode", "mirror") == "mirror"
    sum_spins = spin and opts.get("spin_mode") == "sum"
    smear = _f(opts, "smear_fwhm", 0.0) or 0.0
    vertical = opts.get("orientation") == "vertical"
    fill = bool(opts.get("fill", True))

    def prep(arr):
        a = np.asarray(arr, float)
        if smear > 0:
            de = float(np.mean(np.diff(e)))
            n = int(math.ceil(3 * smear / de))
            k = physics.gaussian(np.arange(-n, n + 1) * de, 0.0, smear) * de
            a = np.array([np.convolve(row, k, mode="same") for row in a])
        if sum_spins:
            a = a.sum(axis=0, keepdims=True)
        return a

    series = []  # (label, arr[spin, E])
    if opts.get("show_total", True) and data.get("total") is not None:
        series.append((_label(opts, "total_label", "Total"), prep(data["total"]), "total"))
    sel = opts.get("projections")
    pd = data.get("pdos") or {}
    if sel is None:  # default: each element's main l, plus d/f for metals
        sel = default_projections(pd)
    renames = opts.get("labels") or {}
    for key in sel:
        el, l = key.split(":")
        if el in pd and l in pd[el]:
            series.append((renames.get(key, f"{el} {l}"), prep(pd[el][l]), key))

    m = (e >= lo) & (e <= hi)
    fig, ax = new_figure(style)
    colors, dashes = style.colors(), style.dashes()
    table = {"E - E_F (eV)" if ref == "fermi" else "E (eV)": e[m]}
    with styled(style):
        ci = 0
        for label, arr, key in series:
            if key == "total":
                col, ls = ("#000000" if style.palette != "grey" else "#000000"), "-"
            else:
                col, ls = colors[ci % len(colors)], dashes[ci % len(dashes)]
                ci += 1
            for isp in range(arr.shape[0]):
                y = arr[isp][m] * (-1 if (mirror and isp == 1) else 1)
                lab = label if isp == 0 else None
                if vertical:
                    ax.plot(y, e[m], color=col, ls=ls, label=lab)
                    if fill and key != "total":
                        ax.fill_betweenx(e[m], 0, y, color=col, alpha=0.18, lw=0)
                else:
                    ax.plot(e[m], y, color=col, ls=ls, label=lab)
                    if fill and key != "total":
                        ax.fill_between(e[m], 0, y, color=col, alpha=0.18, lw=0)
                suffix = "" if arr.shape[0] == 1 else (" up" if isp == 0 else " down")
                table[f"{label}{suffix} (states/eV)"] = y
        xl = _label(opts, "xlabel", "$E - E_\\mathrm{F}$ (eV)" if ref == "fermi" else "$E$ (eV)")
        yl = _label(opts, "ylabel", "DOS (states eV$^{-1}$)")
        guide = dict(color="#555555", lw=style.lw * 0.7, ls="--", zorder=0)
        if vertical:
            ax.set_ylim(lo, hi)
            ax.set_ylabel(xl)
            ax.set_xlabel(yl)
            if ref == "fermi":
                ax.axhline(0, **guide)
            if mirror:
                ax.axvline(0, color="#000000", lw=style.lw * 0.6)
        else:
            ax.set_xlim(lo, hi)
            ax.set_xlabel(xl)
            ax.set_ylabel(yl)
            if ref == "fermi":
                ax.axvline(0, **guide)
            if mirror:
                ax.axhline(0, color="#000000", lw=style.lw * 0.6)
            else:
                ax.set_ylim(bottom=0)
        if opts.get("hide_dos_ticks", True):
            (ax.set_xticks if vertical else ax.set_yticks)([])
            (ax.xaxis if vertical else ax.yaxis).set_minor_locator(AutoMinorLocator(1))
            if vertical:
                ax.set_xticklabels([])
            else:
                ax.set_yticklabels([])
            yl2 = _label(opts, "ylabel", "DOS (arb. units)")
            (ax.set_xlabel if vertical else ax.set_ylabel)(yl2)
        if mirror:
            notes.append("Spin-down DOS is drawn below the axis.")
        if smear > 0:
            notes.append(f"Extra Gaussian smearing, FWHM = {smear:g} eV.")
        _legend(ax, style)
        panel_label(fig, ax, style)
    return fig, table, notes


def default_projections(pd: dict) -> list[str]:
    """For each element, the l with the most weight, plus d or f when they matter."""
    sel = []
    for el, d in pd.items():
        w = {l: float(np.abs(np.asarray(d[l], float)).sum()) for l in ORB_ORDER if l in d}
        if not w:
            continue
        top = max(w.values())
        main = max(w, key=w.get)
        picks = [main] + [l for l in ("d", "f") if l in w and l != main and w[l] > 0.25 * top]
        sel += [f"{el}:{l}" for l in ORB_ORDER if l in picks]
    return sel


# =========================================================================== bands


def plot_bands(data: dict, opts: dict, style: FigureStyle):
    notes: list[str] = []
    ref = opts.get("reference", "fermi")
    ef = _efermi(data, opts, notes) if ref == "fermi" else 0.0
    d = np.asarray(data["distance"], float)
    lo, hi = _f(opts, "emin", -4.0), _f(opts, "emax", 4.0)
    ticks = [float(t) for t in (opts.get("ticks") or data.get("ticks") or [])]
    labels = opts.get("tick_labels") or data.get("labels") or [""] * len(ticks)
    if isinstance(labels, str):
        labels = [s.strip() for s in labels.replace(";", ",").split(",")]
    labels = [("Γ" if s.upper() in ("G", "GAMMA", "\\GAMMA") else s) for s in labels]
    fig, ax = new_figure(style)
    colors = style.colors()
    table = {"k distance": d}
    gap = None
    if data.get("efermi") is not None or _f(opts, "efermi") is not None:
        gap = band_gap(data["bands"], ef if ref == "fermi" else (data.get("efermi") or 0.0))
    with styled(style):
        for isp, sp in enumerate(data["bands"]):
            col = colors[0] if isp == 0 else colors[1]
            ls = "-" if isp == 0 else "--"
            lab = None
            if data.get("spin"):
                lab = _label(opts, f"spin{isp + 1}_label", "Spin up" if isp == 0 else "Spin down")
            for ib, band in enumerate(sp):
                y = np.asarray(band, float) - ef
                ax.plot(d, y, color=col, ls=ls, label=lab if ib == 0 else None, lw=style.lw)
                table[f"spin{isp + 1} band{ib + 1} (eV)"] = y
        for t in ticks[1:-1]:
            ax.axvline(t, color="#000000", lw=style.lw * 0.6)
        if ref == "fermi":
            ax.axhline(0, color="#555555", lw=style.lw * 0.7, ls="--", zorder=0)
        ax.set_xlim(d[0], d[-1])
        ax.set_ylim(lo, hi)
        ax.set_xticks(ticks)
        ax.set_xticklabels(labels[: len(ticks)] + [""] * max(0, len(ticks) - len(labels)))
        ax.tick_params(axis="x", which="both", top=False, length=0)
        ax.xaxis.set_minor_locator(AutoMinorLocator(1))
        ax.set_xlabel(_label(opts, "xlabel", ""))
        ax.set_ylabel(_label(opts, "ylabel", "$E - E_\\mathrm{F}$ (eV)" if ref == "fermi" else "$E$ (eV)"))
        if gap is not None:
            if gap.get("metal"):
                notes.append("Bands cross the Fermi level: metallic along this path.")
            elif gap.get("gap") is not None:
                kind = "direct" if gap.get("direct") else "indirect"
                notes.append(f"Band gap {gap['gap']:.3f} eV ({kind}) along this path.")
                if opts.get("mark_gap", True):
                    vk, ck = gap["vbm_k"], gap["cbm_k"]
                    vb, cb = gap["vbm"] - (ef if ref == "fermi" else 0), gap["cbm"] - (ef if ref == "fermi" else 0)
                    ax.plot([d[vk]], [vb], "o", color=colors[2 % len(colors)], ms=3, zorder=5)
                    ax.plot([d[ck]], [cb], "o", color=colors[2 % len(colors)], ms=3, zorder=5)
                    if opts.get("annotate_gap", True):
                        ax.annotate(
                            f"$E_\\mathrm{{g}}$ = {gap['gap']:.2f} eV", xy=(0.98, 0.5), xycoords="axes fraction",
                            ha="right", va="center", fontsize=style.fs,
                            bbox={"boxstyle": "square,pad=0.15", "fc": "white", "ec": "none"},
                        )
        if data.get("source") in ("vasprun.xml", "EIGENVAL") and _f(opts, "efermi") is None:
            notes.append(
            "For non-self-consistent band runs, use the Fermi level of the self-consistent run "
            "(the one in a band-run vasprun.xml can be off)."
        )
        if data.get("spin"):
            _legend(ax, style)
        panel_label(fig, ax, style)
    return fig, table, notes


# =========================================================================== IR / Raman


def plot_vibrations(data: dict, opts: dict, style: FigureStyle):
    notes: list[str] = []
    mode = opts.get("mode", "ir")
    freq = np.asarray(data["freq"], float)
    imag = freq < 0
    if imag.any():
        notes.append(
            f"{int(imag.sum())} imaginary mode(s) ({', '.join(f'{abs(f):.0f}i' for f in freq[imag])} cm⁻¹) "
            "left out of the spectrum: this geometry is not a minimum."
        )
    scale = _f(opts, "scale", 1.0)
    fwhm = _f(opts, "fwhm", 10.0)
    shape = opts.get("shape", "lorentzian")
    lo, hi = _f(opts, "xmin", 400.0), _f(opts, "xmax", 4000.0)
    nu = freq[~imag] * scale
    if mode == "raman":
        if data.get("raman") is None:
            raise ValueError("this output has no Raman activities (run Freq=Raman in Gaussian, or %elprop Polar 1 with NumFreq in ORCA)")
        act = np.asarray(data["raman"], float)[~imag]
        if opts.get("raman_y", "intensity") == "intensity":
            w = physics.raman_intensity(nu, act, _f(opts, "laser_nm", 532.0), _f(opts, "temperature", 298.15))
            ydef = "Raman intensity (norm.)"
            notes.append(
                f"Raman intensities from activities with λ₀ = {_f(opts, 'laser_nm', 532.0):g} nm, "
                f"T = {_f(opts, 'temperature', 298.15):g} K."
            )
        else:
            w = act
            ydef = "Raman activity (Å$^4$ amu$^{-1}$)"
    else:
        if data.get("ir") is None:
            raise ValueError("this output has no IR intensities")
        w = np.asarray(data["ir"], float)[~imag]
        ydef = None
    grid = np.linspace(lo, hi, max(2000, int((hi - lo) / max(fwhm / 8, 0.25))))
    if mode == "ir" and opts.get("ir_y", "absorbance") == "epsilon":
        y = physics.ir(nu, w, grid, fwhm, shape)
        ydef = "$\\varepsilon$ (L mol$^{-1}$ cm$^{-1}$)"
    else:
        y = physics.broaden(grid, nu, w, fwhm, shape)
        if mode == "ir":
            ydef = "Absorbance (norm.)"
        y = y / y.max() if y.max() > 0 else y
    transmittance = mode == "ir" and opts.get("ir_y") == "transmittance"
    if transmittance:
        y = 100.0 * (1.0 - 0.9 * y / (y.max() or 1))
        ydef = "Transmittance (%)"
    fig, ax = new_figure(style)
    c = style.colors()
    with styled(style):
        ax.plot(grid, y, color=c[0], label=_label(opts, "series_label", ""))
        if opts.get("sticks", True) and not transmittance:
            ymax = (y.max() or 1)
            wm = w.max() if w.size and w.max() > 0 else 1
            sel = (nu >= lo) & (nu <= hi)
            ax.vlines(nu[sel], 0, w[sel] / wm * ymax * 0.95, color=c[1], lw=style.lw * 0.7)
        ax.set_xlim(hi, lo) if opts.get("reverse_x", True) else ax.set_xlim(lo, hi)
        if not transmittance:
            ax.set_ylim(bottom=0)
        ax.set_xlabel(_label(opts, "xlabel", "Wavenumber (cm$^{-1}$)"))
        ax.set_ylabel(_label(opts, "ylabel", ydef))
        if opts.get("show_fwhm", True):
            txt = physics.fwhm_label(fwhm, "cm$^{-1}$", shape)
            if scale != 1.0:
                txt += f"\nscaled × {scale:g}"
        if opts.get("series_label"):
            _legend(ax, style)
        if opts.get("show_fwhm", True):
            _note_box(ax, txt, style)
        panel_label(fig, ax, style)
    notes.append(f"{shape.capitalize()} broadening, FWHM {fwhm:g} cm⁻¹" + (f", frequencies scaled by {scale:g}." if scale != 1 else "."))
    return fig, {"wavenumber (cm-1)": grid, "y": y, "stick position (cm-1)": nu, "stick weight": w}, notes


# =========================================================================== UV-Vis


def plot_uvvis(data: dict, opts: dict, style: FigureStyle):
    notes: list[str] = []
    ex = [x for x in data["excitations"] if x.get("energy_ev")]
    e = np.array([x["energy_ev"] for x in ex], float)
    f = np.array([x.get("f_osc") or 0.0 for x in ex], float)
    fwhm = _f(opts, "fwhm", 0.3)
    shape = opts.get("shape", "gaussian")
    unit = opts.get("xunit", "nm")
    shift = _f(opts, "shift_ev", 0.0)
    e = e + shift
    if unit == "nm":
        lo, hi = _f(opts, "xmin", 200.0), _f(opts, "xmax", 800.0)
        xs = np.linspace(lo, hi, 2000)
        grid_ev = physics.nm_to_ev(xs)
        sx = physics.ev_to_nm(e)
        xl = "Wavelength (nm)"
    elif unit == "cm-1":
        lo, hi = _f(opts, "xmin", 12000.0), _f(opts, "xmax", 50000.0)
        xs = np.linspace(lo, hi, 2000)
        grid_ev = xs / physics.EV_TO_CM1
        sx = e * physics.EV_TO_CM1
        xl = "Wavenumber (cm$^{-1}$)"
    else:
        lo, hi = _f(opts, "xmin", 1.5), _f(opts, "xmax", 6.5)
        xs = np.linspace(lo, hi, 2000)
        grid_ev = xs
        sx = e
        xl = "Energy (eV)"
    eps = physics.uvvis(e, f, grid_ev, fwhm, shape)
    if opts.get("yunit", "epsilon") == "epsilon":
        y = eps / 1e4
        yl = "$\\varepsilon$ (10$^4$ L mol$^{-1}$ cm$^{-1}$)"
    else:
        y = eps / (eps.max() or 1)
        yl = "Absorbance (norm.)"
    fig, ax = new_figure(style)
    c = style.colors()
    with styled(style):
        ax.plot(xs, y, color=c[0], label=_label(opts, "series_label", ""))
        if opts.get("sticks", True):
            sel = (sx >= lo) & (sx <= hi) & (f > 0)
            if sel.any():
                ax2 = ax.twinx() if opts.get("f_axis", True) else None
                if ax2 is not None:
                    ax2.vlines(sx[sel], 0, f[sel], color=c[1], lw=style.lw * 0.8)
                    ax2.set_ylim(0, max(f.max() * 1.1, 1e-3))
                    ax2.set_ylabel(_label(opts, "flabel", "Oscillator strength"))
                    ax2.yaxis.set_minor_locator(AutoMinorLocator())
                    ax.tick_params(axis="y", which="both", right=False)
                    ax2.tick_params(axis="y", which="both", direction="in" if style.ticks_in else "out")
                else:
                    ymax = y.max() or 1
                    ax.vlines(sx[sel], 0, f[sel] / f.max() * ymax * 0.9, color=c[1], lw=style.lw * 0.8)
        ax.set_xlim(lo, hi)
        ax.set_ylim(bottom=0)
        ax.set_xlabel(_label(opts, "xlabel", xl))
        ax.set_ylabel(_label(opts, "ylabel", yl))
        if opts.get("series_label"):
            _legend(ax, style, loc="upper left")
        if opts.get("show_fwhm", True):
            _note_box(ax, physics.fwhm_label(fwhm, "eV", shape), style)
        panel_label(fig, ax, style)
    notes.append(
        f"{shape.capitalize()} broadening in energy, FWHM {fwhm:g} eV; ε from the oscillator strengths "
        "(∫ε dν̃ = 2.315 × 10⁸ f L mol⁻¹ cm⁻²)."
    )
    if shift:
        notes.append(f"Excitation energies shifted by {shift:+g} eV.")
    dark = int((f == 0).sum())
    if dark:
        notes.append(f"{dark} dark state(s) (f = 0), e.g. triplets, add nothing to the spectrum.")
    return fig, {xl.split(" (")[0] + f" ({unit})": xs, "y": y, "stick position": sx, "f": f}, notes


# =========================================================================== free energy


def plot_fed(data: dict, opts: dict, style: FigureStyle):
    notes: list[str] = []
    diagrams = data["diagrams"]
    fig, ax = new_figure(style)
    colors, dashes = style.colors(), style.dashes()
    n = max(len(d["steps"]) for d in diagrams)
    w = _f(opts, "level_width", 0.6)
    show_vals = opts.get("show_values", True)
    renames = opts.get("state_labels") or []
    table: dict = {}
    with styled(style):
        for j, dg in enumerate(diagrams):
            col = colors[j % len(colors)]
            ls = dashes[j % len(dashes)]
            g = [s[1] for s in dg["steps"]]
            for i, v in enumerate(g):
                ax.plot([i - w / 2, i + w / 2], [v, v], color=col, lw=style.lw * 2.4, solid_capstyle="butt",
                        label=dg.get("label") if i == 0 else None)
                if i:
                    ax.plot([i - 1 + w / 2, i - w / 2], [g[i - 1], v], color=col, lw=style.lw * 0.8, ls=(0, (2, 1.5)))
                if show_vals:
                    ax.text(i, v + 0.03 * (1 if j == 0 else -1), _minus(f"{v:.2f}"), ha="center",
                            va="bottom" if j == 0 else "top", fontsize=style.fs - 1, color=col)
            table[f"{dg.get('label', f'diagram {j + 1}')} ΔG (eV)"] = g
        labels = [s[0] for s in diagrams[0]["steps"]]
        labels = [renames[i] if i < len(renames) and renames[i] else lab for i, lab in enumerate(labels)]
        labels = [_mathify(lab) for lab in labels]
        ax.set_xticks(range(n))
        ax.set_xticklabels(labels, rotation=_f(opts, "label_rotation", 0.0) or 0,
                           ha="right" if (_f(opts, "label_rotation", 0.0) or 0) else "center")
        ax.tick_params(axis="x", which="both", length=0, top=False)
        ax.xaxis.set_minor_locator(AutoMinorLocator(1))
        ax.set_xlim(-0.6, n - 0.4)
        ax.set_ylabel(_label(opts, "ylabel", "Δ$G$ (eV)"))
        ax.set_xlabel(_label(opts, "xlabel", "Reaction coordinate"))
        ax.yaxis.set_major_locator(MaxNLocator(6))
        if data.get("U_L") is not None and opts.get("annotate_UL", True):
            pds = (data.get("potential_determining_step") or "").replace("->", "→")
            ref = "RHE" if not data.get("pH") else "SHE"
            ul = _minus(f"{data['U_L']:.2f}")
            note = f"$U_\\mathrm{{L}}$ = {ul} V vs {ref}" + (f"\nPDS: {_mathify(pds)}" if pds else "")
            if len(diagrams) > 1 and style.legend:
                lg = ax.legend(title=note, loc="best", alignment="left")
                lg.get_title().set_fontsize(lg.get_texts()[0].get_fontsize())
            else:
                _note_box(ax, note, style)
        elif len(diagrams) > 1:
            _legend(ax, style)
        lo_, hi_ = ax.get_ylim()
        pad = 0.08 * (hi_ - lo_)
        ax.set_ylim(lo_ - pad, hi_ + pad)
        panel_label(fig, ax, style)
    table["state"] = labels
    ref = "RHE" if not data.get("pH") else "SHE"
    notes.append(f"Computational hydrogen electrode: each (H⁺ + e⁻) step shifts by −eU; potentials vs {ref}.")
    return fig, table, notes


def _minus(s: str) -> str:
    """Typographic minus sign, as journals ask for."""
    return s.replace("-", "\u2212")


def _mathify(s: str) -> str:
    """Chemical-formula digits as subscripts: 'CO2' -> 'CO$_{2}$', '*NH3' -> '*NH$_{3}$'."""
    import re

    return re.sub(r"(?<=[A-Za-z)])(\d+)", r"$_{\1}$", s)


# =========================================================================== convergence


def plot_convergence(data: dict, opts: dict, style: FigureStyle):
    notes: list[str] = []
    energy = np.asarray(data["energy"], float)
    has_f = data.get("max_force") is not None
    scf = [s for s in (data.get("scf") or []) if len(s)]
    nf = len(data.get("max_force") or [])
    panels = [p for p in (opts.get("panels") or ["energy", "force", "scf"])
              if (p == "energy" and len(energy) > 1) or (p == "force" and has_f and nf > 1) or (p == "scf" and scf)]
    if not panels:
        panels = ["energy"]
    if not style.height_mm and len(panels) > 1:  # give each stacked panel a readable height
        style = FigureStyle.from_dict({**style.to_dict(), "height_mm": style.size_mm()[0] * (0.25 + 0.3 * len(panels))})
    fig, axes = new_figure(style, len(panels), 1, squeeze=False)
    axes = axes[:, 0]
    c = style.colors()
    table: dict = {"ionic step": list(range(1, len(energy) + 1)), "E (eV)": energy}
    with styled(style):
        for ax, p in zip(axes, panels):
            if p == "energy":
                rel = (energy - energy[-1]) * (1000 if opts.get("energy_unit", "meV") == "meV" else 1)
                unit = "meV" if opts.get("energy_unit", "meV") == "meV" else "eV"
                steps = np.arange(1, len(energy) + 1)
                ax.plot(steps, rel, "o-", color=c[0], ms=2.5)
                ax.set_ylabel(f"$E - E_\\mathrm{{final}}$ ({unit})")
                ax.set_xlabel("Ionic step")
                ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                table[f"E - E_final ({unit})"] = rel
            elif p == "force":
                f = np.asarray(data["max_force"], float)
                steps = np.arange(1, len(f) + 1)
                ax.semilogy(steps, f, "o-", color=c[1], ms=2.5)
                if data.get("force_threshold"):
                    ax.axhline(data["force_threshold"], color="#555555", ls="--", lw=style.lw * 0.7)
                    ax.text(1, data["force_threshold"], " threshold", va="bottom", fontsize=style.fs - 1, color="#555555")
                ax.set_ylabel("Max force (eV Å$^{-1}$)")
                ax.set_xlabel("Ionic step")
                ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                table["max force (eV/A)"] = f
            else:
                which = opts.get("scf_step", "last")
                picks = {"first": [0], "last": [len(scf) - 1], "all": list(range(len(scf)))}.get(which, [len(scf) - 1])
                for k, i in enumerate(picks):
                    s = np.clip(np.asarray(scf[i], float), 1e-12, None)
                    col = c[2 % len(c)] if len(picks) == 1 else c[k % len(c)]
                    ax.semilogy(np.arange(1, len(s) + 1), s, "o-" if len(picks) == 1 else "-", color=col, ms=2.5,
                                lw=style.lw if len(picks) == 1 else style.lw * 0.6)
                if data.get("scf_threshold"):
                    ax.axhline(data["scf_threshold"], color="#555555", ls="--", lw=style.lw * 0.7)
                ax.set_ylabel("|Δ$E$| (eV)")
                ax.set_xlabel("SCF iteration" + ("" if which == "all" else f" ({which} ionic step)"))
                ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        panel_label(fig, axes[0], style)
    notes.append(f"{data.get('program', '')}: {len(energy)} ionic step(s); final E = {energy[-1]:.6f} eV.")
    return fig, table, notes


# =========================================================================== volcano


def plot_volcano(data: dict, opts: dict, style: FigureStyle):
    notes: list[str] = []
    pts = [p for p in data["points"] if p.get("x") is not None and p.get("y") is not None]
    if not pts:
        raise ValueError("no points with both x and y values")
    x = np.array([float(p["x"]) for p in pts])
    y = np.array([float(p["y"]) for p in pts])
    groups: dict[str, list[int]] = {}
    for i, p in enumerate(pts):
        groups.setdefault(str(p.get("group") or ""), []).append(i)
    fig, ax = new_figure(style)
    colors = style.colors()
    markers = ["o", "s", "^", "D", "v", "P", "X", "h"]
    pad = 0.12 * (x.max() - x.min() or 1)
    xs = np.linspace(x.min() - pad, x.max() + pad, 400)
    with styled(style):
        line = opts.get("line", "auto")
        if line == "auto":
            line = "her" if data.get("x_key") == "dG_H" and str(data.get("y_key", "")).startswith("U_L") else "none"
        if line == "her":
            ax.plot(xs, -np.abs(xs), color="#000000", lw=style.lw, zorder=1)
            notes.append("Line: thermodynamic HER volcano, U_L = −|ΔG_H*| / e.")
        elif line == "fit":
            k = int(np.argmax(y))
            left, right = x <= x[k], x >= x[k]
            if left.sum() >= 2 and right.sum() >= 2:
                a1, b1 = np.polyfit(x[left], y[left], 1)
                a2, b2 = np.polyfit(x[right], y[right], 1)
                if abs(a1 - a2) > 1e-9:
                    xp = (b2 - b1) / (a1 - a2)
                    xl_ = xs[xs <= xp]
                    xr_ = xs[xs >= xp]
                    ax.plot(np.append(xl_, xp), a1 * np.append(xl_, xp) + b1, color="#000000", lw=style.lw, zorder=1)
                    ax.plot(np.insert(xr_, 0, xp), a2 * np.insert(xr_, 0, xp) + b2, color="#000000", lw=style.lw, zorder=1)
                    notes.append(
                        f"Fitted legs: y = {a1:.2f}x {b1:+.2f} and y = {a2:.2f}x {b2:+.2f}; apex at x = {xp:.2f}, "
                        f"y = {a1 * xp + b1:.2f}."
                    )
            else:
                notes.append("Need at least two points on each side of the best point to fit the two legs.")
        for j, (g, idx) in enumerate(groups.items()):
            ax.scatter(x[idx], y[idx], s=14, marker=markers[j % len(markers)], color=colors[j % len(colors)],
                       edgecolors="black", linewidths=style.lw * 0.5, label=g or None, zorder=3)
        if opts.get("annotate", False):
            for i, p in enumerate(pts):
                if p.get("label"):
                    ax.annotate(str(p["label"]), (x[i], y[i]), xytext=(3, 2), textcoords="offset points",
                                fontsize=style.fs - 1)
        ax.set_xlim(xs[0], xs[-1])
        ax.set_xlabel(_label(opts, "xlabel", data.get("x_label") or "Descriptor (eV)"))
        ax.set_ylabel(_label(opts, "ylabel", data.get("y_label") or "Activity"))
        if any(groups):
            _legend(ax, style, ncol=2 if len(groups) > 4 else 1)
        panel_label(fig, ax, style)
    return fig, {"label": [p.get("label", "") for p in pts], "group": [p.get("group", "") for p in pts], "x": x, "y": y}, notes


PLOTS = {
    "dos": plot_dos,
    "bands": plot_bands,
    "vibrations": plot_vibrations,
    "uvvis": plot_uvvis,
    "fed": plot_fed,
    "convergence": plot_convergence,
    "volcano": plot_volcano,
}

KINDS = {
    "dos": "Density of states / PDOS",
    "bands": "Band structure",
    "vibrations": "IR / Raman spectrum",
    "uvvis": "UV-Vis spectrum (TD-DFT)",
    "fed": "Free-energy diagram",
    "convergence": "SCF / optimisation convergence",
    "volcano": "Volcano / scaling plot",
}
