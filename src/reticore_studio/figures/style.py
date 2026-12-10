# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Journal styling and export for publication figures.

This module needs only matplotlib and the standard library, so any part of
Studio (or another tool) can use it on its own::

    from reticore_studio.figures.style import FigureStyle, new_figure, export

    style = FigureStyle(journal="acs", width="single", palette="okabe-ito")
    fig, ax = new_figure(style)
    ax.plot(x, y, color=style.colors()[0])
    data = export(fig, "tiff")          # bytes, 600 dpi, LZW-compressed

Widths and font sizes follow each publisher's artwork instructions
(checked December 2026):

* ACS: single column up to 3.33 in (240 pt), double column 4.17-7 in;
  Helvetica or Arial, lettering no smaller than 4.5 pt, lines no thinner
  than 0.5 pt.
* RSC: 8.3 cm single, 17.1 cm double; Arial or Helvetica 7 pt; 600 dpi TIFF.
* Elsevier: 90 mm single, 140 mm 1.5 column, 190 mm double; 7 pt text,
  sub- and superscripts no smaller than 6 pt.
* Wiley: 8.4 cm one column, 17.8 cm two columns; 7-8 pt sans serif.
* Nature: 89 mm single, 120 or 136 mm 1.5 column, 183 mm double; text 5-7 pt,
  panel letters 8 pt bold.
"""

from __future__ import annotations

import io
import warnings
from dataclasses import asdict, dataclass, field

import matplotlib

matplotlib.use("Agg")  # no window: figures are only ever written to bytes

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402

MM_PER_IN = 25.4

#: Publisher presets. Widths in mm; sizes in pt.
JOURNALS: dict[str, dict] = {
    "acs": {
        "label": "ACS (JACS, ACS Catal., J. Phys. Chem.)",
        "widths": {"single": 84.6, "double": 177.8},
        "font_size": 7.0, "label_size": 8.0, "min_font": 4.5, "line_width": 0.75, "min_line": 0.5,
        "panel_size": 9.0,
    },
    "rsc": {
        "label": "RSC (Chem. Sci., J. Mater. Chem. A, PCCP)",
        "widths": {"single": 83.0, "double": 171.0},
        "font_size": 7.0, "label_size": 8.0, "min_font": 6.0, "line_width": 0.75, "min_line": 0.5,
        "panel_size": 9.0,
    },
    "elsevier": {
        "label": "Elsevier (J. Catal., Appl. Catal. B, Chem. Eng. J.)",
        "widths": {"single": 90.0, "onehalf": 140.0, "double": 190.0},
        "font_size": 7.0, "label_size": 8.0, "min_font": 6.0, "line_width": 0.75, "min_line": 0.5,
        "panel_size": 9.0,
    },
    "wiley": {
        "label": "Wiley (Angew. Chem., Adv. Mater., ChemSusChem)",
        "widths": {"single": 84.0, "double": 178.0},
        "font_size": 7.0, "label_size": 8.0, "min_font": 6.0, "line_width": 0.75, "min_line": 0.5,
        "panel_size": 9.0,
    },
    "nature": {
        "label": "Nature portfolio (Nat. Catal., Nat. Commun.)",
        "widths": {"single": 89.0, "onehalf": 136.0, "double": 183.0},
        "font_size": 6.0, "label_size": 7.0, "min_font": 5.0, "line_width": 0.6, "min_line": 0.5,
        "panel_size": 8.0,
    },
}

#: Colour-blind-safe qualitative palettes.
PALETTES: dict[str, dict] = {
    "okabe-ito": {
        "label": "Okabe-Ito (8 colours)",
        "colors": ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000"],
    },
    "tol-bright": {
        "label": "Paul Tol bright",
        "colors": ["#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB"],
    },
    "tol-muted": {
        "label": "Paul Tol muted",
        "colors": ["#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677", "#882255", "#AA4499"],
    },
    "tol-high-contrast": {
        "label": "Paul Tol high contrast (also prints in grey)",
        "colors": ["#004488", "#DDAA33", "#BB5566", "#000000"],
    },
    "grey": {
        "label": "Greyscale",
        "colors": ["#000000", "#555555", "#888888", "#AAAAAA", "#333333", "#777777"],
    },
}

#: Line styles used with the greyscale palette so series stay distinguishable.
DASHES = ["-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1)), (0, (1, 1))]

#: Fonts tried in order. Liberation Sans and Nimbus Sans have Arial/Helvetica metrics.
SANS = ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "Nimbus Sans L", "TeX Gyre Heros", "DejaVu Sans"]

FORMATS = {
    "svg": "image/svg+xml",
    "pdf": "application/pdf",
    "png": "image/png",
    "tiff": "image/tiff",
}


@dataclass
class FigureStyle:
    """How a figure looks. Every field can be changed by the user."""

    journal: str = "acs"
    width: str = "single"          # a key of the journal's widths, or "custom"
    width_mm: float | None = None  # used when width is "custom"
    height_mm: float | None = None  # default: width x aspect
    aspect: float = 0.75
    palette: str = "okabe-ito"
    font: str = "Arial"
    font_size: float | None = None   # default: the journal's
    line_width: float | None = None  # default: the journal's
    dpi: int = 600
    ticks_in: bool = True
    minor_ticks: bool = True
    frame: bool = True               # all four spines
    legend: bool = True
    panel_label: str = ""            # e.g. "a" or "(a)"
    extra: dict = field(default_factory=dict)

    @classmethod
    def from_dict(cls, d: dict | None) -> FigureStyle:
        d = dict(d or {})
        known = {k: d.pop(k) for k in list(d) if k in cls.__dataclass_fields__}
        st = cls(**known)
        st.extra.update(d)
        if st.journal not in JOURNALS:
            raise ValueError(f"unknown journal preset {st.journal!r}")
        if st.palette not in PALETTES:
            raise ValueError(f"unknown palette {st.palette!r}")
        return st

    def to_dict(self) -> dict:
        return asdict(self)

    # ---------------------------------------------------------------- sizes
    @property
    def preset(self) -> dict:
        return JOURNALS[self.journal]

    def size_mm(self) -> tuple[float, float]:
        if self.width == "custom":
            if not self.width_mm:
                raise ValueError("give a width in mm for a custom size")
            w = float(self.width_mm)
        else:
            widths = self.preset["widths"]
            w = widths.get(self.width) or widths["single"]
        h = float(self.height_mm) if self.height_mm else w * self.aspect
        if not (20 <= w <= 300 and 15 <= h <= 300):
            raise ValueError("figure size must be 20-300 mm wide and 15-300 mm tall")
        return w, h

    def size_in(self) -> tuple[float, float]:
        w, h = self.size_mm()
        return w / MM_PER_IN, h / MM_PER_IN

    @property
    def fs(self) -> float:
        return float(self.font_size or self.preset["font_size"])

    @property
    def lw(self) -> float:
        return float(self.line_width or self.preset["line_width"])

    def colors(self) -> list[str]:
        return list(PALETTES[self.palette]["colors"])

    def dashes(self) -> list:
        return DASHES if self.palette == "grey" else ["-"] * len(DASHES)

    def warnings(self) -> list[str]:
        """Plain-language notes where the chosen style breaks the journal's rules."""
        p, out = self.preset, []
        if self.fs < p["min_font"]:
            out.append(f"Text at {self.fs:g} pt is below the {p['min_font']:g} pt minimum for this journal.")
        if self.fs - 1 < p["min_font"]:
            out.append(f"Tick labels ({self.fs - 1:g} pt) are below the {p['min_font']:g} pt minimum.")
        if self.lw < p["min_line"]:
            out.append(f"Lines at {self.lw:g} pt are thinner than the {p['min_line']:g} pt minimum for this journal.")
        w, _ = self.size_mm()
        if self.width == "custom" and w > max(p["widths"].values()) + 0.1:
            out.append(f"{w:g} mm is wider than this journal's widest column ({max(p['widths'].values()):g} mm).")
        return out


def resolve_font(name: str) -> str:
    """The first available font, starting with ``name`` and then the sans list."""
    have = {f.name for f in font_manager.fontManager.ttflist}
    for cand in [name, *SANS]:
        if cand in have:
            return cand
    return "DejaVu Sans"


def rc(style: FigureStyle) -> dict:
    """matplotlib settings for ``style``."""
    fs, lw = style.fs, style.lw
    font = resolve_font(style.font)
    return {
        "font.family": "sans-serif",
        "font.sans-serif": [font, *SANS],
        "font.size": fs,
        "axes.labelsize": fs,
        "axes.titlesize": fs,
        "xtick.labelsize": fs - 1 if fs - 1 >= style.preset["min_font"] else fs,
        "ytick.labelsize": fs - 1 if fs - 1 >= style.preset["min_font"] else fs,
        "legend.fontsize": fs - 1 if fs - 1 >= style.preset["min_font"] else fs,
        "legend.frameon": False,
        "legend.handlelength": 1.6,
        "mathtext.fontset": "custom",
        "mathtext.rm": font,
        "mathtext.it": f"{font}:italic",
        "mathtext.bf": f"{font}:bold",
        "mathtext.sf": font,
        "mathtext.cal": font,
        "mathtext.default": "regular",
        "axes.linewidth": max(lw * 0.8, style.preset["min_line"]),
        "lines.linewidth": lw,
        "lines.markersize": 3.5,
        "patch.linewidth": max(lw * 0.8, style.preset["min_line"]),
        "xtick.major.width": max(lw * 0.8, style.preset["min_line"]),
        "ytick.major.width": max(lw * 0.8, style.preset["min_line"]),
        "xtick.minor.width": max(lw * 0.6, style.preset["min_line"] * 0.8),
        "ytick.minor.width": max(lw * 0.6, style.preset["min_line"] * 0.8),
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.minor.size": 1.7,
        "ytick.minor.size": 1.7,
        "xtick.direction": "in" if style.ticks_in else "out",
        "ytick.direction": "in" if style.ticks_in else "out",
        "xtick.top": style.frame and style.ticks_in,
        "ytick.right": style.frame and style.ticks_in,
        "xtick.minor.visible": style.minor_ticks,
        "ytick.minor.visible": style.minor_ticks,
        "axes.spines.top": style.frame,
        "axes.spines.right": style.frame,
        "axes.prop_cycle": matplotlib.cycler(color=style.colors()),
        "axes.unicode_minus": True,
        "figure.dpi": 100,
        "savefig.dpi": style.dpi,
        "savefig.facecolor": "white",
        "svg.fonttype": "none",   # text stays text: editable in Illustrator or Inkscape
        "pdf.fonttype": 42,       # TrueType: editable and accepted by journal checkers
        "ps.fonttype": 42,
    }


def new_figure(style: FigureStyle, nrows: int = 1, ncols: int = 1, **kw):
    """A figure at the journal size with the style applied. Returns ``(fig, axes)``."""
    with plt.rc_context(rc(style)):
        fig, axes = plt.subplots(nrows, ncols, figsize=style.size_in(), layout="constrained", **kw)
    fig._reticore_rc = rc(style)  # re-applied when the figure is saved
    return fig, axes


def styled(style: FigureStyle):
    """Context manager: draw inside it so ticks, fonts and lines use ``style``."""
    return plt.rc_context(rc(style))


def panel_label(fig, ax, style: FigureStyle) -> None:
    if not style.panel_label:
        return
    ax.text(
        -0.02, 1.02, style.panel_label, transform=ax.transAxes, ha="right", va="bottom",
        fontsize=style.preset["panel_size"], fontweight="bold",
    )


def export(fig, fmt: str, dpi: int | None = None) -> bytes:
    """Write ``fig`` as SVG, PDF, PNG or TIFF and close it.

    PNG and TIFF are written at ``dpi`` (default: the style's, 600) on a white
    background; TIFF is RGB with LZW compression, as journals ask for.
    """
    fmt = fmt.lower().lstrip(".")
    if fmt == "tif":
        fmt = "tiff"
    if fmt not in FORMATS:
        raise ValueError(f"export format must be one of {', '.join(FORMATS)}")
    buf = io.BytesIO()
    params = getattr(fig, "_reticore_rc", {})
    dpi = int(dpi or params.get("savefig.dpi", 600))
    with plt.rc_context(params), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        kw: dict = {"format": fmt, "dpi": dpi, "facecolor": "white"}
        if fmt == "tiff":
            kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        if fmt == "pdf":
            kw["metadata"] = {"Creator": "Reticore Studio", "Producer": None}
        if fmt == "svg":
            kw["metadata"] = {"Creator": "Reticore Studio", "Date": None}
        fig.savefig(buf, **kw)
    plt.close(fig)
    data = buf.getvalue()
    if fmt == "tiff":
        data = _tiff_rgb(data, dpi)
    return data


def _tiff_rgb(data: bytes, dpi: int) -> bytes:
    """Flatten matplotlib's RGBA TIFF to RGB (some journal checkers reject alpha)."""
    try:
        from PIL import Image
    except ImportError:  # pragma: no cover - Pillow ships with matplotlib
        return data
    im = Image.open(io.BytesIO(data))
    if im.mode != "RGB":
        bg = Image.new("RGB", im.size, "white")
        bg.paste(im, mask=im.split()[-1] if im.mode == "RGBA" else None)
        im = bg
    out = io.BytesIO()
    im.save(out, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
    return out.getvalue()


def options() -> dict:
    """Presets and palettes for the Studio window."""
    return {
        "journals": {
            k: {"label": v["label"], "widths": v["widths"], "font_size": v["font_size"],
                "line_width": v["line_width"], "min_font": v["min_font"]}
            for k, v in JOURNALS.items()
        },
        "palettes": {k: v for k, v in PALETTES.items()},
        "formats": list(FORMATS),
        "fonts": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    }
