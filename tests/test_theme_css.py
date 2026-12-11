# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The light theme (theme.css, loaded after studio.css) must repaint the boxes
that studio.css draws over the 3D view on a dark background, or their dark
text ends up on a near-black bar."""

import re
from pathlib import Path

STATIC = Path(__file__).resolve().parents[1] / "src" / "reticore_studio" / "static"


def rules(css: str, selector: str) -> list[str]:
    css = re.sub(r"/\*.*?\*/", "", css, flags=re.S)
    return [body for sel, body in re.findall(r"([^{}]+)\{([^{}]*)\}", css)
            if selector in [s.strip() for s in sel.split(",")]]


def lightness(value: str) -> float:
    """Mean of the RGB channels (0-255) of a #hex or rgb()/rgba() colour."""
    m = re.search(r"#([0-9a-fA-F]{6}|[0-9a-fA-F]{3})\b", value)
    if m:
        h = m.group(1)
        h = "".join(c * 2 for c in h) if len(h) == 3 else h
        return sum(int(h[i:i + 2], 16) for i in (0, 2, 4)) / 3
    m = re.search(r"rgba?\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)", value)
    assert m, f"no colour in {value!r}"
    return sum(map(int, m.groups())) / 3


def test_studio_css_measure_box_is_dark():
    # the reason for the override below: studio.css paints the box dark
    body = " ".join(rules((STATIC / "studio.css").read_text(encoding="utf-8"), "#measure-box"))
    assert lightness(re.search(r"background:\s*([^;]+)", body).group(1)) < 60


def test_theme_repaints_measure_box_light():
    bodies = rules((STATIC / "theme.css").read_text(encoding="utf-8"), "#measure-box")
    backgrounds = [m.group(1) for b in bodies for m in re.finditer(r"background(?:-color)?:\s*([^;]+)", b)]
    assert backgrounds, "theme.css must set a background on #measure-box"
    assert lightness(backgrounds[-1]) > 200
    texts = [m.group(1) for b in rules((STATIC / "theme.css").read_text(encoding="utf-8"), "#measure-box b")
             for m in re.finditer(r"(?<![-\w])color:\s*([^;]+)", b)]
    assert texts and lightness(texts[-1]) < 80
