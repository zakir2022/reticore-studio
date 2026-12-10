# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The page loads every tab's script as a classic script, so they share one
global scope: two scripts that declare the same top-level name either throw
("already declared") or silently replace each other's function."""

import re
from collections import defaultdict
from pathlib import Path

STATIC = Path(__file__).resolve().parents[1] / "src" / "reticore_studio" / "static"
DECL = re.compile(r"^(?:async\s+)?(?:function\*?\s+([A-Za-z_$][\w$]*)|(?:const|let|var|class)\s+([A-Za-z_$][\w$]*))", re.M)
STRINGS = re.compile(r"//[^\n]*|/\*.*?\*/|'(?:\\.|[^'\\\n])*'|\"(?:\\.|[^\"\\\n])*\"|`(?:\\.|[^`\\])*`", re.S)


def top_level(text: str) -> str:
    """The file's text at brace depth 0 (comments and strings blanked first)."""
    text = STRINGS.sub(lambda m: re.sub(r"[^\n]", " ", m.group(0)), text)
    out, depth = [], 0
    for ch in text:
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth = max(depth - 1, 0)
        out.append(ch if depth == 0 or ch == "\n" else " ")
    return "".join(out)


def test_no_global_name_is_declared_by_two_scripts():
    owners = defaultdict(set)
    for js in sorted(STATIC.glob("*.js")):
        for m in DECL.finditer(top_level(js.read_text(encoding="utf-8"))):
            owners[m.group(1) or m.group(2)].add(js.name)
    clashes = {name: sorted(files) for name, files in owners.items() if len(files) > 1}
    assert not clashes, f"top-level names declared in more than one script: {clashes}"
