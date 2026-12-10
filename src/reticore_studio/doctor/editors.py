# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Small, careful editors for the input files of each program.

Every editor takes the text of an input file and returns new text with one
setting changed. They only touch the line that holds the setting (or add one
line when the setting is missing), so the rest of the file, comments and
layout included, stays exactly as the user wrote it.
"""

from __future__ import annotations

import re

NOTE = "error doctor"


# ---------------------------------------------------------------- VASP INCAR
def incar_get(text: str, key: str) -> str | None:
    for line in text.splitlines():
        body = re.split(r"[#!]", line, maxsplit=1)[0]
        for part in body.split(";"):
            m = re.match(rf"\s*{re.escape(key)}\s*=\s*(.+?)\s*$", part, re.I)
            if m:
                return m.group(1)
    return None


def incar_set(text: str, key: str, value: str) -> str:
    lines = text.splitlines()
    pat = re.compile(rf"^(\s*{re.escape(key)}\s*=\s*)(.*?)(\s*)$", re.I)
    for i, line in enumerate(lines):
        body_end = min([p for p in (line.find("#"), line.find("!")) if p >= 0], default=len(line))
        body, rest = line[:body_end], line[body_end:]
        parts = body.split(";")
        for k, part in enumerate(parts):
            m = pat.match(part)
            if m:
                parts[k] = f"{m.group(1)}{value}{m.group(3) or (' ' if rest else '')}"
                lines[i] = ";".join(parts) + rest
                return "\n".join(lines) + "\n"
    lines.append(f"{key.upper()} = {value}    # {NOTE}")
    return "\n".join(lines) + "\n"


def kpoints_gamma(text: str) -> str:
    lines = text.splitlines()
    if len(lines) >= 3 and lines[2].strip()[:1].lower() == "m":
        lines[2] = "Gamma"
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- Quantum ESPRESSO
QE_NAMELISTS = ["&CONTROL", "&SYSTEM", "&ELECTRONS", "&IONS", "&CELL"]
QE_CARDS = ("ATOMIC_SPECIES", "ATOMIC_POSITIONS", "K_POINTS", "CELL_PARAMETERS", "OCCUPATIONS",
            "CONSTRAINTS", "ATOMIC_FORCES", "ADDITIONAL_K_POINTS", "SOLVENTS", "HUBBARD")


def _qe_value(value) -> str:
    if isinstance(value, str) and not re.match(r"^(\.true\.|\.false\.|[-+0-9.eEdD]+)$", value, re.I) and not value.startswith("'"):
        return f"'{value}'"
    return str(value)


def _qe_block(lines: list[str], name: str) -> tuple[int, int] | None:
    start = None
    for i, line in enumerate(lines):
        s = line.strip()
        if start is None and s.upper().startswith(name.upper()):
            start = i
        elif start is not None and s == "/":
            return start, i
    return None


def qe_get(text: str, namelist: str, key: str) -> str | None:
    lines = text.splitlines()
    blk = _qe_block(lines, namelist)
    if not blk:
        return None
    for line in lines[blk[0]:blk[1]]:
        m = re.search(rf"(?<![\w(]){re.escape(key)}\s*=\s*([^,\n!]+)", line, re.I)
        if m:
            return m.group(1).strip().strip("'\"")
    return None


def qe_set(text: str, namelist: str, key: str, value) -> str:
    lines = text.splitlines()
    val = _qe_value(value)
    blk = _qe_block(lines, namelist)
    if blk:
        a, b = blk
        pat = re.compile(rf"((?<![\w(]){re.escape(key)}\s*=\s*)([^,\n!]+)", re.I)
        for i in range(a, b):
            if pat.search(lines[i]):
                lines[i] = pat.sub(lambda m: m.group(1) + val, lines[i], count=1)
                return "\n".join(lines) + "\n"
        lines.insert(b, f"  {key} = {val}    ! {NOTE}")
        return "\n".join(lines) + "\n"
    # the namelist is missing: put it after the namelists that come before it
    order = [n.upper() for n in QE_NAMELISTS]
    want = order.index(namelist.upper()) if namelist.upper() in order else len(order)
    at = 0
    for n in order[:want]:
        blk = _qe_block(lines, n)
        if blk:
            at = blk[1] + 1
    lines[at:at] = [namelist.upper(), f"  {key} = {val}    ! {NOTE}", "/"]
    return "\n".join(lines) + "\n"


def qe_replace_card(text: str, card: str, header: str, body: list[str]) -> str:
    lines = text.splitlines()
    start = next((i for i, l in enumerate(lines) if l.strip().upper().startswith(card)), None)
    if start is None:
        return text
    end = start + 1
    while end < len(lines) and lines[end].strip() and not lines[end].strip().upper().startswith(QE_CARDS) \
            and not lines[end].strip().startswith("&"):
        end += 1
    lines[start:end] = [header] + body
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- CP2K
def _cp2k_sections(lines: list[str]):
    """Yield (path, start, end, indent) for every &SECTION ... &END block."""
    stack: list[tuple[str, int, str]] = []
    out = []
    for i, line in enumerate(lines):
        s = line.strip()
        if not s.startswith("&"):
            continue
        word = s[1:].split()[0].upper() if len(s) > 1 else ""
        if word == "END":
            if stack:
                name, start, ind = stack.pop()
                path = "/".join([n for n, _, _ in stack] + [name])
                out.append((path, start, i, ind))
        elif word:
            stack.append((word, i, line[: len(line) - len(line.lstrip())]))
    return out


def cp2k_has(text: str, path: str) -> bool:
    return any(p == path.upper() for p, *_ in _cp2k_sections(text.splitlines()))


def cp2k_get(text: str, path: str, key: str) -> str | None:
    lines = text.splitlines()
    secs = _cp2k_sections(lines)
    for p, a, b, _ in secs:
        if p == path.upper():
            inner = [(pa, pb) for pp, pa, pb, _ in secs if pp.startswith(p + "/") and pp.count("/") == p.count("/") + 1]
            for i in range(a + 1, b):
                if any(pa <= i <= pb for pa, pb in inner):
                    continue
                t = re.split(r"[#!]", lines[i], maxsplit=1)[0].split()
                if t and t[0].upper() == key.upper():
                    return " ".join(t[1:])
    return None


def cp2k_set(text: str, path: str, key: str, value: str) -> str:
    lines = text.splitlines()
    path = path.upper()
    secs = _cp2k_sections(lines)
    hit = next(((a, b, ind) for p, a, b, ind in secs if p == path), None)
    if hit is None:
        parent, _, name = path.rpartition("/")
        if parent and not any(p == parent for p, *_ in secs):
            text = cp2k_set_section(text, parent)
            lines = text.splitlines()
            secs = _cp2k_sections(lines)
        par = next(((a, b, ind) for p, a, b, ind in secs if p == parent), None)
        if par is None:
            return text
        pind = par[2] + "  "
        lines[par[1]:par[1]] = [f"{pind}&{name}", f"{pind}  {key} {value}    # {NOTE}", f"{pind}&END {name}"]
        return "\n".join(lines) + "\n"
    a, b, ind = hit
    inner = [(pa, pb) for pp, pa, pb, _ in secs if pp.startswith(path + "/") and pp.count("/") == path.count("/") + 1]
    for i in range(a + 1, b):
        if any(pa <= i <= pb for pa, pb in inner):
            continue
        t = lines[i].split()
        if t and t[0].upper() == key.upper():
            pre = lines[i][: len(lines[i]) - len(lines[i].lstrip())]
            lines[i] = f"{pre}{t[0]} {value}"
            return "\n".join(lines) + "\n"
    lines.insert(a + 1, f"{ind}  {key} {value}    # {NOTE}")
    return "\n".join(lines) + "\n"


def cp2k_set_section(text: str, path: str, args: str = "") -> str:
    """Make sure a (possibly nested) section exists."""
    lines = text.splitlines()
    path = path.upper()
    secs = _cp2k_sections(lines)
    if any(p == path for p, *_ in secs):
        return text
    parent, _, name = path.rpartition("/")
    if parent and not any(p == parent for p, *_ in secs):
        text = cp2k_set_section(text, parent)
        lines = text.splitlines()
        secs = _cp2k_sections(lines)
    par = next(((a, b, ind) for p, a, b, ind in secs if p == parent), None)
    if par is None:
        return text
    pind = par[2] + "  "
    lines[par[1]:par[1]] = [f"{pind}&{name}{(' ' + args) if args else ''}    # {NOTE}", f"{pind}&END {name}"]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- ORCA
def orca_add_keyword(text: str, word: str) -> str:
    lines = text.splitlines()
    have = " ".join(l for l in lines if l.lstrip().startswith("!")).lower().split()
    if word.lower() in have:
        return text
    for i, l in enumerate(lines):
        if l.lstrip().startswith("!"):
            body, _, comment = l.partition("#")
            lines[i] = body.rstrip() + " " + word + (("  #" + comment) if comment else "")
            return "\n".join(lines) + "\n"
    return f"! {word}\n" + text


def orca_drop_keywords(text: str, words: list[str]) -> str:
    low = {w.lower() for w in words}
    lines = text.splitlines()
    for i, l in enumerate(lines):
        if l.lstrip().startswith("!"):
            toks = l.split()
            lines[i] = " ".join(t for t in toks if t.lower() not in low)
    return "\n".join(lines) + "\n"


def orca_set_block(text: str, block: str, key: str, value: str) -> str:
    lines = text.splitlines()
    head = re.compile(rf"^\s*%{block}\b", re.I)
    for i, l in enumerate(lines):
        if head.match(l):
            # one-line block such as "%scf MaxIter 300 end"
            if re.search(r"\bend\s*$", l, re.I) and l.strip().lower() != f"%{block.lower()}":
                inner = re.sub(rf"^\s*%{block}\s*", "", l, flags=re.I)
                inner = re.sub(r"\s*\bend\s*$", "", inner, flags=re.I)
                lines[i:i + 1] = [f"%{block}", f"  {inner}", "end"]
            j = i + 1
            while j < len(lines) and not re.match(r"^\s*end\s*$", lines[j], re.I):
                m = re.match(rf"^(\s*){re.escape(key)}\s+\S+", lines[j], re.I)
                if m:
                    lines[j] = f"{m.group(1)}{key} {value}"
                    return "\n".join(lines) + "\n"
                j += 1
            lines.insert(i + 1, f"  {key} {value}    # {NOTE}")
            return "\n".join(lines) + "\n"
    # no block yet: put it just before the coordinates
    at = next((i for i, l in enumerate(lines) if l.lstrip().startswith("*")), len(lines))
    lines[at:at] = [f"%{block}", f"  {key} {value}    # {NOTE}", "end", ""]
    return "\n".join(lines) + "\n"


def orca_maxcore(text: str) -> int | None:
    m = re.search(r"^\s*%maxcore\s+(\d+)", text, re.I | re.M)
    return int(m.group(1)) if m else None


def orca_set_maxcore(text: str, mb: int) -> str:
    if re.search(r"^\s*%maxcore\s+\d+", text, re.I | re.M):
        return re.sub(r"^(\s*%maxcore\s+)\d+", lambda m: f"{m.group(1)}{mb}", text, count=1, flags=re.I | re.M)
    lines = text.splitlines()
    at = next((i + 1 for i, l in enumerate(lines) if l.lstrip().startswith("!")), 0)
    lines.insert(at, f"%maxcore {mb}    # {NOTE}")
    return "\n".join(lines) + "\n"


def orca_charge_mult(text: str) -> tuple[int, int] | None:
    m = re.search(r"^\s*\*\s*(?:xyz|int|gzmt|xyzfile|gzmtfile)\s+(-?\d+)\s+(\d+)", text, re.I | re.M)
    return (int(m.group(1)), int(m.group(2))) if m else None


def orca_set_mult(text: str, mult: int) -> str:
    return re.sub(r"^(\s*\*\s*(?:xyz|int|gzmt|xyzfile|gzmtfile)\s+-?\d+\s+)\d+", lambda m: f"{m.group(1)}{mult}",
                  text, count=1, flags=re.I | re.M)


def orca_set_geometry(text: str, atoms: list[tuple[str, float, float, float]]) -> str:
    lines = text.splitlines()
    for i, l in enumerate(lines):
        m = re.match(r"^\s*\*\s*(xyz|xyzfile)\s+(-?\d+)\s+(\d+)", l, re.I)
        if not m:
            continue
        new = [f"* xyz {m.group(2)} {m.group(3)}"] + [f"  {s:<3s}{x:14.8f}{y:14.8f}{z:14.8f}" for s, x, y, z in atoms] + ["*"]
        if m.group(1).lower() == "xyzfile":
            lines[i:i + 1] = new
        else:
            j = i + 1
            while j < len(lines) and lines[j].strip() != "*":
                j += 1
            lines[i:j + 1] = new
        return "\n".join(lines) + "\n"
    return text


# ---------------------------------------------------------------- Gaussian
def _g_sections(lines: list[str]):
    """Index of route start/end, title, charge line and the geometry range."""
    i = 0
    while i < len(lines) and not lines[i].lstrip().startswith("#"):
        i += 1
    r0 = i
    while i < len(lines) and lines[i].strip():
        i += 1
    r1 = i  # first blank after the route
    i += 1
    while i < len(lines) and lines[i].strip():
        i += 1  # title
    i += 1
    cm = i if i < len(lines) else None
    g0 = (cm + 1) if cm is not None else None
    g1 = g0
    if g0 is not None:
        while g1 < len(lines) and lines[g1].strip():
            g1 += 1
    return r0, r1, cm, g0, g1


def _split_route(route: str) -> list[str]:
    toks, cur, depth = [], "", 0
    for ch in route:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if ch.isspace() and depth == 0:
            if cur:
                toks.append(cur)
            cur = ""
        else:
            cur += ch
    if cur:
        toks.append(cur)
    return toks


def _opts(tok: str) -> tuple[str, list[str]]:
    m = re.match(r"^([^=(]+)(?:=?\(?(.*?)\)?)?$", tok)
    name = m.group(1)
    rest = tok[len(name):]
    rest = rest[1:] if rest.startswith("=") else rest
    if rest.startswith("(") and rest.endswith(")"):
        rest = rest[1:-1]
    return name, [o for o in re.split(r",", rest) if o] if rest else []


def gaussian_route(text: str) -> str:
    lines = text.splitlines()
    r0, r1, *_ = _g_sections(lines)
    return " ".join(l.strip() for l in lines[r0:r1])


def gaussian_has(text: str, keyword: str) -> bool:
    route = gaussian_route(text)
    return any(_opts(t)[0].lower() == keyword.lower() or _opts(t)[0].lower().endswith("/" + keyword.lower())
               for t in _split_route(route))


def gaussian_option(text: str, keyword: str, option: str, value: str | None = None, drop: list[str] = ()) -> str:
    """Add ``Keyword=(option[=value])`` to the route, merging with options already there."""
    lines = text.splitlines()
    r0, r1, *_ = _g_sections(lines)
    toks = _split_route(" ".join(l.strip() for l in lines[r0:r1]))
    opt = option if value is None else f"{option}={value}"
    for k, t in enumerate(toks):
        name, opts = _opts(t)
        if name.lower() == keyword.lower():
            kept = [o for o in opts if o.split("=")[0].lower() != option.lower()
                    and o.split("=")[0].lower() not in {d.lower() for d in drop}]
            kept.append(opt)
            toks[k] = f"{name}=({','.join(kept)})" if len(kept) > 1 else f"{name}={kept[0]}"
            break
    else:
        toks.append(f"{keyword}={opt}" if "," not in opt else f"{keyword}=({opt})")
    lines[r0:r1] = [" ".join(toks)]
    out = "\n".join(lines)
    return out.rstrip("\n") + "\n\n"


def gaussian_drop(text: str, keyword: str) -> str:
    lines = text.splitlines()
    r0, r1, *_ = _g_sections(lines)
    toks = [t for t in _split_route(" ".join(l.strip() for l in lines[r0:r1])) if _opts(t)[0].lower() != keyword.lower()]
    lines[r0:r1] = [" ".join(toks)]
    return "\n".join(lines).rstrip("\n") + "\n\n"


def gaussian_charge_mult(text: str) -> tuple[int, int] | None:
    lines = text.splitlines()
    *_, cm, _, _ = _g_sections(lines)
    if cm is None or cm >= len(lines):
        return None
    t = lines[cm].replace(",", " ").split()
    try:
        return int(t[0]), int(t[1])
    except (IndexError, ValueError):
        return None


def gaussian_set_mult(text: str, mult: int) -> str:
    lines = text.splitlines()
    *_, cm, _, _ = _g_sections(lines)
    t = lines[cm].replace(",", " ").split()
    t[1] = str(mult)
    lines[cm] = " ".join(t)
    return "\n".join(lines).rstrip("\n") + "\n\n"


def gaussian_set_geometry(text: str, atoms: list[tuple[str, float, float, float]]) -> str:
    lines = text.splitlines()
    _, _, cm, g0, g1 = _g_sections(lines)
    if g0 is None:
        return text
    zmat = any(len(l.split()) not in (4, 5) for l in lines[g0:g1])
    end = g1
    if zmat and end < len(lines) - 1:  # drop the variables block of a Z-matrix as well
        k = end + 1
        while k < len(lines) and lines[k].strip():
            k += 1
        if any("=" in l or re.match(r"^\s*[A-Za-z]\w*\s+-?[\d.]+\s*$", l) for l in lines[end + 1:k]):
            end = k
    lines[g0:end] = [f" {s:<3s}{x:15.8f}{y:15.8f}{z:15.8f}" for s, x, y, z in atoms]
    return "\n".join(lines).rstrip("\n") + "\n\n"


def gaussian_ensure_blank_end(text: str) -> str:
    return text.rstrip("\n") + "\n\n"


def gaussian_link0(text: str, key: str, value: str) -> str:
    lines = text.splitlines()
    for i, l in enumerate(lines):
        if re.match(rf"^\s*%{key}\s*=", l, re.I):
            lines[i] = f"%{key}={value}"
            return "\n".join(lines).rstrip("\n") + "\n\n"
        if not l.lstrip().startswith("%"):
            break
    lines.insert(0, f"%{key}={value}")
    return "\n".join(lines).rstrip("\n") + "\n\n"


# ---------------------------------------------------------------- GAMESS
def gamess_set(text: str, group: str, key: str, value: str) -> str:
    g = group.upper().lstrip("$")
    m = re.search(rf"(^|\n)([ \t]*\${g}\b)(.*?)(\$END)", text, re.I | re.S)
    if m:
        body = m.group(3)
        pat = re.compile(rf"(?<![\w(]){re.escape(key)}\s*=\s*\S+", re.I)
        if pat.search(body):
            body = pat.sub(f"{key.upper()}={value}", body, count=1)
        else:
            body = body.rstrip() + f" {key.upper()}={value} "
        return text[: m.start(3)] + body + text[m.end(3):]
    line = f" ${g} {key.upper()}={value} $END"
    d = re.search(r"(^|\n)[ \t]*\$DATA\b", text, re.I)
    if d:
        at = d.start() + (1 if d.group(1) else 0)
        return text[:at] + line + "\n" + text[at:]
    return text.rstrip("\n") + "\n" + line + "\n"


def gamess_get(text: str, group: str, key: str) -> str | None:
    g = group.upper().lstrip("$")
    m = re.search(rf"\${g}\b(.*?)\$END", text, re.I | re.S)
    if not m:
        return None
    k = re.search(rf"(?<![\w(]){re.escape(key)}\s*=\s*(\S+)", m.group(1), re.I)
    return k.group(1) if k else None


# ---------------------------------------------------------------- Siesta fdf
def _fdf_norm(k: str) -> str:
    return re.sub(r"[._-]", "", k).lower()


def fdf_get(text: str, key: str) -> str | None:
    for line in text.splitlines():
        t = line.split("#")[0].split()
        if t and _fdf_norm(t[0]) == _fdf_norm(key):
            return " ".join(t[1:])
    return None


def fdf_set(text: str, key: str, value: str, aliases: tuple[str, ...] = ()) -> str:
    lines = text.splitlines()
    names = {_fdf_norm(k) for k in (key, *aliases)}
    for i, line in enumerate(lines):
        t = line.split("#")[0].split()
        if t and _fdf_norm(t[0]) in names:
            pre = line[: len(line) - len(line.lstrip())]
            lines[i] = f"{pre}{t[0]:<{max(18, len(t[0]) + 1)}s}{value}"
            return "\n".join(lines) + "\n"
    lines.append(f"{key:<{max(18, len(key) + 1)}s}{value}    # {NOTE}")
    return "\n".join(lines) + "\n"


def fdf_replace_block(text: str, block: str, body: list[str]) -> str:
    m = re.search(rf"(%block\s+{re.escape(block)}\s*\n)(.*?)(\n\s*%endblock)", text, re.I | re.S)
    if not m:
        return text
    return text[: m.start(2)] + "\n".join(body) + text[m.end(2):]


# ---------------------------------------------------------------- Jaguar
def jaguar_set(text: str, key: str, value: str) -> str:
    m = re.search(r"(&gen\s*\n)(.*?)(\n\s*&)", text, re.I | re.S)
    if not m:
        return f"&gen\n{key}={value}\n&\n" + text
    body = m.group(2)
    pat = re.compile(rf"^(\s*){re.escape(key)}\s*=\s*\S+", re.I | re.M)
    if pat.search(body):
        body = pat.sub(lambda k: f"{k.group(1)}{key}={value}", body, count=1)
    else:
        body = body + f"\n{key}={value}"
    return text[: m.start(2)] + body + text[m.end(2):]


def jaguar_get(text: str, key: str) -> str | None:
    m = re.search(rf"^\s*{re.escape(key)}\s*=\s*(\S+)", text, re.I | re.M)
    return m.group(1) if m else None


# ---------------------------------------------------------------- QuantumATK (Python script)
def _call_span(text: str, func: str) -> tuple[int, int] | None:
    m = re.search(rf"\b{re.escape(func)}\s*\(", text)
    if not m:
        return None
    depth, i = 0, m.end() - 1
    while i < len(text):
        if text[i] == "(":
            depth += 1
        elif text[i] == ")":
            depth -= 1
            if depth == 0:
                return m.end(), i
        i += 1
    return None


def _top_args(s: str) -> list[str]:
    out, cur, depth = [], "", 0
    for ch in s:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur)
    return [a for a in out if a.strip()]


def py_call_has(text: str, func: str) -> bool:
    return _call_span(text, func) is not None


def py_call_set(text: str, func: str, kw: str, value: str) -> str:
    span = _call_span(text, func)
    if span is None:
        return text
    a, b = span
    args = _top_args(text[a:b])
    multiline = "\n" in text[a:b]
    found = False
    for k, arg in enumerate(args):
        m = re.match(r"^(\s*)(\w+)\s*=", arg)
        if m and m.group(2) == kw:
            args[k] = f"{m.group(1)}{kw}={value}"
            found = True
    if not found:
        args.append(("\n    " if multiline else (" " if args else "")) + f"{kw}={value}")
    inner = ",".join(args)
    if multiline and not inner.endswith("\n"):
        inner = inner.rstrip() + ",\n"
    return text[:a] + inner + text[b:]
