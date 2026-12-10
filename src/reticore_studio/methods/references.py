# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The reference library and its exporters (plain text, BibTeX and RIS).

Every journal reference in ``references.json`` was taken from its Crossref
record, so the DOI, authors, title, journal, volume, pages and year agree with
the publisher. Nothing here makes up a reference: the writer can only cite
keys that exist in the library.
"""

from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path

LIBRARY = Path(__file__).with_name("references.json")


@lru_cache(maxsize=1)
def library() -> dict[str, dict]:
    return json.loads(LIBRARY.read_text(encoding="utf-8"))["references"]


def get(key: str) -> dict:
    return library()[key]


# ------------------------------------------------------------------ names


def _split(author: str) -> tuple[str, str]:
    family, _, given = author.partition(",")
    return family.strip(), given.strip()


def _initials(given: str) -> str:
    """'Jens Jørgen' -> 'J. J.', 'G.-M.' -> 'G.-M.'"""
    out = []
    for part in given.replace(".", ". ").split():
        if "-" in part.strip("."):
            out.append("-".join(p.strip(".")[:1] + "." for p in part.split("-") if p.strip(".")))
        elif part.strip("."):
            out.append(part.strip(".")[:1] + ".")
    return " ".join(out)


def short_label(key: str) -> str:
    """Author-year label, e.g. 'Perdew et al., 1996'."""
    r = get(key)
    first = _split(r["authors"][0])[0] if r["authors"] else r.get("publisher", "")
    n = len(r["authors"])
    if r.get("et_al") or n > 2:
        who = f"{first} et al."
    elif n == 2:
        who = f"{first} and {_split(r['authors'][1])[0]}"
    else:
        who = first
    return f"{who}, {r['year']}"


def _pages(p: str) -> str:
    return p.replace("-", "–") if p else ""


def plain(key: str, version: str | None = None) -> str:
    """One reference in ACS-like style."""
    r = get(key)
    names = [f"{_split(a)[0]}, {_initials(_split(a)[1])}".strip(", ") for a in r["authors"]]
    who = "; ".join(names) + ("; et al." if r.get("et_al") else "")
    if r["type"] == "software":
        title = r["title"] + (f", version {version}" if version else "")
        bits = [f"{who} {title}"]
        if r.get("publisher"):
            bits.append(r["publisher"] + (f", {r['address']}" if r.get("address") else ""))
        bits.append(str(r["year"]))
        s = "; ".join(bits[:1]) + ". " + ", ".join(bits[1:]) + "."
    else:
        vol = f"{r['journal']} {r['year']}, {r['volume']}"
        s = f"{who} {r['title']}. {vol}, {_pages(r['pages'])}."
    if r.get("doi"):
        s += f" https://doi.org/{r['doi']}"
    return s


# ------------------------------------------------------------------ BibTeX

_TEX = {"&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_"}


def _tex(s: str) -> str:
    s = "".join(_TEX.get(c, c) for c in str(s))
    return s.replace("“", "``").replace("”", "''").replace("‘", "`").replace("’", "'")


def bibtex(key: str, version: str | None = None) -> str:
    r = get(key)
    authors = " and ".join(r["authors"]) + (" and others" if r.get("et_al") else "")
    if r["type"] == "software":
        fields = {
            "author": authors,
            "title": "{" + _tex(r["title"]) + "}",
            "version": version or "",
            "publisher": r.get("publisher", ""),
            "address": r.get("address", ""),
            "year": str(r["year"]),
            "doi": r.get("doi", ""),
            "url": r.get("url", "") or (f"https://doi.org/{r['doi']}" if r.get("doi") else ""),
            "note": r.get("note", ""),
        }
        kind = "software"
    else:
        fields = {
            "author": authors,
            "title": "{" + _tex(r["title"]) + "}",
            "journal": _tex(r["journal"]),
            "volume": r["volume"],
            "number": r.get("issue", ""),
            "pages": r["pages"].replace("-", "--"),
            "year": str(r["year"]),
            "doi": r["doi"],
        }
        kind = "article"
    body = ",\n".join(f"  {k:<9} = {{{v}}}" for k, v in fields.items() if v)
    return f"@{kind}{{{key},\n{body}\n}}\n"


# ------------------------------------------------------------------ RIS


def ris(key: str, version: str | None = None) -> str:
    r = get(key)
    lines = [("TY", "COMP" if r["type"] == "software" else "JOUR")]
    lines += [("AU", a) for a in r["authors"]]
    lines.append(("TI", r["title"] + (f", version {version}" if version and r["type"] == "software" else "")))
    if r["type"] == "software":
        if r.get("publisher"):
            lines.append(("PB", r["publisher"]))
        if r.get("address"):
            lines.append(("CY", r["address"]))
    else:
        lines.append(("JO", r["journal"]))
        lines.append(("VL", r["volume"]))
        if r.get("issue"):
            lines.append(("IS", r["issue"]))
        sp, _, ep = r["pages"].partition("-")
        lines.append(("SP", sp))
        if ep:
            lines.append(("EP", ep))
    lines.append(("PY", str(r["year"])))
    if r.get("doi"):
        lines.append(("DO", r["doi"]))
        lines.append(("UR", f"https://doi.org/{r['doi']}"))
    elif r.get("url"):
        lines.append(("UR", r["url"]))
    if r.get("note"):
        lines.append(("N1", r["note"]))
    lines.append(("ID", key))
    lines.append(("ER", ""))
    return "\n".join(f"{t}  - {v}".rstrip() for t, v in lines) + "\n"


def export(keys: list[str], fmt: str, versions: dict[str, str] | None = None) -> str:
    versions = versions or {}
    fn = {"bib": bibtex, "bibtex": bibtex, "ris": ris, "txt": plain}[fmt.lower()]
    sep = "\n" if fmt.lower() != "txt" else ""
    out = [fn(k, versions.get(k)) for k in keys]
    if fmt.lower() == "txt":
        return "\n".join(f"[{i}] {s}" for i, s in enumerate(out, 1)) + "\n"
    return sep.join(out)


def check_library() -> list[str]:
    """Offline sanity checks: every entry has what the exporters need."""
    problems = []
    for k, r in library().items():
        if not re.fullmatch(r"[a-z0-9]+", k):
            problems.append(f"{k}: key must be lower-case letters and digits")
        if not r.get("authors"):
            problems.append(f"{k}: no authors")
        if r["type"] == "article":
            for f in ("doi", "journal", "volume", "pages", "year", "title"):
                if not r.get(f):
                    problems.append(f"{k}: missing {f}")
            if not str(r.get("doi", "")).startswith("10."):
                problems.append(f"{k}: DOI does not start with 10.")
    return problems
