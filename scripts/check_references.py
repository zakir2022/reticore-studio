# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Check the Methods paragraph reference library against Crossref and DataCite.

Run with network access:

    python scripts/check_references.py

For every reference with a DOI it fetches the registry record and compares the
first author, year, volume and first page with the library entry. It prints one
line per reference and exits non-zero if anything disagrees or a DOI does not
resolve.
"""

from __future__ import annotations

import json
import sys
import urllib.error
import urllib.request
from pathlib import Path

LIB = Path(__file__).resolve().parents[1] / "src" / "reticore_studio" / "methods" / "references.json"


def fetch(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "reticore-studio-reference-check"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)


def check(key: str, ref: dict) -> list[str]:
    doi = ref["doi"]
    if doi.startswith("10.5281/zenodo"):
        rec = fetch(f"https://api.datacite.org/dois/{doi}")["data"]["attributes"]
        fam = rec["creators"][0].get("familyName", "")
        probs = [] if fam == ref["authors"][0].split(",")[0] else [f"first author {fam!r}"]
        return probs
    m = fetch(f"https://api.crossref.org/works/{doi}")["message"]
    probs = []
    fam = (m.get("author") or [{}])[0].get("family", "")
    if fam.lower() != ref["authors"][0].split(",")[0].strip().lower():
        probs.append(f"first author {fam!r}")
    if str(m.get("volume", "")) != str(ref.get("volume", "")):
        probs.append(f"volume {m.get('volume')!r}")
    page = str(m.get("page") or m.get("article-number") or "").split("-")[0]
    if page and page != str(ref.get("pages", "")).split("-")[0]:
        probs.append(f"first page {page!r}")
    years = {p[0] for k in ("issued", "published-print", "published-online") for p in m.get(k, {}).get("date-parts", []) if p}
    if ref["year"] not in years:
        probs.append(f"year {sorted(years)}")
    return probs


def main() -> int:
    lib = json.loads(LIB.read_text(encoding="utf-8"))["references"]
    bad = 0
    for key, ref in lib.items():
        if not ref.get("doi"):
            print(f"--   {key}: no DOI (software without one)")
            continue
        try:
            probs = check(key, ref)
        except (urllib.error.URLError, KeyError, IndexError) as exc:
            probs = [f"lookup failed: {exc}"]
        bad += bool(probs)
        print(f"{'OK ' if not probs else 'BAD'}  {key}: {ref['doi']}" + (f"  ({'; '.join(probs)})" if probs else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
