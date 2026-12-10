# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The Databases tab: find a structure online and load it into the builder.

Three free sources are searched from the Studio's own server (the page never
talks to them directly):

* PubChem (molecules) through PUG REST. No key needed.
* Materials Project (crystals) through its API. Each user brings their own
  free API key; it is kept in the operating system's keychain, never in a
  plain file, and never sent back to the page.
* The Crystallography Open Database (crystals) through its REST interface.
  No key needed.

The tab also offers "Search literature": SciFinder-n has no open API and its
terms do not allow other programs to pull data from it, so Studio only opens
SciFinder-n in the browser (with the user's own institutional login) and puts
a CAS Registry Number, name, SMILES or formula on the clipboard to paste.
"""

from __future__ import annotations

import json
import os
import re
import urllib.error
import urllib.parse
import urllib.request

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel

from . import __version__, model
from .model import view_model

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
MP_API = "https://api.materialsproject.org"
COD = "https://www.crystallography.net/cod"
SCIFINDER_DEFAULT = "https://scifinder-n.cas.org/"

KEYRING_SERVICE = "Reticore Studio"
MP_KEY_NAME = "materials-project-api-key"
TIMEOUT = 25
MAX_RESULTS = 25

SOURCES = {
    "pubchem": {
        "label": "PubChem",
        "kind": "molecules",
        "blurb": "Over 100 million molecules. Search by name, CAS number, PubChem CID, SMILES or formula.",
        "examples": ["caffeine", "50-78-2", "CID 2244", "c1ccc2ccccc2c1", "C8H10N4O2"],
        "url": "https://pubchem.ncbi.nlm.nih.gov/",
        "needs_key": False,
    },
    "mp": {
        "label": "Materials Project",
        "kind": "crystals",
        "blurb": "Computed inorganic crystals. Search by formula (Fe2O3), elements (Fe-O) or mp-id. Needs your free API key.",
        "examples": ["TiO2", "Fe-O", "mp-149"],
        "url": "https://next-gen.materialsproject.org/",
        "needs_key": True,
    },
    "cod": {
        "label": "COD",
        "kind": "crystals",
        "blurb": "Crystallography Open Database: measured crystal structures, including MOFs and COFs. Search by formula, words or COD ID.",
        "examples": ["C6 H6", "zeolite", "1000041"],
        "url": "https://www.crystallography.net/cod/",
        "needs_key": False,
    },
}

CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")
FORMULA_RE = re.compile(r"^(?:[A-Z][a-z]?\d*)+$")
CHEMSYS_RE = re.compile(r"^[A-Z][a-z]?(?:-[A-Z][a-z]?)+$")
MPID_RE = re.compile(r"^(?:mp|mvc)-\d+$", re.I)


class SearchReq(BaseModel):
    source: str
    query: str


class FetchReq(BaseModel):
    source: str
    id: str


class KeyReq(BaseModel):
    key: str
    remember: bool = True


class SettingsReq(BaseModel):
    scifinder_url: str


# --------------------------------------------------------------------------- network


def http_get(url: str, headers: dict | None = None, data: bytes | None = None) -> bytes:
    """GET (or POST when ``data`` is given) ``url`` and return the body.

    Tests replace this function. Errors become :class:`LookupError` with a
    message fit to show the user.
    """
    hdrs = {"User-Agent": f"ReticoreStudio/{__version__}", "Accept": "*/*"}
    hdrs.update(headers or {})
    req = urllib.request.Request(url, data=data, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
            return r.read()
    except urllib.error.HTTPError as exc:
        raise LookupError(exc.code, exc.read()[:2000].decode(errors="replace")) from exc
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        reason = getattr(exc, "reason", exc)
        raise ConnectionError(f"Could not reach {urllib.parse.urlsplit(url).netloc}: {reason}") from exc


def _json(url: str, **kw) -> dict:
    return json.loads(http_get(url, **kw).decode())


# --------------------------------------------------------------------------- keychain


class Keychain:
    """The Materials Project key in the system keychain (never a plain file).

    Plain-text and "null" keyring back ends are refused, as for the Server
    window's passwords. Without a safe keychain the key can still be used for
    the current session only, held in memory.
    """

    def __init__(self, enabled: bool = True):
        self._kr = None
        self.reason = "Not enabled"
        self.session_key: str | None = None
        if not enabled:
            return
        try:
            import keyring
            from keyring.backends import fail
        except Exception:
            self.reason = "The keyring package is not installed"
            return
        try:
            kr = keyring.get_keyring()
        except Exception as exc:  # pragma: no cover - depends on the desktop
            self.reason = f"No system keychain: {exc}"
            return
        backends = getattr(kr, "backends", None) or [kr]
        safe = [b for b in backends if self._is_safe(b, fail)]
        if not safe:
            self.reason = "No secure system keychain found (on Linux, install GNOME Keyring or KWallet)"
            return
        self._kr = safe[0] if len(safe) == 1 else kr
        self.reason = ""

    @staticmethod
    def _is_safe(backend, fail) -> bool:
        if isinstance(backend, fail.Keyring):
            return False
        name = f"{type(backend).__module__}.{type(backend).__name__}".lower()
        return "plaintext" not in name and "keyrings.alt" not in name and "null" not in name

    @property
    def available(self) -> bool:
        return self._kr is not None

    def stored(self) -> str | None:
        if not self._kr:
            return None
        try:
            return self._kr.get_password(KEYRING_SERVICE, MP_KEY_NAME)
        except Exception:
            return None

    def get(self) -> str | None:
        env = os.environ.get("MP_API_KEY") or os.environ.get("PMG_MAPI_KEY")
        return self.session_key or self.stored() or env or None

    def source(self) -> str:
        if self.session_key:
            return "session"
        if self.stored():
            return "keychain"
        if os.environ.get("MP_API_KEY") or os.environ.get("PMG_MAPI_KEY"):
            return "environment"
        return ""

    def set(self, key: str, remember: bool) -> bool:
        """Keep ``key``; returns True when it went into the keychain."""
        if remember and self._kr:
            try:
                self._kr.set_password(KEYRING_SERVICE, MP_KEY_NAME, key)
                self.session_key = None
                return True
            except Exception:
                pass
        self.session_key = key
        return False

    def forget(self) -> None:
        self.session_key = None
        if self._kr:
            try:
                self._kr.delete_password(KEYRING_SERVICE, MP_KEY_NAME)
            except Exception:
                pass


def make_keychain() -> Keychain:
    """Tests replace this to avoid touching the real keychain."""
    return Keychain(enabled=os.environ.get("RETICORE_STUDIO_NO_KEYRING") != "1")


# --------------------------------------------------------------------------- settings


def _settings_path():
    from .tools import data_dir

    return data_dir() / "structure-search.json"


def load_settings() -> dict:
    try:
        data = json.loads(_settings_path().read_text(encoding="utf-8"))
    except Exception:
        data = {}
    return {"scifinder_url": data.get("scifinder_url") or SCIFINDER_DEFAULT}


def save_settings(s: dict) -> None:
    _settings_path().write_text(json.dumps(s, indent=1))


# --------------------------------------------------------------------------- PubChem

PC_PROPS = "Title,MolecularFormula,MolecularWeight,IUPACName,SMILES,InChIKey"


def pubchem_search(q: str) -> list[dict]:
    q = q.strip()
    smiles_prefix = re.match(r"smiles\s*:\s*", q, re.I)
    if smiles_prefix:
        return _pubchem_props(f"{PUBCHEM}/compound/smiles/property/{PC_PROPS}/JSON",
                              urllib.parse.urlencode({"smiles": q[smiles_prefix.end():]}).encode())
    m = re.fullmatch(r"(?:cid\s*:?\s*)?(\d+)", q, re.I)
    if m and (q.lower().startswith("cid") or not CAS_RE.match(q)):
        url = f"{PUBCHEM}/compound/cid/{m.group(1)}/property/{PC_PROPS}/JSON"
        data = None
    elif FORMULA_RE.match(q) and any(c.isdigit() for c in q) and not CAS_RE.match(q):
        url = f"{PUBCHEM}/compound/fastformula/{urllib.parse.quote(q)}/property/{PC_PROPS}/JSON?MaxRecords={MAX_RESULTS}"
        data = None
    elif _looks_like_smiles(q):
        url = f"{PUBCHEM}/compound/smiles/property/{PC_PROPS}/JSON"
        data = urllib.parse.urlencode({"smiles": q}).encode()
    else:  # names and CAS numbers
        url = f"{PUBCHEM}/compound/name/{urllib.parse.quote(q, safe='')}/property/{PC_PROPS}/JSON"
        data = None
    rows = _pubchem_props(url, data)
    if not rows and data is None and re.fullmatch(r"[A-Za-z0-9@+\-\[\]()=#$/\\%.]+", q) and "/name/" in url:
        # e.g. "CCO": not a name, but a SMILES string
        rows = _pubchem_props(f"{PUBCHEM}/compound/smiles/property/{PC_PROPS}/JSON",
                              urllib.parse.urlencode({"smiles": q}).encode())
    return rows


def _pubchem_props(url: str, data: bytes | None) -> list[dict]:
    try:
        props = _json(url, data=data)["PropertyTable"]["Properties"]
    except LookupError as exc:
        if exc.args and exc.args[0] in (400, 404):
            return []
        raise
    out = []
    for p in props[:MAX_RESULTS]:
        smiles = p.get("SMILES") or p.get("IsomericSMILES") or p.get("CanonicalSMILES") or p.get("ConnectivitySMILES")
        out.append({
            "id": str(p["CID"]),
            "title": p.get("Title") or p.get("IUPACName") or f"CID {p['CID']}",
            "formula": p.get("MolecularFormula", ""),
            "details": [
                ["PubChem CID", str(p["CID"])],
                ["Molar mass", f"{float(p['MolecularWeight']):.2f} g/mol" if p.get("MolecularWeight") else None],
                ["IUPAC name", p.get("IUPACName")],
                ["SMILES", smiles],
                ["InChIKey", p.get("InChIKey")],
            ],
            "meta": {"name": p.get("Title"), "smiles": smiles, "inchikey": p.get("InChIKey"), "cid": p["CID"]},
            "url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{p['CID']}",
        })
    return out


def _looks_like_smiles(q: str) -> bool:
    if " " in q or CAS_RE.match(q):
        return False
    return bool(re.search(r"[=#()\[\]@/\\]", q)) or bool(re.fullmatch(r"[BCNOSPFIclnosbrh0-9]+", q) and re.search(r"[a-z]\d|\d", q))


def pubchem_cas(cid: str) -> str | None:
    """The first CAS Registry Number among a compound's synonyms, if any."""
    try:
        info = _json(f"{PUBCHEM}/compound/cid/{cid}/synonyms/JSON")
        syn = info["InformationList"]["Information"][0].get("Synonym", [])
    except Exception:
        return None
    return next((s for s in syn if CAS_RE.match(s) and _cas_ok(s)), None)


def _cas_ok(cas: str) -> bool:
    digits = cas.replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    return sum(int(d) * (i + 1) for i, d in enumerate(reversed(body))) % 10 == check


def pubchem_fetch(cid: str) -> tuple[bytes, str]:
    if not cid.isdigit():
        raise ValueError("A PubChem CID is a number")
    try:
        return http_get(f"{PUBCHEM}/compound/cid/{cid}/record/SDF?record_type=3d"), "3d"
    except LookupError as exc:
        if exc.args and exc.args[0] != 404:
            raise
    return http_get(f"{PUBCHEM}/compound/cid/{cid}/record/SDF?record_type=2d"), "2d"


# --------------------------------------------------------------------------- Materials Project

MP_FIELDS = "material_id,formula_pretty,symmetry,energy_above_hull,band_gap,nsites,is_stable,theoretical"


def mp_search(q: str, key: str) -> list[dict]:
    q = q.strip().replace(" ", "")
    params = {"_fields": MP_FIELDS, "_limit": str(MAX_RESULTS), "_sort_fields": "energy_above_hull"}
    if MPID_RE.match(q):
        params["material_ids"] = q.lower()
    elif CHEMSYS_RE.match(q):
        params["chemsys"] = q
    elif FORMULA_RE.match(q):
        params["formula"] = q
    else:
        raise ValueError("Type a formula (TiO2), elements joined by dashes (Fe-O) or an mp-id (mp-149)")
    rows = _mp(f"/materials/summary/?{urllib.parse.urlencode(params)}", key)
    out = []
    for d in rows:
        sym = d.get("symmetry") or {}
        out.append({
            "id": d["material_id"],
            "title": f"{d.get('formula_pretty', '')} ({sym.get('symbol') or '?'})",
            "formula": d.get("formula_pretty", ""),
            "details": [
                ["Material ID", d["material_id"]],
                ["Space group", f"{sym.get('symbol')} ({sym.get('number')})" if sym.get("symbol") else None],
                ["Crystal system", sym.get("crystal_system")],
                ["Atoms in cell", d.get("nsites")],
                ["E above hull", f"{d['energy_above_hull']:.3f} eV/atom" if d.get("energy_above_hull") is not None else None],
                ["Band gap (PBE)", f"{d['band_gap']:.2f} eV" if d.get("band_gap") is not None else None],
                ["Stable", "yes" if d.get("is_stable") else "no"],
            ],
            "meta": {"name": d.get("formula_pretty"), "formula": d.get("formula_pretty")},
            "url": f"https://next-gen.materialsproject.org/materials/{d['material_id']}",
        })
    return out


def _mp(path: str, key: str) -> list[dict]:
    try:
        return _json(MP_API + path, headers={"X-API-KEY": key, "Accept": "application/json"}).get("data", [])
    except LookupError as exc:
        if exc.args and exc.args[0] in (401, 403):
            raise PermissionError("Materials Project did not accept the API key. Check it on your Materials Project dashboard.") from exc
        raise


def mp_fetch(mid: str, key: str):
    if not MPID_RE.match(mid):
        raise ValueError("A Materials Project ID looks like mp-149")
    rows = _mp(f"/materials/summary/?{urllib.parse.urlencode({'material_ids': mid.lower(), '_fields': 'material_id,structure'})}", key)
    if not rows or not rows[0].get("structure"):
        raise LookupError(404, f"No structure for {mid}")
    return pymatgen_dict_to_atoms(rows[0]["structure"])


def pymatgen_dict_to_atoms(d: dict):
    """A pymatgen ``Structure.as_dict()`` as ASE Atoms, without needing pymatgen."""
    from ase import Atoms

    symbols, positions = [], []
    for site in d["sites"]:
        species = site.get("species") or [{"element": site.get("label")}]
        best = max(species, key=lambda s: s.get("occu", 1))
        symbols.append(re.sub(r"[^A-Za-z]", "", best["element"]))
        positions.append(site["xyz"])
    return Atoms(symbols=symbols, positions=positions, cell=d["lattice"]["matrix"], pbc=True)


# --------------------------------------------------------------------------- COD


def cod_search(q: str) -> list[dict]:
    q = q.strip()
    if re.fullmatch(r"\d{7}", q):
        params = {"id": q}
    elif re.fullmatch(r"(?:[A-Z][a-z]?\d*\.?\d*\s*)+", q) and (len(re.findall(r"[A-Z]", q)) > 1 or any(c.isdigit() for c in q)):
        params = {"formula": hill_spaced(q)}
    else:
        params = {"text": q}
    params["format"] = "json"
    rows = _json(f"{COD}/result?{urllib.parse.urlencode(params)}")
    if isinstance(rows, dict):
        rows = rows.get("data") or []
    out = []
    for r in rows[:MAX_RESULTS]:
        cid = str(r.get("file"))
        formula = (r.get("formula") or "").strip("- ").strip()
        name = r.get("mineral") or r.get("commonname") or r.get("chemname") or formula
        cell = None
        if r.get("a"):
            cell = f"{_f(r.get('a'))}, {_f(r.get('b'))}, {_f(r.get('c'))} Å; {_f(r.get('alpha'))}, {_f(r.get('beta'))}, {_f(r.get('gamma'))}°"
        out.append({
            "id": cid,
            "title": f"{name} ({r.get('sg') or '?'})",
            "formula": formula.replace(" ", ""),
            "details": [
                ["COD ID", cid],
                ["Formula", formula],
                ["Space group", r.get("sg")],
                ["Cell", cell],
                ["Reference", ", ".join(str(x) for x in (r.get("journal"), r.get("year")) if x) or None],
                ["Title", (r.get("title") or "")[:160] or None],
            ],
            "meta": {"name": r.get("chemname") or r.get("commonname") or r.get("mineral"), "formula": formula.replace(" ", "")},
            "url": f"{COD}/{cid}.html",
        })
    return out


def _f(x) -> str:
    try:
        return f"{float(x):g}"
    except (TypeError, ValueError):
        return "?"


def hill_spaced(formula: str) -> str:
    """``C8H10N4O2`` or ``C8 H10 N4 O2`` → COD's spaced Hill notation."""
    from collections import Counter

    counts: Counter = Counter()
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", formula.replace(" ", "")):
        counts[el] += float(n) if n else 1.0
    order = (["C", "H"] if "C" in counts else []) + sorted(e for e in counts if "C" not in counts or e not in ("C", "H"))
    fmt = lambda n: str(int(n)) if n == int(n) else f"{n:g}"  # noqa: E731
    return " ".join(e + ("" if counts[e] == 1 else fmt(counts[e])) for e in order)


def cod_fetch(cid: str) -> bytes:
    if not re.fullmatch(r"\d{7}", cid):
        raise ValueError("A COD ID has seven digits")
    return http_get(f"{COD}/{cid}.cif")


# --------------------------------------------------------------------------- router


def make_router() -> APIRouter:
    r = APIRouter()
    keys = make_keychain()

    def _mp_key() -> str:
        k = keys.get()
        if not k:
            raise HTTPException(400, "Add your Materials Project API key first (free from your Materials Project dashboard).")
        return k

    def _wrap(fn):
        try:
            return fn()
        except HTTPException:
            raise
        except PermissionError as exc:
            raise HTTPException(401, str(exc)) from exc
        except ConnectionError as exc:
            raise HTTPException(502, f"{exc}. Check the internet connection.") from exc
        except LookupError as exc:
            code, msg = (exc.args + (None, None))[:2]
            if code == 404:
                raise HTTPException(404, "Not found in this database") from exc
            raise HTTPException(502, f"The database answered with an error ({code}). Try again later.") from exc
        except ValueError as exc:
            raise HTTPException(400, str(exc)) from exc

    @r.get("/api/structures/info")
    def info():
        return {
            "sources": SOURCES,
            "mp_key": keys.source(),
            "keychain": {"available": keys.available, "reason": keys.reason},
            **load_settings(),
        }

    @r.post("/api/structures/search")
    def search(req: SearchReq):
        q = req.query.strip()
        if not q:
            raise HTTPException(400, "Type something to search for")
        if req.source == "pubchem":
            rows = _wrap(lambda: pubchem_search(q))
        elif req.source == "mp":
            k = _mp_key()
            rows = _wrap(lambda: mp_search(q, k))
        elif req.source == "cod":
            rows = _wrap(lambda: cod_search(q))
        else:
            raise HTTPException(400, f"Unknown database {req.source!r}")
        return {"results": rows}

    @r.post("/api/structures/fetch")
    def fetch(req: FetchReq):
        notes = []
        meta: dict = {"source": req.source, "id": req.id}
        if req.source == "pubchem":
            data, dim = _wrap(lambda: pubchem_fetch(req.id))
            if dim == "2d":
                notes.append("PubChem has no 3D conformer for this compound, so the flat 2D drawing was loaded. Clean it up before a calculation.")
            atoms = _read(f"CID_{req.id}.sdf", data)
            meta["cas"] = pubchem_cas(req.id)
            name = f"CID_{req.id}"
        elif req.source == "mp":
            k = _mp_key()
            atoms = _wrap(lambda: mp_fetch(req.id, k))
            name = req.id
        elif req.source == "cod":
            data = _wrap(lambda: cod_fetch(req.id))
            atoms = _read(f"COD_{req.id}.cif", data)
            name = f"COD_{req.id}"
        else:
            raise HTTPException(400, f"Unknown database {req.source!r}")
        vm = view_model(atoms, name)
        vm["notes"] = notes
        vm["origin"] = meta
        return vm

    @r.post("/api/structures/mp-key")
    def set_key(req: KeyReq):
        k = req.key.strip()
        if not re.fullmatch(r"[A-Za-z0-9_\-]{16,64}", k):
            raise HTTPException(400, "That does not look like a Materials Project API key")
        in_keychain = keys.set(k, req.remember)
        return {"mp_key": keys.source(), "in_keychain": in_keychain}

    @r.delete("/api/structures/mp-key")
    def forget_key():
        keys.forget()
        return {"mp_key": keys.source()}

    @r.post("/api/structures/settings")
    def settings(req: SettingsReq):
        url = req.scifinder_url.strip() or SCIFINDER_DEFAULT
        if urllib.parse.urlsplit(url).scheme != "https":
            raise HTTPException(400, "The SciFinder address must start with https://")
        s = load_settings()
        s["scifinder_url"] = url
        save_settings(s)
        return s

    return r


def _read(filename: str, data: bytes):
    try:
        return model.read_upload(filename, data)
    except Exception as exc:
        raise HTTPException(502, f"Could not read the downloaded structure: {exc}") from exc
