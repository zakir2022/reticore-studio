/* Reticore Studio: the Databases tab and "Search literature".
 *
 * Finds structures in PubChem, the Materials Project and the Crystallography
 * Open Database, previews them, and loads one into the builder. The searches
 * run in the Studio's own server; the Materials Project key stays there (in
 * the system keychain) and never comes back to the page.
 *
 * "Search literature" opens SciFinder-n in the browser with the user's own
 * login and puts the best identifier for the current molecule on the
 * clipboard. SciFinder-n has no open API, so nothing is read from it.
 *
 * Loaded with `defer`, so it runs after studio.js and uses its helpers.
 */
"use strict";

const DB = {
  info: null,
  source: "pubchem",
  query: { pubchem: "", mp: "", cod: "" },
  results: [], sel: null,
  preview: null,      // view model of the selected result
  origin: null,       // {formula, meta, source, id} of the last structure loaded from a database
  mini: null,         // small 3D viewer in the preview
};

function dbOpen(url) {
  if (window.pywebview && window.pywebview.api && window.pywebview.api.open_url) window.pywebview.api.open_url(url);
  else window.open(url, "_blank", "noopener");
}
async function dbCopy(text) {
  try { await navigator.clipboard.writeText(text); return true; }
  catch (e) {
    const ta = h("textarea", { style: "position:fixed;left:-9999px" }); ta.value = text;
    document.body.append(ta); ta.select();
    const ok = document.execCommand("copy"); ta.remove();
    return ok;
  }
}

// ------------------------------------------------------------------ tab shell
function dbInstall() {
  // Tab button and panel are added here so other features can add tabs to
  // index.html without clashing with this one.
  const tabBtn = h("button", { "data-tab": "databases", title: "Find a structure in PubChem, Materials Project or COD" }, "Databases");
  tabBtn.addEventListener("click", () => showTab("databases"));
  $("#tabs").append(tabBtn);
  $("#side").append(h("section", { class: "tab", id: "tab-databases" }, h("p", { class: "muted small" }, "Loading…")));

  // "Search literature" next to the structure overview
  const over = $("#tab-structure .section");
  if (over) over.append(h("div", { class: "btn-row" },
    h("button", { class: "btn small", title: "Open SciFinder-n with this molecule's CAS number, name, SMILES or formula", onclick: () => litDialog() }, "Search literature (SciFinder)…"),
    h("button", { class: "btn small", onclick: () => showTab("databases") }, "Find in databases…")));

  // Empty-window card: one more way to start
  const row = $("#empty .row");
  if (row) row.append(h("button", { class: "btn", onclick: () => { showTab("databases"); setTimeout(() => $("#db-q")?.focus(), 30); } }, "Search PubChem, MP or COD"));
}

async function dbStart() {
  dbInstall();
  try { DB.info = await api("/api/structures/info", undefined, { quiet: true }); }
  catch (e) { $("#tab-databases").innerHTML = ""; $("#tab-databases").append(h("p", { class: "muted" }, "The database search is not available in this copy of Reticore Studio.")); return; }
  dbRender();
}

function dbRender() {
  const box = $("#tab-databases");
  box.innerHTML = "";
  const src = DB.info.sources[DB.source];

  const chips = h("div", { class: "db-chips" });
  for (const [k, s] of Object.entries(DB.info.sources)) {
    chips.append(h("button", { class: `tool-chip ${k === DB.source ? "active" : ""}`, onclick: () => { DB.source = k; DB.results = []; DB.sel = null; DB.preview = null; dbRender(); } },
      h("b", {}, s.label), h("span", {}, s.kind)));
  }

  const q = h("input", { id: "db-q", class: "inp", type: "search", placeholder: `Search ${src.label}…`, value: DB.query[DB.source] || "",
    oninput: (e) => { DB.query[DB.source] = e.target.value; },
    onkeydown: (e) => { if (e.key === "Enter") dbSearch(); } });
  const examples = h("div", { class: "small muted", style: "margin-top:6px" }, "Try: ",
    ...src.examples.flatMap((x, i) => [i ? ", " : "", h("a", { href: "#", onclick: (e) => { e.preventDefault(); DB.query[DB.source] = x; q.value = x; dbSearch(); } }, x)]));

  box.append(h("div", { class: "section" },
    h("h3", {}, "Find a structure online"),
    chips,
    h("div", { class: "small muted", style: "margin:8px 0" }, src.blurb),
    DB.source === "mp" ? dbKeyRow() : null,
    h("div", { class: "db-search" }, q, h("button", { class: "btn primary", onclick: dbSearch }, "Search")),
    examples));

  const res = h("div", { class: "section", id: "db-results" });
  box.append(res);
  dbRenderResults();

  box.append(h("div", { class: "section" },
    h("h3", {}, "Search literature"),
    h("div", { class: "small muted" }, "Opens SciFinder-n in your browser with your own university login, and copies this molecule's CAS number, name, SMILES or formula so you can paste it into the search box."),
    h("div", { class: "btn-row" }, h("button", { class: "btn", onclick: () => litDialog() }, "Search literature in SciFinder…"))));

  box.append(h("p", { class: "small muted" }, "Data: PubChem (NCBI), the Materials Project (CC BY 4.0) and the Crystallography Open Database (public domain). Please cite the database and the original paper of any structure you use."));
}

function dbKeyRow() {
  const have = DB.info.mp_key;
  const where = { keychain: "saved in the system keychain", session: "used for this session only", environment: "read from MP_API_KEY" }[have];
  return h("div", { class: "db-key" },
    have ? h("span", { class: "badge ok" }, "API key") : h("span", { class: "badge warn" }, "No API key"),
    h("span", { class: "small muted" }, have ? ` ${where}` : " The Materials Project needs your own free API key."),
    h("span", { style: "margin-left:auto;display:flex;gap:4px" },
      h("button", { class: "btn small", onclick: mpKeyDialog }, have ? "Change…" : "Add key…"),
      have && have !== "environment" ? h("button", { class: "btn small", onclick: mpForgetKey }, "Remove") : null));
}

function mpKeyDialog() {
  const kc = DB.info.keychain;
  const key = h("input", { class: "inp", type: "password", id: "mp-key", autocomplete: "off", placeholder: "Paste your API key" });
  const rem = h("input", { type: "checkbox", id: "mp-remember", checked: kc.available, disabled: !kc.available });
  const body = h("div", { style: "max-width:460px" },
    h("p", { class: "small" }, "Sign in at the Materials Project, open your dashboard, and copy the API key shown there. ",
      h("a", { href: "#", onclick: (e) => { e.preventDefault(); dbOpen("https://next-gen.materialsproject.org/api"); } }, "Get my API key")),
    key,
    h("label", { class: "small", style: "display:flex;gap:6px;align-items:center;margin-top:10px" }, rem, "Remember it in the system keychain"),
    h("p", { class: "small muted" }, kc.available
      ? "The key is kept by your operating system's keychain (Windows Credential Manager, macOS Keychain, GNOME Keyring or KWallet), never in a plain file, and stays inside Studio's local server."
      : `No secure keychain is available (${kc.reason}). The key will be used for this session only.`));
  modal("Materials Project API key", body, [["Cancel", null], ["Save", async () => {
    const r = await api("/api/structures/mp-key", { key: key.value, remember: rem.checked }).catch(() => null);
    if (!r) return false;
    DB.info.mp_key = r.mp_key;
    toast(r.in_keychain ? "API key saved in the system keychain" : "API key kept for this session");
    dbRender();
  }, true]]);
}
async function mpForgetKey() {
  const r = await fetch("/api/structures/mp-key", { method: "DELETE", headers: { "X-Studio-Token": S.token || "" } }).then((x) => x.json()).catch(() => null);
  if (!r) { toast("Could not remove the key", "err"); return; }
  DB.info.mp_key = r.mp_key; toast("API key removed"); dbRender();
}

// ------------------------------------------------------------------ search and preview
async function dbSearch() {
  const q = (DB.query[DB.source] || "").trim();
  if (!q) { toast("Type something to search for", "warn"); return; }
  const out = $("#db-results");
  out.innerHTML = ""; out.append(h("div", { class: "small muted" }, `Searching ${DB.info.sources[DB.source].label}…`));
  try {
    const r = await api("/api/structures/search", { source: DB.source, query: q });
    DB.results = r.results; DB.sel = null; DB.preview = null;
  } catch (e) { DB.results = []; out.innerHTML = ""; out.append(h("div", { class: "small err-text" }, e.message)); return; }
  dbRenderResults();
}

function dbRenderResults() {
  const out = $("#db-results");
  if (!out) return;
  out.innerHTML = "";
  if (!DB.results.length) { out.style.display = DB.sel === null && !DB.query[DB.source] ? "none" : ""; if (DB.query[DB.source]) out.append(h("div", { class: "small muted" }, "No results yet.")); return; }
  out.style.display = "";
  out.append(h("h3", {}, "Results ", h("span", { class: "muted small" }, `${DB.results.length}${DB.results.length >= 25 ? "+" : ""}`)));
  DB.results.forEach((r, i) => {
    const card = h("div", { class: `site-card ${DB.sel === i ? "sel" : ""}`, onclick: () => dbSelect(i) },
      h("b", {}, r.title),
      h("div", { class: "small muted" }, [r.formula, r.details[0] && `${r.details[0][0]} ${r.details[0][1]}`].filter(Boolean).join(" · ")));
    if (DB.sel === i) card.append(dbPreviewBox(r));
    out.append(card);
  });
}

function dbPreviewBox(r) {
  const box = h("div", { class: "db-preview", onclick: (e) => e.stopPropagation() });
  const kv = h("div", { class: "kv small" });
  for (const [k, v] of r.details) if (v != null && v !== "") kv.append(h("div", {}, k), h("div", { class: k === "SMILES" || k === "InChIKey" ? "mono" : "" }, String(v)));
  box.append(kv);
  const mini = h("div", { class: "db-mini", id: "db-mini" });
  box.append(mini);
  if (DB.preview) {
    if (DB.preview.notes?.length) box.append(h("div", { class: "small warn-text" }, DB.preview.notes.join(" ")));
    box.append(h("div", { class: "small muted" }, `${DB.preview.natoms} atoms · ${DB.preview.formula}${DB.preview.pbc.some(Boolean) ? " · periodic cell" : ""}`));
  } else mini.append(h("div", { class: "small muted db-mini-msg" }, "Loading the structure…"));
  box.append(h("div", { class: "btn-row" },
    h("button", { class: "btn small primary", disabled: !DB.preview, onclick: dbLoad }, "Load into builder"),
    h("button", { class: "btn small", onclick: () => dbOpen(r.url) }, "Open web page"),
    DB.source === "pubchem" ? h("button", { class: "btn small", onclick: () => litDialog(dbOriginFrom(r, DB.preview)) }, "Literature…") : null));
  return box;
}

async function dbSelect(i) {
  if (DB.sel === i) return;
  DB.sel = i; DB.preview = null;
  dbRenderResults();
  const r = DB.results[i];
  try { DB.preview = await api("/api/structures/fetch", { source: DB.source, id: r.id }); }
  catch (e) { const m = $("#db-mini"); if (m) { m.innerHTML = ""; m.append(h("div", { class: "small err-text db-mini-msg" }, e.message)); } return; }
  if (DB.sel !== i) return;
  dbRenderResults();
  dbDrawMini();
}

function dbDrawMini() {
  const el = $("#db-mini");
  if (!el || !DB.preview || S.no3d) return;
  const m = DB.preview;
  const xyz = `${m.natoms}\n\n` + m.symbols.map((s, i) => `${s} ${m.positions[i].join(" ")}`).join("\n");
  try {
    const v = $3Dmol.createViewer(el, { backgroundColor: "#ffffff", antialias: true });
    v.addModel(xyz, "xyz");
    v.setStyle({}, { stick: { radius: 0.14 }, sphere: { scale: 0.25 } });
    if (m.pbc.some(Boolean) && m.cell) {
      const [a, b, c] = m.cell, o = [0, 0, 0];
      const add = (p, q) => p.map((x, k) => x + q[k]);
      const corners = { o, a, b, c, ab: add(a, b), ac: add(a, c), bc: add(b, c), abc: add(add(a, b), c) };
      for (const [p, q] of [["o", "a"], ["o", "b"], ["o", "c"], ["a", "ab"], ["a", "ac"], ["b", "ab"], ["b", "bc"], ["c", "ac"], ["c", "bc"], ["ab", "abc"], ["ac", "abc"], ["bc", "abc"]]) {
        const P = corners[p], Q = corners[q];
        v.addLine({ start: { x: P[0], y: P[1], z: P[2] }, end: { x: Q[0], y: Q[1], z: Q[2] }, color: "#8b9aab" });
      }
    }
    v.zoomTo(); v.render(); v.spin("y", 0.4);
    DB.mini = v;
  } catch (e) { /* the preview picture is optional */ }
}

function dbOriginFrom(r, vm) {
  return { formula: vm ? vm.formula : null, source: DB.source, id: r.id, meta: { ...r.meta, ...(vm?.origin || {}) }, title: r.title };
}

async function dbLoad() {
  const r = DB.results[DB.sel], vm = DB.preview;
  if (!vm) return;
  const m = await api("/api/model", { name: vm.name, symbols: vm.symbols, positions: vm.positions, cell: vm.cell, pbc: vm.pbc });
  DB.origin = dbOriginFrom(r, vm);
  setModel(m); draw(true);
  toast(`Loaded ${r.title} from ${DB.info.sources[DB.source].label}`);
  for (const n of vm.notes || []) toast(n, "warn");
}

// ------------------------------------------------------------------ SciFinder
function hillFormula(symbols) {
  const c = {};
  for (const s of symbols) c[s] = (c[s] || 0) + 1;
  const keys = Object.keys(c);
  const order = c.C ? ["C", ...(c.H ? ["H"] : []), ...keys.filter((k) => k !== "C" && k !== "H").sort()] : keys.sort();
  return order.map((k) => k + (c[k] > 1 ? c[k] : "")).join("");
}

function litIdentifiers(origin) {
  const ids = [];
  const m = S.model;
  // Database identifiers only describe the current structure while its formula still matches.
  const o = origin || (DB.origin && m && DB.origin.formula === m.formula ? DB.origin : null);
  if (o) {
    const meta = o.meta || {};
    if (meta.cas) ids.push(["CAS Registry Number", meta.cas, "Most exact: finds this substance and every paper that reports it."]);
    if (meta.name) ids.push(["Name", meta.name, "Searches names and synonyms."]);
    if (meta.smiles) ids.push(["SMILES", meta.smiles, "Paste into a structure search (Draw > Import SMILES) for exact and similar structures."]);
    if (meta.inchikey) ids.push(["InChIKey", meta.inchikey, null]);
  }
  if (m && m.natoms) {
    const f = o?.meta?.formula && m.pbc.some(Boolean) ? o.meta.formula : hillFormula(m.symbols);
    ids.push(["Molecular formula", f, m.pbc.some(Boolean) ? "For a crystal, the formula of the unit-cell contents (reduce it if needed)." : "Finds every substance with this formula; good for new molecules."]);
  }
  return { ids, origin: o };
}

function litDialog(origin) {
  const { ids, origin: o } = litIdentifiers(origin);
  const urlIn = h("input", { class: "inp", id: "sf-url", value: DB.info?.scifinder_url || "https://scifinder-n.cas.org/" });
  const go = async (value) => {
    const url = urlIn.value.trim() || "https://scifinder-n.cas.org/";
    if (value) await dbCopy(value);
    dbOpen(url);
    toast(value ? "Copied. Sign in to SciFinder-n and paste it into the search box." : "Opening SciFinder-n", "");
  };
  const list = h("div", {});
  if (!ids.length) list.append(h("p", { class: "small muted" }, "Load a molecule first to search for it, or open SciFinder-n and search there."));
  for (const [label, value, note] of ids) {
    list.append(h("div", { class: "site-card", style: "cursor:default" },
      h("div", { class: "small muted" }, label),
      h("div", { class: "mono", style: "word-break:break-all;margin:2px 0 4px" }, value),
      note ? h("div", { class: "small muted" }, note) : null,
      h("div", { class: "btn-row" },
        h("button", { class: "btn small primary", onclick: () => go(value) }, "Copy and open SciFinder"),
        h("button", { class: "btn small", onclick: async () => { await dbCopy(value); toast("Copied"); } }, "Copy only"))));
  }
  const body = h("div", { style: "max-width:520px" },
    o ? h("p", { class: "small" }, `From ${DB.info?.sources[o.source]?.label || o.source}: ${o.title || o.id}`) : null,
    list,
    h("details", { style: "margin-top:10px" }, h("summary", { class: "small muted" }, "SciFinder address and access"),
      h("p", { class: "small muted" }, "SciFinder-n needs a CAS account from your university or company. If your library gives a different link (for example through a proxy), put it here."),
      h("div", { class: "db-search" }, urlIn, h("button", { class: "btn small", onclick: async () => {
        const r = await api("/api/structures/settings", { scifinder_url: urlIn.value }).catch(() => null);
        if (r && DB.info) { DB.info.scifinder_url = r.scifinder_url; toast("Saved"); }
      } }, "Save"))),
    h("p", { class: "small muted" }, "SciFinder-n has no public interface for other programs, so Studio does not read from it: your search runs in your browser, under your institution's licence."));
  modal("Search literature in SciFinder-n", body, [["Close", null], ["Open SciFinder-n", () => go(null), true]]);
}

window.addEventListener("DOMContentLoaded", () => { dbStart(); });
