/* Reticore Studio front end.
 *
 * The page keeps the current structure (`S.model`) and an undo history; all
 * chemistry happens in the Python server, reached through `api()`.
 */
"use strict";

// ------------------------------------------------------------------ state
const S = {
  token: null,
  info: null,
  model: null,          // view model from the server
  undo: [], redo: [],
  sel: new Set(),       // selected atom indices
  picks: [],            // measurement picks
  mode: "select",       // select | measure | add | erase
  element: "C",
  style: "ballstick",
  labels: false,
  showCell: true,
  ghosts: true,         // draw image atoms for bonds that cross the cell
  light: false,
  sites: [], siteSel: null,
  metal: null,          // {index, normal, element, ox, charge}
  program: "orca",
  files: null, fileTab: null,
  result: null,
};

const $ = (q, el = document) => el.querySelector(q);
const $$ = (q, el = document) => [...el.querySelectorAll(q)];
const h = (tag, attrs = {}, ...kids) => {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k === "class") e.className = v;
    else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (v !== false && v != null) e.setAttribute(k, v === true ? "" : v);
  }
  for (const k of kids.flat()) if (k != null) e.append(k.nodeType ? k : document.createTextNode(k));
  return e;
};
const fmt = (x, d = 3) => (x == null || Number.isNaN(x) ? "–" : Number(x).toFixed(d));

// ------------------------------------------------------------------ server
async function api(path, body, opts = {}) {
  const headers = { "X-Studio-Token": S.token || "" };
  let init = { method: body === undefined ? "GET" : "POST", headers };
  if (body instanceof FormData) init.body = body;
  else if (body !== undefined) { headers["Content-Type"] = "application/json"; init.body = JSON.stringify(body); }
  busy(true);
  try {
    const r = await fetch(path, init);
    const data = await r.json().catch(() => ({}));
    if (!r.ok) throw new Error(data.detail || r.statusText);
    return data;
  } catch (e) {
    if (!opts.quiet) toast(e.message, "err");
    throw e;
  } finally { busy(false); }
}
let busyN = 0;
function busy(on) { busyN += on ? 1 : -1; $("#busy").style.display = busyN > 0 ? "block" : "none"; }

function toast(text, kind = "") {
  const t = h("div", { class: `toast ${kind}` }, text);
  $("#toasts").append(t);
  setTimeout(() => t.remove(), kind === "err" ? 7000 : 3500);
}

function structure() {
  const m = S.model;
  return { name: m.name, symbols: m.symbols, positions: m.positions, cell: m.cell, pbc: m.pbc };
}

async function saveFile(filename, b64) {
  if (window.pywebview && window.pywebview.api && window.pywebview.api.save_file) {
    const where = await window.pywebview.api.save_file(filename, b64);
    if (where) toast(`Saved ${where}`);
    return;
  }
  const bytes = Uint8Array.from(atob(b64), (c) => c.charCodeAt(0));
  const a = h("a", { href: URL.createObjectURL(new Blob([bytes])), download: filename });
  document.body.append(a); a.click(); a.remove();
}

// ------------------------------------------------------------------ model changes
function setModel(m, { record = true, keepSel = false } = {}) {
  if (record && S.model) { S.undo.push(S.model); if (S.undo.length > 100) S.undo.shift(); S.redo = []; }
  S.model = m;
  if (!keepSel) S.sel.clear();
  S.picks = [];
  render();
}
function undo() { if (!S.undo.length) return; S.redo.push(S.model); S.model = S.undo.pop(); S.sel.clear(); S.picks = []; render(); }
function redoAct() { if (!S.redo.length) return; S.undo.push(S.model); S.model = S.redo.pop(); S.sel.clear(); S.picks = []; render(); }

// Edits run one after another, each on the newest structure, so quick
// clicks never work on a stale copy.
let editChain = Promise.resolve();
function edit(op, args = {}) {
  const run = async () => {
    if (!S.model) return;
    const m = await api("/api/edit", { structure: structure(), op, args });
    setModel(m);
    return m;
  };
  const p = editChain.then(run, run);
  editChain = p.catch(() => {});
  return p;
}

// ------------------------------------------------------------------ 3D viewer
let V;
// Stand-in viewer when WebGL is missing: every call is a harmless no-op.
function noViewer() {
  return new Proxy({}, {
    get: (_t, name) => {
      if (name === "getView") return () => [0, 0, 0, 0, 0, 0, 0, 1];
      if (name === "pngURI") return () => "data:image/png;base64,";
      return () => undefined;
    },
  });
}
function initViewer() {
  const c = document.createElement("canvas");
  const gl = c.getContext("webgl2") || c.getContext("webgl");
  try {
    if (!gl) throw new Error("no WebGL");
    V = $3Dmol.createViewer($("#viewer"), { backgroundColor: "#11161d", antialias: true });
  } catch (e) {
    // No 3D graphics on this computer (old graphics driver, remote desktop):
    // keep every panel working and say why the view is empty.
    V = noViewer();
    S.no3d = true;
    $("#viewer").append(h("div", { class: "no3d" },
      h("b", {}, "3D view unavailable"),
      h("div", {}, "This computer's graphics driver does not offer WebGL. Every panel still works; update the graphics driver to see structures in 3D.")));
  }
  window.addEventListener("resize", () => V.resize());
}

const SITE_COLORS = { N4: "#e9a23b", N2: "#c66ee0", OMS: "#4fa3ff" };
const siteColor = (k) => SITE_COLORS[k] || (k.length > 2 ? "#e9a23b" : "#c66ee0");

function styleSpec() {
  switch (S.style) {
    case "stick": return { stick: { radius: 0.14, colorscheme: "Jmol" } };
    case "sphere": return { sphere: { scale: 1.0, colorscheme: "Jmol" } };
    case "line": return { line: { colorscheme: "Jmol" }, sphere: { scale: 0.12, colorscheme: "Jmol" } };
    default: return { stick: { radius: 0.13, colorscheme: "Jmol" }, sphere: { scale: 0.28, colorscheme: "Jmol" } };
  }
}

function draw(fit = false) {
  const view = V.getView();
  V.clear();
  const m = S.model;
  $("#empty").style.display = m && m.natoms ? "none" : "flex";
  if (S.no3d) return;
  if (!m || !m.natoms) { V.render(); return; }
  const atoms = m.symbols.map((el, i) => ({
    elem: el, x: m.positions[i][0], y: m.positions[i][1], z: m.positions[i][2],
    serial: i, bonds: [], bondOrder: [],
  }));
  const link = (i, j) => {
    atoms[i].bonds.push(j); atoms[i].bondOrder.push(1);
    atoms[j].bonds.push(i); atoms[j].bondOrder.push(1);
  };
  for (const [i, j] of m.bonds) link(i, j);
  // translucent copies of atoms bonded across a cell face
  const ghostSerials = [];
  if (S.ghosts && m.ghosts) {
    for (const g of m.ghosts) {
      const k = atoms.length;
      atoms.push({ elem: m.symbols[g.atom], x: g.position[0], y: g.position[1], z: g.position[2], serial: k, ghostOf: g.atom, bonds: [], bondOrder: [] });
      ghostSerials.push(k);
      for (const i of g.bonded_to) link(i, k);
    }
  }
  const real = (atom) => (atom.ghostOf != null ? atom.ghostOf : atom.serial);
  const model = V.addModel();
  model.addAtoms(atoms);
  model.setStyle({}, styleSpec());
  if (ghostSerials.length) {
    // image atoms are drawn thinner and greyed so they read as copies
    const st = styleSpec();
    if (st.sphere) st.sphere = { ...st.sphere, scale: st.sphere.scale * 0.6, color: "#6f7c8a" };
    if (st.stick) st.stick = { ...st.stick, radius: st.stick.radius * 0.6, color: "#6f7c8a" };
    if (st.line) st.line = { color: "#6f7c8a" };
    model.setStyle({ serial: ghostSerials }, st);
  }
  V.setClickable({}, true, (atom, _v, ev) => onAtomClick(real(atom), ev));
  V.setHoverable({}, true,
    (atom) => { if (!atom.hoverLabel) atom.hoverLabel = V.addLabel(`${atom.elem}${real(atom) + 1}${atom.ghostOf != null ? " (image)" : ""}`, { position: atom, fontSize: 12, backgroundColor: "#0c1016", backgroundOpacity: 0.8, fontColor: "white", inFront: true }); },
    (atom) => { if (atom.hoverLabel) { V.removeLabel(atom.hoverLabel); delete atom.hoverLabel; } });

  if (S.labels && m.natoms <= 600) {
    m.symbols.forEach((el, i) => V.addLabel(`${el}${i + 1}`, {
      position: { x: m.positions[i][0], y: m.positions[i][1], z: m.positions[i][2] },
      fontSize: 10, backgroundOpacity: 0.0, fontColor: S.light ? "#111" : "#eee", inFront: true,
    }));
  }
  // selection halos
  for (const i of S.sel) {
    const p = m.positions[i];
    V.addSphere({ center: { x: p[0], y: p[1], z: p[2] }, radius: 0.62, color: "#33b8a5", opacity: 0.45 });
  }
  // measurement picks
  S.picks.forEach((i, k) => {
    const p = m.positions[i];
    V.addSphere({ center: { x: p[0], y: p[1], z: p[2] }, radius: 0.55, color: "#e9a23b", opacity: 0.5 });
    if (k > 0) {
      const q = m.positions[S.picks[k - 1]];
      V.addCylinder({ start: { x: q[0], y: q[1], z: q[2] }, end: { x: p[0], y: p[1], z: p[2] }, radius: 0.04, color: "#e9a23b", dashed: true, fromCap: 1, toCap: 1 });
    }
  });
  if (S.showCell && m.pbc.some(Boolean)) drawCell(m.cell);
  drawSites();
  if (fit || !view) V.zoomTo(); else V.setView(view);
  V.render();
}

function drawCell(cell) {
  const [a, b, c] = cell;
  const add = (u, v) => u.map((x, i) => x + v[i]);
  const o = [0, 0, 0];
  const corners = { o, a, b, c, ab: add(a, b), ac: add(a, c), bc: add(b, c), abc: add(add(a, b), c) };
  const edges = [["o", "a"], ["o", "b"], ["o", "c"], ["a", "ab"], ["a", "ac"], ["b", "ab"], ["b", "bc"], ["c", "ac"], ["c", "bc"], ["ab", "abc"], ["ac", "abc"], ["bc", "abc"]];
  const P = (k) => ({ x: corners[k][0], y: corners[k][1], z: corners[k][2] });
  const col = S.light ? "#4a5866" : "#7d8da0";
  for (const [p, q] of edges) V.addCylinder({ start: P(p), end: P(q), radius: 0.035, color: col, fromCap: 1, toCap: 1 });
  [["a", "#e0605b"], ["b", "#57c27a"], ["c", "#4fa3ff"]].forEach(([k, color]) => {
    V.addCylinder({ start: P("o"), end: P(k), radius: 0.06, color, fromCap: 1, toCap: 1 });
    V.addLabel(k, { position: P(k), fontSize: 12, fontColor: color, backgroundOpacity: 0, inFront: true });
  });
}

function drawSites() {
  S.sites.forEach((s, k) => {
    const c = { x: s.center[0], y: s.center[1], z: s.center[2] };
    const sel = S.siteSel === k;
    V.addSphere({ center: c, radius: sel ? 0.75 : 0.55, color: siteColor(s.kind), opacity: sel ? 0.85 : 0.55, clickable: true, callback: () => selectSite(k) });
    if (sel) {
      const n = s.normal;
      V.addArrow({ start: c, end: { x: c.x + 2 * n[0], y: c.y + 2 * n[1], z: c.z + 2 * n[2] }, radius: 0.07, color: siteColor(s.kind) });
    }
  });
}

function setBackground() {
  V.setBackgroundColor(S.light ? "#f4f6f8" : "#11161d");
  draw();
}

// ------------------------------------------------------------------ picking
function onAtomClick(i, ev) {
  const shift = ev && (ev.shiftKey || ev.ctrlKey || ev.metaKey);
  if (S.mode === "measure") {
    if (S.picks.length >= 4) S.picks = [];
    if (S.picks[S.picks.length - 1] !== i) S.picks.push(i);
    renderMeasure(); draw(); return;
  }
  if (S.mode === "add") { edit("add_atom", { element: S.element, attach_to: i }); return; }
  if (S.mode === "erase") { edit("delete", { indices: [i] }); return; }
  if (S.mode === "paint") { edit("set_element", { indices: [i], element: S.element }); return; }
  if (shift) { S.sel.has(i) ? S.sel.delete(i) : S.sel.add(i); }
  else if (S.sel.size === 1 && S.sel.has(i)) S.sel.clear();
  else { S.sel.clear(); S.sel.add(i); }
  draw(); renderSelection(); renderAtomTable();
}

const sub = (p, q) => p.map((x, i) => x - q[i]);
const dot = (p, q) => p.reduce((s, x, i) => s + x * q[i], 0);
const norm = (p) => Math.sqrt(dot(p, p));
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const angle = (a, b, c) => { const u = sub(a, b), v = sub(c, b); return Math.acos(Math.max(-1, Math.min(1, dot(u, v) / norm(u) / norm(v)))) * 180 / Math.PI; };
function dihedral(a, b, c, d) {
  const b0 = sub(a, b), b1 = sub(c, b), b2 = sub(d, c);
  const n1 = norm(b1), u = b1.map((x) => x / n1);
  const v = sub(b0, u.map((x) => x * dot(b0, u))), w = sub(b2, u.map((x) => x * dot(b2, u)));
  return Math.atan2(dot(cross(u, v), w), dot(v, w)) * 180 / Math.PI;
}

function renderMeasure() {
  const box = $("#measure-box");
  const m = S.model;
  if (S.mode !== "measure" || !m || !S.picks.length) { box.style.display = "none"; return; }
  const P = S.picks.map((i) => m.positions[i]);
  const names = S.picks.map((i) => `${m.symbols[i]}${i + 1}`).join(" – ");
  let val = "pick more atoms";
  if (P.length === 2) val = `${fmt(norm(sub(P[0], P[1])), 3)} Å`;
  if (P.length === 3) val = `${fmt(angle(...P), 2)}°`;
  if (P.length === 4) val = `${fmt(dihedral(...P), 2)}° dihedral`;
  box.innerHTML = "";
  box.append(h("div", { class: "small muted" }, names), h("b", {}, val));
  box.style.display = "block";
}

// ------------------------------------------------------------------ panels
function render(fit = false) {
  draw(fit);
  const m = S.model;
  $("#doc-name").textContent = m ? `${m.name || "untitled"}${S.undo.length ? " •" : ""}` : "";
  $("#st-formula").innerHTML = m ? `<b>${m.formula || "empty"}</b> · ${m.natoms} atoms${m.pbc.some(Boolean) ? " · periodic" : " · molecule"}` : "No structure";
  renderOverview(); renderSelection(); renderAtomTable(); renderMeasure(); renderCalcForm(); renderToolbarState();
}

function renderOverview() {
  const m = S.model, ov = $("#overview"), va = $("#validation"), badge = $("#valid-badge");
  ov.innerHTML = ""; va.innerHTML = ""; badge.innerHTML = "";
  if (!m) { ov.append(h("div", {}, "Structure"), h("div", { class: "muted" }, "nothing loaded")); return; }
  const rows = [["Name", m.name || "untitled"], ["Formula", m.formula || "–"], ["Atoms", m.natoms], ["Type", m.pbc.some(Boolean) ? "periodic crystal" : "molecule / cluster"]];
  if (m.lattice) {
    const L = m.lattice;
    rows.push(["a, b, c (Å)", `${fmt(L.a, 3)}, ${fmt(L.b, 3)}, ${fmt(L.c, 3)}`], ["α, β, γ (°)", `${fmt(L.alpha, 2)}, ${fmt(L.beta, 2)}, ${fmt(L.gamma, 2)}`], ["Volume (Å³)", fmt(L.volume, 1)]);
  }
  const v = m.validation || {};
  if (v.min_distance != null) rows.push(["Shortest contact", `${fmt(v.min_distance, 3)} Å`]);
  if (v.metals && v.metals.length) rows.push(["Metals", v.metals.join(", ")]);
  for (const [k, val] of rows) ov.append(h("div", {}, k), h("div", {}, String(val)));
  badge.append(h("span", { class: `badge ${v.ok ? (v.warnings?.length ? "warn" : "ok") : "bad"}` }, v.ok ? (v.warnings?.length ? "check warnings" : "looks fine") : "problems"));
  for (const e of v.errors || []) va.append(h("div", { class: "msg err" }, e));
  for (const w of v.warnings || []) va.append(h("div", { class: "msg warn" }, w));
}

function renderSelection() {
  const m = S.model, box = $("#sel-info");
  const n = S.sel.size;
  $("#sel-count").textContent = n ? `${n} selected` : "";
  $("#st-sel").textContent = n ? `${n} atom${n > 1 ? "s" : ""} selected` : "";
  if (!m || !n) { box.className = "small muted"; box.textContent = "Click an atom to select it. Hold Shift to select several."; return; }
  box.className = "small";
  const idx = [...S.sel];
  if (n === 1) {
    const i = idx[0], p = m.positions[i];
    const nb = m.bonds.filter(([a, b]) => a === i || b === i).map(([a, b]) => (a === i ? b : a));
    box.innerHTML = `<b>${m.symbols[i]}${i + 1}</b> at (${p.map((x) => fmt(x, 3)).join(", ")})<br><span class="muted">bonded to</span> ${nb.map((j) => `${m.symbols[j]}${j + 1} (${fmt(norm(sub(m.positions[j], p)), 3)} Å)`).join(", ") || "nothing"}`;
  } else {
    const counts = {};
    idx.forEach((i) => (counts[m.symbols[i]] = (counts[m.symbols[i]] || 0) + 1));
    box.textContent = Object.entries(counts).map(([k, v]) => `${k}${v > 1 ? v : ""}`).join(" ");
    if (n === 2) box.textContent += ` · distance ${fmt(norm(sub(m.positions[idx[0]], m.positions[idx[1]])), 3)} Å`;
  }
}

function renderAtomTable() {
  const tb = $("#atom-table tbody");
  tb.innerHTML = "";
  const m = S.model;
  if (!m) return;
  const N = Math.min(m.natoms, 400);
  for (let i = 0; i < N; i++) {
    const p = m.positions[i];
    const tr = h("tr", { class: S.sel.has(i) ? "sel" : "", onclick: (ev) => onAtomClick(i, ev) },
      h("td", {}, i + 1), h("td", {}, m.symbols[i]), h("td", {}, fmt(p[0])), h("td", {}, fmt(p[1])), h("td", {}, fmt(p[2])));
    tb.append(tr);
  }
  if (m.natoms > N) tb.append(h("tr", {}, h("td", { colspan: 5, class: "muted" }, `… ${m.natoms - N} more atoms`)));
}

// ------------------------------------------------------------------ menus and toolbar
const ICONS = {
  open: '<path d="M3 7h6l2 2h10v10H3z"/><path d="M3 7V5h6l2 2"/>',
  save: '<path d="M5 3h12l4 4v14H3V3z"/><path d="M7 3v6h9V3M7 21v-7h10v7"/>',
  undo: '<path d="M9 14 4 9l5-5"/><path d="M4 9h11a5 5 0 0 1 0 10h-3"/>',
  redo: '<path d="m15 14 5-5-5-5"/><path d="M20 9H9a5 5 0 0 0 0 10h3"/>',
  select: '<path d="M5 3l14 8-6 2-2 6z"/>',
  measure: '<path d="M3 17 17 3l4 4L7 21z"/><path d="m7 13 2 2M10 10l2 2M13 7l2 2"/>',
  add: '<circle cx="12" cy="12" r="8"/><path d="M12 8v8M8 12h8"/>',
  paint: '<path d="M4 20c4 0 5-3 5-5l8-8 3 3-8 8c-2 0-5 1-5 5"/><path d="m14 6 4 4"/>',
  erase: '<path d="M4 7h16M10 11v6M14 11v6"/><path d="M6 7l1 13h10l1-13M9 7V4h6v3"/>',
  label: '<path d="M4 6h16M12 6v13"/>',
  cell: '<path d="M4 8 12 4l8 4v8l-8 4-8-4z"/><path d="M4 8l8 4 8-4M12 12v8"/>',
  fit: '<path d="M4 9V4h5M20 9V4h-5M4 15v5h5M20 15v5h-5"/>',
  sites: '<circle cx="12" cy="12" r="3"/><circle cx="12" cy="12" r="8" stroke-dasharray="3 3"/>',
  calc: '<rect x="5" y="3" width="14" height="18" rx="2"/><path d="M8 7h8M8 11h2M12 11h2M8 15h2M12 15h2M16 11v6"/>',
  results: '<path d="M4 20V4M4 20h16"/><path d="M7 15l3-4 3 2 5-7"/>',
};

function tbButton(id, label, icon, act, title) {
  const b = h("button", { class: "tb", id: `tb-${id}`, title: title || label, onclick: act });
  b.innerHTML = `<svg viewBox="0 0 24 24">${ICONS[icon]}</svg>`;
  b.append(h("span", {}, label));
  return b;
}

function buildToolbar() {
  const tb = $("#toolbar");
  tb.append(
    tbButton("open", "Open", "open", openDialog, "Open a structure file (Ctrl+O)"),
    tbButton("save", "Save", "save", () => saveAsDialog(), "Save the structure as… (Ctrl+S)"),
    h("div", { class: "sep" }),
    tbButton("undo", "Undo", "undo", undo, "Undo (Ctrl+Z)"),
    tbButton("redo", "Redo", "redo", redoAct, "Redo (Ctrl+Y)"),
    h("div", { class: "sep" }),
    tbButton("mode-select", "Select", "select", () => setMode("select"), "Click atoms to select them (Shift adds)"),
    tbButton("mode-measure", "Measure", "measure", () => setMode("measure"), "Click 2, 3 or 4 atoms for distance, angle or dihedral"),
    tbButton("mode-add", "Add atom", "add", () => setMode("add"), "Click an atom to bond a new atom of the current element to it"),
    tbButton("mode-paint", "Change", "paint", () => setMode("paint"), "Click atoms to turn them into the current element"),
    tbButton("mode-erase", "Delete", "erase", () => setMode("erase"), "Click atoms to delete them"),
  );
  const chip = h("button", { id: "element-chip", title: "Current element: click to choose from the periodic table", onclick: () => periodicTable((el) => { S.element = el; renderToolbarState(); }) }, S.element);
  tb.append(h("div", { style: "display:flex;flex-direction:column;align-items:center;gap:1px;margin:0 4px" }, chip, h("span", { style: "font-size:10.5px;color:var(--muted)" }, "Element")));
  tb.append(h("div", { class: "sep" }));
  const styleSel = h("select", { class: "tb-select", title: "Display style", onchange: (e) => { S.style = e.target.value; draw(); } },
    h("option", { value: "ballstick" }, "Ball and stick"), h("option", { value: "stick" }, "Sticks"), h("option", { value: "sphere" }, "Space filling"), h("option", { value: "line" }, "Wireframe"));
  tb.append(styleSel,
    tbButton("labels", "Labels", "label", () => { S.labels = !S.labels; renderToolbarState(); draw(); }, "Show atom labels"),
    tbButton("cell", "Cell", "cell", () => { S.showCell = !S.showCell; renderToolbarState(); draw(); }, "Show the unit cell"),
    tbButton("fit", "Fit", "fit", () => { V.zoomTo(); V.render(); }, "Fit the structure in the window"),
    h("div", { class: "sep" }),
    tbButton("sites", "Sites", "sites", () => showTab("sites"), "Find metal anchoring sites"),
    tbButton("calc", "Set up job", "calc", () => showTab("calc"), "Write calculation inputs"),
    tbButton("results", "Results", "results", () => showTab("results"), "Read outputs and plot results"),
  );
}

function renderToolbarState() {
  for (const m of ["select", "measure", "add", "paint", "erase"]) $(`#tb-mode-${m}`).classList.toggle("active", S.mode === m);
  $("#tb-labels").classList.toggle("active", S.labels);
  $("#tb-cell").classList.toggle("active", S.showCell);
  $("#tb-undo").disabled = !S.undo.length;
  $("#tb-redo").disabled = !S.redo.length;
  $("#element-chip").textContent = S.element;
  const hints = {
    select: "Left-drag rotates, right-drag or Ctrl-drag pans, wheel zooms. Click atoms to select them.",
    measure: "Click two atoms for a distance, three for an angle, four for a dihedral.",
    add: `Click an atom to bond a new ${S.element} atom to it.`,
    paint: `Click atoms to change them into ${S.element}.`,
    erase: "Click atoms to delete them. Undo with Ctrl+Z.",
  };
  $("#hint").textContent = hints[S.mode];
  $("#st-mode").textContent = `Mode: ${({ select: "Select", measure: "Measure", add: "Add atom", paint: "Change element", erase: "Delete" })[S.mode]}`;
}

function setMode(m) { S.mode = m; S.picks = []; renderToolbarState(); renderMeasure(); draw(); }

const MENUS = () => [
  ["File", [
    ["New empty structure", newStructure],
    ["Open…", openDialog, "Ctrl+O"],
    ["sub", "Examples"],
    ...(S.info?.examples || []).map((n) => [`Open example: ${n}`, () => loadExample(n)]),
    ["-"],
    ["Save structure as…", () => saveAsDialog(), "Ctrl+S"],
    ["Save picture (PNG)", savePicture],
  ]],
  ["Edit", [
    ["Undo", undo, "Ctrl+Z", !S.undo.length],
    ["Redo", redoAct, "Ctrl+Y", !S.redo.length],
    ["-"],
    ["Select all", () => { S.model && S.model.symbols.forEach((_, i) => S.sel.add(i)); draw(); renderSelection(); renderAtomTable(); }, "Ctrl+A"],
    ["Select all of an element…", selectElementDialog],
    ["Clear selection", clearSelection, "Esc"],
    ["Delete selected atoms", deleteSelected, "Del"],
  ]],
  ["Build", [
    ["Change element of selected…", changeElementDialog],
    ["Add hydrogens to fill valences", () => edit("add_hydrogens", { indices: [...S.sel] })],
    ["Set bond length…", setDistanceDialog],
    ["Move selected atoms…", moveDialog],
    ["-"],
    ["Make supercell…", supercellDialog],
    ["Set unit cell…", cellDialog],
    ["Put molecule in a box…", boxDialog],
    ["Remove unit cell", () => edit("remove_cell")],
    ["Wrap atoms into cell", () => edit("wrap")],
    ["Center structure", () => edit("center")],
  ]],
  ["View", [
    ["Ball and stick", () => setStyle("ballstick")],
    ["Sticks", () => setStyle("stick")],
    ["Space filling", () => setStyle("sphere")],
    ["Wireframe", () => setStyle("line")],
    ["-"],
    [`${S.labels ? "Hide" : "Show"} atom labels`, () => { S.labels = !S.labels; renderToolbarState(); draw(); }],
    [`${S.showCell ? "Hide" : "Show"} unit cell`, () => { S.showCell = !S.showCell; renderToolbarState(); draw(); }],
    [`${S.ghosts ? "Hide" : "Show"} atoms bonded across the cell edge`, () => { S.ghosts = !S.ghosts; draw(); }],
    [`${S.light ? "Dark" : "Light"} background`, () => { S.light = !S.light; setBackground(); }],
    ["Fit to window", () => { V.zoomTo(); V.render(); }, "F"],
    ["-"],
    ["Look down a", () => lookDown(0)], ["Look down b", () => lookDown(1)], ["Look down c", () => lookDown(2)],
  ]],
  ["Sites", [
    ["Find metal sites", () => { showTab("sites"); findSites(); }],
    ["Clear site markers", clearSites],
  ]],
  ["Calculate", [
    ...Object.entries(S.info?.programs || {}).map(([k, p]) => [`${p.label}…`, () => { S.program = k; showTab("calc"); renderCalcForm(); }]),
  ]],
  ["Results", [
    ["Open output file…", () => { showTab("results"); $("#result-in").click(); }],
    ["Free-energy diagram", () => showTab("results")],
  ]],
  ["Tools", [
    ...(typeof T !== "undefined" ? T.list : []).map((t) => [`${t.name}: ${t.panel}`, () => showTool(t.key), null, !t.available]),
    ["-"],
    ["How to cite the tools…", () => citeAllDialog()],
  ]],
  ["Help", [
    ["User guide (with pictures)", openUserGuide],
    ["Getting started", helpDialog],
    ["Mouse and keyboard", keysDialog],
    ["About Reticore Studio", aboutDialog],
  ]],
];

function buildMenus() {
  const bar = $("#menubar");
  bar.innerHTML = "";
  for (const [title] of MENUS()) {
    const menu = h("div", { class: "menu" });
    const btn = h("button", {}, title);
    const list = h("div", { class: "menu-list" });
    btn.addEventListener("click", (e) => {
      e.stopPropagation();
      const open = menu.classList.contains("open");
      closeMenus();
      if (!open) { fillMenu(list, title); menu.classList.add("open"); }
    });
    btn.addEventListener("mouseenter", () => {
      if ($(".menu.open") && !menu.classList.contains("open")) { closeMenus(); fillMenu(list, title); menu.classList.add("open"); }
    });
    menu.append(btn, list);
    bar.append(menu);
  }
  document.addEventListener("click", closeMenus);
}
function fillMenu(list, title) {
  list.innerHTML = "";
  const items = MENUS().find(([t]) => t === title)[1];
  for (const [label, fn, kbd, disabled] of items) {
    if (label === "-") { list.append(h("hr")); continue; }
    if (label === "sub") { list.append(h("div", { class: "sub-title" }, fn)); continue; }
    const b = h("button", { disabled: !!disabled, onclick: () => { closeMenus(); fn(); } }, h("span", {}, label));
    if (kbd) b.append(h("span", { class: "kbd" }, kbd));
    list.append(b);
  }
}
function closeMenus() { $$(".menu.open").forEach((m) => m.classList.remove("open")); }

function showTab(name) {
  $$("#tabs button").forEach((b) => b.classList.toggle("active", b.dataset.tab === name));
  $$(".tab").forEach((t) => t.classList.toggle("active", t.id === `tab-${name}`));
}

function setStyle(s) { S.style = s; $(".tb-select").value = s; draw(); }

function lookDown(k) {
  if (!S.model || !S.model.pbc.some(Boolean)) { toast("Needs a periodic structure", "warn"); return; }
  const v = S.model.cell[k], n = norm(v);
  // rotate so that the cell vector points into the screen (quaternion from v to -z)
  const a = v.map((x) => x / n), z = [0, 0, -1];
  const ax = cross(a, z), s = norm(ax), c = dot(a, z);
  let q;
  if (s < 1e-6) q = c > 0 ? [0, 0, 0, 1] : [1, 0, 0, 0];
  else { const th = Math.atan2(s, c) / 2; q = [...ax.map((x) => (x / s) * Math.sin(th)), Math.cos(th)]; }
  const view = V.getView();
  V.setView([view[0], view[1], view[2], view[3], q[0], q[1], q[2], q[3]]);
  V.zoomTo(); V.render();
}

// ------------------------------------------------------------------ dialogs
function modal(title, body, buttons = [["Close", null]]) {
  const m = $("#modal");
  m.innerHTML = "";
  const close = () => $("#modal-back").classList.remove("open");
  const footer = h("footer");
  buttons.forEach(([label, fn, primary]) => footer.append(h("button", { class: `btn ${primary ? "primary" : ""}`, onclick: async () => { if (fn) { const keep = await fn(); if (keep === false) return; } close(); } }, label)));
  m.append(h("header", {}, title, h("button", { onclick: close, title: "Close" }, "×")), h("div", { class: "body" }, body), footer);
  $("#modal-back").classList.add("open");
  const first = m.querySelector("input, select");
  if (first) setTimeout(() => first.focus(), 30);
  return close;
}
$("#modal-back").addEventListener("mousedown", (e) => { if (e.target.id === "modal-back") $("#modal-back").classList.remove("open"); });

const field = (label, input) => h("div", { class: "field" }, h("label", {}, label), input);
const num = (id, value, step = "any") => h("input", { id, type: "number", value, step });

function needModel() { if (!S.model || !S.model.natoms) { toast("Load or build a structure first", "warn"); return false; } return true; }
function needSel(n = 1) { if (S.sel.size < n) { toast(n === 1 ? "Select atoms first (click them)" : `Select ${n} atoms first`, "warn"); return false; } return true; }

function openDialog() { $("#file-in").click(); }
$("#file-in").addEventListener("change", async (e) => {
  const f = e.target.files[0];
  e.target.value = "";
  if (!f) return;
  const fd = new FormData(); fd.append("file", f);
  const m = await api("/api/open", fd);
  S.sites = []; S.siteSel = null; S.metal = null;
  setModel(m); draw(true); renderSites();
  toast(`Opened ${f.name}: ${m.formula}, ${m.natoms} atoms`);
});

async function loadExample(name) {
  const m = await api(`/api/example/${name}`);
  S.sites = []; S.siteSel = null; S.metal = null;
  setModel(m); draw(true); renderSites();
}

function newStructure() {
  S.sites = []; S.siteSel = null; S.metal = null;
  setModel({ name: "untitled", symbols: [], positions: [], cell: [[0, 0, 0], [0, 0, 0], [0, 0, 0]], pbc: [false, false, false], bonds: [], natoms: 0, formula: "", validation: { ok: true, errors: [], warnings: [] } });
}

async function startFromScratch() {
  newStructure();
  periodicTable(async (el) => {
    S.element = el;
    const m = await api("/api/edit", { structure: structure(), op: "add_atom", args: { element: el, position: [0, 0, 0] } });
    setModel(m); draw(true); setMode("add");
    toast(`Placed ${el}. Click it to bond more atoms of the current element.`);
  }, "Pick the first atom");
}

function saveAsDialog() {
  if (!needModel()) return;
  const sel = h("select", { id: "fmt" }, ...S.info.formats.map((f) => h("option", { value: f }, f)));
  if (S.model.pbc.some(Boolean)) sel.value = "CIF"; else sel.value = "XYZ";
  modal("Save structure as", h("div", {}, field("File type", sel)), [["Cancel", null], ["Save…", async () => {
    const r = await api("/api/export", { structure: structure(), format: sel.value });
    await saveFile(r.filename, r.content_b64);
  }, true]]);
}

function savePicture() {
  if (!needModel()) return;
  const uri = V.pngURI();
  saveFile(`${S.model.name || "structure"}.png`, uri.split(",")[1]);
}

function clearSelection() { S.sel.clear(); S.picks = []; draw(); renderSelection(); renderAtomTable(); renderMeasure(); }
function deleteSelected() { if (needModel() && needSel()) edit("delete", { indices: [...S.sel] }); }

function changeElementDialog() {
  if (!needModel() || !needSel()) return;
  periodicTable((el) => edit("set_element", { indices: [...S.sel], element: el }), `Change ${S.sel.size} atom(s) to…`);
}

function selectElementDialog() {
  if (!needModel()) return;
  const els = [...new Set(S.model.symbols)].sort();
  const sel = h("select", {}, ...els.map((e) => h("option", { value: e }, e)));
  modal("Select all atoms of an element", field("Element", sel), [["Cancel", null], ["Select", () => {
    S.sel.clear(); S.model.symbols.forEach((s, i) => s === sel.value && S.sel.add(i)); draw(); renderSelection(); renderAtomTable();
  }, true]]);
}

function setDistanceDialog() {
  if (!needModel()) return;
  if (S.sel.size !== 2) { toast("Select exactly two atoms (Shift+click). The second one moves.", "warn"); return; }
  const [i, j] = [...S.sel];
  const cur = norm(sub(S.model.positions[i], S.model.positions[j]));
  const inp = num("dist", cur.toFixed(3), "0.01");
  modal(`Set distance ${S.model.symbols[i]}${i + 1} – ${S.model.symbols[j]}${j + 1}`, h("div", {}, field("Distance (Å)", inp), h("div", { class: "small muted" }, `Currently ${fmt(cur)} Å. Atom ${S.model.symbols[j]}${j + 1} moves along the bond.`)),
    [["Cancel", null], ["Apply", () => edit("set_distance", { indices: [i, j], distance: +inp.value }), true]]);
}

function moveDialog() {
  if (!needModel()) return;
  const xs = [num("mx", 0, "0.1"), num("my", 0, "0.1"), num("mz", 0, "0.1")];
  modal(`Move ${S.sel.size ? `${S.sel.size} selected atom(s)` : "all atoms"}`, field("Shift x, y, z (Å)", h("div", { class: "inline3" }, xs)),
    [["Cancel", null], ["Move", () => edit("move", { indices: [...S.sel], vector: xs.map((x) => +x.value) }), true]]);
}

function supercellDialog() {
  if (!needModel()) return;
  if (!S.model.pbc.some(Boolean)) { toast("A supercell needs a periodic structure", "warn"); return; }
  const xs = [num("n1", 2, 1), num("n2", 2, 1), num("n3", 1, 1)];
  modal("Make supercell", h("div", {}, field("Repeat a, b, c", h("div", { class: "inline3" }, xs)), h("div", { class: "small muted" }, `${S.model.natoms} atoms now`)),
    [["Cancel", null], ["Make supercell", async () => { await edit("supercell", { repeat: xs.map((x) => +x.value) }); draw(true); }, true]]);
}

function cellDialog() {
  if (!needModel()) return;
  const L = S.model.lattice || { a: 10, b: 10, c: 10, alpha: 90, beta: 90, gamma: 90 };
  const ins = ["a", "b", "c", "alpha", "beta", "gamma"].map((k) => num(`cell-${k}`, (+L[k]).toFixed(4), "0.01"));
  const scale = h("input", { type: "checkbox" });
  const pb = ["a", "b", "c"].map(() => h("input", { type: "checkbox", checked: true }));
  modal("Set unit cell", h("div", {},
    field("a, b, c (Å)", h("div", { class: "inline3" }, ins.slice(0, 3))),
    field("α, β, γ (°)", h("div", { class: "inline3" }, ins.slice(3))),
    field("Periodic along", h("div", { class: "inline3" }, pb.map((p, k) => h("label", {}, p, " ", "abc"[k])))),
    field("Scale atoms", scale)),
  [["Cancel", null], ["Apply", () => edit("set_cell", { cell: ins.map((x) => +x.value), scale_atoms: scale.checked, pbc: pb.map((p) => p.checked) }), true]]);
}

function boxDialog() {
  if (!needModel()) return;
  const vac = num("vac", 8, "0.5");
  const per = h("input", { type: "checkbox", checked: true });
  modal("Put molecule in a box", h("div", {}, field("Vacuum on each side (Å)", vac), field("Make it periodic", per), h("div", { class: "small muted" }, "Plane-wave codes (VASP, QE, CP2K) need a box around a molecule.")),
    [["Cancel", null], ["Apply", async () => { await edit("box", { vacuum: +vac.value, pbc: per.checked ? [true, true, true] : [false, false, false] }); draw(true); }, true]]);
}

// periodic table -------------------------------------------------------------
const PT = "H,1,1 He,1,18 Li,2,1 Be,2,2 B,2,13 C,2,14 N,2,15 O,2,16 F,2,17 Ne,2,18 Na,3,1 Mg,3,2 Al,3,13 Si,3,14 P,3,15 S,3,16 Cl,3,17 Ar,3,18 K,4,1 Ca,4,2 Sc,4,3 Ti,4,4 V,4,5 Cr,4,6 Mn,4,7 Fe,4,8 Co,4,9 Ni,4,10 Cu,4,11 Zn,4,12 Ga,4,13 Ge,4,14 As,4,15 Se,4,16 Br,4,17 Kr,4,18 Rb,5,1 Sr,5,2 Y,5,3 Zr,5,4 Nb,5,5 Mo,5,6 Tc,5,7 Ru,5,8 Rh,5,9 Pd,5,10 Ag,5,11 Cd,5,12 In,5,13 Sn,5,14 Sb,5,15 Te,5,16 I,5,17 Xe,5,18 Cs,6,1 Ba,6,2 Hf,6,4 Ta,6,5 W,6,6 Re,6,7 Os,6,8 Ir,6,9 Pt,6,10 Au,6,11 Hg,6,12 Tl,6,13 Pb,6,14 Bi,6,15 Po,6,16 At,6,17 Rn,6,18 Fr,7,1 Ra,7,2 La,9,3 Ce,9,4 Pr,9,5 Nd,9,6 Pm,9,7 Sm,9,8 Eu,9,9 Gd,9,10 Tb,9,11 Dy,9,12 Ho,9,13 Er,9,14 Tm,9,15 Yb,9,16 Lu,9,17 Ac,10,3 Th,10,4 Pa,10,5 U,10,6"
  .split(" ").map((s, k) => { const [el, row, col] = s.split(","); return { el, row: +row, col: +col, z: k + 1 }; });
// atomic numbers: fix up the f-block ordering
(() => { const order = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U".split(" "); PT.forEach((e) => (e.z = order.indexOf(e.el) + 1)); })();
function ptColor(e) {
  if (["H", "C", "N", "O", "P", "S", "Se"].includes(e.el)) return "#2b5d55";
  if (["F", "Cl", "Br", "I", "At"].includes(e.el)) return "#2d4f6b";
  if (e.col === 18) return "#3c3a5e";
  if (e.col <= 2 && e.el !== "H") return "#5e3a3a";
  if (e.row >= 9) return "#4d4a2c";
  if (e.col >= 3 && e.col <= 12) return "#5a4630";
  return "#3a4552";
}
function periodicTable(onPick, title = "Choose an element") {
  const grid = h("div", { class: "ptable" });
  let close;
  for (const e of PT) {
    const b = h("button", { class: e.el === S.element ? "cur" : "", style: `grid-row:${e.row};grid-column:${e.col};background:${ptColor(e)}`, title: e.el, onclick: () => { close(); onPick(e.el); } }, h("small", {}, e.z), h("b", {}, e.el));
    grid.append(b);
  }
  const legend = h("div", { class: "pt-legend" }, ...[["#2b5d55", "nonmetals"], ["#2d4f6b", "halogens"], ["#5a4630", "transition metals"], ["#5e3a3a", "alkali / alkaline earth"], ["#3a4552", "main-group metals, metalloids"], ["#4d4a2c", "lanthanides, actinides"]].map(([c, t]) => h("span", {}, h("span", { class: "dot", style: `background:${c}` }), t)));
  close = modal(title, h("div", {}, grid, legend), [["Cancel", null]]);
}

const USER_GUIDE_URL = "https://github.com/zakir2022/reticore-studio/blob/main/docs/user-guide.md";
async function openUserGuide() {
  const api = window.pywebview && window.pywebview.api;
  if (api && api.open_url) { await api.open_url(USER_GUIDE_URL); return; }
  window.open(USER_GUIDE_URL, "_blank", "noopener");
}

function helpDialog() {
  modal("Getting started", h("div", { class: "help", style: "max-width:560px" },
    h("p", {}, "Reticore Studio works entirely with the mouse: menus at the top, tools in the toolbar, and four panels on the right."),
    h("h4", {}, "1. Get a structure"), h("p", {}, "File > Open reads CIF, XYZ, POSCAR, PDB, Gaussian and Quantum ESPRESSO files. File > Examples has a porphine and a bipyridine framework. To draw a molecule, choose an element and use the Add atom tool."),
    h("h4", {}, "2. Edit it"), h("p", {}, "Select atoms by clicking (Shift adds more). Build menu: change elements, add hydrogens, set a bond length, make a supercell, set the cell or put a molecule in a box. Every step can be undone."),
    h("h4", {}, "3. Find sites"), h("p", {}, "The Sites panel finds N4 pockets, N2 chelates and open metal sites. Click a marker, place a metal, then add an adsorbate."),
    h("h4", {}, "4. Set up a calculation"), h("p", {}, "The Calculation panel writes complete inputs for VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian and GAMESS. Preview the files, then save the job folder as a zip."),
    h("h4", {}, "5. Look at results"), h("p", {}, "Open an output file to see the energy, convergence and, for TD-DFT runs, the UV-Vis spectrum. The free-energy panel draws reaction diagrams and the limiting potential.")),
    [["Open the full user guide", openUserGuide, true], ["Close", null]]);
}
function keysDialog() {
  const rows = [["Left drag", "rotate"], ["Right drag / Ctrl+drag", "move (pan)"], ["Wheel / Shift+drag", "zoom"], ["Click atom", "select (Shift+click adds)"], ["Ctrl+O / Ctrl+S", "open / save"], ["Ctrl+Z / Ctrl+Y", "undo / redo"], ["Ctrl+A", "select all"], ["Delete", "delete selected atoms"], ["Esc", "clear selection, back to Select tool"], ["F", "fit to window"], ["1 – 5", "Select, Measure, Add atom, Change, Delete tools"]];
  modal("Mouse and keyboard", h("table", { class: "help" }, ...rows.map(([a, b]) => h("tr", {}, h("td", {}, a), h("td", {}, b)))));
}
function aboutDialog() {
  modal("About Reticore Studio", h("div", { style: "max-width:460px" },
    h("p", {}, `Reticore Studio ${S.info.version}, using reticore ${S.info.reticore}.`),
    h("p", { class: "muted" }, "A point-and-click workbench for building framework and molecular models, finding metal sites, writing calculation inputs and reading results."),
    h("p", { class: "muted small" }, "3D graphics by 3Dmol.js (BSD-3-Clause). Chemistry by reticore and ASE."),
    h("p", { class: "muted small" }, "The Tools tab embeds FrameGap, FrameFlaw, MXHetero and OpenFrameCat. Each has its own DOI: use Tools > How to cite the tools.")));
}

// ------------------------------------------------------------------ sites
async function findSites() {
  if (!needModel()) return;
  const kinds = [["#k-macro", "macrocycle"], ["#k-chel", "chelate"], ["#k-oms", "oms"]].filter(([q]) => $(q).checked).map(([, k]) => k);
  const r = await api("/api/sites", { structure: structure(), kinds });
  S.sites = r.sites; S.siteSel = r.sites.length ? 0 : null;
  renderSites(); draw();
  toast(r.sites.length ? `Found ${r.sites.length} distinct site(s)` : "No sites found", r.sites.length ? "" : "warn");
}
function clearSites() { S.sites = []; S.siteSel = null; renderSites(); draw(); }
function selectSite(k) { S.siteSel = k; renderSites(); draw(); }

function renderSites() {
  const list = $("#site-list");
  list.innerHTML = "";
  $("#site-list-sec").style.display = S.sites.length ? "block" : "none";
  $("#metal-sec").style.display = S.sites.length ? "block" : "none";
  $("#site-count").textContent = S.sites.length ? `${S.sites.length}` : "";
  S.sites.forEach((s, k) => {
    const donors = s.donors.map((i) => `${S.model.symbols[i] || "?"}${i + 1}`).join(", ");
    list.append(h("div", { class: `site-card ${S.siteSel === k ? "sel" : ""}`, onclick: () => selectSite(k) },
      h("div", {}, h("span", { class: "dot", style: `background:${siteColor(s.kind)}` }), h("b", {}, `Site ${k + 1}: ${s.kind}`), s.multiplicity > 1 ? h("span", { class: "muted" }, `  ×${s.multiplicity} equivalent`) : null),
      h("div", { class: "small muted" }, `${s.kind === "OMS" ? "metal" : "donors"}: ${donors}`)));
  });
  const ads = $("#ads-sec");
  if (S.metal && S.model && S.metal.index < S.model.natoms) {
    ads.style.display = "block";
    $("#ads-target").textContent = `Metal: ${S.model.symbols[S.metal.index]}${S.metal.index + 1} (charge ${S.metal.charge}${S.metal.spin?.length ? `, unpaired electrons possible: ${S.metal.spin.join(" or ")}` : ""})`;
  } else ads.style.display = "none";
}

async function metalate() {
  if (S.siteSel == null) { toast("Click a site marker first", "warn"); return; }
  const site = S.sites[S.siteSel];
  const el = $("#m-el").value.trim(), ox = +$("#m-ox").value;
  const r = await api("/api/metalate", { structure: structure(), site, element: el, oxidation_state: ox });
  S.metal = { index: r.metal_index, normal: r.normal, element: el, ox, charge: r.formal_charge, spin: r.spin_options };
  S.sites = []; S.siteSel = null;
  setModel(r);
  S.sel = new Set([r.metal_index]);
  renderSites(); draw(); renderSelection();
  toast(`Placed ${el}(${ox}+)${r.removed_hydrogens.length ? `, removed ${r.removed_hydrogens.length} pocket H` : ""}. Suggested cell charge ${r.formal_charge}.`);
}

async function addAdsorbate() {
  if (!S.metal) return;
  const r = await api("/api/adsorbate", { structure: structure(), metal_index: S.metal.index, name: $("#ads-name").value, normal: S.metal.normal });
  setModel(r);
  renderSites();
  (r.notes || []).forEach((n) => toast(n, "warn"));
}

// ------------------------------------------------------------------ calculation
const CALC_DEFAULTS = {
  orca: { method: "PBE0", basis: "def2-SVP" },
  gaussian: { method: "PBE1PBE", basis: "def2SVP" },
  gamess: { method: "B3LYP", basis: "def2-SVP" },
};
const calcState = { charge: 0, multiplicity: 1, unpaired: "", opt: false, tddft: "", nprocs: 4, method: "", basis: "", kpts: "", run_type: "GEO_OPT", cutoff: 500, relax: false, solvent: "", metal_index: "" };

function renderProgramGrid() {
  const g = $("#prog-grid");
  g.innerHTML = "";
  const periodic = S.model && S.model.pbc.some(Boolean);
  for (const [k, p] of Object.entries(S.info.programs)) {
    const fits = !S.model || p.periodic === periodic || !p.periodic;
    g.append(h("div", { class: `prog ${S.program === k ? "sel" : ""} ${fits ? "" : "disabled"}`, title: fits ? "" : "Needs a periodic cell: use Build > Put molecule in a box", onclick: () => { S.program = k; S.files = null; renderCalcForm(); } },
      h("b", {}, p.label), h("span", {}, p.periodic ? "periodic, plane waves" : "molecules and clusters")));
  }
}

function renderCalcForm() {
  if (!S.info) return;
  renderProgramGrid();
  const f = $("#calc-form");
  f.innerHTML = "";
  const p = S.info.programs[S.program];
  const bind = (key, input, conv = (x) => x) => {
    if (input.type === "checkbox") { input.checked = !!calcState[key]; input.addEventListener("change", () => (calcState[key] = input.checked)); }
    else { input.value = calcState[key] ?? ""; input.addEventListener("input", () => (calcState[key] = conv(input.value))); }
    return input;
  };
  if (S.metal && calcState.metal_index === "") calcState.metal_index = S.metal.index + 1;
  if (S.metal && calcState.charge === 0 && S.metal.charge) calcState.charge = S.metal.charge;
  const chg = bind("charge", h("input", { type: "number", step: 1 }));
  chg.addEventListener("change", () => renderCalcForm());
  f.append(field("Total charge", chg));
  if (p.periodic) {
    f.append(field("Unpaired electrons", bind("unpaired", h("input", { type: "number", min: 0, placeholder: "auto" }))));
    if (S.program !== "cp2k") f.append(field("Metal atom #", bind("metal_index", h("input", { type: "number", min: 1, placeholder: "none" }))));
    if (S.program !== "cp2k") f.append(field("k-points", bind("kpts", h("input", { placeholder: "auto, e.g. 3 3 1" }))));
    if (S.program === "cp2k") {
      const rt = h("select", {}, ...["GEO_OPT", "ENERGY", "CELL_OPT", "MD"].map((x) => h("option", { value: x }, x)));
      f.append(field("Run type", bind("run_type", rt)), field("Cutoff (Ry)", bind("cutoff", h("input", { type: "number", step: 50 }))));
    }
    if (S.program === "qe") f.append(field("Relax geometry", bind("relax", h("input", { type: "checkbox" }))));
  } else {
    const d = CALC_DEFAULTS[S.program];
    if (!calcState.method || !calcState._prog || calcState._prog !== S.program) { calcState.method = d.method; calcState.basis = d.basis; calcState._prog = S.program; }
    f.append(field("Multiplicity", bind("multiplicity", h("input", { type: "number", min: 1, step: 1 }))));
    const methods = { orca: ["PBE0", "B3LYP", "wB97X-D3", "TPSSh", "r2SCAN-3c", "HF"], gaussian: ["PBE1PBE", "B3LYP", "wB97XD", "CAM-B3LYP", "M06", "HF"], gamess: ["B3LYP", "PBE0", "BLYP", "HF"] }[S.program];
    const ml = h("datalist", { id: "methods" }, ...methods.map((x) => h("option", { value: x })));
    f.append(ml, field("Method", bind("method", h("input", { list: "methods" }))));
    const bases = S.program === "gaussian" ? ["def2SVP", "def2TZVP", "6-31G(d)", "6-311+G(d,p)"] : ["def2-SVP", "def2-TZVP"];
    f.append(h("datalist", { id: "bases" }, ...bases.map((x) => h("option", { value: x }))), field("Basis set", bind("basis", h("input", { list: "bases" }))));
    f.append(field("Optimise geometry", bind("opt", h("input", { type: "checkbox" }))));
    f.append(field("Excited states (TD-DFT)", bind("tddft", h("input", { type: "number", min: 0, placeholder: "none" }))));
    if (S.program !== "gamess") f.append(field("CPU cores", bind("nprocs", h("input", { type: "number", min: 1 }))));
    if (S.program === "gamess") f.append(field("Solvent (PCM)", bind("solvent", h("input", { placeholder: "none, e.g. WATER" }))));
  }
  const notes = $("#calc-notes");
  notes.innerHTML = "";
  if (S.model && S.model.natoms && !p.periodic) {
    const ne = S.model.electrons - (+calcState.charge || 0);
    const odd = ne % 2 === 1;
    if ((+calcState.multiplicity % 2 === 1) === odd) {
      calcState.multiplicity = odd ? 2 : 1;
      const mi = $$("#calc-form input")[1]; if (mi) mi.value = calcState.multiplicity;
    }
    notes.append(h("div", { class: "msg" }, `${ne} electrons: multiplicity must be ${odd ? "even (2, 4, ...)" : "odd (1, 3, ...)"}.`));
  }
  if (S.model && p.periodic && !S.model.pbc.some(Boolean)) notes.append(h("div", { class: "msg warn" }, `${p.label} needs a periodic cell. Use Build > Put molecule in a box first.`));
  if (S.model && !p.periodic && S.model.pbc.some(Boolean)) notes.append(h("div", { class: "msg warn" }, "This is a periodic structure; molecular codes will treat it as an isolated cluster. Cut a cluster first for real use."));
}

function calcOptions() {
  const o = { ...calcState };
  delete o._prog;
  // The method and basis fields belong to the molecular codes. CP2K has no basis
  // field, so never send it a molecular basis set such as def2-SVP.
  if (S.info.programs[S.program]?.periodic) { delete o.basis; delete o.method; }
  if (o.metal_index !== "" && o.metal_index != null) o.metal_index = +o.metal_index - 1; else o.metal_index = null;
  o.kpts = o.kpts ? String(o.kpts).trim().split(/[\s,x]+/).map(Number) : null;
  if (o.kpts && o.kpts.length !== 3) o.kpts = null;
  return o;
}

async function previewInputs() {
  if (!needModel()) return;
  const r = await api("/api/inputs", { structure: structure(), program: S.program, options: calcOptions() });
  S.files = r.files; S.fileTab = Object.keys(r.files)[0];
  const notes = $("#calc-notes");
  notes.innerHTML = "";
  (r.notes || []).forEach((n) => notes.append(h("div", { class: "msg warn" }, n)));
  renderFiles();
}
function renderFiles() {
  $("#preview-sec").style.display = S.files ? "block" : "none";
  if (!S.files) return;
  const tabs = $("#file-tabs");
  tabs.innerHTML = "";
  for (const name of Object.keys(S.files)) tabs.append(h("button", { class: name === S.fileTab ? "active" : "", onclick: () => { S.fileTab = name; renderFiles(); } }, name));
  $("#file-view").textContent = S.files[S.fileTab];
}
async function saveInputs() {
  if (!needModel()) return;
  const r = await api("/api/inputs/zip", { structure: structure(), program: S.program, options: calcOptions() });
  await saveFile(r.filename, r.content_b64);
}

// ------------------------------------------------------------------ results
$("#result-in").addEventListener("change", async (e) => {
  const f = e.target.files[0];
  e.target.value = "";
  if (!f) return;
  const fd = new FormData(); fd.append("file", f);
  S.result = await api("/api/result", fd);
  renderResult();
});

function renderResult() {
  const box = $("#result-view"), r = S.result;
  box.innerHTML = "";
  if (!r) return;
  const sec = h("div", { class: "section" });
  sec.append(h("h3", {}, r.filename, h("span", { class: `badge ${r.converged ? "ok" : "bad"}` }, r.converged ? "converged" : "not converged")));
  const kv = h("div", { class: "kv" });
  const rows = [["Program", r.program || r.code], ["Energy", r.energy != null ? `${fmt(r.energy, 6)} eV` : "–"]];
  if (r.energy != null) rows.push(["", `${fmt(r.energy / 27.211386, 8)} Eh`]);
  if (r.max_force != null) rows.push(["Max force", `${fmt(r.max_force, 4)} eV/Å`]);
  if (r.magnetization != null) rows.push(["Magnetisation", `${fmt(r.magnetization, 3)} μB`]);
  if (r.n_ionic_steps != null) rows.push(["Ionic steps", r.n_ionic_steps]);
  if (r.formula) rows.push(["Formula", r.formula]);
  for (const [k, v] of rows) kv.append(h("div", {}, k), h("div", {}, String(v)));
  sec.append(kv);
  for (const m of r.messages || []) sec.append(h("div", { class: "msg warn" }, m));
  if (r.structure) sec.append(h("div", { class: "btn-row" }, h("button", { class: "btn", onclick: () => { setModel(r.structure); draw(true); } }, "Show final geometry in 3D")));
  box.append(sec);

  if (r.spectrum && r.excitations?.length) {
    const sp = h("div", { class: "section" }, h("h3", {}, "UV-Vis spectrum (TD-DFT)"));
    sp.append(spectrumChart(r.spectrum, r.excitations));
    const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, h("th", {}, "#"), h("th", {}, "eV"), h("th", {}, "nm"), h("th", {}, "f"), h("th", {}, "main transition"))));
    const tb = h("tbody");
    for (const e of r.excitations.slice(0, 40)) {
      const main = (e.transitions || []).slice().sort((a, b) => b[2] - a[2])[0];
      tb.append(h("tr", {}, h("td", {}, e.index), h("td", {}, fmt(e.energy_ev, 3)), h("td", {}, fmt(e.wavelength_nm, 1)), h("td", {}, e.f_osc == null ? "–" : fmt(e.f_osc, 4)), h("td", {}, main ? `${main[0]} → ${main[1]} (${fmt(main[2] * 100, 0)}%)` : "–")));
    }
    t.append(tb);
    sp.append(h("div", { class: "scroll", style: "margin-top:8px" }, t));
    box.append(sp);
  }
}

const SVGNS = "http://www.w3.org/2000/svg";
function svg(tag, attrs = {}, text) {
  const e = document.createElementNS(SVGNS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text != null) e.textContent = text;
  return e;
}
function ticks(lo, hi, n = 5) {
  const span = hi - lo || 1, step0 = span / n, mag = 10 ** Math.floor(Math.log10(step0));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => span / s <= n) || mag * 10;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
  return out;
}

function spectrumChart(spec, exc) {
  const W = 340, H = 200, L = 40, R = 10, T = 10, B = 30;
  const xs = spec.x, ys = spec.y;
  const x0 = Math.min(...xs), x1 = Math.max(...xs), y1 = Math.max(...ys) * 1.08 || 1;
  const fmax = Math.max(...exc.map((e) => e.f_osc || 0)) || 1;
  const X = (v) => L + ((v - x0) / (x1 - x0)) * (W - L - R);
  const Y = (v) => H - B - (v / y1) * (H - T - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart" });
  for (const t of ticks(x0, x1, 6)) { s.append(svg("line", { x1: X(t), x2: X(t), y1: T, y2: H - B, class: "grid" }), svg("text", { x: X(t), y: H - B + 13, "text-anchor": "middle" }, t)); }
  s.append(svg("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, class: "axis" }), svg("line", { x1: L, x2: L, y1: T, y2: H - B, class: "axis" }));
  s.append(svg("text", { x: (L + W - R) / 2, y: H - 3, "text-anchor": "middle" }, "wavelength (nm)"));
  s.append(svg("text", { x: 12, y: (T + H - B) / 2, transform: `rotate(-90 12 ${(T + H - B) / 2})`, "text-anchor": "middle" }, "absorbance (arb.)"));
  for (const e of exc) {
    if (e.wavelength_nm < x0 || e.wavelength_nm > x1 || !e.f_osc) continue;
    s.append(svg("line", { x1: X(e.wavelength_nm), x2: X(e.wavelength_nm), y1: H - B, y2: H - B - (e.f_osc / fmax) * (H - T - B) * 0.9, stroke: "#e9a23b", "stroke-width": 1.5 }));
  }
  const d = xs.map((x, i) => `${i ? "L" : "M"}${X(x).toFixed(1)},${Y(ys[i]).toFixed(1)}`).join("");
  s.append(svg("path", { d, fill: "none", stroke: "#33b8a5", "stroke-width": 2 }));
  return s;
}

// free-energy diagram -------------------------------------------------------
function renderFedForm() {
  const sel = $("#fed-path");
  sel.innerHTML = "";
  for (const k of Object.keys(S.info.pathways)) sel.append(h("option", { value: k }, k));
  sel.onchange = fillFed;
  fillFed();
}
function fillFed() {
  const pw = S.info.pathways[$("#fed-path").value];
  $("#fed-desc").textContent = pw.description;
  const en = $("#fed-energies");
  en.innerHTML = "";
  en.append(h("div", { class: "small muted", style: "margin-top:6px" }, "Total energies of the site models (eV):"));
  for (const k of pw.keys) en.append(field(k === "*" ? "* (empty site)" : k, h("input", { type: "number", step: "any", "data-key": k, placeholder: "eV" })));
  const gas = $("#fed-gas");
  gas.innerHTML = "";
  for (const g of pw.gas) gas.append(field(`G(${g}) eV`, h("input", { type: "number", step: "any", "data-gas": g, value: S.info.gas_defaults[g] ?? "" })));
  $("#fed-out").innerHTML = "";
}
async function drawFed() {
  const energies = {}, gas = {};
  for (const i of $$("#fed-energies input")) { if (i.value === "") { toast(`Enter the energy for ${i.dataset.key}`, "warn"); return; } energies[i.dataset.key] = +i.value; }
  for (const i of $$("#fed-gas input")) gas[i.dataset.gas] = +i.value;
  const r = await api("/api/fed", { pathway: $("#fed-path").value, energies, gas, U: +$("#fed-U").value, pH: +$("#fed-pH").value });
  const out = $("#fed-out");
  out.innerHTML = "";
  out.append(fedChart(r.diagram));
  const kv = h("div", { class: "kv", style: "margin-top:6px" }, h("div", {}, "Limiting potential"), h("div", {}, `${fmt(r.U_L, 3)} V`), h("div", {}, "Limiting step"), h("div", {}, r.potential_determining_step));
  if (r.max_chemical_step != null) kv.append(h("div", {}, "Largest chemical step"), h("div", {}, `${fmt(r.max_chemical_step, 3)} eV`));
  out.append(kv);
}
function fedChart(diag) {
  const W = 340, H = 210, L = 40, R = 10, T = 14, B = 34;
  const g = diag.map(([, v]) => v), lo = Math.min(0, ...g), hi = Math.max(0, ...g), pad = (hi - lo) * 0.12 || 0.5;
  const y0 = lo - pad, y1 = hi + pad, n = diag.length, slot = (W - L - R) / n, w = slot * 0.62;
  const Y = (v) => T + (1 - (v - y0) / (y1 - y0)) * (H - T - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart" });
  for (const t of ticks(y0, y1, 5)) s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), class: "grid" }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, t));
  s.append(svg("line", { x1: L, x2: L, y1: T, y2: H - B, class: "axis" }));
  s.append(svg("text", { x: 11, y: (T + H - B) / 2, transform: `rotate(-90 11 ${(T + H - B) / 2})`, "text-anchor": "middle" }, "ΔG (eV)"));
  diag.forEach(([label, v], i) => {
    const xa = L + i * slot + (slot - w) / 2, xb = xa + w;
    if (i) { const pv = diag[i - 1][1], px = L + (i - 1) * slot + (slot - w) / 2 + w; s.append(svg("line", { x1: px, x2: xa, y1: Y(pv), y2: Y(v), stroke: "#8b9aab", "stroke-dasharray": "3 3" })); }
    s.append(svg("line", { x1: xa, x2: xb, y1: Y(v), y2: Y(v), stroke: "#33b8a5", "stroke-width": 3 }));
    s.append(svg("text", { x: (xa + xb) / 2, y: Y(v) - 5, "text-anchor": "middle", style: "fill:#dfe6ee" }, v.toFixed(2)));
    s.append(svg("text", { x: (xa + xb) / 2, y: H - B + 14, "text-anchor": "middle" }, label));
  });
  return s;
}

// ------------------------------------------------------------------ wiring
const ACTIONS = {
  open: openDialog, "new-atom": startFromScratch,
  "change-element": changeElementDialog, delete: deleteSelected,
  "add-h": () => needModel() && edit("add_hydrogens", { indices: [...S.sel] }),
  "set-distance": setDistanceDialog,
  "find-sites": findSites, "clear-sites": clearSites, metalate, adsorbate: addAdsorbate,
  "preview-inputs": previewInputs, "save-inputs": saveInputs,
  "open-result": () => $("#result-in").click(), fed: drawFed,
};
document.addEventListener("click", (e) => {
  const b = e.target.closest("[data-act]");
  if (!b) return;
  const act = b.dataset.act;
  if (act.startsWith("example:")) loadExample(act.slice(8));
  else if (ACTIONS[act]) Promise.resolve().then(ACTIONS[act]).catch(() => {});
});
$$("#tabs button").forEach((b) => b.addEventListener("click", () => showTab(b.dataset.tab)));

document.addEventListener("keydown", (e) => {
  if (e.target.matches("input, select, textarea")) return;
  const mod = e.ctrlKey || e.metaKey;
  if (mod && e.key.toLowerCase() === "z") { e.preventDefault(); e.shiftKey ? redoAct() : undo(); }
  else if (mod && e.key.toLowerCase() === "y") { e.preventDefault(); redoAct(); }
  else if (mod && e.key.toLowerCase() === "o") { e.preventDefault(); openDialog(); }
  else if (mod && e.key.toLowerCase() === "s") { e.preventDefault(); saveAsDialog(); }
  else if (mod && e.key.toLowerCase() === "a") { e.preventDefault(); if (S.model) { S.model.symbols.forEach((_, i) => S.sel.add(i)); draw(); renderSelection(); renderAtomTable(); } }
  else if (e.key === "Delete" || e.key === "Backspace") { if (S.sel.size) deleteSelected(); }
  else if (e.key === "Escape") { $("#modal-back").classList.remove("open"); closeMenus(); clearSelection(); setMode("select"); }
  else if (e.key === "f" || e.key === "F") { V.zoomTo(); V.render(); }
  else if ("12345".includes(e.key) && !mod) setMode(["select", "measure", "add", "paint", "erase"][+e.key - 1]);
});

async function start() {
  const m = location.hash.match(/token=([^&]+)/);
  if (m) { sessionStorage.setItem("studio-token", m[1]); history.replaceState(null, "", location.pathname); }
  S.token = sessionStorage.getItem("studio-token");
  initViewer();
  buildToolbar();
  S.info = await api("/api/info");
  buildMenus();
  $("#ads-name").append(...S.info.adsorbates.map((a) => h("option", { value: a }, a)));
  renderFedForm();
  render();
  setMode("select");
  api("/api/ready", {}, { quiet: true }).catch(() => {});
  startTools();
}
window.addEventListener("DOMContentLoaded", start);
