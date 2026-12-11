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
  light: true,          // white 3D background (View menu switches to black)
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
  let init = { method: opts.method || (body === undefined ? "GET" : "POST"), headers };
  if (body instanceof FormData) init.body = body;
  else if (body !== undefined && body !== null) { headers["Content-Type"] = "application/json"; init.body = JSON.stringify(body); }
  busy(true);
  try {
    const r = await fetch(path, init);
    const data = await r.json().catch(() => ({}));
    if (!r.ok) {
      const err = new Error(typeof data.detail === "string" ? data.detail : r.statusText);
      err.status = r.status; err.data = data;  // the Server window reads host-key and second-factor details
      throw err;
    }
    return data;
  } catch (e) {
    if (!opts.quiet) toast(e.message, "err");
    throw e;
  } finally { busy(false); }
}
let busyN = 0;
function busy(on) { busyN += on ? 1 : -1; $("#busy").style.display = busyN > 0 ? "block" : "none"; }

// Short messages go to the status bar; errors also open a message box.
let msgTimer = null;
function toast(text, kind = "") {
  const st = $("#st-msg");
  st.textContent = text; st.className = kind;
  clearTimeout(msgTimer);
  msgTimer = setTimeout(() => { msgTimer = null; st.textContent = hintText(); st.className = ""; }, kind ? 8000 : 5000);
  if (kind === "err") modal("Reticore Studio", h("div", { style: "max-width:460px;white-space:pre-wrap" }, text), [["OK", null]]);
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
    V = $3Dmol.createViewer($("#viewer"), { backgroundColor: "#ffffff", antialias: true, orthographic: true });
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
    V.addSphere({ center: { x: p[0], y: p[1], z: p[2] }, radius: 0.62, color: "#ffd400", opacity: 0.5 });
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
  if (fit || !view) fitView(false); else V.setView(view);
  V.render();
}

function drawCell(cell) {
  const [a, b, c] = cell;
  const add = (u, v) => u.map((x, i) => x + v[i]);
  const o = [0, 0, 0];
  const corners = { o, a, b, c, ab: add(a, b), ac: add(a, c), bc: add(b, c), abc: add(add(a, b), c) };
  const edges = [["o", "a"], ["o", "b"], ["o", "c"], ["a", "ab"], ["a", "ac"], ["b", "ab"], ["b", "bc"], ["c", "ac"], ["c", "bc"], ["ab", "abc"], ["ac", "abc"], ["bc", "abc"]];
  const P = (k) => ({ x: corners[k][0], y: corners[k][1], z: corners[k][2] });
  const col = S.light ? "#606060" : "#b0b0b0";
  for (const [p, q] of edges) V.addLine({ start: P(p), end: P(q), color: col });
  [["a", "#d00000"], ["b", "#00a000"], ["c", "#0000d0"]].forEach(([k, color]) => {
    V.addCylinder({ start: P("o"), end: P(k), radius: 0.04, color, fromCap: 1, toCap: 1 });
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

// zoomTo leaves a wide margin in the orthographic view; close most of it.
function fitView(render = true) { V.zoomTo(); V.zoom(1.5); if (render) V.render(); }

function setBackground() {
  V.setBackgroundColor(S.light ? "#ffffff" : "#000000");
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
  $("#doc-name").textContent = "";
  document.title = m ? `${m.name || "untitled"}${S.undo.length ? "*" : ""} - Reticore Studio` : "Reticore Studio";
  $("#st-formula").innerHTML = m ? `${m.formula || "empty"}, ${m.natoms} atoms${m.pbc.some(Boolean) ? ", periodic" : ""}` : "No structure";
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
  const nw = v.warnings?.length || 0, ne = v.errors?.length || 0;
  ov.append(h("div", {}, "Geometry check"), h("div", { class: `badge ${v.ok ? (nw ? "warn" : "ok") : "bad"}` },
    v.ok ? (nw ? `${nw} warning${nw > 1 ? "s" : ""}` : "no overlaps or isolated atoms") : `${ne} problem${ne > 1 ? "s" : ""}`));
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
  open: '<path d="M2.5 6.5h6l2 2h9v11h-17z" fill="#f3c95a" stroke="#a8781a"/><path d="M2.5 19.5 5.5 11h16l-3 8.5z" fill="#fbe39a" stroke="#a8781a"/>',
  save: '<path d="M3.5 3.5h14l3 3v14h-17z" fill="#4f7fc4" stroke="#24467a"/><path d="M7 3.5h9v6H7z" fill="#e8eef7" stroke="#24467a"/><path d="M6.5 13.5h11v7h-11z" fill="#fff" stroke="#24467a"/>',
  undo: '<path d="M9 14 4 9l5-5" stroke="#1f5fbf" stroke-width="2"/><path d="M4 9h10a5 5 0 0 1 0 10h-3" stroke="#1f5fbf" stroke-width="2"/>',
  redo: '<path d="m15 14 5-5-5-5" stroke="#1f5fbf" stroke-width="2"/><path d="M20 9H10a5 5 0 0 0 0 10h3" stroke="#1f5fbf" stroke-width="2"/>',
  select: '<path d="M6 3v15l4-4 3 7 2.5-1-3-7h5.5z" fill="#fff" stroke="#000" stroke-linejoin="round"/>',
  measure: '<defs><radialGradient id="gMs1" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#ffffff"/><stop offset=".55" stop-color="#a9b0b8"/><stop offset="1" stop-color="#4d545c"/></radialGradient><radialGradient id="gMs2" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#ffffff"/><stop offset=".55" stop-color="#a9b0b8"/><stop offset="1" stop-color="#4d545c"/></radialGradient></defs><path d="M6 17h12" stroke="#7d858d" stroke-width="2.2"/><circle cx="5.5" cy="17" r="3.6" fill="url(#gMs1)" stroke="none"/><circle cx="18.5" cy="17" r="3.6" fill="url(#gMs2)" stroke="none"/><path d="M5.5 9.5h13M5.5 7v5M18.5 7v5" stroke="#1f6fd1" stroke-width="1.4"/><path d="m8 8 -2.3 1.5L8 11M16 8l2.3 1.5L16 11" stroke="#1f6fd1" stroke-width="1.2" fill="none"/>',
  add: '<defs><radialGradient id="gAd1" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#ffffff"/><stop offset=".55" stop-color="#a9b0b8"/><stop offset="1" stop-color="#4d545c"/></radialGradient></defs><circle cx="9.5" cy="14.5" r="6.5" fill="url(#gAd1)" stroke="none"/><circle cx="17.5" cy="6.5" r="5" fill="#2e9e44" stroke="#1d6b2c" stroke-width=".8"/><path d="M17.5 4v5M15 6.5h5" stroke="#fff" stroke-width="1.8"/>',
  paint: '<defs><radialGradient id="gPt1" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#ffffff"/><stop offset=".55" stop-color="#a9b0b8"/><stop offset="1" stop-color="#4d545c"/></radialGradient><radialGradient id="gPt2" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#d6e2ff"/><stop offset=".55" stop-color="#3b6fe0"/><stop offset="1" stop-color="#14327a"/></radialGradient></defs><circle cx="6.5" cy="16.5" r="4.5" fill="url(#gPt1)" stroke="none"/><circle cx="17" cy="8" r="5" fill="url(#gPt2)" stroke="none"/><path d="M4.5 9.5c0-4 3-6.5 6.5-6.5" stroke="#2e9e44" stroke-width="1.6" fill="none"/><path d="m9.5 1.4 2.2 1.6-2 1.9" stroke="#2e9e44" stroke-width="1.6" fill="none"/><path d="M19.5 14.5c0 4-3 6.5-6.5 6.5" stroke="#2e9e44" stroke-width="1.6" fill="none"/><path d="m14.5 22.6-2.2-1.6 2-1.9" stroke="#2e9e44" stroke-width="1.6" fill="none"/>',
  erase: '<defs><radialGradient id="gEr1" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#ffffff"/><stop offset=".55" stop-color="#a9b0b8"/><stop offset="1" stop-color="#4d545c"/></radialGradient></defs><circle cx="9.5" cy="14.5" r="6.5" fill="url(#gEr1)" stroke="none"/><circle cx="17.5" cy="6.5" r="5" fill="#d83b2d" stroke="#8f2018" stroke-width=".8"/><path d="m15.6 4.6 3.8 3.8M19.4 4.6l-3.8 3.8" stroke="#fff" stroke-width="1.8"/>',
  label: '<defs><radialGradient id="gLb1" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#ffd6d6"/><stop offset=".55" stop-color="#e5352b"/><stop offset="1" stop-color="#7a1510"/></radialGradient></defs><circle cx="10" cy="14" r="6.5" fill="url(#gLb1)" stroke="none"/><path d="M14.5 3.5h7v6h-4l-2 2v-2h-1z" fill="#fff" stroke="#505a64" stroke-width=".9" stroke-linejoin="round"/><text x="18" y="8.3" font-size="5.2" text-anchor="middle" fill="#1d2630" stroke="none" font-family="Arial" font-weight="bold">O</text>',
  cell: '<path d="M4 8h11v11H4z" stroke="#303030"/><path d="M4 8l4-4h11l-4 4M15 19l4-4V4" stroke="#303030"/><path d="M4 19V8" stroke="#00a000"/><path d="M4 19h11" stroke="#d00000"/>',
  fit: '<path d="M3 8V3h5M21 8V3h-5M3 16v5h5M21 16v5h-5" stroke="#303030" stroke-width="1.8"/><circle cx="12" cy="12" r="3.2" fill="#a0a0a0" stroke="#505050"/>',
  sites: '<defs><radialGradient id="gSt0" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#d6e2ff"/><stop offset=".55" stop-color="#3b6fe0"/><stop offset="1" stop-color="#14327a"/></radialGradient><radialGradient id="gSt1" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#d6e2ff"/><stop offset=".55" stop-color="#3b6fe0"/><stop offset="1" stop-color="#14327a"/></radialGradient><radialGradient id="gSt2" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#d6e2ff"/><stop offset=".55" stop-color="#3b6fe0"/><stop offset="1" stop-color="#14327a"/></radialGradient><radialGradient id="gSt3" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#d6e2ff"/><stop offset=".55" stop-color="#3b6fe0"/><stop offset="1" stop-color="#14327a"/></radialGradient><radialGradient id="gStM" cx="35%" cy="30%" r="70%"><stop offset="0" stop-color="#fff1c9"/><stop offset=".55" stop-color="#f0a42a"/><stop offset="1" stop-color="#8a4f00"/></radialGradient></defs><circle cx="12" cy="12" r="9.3" fill="none" stroke="#e39a1c" stroke-width="1" stroke-dasharray="2 1.6"/><path d="M5 5L12 12 M19 5L12 12 M5 19L12 12 M19 19L12 12" stroke="#8a929a" stroke-width="1.6"/><circle cx="5" cy="5" r="3.1" fill="url(#gSt0)" stroke="none"/><circle cx="19" cy="5" r="3.1" fill="url(#gSt1)" stroke="none"/><circle cx="5" cy="19" r="3.1" fill="url(#gSt2)" stroke="none"/><circle cx="19" cy="19" r="3.1" fill="url(#gSt3)" stroke="none"/><circle cx="12" cy="12" r="4.4" fill="url(#gStM)" stroke="none"/>',
  calc: '<path d="M5.5 2.5h9l4 4v15h-13z" fill="#fff" stroke="#505050"/><path d="M8 9h8M8 12h8M8 15h5" stroke="#1f5fbf"/>',
  results: '<path d="M3.5 3.5v17h17" stroke="#000"/><path d="M6 17c3-1 4-9 6-9s3 6 7-2" stroke="#1f4e9c" stroke-width="1.6"/>',
};

function tbButton(id, label, icon, act, title) {
  const b = h("button", { class: "tb", id: `tb-${id}`, title: title || label, onclick: act });
  b.innerHTML = `<svg viewBox="0 0 24 24">${ICONS[icon]}</svg>`;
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
  tb.append(chip);
  tb.append(h("div", { class: "sep" }));
  const styleSel = h("select", { class: "tb-select", title: "Display style", onchange: (e) => { S.style = e.target.value; draw(); } },
    h("option", { value: "ballstick" }, "Ball and stick"), h("option", { value: "stick" }, "Sticks"), h("option", { value: "sphere" }, "Space filling"), h("option", { value: "line" }, "Wireframe"));
  tb.append(styleSel,
    tbButton("labels", "Labels", "label", () => { S.labels = !S.labels; renderToolbarState(); draw(); }, "Show atom labels"),
    tbButton("cell", "Cell", "cell", () => { S.showCell = !S.showCell; renderToolbarState(); draw(); }, "Show the unit cell"),
    tbButton("fit", "Fit", "fit", () => { fitView(); }, "Fit the structure in the window"),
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
  $("#st-mode").textContent = ({ select: "Select", measure: "Measure", add: "Add atom", paint: "Change element", erase: "Delete" })[S.mode];
  if (!msgTimer) $("#st-msg").textContent = hintText();
}

function hintText() {
  const hints = {
    select: "Left-drag rotates, right-drag or Ctrl-drag pans, wheel zooms. Click atoms to select them.",
    measure: "Click two atoms for a distance, three for an angle, four for a dihedral.",
    add: `Click an atom to bond a new ${S.element} atom to it.`,
    paint: `Click atoms to change them into ${S.element}.`,
    erase: "Click atoms to delete them. Undo with Ctrl+Z.",
  };
  return S.model ? hints[S.mode] : "Ready";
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
    ["-"],
    ["COF / MOF builder…", () => typeof openBuilder === "function" && openBuilder("framework")],
    ["Polymer builder…", () => typeof openBuilder === "function" && openBuilder("polymer")],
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
    [`${S.light ? "Black" : "White"} background`, () => { S.light = !S.light; setBackground(); }],
    ["Fit to window", () => { fitView(); }, "F"],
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
    ...(typeof openDoctor === "function" ? [["Error doctor (why did my run fail?)…", () => openDoctor()]] : []),
    ["Free-energy diagram", () => showTab("results")],
  ]],
  ["Tools", [
    ...(typeof T !== "undefined" ? T.list : []).map((t) => [`${t.name}: ${t.panel}`, () => showTool(t.key), null, !t.available]),
    ["-"],
    ["How to cite the tools…", () => citeAllDialog()],
  ]],
  ["Server", [
    ["Open the Server window", () => showServer(true)],
    ["Connect to a server…", () => { showServer(true); serverDialog(); }],
    ["Submit this job to the cluster…", () => submitJob()],
    ["-"],
    ["Known hosts…", () => knownHostsDialog()],
  ]],
  ["Help", [
    ["User guide", openUserGuide],
    ["Video tutorials", videosDialog],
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
  fitView();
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
  if (["H", "C", "N", "O", "P", "S", "Se"].includes(e.el)) return "#c8f0c0";
  if (["F", "Cl", "Br", "I", "At"].includes(e.el)) return "#c6e2ff";
  if (e.col === 18) return "#e2d4f7";
  if (e.col <= 2 && e.el !== "H") return "#ffd2c8";
  if (e.row >= 9) return "#f4f0b8";
  if (e.col >= 3 && e.col <= 12) return "#ffe7b8";
  return "#dcdcdc";
}
function periodicTable(onPick, title = "Choose an element") {
  const grid = h("div", { class: "ptable" });
  let close;
  for (const e of PT) {
    const b = h("button", { class: e.el === S.element ? "cur" : "", style: `grid-row:${e.row};grid-column:${e.col};background:${ptColor(e)}`, title: e.el, onclick: () => { close(); onPick(e.el); } }, h("small", {}, e.z), h("b", {}, e.el));
    grid.append(b);
  }
  const legend = h("div", { class: "pt-legend" }, ...[["#c8f0c0", "nonmetals"], ["#c6e2ff", "halogens"], ["#ffe7b8", "transition metals"], ["#ffd2c8", "alkali / alkaline earth"], ["#dcdcdc", "main-group metals, metalloids"], ["#f4f0b8", "lanthanides, actinides"]].map(([c, t]) => h("span", {}, h("span", { class: "dot", style: `background:${c}` }), t)));
  close = modal(title, h("div", {}, grid, legend), [["Cancel", null]]);
}

const USER_GUIDE_URL = "https://github.com/zakir2022/reticore-studio/blob/main/docs/user-guide.md";
async function openUserGuide() {
  const api = window.pywebview && window.pywebview.api;
  if (api && api.open_url) { await api.open_url(USER_GUIDE_URL); return; }
  window.open(USER_GUIDE_URL, "_blank", "noopener");
}

// Video tutorials on YouTube. Entries without a url are listed as coming soon;
// set VIDEO_PLAYLIST_URL to show an "Open the YouTube playlist" button.
const VIDEO_PLAYLIST_URL = "";
const VIDEO_TUTORIALS = [
  ["Complete guide", [
    ["1. Install and a tour of every tab", "https://youtu.be/gO2ar2VIV_Q"],
    ["2. Build and find structures", "https://youtu.be/LSLHR7-xcQo"],
    ["Build a COF and a MOF from scratch", "https://youtu.be/xKMWvRvaObM"],
    ["4. Read and report results", "https://youtu.be/InXBrJff6aE"],
    ["5. Conformers, chirality and ECD/VCD", "https://youtu.be/LoSIYuzMl-U"],
    ["6. Orbitals, ESP maps and charges", "https://youtu.be/G6Pwz1IXJQs"],
    ["7. ISC and RISC rates", "https://youtu.be/kzT22r3LEWU"],
    ["8. Vibrations and transition states", "https://youtu.be/sS_0YfymMEQ"],
    ["9. QTAIM and NCI", "https://youtu.be/eLEiDi0RpYA"],
    ["11. Work function and surface energy", "https://youtu.be/iDBgQppn8ZE"],
    ["12. MD, Notebook and Server", "https://youtu.be/08ZMRN6gEIM"],
  ]],
  ["Input files, explained", [
    ["VASP: INCAR, POSCAR, KPOINTS", "https://youtu.be/dNtp8ZdgZM8"],
    ["Build POTCAR (VASP)", "https://youtu.be/ScCCZHHKATk"],
    ["Quantum ESPRESSO", "https://youtu.be/3El0cdbpBVo"],
    ["CP2K", "https://youtu.be/sbDibx8OfTk"],
    ["ORCA", "https://youtu.be/o-rlFPT-VC4"],
    ["Gaussian", "https://youtu.be/TmxyH_7_Gp4"],
    ["GAMESS", "https://youtu.be/OPx35Xcv0TQ"],
    ["Siesta", "https://youtu.be/3Ys7B1W123Q"],
    ["Jaguar", "https://youtu.be/YtecO_ADImE"],
    ["QuantumATK", "https://youtu.be/pjdD521fYlc"],
  ]],
  ["Tools inside the Studio", [
    ["reticore", "https://youtu.be/BZKhvPfeJBE"],
    ["FrameGap", "https://youtu.be/TtaKchvbVaE"],
    ["FrameFlaw", "https://youtu.be/vE52__ehYCc"],
    ["MXHetero", "https://youtu.be/t3-L2M5R-HA"],
    ["OpenFrameCat", "https://youtu.be/_oH4mF-ZyhQ"],
  ]],
];

function videosDialog() {
  const body = h("div", { class: "help", style: "max-width:520px" },
    h("p", {}, "Short videos that walk through the Studio on real examples. They open in your browser."));
  for (const [group, list] of VIDEO_TUTORIALS) {
    body.append(h("h4", {}, group));
    const ul = h("ul", { class: "video-list" });
    for (const [title, url] of list) {
      ul.append(h("li", {}, url
        ? h("a", { href: "#", onclick: (e) => { e.preventDefault(); openExternal(url); } }, `▶ ${title}`)
        : h("span", { class: "muted" }, `${title} (coming soon)`)));
    }
    body.append(ul);
  }
  const buttons = [["Close", null]];
  if (VIDEO_PLAYLIST_URL) buttons.unshift(["Open the YouTube playlist", () => openExternal(VIDEO_PLAYLIST_URL), true]);
  modal("Video tutorials", body, buttons);
}

function helpDialog() {
  modal("Getting started", h("div", { class: "help", style: "max-width:560px" },
    h("p", {}, "The usual order of work is below. Each step has its own tab on the right."),
    h("h4", {}, "1. Get a structure"), h("p", {}, "File > Open reads CIF, XYZ, POSCAR, PDB, Gaussian and Quantum ESPRESSO files. File > Examples has a porphine and a bipyridine framework. To draw a molecule, choose an element and use the Add atom tool."),
    h("h4", {}, "2. Edit it"), h("p", {}, "Select atoms by clicking (Shift adds more). Build menu: change elements, add hydrogens, set a bond length, make a supercell, set the cell or put a molecule in a box. Every step can be undone."),
    h("h4", {}, "3. Find sites"), h("p", {}, "The Sites panel finds N4 pockets, N2 chelates and open metal sites. Click a marker, place a metal, then add an adsorbate."),
    h("h4", {}, "4. Set up a calculation"), h("p", {}, "The Calculation panel writes complete inputs for VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian and GAMESS. Preview the files, then save the job folder as a zip. Tick Add submit script to include a SLURM, PBS or SGE script for your cluster; save the cluster as a profile to fill it in once."),
    h("h4", {}, "5. Look at results"), h("p", {}, "Open an output file to see the energy, convergence and, for TD-DFT runs, the UV-Vis spectrum. The free-energy panel draws reaction diagrams and the limiting potential."),
    h("h4", {}, "6. Work on your cluster"), h("p", {}, "The Server button at the top right connects to your cluster over SSH: move files between this computer and the cluster, open terminals, submit the current job with Submit to server, and watch your queue. Passwords are only ever kept in the system keychain.")),
    [["Open the full user guide", openUserGuide, true], ["Close", null]]);
}
function keysDialog() {
  const rows = [["Left drag", "rotate"], ["Right drag / Ctrl+drag", "move (pan)"], ["Wheel / Shift+drag", "zoom"], ["Click atom", "select (Shift+click adds)"], ["Ctrl+O / Ctrl+S", "open / save"], ["Ctrl+Z / Ctrl+Y", "undo / redo"], ["Ctrl+A", "select all"], ["Delete", "delete selected atoms"], ["Esc", "clear selection, back to Select tool"], ["F", "fit to window"], ["1 – 5", "Select, Measure, Add atom, Change, Delete tools"]];
  modal("Mouse and keyboard", h("table", { class: "help" }, ...rows.map(([a, b]) => h("tr", {}, h("td", {}, a), h("td", {}, b)))));
}
function aboutDialog() {
  modal("About Reticore Studio", h("div", { style: "max-width:460px" },
    h("p", {}, `Reticore Studio ${S.info.version}, using reticore ${S.info.reticore}.`),
    h("p", { class: "muted" }, "Building framework and molecular models, finding metal sites, writing calculation inputs and reading results."),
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
  toast(r.sites.length ? `${r.sites.length} site${r.sites.length > 1 ? "s" : ""} found` : "No sites found", r.sites.length ? "" : "warn");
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
    const fits = !S.model || p.any || p.periodic === periodic || !p.periodic;
    g.append(h("div", { class: `prog ${S.program === k ? "sel" : ""} ${fits ? "" : "disabled"}`, title: fits ? "" : "Needs a periodic cell: use Build > Put molecule in a box", onclick: () => { S.program = k; S.files = null; renderFiles(); renderCalcForm(); } },
      h("b", {}, p.label), h("span", {}, p.subtitle || (p.periodic ? "periodic, plane waves" : "molecules and clusters"))));
  }
}

function renderCalcForm() {
  if (!S.info) return;
  renderProgramGrid();
  const f = $("#calc-form");
  f.innerHTML = "";
  const p = S.info.programs[S.program];
  const head = $("#calc-settings-h");
  if (head) { head.dataset.help = `calculation.${S.program}`; applyHelp(head.parentElement); }
  if (p.kind === "schema") {
    renderSchemaForm(p, f);
    const notes = $("#calc-notes");
    notes.innerHTML = "";
    schemaNotes(p, notes);
    return;
  }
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
    if (S.program === "vasp") renderPotcarPanel(f);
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
  renderClusterForm();
}

function calcOptions() {
  if (S.info.programs[S.program]?.kind === "schema") return schemaOptions();
  const o = { ...calcState };
  delete o._prog;
  if (S.program === "vasp" && o.potcar) o.potcar_choice = { ...PC.choice };
  else delete o.potcar;
  // The method and basis fields belong to the molecular codes. CP2K has no basis
  // field, so never send it a molecular basis set such as def2-SVP.
  if (S.info.programs[S.program]?.periodic) { delete o.basis; delete o.method; }
  if (o.metal_index !== "" && o.metal_index != null) o.metal_index = +o.metal_index - 1; else o.metal_index = null;
  o.kpts = o.kpts ? String(o.kpts).trim().split(/[\s,x]+/).map(Number) : null;
  if (o.kpts && o.kpts.length !== 3) o.kpts = null;
  if (cluster.enabled && S.info.cluster_programs?.[S.program]) o.cluster = clusterProfile();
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

// ------------------------------------------------------------------ cluster job script
// Cluster settings are saved as named profiles on this computer (the server
// keeps them in the user's settings folder), so each cluster is filled in once.
const cluster = { enabled: false, saved: { last: null, profiles: [] }, p: null };

async function loadClusters() {
  try { cluster.saved = await api("/api/clusters", undefined, { quiet: true }); } catch { return; }
  const last = cluster.saved.profiles.find((x) => x.name === cluster.saved.last);
  if (last) { cluster.p = structuredClone(last); cluster.enabled = true; }
  renderClusterForm();
}

function clusterProfile() {
  const p = cluster.p;
  return { ...p, nodes: +p.nodes || 1, cores: +p.cores || 1, mem_gb: +p.mem_gb || 1 };
}

function renderClusterForm() {
  const f = $("#cluster-form");
  if (!f || !S.info) return;
  if (!cluster.p) cluster.p = structuredClone(S.info.cluster_defaults);
  const p = cluster.p;
  p.executables ||= {}; p.program_modules ||= {};
  const prog = S.program, spec = S.info.cluster_programs?.[prog];
  f.innerHTML = "";
  $("#cluster-notes").innerHTML = "";
  const on = h("input", { type: "checkbox" });
  on.checked = cluster.enabled;
  on.addEventListener("change", () => { cluster.enabled = on.checked; renderClusterForm(); });
  f.append(field("Add submit script", on));
  if (!spec) { f.append(h("p", { class: "muted small" }, "No cluster script for this program yet.")); return; }
  if (!cluster.enabled) return;

  const bind = (obj, key, input) => {
    input.value = obj[key] ?? "";
    input.addEventListener("input", () => { obj[key] = input.value; renderClusterSummary(); });
    return input;
  };
  const pick = h("select", {}, h("option", { value: "" }, "New profile…"),
    ...cluster.saved.profiles.map((x) => h("option", { value: x.name }, x.name)));
  pick.value = cluster.saved.profiles.some((x) => x.name === p.name) ? p.name : "";
  pick.addEventListener("change", () => {
    const sel = cluster.saved.profiles.find((x) => x.name === pick.value);
    cluster.p = structuredClone(sel || { ...S.info.cluster_defaults, name: "" });
    renderClusterForm();
  });
  const sched = h("select", {}, ...Object.entries(S.info.schedulers).map(([k, label]) => h("option", { value: k }, label)));
  const mpi = h("select", {}, ...[["auto", "auto (srun on SLURM, else mpirun)"], ["srun", "srun"], ["mpirun", "mpirun"]].map(([k, l]) => h("option", { value: k }, l)));
  const ta = (obj, key, ph) => bind(obj, key, h("textarea", { rows: 2, placeholder: ph, spellcheck: "false" }));
  const top = (label, input) => { const r = field(label, input); r.classList.add("top"); return r; };
  sched.addEventListener("change", () => renderClusterForm());
  f.append(
    field("Profile", pick),
    field("Profile name", bind(p, "name", h("input", { placeholder: "e.g. Hawk" }))),
    field("Scheduler", bind(p, "scheduler", sched)),
    field(p.scheduler === "slurm" ? "Partition" : "Queue", bind(p, "partition", h("input", { placeholder: "default" }))),
    field("Account / project", bind(p, "account", h("input", { placeholder: "none" }))),
    field("Nodes", bind(p, "nodes", h("input", { type: "number", min: 1 }))),
    field("Cores per node", bind(p, "cores", h("input", { type: "number", min: 1 }))),
    field("Memory per node (GB)", bind(p, "mem_gb", h("input", { type: "number", min: 1, step: "any" }))),
    field("Wall time", bind(p, "walltime", h("input", { placeholder: "HH:MM:SS or D-HH:MM:SS" }))),
  );
  if (spec.layout === "mpi") f.append(field("MPI launcher", bind(p, "mpi", mpi)));
  if (p.scheduler === "sge") f.append(field("Parallel env.", bind(p, "pe", h("input", { placeholder: "smp" }))));
  if (prog === "gamess") f.append(field("GAMESS version", bind(p, "gamess_version", h("input", { placeholder: "00" }))));
  f.append(
    field(`${spec.label} executable`, bind(p.executables, prog, h("input", { placeholder: spec.exe }))),
    top(`Modules for ${spec.label}`, ta(p.program_modules, prog, `module load ${prog}`)),
    top("Modules for every job", ta(p, "modules", "module purge")),
    top("Other setup lines", ta(p, "setup", "ulimit -s unlimited")),
    top("Extra scheduler lines", ta(p, "directives", p.scheduler === "slurm" ? "#SBATCH --qos=normal" : p.scheduler === "sge" ? "#$ -l h=node01" : "#PBS -l place=scatter")),
    field("E-mail when done", bind(p, "email", h("input", { placeholder: "none" }))),
    h("div", { class: "btn-row" },
      h("button", { class: "btn", onclick: saveClusterProfile }, "Save profile"),
      h("button", { class: "btn primary", onclick: () => submitJob(), title: "Upload the job folder to a connected server and submit it" }, "Submit to server…"),
      cluster.saved.profiles.some((x) => x.name === p.name) ? h("button", { class: "btn", onclick: deleteClusterProfile }, "Delete profile") : null),
  );
  renderClusterSummary();
}

function renderClusterSummary() {
  const n = $("#cluster-notes");
  if (!n || !cluster.enabled || !cluster.p) return;
  const spec = S.info.cluster_programs?.[S.program];
  if (!spec) return;
  const p = clusterProfile();
  const nodes = spec.layout === "mpi" ? p.nodes : 1;
  const perCore = Math.floor((p.mem_gb * 1024) / p.cores);
  const lines = [`The job asks for ${nodes} node(s) × ${p.cores} cores and ${p.mem_gb} GB per node; the script is saved in the job folder.`];
  if (spec.layout !== "mpi" && p.nodes > 1) lines.push(`${spec.label} runs on one node, so only 1 node is requested.`);
  if (S.program === "orca") lines.push(`The input gets %pal nprocs ${p.cores} and %maxcore ${Math.max(100, Math.floor(perCore * 0.75))} MB (75 % of the memory per core).`);
  if (S.program === "gaussian") lines.push(`The input gets %nprocshared=${p.cores} and %mem=${Math.max(100, Math.floor(p.mem_gb * 1024 * 0.85))}MB (85 % of the request).`);
  if (S.program === "gamess") lines.push(`The input gets MWORDS=${Math.max(1, Math.floor(perCore * 0.75 / 8))} per process.`);
  if (["orca", "gaussian"].includes(S.program)) lines.push("The CPU cores field above is replaced by the cores asked for here.");
  n.innerHTML = "";
  lines.forEach((t) => n.append(h("div", { class: "msg" }, t)));
}

async function saveClusterProfile() {
  if (!cluster.p.name?.trim()) { toast("Give the profile a name first", "warn"); return; }
  cluster.saved = await api("/api/clusters", { profile: clusterProfile() });
  toast(`Saved cluster profile ${cluster.p.name}`);
  renderClusterForm();
}

async function deleteClusterProfile() {
  cluster.saved = await api(`/api/clusters/${encodeURIComponent(cluster.p.name)}`, null, { method: "DELETE" });
  cluster.p = structuredClone(S.info.cluster_defaults);
  renderClusterForm();
}

// ------------------------------------------------------------------ results
const resultFiles = new WeakMap();  // parsed result -> the file it came from (publication figures)
$("#result-in").addEventListener("change", async (e) => {
  const files = [...e.target.files];
  e.target.value = "";
  if (!files.length) return;
  const out = [];
  let lastFile = null;
  for (const f of files) {
    const fd = new FormData(); fd.append("file", f);
    try { const r = await api("/api/result", fd); resultFiles.set(r, f); out.push(r); lastFile = f; } catch (err) { /* toast already shown */ }
  }
  if (!out.length) return;
  S.results = out;
  S.result = out[out.length - 1];
  S.resultFile = lastFile;
  renderResult();
});

function renderResult() {
  const box = $("#result-view");
  box.innerHTML = "";
  for (const r of S.results || (S.result ? [S.result] : [])) renderOneResult(box, r);
}
function renderOneResult(box, r) {
  const stem = (r.filename || "result").replace(/\.[^.]+$/, "");
  const sec = h("div", { class: "section" });
  const conv = r.kind === "bands" || r.kind === "dos" ? null : r.converged;
  sec.append(h("h3", {}, r.filename, conv == null ? h("span", { class: "badge ok" }, r.kind) : h("span", { class: `badge ${conv ? "ok" : "bad"}` }, conv ? "converged" : "not converged")));
  const kv = h("div", { class: "kv" });
  const rows = [["Program", r.program || r.code]];
  if (r.energy != null || !["bands", "dos"].includes(r.kind)) rows.push(["Energy", r.energy != null ? `${fmt(r.energy, 6)} eV` : "–"]);
  if (r.energy != null && r.energy_hartree == null) rows.push(["", `${fmt(r.energy / 27.211386, 8)} Eh`]);
  if (r.max_force != null) rows.push(["Max force", `${fmt(r.max_force, 4)} eV/Å`]);
  if (r.magnetization != null) rows.push(["Magnetisation", `${fmt(r.magnetization, 3)} μB`]);
  if (r.n_ionic_steps != null) rows.push(["Ionic steps", r.n_ionic_steps]);
  if (r.formula) rows.push(["Formula", r.formula]);
  rows.push(...extraRows(r));
  for (const [k, v] of rows) kv.append(h("div", {}, k), h("div", {}, String(v)));
  sec.append(kv);
  for (const m of r.messages || []) sec.append(h("div", { class: "msg warn" }, m));
  const row = h("div", { class: "btn-row" });
  if (r.structure) row.append(h("button", { class: "btn", onclick: () => { setModel(r.structure); draw(true); } }, "Show final geometry in 3D"));
  row.append(h("button", { class: "btn", onclick: () => { if (resultFiles.has(r)) S.resultFile = resultFiles.get(r); figFromResultFile().catch(() => {}); }, title: "Spectra and convergence from this file, styled for a journal" }, "Publication figure…"));
  sec.append(row);
  box.append(sec);
  for (const c of r.charts || []) box.append(chartSection(c, stem));
  for (const t of r.tables || []) box.append(tableSection(t, stem));
  if (!r.spectrum && r.excitations?.length) box.append(excitationTable(r.excitations));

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
    s.append(svg("line", { x1: X(e.wavelength_nm), x2: X(e.wavelength_nm), y1: H - B, y2: H - B - (e.f_osc / fmax) * (H - T - B) * 0.9, stroke: "#d62728", "stroke-width": 1.2 }));
  }
  const d = xs.map((x, i) => `${i ? "L" : "M"}${X(x).toFixed(1)},${Y(ys[i]).toFixed(1)}`).join("");
  s.append(svg("path", { d, fill: "none", stroke: "#1f4e9c", "stroke-width": 1.5 }));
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
  const req = { pathway: $("#fed-path").value, energies, gas, U: +$("#fed-U").value, pH: +$("#fed-pH").value };
  const r = await api("/api/fed", req);
  const out = $("#fed-out");
  out.innerHTML = "";
  out.append(fedChart(r.diagram));
  const kv = h("div", { class: "kv", style: "margin-top:6px" }, h("div", {}, "Limiting potential"), h("div", {}, `${fmt(r.U_L, 3)} V`), h("div", {}, "Limiting step"), h("div", {}, r.potential_determining_step));
  if (r.max_chemical_step != null) kv.append(h("div", {}, "Largest chemical step"), h("div", {}, `${fmt(r.max_chemical_step, 3)} eV`));
  out.append(kv);
  out.append(h("div", { class: "btn-row" }, h("button", { class: "btn", onclick: () => figFromFed(req).catch(() => {}) }, "Publication figure…")));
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
    if (i) { const pv = diag[i - 1][1], px = L + (i - 1) * slot + (slot - w) / 2 + w; s.append(svg("line", { x1: px, x2: xa, y1: Y(pv), y2: Y(v), stroke: "#808080", "stroke-dasharray": "3 3" })); }
    s.append(svg("line", { x1: xa, x2: xb, y1: Y(v), y2: Y(v), stroke: "#000000", "stroke-width": 2.5 }));
    s.append(svg("text", { x: (xa + xb) / 2, y: Y(v) - 5, "text-anchor": "middle", style: "fill:#1a1a1a" }, v.toFixed(2)));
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
  if (document.getElementById("app").classList.contains("server")) {  // keys belong to the Server window
    if (e.key === "Escape") $("#modal-back").classList.remove("open");
    return;
  }
  const mod = e.ctrlKey || e.metaKey;
  if (mod && e.key.toLowerCase() === "z") { e.preventDefault(); e.shiftKey ? redoAct() : undo(); }
  else if (mod && e.key.toLowerCase() === "y") { e.preventDefault(); redoAct(); }
  else if (mod && e.key.toLowerCase() === "o") { e.preventDefault(); openDialog(); }
  else if (mod && e.key.toLowerCase() === "s") { e.preventDefault(); saveAsDialog(); }
  else if (mod && e.key.toLowerCase() === "a") { e.preventDefault(); if (S.model) { S.model.symbols.forEach((_, i) => S.sel.add(i)); draw(); renderSelection(); renderAtomTable(); } }
  else if (e.key === "Delete" || e.key === "Backspace") { if (S.sel.size) deleteSelected(); }
  else if (e.key === "Escape") { $("#modal-back").classList.remove("open"); closeMenus(); clearSelection(); setMode("select"); }
  else if (e.key === "f" || e.key === "F") { fitView(); }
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
  loadHelp();
  render();
  loadClusters();
  setMode("select");
  api("/api/ready", {}, { quiet: true }).catch(() => {});
  startTools();
}
window.addEventListener("DOMContentLoaded", start);
