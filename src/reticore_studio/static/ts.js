/* Reticore Studio: the TS tab (transition states).
 *
 * Four panels: a VASP NEB / CI-NEB set-up with image checks, the NEB energy
 * profile from the finished run, Gaussian / ORCA TS + IRC inputs, and a
 * checker for TS outputs (imaginary modes, animated, and the IRC profile).
 * Loaded with `defer`, after studio.js, whose helpers it uses ($, h, api,
 * toast, field, saveFile, fmt, svg, ticks, S, setModel). The tab adds its own
 * button and section, so the page markup needs only the script tag. Every
 * name is kept inside one function scope so it cannot clash with other tabs.
 */
(() => {
"use strict";

const T = {
  opts: null,
  neb: { initial: null, final: null, setup: null, result: null },
  mol: { reactant: null, product: null, guess: null, files: null, sel: null },
  out: null,           // last /api/ts/read result
  modeSel: null,       // index into out.frequencies
  amp: 0.5,
  viewers: {},
  charts: {},          // id -> function(theme) returning an <svg>
};

const TREFS = [
  ["VTST tools: nudged elastic band and climbing image (Henkelman group)", "https://theory.cm.utexas.edu/vtsttools/neb"],
  ["G. Henkelman, B. P. Uberuaga, H. Jónsson, J. Chem. Phys. 113, 9901 (2000): climbing-image NEB", "https://doi.org/10.1063/1.1329672"],
  ["S. Smidstrup et al., J. Chem. Phys. 140, 214106 (2014): IDPP interpolation", "https://doi.org/10.1063/1.4878664"],
  ["Gaussian 16: Opt (TS, QST2, QST3) and IRC keywords", "https://gaussian.com/irc/"],
  ["ORCA 6.1 manual: NEB-TS and IRC", "https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/neb.html"],
];

// ------------------------------------------------------------------ helpers
const tsec = (title, ...kids) => h("div", { class: "section" }, h("h3", {}, title), ...kids);
const tbtn = (label, fn, primary = false, extra = {}) => h("button", { class: `btn small ${primary ? "primary" : ""}`, onclick: () => Promise.resolve().then(fn).catch(() => {}), ...extra }, label);
const tin = (id, value, type = "number", extra = {}) => h("input", { id, type, value, step: "any", ...extra });
const tsel = (id, options, value, labels = {}) => {
  const s = h("select", { id });
  for (const o of options) s.append(h("option", { value: o, selected: String(o) === String(value) }, labels[o] || o));
  return s;
};
const tval = (id) => $(`#${id}`)?.value;
const tchk = (id) => !!$(`#${id}`)?.checked;
const b64text = (t) => btoa(unescape(encodeURIComponent(t)));
const saveText = (name, text) => saveFile(name, b64text(text));
function tpick(accept = "", { multiple = false, dir = false } = {}) {
  return new Promise((resolve) => {
    const i = h("input", { type: "file", accept, style: "display:none" });
    if (multiple) i.multiple = true;
    if (dir) { i.webkitdirectory = true; i.multiple = true; }
    i.addEventListener("change", () => { resolve([...i.files]); i.remove(); });
    document.body.append(i); i.click();
  });
}
function plain(m) { return { name: m.name, symbols: m.symbols, positions: m.positions, cell: m.cell, pbc: m.pbc }; }
function keepInputs(box) {
  const keep = {};
  for (const el of box.querySelectorAll("input, select")) {
    if (!el.id) continue;
    keep[el.id] = el.type === "checkbox" ? el.checked : el.value;
  }
  return keep;
}
function restoreInputs(box, keep) {
  for (const [id, v] of Object.entries(keep)) {
    const el = box.querySelector(`#${id}`);
    if (!el) continue;
    if (el.type === "checkbox") el.checked = v; else el.value = v;
  }
}

// ------------------------------------------------------------------ small 3D viewers
function tsViewer(id) {
  const el = $(`#${id}`);
  if (!el || S.no3d || typeof $3Dmol === "undefined") return null;
  if (T.viewers[id] && T.viewers[id].el === el) return T.viewers[id].v;
  el.innerHTML = "";
  const v = $3Dmol.createViewer(el, { backgroundColor: S.light ? "#ffffff" : "#0b0f14", antialias: true });
  T.viewers[id] = { el, v };
  return v;
}
function playMovie(id, xyz, { loop = "backAndForth", interval = 60, cell = null } = {}) {
  const v = tsViewer(id);
  if (!v) return;
  v.stopAnimate?.();
  v.clear();
  v.addModelsAsFrames(xyz, "xyz");
  v.setStyle({}, { stick: { radius: 0.12, colorscheme: "Jmol" }, sphere: { scale: 0.25, colorscheme: "Jmol" } });
  if (cell) drawCellLines(v, cell);
  v.zoomTo();
  v.render();
  v.animate({ loop, interval, reps: 0 });
}
function drawCellLines(v, cell) {
  const [a, b, c] = cell;
  const p = (i, j, k) => ({ x: i * a[0] + j * b[0] + k * c[0], y: i * a[1] + j * b[1] + k * c[1], z: i * a[2] + j * b[2] + k * c[2] });
  const E = [[[0,0,0],[1,0,0]],[[0,0,0],[0,1,0]],[[0,0,0],[0,0,1]],[[1,0,0],[1,1,0]],[[1,0,0],[1,0,1]],[[0,1,0],[1,1,0]],[[0,1,0],[0,1,1]],[[0,0,1],[1,0,1]],[[0,0,1],[0,1,1]],[[1,1,0],[1,1,1]],[[1,0,1],[1,1,1]],[[0,1,1],[1,1,1]]];
  for (const [s, e] of E) v.addLine({ start: p(...s), end: p(...e), color: "#5d6b7a", dashed: false });
}

// ------------------------------------------------------------------ charts
const TCOL = {
  dark: { bg: null, text: "#dfe6ee", muted: "#8b9aab", grid: "rgba(255,255,255,.06)", line: "#33b8a5", pt: "#e9a23b", ts: "#e0605b" },
  light: { bg: "#ffffff", text: "#1d2631", muted: "#5d6b7a", grid: "rgba(0,0,0,.08)", line: "#1f8f80", pt: "#c77d12", ts: "#c0392b" },
};
/* x/y points, optional smooth curve, the TS marked, barriers bracketed. */
function profileChart(p, theme = "dark") {
  const c = TCOL[theme];
  // on screen the chart fills the 400 px side panel; exported figures are wider
  const W = theme === "dark" ? 400 : 560, H = theme === "dark" ? 290 : 330, L = 56, R = 14, Tp = 18, B = 46;
  const xs = [...p.points.map((q) => q.x), ...(p.curve ? p.curve.x : [])];
  const ys = [...p.points.map((q) => q.y), ...(p.curve ? p.curve.y : [])];
  const x0 = Math.min(...xs), x1 = Math.max(...xs) || 1;
  const lo = Math.min(...ys), hi = Math.max(...ys), pad = (hi - lo) * 0.14 || 0.5;
  const y0 = lo - pad, y1 = hi + pad * 1.6;
  const X = (v) => L + ((v - x0) / ((x1 - x0) || 1)) * (W - L - R);
  const Y = (v) => Tp + (1 - (v - y0) / (y1 - y0)) * (H - Tp - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart", xmlns: SVGNS, "font-family": "Helvetica, Arial, sans-serif" });
  if (c.bg) s.append(svg("rect", { x: 0, y: 0, width: W, height: H, fill: c.bg }));
  const txt = (x, y, t, a = {}) => s.append(svg("text", { x, y, style: `fill:${c.text}`, "font-size": 13, ...a }, t));
  for (const t of ticks(y0, y1, 6)) {
    s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), stroke: c.grid }));
    s.append(svg("text", { x: L - 6, y: Y(t) + 4, "text-anchor": "end", style: `fill:${c.muted}`, "font-size": 12 }, +t.toFixed(3)));
  }
  for (const t of ticks(x0, x1, 7)) s.append(svg("text", { x: X(t), y: H - B + 17, "text-anchor": "middle", style: `fill:${c.muted}`, "font-size": 12 }, +t.toFixed(3)));
  s.append(svg("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, stroke: c.muted }), svg("line", { x1: L, x2: L, y1: Tp, y2: H - B, stroke: c.muted }));
  txt((L + W - R) / 2, H - 10, p.xlabel, { "text-anchor": "middle", "font-size": 14 });
  txt(16, (Tp + H - B) / 2, p.ylabel, { "text-anchor": "middle", "font-size": 14, transform: `rotate(-90 16 ${(Tp + H - B) / 2})` });
  if (p.curve) {
    const d = p.curve.x.map((x, i) => `${i ? "L" : "M"}${X(x).toFixed(1)},${Y(p.curve.y[i]).toFixed(1)}`).join("");
    s.append(svg("path", { d, fill: "none", stroke: c.line, "stroke-width": 2.4 }));
  } else {
    const d = p.points.map((q, i) => `${i ? "L" : "M"}${X(q.x).toFixed(1)},${Y(q.y).toFixed(1)}`).join("");
    s.append(svg("path", { d, fill: "none", stroke: c.line, "stroke-width": 2.2 }));
  }
  const big = p.points.length <= 40;
  p.points.forEach((q, i) => {
    const isTs = i === p.tsIndex;
    if (big || isTs) s.append(svg("circle", { cx: X(q.x), cy: Y(q.y), r: isTs ? 5.5 : 4, fill: isTs ? c.ts : c.pt, stroke: c.bg || "#0b0f14", "stroke-width": 1.2 }));
    if (p.labels && big && p.points.length <= 16) s.append(svg("text", { x: X(q.x), y: Y(q.y) + 17, "text-anchor": "middle", style: `fill:${c.muted}`, "font-size": 10.5 }, p.labels[i]));
  });
  if (p.top != null) {
    const yT = Y(p.top.y);
    s.append(svg("line", { x1: L, x2: W - R, y1: yT, y2: yT, stroke: c.ts, "stroke-dasharray": "4 4", "stroke-width": 1 }));
    txt(X(p.top.x), yT - 8, p.top.label, { "text-anchor": X(p.top.x) > W - 140 ? "end" : X(p.top.x) < L + 140 ? "start" : "middle", style: `fill:${c.ts}`, "font-size": 13, "font-weight": 600 });
  }
  if (p.corner) p.corner.forEach((line, i) => txt(W - R - 4, Tp + 14 + i * 16, line, { "text-anchor": "end", "font-size": 12.5 }));
  return s;
}
function svgText(node) {
  const n = node.cloneNode(true);
  n.setAttribute("xmlns", SVGNS);
  n.setAttribute("width", 1120); n.setAttribute("height", 660);  // light theme: 560 x 330 view box
  return new XMLSerializer().serializeToString(n);
}
async function exportChart(key, kind, base) {
  const make = T.charts[key];
  if (!make) return;
  const str = svgText(make("light"));
  const b64 = b64text(str);
  if (kind === "svg") { await saveFile(`${base}.svg`, b64); return; }
  const img = new Image();
  await new Promise((res, rej) => { img.onload = res; img.onerror = rej; img.src = `data:image/svg+xml;base64,${b64}`; });
  const cv = document.createElement("canvas");
  cv.width = 2240; cv.height = 1320;
  const g = cv.getContext("2d");
  g.fillStyle = "#fff"; g.fillRect(0, 0, cv.width, cv.height);
  g.drawImage(img, 0, 0, cv.width, cv.height);
  await saveFile(`${base}.png`, cv.toDataURL("image/png").split(",")[1]);
}
function chartBox(key, make, base, extra = []) {
  T.charts[key] = make;
  return h("div", {},
    make("dark"),
    h("div", { class: "btn-row" }, tbtn("Save PNG…", () => exportChart(key, "png", base)), tbtn("Save SVG…", () => exportChart(key, "svg", base)), ...extra));
}

// ------------------------------------------------------------------ structure slots
async function readStructureFile() {
  const [f] = await tpick();
  if (!f) return null;
  const fd = new FormData();
  fd.append("file", f, f.name);
  return api("/api/ts/structure", fd);
}
function slot(group, role, label, hint) {
  const m = T[group][role];
  const info = m ? `${m.name || "structure"} · ${m.formula || m.symbols.length + " atoms"}${m.pbc && m.pbc.some((x) => x) ? " · periodic" : ""}` : hint;
  return h("div", { class: "ts-slot" },
    h("div", { class: "ts-slot-l" }, h("b", {}, label), h("span", { class: m ? "" : "muted" }, info)),
    h("div", { class: "ts-slot-b" },
      tbtn("Viewer", () => { if (!needModel()) return; T[group][role] = { ...plain(S.model), formula: S.model.formula }; renderTs(); }, false, { title: "Use the structure in the 3D view" }),
      tbtn("File…", async () => { const m2 = await readStructureFile(); if (m2) { T[group][role] = m2; renderTs(); } }, false, { title: "POSCAR, CONTCAR, CIF, XYZ, Gaussian or ORCA output…" }),
      m ? tbtn("Show", () => setModel(m), false, { title: "Show it in the 3D view" }) : null));
}

// ------------------------------------------------------------------ the tab
function installTab() {
  if ($("#tab-ts")) return;
  const tabs = $("#tabs");
  const btn = h("button", { "data-tab": "ts", title: "Transition states: VASP NEB / CI-NEB, Gaussian and ORCA TS searches, IRC" }, "TS");
  const tools = tabs.querySelector('[data-tab="tools"]');
  tools ? tabs.insertBefore(btn, tools) : tabs.append(btn);
  btn.addEventListener("click", () => showTab("ts"));
  const sec = h("section", { class: "tab", id: "tab-ts" }, h("p", { class: "muted small" }, "Loading…"));
  const anchor = $("#tab-tools");
  anchor ? anchor.parentNode.insertBefore(sec, anchor) : $("#side").append(sec);
  document.head.append(h("style", {}, `
    .ts-slot { display:flex; justify-content:space-between; align-items:center; gap:8px; padding:6px 0; border-top:1px dashed var(--line); }
    .ts-slot:first-of-type { border-top:0; }
    .ts-slot-l { display:flex; flex-direction:column; min-width:0; }
    .ts-slot-l span { font-size:11.5px; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; max-width:190px; }
    .ts-slot-b { display:flex; gap:4px; flex:none; }
    .btn.small { padding:4px 9px; font-size:12px; }
    .ts-view { position:relative; height:230px; border:1px solid var(--line); border-radius:5px; margin-top:8px; overflow:hidden; background:#ffffff; }
    .ts-seg { display:flex; gap:0; margin:2px 0 8px; }
    .ts-seg button { flex:1; background:#ffffff; border:1px solid var(--line); padding:6px 4px; cursor:pointer; color:var(--muted); font-size:12px; }
    .ts-seg button:first-child { border-radius:5px 0 0 5px; } .ts-seg button:last-child { border-radius:0 5px 5px 0; }
    .ts-seg button.on { color:#ffffff; background:var(--accent); border-color:var(--accent); font-weight:600; }
    .ts-freqs { display:flex; flex-wrap:wrap; gap:4px; margin:6px 0; }
    .ts-freqs button { background:#ffffff; border:1px solid var(--line); border-radius:4px; padding:3px 7px; font-size:12px; cursor:pointer; color:var(--text); }
    .ts-freqs button.imag { color:var(--danger); border-color:rgba(224,96,91,.6); }
    .ts-freqs button.on { outline:2px solid var(--accent); }
    .ts-verdict { padding:8px 10px; border-radius:5px; margin:6px 0; font-size:12.5px; line-height:1.4; }
    .ts-verdict.ok { background:rgba(87,194,122,.12); border:1px solid rgba(87,194,122,.5); }
    .ts-verdict.bad { background:rgba(224,96,91,.12); border:1px solid rgba(224,96,91,.5); }
    .ts-verdict.unk { background:rgba(233,162,59,.1); border:1px solid rgba(233,162,59,.5); }
    .ts-big { display:grid; grid-template-columns:1fr 1fr 1fr; gap:6px; margin:8px 0; }
    .ts-big div { background:#ffffff; border:1px solid var(--line); border-radius:5px; padding:6px 8px; }
    .ts-big b { display:block; font-size:17px; color:var(--text); }
    .ts-big span { font-size:11px; color:var(--muted); }
    #tab-ts pre.code { white-space:pre-wrap; overflow-wrap:anywhere; }
    .ts-refs a { color:var(--accent); } .ts-refs li { margin:3px 0; font-size:11.5px; }
  `));
}

async function startTs() {
  installTab();
  try { T.opts = await api("/api/ts/options", undefined, { quiet: true }); } catch (e) { $("#tab-ts").innerHTML = "<p class='muted'>The TS tools could not start.</p>"; return; }
  T.panel = "neb";
  renderTs();
}

function renderTs() {
  const box = $("#tab-ts");
  if (!box || !T.opts) return;
  const keep = keepInputs(box);
  box.innerHTML = "";
  T.viewers = {};
  const seg = h("div", { class: "ts-seg" });
  for (const [k, lab] of [["neb", "VASP NEB"], ["nebres", "NEB results"], ["mol", "Gaussian / ORCA"], ["check", "Check TS + IRC"]]) {
    seg.append(h("button", { class: T.panel === k ? "on" : "", onclick: () => { T.panel = k; renderTs(); } }, lab));
  }
  box.append(seg);
  ({ neb: renderNeb, nebres: renderNebRes, mol: renderMol, check: renderCheck })[T.panel](box);
  box.append(h("div", { class: "section ts-refs" }, h("h3", {}, "Methods and references"),
    h("ul", { style: "margin:0; padding-left:16px" }, ...TREFS.map(([t, u]) => h("li", {}, h("a", { href: u, target: "_blank", rel: "noopener" }, t))))));
  if (keep["tm-name"] && keep["tm-name"] === T.autoName) delete keep["tm-name"];  // follow the structures until typed over
  T.autoName = $("#tm-name")?.value;
  restoreInputs(box, keep);
  afterRender();
}
function afterRender() {
  if (T.panel === "neb" && T.neb.setup) playMovie("ts-neb-view", T.neb.setup.movie, { cell: T.neb.setup.cell });
  if (T.panel === "nebres" && T.neb.result?.movie) playMovie("ts-nebres-view", T.neb.result.movie, { interval: 120 });
  if (T.panel === "check" && T.out) showModeOrMovie();
}

// ------------------------------------------------------------------ 1. VASP NEB set-up
function renderNeb(box) {
  const d = T.opts.neb_defaults;
  box.append(tsec("End points",
    h("div", { class: "small muted" }, "The relaxed initial and final states, with the same atoms in the same order (CONTCARs of the two relaxations work best)."),
    slot("neb", "initial", "Initial (00)", "not set"),
    slot("neb", "final", "Final (last)", "not set")));
  box.append(tsec("NEB settings (VTST)",
    field("Job name", tin("tn-name", d.name, "text")),
    field("Images", tin("tn-images", d.images, "number", { min: 1, max: 32, step: 1 })),
    field("Interpolation", tsel("tn-interp", ["idpp", "linear"], d.interpolation, { idpp: "IDPP (image-dependent pair potential)", linear: "Linear" })),
    field("Climbing image", h("input", { type: "checkbox", id: "tn-climb", checked: d.climb, title: "LCLIMB = .TRUE.: the highest image climbs to the saddle point" })),
    field("SPRING (eV/Å²)", tin("tn-spring", d.spring)),
    field("Optimizer (IOPT)", tsel("tn-iopt", Object.keys(T.opts.iopt), d.iopt, Object.fromEntries(Object.entries(T.opts.iopt).map(([k, v]) => [k, `${k}: ${v}`])))),
    field("ENCUT (eV)", tin("tn-encut", d.encut)),
    field("EDIFFG (eV/Å)", tin("tn-ediffg", d.ediffg)),
    field("ISPIN", tsel("tn-ispin", [1, 2], d.ispin)),
    field("Dispersion", tsel("tn-ivdw", [12, 11, 0], d.ivdw, { 12: "D3(BJ) (IVDW = 12)", 11: "D3 zero (IVDW = 11)", 0: "none" })),
    field("k-points", tin("tn-kpts", d.kpoints, "text")),
    field("Cores per image", tin("tn-npi", d.nprocs_per_image, "number", { step: 1 })),
    h("div", { class: "btn-row" }, tbtn("Check and preview", () => nebSetup(false)), tbtn("Save NEB folder…", () => nebSetup(true), true))));
  if (T.neb.setup) box.append(nebReport(T.neb.setup));
}
function nebSettings() {
  return {
    name: tval("tn-name"), images: +tval("tn-images"), interpolation: tval("tn-interp"), climb: tchk("tn-climb"),
    spring: +tval("tn-spring"), iopt: +tval("tn-iopt"), encut: +tval("tn-encut"), ediffg: +tval("tn-ediffg"),
    ispin: +tval("tn-ispin"), ivdw: +tval("tn-ivdw"), kpoints: tval("tn-kpts"), nprocs_per_image: +tval("tn-npi"),
  };
}
async function nebSetup(save) {
  if (!T.neb.initial || !T.neb.final) { toast("Set the initial and final structures first", "warn"); return; }
  const r = await api("/api/ts/neb/setup", { initial: plain(T.neb.initial), final: plain(T.neb.final), settings: nebSettings(), save });
  T.neb.setup = r;
  renderTs();
  if (save) await saveFile(r.filename, r.content_b64);
}
function nebReport(r) {
  const rep = r.report;
  const warn = r.warnings.length ? r.warnings.map((w) => h("div", { class: "msg warn" }, w)) : [h("div", { class: "msg" }, h("span", { class: "badge ok" }, "OK"), " No problems found in the images.")];
  const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, h("th", {}, "Image"), h("th", {}, "Step (Å)"), h("th", {}, "Shortest (Å)"), h("th", {}, "Pair"))));
  const tb = h("tbody");
  for (const row of rep.rows) {
    tb.append(h("tr", {}, h("td", {}, row.image), h("td", {}, row.step == null ? "–" : row.step.toFixed(3)),
      h("td", { style: row.clashes.length ? "color:var(--danger)" : "" }, row.shortest == null ? "–" : row.shortest.toFixed(3)), h("td", {}, row.shortest_pair || "")));
  }
  t.append(tb);
  const files = h("div", {});
  const names = Object.keys(r.preview);
  T.nebPrev = T.nebPrev && names.includes(T.nebPrev) ? T.nebPrev : "INCAR";
  const drawPrev = () => {
    files.innerHTML = "";
    const tabs = h("div", { class: "file-tabs" });
    for (const n of names) tabs.append(h("button", { class: n === T.nebPrev ? "active" : "", onclick: () => { T.nebPrev = n; drawPrev(); } }, n));
    files.append(tabs, h("pre", { class: "code", style: "max-height:220px" }, r.preview[T.nebPrev]));
  };
  drawPrev();
  return tsec("Image check",
    h("div", { class: "ts-big" },
      h("div", {}, h("b", {}, `${rep.path_length.toFixed(2)} Å`), h("span", {}, "path length")),
      h("div", {}, h("b", {}, `${(rep.max_step ?? 0).toFixed(2)} Å`), h("span", {}, "largest image step")),
      h("div", {}, h("b", {}, rep.suggested_images), h("span", {}, "images for ≈0.8 Å"))),
    ...warn,
    rep.movers.length ? h("div", { class: "small muted", style: "margin-top:6px" }, "Atoms that move most: ", rep.movers.map((m) => `${m.atom} ${m.d.toFixed(2)} Å`).join(", ")) : null,
    h("div", { class: "ts-view", id: "ts-neb-view" }),
    h("div", { class: "small muted" }, "The interpolated band, played back and forth. POTCAR order: ", h("b", {}, r.potcar_order.join(" "))),
    h("div", { class: "scroll", style: "margin-top:8px; max-height:180px" }, t),
    h("div", { class: "btn-row" }, tbtn("Save band as XYZ movie…", () => saveText(`${tval("tn-name") || "neb"}_band.xyz`, r.movie))),
    files);
}

// ------------------------------------------------------------------ 2. NEB results
function renderNebRes(box) {
  box.append(tsec("Load a finished NEB",
    h("div", { class: "small muted" }, "Open the run folder (00 … NN with OUTCAR and CONTCAR in each), a .zip of it, or neb.dat from nebbarrier.pl. The profile uses the forces along the band to draw the curve, as nebspline.pl does."),
    field("E(00), eV", tin("tr-e0", "", "number", { placeholder: "from 00/OUTCAR" })),
    field("E(last), eV", tin("tr-e1", "", "number", { placeholder: "from NN/OUTCAR" })),
    h("div", { class: "btn-row" },
      tbtn("Open NEB folder…", () => nebResults(true), true),
      tbtn("Open .zip, neb.dat or files…", () => nebResults(false)))));
  if (T.neb.result) box.append(nebResultView(T.neb.result));
}
async function nebResults(dir) {
  let files = await tpick(dir ? "" : ".zip,.dat,*", { multiple: true, dir });
  if (!files.length) return;
  files = files.filter((f) => /(^|\/)(OUTCAR[^/]*|CONTCAR|POSCAR|neb\.dat)$/i.test(f.webkitRelativePath || f.name) || /\.zip$/i.test(f.name));
  if (!files.length) { toast("No OUTCAR, CONTCAR, POSCAR, neb.dat or .zip among those files", "warn"); return; }
  const fd = new FormData();
  for (const f of files) fd.append("files", f, f.webkitRelativePath || f.name);
  fd.append("e_first", tval("tr-e0") || "");
  fd.append("e_last", tval("tr-e1") || "");
  T.neb.result = await api("/api/ts/neb/results", fd);
  renderTs();
}
function nebResultView(r) {
  const top = r.spline_max_E >= r.highest_image_energy ? { x: r.spline_max_s, y: r.spline_max_E } : { x: r.points.find((p) => p.label === r.highest_image).s, y: r.highest_image_energy };
  const make = (theme) => profileChart({
    points: r.points.map((p) => ({ x: p.s, y: p.E })), labels: r.points.map((p) => p.label),
    curve: r.spline, tsIndex: r.points.findIndex((p) => p.label === r.highest_image),
    top: { ...top, label: `E‡ = ${r.barrier_forward.toFixed(3)} eV` },
    corner: [`ΔE = ${r.reaction_energy.toFixed(3)} eV`, `E‡(reverse) = ${r.barrier_reverse.toFixed(3)} eV`],
    xlabel: r.units.distance === "image" ? "image" : "reaction coordinate (Å)", ylabel: "E − E(initial) (eV)",
  }, theme);
  const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, h("th", {}, "Image"), h("th", {}, "s (Å)"), h("th", {}, "ΔE (eV)"), h("th", {}, "F∥ (eV/Å)"), h("th", {}, "max F"))));
  const tb = h("tbody");
  for (const p of r.points) tb.append(h("tr", { class: p.label === r.highest_image ? "sel" : "" }, h("td", {}, p.label), h("td", {}, fmt(p.s, 3)), h("td", {}, fmt(p.E, 4)), h("td", {}, fmt(p.F, 3)), h("td", {}, p.fmax == null ? "–" : fmt(p.fmax, 3))));
  t.append(tb);
  return tsec("Energy profile",
    h("div", { class: "ts-big" },
      h("div", {}, h("b", {}, `${r.barrier_forward.toFixed(3)} eV`), h("span", {}, `forward barrier · ${r.kj.forward} kJ/mol`)),
      h("div", {}, h("b", {}, `${r.barrier_reverse.toFixed(3)} eV`), h("span", {}, `reverse barrier · ${r.kj.reverse} kJ/mol`)),
      h("div", {}, h("b", {}, `${r.reaction_energy.toFixed(3)} eV`), h("span", {}, `reaction energy · ${r.kj.reaction} kJ/mol`))),
    ...r.notes.map((n) => h("div", { class: "msg warn" }, n)),
    chartBox("neb", make, "neb_profile", [tbtn("neb.dat…", () => saveText("neb.dat", r.neb_dat)), tbtn("spline.dat…", () => saveText("spline.dat", r.spline_dat))]),
    h("div", { class: "small muted" }, `Highest image ${r.highest_image}; the spline maximum lies at s = ${r.spline_max_s.toFixed(3)} Å. With the climbing image on, image ${r.highest_image} is the saddle point.`),
    r.movie ? h("div", { class: "ts-view", id: "ts-nebres-view" }) : null,
    r.movie ? h("div", { class: "btn-row" }, tbtn("Save movie.xyz…", () => saveText("movie.xyz", r.movie))) : null,
    h("div", { class: "scroll", style: "margin-top:8px; max-height:200px" }, t));
}

// ------------------------------------------------------------------ 3. Gaussian / ORCA inputs
function renderMol(box) {
  const d = T.opts.ts_defaults;
  const prog = tval("tm-prog") || T.molProg || d.program;
  T.molProg = prog;
  const modes = T.opts.modes[prog];
  const mode = modes[T.molMode] ? T.molMode : Object.keys(modes)[0];
  T.molMode = mode;
  const need = { ts: ["guess"], qst2: ["reactant", "product"], qst3: ["reactant", "product", "guess"], optts: ["guess"], nebts: ["reactant", "product", "guess?"] }[mode];
  const progSel = tsel("tm-prog", ["gaussian", "orca"], prog, { gaussian: "Gaussian 16", orca: "ORCA 6" });
  progSel.addEventListener("change", () => { T.molProg = progSel.value; T.molMode = null; renderTs(); });
  const modeSel = tsel("tm-mode", Object.keys(modes), mode, modes);
  modeSel.addEventListener("change", () => { T.molMode = modeSel.value; renderTs(); });
  const slots = [];
  for (const r of need) {
    const role = r.replace("?", "");
    const lab = { reactant: "Reactant", product: "Product", guess: "TS guess" }[role];
    slots.push(slot("mol", role, r.endsWith("?") ? `${lab} (optional)` : lab, r.endsWith("?") ? "optional: improves NEB-TS" : "not set"));
  }
  box.append(tsec("TS search",
    field("Program", progSel), field("Method", modeSel),
    h("div", { class: "small muted" }, {
      ts: "Berny saddle search from your guess, exact Hessian first (CalcFC); Freq; then IRC both ways (RCFC).",
      qst2: "Synchronous transit search between reactant and product (same atom order); Freq; then IRC.",
      qst3: "QST2 with your TS guess as the third structure; Freq; then IRC.",
      optts: "OptTS with the exact Hessian (Calc_Hess), recomputed every few steps; Freq; IRC both ways.",
      nebts: "IDPP path, climbing-image NEB, then a TS optimisation from the climbing image; Freq; IRC.",
    }[mode]),
    ...slots));
  const compOk = prog === "orca";
  const funcs = T.opts.functionals.filter((f) => compOk || !["r2SCAN-3c", "PBEh-3c"].includes(f));
  box.append(tsec("Level of theory and IRC",
    field("Job name", tin("tm-name", molName() || d.name, "text")),
    field("Functional", tsel("tm-func", funcs, d.functional)),
    field("Basis set", tsel("tm-basis", T.opts.bases, d.basis)),
    field("Dispersion (D3)", h("input", { type: "checkbox", id: "tm-disp", checked: d.dispersion })),
    field("Solvent", tsel("tm-solv", T.opts.solvents, d.solvent, { "": "gas phase" })),
    field("Charge", tin("tm-charge", d.charge, "number", { step: 1 })),
    field("Multiplicity", tin("tm-mult", d.multiplicity, "number", { step: 1, min: 1 })),
    field(prog === "orca" ? "Recalc_Hess every" : "RecalcFC every", tin("tm-recalc", d.recalc_hess, "number", { step: 1, min: 0, title: "0 = only at the start" })),
    mode === "nebts" ? field("NEB images", tin("tm-nimg", d.neb_images, "number", { step: 1 })) : null,
    mode === "nebts" ? field("Pre-optimise ends", h("input", { type: "checkbox", id: "tm-preopt", checked: d.preopt })) : null,
    field("Run IRC", h("input", { type: "checkbox", id: "tm-irc", checked: d.irc })),
    field(prog === "orca" ? "IRC MaxIter" : "IRC MaxPoints", tin("tm-ircn", d.irc_points, "number", { step: 1 })),
    prog === "gaussian" ? field("IRC StepSize (0.01 bohr)", tin("tm-ircs", d.irc_step, "number", { step: 1 })) : null,
    prog === "gaussian" ? field("IRC LQA", h("input", { type: "checkbox", id: "tm-lqa", checked: d.irc_lqa, title: "Local quadratic approximation predictor instead of the default HPC" })) : null,
    field("Cores", tin("tm-np", d.nprocs, "number", { step: 1 })),
    prog === "orca" ? field("maxcore (MB)", tin("tm-maxcore", d.maxcore, "number", { step: 1 })) : field("Memory (GB)", tin("tm-mem", d.mem_gb, "number", { step: 1 })),
    h("div", { class: "btn-row" }, tbtn("Preview input", () => molInputs(false)), tbtn("Save job folder…", () => molInputs(true), true)),
    h("div", { id: "tm-prev" })));
  if (T.mol.files) drawMolFiles();
}
function molName() {
  const m = T.mol.guess || T.mol.reactant || S.model;
  return m?.name ? m.name.replace(/[^A-Za-z0-9_.-]/g, "_").slice(0, 30).replace(/(_ts)?$/, "_ts") : "";
}
function molSettings() {
  return {
    program: T.molProg, mode: T.molMode, name: tval("tm-name"), functional: tval("tm-func"), basis: tval("tm-basis"),
    dispersion: tchk("tm-disp"), solvent: tval("tm-solv"), charge: +tval("tm-charge"), multiplicity: +tval("tm-mult"),
    recalc_hess: +tval("tm-recalc"), neb_images: +(tval("tm-nimg") || 8), preopt: tchk("tm-preopt"),
    irc: tchk("tm-irc"), irc_points: +tval("tm-ircn"), irc_step: +(tval("tm-ircs") || 10), irc_lqa: tchk("tm-lqa"),
    nprocs: +tval("tm-np"), mem_gb: +(tval("tm-mem") || 16), maxcore: +(tval("tm-maxcore") || 2000),
  };
}
async function molInputs(save) {
  const structures = {};
  for (const role of ["reactant", "product", "guess"]) if (T.mol[role]) structures[role] = plain(T.mol[role]);
  const r = await api("/api/ts/inputs", { structures, settings: molSettings() });
  T.mol.files = r.files;
  drawMolFiles();
  if (save) await saveFile(r.filename, r.content_b64);
}
function drawMolFiles() {
  const box = $("#tm-prev");
  if (!box) return;
  box.innerHTML = "";
  const names = Object.keys(T.mol.files);
  if (!names.includes(T.mol.sel)) T.mol.sel = names[0];
  const tabs = h("div", { class: "file-tabs" });
  for (const n of names) tabs.append(h("button", { class: n === T.mol.sel ? "active" : "", onclick: () => { T.mol.sel = n; drawMolFiles(); } }, n));
  box.append(tabs, h("pre", { class: "code", style: "max-height:260px" }, T.mol.files[T.mol.sel]));
}

// ------------------------------------------------------------------ 4. check a TS and its IRC
function renderCheck(box) {
  box.append(tsec("Check a TS and its IRC",
    h("div", { class: "small muted" }, "Open a Gaussian .log or ORCA .out from the TS search (Freq, IRC, NEB-TS), or an ORCA _IRC_Full_trj.xyz / _MEP_trj.xyz. A true transition state has exactly one imaginary frequency, and its IRC falls to reactant and product on either side."),
    h("div", { class: "btn-row" }, tbtn("Open output…", openOutput, true))));
  const r = T.out;
  if (!r) return;
  if (r.type === "trajectory") {
    box.append(tsec(`${r.name}: ${r.frames} frames`,
      h("div", { class: "ts-view", id: "ts-mode-view" }),
      h("div", { class: "btn-row" }, tbtn("Save movie…", () => saveText(r.name, r.movie)))));
  } else {
    const v = r.verdict;
    const cls = !v ? "unk" : v.ok === true ? "ok" : v.ok === false ? "bad" : "unk";
    const freqs = h("div", { class: "ts-freqs" });
    r.frequencies.slice(0, 12).forEach((f, i) => {
      if (i >= r.modes.length) return;
      freqs.append(h("button", { class: `${f < 0 ? "imag" : ""} ${i === T.modeSel ? "on" : ""}`, onclick: () => { T.modeSel = i; renderTs(); }, title: "Animate this mode" }, `${f < 0 ? `${Math.abs(f).toFixed(1)}i` : f.toFixed(1)}`));
    });
    const sec = tsec(`${r.program === "gaussian" ? "Gaussian" : "ORCA"}: ${r.name}`,
      v ? h("div", { class: `ts-verdict ${cls}` }, h("b", {}, cls === "ok" ? "✓ Transition state. " : cls === "bad" ? "✗ Not a transition state. " : "? "), v.text) : null,
      r.energy == null && !r.symbols.length ? null : h("div", { class: "kv" },
        h("div", {}, "Energy"), h("div", {}, r.energy == null ? "–" : `${r.energy.toFixed(6)} Eh`),
        h("div", {}, "Optimisation"), h("div", {}, r.converged === true ? "converged" : r.converged === false ? h("span", { style: "color:var(--danger)" }, "not converged") : "–"),
        h("div", {}, "Atoms"), h("div", {}, r.symbols.length || "–")),
      r.frequencies.length ? h("div", { class: "small muted", style: "margin-top:6px" }, "Lowest frequencies (cm⁻¹); click one to animate it:") : null,
      freqs);
    if (r.frequencies.length && r.symbols.length) {
      sec.append(h("div", { class: "ts-view", id: "ts-mode-view" }),
        field("Amplitude (Å)", h("input", { type: "range", min: 0.1, max: 1.2, step: 0.05, value: T.amp, id: "tc-amp", oninput: (e) => { T.amp = +e.target.value; showModeOrMovie(); } })),
        h("div", { class: "btn-row" },
          tbtn("Save mode movie…", saveModeMovie), tbtn("Displaced +…", () => saveDisplaced("plus")), tbtn("Displaced −…", () => saveDisplaced("minus")),
          tbtn("TS to viewer", () => toViewer(r))));
    }
    box.append(sec);
    if (r.neb) box.append(orcaNebView(r));
  }
  if (r.irc) box.append(ircView(r));
}
async function toViewer(r) {
  const xyz = `${r.symbols.length}\n${r.name}\n` + r.symbols.map((s, i) => `${s} ${r.positions[i].join(" ")}`).join("\n") + "\n";
  const fd = new FormData();
  fd.append("file", new Blob([xyz]), `${r.name.replace(/\.[^.]+$/, "")}_ts.xyz`);
  const m = await api("/api/open", fd);
  setModel(m);
}
async function openOutput() {
  const [f] = await tpick(".log,.out,.xyz,.txt");
  if (!f) return;
  const fd = new FormData();
  fd.append("file", f, f.name);
  T.out = await api("/api/ts/read", fd);
  const imag = (T.out.frequencies || []).findIndex((x) => x < 0);
  T.modeSel = imag >= 0 ? imag : (T.out.frequencies?.length ? 0 : null);
  T.panel = "check";
  renderTs();
}
async function modeData() {
  const r = T.out;
  const key = `${r.name}|${T.modeSel}|${T.amp}`;
  if (T.modeCache?.key === key) return T.modeCache.data;
  const data = await api("/api/ts/mode", { symbols: r.symbols, positions: r.positions, mode: r.modes[T.modeSel], amplitude: T.amp, label: `${r.name} mode ${r.frequencies[T.modeSel]} cm-1` }, { quiet: true });
  T.modeCache = { key, data };
  return data;
}
async function showModeOrMovie() {
  const r = T.out;
  if (!r) return;
  if (r.type === "trajectory") { playMovie("ts-mode-view", r.movie, { interval: 90 }); return; }
  if (T.modeSel == null || !r.modes?.length) { if (r.irc?.movie) playMovie("ts-irc-view", r.irc.movie, { interval: 90 }); return; }
  const d = await modeData();
  playMovie("ts-mode-view", d.movie, { loop: "forward", interval: 50 });
  if (r.irc?.movie) playMovie("ts-irc-view", r.irc.movie, { interval: 90 });
}
async function saveModeMovie() { const d = await modeData(); await saveText(`${T.out.name.replace(/\.[^.]+$/, "")}_mode${T.modeSel + 1}.xyz`, d.movie); }
async function saveDisplaced(which) { const d = await modeData(); await saveText(`${T.out.name.replace(/\.[^.]+$/, "")}_mode${T.modeSel + 1}_${which}.xyz`, d[which]); }

function ircView(r) {
  const p = r.irc;
  const base = (r.name || "irc").replace(/\.[^.]+$/, "");
  const make = (theme) => profileChart({
    points: p.x.map((x, i) => ({ x: p.x_unit === "step" || p.x_unit === "frame" ? i + 1 : x, y: p.dE_kcal[i] })),
    tsIndex: p.ts_index,
    top: { x: p.x_unit === "step" || p.x_unit === "frame" ? p.ts_index + 1 : p.x[p.ts_index], y: 0, label: "TS" },
    corner: [`first end: ${p.first_end_kcal.toFixed(2)} kcal/mol`, `last end: ${p.last_end_kcal.toFixed(2)} kcal/mol`],
    xlabel: p.x_unit === "step" ? "IRC step" : p.x_unit === "frame" ? "frame" : "reaction coordinate (amu½ bohr)",
    ylabel: "E − E(TS) (kcal/mol)",
  }, theme);
  return tsec("IRC profile",
    h("div", { class: "ts-big" },
      h("div", {}, h("b", {}, `${p.barrier_from_first_kcal.toFixed(2)}`), h("span", {}, "barrier from first end (kcal/mol)")),
      h("div", {}, h("b", {}, `${p.barrier_from_last_kcal.toFixed(2)}`), h("span", {}, "barrier from last end (kcal/mol)")),
      h("div", {}, h("b", {}, p.points), h("span", {}, p.both_sides ? "points, both directions" : "points, one direction"))),
    ...p.notes.map((n) => h("div", { class: "msg warn" }, n)),
    chartBox("irc", make, `${base}_irc`, [tbtn("CSV…", () => saveText(`${base}_irc.csv`, p.csv))]),
    p.movie ? h("div", { class: "ts-view", id: "ts-irc-view" }) : null,
    p.movie ? h("div", { class: "btn-row" }, tbtn("Save IRC movie…", () => saveText(`${base}_irc.xyz`, p.movie))) : null,
    h("div", { class: "small muted" }, "The ends of the IRC are only approximate minima: optimise them as the reactant and product before quoting barriers."));
}
function orcaNebView(r) {
  const n = r.neb;
  const pts = n.rows.map((x) => ({ x: n.has_dist ? x.dist : x.image, y: x.dE_kcal }));
  const k = n.rows.reduce((b, x, i) => (x.dE_kcal > n.rows[b].dE_kcal ? i : b), 0);
  const make = (theme) => profileChart({
    points: pts, labels: n.rows.map((x) => String(x.image)), tsIndex: n.ci ?? k,
    top: { x: n.ts && n.has_dist && n.ts.dist != null ? n.ts.dist : pts[n.ci ?? k].x, y: n.barrier_kcal, label: `${n.ts ? "TS" : "highest image"} ${n.barrier_kcal.toFixed(2)} kcal/mol` },
    xlabel: n.has_dist ? "path length (Å)" : "image", ylabel: "E − E(reactant) (kcal/mol)",
  }, theme);
  return tsec("NEB path (ORCA)", chartBox("orcaneb", make, `${(r.name || "neb").replace(/\.[^.]+$/, "")}_neb`));
}

// ------------------------------------------------------------------ start
installTab();
window.addEventListener("DOMContentLoaded", () => setTimeout(startTs, 0));
})();
