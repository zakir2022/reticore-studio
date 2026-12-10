/* Reticore Studio: the Tools tab.
 *
 * One panel per companion package (FrameGap, FrameFlaw, MXHetero and
 * OpenFrameCat). Each panel carries the tool's version, DOI and a Cite
 * button. Loaded after studio.js and uses its helpers.
 */
"use strict";

const T = {
  list: [], cur: "framegap",
  screenFiles: {},           // FrameGap: file name -> File
  screenRows: [], screenTick: new Set(),
  pristine: null, defects: [], defectSel: null,
  matches: [], matchSel: null, mxReq: null,
  ofcRows: [], ofcDb: "main",
};

// ------------------------------------------------------------------ helpers
function openExternal(url) {
  if (window.pywebview && window.pywebview.api && window.pywebview.api.open_url) window.pywebview.api.open_url(url);
  else window.open(url, "_blank", "noopener");
}
async function copyText(text) {
  try { await navigator.clipboard.writeText(text); }
  catch (e) {
    const ta = h("textarea", { style: "position:fixed;left:-9999px" }); ta.value = text;
    document.body.append(ta); ta.select(); document.execCommand("copy"); ta.remove();
  }
  toast("Copied to the clipboard");
}
const tool = (k) => T.list.find((t) => t.key === k);
const sec = (title, ...kids) => h("div", { class: "section" }, h("h3", {}, title), ...kids);
const btn = (label, fn, primary = false) => h("button", { class: `btn small ${primary ? "primary" : ""}`, onclick: () => Promise.resolve().then(fn).catch(() => {}) }, label);
const sel = (id, options, value) => {
  const s = h("select", { id });
  for (const o of options) { const [v, l] = Array.isArray(o) ? o : [o, o]; s.append(h("option", { value: v, selected: v === value }, l)); }
  return s;
};
const inp = (id, value, type = "number", extra = {}) => h("input", { id, type, value, step: "any", ...extra });
const val = (id) => $(`#${id}`).value;
const nval = (id) => +$(`#${id}`).value;
function pickFiles({ multiple = false, accept = "" } = {}) {
  return new Promise((resolve) => {
    const i = h("input", { type: "file", multiple, accept, style: "display:none" });
    i.addEventListener("change", () => { resolve([...i.files]); i.remove(); });
    document.body.append(i); i.click();
  });
}
function kvTable(rows) {
  const kv = h("div", { class: "kv" });
  for (const [k, v] of rows) kv.append(h("div", {}, k), h("div", {}, v == null ? "–" : String(v)));
  return kv;
}
async function saveZip(r, what) { await saveFile(r.filename, r.content_b64); if (what) toast(what); }

// ------------------------------------------------------------------ cite
function citeDialog(key) {
  const t = tool(key);
  const body = h("div", { style: "max-width:560px" },
    h("p", { class: "muted small" }, `If ${t.name} helps your work, please cite it. Each tool has its own DOI.`),
    h("div", { class: "cite-box" }, t.cite.text),
    h("div", { class: "btn-row" }, btn("Copy citation", () => copyText(t.cite.text), true), btn("Open DOI page", () => openExternal(t.cite.url))),
    h("h4", { style: "margin:14px 0 6px" }, "BibTeX"),
    h("pre", { class: "code" }, t.cite.bibtex),
    h("div", { class: "btn-row" }, btn("Copy BibTeX", () => copyText(t.cite.bibtex))));
  modal(`Cite ${t.name}`, body);
}
function citeAllDialog() {
  const all = T.list.map((t) => t.cite.text).join("\n\n");
  const body = h("div", { style: "max-width:600px" },
    h("p", { class: "muted small" }, "Cite each tool you used. Each one has its own DOI."),
    ...T.list.map((t) => h("div", { class: "cite-box" }, h("b", {}, t.name), h("br"), t.cite.text,
      h("div", { class: "btn-row" }, btn("Copy", () => copyText(t.cite.text)), btn("BibTeX", () => copyText(t.cite.bibtex)), btn("DOI", () => openExternal(t.cite.url))))),
    h("div", { class: "btn-row" }, btn("Copy all four", () => copyText(all), true),
      btn("Copy all as BibTeX", () => copyText(T.list.map((t) => t.cite.bibtex).join("\n\n")))));
  modal("How to cite the tools", body);
}

// ------------------------------------------------------------------ shell
function buildToolsTab() {
  const chips = $("#tool-chips");
  chips.innerHTML = "";
  for (const t of T.list) {
    chips.append(h("button", { class: `tool-chip ${t.key === T.cur ? "active" : ""} ${t.available ? "" : "off"}`, "data-tool": t.key, onclick: () => showTool(t.key) },
      h("b", {}, t.name), h("span", {}, t.panel)));
  }
  renderTool();
}
function showTool(key) {
  T.cur = key;
  showTab("tools");
  $$(".tool-chip").forEach((c) => c.classList.toggle("active", c.dataset.tool === key));
  renderTool();
}
function renderTool() {
  const box = $("#tool-panel"), t = tool(T.cur);
  box.innerHTML = "";
  if (!t) return;
  box.append(h("div", { class: "tool-head" },
    h("div", {}, h("b", {}, t.name), t.version ? h("span", { class: "badge ok", style: "margin-left:6px" }, `v${t.version}`) : h("span", { class: "badge bad", style: "margin-left:6px" }, "not installed"),
      h("div", { class: "small muted" }, t.blurb),
      h("div", { class: "small" }, "DOI ", h("a", { href: "#", onclick: (e) => { e.preventDefault(); openExternal(t.cite.url); } }, t.doi))),
    h("div", { class: "tool-actions" }, helpBtn(`tools.${t.key}`), h("button", { class: "btn small cite-btn", onclick: () => citeDialog(t.key) }, "Cite"))));
  if (!t.available) { box.append(h("p", { class: "muted" }, `${t.name} is not installed in this copy of Reticore Studio.`)); return; }
  ({ framegap: panelFrameGap, frameflaw: panelFrameFlaw, mxhetero: panelMXHetero, openframecat: panelOpenFrameCat })[t.key](box);
}

// ------------------------------------------------------------------ FrameGap
function panelFrameGap(box) {
  box.append(sec("Conduction pathway",
    h("div", { class: "small muted" }, "Classifies how charge can move through the loaded structure: through bonds, π-stacking or metal chains, with a 0D to 3D label."),
    h("div", { class: "btn-row" }, btn("Classify current structure", fgPathway, true)),
    h("div", { id: "fg-path" })));
  box.append(sec("Band-edge alignment",
    h("div", { class: "small muted" }, "Band edges versus vacuum (eV), e.g. from an HSE06 calculation. Compares them with water-splitting and CO₂-reduction potentials."),
    field("VBM (eV)", inp("fg-vbm", -6.0)), field("CBM (eV)", inp("fg-cbm", -3.5)), field("pH", inp("fg-ph", 7)),
    h("div", { class: "btn-row" }, btn("Align", fgEdges, true)),
    h("div", { id: "fg-edges" })));
  box.append(sec("Screen many structures",
    h("div", { class: "small muted" }, "Pick a set of CIF files. Each gets a pathway and descriptors; with a band-gap model loaded, also a predicted gap with uncertainty and a rank."),
    h("div", { class: "btn-row" }, btn("Choose structure files…", fgScreen, true), btn("Load model…", fgLoadModel), btn("Train model from CSV…", fgTrain)),
    h("div", { id: "fg-model", class: "small muted", style: "margin-top:6px" }, T.model || "No band-gap model loaded (FrameGap ships none; train one or load a saved .joblib)."),
    h("div", { id: "fg-screen" })));
  box.append(sec("HSE06 job bundle",
    h("div", { class: "small muted" }, "One VASP job folder per structure, with a manifest and a submit script."),
    field("Functional", sel("fg-func", [["hse06", "HSE06"], ["pbe", "PBE"]], "hse06")),
    field("Relax first", h("input", { type: "checkbox", id: "fg-relax" })),
    field("Band structure", h("input", { type: "checkbox", id: "fg-bands", checked: true })),
    h("div", { class: "btn-row" }, btn("Bundle current structure…", () => fgBundle("current"), true), btn("Bundle ticked screen rows…", () => fgBundle("ticked")))));
  if (T.screenRows.length) fgScreenTable();
}
async function fgPathway() {
  if (!needModel()) return;
  const r = await api("/api/framegap/pathway", { structure: structure() });
  const p = r.pathway, out = $("#fg-path");
  out.innerHTML = "";
  out.append(h("div", { style: "margin-top:8px" }, h("span", { class: "dim-badge" }, p.dimensionality_label), " ", h("b", {}, p.labels.join(" + ") || p.pathway)),
    kvTable([["Through bonds", `${p.through_bond_dim}D`], ["π-stacking", `${p.stacking_dim}D`], ["Metal chains", `${p.metal_chain_dim}D`],
      ["Conjugated atoms", `${fmt(p.conjugated_fraction * 100, 0)} %`], ["Largest π unit", `${p.largest_conjugated_unit} atoms`],
      ["Stacking distance", p.stacking_distance == null ? "–" : `${fmt(p.stacking_distance, 2)} Å`], ["d–π metals", p.dpi_metals]]),
    h("div", { class: "btn-row" }, btn("Select the conjugated atoms in 3D", () => {
      S.sel = new Set(r.conjugated); draw(); renderSelection(); renderAtomTable();
    })));
}
async function fgEdges() {
  const r = await api("/api/framegap/edges", { vbm: nval("fg-vbm"), cbm: nval("fg-cbm"), pH: nval("fg-ph") });
  const out = $("#fg-edges");
  out.innerHTML = "";
  out.append(edgeChart(nval("fg-vbm"), nval("fg-cbm"), r.couples));
  const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, h("th", {}, "Couple"), h("th", {}, "Level (eV)"), h("th", {}, "Driving force"), h("th", {}, ""))));
  const tb = h("tbody");
  for (const c of r.couples) tb.append(h("tr", {}, h("td", {}, c.couple), h("td", {}, fmt(c.level, 2)), h("td", {}, `${fmt(c.driving_force, 2)} eV`), h("td", {}, h("span", { class: `badge ${c.ok ? "ok" : "bad"}` }, c.ok ? "yes" : "no"))));
  t.append(tb);
  out.append(t, h("div", { class: "small muted", style: "margin-top:6px" }, "Task scores (positive = both edges straddle with that margin, eV):"),
    kvTable(Object.entries(r.tasks).map(([k, v]) => [k.replace(/_/g, " "), fmt(v, 2)])));
}
function edgeChart(vbm, cbm, couples) {
  const W = 340, H = 220, L = 44, T_ = 10, B = 12;
  const levels = couples.map((c) => c.level);
  const lo = Math.min(vbm, ...levels) - 0.4, hi = Math.max(cbm, ...levels) + 0.4;
  const Y = (v) => T_ + (1 - (v - lo) / (hi - lo)) * (H - T_ - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart" });
  for (const t of ticks(lo, hi, 6)) s.append(svg("line", { x1: L, x2: W - 8, y1: Y(t), y2: Y(t), class: "grid" }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, t));
  s.append(svg("text", { x: 11, y: H / 2, transform: `rotate(-90 11 ${H / 2})`, "text-anchor": "middle" }, "E vs vacuum (eV)"));
  s.append(svg("rect", { x: L + 8, y: T_, width: 60, height: Y(cbm) - T_, fill: "rgba(79,163,255,.25)" }));
  s.append(svg("rect", { x: L + 8, y: Y(vbm), width: 60, height: H - B - Y(vbm), fill: "rgba(233,162,59,.25)" }));
  s.append(svg("text", { x: L + 38, y: Y(cbm) - 4, "text-anchor": "middle", style: "fill:#1a1a1a" }, `CBM ${cbm.toFixed(2)}`));
  s.append(svg("text", { x: L + 38, y: Y(vbm) + 12, "text-anchor": "middle", style: "fill:#1a1a1a" }, `VBM ${vbm.toFixed(2)}`));
  const shown = couples.filter((c) => ["H+/H2", "O2/H2O", "CO2/CO", "CO2/HCOOH", "CO2/CH3OH", "CO2/CH4"].includes(c.couple));
  let lastY = -1e9;
  shown.sort((a, b) => b.level - a.level).forEach((c) => {
    const y = Y(c.level), col = c.ok ? "#57c27a" : "#e0605b";
    const ty = Math.max(y + 3, lastY + 11);   // keep close labels apart
    lastY = ty;
    s.append(svg("line", { x1: L + 72, x2: W - 92, y1: y, y2: y, stroke: col, "stroke-dasharray": "4 3" }));
    s.append(svg("line", { x1: W - 92, x2: W - 88, y1: y, y2: ty - 3, stroke: col }));
    s.append(svg("text", { x: W - 86, y: ty, style: `fill:${col}` }, c.couple));
  });
  return s;
}
async function fgScreen() {
  const files = await pickFiles({ multiple: true, accept: ".cif,.xyz,.extxyz,.vasp,.poscar,POSCAR,CONTCAR" });
  if (!files.length) return;
  const fd = new FormData();
  T.screenFiles = {};
  for (const f of files) { fd.append("files", f, f.name); T.screenFiles[f.name] = f; }
  toast(`Screening ${files.length} structures…`);
  const r = await api("/api/framegap/screen", fd);
  T.screenRows = r.rows;
  T.screenTick = new Set();
  fgScreenTable();
}
function fgScreenTable() {
  const out = $("#fg-screen");
  if (!out) return;
  out.innerHTML = "";
  const rows = T.screenRows.slice().sort((a, b) => (a.rank_conductor ?? 1e9) - (b.rank_conductor ?? 1e9));
  const hasGap = rows.some((r) => r.ml_gap != null);
  const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, h("th", {}, ""), h("th", {}, "Structure"), h("th", {}, "Dim"), h("th", {}, "Pathway"),
    hasGap ? h("th", {}, "Gap (eV)") : null, hasGap ? h("th", {}, "Rank") : null)));
  const tb = h("tbody");
  for (const r of rows) {
    const tick = h("input", { type: "checkbox", checked: T.screenTick.has(r.file), onclick: (e) => { e.stopPropagation(); e.target.checked ? T.screenTick.add(r.file) : T.screenTick.delete(r.file); } });
    tb.append(h("tr", { title: r.error || "Click to open in 3D", onclick: () => fgOpenRow(r) },
      h("td", {}, tick), h("td", {}, r.name), h("td", {}, r.error ? "error" : r.dimensionality), h("td", {}, r.pathway || ""),
      hasGap ? h("td", {}, r.ml_gap == null ? "–" : `${fmt(r.ml_gap, 2)} ± ${fmt(r.ml_gap_std, 2)}`) : null,
      hasGap ? h("td", {}, r.rank_conductor ?? "–") : null));
  }
  t.append(tb);
  out.append(h("div", { class: "scroll", style: "margin-top:8px" }, t),
    h("div", { class: "small muted" }, `${rows.length} structures. Click a row to open it; tick rows for the bundle.`));
}
async function fgOpenRow(r) {
  const f = T.screenFiles[r.file];
  if (!f) { toast("Choose the files again to open this one", "warn"); return; }
  const fd = new FormData(); fd.append("file", f, f.name);
  const m = await api("/api/open", fd);
  m.name = r.name;
  setModel(m); draw(true);
}
async function fgLoadModel() {
  const [f] = await pickFiles({ accept: ".joblib,.pkl" });
  if (!f) return;
  const fd = new FormData(); fd.append("file", f, f.name);
  const r = await api("/api/framegap/model", fd);
  T.model = `Model loaded: ${r.loaded} (target ${r.target}${r.n_train ? `, ${r.n_train} training structures` : ""}).`;
  $("#fg-model").textContent = T.model;
}
async function fgTrain() {
  const [f] = await pickFiles({ accept: ".csv" });
  if (!f) return;
  modal("Train a band-gap model", h("div", {},
    h("p", { class: "small muted" }, `From ${f.name}. The CSV needs FrameGap's feature columns (from 'framegap featurize') and a column with reference gaps.`),
    field("Gap column", inp("fg-label", "band_gap", "text"))), [["Cancel", null], ["Train", async () => {
    const fd = new FormData(); fd.append("file", f, f.name); fd.append("label", val("fg-label") || "band_gap");
    const r = await api("/api/framegap/train", fd);
    T.model = `Model trained on ${r.trained_on} structures (target ${r.target}).`;
    $("#fg-model").textContent = T.model;
    await saveFile(r.filename, r.content_b64);
  }, true]]);
}
async function fgBundle(which) {
  const opts = { functional: val("fg-func"), relax: $("#fg-relax").checked, bands: $("#fg-bands").checked };
  let structures = [], meta = [];
  if (which === "current") { if (!needModel()) return; structures = [structure()]; }
  else {
    if (!T.screenTick.size) { toast("Tick rows in the screen table first", "warn"); return; }
    for (const file of T.screenTick) {
      const f = T.screenFiles[file]; if (!f) continue;
      const fd = new FormData(); fd.append("file", f, f.name);
      const m = await api("/api/open", fd);
      const row = T.screenRows.find((x) => x.file === file);
      structures.push({ name: row.name, symbols: m.symbols, positions: m.positions, cell: m.cell, pbc: m.pbc });
      meta.push({ ml_gap: row.ml_gap, ml_gap_std: row.ml_gap_std, rank: row.rank_conductor });
    }
  }
  const r = await api("/api/framegap/bundle", { structures, meta, ...opts });
  await saveZip(r);
}

// ------------------------------------------------------------------ FrameFlaw
function panelFrameFlaw(box) {
  box.append(sec("Start from a model COF",
    h("div", { class: "small muted" }, "A small hexagonal COF with the chosen linkage, to try the panel without your own file."),
    field("Linkage", sel("ff-link", T.ffLinkages || ["imine"], "imine")), field("Layers", inp("ff-layers", 1, "number", { min: 1, max: 4 })),
    h("div", { class: "btn-row" }, btn("Build model COF", ffModel, true))));
  box.append(sec("Framework analysis",
    h("div", { class: "small muted" }, "Finds linkages, nodes and linkers and the space group of the loaded COF."),
    h("div", { class: "btn-row" }, btn("Analyse current structure", ffDescribe, true)), h("div", { id: "ff-desc" })));
  const kinds = T.ffKinds || ["hydrolysis", "missing_linker", "missing_node", "edge", "stacking_fault"];
  box.append(sec("Defects",
    h("div", { class: "small muted" }, "Builds chemically valid defects with the right terminal groups, merges symmetry-equivalent ones, and finds the new metal-binding pockets."),
    ...kinds.map((k) => field(k.replace(/_/g, " "), h("input", { type: "checkbox", class: "ff-kind", value: k, checked: ["hydrolysis", "missing_linker", "missing_node"].includes(k) }))),
    h("div", { class: "btn-row" }, btn("Find defects", ffDefects, true), btn("Back to the pristine framework", ffPristine)),
    h("div", { id: "ff-defects" })));
  box.append(sec("PXRD and pores",
    field("Wavelength (Å)", inp("ff-wl", 1.5406)), field("2θ from", inp("ff-t0", 2)), field("2θ to", inp("ff-t1", 40)),
    h("div", { class: "btn-row" }, btn("Simulate pattern", ffPxrd, true)), h("div", { id: "ff-pxrd" })));
  box.append(sec("Formation-energy DFT bundle",
    h("div", { class: "small muted" }, "The pristine framework, every ticked defect type and the released or added molecules, ready to run."),
    field("Program", sel("ff-code", [["vasp", "VASP"], ["atk", "QuantumATK"]], "vasp")),
    h("div", { class: "btn-row" }, btn("Save defect bundle…", ffBundle, true))));
  if (T.defects.length) ffDefectList();
}
const ffKinds = () => $$(".ff-kind").filter((c) => c.checked).map((c) => c.value);
async function ffModel() {
  const m = await api("/api/frameflaw/model", { linkage: val("ff-link"), layers: nval("ff-layers") || 1 });
  T.pristine = null; T.defects = [];
  setModel(m); draw(true); renderTool();
}
async function ffDescribe() {
  if (!needModel()) return;
  const d = await api("/api/frameflaw/describe", { structure: structure() });
  const out = $("#ff-desc"); out.innerHTML = "";
  const rows = [["Formula", d.formula], ["Space group", d.spacegroup], ["Layers", d.layers],
    ["Linkages", Object.entries(d.linkages || {}).map(([k, n]) => `${n} × ${k}`).join(", ") || "none found"]];
  for (const [k, b] of Object.entries(d.blocks || {})) rows.push([k, `${b.count} × ${[...new Set(b.formula)].join(", ")}`]);
  out.append(kvTable(rows));
}
async function ffDefects() {
  if (!needModel()) return;
  const base = T.pristine || structure();
  const r = await api("/api/frameflaw/defects", { structure: base, kinds: ffKinds() });
  T.pristine = base; T.defects = r.defects; T.defectSel = null;
  if (!r.defects.length) toast("No defects of these kinds for this framework", "warn");
  ffDefectList();
}
function ffDefectList() {
  const out = $("#ff-defects"); if (!out) return;
  out.innerHTML = "";
  T.defects.forEach((d, i) => {
    out.append(h("div", { class: `site-card ${T.defectSel === i ? "sel" : ""}`, onclick: () => ffShowDefect(i) },
      h("b", {}, d.label), h("span", { class: "muted small" }, `  ×${d.multiplicity}`),
      h("div", { class: "small muted" }, `${d.kind.replace(/_/g, " ")} · ${d.linkage} · ${d.n_bonds_broken} bond(s) broken` +
        (d.released.length ? ` · releases ${d.released.join(", ")}` : "") + (d.added ? ` · ${d.added} atoms added` : "")),
      d.pockets.length ? h("div", { class: "small" }, `New pockets: ${d.pockets.map((p) => p.kind).join(", ")}`) : null));
  });
  if (T.defects.length) out.append(h("div", { class: "small muted" }, "Click a defect to view it. Pocket donor atoms are selected so you can see them."));
}
function ffShowDefect(i) {
  const d = T.defects[i];
  T.defectSel = i;
  setModel(d.model);
  S.sel = new Set(d.pockets.flatMap((p) => p.donors));
  draw(true); renderSelection(); renderAtomTable(); ffDefectList();
}
async function ffPristine() {
  if (!T.pristine) { toast("No defects built yet", "warn"); return; }
  const m = await api("/api/model", T.pristine);
  T.defectSel = null; setModel(m); draw(true); ffDefectList();
}
async function ffPxrd() {
  if (!needModel()) return;
  const r = await api("/api/frameflaw/pxrd", { structure: structure(), wavelength: nval("ff-wl"), two_theta_min: nval("ff-t0"), two_theta_max: nval("ff-t1") });
  const out = $("#ff-pxrd"); out.innerHTML = "";
  out.append(lineChart(r.two_theta, r.intensity, "2θ (°)", "intensity (arb.)"));
  const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, h("th", {}, "2θ"), h("th", {}, "hkl"), h("th", {}, "d (Å)"), h("th", {}, "I"))));
  const tb = h("tbody");
  for (const p of r.peaks.slice(0, 10)) tb.append(h("tr", {}, h("td", {}, fmt(p.two_theta, 2)), h("td", {}, `(${(p.hkl || []).join(" ")})`), h("td", {}, fmt(p.d, 2)), h("td", {}, fmt(p.intensity, 0))));
  t.append(tb);
  out.append(t);
  if (r.pores) out.append(h("div", { style: "margin-top:8px" }, kvTable([["Largest cavity", `${fmt(r.pores.largest_cavity_diameter, 1)} Å`], ["Void fraction", fmt(r.pores.void_fraction, 2)], ["Accessible", `${fmt(r.pores.accessible_fraction, 2)} (probe ${r.pores.probe} Å)`]])));
}
async function ffBundle() {
  if (!needModel()) return;
  const r = await api("/api/frameflaw/bundle", { structure: T.pristine || structure(), kinds: ffKinds(), code: val("ff-code") });
  await saveZip(r);
}
function lineChart(xs, ys, xl, yl) {
  const W = 340, H = 190, L = 34, R = 8, T_ = 8, B = 30;
  const x0 = Math.min(...xs), x1 = Math.max(...xs), y1 = Math.max(...ys) * 1.05 || 1;
  const X = (v) => L + ((v - x0) / (x1 - x0 || 1)) * (W - L - R), Y = (v) => H - B - (v / y1) * (H - T_ - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart" });
  for (const t of ticks(x0, x1, 7)) s.append(svg("line", { x1: X(t), x2: X(t), y1: T_, y2: H - B, class: "grid" }), svg("text", { x: X(t), y: H - B + 13, "text-anchor": "middle" }, t));
  s.append(svg("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, class: "axis" }), svg("line", { x1: L, x2: L, y1: T_, y2: H - B, class: "axis" }));
  s.append(svg("text", { x: (L + W) / 2, y: H - 3, "text-anchor": "middle" }, xl), svg("text", { x: 11, y: (H - B) / 2, transform: `rotate(-90 11 ${(H - B) / 2})`, "text-anchor": "middle" }, yl));
  s.append(svg("path", { d: xs.map((x, i) => `${i ? "L" : "M"}${X(x).toFixed(1)},${Y(ys[i]).toFixed(1)}`).join(""), fill: "none", stroke: "#33b8a5", "stroke-width": 1.4 }));
  return s;
}

// ------------------------------------------------------------------ MXHetero
function panelMXHetero(box) {
  const o = T.mxOptions || { mxenes: ["Ti3C2"], presets: {} };
  const terms = [["O", "O"], ["OH", "OH"], ["F", "F"], ...Object.keys(o.presets).map((k) => [k, `${k.toUpperCase()}-etched mix (${Object.entries(o.presets[k]).map(([a, b]) => `${a} ${b}`).join(", ")})`])];
  box.append(sec("MXene",
    field("MXene", sel("mx-mx", o.mxenes, "Ti3C2")), field("Termination", sel("mx-term", terms, "O")),
    field("Size (a × b)", h("div", { style: "display:flex;gap:6px" }, inp("mx-na", 1, "number", { min: 1, max: 8 }), inp("mx-nb", 1, "number", { min: 1, max: 8 }))),
    h("div", { class: "btn-row" }, btn("Show MXene slab", mxShow))));
  box.append(sec("Framework layer on top",
    field("Top layer", sel("mx-top", [["cof366", "COF-366-M (porphyrin COF)"], ["c2n", "C₂N"], ["graphene", "Graphene"], ["current", "The structure loaded now"]], "cof366")),
    field("Metal in COF-366", inp("mx-metal", "Co", "text")),
    field("Max strain (%)", inp("mx-strain", 3)), field("Max atoms", inp("mx-atoms", 1000)),
    field("Sort by", sel("mx-sort", [["atoms", "fewest atoms"], ["strain", "lowest strain"]], "atoms")),
    h("div", { class: "btn-row" }, btn("Find lattice matches", mxMatches, true)),
    h("div", { id: "mx-matches" })));
  box.append(sec("Heterostructure",
    field("Gap (Å)", inp("mx-dist", 3.2)), field("Framework sheets", inp("mx-layers", 1, "number", { min: 1, max: 4 })),
    field("Sandwich (both sides)", h("input", { type: "checkbox", id: "mx-both" })),
    h("div", { class: "btn-row" }, btn("Build selected match in 3D", mxStack, true))));
  box.append(sec("DFT input set",
    h("div", { class: "small muted" }, "The interface plus the bare MXene and framework in the same cell, with dispersion and dipole corrections."),
    field("Program", sel("mx-code", [["vasp", "VASP"], ["qe", "Quantum ESPRESSO"], ["cp2k", "CP2K"], ["atk", "QuantumATK"]], "vasp")),
    field("Task", sel("mx-task", [["relax", "Relax (binding energy)"], ["scf", "Single point (charge density, work function)"]], "relax")),
    h("div", { class: "btn-row" }, btn("Save input set…", mxInputs, true))));
  if (T.matches.length) mxMatchTable();
}
function mxBase() {
  const term = val("mx-term");
  return { mxene: val("mx-mx"), termination: term, size: [nval("mx-na") || 1, nval("mx-nb") || 1] };
}
function mxReq() {
  const r = { ...mxBase(), size: [1, 1], top: val("mx-top"), metal: val("mx-metal") || "Co", max_strain: nval("mx-strain") / 100, max_atoms: nval("mx-atoms") || 1000, sort: val("mx-sort") };
  if (r.top === "current") { if (!needModel()) throw new Error("no structure"); r.structure = structure(); }
  return r;
}
async function mxShow() { const m = await api("/api/mxhetero/mxene", mxBase()); setModel(m); draw(true); }
async function mxMatches() {
  const req = mxReq();
  const r = await api("/api/mxhetero/matches", req);
  T.mxReq = req; T.matches = r.matches; T.matchSel = r.matches.length ? 0 : null;
  if (!r.matches.length) toast("No match within these limits. Allow more strain or more atoms.", "warn");
  mxMatchTable();
}
function mxMatchTable() {
  const out = $("#mx-matches"); if (!out) return;
  out.innerHTML = "";
  const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, h("th", {}, "#"), h("th", {}, "Angle"), h("th", {}, "Strain top"), h("th", {}, "Strain MXene"), h("th", {}, "Atoms"))));
  const tb = h("tbody");
  T.matches.forEach((m, i) => tb.append(h("tr", { class: T.matchSel === i ? "sel" : "", title: m.summary, onclick: () => { T.matchSel = i; mxMatchTable(); }, ondblclick: mxStack },
    h("td", {}, i + 1), h("td", {}, `${fmt(m.angle, 1)}°`), h("td", {}, `${fmt(m.strain_top * 100, 2)} %`), h("td", {}, `${fmt(m.strain_bottom * 100, 2)} %`), h("td", {}, m.n_atoms))));
  t.append(tb);
  out.append(h("div", { class: "scroll", style: "margin-top:8px" }, t), h("div", { class: "small muted" }, "Click a row, then Build. Double-click builds at once."));
}
function stackReq() {
  if (T.matchSel == null || !T.mxReq) { toast("Find lattice matches and pick one first", "warn"); throw new Error("no match"); }
  return { ...T.mxReq, index: T.matchSel, distance: nval("mx-dist"), top_layers: nval("mx-layers") || 1, both_sides: $("#mx-both").checked };
}
async function mxStack() { const m = await api("/api/mxhetero/stack", stackReq()); setModel(m); draw(true); }
async function mxInputs() { const r = await api("/api/mxhetero/inputs", { ...stackReq(), code: val("mx-code"), task: val("mx-task") }); await saveZip(r); }

// ------------------------------------------------------------------ OpenFrameCat
function panelOpenFrameCat(box) {
  const o = T.ofcOptions || { metals: ["Mn", "Fe", "Co", "Ni", "Cu", "Zn"], reactions: ["HER", "CO2RR_CO", "NO3RR_NH3"], database: "" };
  box.append(sec("Plan the metal-site jobs",
    h("div", { class: "small muted" }, "For the loaded framework: every N4 pocket, metal, intermediate and plausible spin state, with gas references."),
    h("div", { class: "chk-row" }, ...o.metals.map((m) => h("label", {}, h("input", { type: "checkbox", class: "ofc-metal", value: m, checked: true }), m))),
    h("div", { class: "chk-row" }, ...o.reactions.map((r) => h("label", {}, h("input", { type: "checkbox", class: "ofc-rxn", value: r, checked: true }), r.replace(/_/g, " → ")))),
    field("Job budget (optional)", inp("ofc-budget", "", "number", { placeholder: "all jobs", min: 1 })),
    h("div", { class: "btn-row" }, btn("Plan", ofcPlan, true), btn("Save job bundle…", ofcBundle)),
    h("div", { id: "ofc-plan" })));
  box.append(sec("Results database",
    h("div", { class: "small muted" }, "Add finished bundles (.zip or .tar.gz) to your database, then compare sites."),
    h("div", { class: "small muted", style: "word-break:break-all" }, o.database ? `Stored in ${o.database}` : ""),
    h("div", { class: "btn-row" }, btn("Add finished bundle…", ofcIngest, true)),
    h("div", { id: "ofc-ingest" }),
    field("Data", sel("ofc-db", [["main", "My results"], ["demo", "Demo data (synthetic)"]], T.ofcDb)),
    field("pH", inp("ofc-ph", 0)),
    h("div", { class: "btn-row" }, btn("Show site table", ofcTable, true), btn("Save table as CSV…", ofcCsv)),
    h("div", { id: "ofc-table" })));
  if (T.ofcRows.length) ofcRender();
}
function ofcPlanReq() {
  if (!needModel()) throw new Error("no structure");
  const b = $("#ofc-budget").value;
  return { structure: structure(), metals: $$(".ofc-metal").filter((c) => c.checked).map((c) => c.value), reactions: $$(".ofc-rxn").filter((c) => c.checked).map((c) => c.value), budget: b ? +b : null };
}
async function ofcPlan() {
  const r = await api("/api/openframecat/plan", ofcPlanReq());
  const out = $("#ofc-plan"); out.innerHTML = "";
  out.append(kvTable([["Jobs", r.jobs], ["Structures", r.structures], ["Site jobs", r.by_kind.site], ["Gas references", r.by_kind.gas || 0],
    ["By metal", Object.entries(r.by_metal).map(([k, v]) => `${k} ${v}`).join(", ")], ["States", Object.keys(r.by_state).join(" ")]]));
}
async function ofcBundle() { const r = await api("/api/openframecat/bundle", ofcPlanReq()); await saveZip(r, `${r.n} jobs written`); }
async function ofcIngest() {
  const [f] = await pickFiles({ accept: ".zip,.gz,.tgz,.tar" });
  if (!f) return;
  const fd = new FormData(); fd.append("file", f, f.name);
  const r = await api("/api/openframecat/ingest", fd);
  const out = $("#ofc-ingest"); out.innerHTML = "";
  out.append(h("div", { class: "msg" }, r.summary));
  for (const [id, errs] of Object.entries(r.rejected)) out.append(h("div", { class: "msg warn" }, `${id}: ${errs.join("; ")}`));
  $("#ofc-db").value = "main";
}
async function ofcTable() {
  T.ofcDb = val("ofc-db");
  if (T.ofcDb === "demo") toast("Building demo data the first time takes a few seconds…");
  const r = await api("/api/openframecat/table", { database: T.ofcDb, pH: nval("ofc-ph") });
  T.ofcRows = r.rows; T.ofcSynthetic = r.synthetic; T.ofcStats = r.stats;
  if (!r.rows.length) toast(T.ofcDb === "main" ? "Your database is empty. Add a finished bundle first, or look at the demo data." : "No rows", "warn");
  ofcRender();
}
function ofcRender() {
  const out = $("#ofc-table"); if (!out) return;
  out.innerHTML = "";
  if (!T.ofcRows.length) return;
  if (T.ofcSynthetic) out.append(h("div", { class: "msg warn" }, "Synthetic demo numbers for learning the workflow. Never quote them."));
  const cols = ["framework", "site", "metal", "ground_unpaired", ...Object.keys(T.ofcRows[0]).filter((k) => k.startsWith("dG_") || k.startsWith("U_L_"))];
  const nice = (k) => k === "ground_unpaired" ? "unp." : k.replace("U_L_", "U_L ").replace("dG_", "ΔG ").replace(/_/g, " ");
  const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, ...cols.map((c) => h("th", {}, nice(c))))));
  const tb = h("tbody");
  for (const r of T.ofcRows) tb.append(h("tr", { title: r.missing ? `missing: ${r.missing}` : "" }, ...cols.map((c) => h("td", {}, typeof r[c] === "number" && !Number.isInteger(r[c]) ? fmt(r[c], 2) : r[c] ?? "–"))));
  t.append(tb);
  out.append(h("div", { class: "scroll wide", style: "margin-top:8px" }, t));
  const xs = cols.filter((c) => c.startsWith("dG_")), ys = cols.filter((c) => c.startsWith("U_L_"));
  if (xs.length && ys.length) {
    out.append(h("h4", { style: "margin:12px 0 4px" }, "Volcano / scaling plot"),
      field("x", sel("ofc-x", xs.map((c) => [c, nice(c)]), xs.includes("dG_H") ? "dG_H" : xs[0])),
      field("y", sel("ofc-y", ys.map((c) => [c, nice(c)]), ys[0])), h("div", { id: "ofc-plot" }),
      h("div", { class: "btn-row" }, h("button", { class: "btn", onclick: () => figFromOfc(T.ofcRows, val("ofc-x"), val("ofc-y")) }, "Publication figure…")));
    $("#ofc-x").onchange = $("#ofc-y").onchange = ofcPlot;
    ofcPlot();
  }
}
const METAL_COLORS = { Mn: "#c66ee0", Fe: "#e0605b", Co: "#4fa3ff", Ni: "#57c27a", Cu: "#e9a23b", Zn: "#8b9aab" };
function ofcPlot() {
  const xk = val("ofc-x"), yk = val("ofc-y");
  const pts = T.ofcRows.filter((r) => typeof r[xk] === "number" && typeof r[yk] === "number");
  const box = $("#ofc-plot"); box.innerHTML = "";
  if (!pts.length) { box.append(h("div", { class: "small muted" }, "No sites have both values yet.")); return; }
  const W = 340, H = 220, L = 40, R = 10, T_ = 10, B = 30;
  const xv = pts.map((p) => p[xk]), yv = pts.map((p) => p[yk]);
  const pad = (a, b) => [a - (b - a) * 0.1 - 0.05, b + (b - a) * 0.1 + 0.05];
  const [x0, x1] = pad(Math.min(...xv), Math.max(...xv)), [y0, y1] = pad(Math.min(...yv), Math.max(...yv));
  const X = (v) => L + ((v - x0) / (x1 - x0)) * (W - L - R), Y = (v) => T_ + (1 - (v - y0) / (y1 - y0)) * (H - T_ - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart" });
  for (const t of ticks(x0, x1, 6)) s.append(svg("line", { x1: X(t), x2: X(t), y1: T_, y2: H - B, class: "grid" }), svg("text", { x: X(t), y: H - B + 13, "text-anchor": "middle" }, t));
  for (const t of ticks(y0, y1, 5)) s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), class: "grid" }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, t));
  s.append(svg("text", { x: (L + W) / 2, y: H - 3, "text-anchor": "middle" }, `${xk.replace("dG_", "ΔG(*")}${xk.startsWith("dG_") ? ") (eV)" : ""}`));
  s.append(svg("text", { x: 11, y: (H - B) / 2, transform: `rotate(-90 11 ${(H - B) / 2})`, "text-anchor": "middle" }, `${yk.replace("U_L_", "U_L ").replace(/_/g, " ")} (V)`));
  for (const p of pts) {
    const c = svg("circle", { cx: X(p[xk]), cy: Y(p[yk]), r: 4.5, fill: METAL_COLORS[p.metal] || "#33b8a5", stroke: "#0c1016" });
    c.append(svg("title", {}, `${p.framework} ${p.site} ${p.metal}: x ${p[xk].toFixed(2)}, y ${p[yk].toFixed(2)}`));
    s.append(c, svg("text", { x: X(p[xk]) + 6, y: Y(p[yk]) + 3, style: "fill:#1a1a1a" }, p.metal));
  }
  box.append(s);
}
async function ofcCsv() {
  if (!T.ofcRows.length) { toast("Show the site table first", "warn"); return; }
  const cols = Object.keys(T.ofcRows[0]);
  const q = (v) => { const s = v == null ? "" : String(v); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; };
  const text = [cols.join(","), ...T.ofcRows.map((r) => cols.map((c) => q(r[c])).join(","))].join("\n") + "\n";
  await saveFile(T.ofcSynthetic ? "openframecat-demo-sites.csv" : "openframecat-sites.csv", btoa(unescape(encodeURIComponent(text))));
}

// ------------------------------------------------------------------ start
async function startTools() {
  try {
    T.list = (await api("/api/tools", undefined, { quiet: true })).tools;
  } catch (e) { return; }
  const has = (k) => tool(k)?.available;
  const opt = (path) => api(path, undefined, { quiet: true }).catch(() => null);
  if (has("frameflaw")) { const r = await opt("/api/frameflaw/linkages"); if (r) { T.ffLinkages = r.linkages; T.ffKinds = r.kinds; } }
  if (has("mxhetero")) T.mxOptions = await opt("/api/mxhetero/options");
  if (has("openframecat")) T.ofcOptions = await opt("/api/openframecat/options");
  buildToolsTab();
}
