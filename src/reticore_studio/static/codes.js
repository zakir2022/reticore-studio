/* Reticore Studio: settings forms for Siesta, Jaguar and QuantumATK, the
 * VASP Build POTCAR panel, the charts and tables of the Results tab and the
 * "?" video-help buttons. Loaded after studio.js and uses its helpers.
 */
"use strict";

// ------------------------------------------------------------------ schema forms
// Siesta, Jaguar and QuantumATK describe their settings as a list of fields
// (codes/*.py SCHEMA). One state object per program keeps the user's choices
// when they switch between programs.
const schemaState = {};

function schemaVisible(f, st) {
  if (!f.when) return true;
  return Object.entries(f.when).every(([k, v]) => (v === "nonzero" ? +st[k] > 0 : v.includes(st[k])));
}
function schemaChoices(f, st) {
  if (!f.filter) return f.options;
  const ok = f.filter.allowed[st[f.filter.key]];
  return ok ? f.options.filter(([v]) => ok.includes(v)) : f.options;
}
function schemaStateFor(prog) {
  const p = S.info.programs[prog];
  if (!schemaState[prog]) schemaState[prog] = Object.fromEntries(p.schema.map((f) => [f.key, f.default]));
  return schemaState[prog];
}

function renderSchemaForm(p, box) {
  const st = schemaStateFor(S.program);
  // Keep the multiplicity consistent with the electron count, as the other programs do.
  if (S.model && S.model.natoms && "multiplicity" in st) {
    const ne = S.model.electrons - (+st.charge || 0);
    if ((+st.multiplicity % 2 === 1) === (ne % 2 === 1)) st.multiplicity = ne % 2 ? 2 : 1;
  }
  for (const f of p.schema) {
    if (!schemaVisible(f, st)) continue;
    let input;
    if (f.type === "select") {
      const opts = schemaChoices(f, st);
      if (!opts.some(([v]) => v === st[f.key])) st[f.key] = opts[0][0];
      input = h("select", {}, ...opts.map(([v, l]) => h("option", { value: v }, l)));
      input.value = st[f.key];
      input.addEventListener("change", () => { st[f.key] = input.value; renderCalcForm(); });
    } else if (f.type === "check") {
      input = h("input", { type: "checkbox" });
      input.checked = !!st[f.key];
      input.addEventListener("change", () => { st[f.key] = input.checked; renderCalcForm(); });
    } else {
      const isNum = f.type === "number";
      input = h("input", { type: isNum ? "number" : "text", step: isNum ? f.step ?? "any" : null, min: f.min, placeholder: f.placeholder || "" });
      input.value = st[f.key] ?? "";
      input.addEventListener("input", () => (st[f.key] = isNum && input.value !== "" ? +input.value : input.value));
      if (["charge", "nroot"].includes(f.key)) input.addEventListener("change", () => renderCalcForm());
    }
    const row = field(f.label, input);
    if (f.help) { row.title = f.help; row.firstChild.append(h("span", { class: "hint-dot" }, " ⓘ")); }
    box.append(row);
  }
  if (p.manual) {
    box.append(h("div", { class: "small muted", style: "margin-top:6px" }, "Keywords follow the ",
      h("a", { href: "#", onclick: (e) => { e.preventDefault(); openExternal(p.manual); } }, `${p.label} manual`),
      ". Hover a setting for its keyword and default."));
  }
}

function schemaOptions() {
  const st = schemaStateFor(S.program), p = S.info.programs[S.program], o = {};
  for (const f of p.schema) if (schemaVisible(f, st)) o[f.key] = st[f.key];
  return o;
}

function schemaNotes(p, notes) {
  if (!S.model || !S.model.natoms) return;
  const st = schemaStateFor(S.program);
  if ("multiplicity" in st) {
    const ne = S.model.electrons - (+st.charge || 0), odd = ne % 2 === 1;
    notes.append(h("div", { class: "msg" }, `${ne} electrons: multiplicity must be ${odd ? "even (2, 4, ...)" : "odd (1, 3, ...)"}.`));
  }
  const periodic = S.model.pbc.some(Boolean);
  if (!p.any && periodic) notes.append(h("div", { class: "msg warn" }, `${p.label} is a molecular code: the cell is ignored and the atoms are treated as a cluster.`));
  if (p.any && !periodic) notes.append(h("div", { class: "msg" }, `Molecule: ${p.label} will treat it as isolated${S.program === "siesta" ? " (in a box with vacuum, Γ point only)" : ""}.`));
}

// ------------------------------------------------------------------ VASP: Build POTCAR
// The user points Studio at their own licensed potential folder. Studio only
// reads it on this computer; it never ships or uploads any POTCAR.
const PC = { info: null, choice: {} };

async function potcarLoad() {
  try { PC.info = await api("/api/potcar", undefined, { quiet: true }); } catch (e) { PC.info = null; }
}
async function potcarChooseFolder() {
  const bridge = window.pywebview && window.pywebview.api && window.pywebview.api.pick_folder;
  let folder = null;
  if (bridge) folder = await window.pywebview.api.pick_folder();
  else {
    const i = h("input", { class: "inp", placeholder: "/path/to/potpaw_PBE.64", value: PC.info?.folder || "" });
    folder = await new Promise((resolve) => {
      modal("VASP potential folder", h("div", { style: "min-width:380px" },
        h("p", { class: "small muted" }, "The folder from your VASP licence that holds one sub-folder per potential (Fe_pv/POTCAR, O/POTCAR, ...)."), i),
        [["Cancel", () => resolve(null)], ["Use this folder", () => resolve(i.value.trim()), true]]);
    });
  }
  if (!folder) return;
  const r = await api("/api/potcar/folder", { folder });
  PC.info = { ...(PC.info || {}), folder: r.folder, available: r.available, error: null };
  toast(`Potential folder set: ${Object.keys(r.available).length} elements found`);
  renderCalcForm();
}
function potcarElements() {
  const seen = [];
  for (const s of S.model?.symbols || []) if (!seen.includes(s)) seen.push(s);
  return seen;
}
function renderPotcarPanel(box) {
  const sec = h("div", { class: "section", style: "margin-top:10px" });
  sec.append(h("h3", { "data-help": "potcar" }, "POTCAR"));
  const cb = h("input", { type: "checkbox" });
  cb.checked = !!calcState.potcar;
  cb.addEventListener("change", async () => { calcState.potcar = cb.checked; if (cb.checked && !PC.info) await potcarLoad(); renderCalcForm(); });
  sec.append(field("Build POTCAR", cb));
  sec.append(h("div", { class: "small muted" }, "Uses the potential files of your own VASP licence on this computer. Studio does not include or send any POTCAR."));
  if (calcState.potcar) {
    if (!PC.info) { potcarLoad().then(renderCalcForm); sec.append(h("div", { class: "small muted" }, "Reading settings…")); box.append(sec); return; }
    sec.append(h("div", { class: "kv", style: "margin-top:6px" }, h("div", {}, "Folder"), h("div", { class: "small", style: "word-break:break-all" }, PC.info.folder || "not set")));
    if (PC.info.error) sec.append(h("div", { class: "msg err" }, PC.info.error));
    sec.append(h("div", { class: "btn-row" }, h("button", { class: "btn small", onclick: () => potcarChooseFolder().catch(() => {}) }, PC.info.folder ? "Change folder…" : "Choose folder…")));
    const avail = PC.info.available || {};
    for (const el of potcarElements()) {
      const names = avail[el] || [];
      const rec = PC.info.recommended[el];
      if (!names.length) { sec.append(field(el, h("span", { class: "small warn-text" }, PC.info.folder ? "no potential for this element in the folder" : `recommended: ${rec || "–"}`))); continue; }
      if (!names.includes(PC.choice[el])) PC.choice[el] = names.includes(rec) ? rec : names[0];
      const s = h("select", {}, ...names.map((n) => h("option", { value: n }, n === rec ? `${n}  (recommended)` : n)));
      s.value = PC.choice[el];
      s.addEventListener("change", () => (PC.choice[el] = s.value));
      sec.append(field(el, s));
    }
    sec.append(h("details", { style: "margin-top:6px" }, h("summary", { class: "small muted" }, "Which potential? (VASP wiki advice)"),
      ...(PC.info.advice || []).map((a) => h("div", { class: "msg small" }, a))));
    sec.append(h("div", { class: "small muted", style: "margin-top:4px" }, "Preview input files to build it: Studio writes the potentials in POSCAR order and checks the elements and ENCUT against ENMAX."));
  }
  box.append(sec);
}

// ------------------------------------------------------------------ results: charts and tables
const PALETTE = ["#33b8a5", "#e9a23b", "#4fa3ff", "#c66ee0", "#e0605b", "#57c27a"];

function codesLineChart(c) {
  const W = 340, H = 220, L = 46, R = 10, T = 10, B = 32;
  if (c.levels) return levelChart(c);
  const series = c.series || [];
  const tf = c.logy ? (v) => (v > 0 ? Math.log10(v) : null) : (v) => v;
  let xs = [], ys = [];
  for (const s of series) { xs = xs.concat(s.x); ys = ys.concat(s.y.map(tf).filter((v) => v != null && Number.isFinite(v))); }
  if (!xs.length) return h("div", { class: "small muted" }, "No data.");
  let x0 = Math.min(...xs), x1 = Math.max(...xs);
  if (x1 === x0) { x0 -= 1; x1 += 1; }
  let y0, y1;
  if (c.ylim) [y0, y1] = c.ylim;
  else { y0 = Math.min(...ys); y1 = Math.max(...ys); const pad = (y1 - y0) * 0.08 || 0.5; y0 -= pad; y1 += pad; }
  const X = (v) => (c.xreverse ? W - R - ((v - x0) / (x1 - x0)) * (W - L - R) : L + ((v - x0) / (x1 - x0)) * (W - L - R));
  const Y = (v) => T + (1 - (v - y0) / (y1 - y0)) * (H - T - B);
  const clip = `clip${Math.random().toString(36).slice(2, 8)}`;
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart" });
  const defs = svg("defs"); const cp = svg("clipPath", { id: clip }); cp.append(svg("rect", { x: L, y: T, width: W - L - R, height: H - T - B })); defs.append(cp); s.append(defs);
  if (c.xticks) for (const [p, lab] of c.xticks) s.append(svg("line", { x1: X(p), x2: X(p), y1: T, y2: H - B, class: "axis" }), svg("text", { x: X(p), y: H - B + 13, "text-anchor": "middle" }, lab));
  else for (const t of ticks(x0, x1, 5)) s.append(svg("line", { x1: X(t), x2: X(t), y1: T, y2: H - B, class: "grid" }), svg("text", { x: X(t), y: H - B + 13, "text-anchor": "middle" }, t));
  const yt = c.logy ? ticks(y0, y1, 5).filter(Number.isInteger) : ticks(y0, y1, 5);
  if (c.logy && yt.length < 2) for (let t = Math.ceil(y0); t <= Math.floor(y1); t++) if (!yt.includes(t)) yt.push(t);
  for (const t of yt) s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), class: "grid" }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, c.logy ? `1e${t}` : t));
  s.append(svg("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, class: "axis" }), svg("line", { x1: L, x2: L, y1: T, y2: H - B, class: "axis" }));
  if (c.xlabel) s.append(svg("text", { x: (L + W - R) / 2, y: H - 3, "text-anchor": "middle" }, c.xlabel));
  if (c.ylabel) s.append(svg("text", { x: 11, y: (T + H - B) / 2, transform: `rotate(-90 11 ${(T + H - B) / 2})`, "text-anchor": "middle" }, c.ylabel));
  const g = svg("g", { "clip-path": `url(#${clip})` });
  if (c.hline != null && c.hline >= y0 && c.hline <= y1) g.append(svg("line", { x1: L, x2: W - R, y1: Y(c.hline), y2: Y(c.hline), stroke: "#8b9aab", "stroke-dasharray": "4 3" }));
  if (c.vline != null && c.vline >= x0 && c.vline <= x1) g.append(svg("line", { x1: X(c.vline), x2: X(c.vline), y1: T, y2: H - B, stroke: "#8b9aab", "stroke-dasharray": "4 3" }));
  if (c.sticks?.length) {
    const smax = Math.max(...c.sticks.map((p) => p[1])) || 1;
    for (const [x, v] of c.sticks) if (x >= x0 && x <= x1 && v > 0) g.append(svg("line", { x1: X(x), x2: X(x), y1: Y(y0), y2: Y(y0 + (v / smax) * (y1 - y0) * 0.9), stroke: PALETTE[1], "stroke-width": 1.2 }));
  }
  series.forEach((sr, i) => {
    const col = PALETTE[(sr.color ?? i) % PALETTE.length];
    let d = "", pen = false;
    sr.x.forEach((x, j) => { const y = tf(sr.y[j]); if (y == null || !Number.isFinite(y)) { pen = false; return; } d += `${pen ? "L" : "M"}${X(x).toFixed(1)},${Y(y).toFixed(1)}`; pen = true; });
    g.append(svg("path", { d, fill: "none", stroke: col, "stroke-width": series.length > 20 ? 1 : 1.8 }));
    if (c.markers) sr.x.forEach((x, j) => { const y = tf(sr.y[j]); if (y != null && Number.isFinite(y)) g.append(svg("circle", { cx: X(x), cy: Y(y), r: 2.6, fill: col })); });
  });
  s.append(g);
  if (c.legend !== false) {
    const labs = [...new Map(series.filter((x) => x.label).map((x, i) => [x.label, PALETTE[(x.color ?? i) % PALETTE.length]])).entries()];
    if (labs.length > 1) labs.forEach(([lab, col], i) => s.append(svg("text", { x: W - R - 4, y: T + 12 + i * 12, "text-anchor": "end", style: `fill:${col}` }, lab)));
  }
  return s;
}

function levelChart(c) {
  const W = 340, H = 220, L = 46, R = 10, T = 10, B = 14;
  const es = c.levels.map((l) => l.e);
  let y0 = Math.min(...es), y1 = Math.max(...es); const pad = (y1 - y0) * 0.1 || 1; y0 -= pad; y1 += pad;
  const Y = (v) => T + (1 - (v - y0) / (y1 - y0)) * (H - T - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart" });
  for (const t of ticks(y0, y1, 6)) s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), class: "grid" }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, t));
  s.append(svg("line", { x1: L, x2: L, y1: T, y2: H - B, class: "axis" }));
  s.append(svg("text", { x: 11, y: (T + H - B) / 2, transform: `rotate(-90 11 ${(T + H - B) / 2})`, "text-anchor": "middle" }, c.ylabel || "energy (eV)"));
  const occ = c.levels.filter((l) => l.occ), vir = c.levels.filter((l) => !l.occ);
  const homo = occ.length ? Math.max(...occ.map((l) => l.e)) : null, lumo = vir.length ? Math.min(...vir.map((l) => l.e)) : null;
  for (const l of c.levels) {
    const col = l.occ ? PALETTE[0] : PALETTE[1];
    s.append(svg("line", { x1: L + 60, x2: W - R - 90, y1: Y(l.e), y2: Y(l.e), stroke: col, "stroke-width": 2 }));
    if (l.e === homo || l.e === lumo) s.append(svg("text", { x: W - R - 84, y: Y(l.e) + 3, style: `fill:${col}` }, `${l.e === homo ? "HOMO" : "LUMO"} ${l.e.toFixed(2)}`));
  }
  if (homo != null && lumo != null) s.append(svg("text", { x: L + 6, y: (Y(homo) + Y(lumo)) / 2 + 3, style: "fill:#1a1a1a" }, `gap ${(lumo - homo).toFixed(2)} eV`));
  return s;
}

function chartCsv(c) {
  const lines = [];
  for (const sr of c.series || []) {
    lines.push(`# ${sr.label || "series"}`, `${c.xlabel || "x"},${c.ylabel || "y"}`);
    sr.x.forEach((x, j) => lines.push(`${x},${sr.y[j]}`));
  }
  if (c.levels) { lines.push("energy_eV,occupied"); c.levels.forEach((l) => lines.push(`${l.e},${l.occ ? 1 : 0}`)); }
  if (c.sticks) { lines.push("# sticks", "x,intensity"); c.sticks.forEach(([x, v]) => lines.push(`${x},${v}`)); }
  return lines.join("\n") + "\n";
}
const b64 = (text) => btoa(unescape(encodeURIComponent(text)));
const slug = (t) => t.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-|-$/g, "");

function chartSection(c, stem) {
  return h("div", { class: "section" }, h("h3", {}, c.title || "Chart",
    h("button", { class: "btn small", title: "Save the plotted data as CSV", onclick: () => saveFile(`${stem}-${slug(c.title || "chart")}.csv`, b64(chartCsv(c))).catch(() => {}) }, "CSV")),
  codesLineChart(c));
}
function tableSection(t, stem) {
  const cell = (v) => (typeof v === "number" ? (Number.isInteger(v) ? String(v) : v.toPrecision(7).replace(/\.?0+$/, "")) : v == null ? "–" : String(v));
  const tb = h("tbody");
  for (const r of t.rows.slice(0, 1000)) tb.append(h("tr", {}, ...r.map((v) => h("td", {}, cell(v)))));
  const csv = [t.columns.join(","), ...t.rows.map((r) => r.map((v) => (/[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : v ?? "")).join(","))].join("\n") + "\n";
  return h("div", { class: "section" }, h("h3", {}, t.title,
    h("button", { class: "btn small", onclick: () => saveFile(`${stem}-${slug(t.title)}.csv`, b64(csv)).catch(() => {}) }, "CSV")),
  h("div", { class: "scroll" }, h("table", { class: "list" }, h("thead", {}, h("tr", {}, ...t.columns.map((c) => h("th", {}, c)))), tb)),
  t.rows.length > 1000 ? h("div", { class: "small muted" }, `First 1000 of ${t.rows.length} rows shown; the CSV has all.`) : null);
}

/** Extra key values the new readers report, as [label, text] rows. */
function extraRows(r) {
  const rows = [];
  if (r.version) rows.push(["Version", r.version]);
  if (r.method) rows.push(["Method", r.method]);
  if (r.energy_hartree != null) rows.push(["Energy (Eh)", fmt(r.energy_hartree, 8)]);
  if (r.free_energy != null) rows.push(["Free energy", `${fmt(r.free_energy, 6)} eV`]);
  if (r.fermi_level != null) rows.push(["Fermi level", `${fmt(r.fermi_level, 4)} eV`]);
  if (r.band_gap != null) rows.push(["Band gap", r.band_gap > 0 ? `${fmt(r.band_gap, 3)} eV` : "0 (metallic)"]);
  if (r.homo != null) rows.push(["HOMO", `${fmt(r.homo, 3)} eV`]);
  if (r.lumo != null) rows.push(["LUMO", `${fmt(r.lumo, 3)} eV`]);
  if (r.homo != null && r.lumo != null) rows.push(["HOMO-LUMO gap", `${fmt(r.lumo - r.homo, 3)} eV`]);
  if (r.s_squared != null) rows.push(["<S²>", fmt(r.s_squared, 4)]);
  if (r.n_imaginary != null) rows.push(["Imaginary freqs", r.n_imaginary]);
  if (r.scf_cycles != null) rows.push(["SCF cycles", r.scf_cycles]);
  return rows;
}

function excitationTable(exc) {
  const tb = h("tbody");
  for (const e of exc.slice(0, 60)) tb.append(h("tr", {}, h("td", {}, e.index), h("td", {}, fmt(e.energy_ev, 3)), h("td", {}, fmt(e.wavelength_nm, 1)), h("td", {}, e.f_osc == null ? "–" : fmt(e.f_osc, 4))));
  return h("div", { class: "section" }, h("h3", {}, "Excited states"),
    h("div", { class: "scroll" }, h("table", { class: "list" }, h("thead", {}, h("tr", {}, h("th", {}, "#"), h("th", {}, "eV"), h("th", {}, "nm"), h("th", {}, "f"))), tb)));
}

// ------------------------------------------------------------------ "?" video help
const HELP = {};
const HELP_OK = /^https:\/\/(www\.youtube\.com|youtube\.com|youtu\.be)\//;

async function loadHelp() {
  try {
    const r = await fetch("/static/help-videos.json", { cache: "no-store" });
    Object.assign(HELP, (await r.json()).videos || {});
  } catch (e) { /* no links: the buttons stay hidden */ }
  applyHelp();
}
/** The video for a section key; "calculation.siesta" falls back to "calculation". */
function helpUrl(key) {
  for (let k = key; k; k = k.includes(".") ? k.slice(0, k.lastIndexOf(".")) : "") {
    const u = HELP[k];
    if (u && HELP_OK.test(u)) return u;
  }
  return null;
}
function helpBtn(key) {
  const u = helpUrl(key);
  if (!u) return null;
  return h("button", { class: "help-btn", title: "Watch the video tutorial for this section", "data-help-key": key,
    onclick: (e) => { e.stopPropagation(); openExternal(u); } }, "?");
}
function applyHelp(root = document) {
  for (const el of $$("[data-help]", root)) {
    el.querySelector(":scope > .help-btn")?.remove();
    const b = helpBtn(el.dataset.help);
    if (b) el.append(b);
  }
}
