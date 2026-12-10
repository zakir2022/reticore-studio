/* Reticore Studio: the MD tab (ab initio molecular dynamics).
 *
 * "Analyse a run": open the files of one VASP, CP2K or Quantum ESPRESSO MD
 * run together. The server reads them, finds where the run is equilibrated
 * and returns the traces, g(r) for every element pair and the MSD with
 * diffusion coefficients. Clicking a trace moves the start of the analysed
 * part. "Play" turns the 3D view into a trajectory player with a slider.
 *
 * "Write MD input": NVT or NVE inputs with a thermostat for the structure in
 * the builder.
 *
 * Loaded with `defer`, so it runs after studio.js and uses its helpers.
 */
"use strict";

const MD = {
  info: null,
  view: "analyse",          // analyse | template
  run: null,                // response of /api/aimd/open
  ana: null,                // {equilibration, rdf, msd}
  pair: "all", rmax: "", fitFrom: 10, fitTo: 50,
  player: null,             // {frames, symbols, i, timer, viewer, wrap}
  tpl: { program: "vasp", ensemble: "NVT", thermostat: "", temperature: 300, timestep_fs: 1, steps: 10000, tau_fs: 100, encut: "", charge: 0, unpaired: 0, stress: true },
  files: null, fileTab: null,
};

const MD_COLORS = ["#33b8a5", "#e9a23b", "#4fa3ff", "#c66ee0", "#e0605b", "#57c27a", "#d6d36b", "#8b9aab"];
const MD_TRACE_COLOR = { temperature: "#e9a23b", potential: "#33b8a5", conserved: "#4fa3ff", kinetic: "#c66ee0", pressure: "#e0605b", volume: "#57c27a" };

const mdSec = (title, ...kids) => h("div", { class: "section" }, h("h3", {}, title), ...kids);
const mdBtn = (label, fn, primary = false, title = "") => h("button", { class: `btn small ${primary ? "primary" : ""}`, title, onclick: () => Promise.resolve().then(fn).catch(() => {}) }, label);
const mdNum = (x, d = 2) => (x == null || !Number.isFinite(x) ? "–" : Number(x).toFixed(d));
function mdSci(x, d = 2) {
  if (x == null || !Number.isFinite(x)) return "–";
  if (x === 0) return "0";
  const e = Math.floor(Math.log10(Math.abs(x))), m = x / 10 ** e;
  return `${m.toFixed(d)}×10${String(e).replace("-", "⁻").replace(/\d/g, (c) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[c])}`;
}
function mdPick(multiple = true) {
  return new Promise((resolve) => {
    const i = h("input", { type: "file", multiple, style: "display:none" });
    i.addEventListener("change", () => { resolve([...i.files]); i.remove(); });
    document.body.append(i); i.click();
  });
}

// ------------------------------------------------------------------ tab shell
function mdInstall() {
  // The tab button and panel are added here so other features can add tabs
  // to index.html without clashing with this one.
  const tabBtn = h("button", { "data-tab": "md", title: "Analyse and set up ab initio molecular dynamics" }, "MD");
  tabBtn.addEventListener("click", () => { showTab("md"); mdRender(); });
  $("#tabs").append(tabBtn);
  $("#side").append(h("section", { class: "tab", id: "tab-md" }, h("p", { class: "muted small" }, "Loading…")));
  // the player covers the 3D view while it is open
  $("#viewer-wrap").append(h("div", { id: "md-stage" }));
  // leave the player when another tab is chosen
  $$("#tabs button").forEach((b) => b.addEventListener("click", () => { if (b.dataset.tab !== "md") mdClosePlayer(); }));
}

async function mdStart() {
  mdInstall();
  try { MD.info = await api("/api/aimd/info", undefined, { quiet: true }); }
  catch (e) { $("#tab-md").innerHTML = ""; $("#tab-md").append(h("p", { class: "muted" }, "MD analysis is not available in this copy of Reticore Studio.")); return; }
  mdRender();
}

function mdRender() {
  const box = $("#tab-md");
  if (!MD.info) return;
  box.innerHTML = "";
  const chips = h("div", { class: "md-chips" });
  for (const [k, label, sub] of [["analyse", "Analyse a run", "traces, g(r), diffusion, 3D"], ["template", "Write MD input", "NVT / NVE, thermostat"]]) {
    chips.append(h("button", { class: `tool-chip ${MD.view === k ? "active" : ""}`, onclick: () => { MD.view = k; mdRender(); } }, h("b", {}, label), h("span", {}, sub)));
  }
  box.append(chips);
  if (MD.view === "template") { mdTemplateView(box); return; }
  box.append(mdOpenSection());
  if (!MD.run) return;
  box.append(mdSummary(), mdTracesSection(), mdRdfSection(), mdMsdSection());
  box.append(h("div", { class: "btn-row", style: "margin-bottom:10px" },
    mdBtn("Save numbers (CSV)…", mdSaveCsv, false, "traces.csv, rdf.csv, msd.csv and diffusion.csv in a zip")));
}

// ------------------------------------------------------------------ open a run
function mdOpenSection() {
  const dt = h("input", { id: "md-dt", type: "number", step: "any", min: 0, placeholder: "from the files" });
  const cell = h("input", { id: "md-cell", placeholder: "a b c in Å, if no cell file" });
  return mdSec("Open an MD run",
    h("div", { class: "small muted" }, "Select all files of one run together:"),
    h("ul", { class: "small md-help" },
      h("li", {}, h("b", {}, "VASP: "), "XDATCAR + OSZICAR (+ INCAR or OUTCAR for POTIM), or vasprun.xml"),
      h("li", {}, h("b", {}, "CP2K: "), "PROJECT-pos-1.xyz + -1.ener (+ -1.cell, -1.stress or the .inp)"),
      h("li", {}, h("b", {}, "Quantum ESPRESSO: "), "the pw.x output of an md run"),
      h("li", {}, h("b", {}, "Other: "), "extended XYZ or any ASE trajectory")),
    h("details", {}, h("summary", { class: "muted small" }, "Time step or box missing from the files?"),
      field("Time step (fs)", dt), field("Box (Å)", cell)),
    h("div", { class: "btn-row" }, mdBtn("Open MD files…", mdOpen, true),
      MD.run ? mdBtn("Play trajectory ▶", mdOpenPlayer, false, "Show the run in the 3D view with a slider") : null));
}

async function mdOpen() {
  const files = await mdPick(true);
  if (!files.length) return;
  const fd = new FormData();
  for (const f of files) fd.append("files", f, f.name);
  fd.append("dt_fs", $("#md-dt")?.value || "");
  fd.append("cell", $("#md-cell")?.value || "");
  const r = await api("/api/aimd/open", fd);
  mdClosePlayer();
  MD.run = r;
  MD.ana = { equilibration: r.equilibration, rdf: r.rdf, msd: r.msd };
  MD.pair = "all"; MD.rmax = "";
  mdRender();
  mdOpenPlayer();
  toast(`Read ${r.summary.nframes} frames (${mdNum(r.summary.length_ps, 2)} ps)`);
}

async function mdAnalyse(what = ["rdf", "msd"], startFs) {
  if (!MD.run) return;
  const eq = MD.ana.equilibration;
  const body = {
    id: MD.run.id,
    start_fs: startFs === undefined ? (eq.auto ? null : eq.start_fs) : startFs,
    rmax: MD.rmax === "" ? null : +MD.rmax,
    fit_from: MD.fitFrom / 100, fit_to: MD.fitTo / 100, what,
  };
  const r = await api("/api/aimd/analyse", body);
  MD.ana.equilibration = r.equilibration;
  if (r.rdf) MD.ana.rdf = r.rdf;
  if (r.msd) MD.ana.msd = r.msd;
  mdRender();
}

function mdSummary() {
  const s = MD.run.summary, eq = MD.ana.equilibration;
  const kv = h("div", { class: "kv" });
  const row = (k, v) => kv.append(h("div", {}, k), h("div", {}, v));
  row("Program", s.program);
  row("System", `${s.formula} · ${s.natoms} atoms${s.periodic ? (s.variable_cell ? " · variable cell" : " · periodic") : " · no cell"}`);
  row("Length", `${mdNum(s.length_ps, 3)} ps · ${s.nframes} frames${s.frame_dt_fs ? ` every ${mdNum(s.frame_dt_fs, 2)} fs` : ""}`);
  row("Equilibrated", `from ${mdNum(eq.start_fs / 1000, 3)} ps${eq.auto ? " (found automatically)" : " (set by you)"}`);
  row("Files", s.files.join(", "));
  const notes = s.notes.map((n) => h("div", { class: "warn-text small" }, "⚠ ", n));
  return mdSec("Run", kv, ...notes);
}

// ------------------------------------------------------------------ charts
function mdChart({ series, xlabel, ylabel, W = 376, H = 150, marker = null, shadeTo = null, band = null, onClick = null, y2 = null, xFmt = null, legend = null }) {
  const L = 46, R = y2 ? 40 : 10, T = 8, B = 30;
  const xs = series.flatMap((s) => s.x), ys = series.flatMap((s) => s.y).filter(Number.isFinite);
  if (!xs.length || !ys.length) return h("div", { class: "muted small" }, "No data.");
  let x0 = Math.min(...xs), x1 = Math.max(...xs);
  if (x1 === x0) x1 = x0 + 1;
  let y0 = Math.min(...ys), y1 = Math.max(...ys);
  const pad = (y1 - y0) * 0.08 || Math.abs(y1) * 0.05 || 1;
  y0 -= pad; y1 += pad;
  if (series.some((s) => s.zero)) y0 = Math.min(0, y0);
  const X = (v) => L + ((v - x0) / (x1 - x0)) * (W - L - R);
  const Y = (v) => H - B - ((v - y0) / (y1 - y0)) * (H - T - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart md-chart" });
  if (shadeTo != null && shadeTo > x0) s.append(svg("rect", { x: L, y: T, width: Math.max(0, X(Math.min(shadeTo, x1)) - L), height: H - T - B, class: "md-shade" }));
  if (band) s.append(svg("rect", { x: X(band[0]), y: T, width: Math.max(1, X(band[1]) - X(band[0])), height: H - T - B, class: "md-band" }));
  for (const t of ticks(x0, x1, 5)) s.append(svg("line", { x1: X(t), x2: X(t), y1: T, y2: H - B, class: "grid" }), svg("text", { x: X(t), y: H - B + 12, "text-anchor": "middle" }, xFmt ? xFmt(t) : t));
  for (const t of ticks(y0, y1, 4)) s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), class: "grid" }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, Math.abs(t) >= 1e4 ? t.toExponential(1) : +t.toPrecision(6)));
  s.append(svg("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, class: "axis" }), svg("line", { x1: L, x2: L, y1: T, y2: H - B, class: "axis" }));
  s.append(svg("text", { x: (L + W - R) / 2, y: H - 3, "text-anchor": "middle" }, xlabel));
  s.append(svg("text", { x: 10, y: (T + H - B) / 2, transform: `rotate(-90 10 ${(T + H - B) / 2})`, "text-anchor": "middle" }, ylabel));
  for (const ser of series) {
    let d = "";
    ser.x.forEach((x, i) => { const y = ser.y[i]; if (Number.isFinite(y)) d += `${d ? "L" : "M"}${X(x).toFixed(1)},${Y(y).toFixed(1)}`; });
    s.append(svg("path", { d, fill: "none", style: `stroke:${ser.color}`, "stroke-width": ser.width || 1.4, "stroke-dasharray": ser.dash || "", opacity: ser.opacity || 1 }));
  }
  if (y2) {
    const z1 = Math.max(...y2.y) * 1.05 || 1;
    const Y2 = (v) => H - B - (v / z1) * (H - T - B);
    let d = "";
    y2.x.forEach((x, i) => { d += `${i ? "L" : "M"}${X(x).toFixed(1)},${Y2(y2.y[i]).toFixed(1)}`; });
    s.append(svg("path", { d, fill: "none", style: `stroke:${y2.color}`, "stroke-width": 1.2, "stroke-dasharray": "4 3" }));
    for (const t of ticks(0, z1, 4)) s.append(svg("text", { x: W - R + 4, y: Y2(t) + 3, "text-anchor": "start" }, t));
    s.append(svg("text", { x: W - 6, y: (T + H - B) / 2, transform: `rotate(90 ${W - 6} ${(T + H - B) / 2})`, "text-anchor": "middle" }, y2.label));
  }
  if (marker != null && marker >= x0 && marker <= x1) {
    s.append(svg("line", { x1: X(marker), x2: X(marker), y1: T, y2: H - B, class: "md-marker" }));
  }
  if (legend) {
    let lx = L + 6;
    for (const [label, color] of legend) {
      s.append(svg("rect", { x: lx, y: T + 4, width: 10, height: 3, style: `fill:${color}` }));
      const tx = svg("text", { x: lx + 13, y: T + 8, class: "md-legend" }, label);
      s.append(tx);
      lx += 22 + label.length * 5.6;
    }
  }
  if (onClick) {
    s.classList.add("clickable");
    s.addEventListener("click", (e) => {
      const r = s.getBoundingClientRect();
      const px = ((e.clientX - r.left) / r.width) * W;
      if (px < L || px > W - R) return;
      onClick(x0 + ((px - L) / (W - L - R)) * (x1 - x0));
    });
  }
  return s;
}

// ------------------------------------------------------------------ traces
function mdTracesSection() {
  const tr = MD.run.traces, eq = MD.ana.equilibration;
  const sec = mdSec("Temperature, energy and pressure");
  if (!tr.time) { sec.append(h("div", { class: "small muted" }, "These files have positions only. Add the energy file (OSZICAR, .ener or the pw.x output) for the traces.")); return sec; }
  const t = tr.time.map((x) => x / 1000);
  const start = eq.start_fs / 1000;
  sec.append(h("div", { class: "small muted" }, "The shaded part before the dashed line is left out of every average, the RDF and the MSD. Click a chart to move the start."));
  for (const [key, info] of Object.entries(MD.info.traces)) {
    if (!tr[key]) continue;
    const avg = eq.averages[key];
    const head = h("div", { class: "md-trace-head" }, h("span", {}, `${info.label} (${info.unit})`),
      avg ? h("span", { class: "md-avg" }, `${mdNum(avg.mean, key === "temperature" ? 0 : 3)} ± ${mdNum(avg.sem, key === "temperature" ? 0 : 3)}`) : null);
    sec.append(head, mdChart({
      series: [{ x: t, y: tr[key], color: MD_TRACE_COLOR[key] || "#33b8a5" }],
      xlabel: "time (ps)", ylabel: info.unit, H: 120, marker: start, shadeTo: start,
      onClick: (x) => mdAnalyse(["rdf", "msd"], Math.max(0, x * 1000)),
    }));
  }
  const startInp = h("input", { type: "number", step: "any", min: 0, value: mdNum(eq.start_fs / 1000, 3), class: "inp md-start" });
  sec.append(h("div", { class: "btn-row", style: "align-items:center" },
    h("span", { class: "small muted" }, "Start (ps)"), startInp,
    mdBtn("Apply", () => mdAnalyse(["rdf", "msd"], Math.max(0, +startInp.value * 1000))),
    mdBtn("Find automatically", () => mdAnalyse(["rdf", "msd"], null), false, "Largest number of uncorrelated samples (Chodera 2016)")));
  // averages table
  const tb = h("tbody");
  for (const [key, info] of Object.entries(MD.info.traces)) {
    const a = eq.averages[key];
    if (!a) continue;
    const d = key === "temperature" ? 1 : 4;
    tb.append(h("tr", {}, h("td", {}, info.label), h("td", {}, `${mdNum(a.mean, d)} ${info.unit}`), h("td", {}, mdNum(a.std, d)), h("td", {}, mdNum(a.sem, d))));
  }
  sec.append(h("table", { class: "list md-table" }, h("thead", {}, h("tr", {}, h("th", {}, "After the start"), h("th", {}, "mean"), h("th", {}, "σ"), h("th", { title: "error of the mean from the statistical inefficiency" }, "± error"))), tb));
  if (eq.drift_meV_atom_ps != null) {
    sec.append(h("div", { class: "small", style: "margin-top:6px" }, `Conserved-energy drift: ${mdNum(eq.drift_meV_atom_ps, 2)} meV/atom/ps `,
      h("span", { class: "muted" }, "(should be near zero in NVE, and with a thermostat when the conserved quantity includes it: VASP E, CP2K Cons Qty)")));
  }
  if (eq.analysed_ps != null) sec.append(h("div", { class: "small muted" }, `${mdNum(eq.analysed_ps, 3)} ps analysed.`));
  return sec;
}

// ------------------------------------------------------------------ RDF
function mdRdfSection() {
  const sec = mdSec("Radial distribution g(r)");
  const r = MD.ana.rdf;
  if (!r || r.error) {
    sec.append(h("div", { class: "small muted" }, r?.error || "No RDF."));
    return sec;
  }
  const pairs = r.pairs;
  const sel = h("select", { onchange: (e) => { MD.pair = e.target.value; mdRender(); } }, h("option", { value: "all" }, "All pairs"),
    ...pairs.map((p) => h("option", { value: p.pair, selected: MD.pair === p.pair }, p.pair)));
  const rmax = h("input", { type: "number", step: "0.5", min: 1, max: 15, value: MD.rmax === "" ? mdNum(r.rmax, 2) : MD.rmax });
  sec.append(h("div", { class: "md-row" }, h("label", { class: "small muted" }, "Pair"), sel, h("label", { class: "small muted" }, "r max (Å)"), rmax,
    mdBtn("Update", () => { MD.rmax = rmax.value; return mdAnalyse(["rdf"]); })));
  const shown = MD.pair === "all" ? pairs : pairs.filter((p) => p.pair === MD.pair);
  const series = shown.map((p) => ({ x: p.r, y: p.g, color: MD_COLORS[pairs.indexOf(p) % MD_COLORS.length], zero: true }));
  const one = shown.length === 1 ? shown[0] : null;
  sec.append(mdChart({
    series, xlabel: "r (Å)", ylabel: "g(r)", H: 170,
    y2: one ? { x: one.r, y: one.cn, color: "#8b9aab", label: "n(r)" } : null,
    marker: one?.r_min ?? null,
    legend: shown.length > 1 ? shown.map((p) => [p.pair, MD_COLORS[pairs.indexOf(p) % MD_COLORS.length]]) : null,
  }));
  const tb = h("tbody");
  for (const p of pairs) {
    tb.append(h("tr", { class: MD.pair === p.pair ? "sel" : "", onclick: () => { MD.pair = MD.pair === p.pair ? "all" : p.pair; mdRender(); } },
      h("td", {}, h("span", { class: "dot", style: `background:${MD_COLORS[pairs.indexOf(p) % MD_COLORS.length]}` }), p.pair),
      h("td", {}, mdNum(p.r_peak, 2)), h("td", {}, mdNum(p.g_peak, 2)), h("td", {}, mdNum(p.r_min, 2)), h("td", {}, mdNum(p.cn_first_shell, 2))));
  }
  sec.append(h("table", { class: "list md-table" }, h("thead", {}, h("tr", {}, h("th", {}, "Pair"), h("th", {}, "1st peak (Å)"), h("th", {}, "g"), h("th", {}, "1st min (Å)"), h("th", { title: "neighbours of the first atom within the first minimum" }, "CN"))), tb));
  if (r.note) sec.append(h("div", { class: "warn-text small" }, "⚠ ", r.note));
  sec.append(h("div", { class: "small muted", style: "margin-top:4px" }, `${r.frames_used} frames after the start, bins of ${r.dr} Å. CN counts B neighbours of one A atom up to the first minimum.`));
  return sec;
}

// ------------------------------------------------------------------ MSD
function mdMsdSection() {
  const sec = mdSec("Mean-square displacement and diffusion");
  const m = MD.ana.msd;
  if (!m || m.error) { sec.append(h("div", { class: "small muted" }, m?.error || "No MSD.")); return sec; }
  const lag = m.lag_fs.map((x) => x / 1000);
  const els = m.elements;
  sec.append(mdChart({
    series: els.map((e, k) => ({ x: lag, y: e.msd, color: MD_COLORS[k % MD_COLORS.length], zero: true })),
    xlabel: "lag time (ps)", ylabel: "MSD (Å²)", H: 170, band: m.fit_fs.map((x) => x / 1000),
    legend: els.map((e, k) => [e.element, MD_COLORS[k % MD_COLORS.length]]),
  }));
  const from = h("input", { type: "number", min: 0, max: 95, step: 5, value: MD.fitFrom });
  const to = h("input", { type: "number", min: 5, max: 100, step: 5, value: MD.fitTo });
  sec.append(h("div", { class: "md-row" }, h("label", { class: "small muted" }, "Fit from (%)"), from, h("label", { class: "small muted" }, "to (%)"), to,
    mdBtn("Refit", () => { MD.fitFrom = +from.value; MD.fitTo = +to.value; return mdAnalyse(["msd"]); })));
  const tb = h("tbody");
  els.forEach((e, k) => {
    tb.append(h("tr", {}, h("td", {}, h("span", { class: "dot", style: `background:${MD_COLORS[k % MD_COLORS.length]}` }), `${e.element} (${e.count})`),
      h("td", {}, `${mdSci(e.D_cm2_s)} ± ${mdSci(e.D_err_cm2_s, 1)}`), h("td", {}, mdSci(e.D_xy_cm2_s)), h("td", {}, mdSci(e.D_z_cm2_s)), h("td", {}, mdNum(e.alpha, 2))));
  });
  sec.append(h("table", { class: "list md-table" }, h("thead", {}, h("tr", {}, h("th", {}, "Element"), h("th", {}, "D (cm²/s)"), h("th", { title: "in-plane, MSD_xy = 4 D t (slabs and 2D layers)" }, "D xy"), h("th", { title: "along z, MSD_z = 2 D t" }, "D z"), h("th", { title: "slope of log MSD against log t in the fit window: 1 means diffusive" }, "α"))), tb));
  for (const e of els) if (e.warning) sec.append(h("div", { class: "warn-text small" }, `⚠ ${e.element}: ${e.warning}`));
  sec.append(h("div", { class: "small muted", style: "margin-top:4px" },
    `MSD = 6 D t fitted over the shaded window (${mdNum(m.fit_fs[0] / 1000, 3)}–${mdNum(m.fit_fs[1] / 1000, 3)} ps), averaged over all time origins, ${m.unwrapped ? "unwrapped across the cell, " : ""}centre-of-mass drift removed. Small cells give a lower D than the bulk (Yeh and Hummer 2004).`));
  return sec;
}

async function mdSaveCsv() {
  const eq = MD.ana.equilibration;
  const r = await api("/api/aimd/csv", { id: MD.run.id, start_fs: eq.auto ? null : eq.start_fs, rmax: MD.rmax === "" ? null : +MD.rmax, fit_from: MD.fitFrom / 100, fit_to: MD.fitTo / 100 });
  await saveFile(r.filename, r.content_b64);
}

// ------------------------------------------------------------------ 3D player
function mdOpenPlayer() {
  if (!MD.run) return;
  const stage = $("#md-stage");
  stage.innerHTML = "";
  stage.classList.add("open");
  const view = h("div", { class: "md-view" });
  const slider = h("input", { type: "range", min: 0, max: MD.run.player.frames.length - 1, value: 0, class: "md-slider" });
  const label = h("span", { class: "md-time" });
  const play = h("button", { class: "btn small primary md-play" }, "▶ Play");
  const speed = h("select", { class: "tb-select", title: "Frames per second" }, ...[5, 10, 20, 40].map((v) => h("option", { value: v, selected: v === 20 }, `${v} fps`)));
  const wrap = h("input", { type: "checkbox", checked: true, title: "Put atoms back into the cell" });
  const bar = h("div", { class: "md-bar" }, play, slider, label, speed,
    h("label", { class: "small muted md-wrap" }, wrap, " wrap"),
    h("button", { class: "btn small", title: "Load this frame into the builder (for new inputs)", onclick: mdFrameToBuilder }, "Use frame"),
    h("button", { class: "btn small", title: "Close the player", onclick: mdClosePlayer }, "✕"));
  const head = h("div", { class: "md-stage-title" }, `${MD.run.summary.formula} · ${MD.run.summary.program} trajectory · ${MD.run.player.frames.length} of ${MD.run.summary.nframes} frames`);
  stage.append(view, head, bar);
  let viewer;
  try { viewer = $3Dmol.createViewer(view, { backgroundColor: getComputedStyle(document.documentElement).getPropertyValue("--viewer-bg").trim() || "#ffffff", antialias: true }); }
  catch (e) { view.append(h("div", { class: "no3d" }, "No 3D graphics on this computer: the slider still shows the frame times.")); viewer = null; }
  MD.player = { viewer, slider, label, play, speed, wrap, i: 0, timer: null, frames: MD.run.player.frames, symbols: MD.run.player.symbols, first: true };
  slider.addEventListener("input", () => mdShowFrame(+slider.value));
  play.addEventListener("click", mdTogglePlay);
  speed.addEventListener("change", () => { if (MD.player.timer) { mdTogglePlay(); mdTogglePlay(); } });
  wrap.addEventListener("change", async () => {
    const r = await api(`/api/aimd/frames/${MD.run.id}?wrap=${wrap.checked}`);
    MD.player.frames = r.frames; MD.player.first = true; mdShowFrame(MD.player.i);
  });
  mdShowFrame(0);
}

function mdShowFrame(i) {
  const P = MD.player;
  if (!P) return;
  P.i = i;
  const f = P.frames[i];
  P.slider.value = i;
  P.label.textContent = `${mdNum(f.t / 1000, 3)} ps · frame ${f.i + 1}`;
  const start = MD.ana?.equilibration?.start_fs;
  P.label.classList.toggle("pre", start != null && f.t < start);
  const v = P.viewer;
  if (!v) return;
  const view = P.first ? null : v.getView();
  v.removeAllModels(); v.removeAllShapes();
  const xyz = `${P.symbols.length}\n\n` + P.symbols.map((s, k) => `${s} ${f.positions[k][0]} ${f.positions[k][1]} ${f.positions[k][2]}`).join("\n");
  const m = v.addModel(xyz, "xyz");
  m.setStyle({}, { stick: { radius: 0.1, opacity: 0.85 }, sphere: { scale: 0.3 } });
  if (f.cell) {
    const c = f.cell, o = [0, 0, 0];
    const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    const corners = { o, a: c[0], b: c[1], c: c[2], ab: add(c[0], c[1]), ac: add(c[0], c[2]), bc: add(c[1], c[2]), abc: add(add(c[0], c[1]), c[2]) };
    for (const [p, q] of [["o", "a"], ["o", "b"], ["o", "c"], ["a", "ab"], ["a", "ac"], ["b", "ab"], ["b", "bc"], ["c", "ac"], ["c", "bc"], ["ab", "abc"], ["ac", "abc"], ["bc", "abc"]]) {
      const A = corners[p], B = corners[q];
      v.addLine({ start: { x: A[0], y: A[1], z: A[2] }, end: { x: B[0], y: B[1], z: B[2] }, color: "#e9a23b" });
    }
  }
  if (view) v.setView(view); else { v.zoomTo(); P.first = false; }
  v.render();
}

function mdTogglePlay() {
  const P = MD.player;
  if (!P) return;
  if (P.timer) { clearInterval(P.timer); P.timer = null; P.play.textContent = "▶ Play"; return; }
  P.play.textContent = "❚❚ Pause";
  P.timer = setInterval(() => mdShowFrame((P.i + 1) % P.frames.length), 1000 / +P.speed.value);
}

function mdClosePlayer() {
  const P = MD.player;
  if (P?.timer) clearInterval(P.timer);
  MD.player = null;
  const st = $("#md-stage");
  if (st) { st.classList.remove("open"); st.innerHTML = ""; }
}

async function mdFrameToBuilder() {
  const P = MD.player;
  const f = P.frames[P.i];
  const m = await api("/api/model", { name: `${MD.run.summary.formula}_t${Math.round(f.t)}fs`, symbols: P.symbols, positions: f.positions, cell: f.cell, pbc: f.cell ? [true, true, true] : [false, false, false] });
  mdClosePlayer();
  setModel(m);
  draw(true);
  toast(`Frame at ${mdNum(f.t / 1000, 3)} ps is in the builder`);
}

// ------------------------------------------------------------------ templates
function mdTemplateView(box) {
  const t = MD.tpl, th = MD.info.thermostats;
  const progs = h("div", { class: "prog-grid" });
  for (const [k, label, sub] of [["vasp", "VASP", "INCAR, POSCAR, KPOINTS"], ["cp2k", "CP2K", "md.inp"], ["qe", "Quantum ESPRESSO", "pw.x md.in"]]) {
    progs.append(h("div", { class: `prog ${t.program === k ? "sel" : ""}`, onclick: () => { t.program = k; t.thermostat = ""; MD.files = null; mdRender(); } }, h("b", {}, label), h("span", {}, sub)));
  }
  box.append(mdSec("Program", progs));
  const ensembles = Object.keys(th[t.program]);
  if (!ensembles.includes(t.ensemble)) t.ensemble = ensembles[0];
  const thermos = th[t.program][t.ensemble];
  if (!thermos[t.thermostat]) t.thermostat = Object.keys(thermos)[0];
  const bind = (key, el, conv = (v) => v) => { el.addEventListener("change", () => { t[key] = el.type === "checkbox" ? el.checked : conv(el.value); MD.files = null; if (key === "ensemble") mdRender(); }); return el; };
  const ens = bind("ensemble", h("select", {}, ...ensembles.map((e) => h("option", { value: e, selected: e === t.ensemble }, e === "NVT" ? "NVT (thermostat)" : "NVE (microcanonical)"))));
  const thermo = bind("thermostat", h("select", {}, ...Object.entries(thermos).map(([k, l]) => h("option", { value: k, selected: k === t.thermostat }, l))));
  const n = (key, step = "any") => bind(key, h("input", { type: "number", step, value: t[key] }), (v) => (v === "" ? "" : +v));
  const form = h("div", {},
    field("Ensemble", ens), field("Thermostat", thermo),
    field("Temperature (K)", n("temperature")), field("Time step (fs)", n("timestep_fs")),
    field("Steps", n("steps", 1)), field(t.ensemble === "NVT" ? "Thermostat time (fs)" : "—", t.ensemble === "NVT" ? n("tau_fs") : h("span", { class: "small muted" }, "no thermostat")),
    field(t.program === "qe" ? "ecutwfc (Ry)" : t.program === "cp2k" ? "Cutoff (Ry)" : "ENCUT (eV)", bind("encut", h("input", { type: "number", step: "any", value: t.encut, placeholder: t.program === "qe" ? "50" : "400" }), (v) => (v === "" ? "" : +v))),
    field("Charge", n("charge", 1)), field("Unpaired electrons", n("unpaired", 1)),
    field("Pressure (stress)", bind("stress", h("input", { type: "checkbox", checked: t.stress }))));
  const sum = h("div", { class: "small muted", style: "margin-top:4px" }, `${mdNum((t.steps * t.timestep_fs) / 1000, 2)} ps in total. Use 0.5 fs with hydrogen, 1–2 fs without.`);
  box.append(mdSec("Molecular dynamics", form, sum,
    h("div", { class: "btn-row" }, mdBtn("Preview input files", mdPreviewTemplate), mdBtn("Save job folder…", mdSaveTemplate, true))));
  if (!S.model || !S.model.natoms) box.append(h("div", { class: "small warn-text" }, "⚠ Load or build a periodic structure first: the inputs use the structure in the builder."));
  if (MD.files) {
    const tabs = h("div", { class: "file-tabs" });
    for (const name of Object.keys(MD.files.files)) tabs.append(h("button", { class: name === MD.fileTab ? "active" : "", onclick: () => { MD.fileTab = name; mdRender(); } }, name));
    const notes = MD.files.notes.map((x) => h("div", { class: "small warn-text" }, "⚠ ", x));
    box.append(mdSec("Input files", ...notes, tabs, h("pre", { class: "code" }, MD.files.files[MD.fileTab] || "")));
  }
}

function mdTemplateBody() {
  const t = MD.tpl;
  return { structure: structure(), ...t, encut: t.encut === "" ? null : t.encut, thermostat: t.thermostat || null };
}
async function mdPreviewTemplate() {
  if (!needModel()) return;
  MD.files = await api("/api/aimd/template", mdTemplateBody());
  MD.fileTab = Object.keys(MD.files.files)[0];
  mdRender();
}
async function mdSaveTemplate() {
  if (!needModel()) return;
  const r = await api("/api/aimd/template/zip", mdTemplateBody());
  await saveFile(r.filename, r.content_b64);
}

window.addEventListener("DOMContentLoaded", () => {
  // studio.js starts on the same event; wait for its token and info
  const go = () => (S.info ? mdStart() : setTimeout(go, 50));
  go();
});
