/* Reticore Studio: the QTAIM tab.
 *
 * Bader's atoms-in-molecules topology (critical points, bond paths and the
 * usual descriptors at each bond critical point) and the NCI (RDG) analysis,
 * both from a wavefunction file (.wfn, .wfx, .fchk, Molden). The tab button
 * and panel are added from here, so index.html only loads this script.
 * Uses the helpers of studio.js and tools.js.
 */
"use strict";

const Q = {
  id: null, file: null, summary: null, model: null,
  cps: [], rows: [], csv: "", counts: null, ph: null, ok: null,
  show: { NCP: true, BCP: true, RCP: true, CCP: true, paths: true, labels: false, thin: true },
  filter: "BCP", selCp: null,
  nci: null, volRdg: null, volSl2r: null,
  iso: 0.5, lo: -0.035, hi: 0.02, opacity: 0.85, showNci: true,
  spacing: 0.15,
  job: { program: "gaussian", method: "", basis: "", optimise: false, correlated: false },
  mwfnExe: "",
};

const CP_COLORS = { NCP: "#9b59d0", NNA: "#d05999", BCP: "#f0a030", RCP: "#f4e04d", CCP: "#3ec46d" };
const PATH_COLORS = { shared: "#e9a23b", intermediate: "#c66ee0", closed: "#4fa3ff" };
const qfmt = (x, d = 4) => (x == null ? "–" : Math.abs(x) >= 1e4 || (Math.abs(x) < 1e-3 && x !== 0) ? Number(x).toExponential(2) : Number(x).toFixed(d));
const kindOf = (c) => (c.interaction || "").startsWith("shared") ? "shared" : (c.interaction || "").startsWith("intermediate") ? "intermediate" : "closed";
const qtActive = () => Q.model && S.model === Q.model;

// ------------------------------------------------------------------ colours
// blue (attractive) - green (vdW, 0) - red (repulsive), green fixed at zero
function nciColor(v) {
  const stops = [[Q.lo, [0, 60, 255]], [0, [0, 200, 60]], [Q.hi, [255, 30, 20]]];
  if (v <= stops[0][0]) return stops[0][1];
  if (v >= stops[2][0]) return stops[2][1];
  const [a, b] = v < 0 ? [stops[0], stops[1]] : [stops[1], stops[2]];
  const t = (v - a[0]) / (b[0] - a[0] || 1);
  return a[1].map((c, i) => Math.round(c + t * (b[1][i] - c)));
}
const rgbHex = (c) => "#" + c.map((x) => x.toString(16).padStart(2, "0")).join("");
function nciScheme() {
  const n = 64, cols = [];
  for (let k = 0; k < n; k++) cols.push(rgbHex(nciColor(Q.lo + (Q.hi - Q.lo) * (k + 0.5) / n)));
  return new $3Dmol.Gradient.CustomLinear(Q.lo, Q.hi, cols);
}

// ------------------------------------------------------------------ 3D overlay
function drawQtaim() {
  if (!qtActive() || S.no3d) { colorBar(false); return; }
  const P = (p) => ({ x: p[0], y: p[1], z: p[2] });
  if (Q.show.thin && (Q.cps.length || Q.nci)) {
    // slim atoms so the critical points and paths inside bonds are visible
    const mdl = V.getModel();
    if (mdl) mdl.setStyle({}, { stick: { radius: 0.06, colorscheme: "Jmol", opacity: 0.9 }, sphere: { scale: 0.12, colorscheme: "Jmol" } });
  }
  for (const c of Q.cps) {
    const k = c.kind;
    if (!Q.show[k === "NNA" ? "NCP" : k]) continue;
    const sel = Q.selCp === c.index;
    const r = k === "NCP" ? 0.12 : 0.1;
    V.addSphere({ center: P(c.pos), radius: sel ? r * 1.6 : r, color: sel ? "#7ff3e0" : CP_COLORS[k] || "#ccc", opacity: k === "NCP" ? 0.7 : 1,
      clickable: true, callback: () => selectCp(c.index) });
    if (Q.show.labels && k !== "NCP") V.addLabel(`${c.index}`, { position: P(c.pos), fontSize: 10, backgroundOpacity: 0.5, backgroundColor: "#0c1016", fontColor: "white", inFront: true });
  }
  if (Q.show.paths) {
    for (const c of Q.cps) {
      if (!c.path || c.kind !== "BCP") continue;
      const kk = kindOf(c), col = Q.selCp === c.index ? "#ffffff" : PATH_COLORS[kk];
      const p = c.path;
      for (let i = 1; i < p.length; i++) {
        if (kk === "closed" && i % 2) continue;   // dashed for non-covalent paths
        V.addCylinder({ start: P(p[i - 1]), end: P(p[i]), radius: 0.035, color: col, fromCap: 1, toCap: 1 });
      }
    }
  }
  if (Q.nci && Q.showNci && Q.volRdg) {
    V.addIsosurface(Q.volRdg, { isoval: Q.iso, voldata: Q.volSl2r, volscheme: nciScheme(), opacity: Q.opacity, smoothness: 2 });
    colorBar(true);
  } else colorBar(false);
}
{
  // draw() in studio.js calls drawSites() last; add the QTAIM layer after it
  const base = drawSites;
  drawSites = function () { base(); drawQtaim(); };
}

function colorBar(on) {
  let bar = $("#qt-colorbar");
  if (!on) { if (bar) bar.style.display = "none"; return; }
  if (!bar) { bar = h("div", { id: "qt-colorbar" }); $("#viewer-wrap").append(bar); }
  bar.style.display = "block";
  bar.innerHTML = "";
  const cv = h("canvas", { width: 220, height: 12 });
  const g = cv.getContext("2d");
  for (let x = 0; x < 220; x++) { g.fillStyle = rgbHex(nciColor(Q.lo + (Q.hi - Q.lo) * x / 219)); g.fillRect(x, 0, 1, 12); }
  const zero = (0 - Q.lo) / (Q.hi - Q.lo) * 100;
  bar.append(h("div", { class: "qt-cb-title" }, "sign(λ₂)ρ (au) at RDG = " + Q.iso), cv,
    h("div", { class: "qt-cb-ticks" }, h("span", {}, Q.lo.toFixed(3)), h("span", { style: `left:${zero}%` }, "0"), h("span", { style: "right:0" }, `+${Q.hi.toFixed(3)}`)),
    h("div", { class: "qt-cb-ticks qt-cb-words" }, h("span", {}, "attraction (H-bond)"), h("span", { style: `left:${zero}%` }, "vdW"), h("span", { style: "right:0" }, "steric")));
}

// ------------------------------------------------------------------ tab shell
function buildQtaimTab() {
  const tabs = $("#tabs");
  const b = h("button", { "data-tab": "qtaim", onclick: () => showTab("qtaim") }, "QTAIM");
  const toolsBtn = $('#tabs button[data-tab="tools"]');
  tabs.insertBefore(b, toolsBtn);
  const secEl = h("section", { class: "tab", id: "tab-qtaim" });
  $("#side").insertBefore(secEl, $("#tab-tools"));
  renderQtaim();
}

function renderQtaim() {
  const box = $("#tab-qtaim");
  box.innerHTML = "";
  box.append(sec("Wavefunction",
    h("div", { class: "small muted" }, "Open a .wfx, .wfn, .fchk or Molden file from Gaussian, ORCA, PySCF, Psi4 or Molpro. The analysis uses the exact density from the basis functions."),
    h("div", { class: "btn-row" }, btn("Open wavefunction…", qtOpen, true), btn("How to make one…", jobDialog)),
    h("div", { id: "qt-summary" })));
  box.append(sec("Atoms in molecules (QTAIM)",
    h("div", { class: "small muted" }, "Finds the critical points of ρ (nuclear, bond, ring, cage), traces the bond paths and reports ρ, ∇²ρ, G, V, H, |V|/G and ellipticity at each bond critical point."),
    field("Thorough search", h("input", { type: "checkbox", id: "qt-thorough" })),
    field("E for every contact", h("input", { type: "checkbox", id: "qt-hball", title: "Espinosa estimate for every non-covalent contact, not only X–H···Y hydrogen bonds" })),
    h("div", { class: "btn-row" }, btn("Find critical points", qtAnalyse, true)),
    h("div", { id: "qt-topo" })));
  box.append(sec("Non-covalent interactions (NCI)",
    h("div", { class: "small muted" }, "Reduced density gradient against sign(λ₂)ρ: blue is strong attraction (hydrogen bonds), green van der Waals, red steric repulsion."),
    field("Grid", sel("qt-spacing", [["0.25", "Coarse (0.25 bohr)"], ["0.15", "Normal (0.15 bohr)"], ["0.1", "Fine (0.10 bohr)"]], String(Q.spacing))),
    h("div", { class: "btn-row" }, btn("Compute NCI", qtNci, true)),
    h("div", { id: "qt-nci" })));
  box.append(sec("Check with Multiwfn",
    h("div", { class: "small muted" }, "Multiwfn (Tian Lu) is a free program for wavefunction analysis. It is not included; if it is installed, Studio can run its topology search on the same file and compare the numbers."),
    h("div", { class: "btn-row" }, btn("Run Multiwfn and compare", qtMultiwfnRun), btn("Compare a CPprop.txt…", qtMultiwfnFile), btn("Get Multiwfn", () => openExternal("http://sobereva.com/multiwfn/"))),
    h("div", { id: "qt-mwfn" })));
  renderSummary(); renderTopo(); renderNci();
}

function renderSummary() {
  const out = $("#qt-summary");
  if (!out) return;
  out.innerHTML = "";
  if (!Q.summary) return;
  const s = Q.summary;
  out.append(kvTable([["File", Q.file], ["Format", s.format], ["Atoms", s.natom], ["Electrons", s.electrons], ["Orbitals", s.nmo], ["Primitives", s.nprim]]));
  for (const n of s.notes || []) out.append(h("div", { class: "small qt-warn" }, n));
  if (s.ecp_core_electrons > 0) out.append(h("div", { class: "small qt-warn" }, `${s.ecp_core_electrons} core electrons are in ECPs; the density near those atoms has no core.`));
}

// ------------------------------------------------------------------ actions
async function qtOpen() {
  const [f] = await pickFiles({ accept: ".wfx,.wfn,.fchk,.fch,.molden,.input,.molf" });
  if (!f) return;
  const fd = new FormData(); fd.append("file", f);
  const r = await api("/api/qtaim/load", fd);
  Q.id = r.id; Q.file = r.filename; Q.summary = r.summary;
  Q.cps = []; Q.rows = []; Q.counts = null; Q.nci = null; Q.volRdg = Q.volSl2r = null; Q.selCp = null;
  Q.model = r.model;
  setModel(r.model);
  draw(true);
  renderQtaim();
  toast(`Loaded ${r.filename}: ${r.summary.natom} atoms, ${r.summary.electrons} electrons`);
}
function needWf() {
  if (!Q.id) { toast("Open a wavefunction file first", "warn"); return false; }
  if (!qtActive()) { setModel(Q.model); }
  return true;
}

async function qtAnalyse() {
  if (!needWf()) return;
  const r = await api("/api/qtaim/analyse", { id: Q.id, thorough: $("#qt-thorough").checked, hbond_all: $("#qt-hball").checked });
  Q.cps = r.cps; Q.rows = r.rows; Q.csv = r.csv; Q.counts = r.counts; Q.ph = r.poincare_hopf; Q.ok = r.ok; Q.columns = r.columns;
  Q.selCp = null;
  renderTopo(); draw();
}

function renderTopo() {
  const out = $("#qt-topo");
  if (!out) return;
  out.innerHTML = "";
  if (!Q.counts) return;
  const c = Q.counts;
  out.append(h("div", { class: "qt-counts" },
    ...["NCP", "BCP", "RCP", "CCP"].map((k) => h("label", { class: "qt-chip" },
      h("input", { type: "checkbox", checked: Q.show[k], onchange: (e) => { Q.show[k] = e.target.checked; draw(); } }),
      h("span", { class: "qt-dot", style: `background:${CP_COLORS[k]}` }), `${c[k] + (k === "NCP" ? c.NNA : 0)} ${k}`)),
    h("label", { class: "qt-chip" }, h("input", { type: "checkbox", checked: Q.show.paths, onchange: (e) => { Q.show.paths = e.target.checked; draw(); } }), "paths"),
    h("label", { class: "qt-chip" }, h("input", { type: "checkbox", checked: Q.show.labels, onchange: (e) => { Q.show.labels = e.target.checked; draw(); } }), "numbers"),
    h("label", { class: "qt-chip" }, h("input", { type: "checkbox", checked: Q.show.thin, onchange: (e) => { Q.show.thin = e.target.checked; draw(); } }), "slim atoms")));
  out.append(h("div", { class: `small ${Q.ok ? "qt-ok" : "qt-warn"}`, style: "margin:4px 0" },
    Q.ok ? `Poincaré–Hopf: n − b + r − c = ${Q.ph} ✓ (complete set)`
      : `Poincaré–Hopf sum is ${Q.ph}, not 1: some critical points are missing. Tick "Thorough search" and run again.`));
  out.append(h("div", { class: "small qt-legend" },
    h("span", { style: `color:${PATH_COLORS.shared}` }, "━ shared-shell"), " ",
    h("span", { style: `color:${PATH_COLORS.intermediate}` }, "━ intermediate"), " ",
    h("span", { style: `color:${PATH_COLORS.closed}` }, "╍ closed-shell")));
  out.append(field("Show", sel("qt-filter", [["BCP", "Bond critical points"], ["all", "All critical points"], ["HB", "Hydrogen bonds"]], Q.filter)));
  $("#qt-filter", out).addEventListener("change", (e) => { Q.filter = e.target.value; renderTopo(); });
  const rows = Q.rows.filter((r) => Q.filter === "all" || (Q.filter === "BCP" ? r.kind === "BCP" : r.hbond));
  const tb = h("tbody");
  for (const r of rows) {
    const tr = h("tr", { class: Q.selCp === r.index ? "sel" : "", onclick: () => selectCp(r.index) },
      h("td", {}, r.index), h("td", {}, r.kind === "BCP" ? r.label : `${r.kind}${r.label ? " " + r.label : ""}`),
      h("td", {}, qfmt(r.rho)), h("td", {}, qfmt(r.laplacian)), h("td", {}, qfmt(r.H)), h("td", {}, qfmt(r.V_over_G, 2)),
      h("td", {}, r.kind === "BCP" ? qfmt(r.ellipticity, 3) : "–"),
      h("td", {}, r.E_espinosa != null ? qfmt(r.E_espinosa, 2) : ""));
    tb.append(tr);
  }
  out.append(h("div", { class: "scroll qt-table" }, h("table", { class: "list" },
    h("thead", {}, h("tr", {}, h("th", {}, "#"), h("th", {}, "CP"), h("th", {}, "ρ"), h("th", {}, "∇²ρ"), h("th", {}, "H"), h("th", {}, "|V|/G"), h("th", {}, "ε"), h("th", { title: "Espinosa E_HB = V/2 (kcal/mol)" }, "E_HB"))), tb)));
  out.append(h("div", { class: "small muted" }, "Atomic units. E_HB = V/2 (Espinosa 1998) in kcal/mol; it tends to overestimate, so the Emamian ρ-based estimate is shown in the details."));
  out.append(h("div", { class: "btn-row" }, btn("Save table as CSV…", () => saveFile(`${(Q.model.name || "qtaim")}-qtaim.csv`, btoa(unescape(encodeURIComponent(Q.csv))))), btn("Full table…", fullTable)));
  out.append(h("div", { id: "qt-detail" }));
  renderDetail();
}

function selectCp(i) {
  Q.selCp = Q.selCp === i ? null : i;
  showTab("qtaim");
  renderTopo(); draw();
}

function renderDetail() {
  const out = $("#qt-detail");
  if (!out || Q.selCp == null) return;
  const r = Q.rows.find((x) => x.index === Q.selCp);
  if (!r) return;
  const rows = [["Critical point", `${r.index} ${r.kind} ${r.type}`], ["Between", r.label || "–"],
    ["Position (Å)", `${fmt(r.x, 4)}, ${fmt(r.y, 4)}, ${fmt(r.z, 4)}`],
    ["ρ", qfmt(r.rho, 5)], ["∇²ρ", qfmt(r.laplacian, 5)], ["λ1, λ2, λ3", `${qfmt(r.lambda1)}, ${qfmt(r.lambda2)}, ${qfmt(r.lambda3)}`],
    ["G (kinetic)", qfmt(r.G, 5)], ["V (potential)", qfmt(r.V, 5)], ["H = G + V", qfmt(r.H, 5)], ["|V|/G", qfmt(r.V_over_G, 3)], ["G/ρ", qfmt(r.G_over_rho, 3)]];
  if (r.kind === "BCP") {
    rows.push(["Ellipticity", qfmt(r.ellipticity, 4)], ["Interaction", r.interaction], ["Distance (Å)", fmt(r.distance, 4)], ["Bond path (Å)", fmt(r.path_length, 4)]);
    if (r.E_espinosa != null) rows.push(["E_HB = V/2", `${fmt(r.E_espinosa, 2)} kcal/mol (${fmt(r.E_espinosa * 4.184, 1)} kJ/mol)`], ["BE from ρ (Emamian)", `${fmt(r.BE_emamian, 2)} kcal/mol`]);
  }
  out.append(h("div", { class: "section qt-detail" }, h("h3", {}, "Selected critical point"), kvTable(rows)));
}

function fullTable() {
  if (!Q.rows.length) return;
  const cols = Q.columns;
  const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, ...cols.map(([, l]) => h("th", {}, l)))),
    h("tbody", {}, ...Q.rows.map((r) => h("tr", {}, ...cols.map(([k]) => {
      const v = r[k]; return h("td", {}, v == null ? "" : typeof v === "number" ? (Number.isInteger(v) ? v : qfmt(v, 5)) : String(v));
    })))));
  modal("All critical points", h("div", { class: "scroll", style: "max-width:84vw;max-height:70vh;overflow:auto" }, t));
}

// ------------------------------------------------------------------ NCI
async function qtNci() {
  if (!needWf()) return;
  Q.spacing = +$("#qt-spacing").value;
  const r = await api("/api/qtaim/nci", { id: Q.id, spacing: Q.spacing / 1.0, margin: 3.0 });
  Q.nci = r;
  Q.volRdg = new $3Dmol.VolumeData(r.rdg_cube, "cube");
  Q.volSl2r = new $3Dmol.VolumeData(r.sl2r_cube, "cube");
  Q.showNci = true;
  renderNci(); draw();
}

function renderNci() {
  const out = $("#qt-nci");
  if (!out) return;
  out.innerHTML = "";
  if (!Q.nci) return;
  const r = Q.nci;
  out.append(h("div", { class: "small muted", style: "margin:6px 0" }, `${r.points.toLocaleString()} grid points at ${fmt(r.spacing, 3)} bohr; ${r.scatter.n_low.toLocaleString()} with RDG < 2.`));
  out.append(scatterPlot(r.scatter));
  const upd = () => { renderNci(); draw(); };
  const slider = h("input", { type: "range", min: "0.2", max: "1.0", step: "0.05", value: Q.iso, oninput: (e) => { Q.iso = +e.target.value; $("#qt-iso-v").textContent = Q.iso.toFixed(2); }, onchange: upd });
  out.append(field("Show isosurface", h("input", { type: "checkbox", checked: Q.showNci, onchange: (e) => { Q.showNci = e.target.checked; draw(); } })));
  out.append(field("RDG isovalue", h("div", { class: "qt-slider" }, slider, h("span", { id: "qt-iso-v" }, Q.iso.toFixed(2)))));
  out.append(field("Colour range", h("div", { class: "qt-range" },
    h("input", { type: "number", step: "0.005", value: Q.lo, onchange: (e) => { Q.lo = Math.min(-0.001, +e.target.value); upd(); } }),
    h("span", {}, "to"),
    h("input", { type: "number", step: "0.005", value: Q.hi, onchange: (e) => { Q.hi = Math.max(0.001, +e.target.value); upd(); } }))));
  out.append(field("Opacity", h("input", { type: "range", min: "0.3", max: "1", step: "0.05", value: Q.opacity, onchange: (e) => { Q.opacity = +e.target.value; draw(); } })));
  const g = r.regions;
  out.append(kvTable([["Low-RDG volume", `${fmt(g.volume_bohr3, 2)} bohr³`], ["Attractive (< −0.01)", `${fmt(g.attractive, 2)} bohr³`],
    ["van der Waals", `${fmt(g.vdw, 2)} bohr³`], ["Steric (> 0.01)", `${fmt(g.repulsive, 2)} bohr³`],
    ["Most negative", g.min_sl2r == null ? "–" : `${fmt(g.min_sl2r, 4)} au`]]));
  out.append(h("div", { class: "btn-row" },
    btn("Save plot as PNG…", savePlotPng), btn("Save cubes + VMD script…", async () => saveZip(await api("/api/qtaim/nci/zip", { id: Q.id, spacing: Q.spacing }), "Saved the NCI files"))));
}

function scatterPlot(sc) {
  const W = 340, H = 230, L = 46, R = 10, T = 10, B = 36;
  const cv = h("canvas", { id: "qt-scatter", width: W * 2, height: H * 2, style: `width:100%;max-width:${W}px;aspect-ratio:${W}/${H}` });
  const g = cv.getContext("2d");
  g.scale(2, 2);
  g.fillStyle = "#ffffff"; g.fillRect(0, 0, W, H);
  const xl = -0.05, xh = 0.05, yl = 0, yh = 2;
  const X = (v) => L + (v - xl) / (xh - xl) * (W - L - R);
  const Y = (v) => T + (1 - (v - yl) / (yh - yl)) * (H - T - B);
  g.strokeStyle = "#2a3542"; g.lineWidth = 1;
  g.fillStyle = "#8a97a6"; g.font = "10px sans-serif"; g.textAlign = "center";
  for (const v of [-0.05, -0.025, 0, 0.025, 0.05]) { g.beginPath(); g.moveTo(X(v), T); g.lineTo(X(v), H - B); g.stroke(); g.fillText(v.toFixed(3), X(v), H - B + 13); }
  g.textAlign = "right";
  for (const v of [0, 0.5, 1, 1.5, 2]) { g.beginPath(); g.moveTo(L, Y(v)); g.lineTo(W - R, Y(v)); g.stroke(); g.fillText(v.toFixed(1), L - 5, Y(v) + 3); }
  for (let i = 0; i < sc.x.length; i++) {
    g.fillStyle = rgbHex(nciColor(sc.x[i]));
    g.fillRect(X(sc.x[i]) - 0.9, Y(sc.s[i]) - 0.9, 1.8, 1.8);
  }
  g.strokeStyle = "#e9a23b"; g.setLineDash([4, 3]);
  g.beginPath(); g.moveTo(L, Y(Q.iso)); g.lineTo(W - R, Y(Q.iso)); g.stroke(); g.setLineDash([]);
  g.fillStyle = "#c9d3dd"; g.textAlign = "center"; g.font = "11px sans-serif";
  g.fillText("sign(λ₂)ρ (au)", (L + W - R) / 2, H - 6);
  g.save(); g.translate(12, (T + H - B) / 2); g.rotate(-Math.PI / 2); g.fillText("RDG", 0, 0); g.restore();
  return cv;
}
function savePlotPng() {
  const cv = $("#qt-scatter");
  if (!cv) return;
  saveFile(`${Q.model.name || "nci"}-rdg-scatter.png`, cv.toDataURL("image/png").split(",")[1]);
}

// ------------------------------------------------------------------ job inputs
function jobDialog() {
  const j = Q.job;
  const prog = sel("qj-prog", [["gaussian", "Gaussian"], ["orca", "ORCA"]], j.program);
  const body = h("div", { style: "max-width:600px" },
    h("p", { class: "small muted" }, "QTAIM and NCI need the wavefunction, not just the output. This writes a job for the current structure that saves it: Gaussian Output=WFX (or formchk), ORCA orca_2aim (or orca_2mkl -molden)."),
    field("Program", prog),
    field("Method", h("input", { id: "qj-method", placeholder: "B3LYP (or MP2)", value: j.method })),
    field("Basis", h("input", { id: "qj-basis", placeholder: "aug-cc-pVTZ / def2-TZVP", value: j.basis })),
    field("Charge", h("input", { id: "qj-charge", type: "number", value: 0 })),
    field("Multiplicity", h("input", { id: "qj-mult", type: "number", value: 1, min: 1 })),
    field("Optimise first", h("input", { id: "qj-opt", type: "checkbox", checked: j.optimise })),
    field("Correlated density", h("input", { id: "qj-corr", type: "checkbox", checked: j.correlated, title: "MP2 density (Gaussian Density=Current, ORCA relaxed MP2 natural orbitals)" })),
    h("div", { class: "btn-row" }, btn("Write input", makeJob, true)),
    h("div", { id: "qj-out" }));
  modal("Make a wavefunction file", body);
}
async function makeJob() {
  if (!needModel()) return;
  const j = Q.job;
  j.program = $("#qj-prog").value; j.method = $("#qj-method").value.trim(); j.basis = $("#qj-basis").value.trim();
  j.optimise = $("#qj-opt").checked; j.correlated = $("#qj-corr").checked;
  const r = await api("/api/qtaim/job", { structure: structure(), program: j.program, method: j.method, basis: j.basis,
    charge: +$("#qj-charge").value, multiplicity: +$("#qj-mult").value, optimise: j.optimise, correlated: j.correlated });
  const out = $("#qj-out");
  out.innerHTML = "";
  out.append(h("pre", { class: "code" }, r.text),
    ...r.notes.map((n) => h("div", { class: "small", style: "margin:3px 0" }, n)),
    h("div", { class: "small muted" }, `Run: ${r.run}`),
    h("div", { class: "btn-row" }, btn("Copy", () => copyText(r.text)), btn(`Save ${r.filename}…`, () => saveFile(r.filename, btoa(unescape(encodeURIComponent(r.text)))), true)));
}

// ------------------------------------------------------------------ Multiwfn
async function qtMultiwfnRun() {
  if (!Q.cps.length) { toast("Find the critical points first", "warn"); return; }
  const info = await api(`/api/qtaim/multiwfn${Q.mwfnExe ? `?exe=${encodeURIComponent(Q.mwfnExe)}` : ""}`);
  if (!info.found) {
    const inpEl = h("input", { class: "inp", placeholder: "/path/to/Multiwfn_noGUI or Multiwfn.exe", value: Q.mwfnExe });
    modal("Multiwfn not found", h("div", { style: "max-width:520px" },
      h("p", { class: "small" }, "Studio looks for Multiwfn_noGUI or Multiwfn on the PATH, in $Multiwfnpath, or at the path you give here. Multiwfn is free and open source; download it from sobereva.com/multiwfn."),
      inpEl,
      h("p", { class: "small muted" }, "Or run it yourself with the keystrokes below (Multiwfn yourfile.wfx < keys.txt) and use “Compare a CPprop.txt…”."),
      h("pre", { class: "code" }, info.script),
      h("div", { class: "btn-row" }, btn("Use this path and run", () => { Q.mwfnExe = inpEl.value.trim(); $("#modal-back").classList.remove("open"); if (Q.mwfnExe) qtMultiwfnRun(); }, true),
        btn("Copy keystrokes", () => copyText(info.script)), btn("Get Multiwfn", () => openExternal(info.url)))));
    return;
  }
  const r = await api("/api/qtaim/multiwfn/run", { id: Q.id, exe: Q.mwfnExe || null });
  renderMultiwfn(r);
}
async function qtMultiwfnFile() {
  if (!Q.cps.length) { toast("Find the critical points first", "warn"); return; }
  const [f] = await pickFiles({ accept: ".txt" });
  if (!f) return;
  const fd = new FormData(); fd.append("file", f);
  renderMultiwfn(await api(`/api/qtaim/multiwfn/compare?id=${Q.id}`, fd));
}
function renderMultiwfn(r) {
  const out = $("#qt-mwfn");
  out.innerHTML = "";
  const d = r.max_abs_diff;
  const matched = r.rows.filter((x) => x.matched).length;
  out.append(kvTable([["Matched CPs", `${matched} of ${r.rows.length} (Multiwfn: ${Object.entries(r.multiwfn_counts).map(([k, v]) => `${v} ${k}`).join(", ")})`],
    ["Largest |Δρ|", qfmt(d.rho, 6)], ["Largest |Δ∇²ρ|", qfmt(d.laplacian, 6)], ["Largest |ΔG|, |ΔV|", `${qfmt(d.G, 6)}, ${qfmt(d.V, 6)}`]]));
  out.append(h("div", { class: "small muted" }, "Please cite Multiwfn when you use it: T. Lu, F. Chen, J. Comput. Chem. 33, 580 (2012)."));
}

// ------------------------------------------------------------------ start
window.addEventListener("DOMContentLoaded", buildQtaimTab);
