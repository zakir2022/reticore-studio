/* Reticore Studio: the Surface energy tab.
 *
 * Cut slabs from a bulk crystal by Miller index, plan a layer and vacuum
 * convergence set, write the inputs for Quantum ESPRESSO, CP2K, SIESTA, VASP
 * or QuantumATK, read the energies back, and get γ with its convergence
 * plots and a Wulff shape. Loaded (deferred) after studio.js and uses its
 * helpers (S, V, h, $, $$, api, toast, fmt, svg, ticks, saveFile, setModel,
 * structure, showTab, draw).
 */
"use strict";

const SE = {
  info: null,
  bulk: null,          // bulk structure (plain dict) the slabs are cut from
  bulkName: "",
  unit: null,          // oriented unit of the current hkl (planes, terminations)
  slab: null,          // last cut slab metadata
  jobs: [],            // planned jobs with energies
  res: null,           // last analysis
  units: "J",          // J (J/m²) | eV (eV/Å²) | meV (meV/Å²)
  wulff: null,
  rot: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
  refs: {},
};

const SE_COL = ["#33b8a5", "#e9a23b", "#4fa3ff", "#c66ee0", "#e0605b", "#57c27a", "#d8c25a", "#9fb3c8"];
const SE_J = 16.021766208;

// ------------------------------------------------------------------ helpers
const seBtn = (label, fn, primary = false, title = "") =>
  h("button", { class: `btn small ${primary ? "primary" : ""}`, title, onclick: () => Promise.resolve().then(fn).catch(() => {}) }, label);
const seField = (label, input, hint) => h("div", { class: "field" }, h("label", { title: hint || "" }, label), input);
const seNum = (id, value, attrs = {}) => h("input", { id, type: "number", step: "any", value, ...attrs });
const seSel = (id, options, value) => {
  const s = h("select", { id });
  for (const [v, l] of options) s.append(h("option", { value: v, selected: String(v) === String(value) }, l));
  return s;
};
const seKv = (rows) => {
  const kv = h("div", { class: "kv" });
  for (const [k, v] of rows) kv.append(h("div", {}, k), h("div", {}, v == null ? "–" : v));
  return kv;
};
const hklText = (hkl) => `(${hkl.map((x) => (x < 0 ? `${-x}̅` : x)).join("")})`;
const seList = (s) => s.split(/[\s,;]+/).filter(Boolean).map(Number).filter((x) => Number.isFinite(x));
const unitLabel = () => ({ J: "J/m²", eV: "eV/Å²", meV: "meV/Å²" })[SE.units];
const conv = (gEv) => (gEv == null ? null : SE.units === "J" ? gEv * SE_J : SE.units === "meV" ? gEv * 1000 : gEv);
const convJ = (gJ) => (gJ == null ? null : conv(gJ / SE_J));
const gDigits = () => (SE.units === "eV" ? 4 : SE.units === "meV" ? 1 : 3);
const seB64utf8 = (s) => btoa(unescape(encodeURIComponent(s)));

function seBulkStructure() {
  if (!SE.bulk) { toast("Choose a bulk crystal first (step 1)", "warn"); throw new Error("no bulk"); }
  return SE.bulk;
}
function seHkl() {
  const v = ["se-h", "se-k", "se-l"].map((id) => parseInt($(`#${id}`).value, 10));
  if (v.some((x) => !Number.isInteger(x)) || v.every((x) => x === 0)) { toast("Miller indices: three whole numbers, not all zero", "warn"); throw new Error("hkl"); }
  return v;
}
function seSpec(extra = {}) {
  return {
    hkl: seHkl(),
    layers: +$("#se-layers").value,
    vacuum: +$("#se-vac").value,
    termination: +($("#se-term").value || 0),
    symmetric: $("#se-sym").checked,
    fix_bottom: +$("#se-fix").value,
    repeat: [+$("#se-rx").value || 1, +$("#se-ry").value || 1],
    ...extra,
  };
}

// ------------------------------------------------------------------ tab
function buildSurfaceEnergyTab() {
  const tabs = $("#tabs");
  if (!tabs || $("#tab-surfen")) return;
  if (!$('link[href="/static/surface_energy.css"]')) document.head.append(h("link", { rel: "stylesheet", href: "/static/surface_energy.css" }));
  const b = h("button", { "data-tab": "surfen", title: "Surface energies: slabs, layer convergence, Wulff shape" }, "Surface energy");
  b.addEventListener("click", () => { showTab("surfen"); seCheckProgram(); });
  tabs.append(b);
  const pane = h("section", { class: "tab", id: "tab-surfen" });
  $("#side").append(pane);

  // 1. bulk
  pane.append(h("div", { class: "section" },
    h("h3", {}, "1 · Bulk crystal"),
    h("div", { class: "small muted" }, "The slabs are cut from this crystal. Relax its lattice with your functional first and open the relaxed cell, or start from a textbook crystal."),
    seField("Crystal", seSel("se-preset", [["", "Choose…"]], "")),
    h("div", { class: "btn-row" },
      seBtn("Use this crystal", sePreset, true),
      seBtn("Use the loaded structure", seUseLoaded, false, "The structure in the 3D view (a CIF or POSCAR with a 3D cell)")),
    h("div", { id: "se-bulk-info", style: "margin-top:6px" }),
    h("div", { id: "se-prog-warn" })));

  // 2. slab
  pane.append(h("div", { class: "section" },
    h("h3", {}, "2 · Cut a slab"),
    h("div", { class: "small muted" }, "Miller indices refer to the conventional cell (fcc (111), rutile (110), wurtzite (001) = (0001))."),
    h("div", { class: "field" }, h("label", {}, "Miller indices h k l"),
      h("div", { class: "se-hkl" }, seNum("se-h", 1, { step: 1 }), seNum("se-k", 1, { step: 1 }), seNum("se-l", 1, { step: 1 }),
        ...[[1, 0, 0], [1, 1, 0], [1, 1, 1]].map((v) => h("button", { class: "btn small", title: `Set ${hklText(v)}`, onclick: () => { seSetHkl(v); } }, v.join(""))))),
    seField("Termination", h("select", { id: "se-term" }), "Which atomic plane is at the bottom of the slab. Each plane of the repeat unit is a possible termination."),
    h("div", { id: "se-terms", class: "small" }),
    seField("Layers", seNum("se-layers", 5, { step: 1, min: 1, max: 60 }), "Repeat units stacked along the normal. Each is one stoichiometric block of the crystal."),
    seField("Vacuum (Å)", seNum("se-vac", 15, { step: 1, min: 0 }), "Empty space between the slab and its periodic image."),
    seField("Same face on top", h("input", { type: "checkbox", id: "se-sym" }), "Add one more atomic plane of the bottom kind on top, so both faces end the same way. For compounds this can make the slab non-stoichiometric."),
    seField("Fix bottom planes", seNum("se-fix", 0, { step: 1, min: 0 }), "Atomic planes held at their bulk positions during relaxation (they mimic the bulk below the surface)."),
    h("div", { class: "field" }, h("label", { title: "Supercell in the surface plane, e.g. 2 × 2 for adsorbates or for CP2K's Γ-point runs" }, "In-plane repeat"),
      h("div", { class: "se-rep" }, seNum("se-rx", 1, { step: 1, min: 1, max: 8 }), h("span", { class: "muted" }, "×"), seNum("se-ry", 1, { step: 1, min: 1, max: 8 }))),
    h("div", { class: "btn-row" }, seBtn("Cut slab and show it", seCut, true), seBtn("Show the bulk again", seShowBulk)),
    h("div", { id: "se-slab-info", style: "margin-top:6px" })));

  // 3. plan
  pane.append(h("div", { class: "section" },
    h("h3", {}, "3 · Plan the calculations"),
    h("div", { class: "small muted" }, "A convergence set for the slab above: γ against the number of layers at a fixed vacuum, and against the vacuum at a fixed number of layers. Add other facets for the Wulff shape."),
    seField("Layers to try", h("input", { id: "se-L-list", value: "3 4 5 6 7 9" }), "Each at the vacuum of step 2"),
    seField("Vacuum to try (Å)", h("input", { id: "se-V-list", value: "6 8 10 15 20" }), "Each at the number of layers of step 2"),
    seField("Other facets", h("input", { id: "se-facets", value: "", placeholder: "e.g. 100 110 (for the Wulff shape)" }), "Each at the layers and vacuum of step 2, termination 0"),
    seField("Static twins", h("input", { type: "checkbox", id: "se-static", checked: true }), "A single-point (unrelaxed) copy of each slab with fixed planes. With it, γ of the relaxed face is separated from the frozen one."),
    h("div", { class: "btn-row" }, seBtn("Make the job list", sePlan, true)),
    h("div", { id: "se-plan-info", class: "small", style: "margin-top:6px" }),
    h("details", { id: "se-write", style: "margin-top:8px", open: true },
      h("summary", { class: "muted small" }, "Write the inputs"),
      seField("Program", seSel("se-prog", [["qe", "Quantum ESPRESSO (free)"]], "qe")),
      seField("Dipole correction", h("input", { type: "checkbox", id: "se-dip" }), "For slabs whose two faces differ (asymmetric or with an adsorbate)."),
      seField("Spin polarised", h("input", { type: "checkbox", id: "se-spin" }), "Off for non-magnetic metals and oxides; on for Fe, Co, Ni and open-shell oxides."),
      seField("k-point density (Å)", seNum("se-kd", 25, { min: 5 }), "n_i = ceil(density / |a_i|); 1 along the normal for slabs. The bulk uses the same in-plane mesh."),
      seField("Cutoff", seNum("se-cut", "", { placeholder: "program default" }), "QE ecutwfc (Ry), VASP ENCUT (eV), CP2K CUTOFF (Ry), SIESTA mesh cutoff (Ry). The same for every job."),
      h("div", { class: "btn-row" }, seBtn("Save the job folders (zip)…", seBatch, true),
        seBtn("Try it now with EMT", seEmt, false, "A toy potential for Al, Cu, Ag, Au, Ni, Pd and Pt that runs in seconds. Not DFT.")),
      h("div", { id: "se-batch-notes", class: "small" }))));

  // 4. energies and gamma
  pane.append(h("div", { class: "section" },
    h("h3", {}, h("span", {}, "4 · Energies and ", h("span", { class: "se-nocase" }, "γ")), seSel("se-units", [["J", "J/m²"], ["eV", "eV/Å²"], ["meV", "meV/Å²"]], "J")),
    h("div", { class: "small muted" }, "Type each total energy (eV), or read the finished jobs. Then γ = (E_slab − n·E_bulk) / 2A."),
    h("div", { class: "btn-row" },
      seBtn("Read finished jobs (folder)…", () => seRead(true), true),
      seBtn("Read output files…", () => seRead(false)),
      seBtn("Save table (CSV)", seCsv)),
    h("div", { id: "se-table", style: "margin-top:6px" }),
    h("div", { id: "se-refs" }),
    h("div", { id: "se-plots" })));

  // 5. Wulff
  pane.append(h("div", { class: "section" },
    h("h3", {}, "5 · Wulff shape"),
    h("div", { class: "small muted" }, "The equilibrium crystal shape: each facet sits at a distance proportional to its γ, and the shape is what lies inside all of them. Facets with high γ may not show at all."),
    h("div", { id: "se-wulff-in" }),
    h("div", { class: "btn-row" }, seBtn("Add a facet", () => seAddFacet([1, 0, 0], "")), seBtn("Draw the Wulff shape", seWulff, true)),
    h("div", { id: "se-wulff" })));

  // 6. theory
  pane.append(h("div", { class: "section" },
    h("h3", {}, "How it works"),
    h("details", {}, h("summary", { class: "muted small" }, "The formulas and when they hold"),
      h("div", { class: "small se-theory" },
        h("p", {}, "γ = (E_slab − n·E_bulk) / 2A. n is the number of bulk units in the slab, A the area of one face; the 2 counts both faces."),
        h("p", {}, "It needs a stoichiometric slab whose two faces are the same. If the faces differ, the number is their average. If the bottom planes are fixed, a relaxed run and a static run of the same slab give the relaxed face: γ_relaxed = (E_relaxed − n·E_bulk)/A − γ_unrelaxed."),
        h("p", {}, "Linear fit: E_slab(n) = n·ε + 2Aγ. The slope ε is the bulk energy the slabs \"see\"; the intercept gives γ. If E_bulk from a separate run differs from ε by δ, the direct formula drifts by n·δ/2A as the slab gets thicker. The fit does not drift."),
        h("p", {}, "Polar cuts (Tasker type 3): the stack of charged planes has a dipole along the normal, the energy grows with thickness and γ has no finite value until the surface reconstructs. Studio does not report a γ for them."),
        h("p", {}, "Non-stoichiometric slabs exchange atoms with a reservoir: γ = [E_slab − Σ N_i μ_i] / 2A depends on the chemical potential. For a binary compound Studio draws γ(Δμ) between the two stability limits."),
        h("p", {}, "Wulff: the equilibrium shape has each facet at a distance from the centre proportional to its γ (Wulff, 1901)."),
      ))));

  seInitFacets();
}

async function seInit() {
  SE.info = await api("/api/surfen/info", undefined, { quiet: true });
  const sel = $("#se-preset");
  for (const [k, label] of Object.entries(SE.info.presets)) sel.append(h("option", { value: k }, label));
  const ps = $("#se-prog");
  ps.innerHTML = "";
  for (const [k, p] of Object.entries(SE.info.programs)) ps.append(h("option", { value: k, selected: k === "qe" }, p.label));
  $("#se-units").addEventListener("change", (e) => { SE.units = e.target.value; seRenderTable(); seRenderPlots(); seRenderWulff(); });
  $("#se-term").addEventListener("change", seRenderTerms);
}

// A molecular code in the Calculation tab cannot run a slab.
function seCheckProgram() {
  const box = $("#se-prog-warn");
  if (!box || !SE.info) return;
  box.innerHTML = "";
  const p = (S.program || "").toLowerCase();
  if (SE.info.molecular[p]) {
    box.append(h("div", { class: "small muted se-note" },
      `The Calculation tab is set to ${SE.info.molecular[p]}, a molecular code with no periodic cell: it cannot run a slab. `
      + "This tab writes slab inputs for Quantum ESPRESSO, CP2K or SIESTA (free), or VASP or QuantumATK."));
  }
}

// ------------------------------------------------------------------ 1. bulk
async function sePreset() {
  const k = $("#se-preset").value;
  if (!k) { toast("Pick a crystal from the list", "warn"); return; }
  const m = await api(`/api/surfen/preset/${encodeURIComponent(k)}`);
  setModel(m);
  draw(true);
  seSetBulk(m, `${k} bulk`);
}
function seUseLoaded() {
  if (!S.model || !S.model.natoms) { toast("Open a crystal first (File › Open, a CIF or POSCAR)", "warn"); return; }
  if (!S.model.pbc.every(Boolean)) { toast("This structure has no 3D cell. A slab is cut from a bulk crystal.", "warn"); return; }
  if (S.model.slab) { toast("This is a slab. Use the bulk crystal it came from.", "warn"); return; }
  seSetBulk(S.model, S.model.name || "bulk");
}
async function seSetBulk(m, name) {
  SE.bulk = { name, symbols: m.symbols, positions: m.positions, cell: m.cell, pbc: m.pbc };
  SE.bulkName = name;
  SE.jobs = []; SE.res = null;
  await seLoadUnit();
  seRenderTable(); seRenderPlots();
}
async function seLoadUnit() {
  if (!SE.bulk) return;
  let hkl;
  try { hkl = seHkl(); } catch (e) { return; }
  SE.unit = await api("/api/surfen/unit", { structure: SE.bulk, hkl });
  const u = SE.unit;
  const info = $("#se-bulk-info");
  info.innerHTML = "";
  info.append(seKv([
    ["Crystal", `${SE.bulkName}`],
    ["Space group", u.space_group || "not found"],
    ["Conventional cell", `${u.conventional.a.map((x) => fmt(x, 3)).join(", ")} Å`],
  ]));
  const sel = $("#se-term");
  const keep = sel.value;
  sel.innerHTML = "";
  u.terminations.forEach((t) => {
    const p = t.plain || {};
    const tag = p.polarity === "polar" ? " · polar" : (p.faces_equivalent ? " · faces equal" : "");
    sel.append(h("option", { value: t.termination }, `${t.termination}: ${t.plane} plane at the bottom${tag}`));
  });
  if (keep !== "" && +keep < u.terminations.length) sel.value = keep;
  seRenderTerms();
}
function seSetHkl(v) {
  $("#se-h").value = v[0]; $("#se-k").value = v[1]; $("#se-l").value = v[2];
  seLoadUnit().catch(() => {});
}
function seRenderTerms() {
  const box = $("#se-terms");
  box.innerHTML = "";
  const u = SE.unit;
  if (!u) return;
  const t = u.terminations[+$("#se-term").value || 0];
  box.append(h("div", { class: "muted" },
    `Repeat unit: ${u.formula}, ${u.natoms} atoms, ${u.planes.length} atomic plane${u.planes.length > 1 ? "s" : ""} `
    + `(${u.planes.map((p) => p.label).join(" / ")}), ${fmt(u.spacing, 3)} Å thick; surface cell ${fmt(u.a, 3)} × ${fmt(u.b, 3)} Å, `
    + `${fmt(u.gamma, 1)}°, A = ${fmt(u.area, 3)} Å².`));
  if (!t) return;
  const row = (lab, r) => {
    if (!r || r.error) return null;
    const badges = [
      h("span", { class: `badge ${r.stoichiometric ? "ok" : "warn"}` }, r.stoichiometric ? "stoichiometric" : "non-stoichiometric"),
      h("span", { class: `badge ${r.faces_equivalent ? "ok" : "warn"}` }, r.faces_equivalent ? "faces equal" : "faces differ"),
    ];
    if (r.polarity === "polar") badges.push(h("span", { class: "badge bad" }, "polar (Tasker 3)"));
    else if (r.tasker) badges.push(h("span", { class: "badge ok" }, `Tasker ${r.tasker}`));
    return h("div", { class: "se-term-row" }, h("span", { class: "muted" }, `${lab}: top face ${r.top} `), ...badges);
  };
  box.append(row("As cut", t.plain), row("Same face on top", t.sym));
}

// ------------------------------------------------------------------ 2. slab
async function seCut() {
  const st = seBulkStructure();
  await seLoadUnit();
  const m = await api("/api/surfen/slab", { structure: st, spec: seSpec() });
  SE.slab = m.slab;
  setModel(m);
  seSideView();
  seRenderSlab();
}
function seShowBulk() {
  if (!SE.bulk) { toast("No bulk crystal chosen yet", "warn"); return; }
  api("/api/model", SE.bulk).then((m) => { setModel(m); draw(true); });
}
function seRenderSlab() {
  const s = SE.slab, box = $("#se-slab-info");
  box.innerHTML = "";
  if (!s) return;
  box.append(seKv([
    ["Slab", `${s.formula}, ${s.natoms} atoms, ${s.n_planes} atomic planes`],
    ["Faces", `bottom ${s.bottom}, top ${s.top}${s.faces_equivalent ? " (equivalent by symmetry)" : s.faces_equivalent === false ? " (not equivalent)" : ""}`],
    ["Area A", `${fmt(s.area, 3)} Å² per face`],
    ["Thickness", `${fmt(s.thickness, 2)} Å + ${fmt(s.vacuum, 1)} Å vacuum`],
    ["Bulk units n", s.stoichiometric ? fmt(s.n_bulk, 3) : "not a whole number (non-stoichiometric)"],
    ["Fixed", s.fixed.length ? `${s.fix_bottom} bottom planes, ${s.fixed.length} atoms (grey halos)` : "nothing"],
  ]));
  const msgs = [];
  if (s.polarity && s.polarity.text) msgs.push([s.polarity.kind === "polar" ? "err" : "", s.polarity.text]);
  if (!s.stoichiometric) msgs.push(["warn", `Excess atoms: ${Object.entries(s.excess).filter(([, v]) => Math.abs(v) > 1e-6).map(([k, v]) => `${k} ${v > 0 ? "+" : ""}${fmt(v, 2)}`).join(", ")}. γ then depends on the chemical potential.`]);
  if (s.faces_equivalent === false && s.stoichiometric && s.polarity.kind !== "polar") msgs.push(["warn", "The two faces differ, so γ from this slab is their average. Tick 'Same face on top' or pick another termination for a single face."]);
  for (const n of s.notes || []) msgs.push(["warn", n]);
  for (const [k, t] of msgs) box.append(h("div", { class: `msg ${k}` }, t));
  box.append(seStackChart(s));
}

// Side view of the slab: one bar per atomic plane, coloured by element
const SE_EL = { H: "#ffffff", C: "#909090", N: "#3050f8", O: "#ff0d0d", F: "#90e050", Na: "#ab5cf2", Mg: "#8aff00", Al: "#bfa6a6", Si: "#f0c8a0", Cl: "#1ff01f",
  Ti: "#bfc2c7", Fe: "#e06633", Ni: "#50d050", Cu: "#c88033", Zn: "#7d80b0", Sr: "#00ff00", Ag: "#c0c0c0", Ce: "#ffffc7", W: "#2194d6", Pt: "#d0d0e0", Au: "#ffd123", Pd: "#006985" };
function seStackChart(s) {
  const W = 340, n = s.n_planes;
  const zmin = Math.min(...s.planes_z), zmax = Math.max(...s.planes_z);
  const span = zmax - zmin || 1;
  const k = Math.min(16, Math.max(6, 230 / span));  // px per Å
  const T = 22, B = 22, H = T + B + span * k + 10;
  const g = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart se-stack" });
  const Y = (z) => T + 5 + (zmax - z) * k;
  g.append(svg("text", { x: 60, y: 12, "text-anchor": "middle" }, "vacuum"), svg("text", { x: 60, y: H - 4, "text-anchor": "middle" }, "vacuum"));
  let lastY = -1e9;
  for (let i = n - 1; i >= 0; i--) {
    const z = s.planes_z[i], y = Y(z), lab = (s.plane_labels || [])[i] || "";
    const el = (lab.match(/^[A-Z][a-z]?/) || [""])[0];
    const fixed = i < s.fix_bottom;
    g.append(svg("rect", { x: 20, y: y - 2.5, width: 80, height: 5, rx: 2, fill: fixed ? "#6f7c8a" : (SE_EL[el] || "#33b8a5"), opacity: 0.95, stroke: "#0c1016", "stroke-width": 0.5 }));
    if (y - lastY >= 11 || i === 0) {
      g.append(svg("text", { x: 108, y: y + 3 }, `${lab}  ${fmt(z - zmin, 2)} Å${fixed ? "  fixed" : ""}`));
      lastY = y;
    }
  }
  g.append(svg("text", { x: 236, y: Y(zmax) + 3 }, `top face: ${s.top}`));
  g.append(svg("text", { x: 236, y: Y(zmin) + 3 }, `bottom face: ${s.bottom}`));
  return h("div", { class: "se-stack-wrap" }, g);
}

// For a slab cut here: its periodic images in the surface plane (so a 1 × 1
// cell reads as a surface) and grey halos on the fixed atoms.
function seOverlay(fit) {
  const m = S.model;
  if (!m || !m.slab || S.no3d) return;
  const [a, b] = m.cell;
  const lines = [];
  const n = m.natoms <= 60 ? 2 : 1;
  for (let i = -n; i <= n; i++) for (let j = -n; j <= n; j++) {
    m.symbols.forEach((el, k) => {
      const p = m.positions[k];
      lines.push(`${el} ${p[0] + i * a[0] + j * b[0]} ${p[1] + i * a[1] + j * b[1]} ${p[2] + i * a[2] + j * b[2]}`);
    });
  }
  const img = V.addModel(`${lines.length}\nimages\n${lines.join("\n")}\n`, "xyz");
  const st = styleSpec();
  // periodic images in see-through grey, so the slab itself stays in front
  if (st.sphere) { st.sphere = { ...st.sphere, color: "#8a8a8a", opacity: 0.85 }; delete st.sphere.colorscheme; }
  if (st.stick) { st.stick = { ...st.stick, color: "#8a8a8a", opacity: 0.85 }; delete st.stick.colorscheme; }
  img.setStyle({}, st);
  for (const i of m.slab.fixed || []) {
    const p = m.positions[i];
    if (p) V.addSphere({ center: { x: p[0], y: p[1], z: p[2] }, radius: 0.9, color: "#7a7a7a", opacity: 0.45 });
  }
  if (fit) V.zoomTo();
  V.render();
}
// Look at the slab from the side: surface normal up, slightly turned.
function seSideView() {
  if (S.no3d) return;
  const view = V.getView();
  const ax = -Math.PI / 2 + 0.18, az = 0.5;
  const qx = [Math.sin(ax / 2), 0, 0, Math.cos(ax / 2)], qz = [0, 0, Math.sin(az / 2), Math.cos(az / 2)];
  const mulq = (p, q) => [p[3] * q[0] + p[0] * q[3] + p[1] * q[2] - p[2] * q[1], p[3] * q[1] - p[0] * q[2] + p[1] * q[3] + p[2] * q[0],
    p[3] * q[2] + p[0] * q[1] - p[1] * q[0] + p[2] * q[3], p[3] * q[3] - p[0] * q[0] - p[1] * q[1] - p[2] * q[2]];
  const q = mulq(qx, qz);
  V.setView([view[0], view[1], view[2], view[3], q[0], q[1], q[2], q[3]]);
  draw(true);
}

// ------------------------------------------------------------------ 3. plan
function seSpecs() {
  const base = seSpec();
  const specs = [];
  const Ls = seList($("#se-L-list").value).filter((x) => x >= 1);
  const Vs = seList($("#se-V-list").value).filter((x) => x >= 0);
  for (const L of Ls) specs.push({ ...base, layers: Math.round(L) });
  for (const v of Vs) specs.push({ ...base, vacuum: v });
  if (!Ls.length && !Vs.length) specs.push(base);
  for (const v of seFacetList($("#se-facets").value)) specs.push({ ...base, hkl: v, termination: 0, symmetric: false });
  return specs;
}
// "100 110", "1 0 0; 1 1 0", "(111), (1-10)" -> [[1,0,0],[1,1,0]]
function seFacetList(text) {
  const out = [];
  for (const part of text.split(/[,;]+/).map((x) => x.trim()).filter(Boolean)) {
    const words = part.replace(/[()]/g, " ").trim().split(/\s+/).filter(Boolean);
    const groups = words.length === 3 && words.every((w) => /^-?\d$/.test(w)) ? [words.join("")] : words;
    for (const g of groups) {
      const v = (g.match(/-?\d/g) || []).map(Number);
      if (v.length !== 3 || v.every((x) => x === 0)) { toast(`Could not read the facet "${g}"`, "warn"); throw new Error("facet"); }
      out.push(v);
    }
  }
  return out;
}
async function sePlan() {
  const st = seBulkStructure();
  const r = await api("/api/surfen/plan", { structure: st, specs: seSpecs(), include_bulk: true, static_twins: $("#se-static").checked });
  const old = Object.fromEntries(SE.jobs.map((j) => [j.label, j]));
  SE.jobs = r.jobs.map((j) => ({ ...j, energy: old[j.label]?.energy ?? null, converged: old[j.label]?.converged ?? null }));
  const nS = SE.jobs.filter((j) => j.kind === "slab" && !j.static_of).length, nT = SE.jobs.filter((j) => j.static_of).length, nB = SE.jobs.filter((j) => j.kind === "bulk").length;
  $("#se-plan-info").textContent = `${SE.jobs.length} jobs: ${nS} slabs${nT ? `, ${nT} static twins` : ""} and ${nB} bulk reference${nB > 1 ? "s" : ""} (one per facet, with the same in-plane cell and k-mesh as its slabs).`;
  SE.res = null;
  seRenderTable();
  await seAnalyse();
}
function seBatchBody() {
  return {
    structure: seBulkStructure(), specs: seSpecs(), include_bulk: true, static_twins: $("#se-static").checked,
    program: $("#se-prog").value, dipole: $("#se-dip").checked, spin: $("#se-spin").checked,
    kdensity: +$("#se-kd").value || 25, cutoff: $("#se-cut").value === "" ? null : +$("#se-cut").value,
  };
}
async function seBatch() {
  const r = await api("/api/surfen/batch", seBatchBody());
  if (!SE.jobs.length) { SE.jobs = r.jobs; seRenderTable(); }
  await saveFile(r.filename, r.content_b64);
  const box = $("#se-batch-notes");
  box.innerHTML = "";
  box.append(h("div", { class: "msg" }, `${r.jobs.length} job folders in ${r.filename}, with jobs.json, README.txt and run_all.sh. Run them, then use 'Read finished jobs (folder)'.`));
  for (const n of r.notes) box.append(h("div", { class: "msg warn" }, n));
}
async function seEmt() {
  if (!SE.jobs.length) await sePlan();
  const r = await api("/api/surfen/emt", { structure: seBulkStructure(), jobs: SE.jobs });
  for (const j of SE.jobs) if (r.energies[j.label]) { j.energy = r.energies[j.label].energy; j.converged = r.energies[j.label].converged; j.source = "EMT"; }
  toast("EMT energies filled in (a toy model, not DFT)");
  const box = $("#se-batch-notes");
  box.innerHTML = "";
  box.append(h("div", { class: "msg warn" }, r.note));
  seRenderTable();
  await seAnalyse();
}

// ------------------------------------------------------------------ 4. energies
function seRenderTable() {
  const box = $("#se-table");
  if (!box) return;
  box.innerHTML = "";
  if (!SE.jobs.length) { box.append(h("div", { class: "small muted" }, "No jobs yet: make the job list in step 3.")); return; }
  const rows = Object.fromEntries(((SE.res && SE.res.rows) || []).map((r) => [r.label, r]));
  const t = h("table", { class: "list se-jobs" });
  t.append(h("thead", {}, h("tr", {}, h("th", {}, "Job"), h("th", { title: "atoms" }, "N"), h("th", {}, "E (eV)"), h("th", { class: "se-nocase" }, `γ (${unitLabel()})`))));
  const tb = h("tbody");
  for (const j of SE.jobs) {
    const r = rows[j.label];
    const inp = h("input", { class: "inp se-e", type: "number", step: "any", value: j.energy == null ? "" : +(+j.energy).toFixed(6), placeholder: "eV", title: j.source ? `from ${j.source}` : "" });
    inp.addEventListener("change", () => { j.energy = inp.value === "" ? null : +inp.value; j.source = "typed"; seAnalyse().catch(() => {}); });
    let gcell = "";
    if (j.kind === "bulk") gcell = h("span", { class: "muted" }, "reference");
    else if (j.static_of) gcell = h("span", { class: "muted" }, "unrelaxed");
    else if (r) {
      if (r.gamma != null) {
        gcell = h("span", { title: (r.flags || []).join("\n") }, fmt(conv(r.gamma), gDigits()) + ((r.flags || []).length ? " *" : ""));
        if (r.gamma_unrelaxed != null) gcell.append(h("span", { class: "muted", title: "unrelaxed (static) γ" }, ` (${fmt(conv(r.gamma_unrelaxed), gDigits())})`));
      } else gcell = h("span", { class: "muted", title: r.reason || "" }, r.mu_line ? "γ(Δμ)" : "–");
    }
    const bad = j.converged === false ? h("span", { class: "badge bad", title: "the run did not converge or finish" }, "!") : null;
    const sp = j.spec || {};
    const name = j.kind === "bulk" ? `bulk for ${hklText(j.hkl)}`
      : `${hklText(j.hkl)} t${sp.termination}${sp.symmetric ? "s" : ""} · ${sp.layers} L · ${sp.vacuum} Å${j.static_of ? " · static" : ""}`;
    tb.append(h("tr", { class: j.kind === "bulk" ? "se-bulk-row" : j.static_of ? "se-static-row" : "" },
      h("td", { title: j.label }, name, bad ? " " : "", bad),
      h("td", {}, j.natoms),
      h("td", {}, inp),
      h("td", {}, gcell)));
  }
  t.append(tb);
  box.append(h("div", { class: "scroll se-scroll" }, t));
  const flagged = ((SE.res && SE.res.rows) || []).filter((r) => r.gamma != null && (r.flags || []).length);
  if (flagged.length) box.append(h("div", { class: "small muted", style: "margin-top:4px" }, `* ${[...new Set(flagged.flatMap((r) => r.flags))].join(". ")}.`));
  const why = [...new Set(((SE.res && SE.res.rows) || []).filter((r) => r.gamma == null && r.reason && !/no slab energy|needs the bulk/.test(r.reason)).map((r) => r.reason))];
  for (const w of why) box.append(h("div", { class: "msg warn" }, `No γ reported: ${w}.`));
  seRenderRefs();
}
function seRenderRefs() {
  const box = $("#se-refs");
  if (!box) return;
  box.innerHTML = "";
  const non = SE.jobs.filter((j) => j.kind === "slab" && !j.stoichiometric && (j.polarity || {}).kind !== "polar");
  if (!non.length) return;
  const els = Object.keys(non[0].unit_composition || {});
  box.append(h("div", { class: "small muted", style: "margin-top:8px" }, "Non-stoichiometric slabs: the energy per atom of each element in its reference state (e.g. ½E(O₂), bulk metal), from the same settings, gives γ against Δμ."));
  for (const el of els) {
    const i = h("input", { type: "number", step: "any", value: SE.refs[el] ?? "", placeholder: "eV per atom" });
    i.addEventListener("change", () => { SE.refs[el] = i.value === "" ? null : +i.value; seAnalyse().catch(() => {}); });
    box.append(seField(`E(${el}) reference`, i));
  }
}
async function seAnalyse() {
  if (!SE.jobs.length) return;
  const byLabel = Object.fromEntries(SE.jobs.map((j) => [j.label, j]));
  const jobs = SE.jobs.filter((j) => !j.static_of).map((j) => {
    const tw = byLabel[`${j.label}_static`];
    return { ...j, energy_static: tw ? tw.energy : null };
  });
  if (!jobs.some((j) => j.energy != null)) { SE.res = null; seRenderTable(); seRenderPlots(); return; }
  SE.res = await api("/api/surfen/analyse", { jobs, refs: SE.refs, tol_J: 0.01 });
  seRenderTable();
  seRenderPlots();
  seFacetsFromResults();
}

async function seRead(folder) {
  const files = await new Promise((resolve) => {
    const i = h("input", { type: "file", multiple: true, style: "display:none" });
    if (folder) { i.setAttribute("webkitdirectory", ""); i.setAttribute("directory", ""); }
    i.addEventListener("change", () => { resolve([...i.files]); i.remove(); });
    document.body.append(i); i.click();
  });
  if (!files.length) return;
  const keep = files.filter((f) => /^(OUTCAR.*|pw\.out|cp2k\.out|siesta\.out|atk_result\.json|jobs\.json)$/.test(f.name) || /\.(out|log)$/i.test(f.name));
  if (!keep.length) { toast("No output files there (OUTCAR, pw.out, cp2k.out, siesta.out, atk_result.json)", "warn"); return; }
  const fd = new FormData();
  for (const f of keep) fd.append("files", f, f.name);
  fd.append("paths", JSON.stringify(keep.map((f) => f.webkitRelativePath || f.name)));
  fd.append("jobs", JSON.stringify(SE.jobs));
  const r = await api("/api/surfen/read", fd);
  if (!SE.jobs.length && r.manifest) {
    SE.jobs = r.manifest.jobs;
    if (r.manifest.bulk && !SE.bulk) { SE.bulk = r.manifest.bulk; SE.bulkName = r.manifest.bulk.name || "bulk"; }
  }
  let n = 0;
  const miss = [];
  for (const x of r.results) {
    const j = SE.jobs.find((jj) => jj.label === x.job);
    if (j && x.energy != null) { j.energy = x.energy; j.converged = x.converged; j.source = x.path; n++; }
    else miss.push(x.path);
  }
  toast(`Read ${n} energ${n === 1 ? "y" : "ies"}${miss.length ? `; ${miss.length} file(s) not matched to a job` : ""}`, miss.length ? "warn" : "");
  seRenderTable();
  await seAnalyse();
}
function seCsv() {
  if (!SE.jobs.length) { toast("Nothing to save yet", "warn"); return; }
  const rows = Object.fromEntries(((SE.res && SE.res.rows) || []).map((r) => [r.label, r]));
  const lines = ["label,kind,h,k,l,termination,layers,vacuum_A,natoms,area_A2,n_bulk,energy_eV,gamma_eV_A2,gamma_J_m2,gamma_unrelaxed_J_m2,note"];
  for (const j of SE.jobs) {
    const r = rows[j.label] || {};
    const s = j.spec || {};
    lines.push([j.label, j.static_of ? "static" : j.kind, ...(j.hkl || ["", "", ""]), s.termination ?? "", s.layers ?? "", s.vacuum ?? "", j.natoms, j.area, j.n_bulk ?? "", j.energy ?? "",
      r.gamma ?? "", r.gamma_J ?? "", r.gamma_unrelaxed_J ?? "", `"${(r.reason || (r.flags || []).join("; ") || "").replace(/"/g, "'")}"`].join(","));
  }
  saveFile("surface_energies.csv", seB64utf8(lines.join("\n") + "\n"));
}

// ------------------------------------------------------------------ plots
function seRenderPlots() {
  const box = $("#se-plots");
  if (!box) return;
  box.innerHTML = "";
  if (!SE.res) return;
  for (const s of SE.res.series) {
    const pts = s.points.filter((p) => p.gamma != null).map((p) => [p.x, conv(p.gamma)]);
    const lab = `${hklText(s.hkl)}, termination ${s.termination}${s.symmetric ? ", same face on top" : ""}`;
    if (s.vary === "layers") {
      const fitY = s.fit ? conv(s.fit.gamma) : null;
      if (pts.length >= 2 || fitY != null) {
        const ch = seLineChart({ series: [{ pts, color: "#33b8a5", label: "γ, direct formula" }], xlabel: "layers", ylabel: `γ (${unitLabel()})`,
          hline: fitY != null ? { y: fitY, label: "linear fit" } : null, band: pts.length ? { y: pts[pts.length - 1][1], d: convJ(0.01) } : null, integerX: true });
        box.append(seChartBox(`γ against layers, ${lab}`, ch, `gamma_vs_layers_${s.hkl.join("")}`, s.points, ["layers", "gamma_eV_A2", "gamma_J_m2", "energy_eV"], (p) => [p.x, p.gamma, p.gamma_J, p.energy]));
        const msg = [];
        if (s.converged_at != null) msg.push(`Converged to within 0.01 J/m² from ${s.converged_at} layers on.`);
        else if (pts.length >= 2) msg.push(`Not yet within 0.01 J/m² at the thickest slab (last change ${fmt(s.change_last, 3)} J/m²): add thicker slabs.`);
        if (s.fit) {
          msg.push(`Linear fit E = n·ε + 2Aγ: γ = ${fmt(conv(s.fit.gamma), gDigits())} ${unitLabel()} from ${s.fit.npoints} slabs (rms residual ${fmt(s.fit.rms_residual * 1000, 1)} meV).`);
          if (s.fit.bulk_mismatch != null) msg.push(`ε − E_bulk = ${fmt(s.fit.bulk_mismatch * 1000, 1)} meV per bulk unit, so the direct γ drifts by ${fmt(convJ(s.fit.drift_per_layer_J), gDigits())} ${unitLabel()} per layer.`);
          if (s.fit.warning) msg.push(s.fit.warning + ".");
          if (s.fit.note) msg.push(s.fit.note + ".");
        }
        box.append(h("div", { class: "small muted" }, msg.join(" ")));
        // E against n with the fit line
        const en = s.points.filter((p) => p.energy != null && p.n != null).map((p) => [p.n, p.energy]);
        if (s.fit && en.length >= 2) {
          const n0 = Math.min(0, ...en.map((p) => p[0])), n1 = Math.max(...en.map((p) => p[0]));
          const fitLine = [[n0, s.fit.eps_bulk * n0 + 2 * s.fit.gamma * (SE.jobs.find((j) => j.label === s.points[0].label)?.area || 0)], [n1, s.fit.eps_bulk * n1 + 2 * s.fit.gamma * (SE.jobs.find((j) => j.label === s.points[0].label)?.area || 0)]];
          const ch2 = seLineChart({ series: [{ pts: fitLine, color: "#e9a23b", line: true, dots: false, dash: "4 3", label: "fit: n·ε + 2Aγ" }, { pts: en, color: "#33b8a5", line: false, label: "slabs" },
            { pts: [fitLine[0]], color: "#e9a23b", line: false, label: "2Aγ", tag: "n = 0: 2Aγ" }],
            xlabel: "bulk units n", ylabel: "E_slab (eV)" });
          box.append(seChartBox(`E_slab against n, ${lab}: the intercept at n = 0 is 2Aγ`, ch2, `energy_vs_n_${s.hkl.join("")}`, s.points, ["n", "energy_eV"], (p) => [p.n, p.energy]));
        }
      }
    } else if (pts.length >= 2) {
      const ch = seLineChart({ series: [{ pts, color: "#4fa3ff", label: "γ" }], xlabel: "vacuum (Å)", ylabel: `γ (${unitLabel()})`, band: { y: pts[pts.length - 1][1], d: convJ(0.01) } });
      box.append(seChartBox(`γ against vacuum, ${lab}`, ch, `gamma_vs_vacuum_${s.hkl.join("")}`, s.points, ["vacuum_A", "gamma_eV_A2", "gamma_J_m2", "energy_eV"], (p) => [p.x, p.gamma, p.gamma_J, p.energy]));
      box.append(h("div", { class: "small muted" }, s.converged_at != null ? `Converged to within 0.01 J/m² from ${s.converged_at} Å of vacuum on.` : "Not yet within 0.01 J/m² at the largest vacuum."));
    }
  }
  // gamma(mu) lines for non-stoichiometric slabs
  const mus = SE.res.rows.filter((r) => r.mu_line);
  if (mus.length) {
    const series = mus.map((r, k) => ({ pts: r.mu_line.points.map(([x, y]) => [x, conv(y)]), color: SE_COL[k % SE_COL.length], line: true, dots: false, label: r.label.replace(/^[^_]+_/, "") }));
    const el = mus[0].mu_line.element;
    const ch = seLineChart({ series, xlabel: `Δμ(${el}) (eV)`, ylabel: `γ (${unitLabel()})`, legend: true });
    box.append(seChartBox(`γ against the chemical potential of ${el}`, ch, "gamma_vs_mu", mus, ["label", "text"], (r) => [r.label, `"${r.mu_line.text}"`]));
    for (const r of mus) box.append(h("div", { class: "small muted" }, `${r.label}: ${r.mu_line.text}`));
  }
  // facet summary
  if (SE.res.facets.length) {
    const t = h("table", { class: "list" });
    t.append(h("thead", {}, h("tr", {}, h("th", {}, "Facet"), h("th", {}, "Faces"), h("th", {}, `γ (${unitLabel()})`), h("th", {}, "From"))));
    const tb = h("tbody");
    for (const f of SE.res.facets) tb.append(h("tr", {}, h("td", {}, `${hklText(f.hkl)} t${f.termination}`), h("td", {}, `${f.bottom}/${f.top}`),
      h("td", {}, f.gamma != null ? fmt(conv(f.gamma), gDigits()) : "–"), h("td", { class: "small muted" }, f.source || f.reason || "")));
    t.append(tb);
    box.append(h("div", { class: "se-chart-title" }, "Best γ for each facet"), t);
  }
}

function seChartBox(title, chart, stem, rows, header, rowFn) {
  return h("div", { class: "se-chart" },
    h("div", { class: "se-chart-title" }, title),
    chart,
    h("div", { class: "btn-row", style: "margin-top:2px" },
      seBtn("PNG", () => seSaveChart(chart, stem, "png")), seBtn("SVG", () => seSaveChart(chart, stem, "svg")),
      seBtn("CSV", () => saveFile(`${stem}.csv`, seB64utf8([header.join(","), ...rows.map((r) => rowFn(r).map((v) => (v == null ? "" : v)).join(","))].join("\n") + "\n")))));
}

async function seSaveChart(el, stem, kind) {
  const clone = el.cloneNode(true);
  const vb = el.viewBox.baseVal;
  clone.setAttribute("xmlns", SVGNS);
  clone.setAttribute("width", vb.width); clone.setAttribute("height", vb.height);
  clone.insertBefore(svg("rect", { x: 0, y: 0, width: vb.width, height: vb.height, fill: "#ffffff" }), clone.firstChild);
  clone.querySelectorAll("text").forEach((t) => t.setAttribute("fill", "#222"));
  clone.querySelectorAll(".grid").forEach((t) => t.setAttribute("stroke", "#e4e4e4"));
  clone.querySelectorAll(".axis").forEach((t) => t.setAttribute("stroke", "#555"));
  const text = new XMLSerializer().serializeToString(clone);
  if (kind === "svg") { await saveFile(`${stem}.svg`, seB64utf8(text)); return; }
  const img = new Image();
  await new Promise((ok, fail) => { img.onload = ok; img.onerror = fail; img.src = "data:image/svg+xml;base64," + seB64utf8(text); });
  const k = 3, c = h("canvas", { width: vb.width * k, height: vb.height * k });
  const g = c.getContext("2d"); g.scale(k, k); g.drawImage(img, 0, 0);
  await saveFile(`${stem}.png`, c.toDataURL("image/png").split(",")[1]);
}

// A small line/scatter chart. series: [{pts:[[x,y]], color, line, dots, dash, label}]
function seLineChart({ series, xlabel, ylabel, hline = null, band = null, integerX = false, legend = false }) {
  const W = 340, H = 200, L = 52, R = 10, T = 12, B = 32;
  const all = series.flatMap((s) => s.pts);
  let xs = all.map((p) => p[0]), ys = all.map((p) => p[1]);
  if (hline) ys = ys.concat([hline.y]);
  if (band) ys = ys.concat([band.y - band.d, band.y + band.d]);
  let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  if (x1 === x0) { x0 -= 1; x1 += 1; }
  const py = (y1 - y0) * 0.12 || Math.abs(y0) * 0.05 || 0.1;
  y0 -= py; y1 += py;
  const px = (x1 - x0) * 0.06; x0 -= px; x1 += px;
  const X = (v) => L + ((v - x0) / (x1 - x0)) * (W - L - R);
  const Y = (v) => T + (1 - (v - y0) / (y1 - y0)) * (H - T - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart" });
  const yt = ticks(y0, y1, 5), dec = Math.max(0, -Math.floor(Math.log10((yt[1] - yt[0]) || 1)));
  for (const t of yt) s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), class: "grid" }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, t.toFixed(dec)));
  for (const t of ticks(x0, x1, 6)) { if (integerX && Math.abs(t - Math.round(t)) > 1e-9) continue; s.append(svg("line", { x1: X(t), x2: X(t), y1: T, y2: H - B, class: "grid" }), svg("text", { x: X(t), y: H - B + 13, "text-anchor": "middle" }, +t.toFixed(3))); }
  s.append(svg("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, class: "axis" }), svg("line", { x1: L, x2: L, y1: T, y2: H - B, class: "axis" }));
  s.append(svg("text", { x: (L + W - R) / 2, y: H - 3, "text-anchor": "middle" }, xlabel));
  s.append(svg("text", { x: 11, y: (T + H - B) / 2, transform: `rotate(-90 11 ${(T + H - B) / 2})`, "text-anchor": "middle" }, ylabel));
  if (band && band.d) s.append(svg("rect", { x: L, width: W - L - R, y: Y(band.y + band.d), height: Math.max(0.5, Y(band.y - band.d) - Y(band.y + band.d)), fill: "rgba(51,184,165,.10)" }),
    svg("text", { x: W - R - 2, y: Y(band.y + band.d) - 3, "text-anchor": "end", class: "se-band-label" }, "±0.01 J/m² of the last point"));
  if (hline) s.append(svg("line", { x1: L, x2: W - R, y1: Y(hline.y), y2: Y(hline.y), stroke: "#e9a23b", "stroke-dasharray": "5 4", "stroke-width": 1.4 }),
    svg("text", { x: L + 4, y: Y(hline.y) - 4, style: "fill:#e9a23b" }, hline.label));
  series.forEach((se, k) => {
    const pts = [...se.pts].sort((a, b) => a[0] - b[0]);
    if (se.line !== false && pts.length > 1) s.append(svg("path", { d: pts.map((p, i) => `${i ? "L" : "M"}${X(p[0]).toFixed(1)},${Y(p[1]).toFixed(1)}`).join(""), fill: "none", stroke: se.color, "stroke-width": 1.8, "stroke-dasharray": se.dash || "" }));
    if (se.dots !== false) for (const p of pts) s.append(svg("circle", { cx: X(p[0]), cy: Y(p[1]), r: 3.2, fill: se.color }));
    if (se.tag) for (const p of pts) s.append(svg("text", { x: X(p[0]) + 6, y: Y(p[1]) + 12, style: `fill:${se.color}` }, se.tag));
    if (legend) s.append(svg("text", { x: W - R - 4, y: T + 10 + 12 * k, "text-anchor": "end", style: `fill:${se.color}` }, se.label));
  });
  return s;
}

// ------------------------------------------------------------------ 5. Wulff
function seInitFacets() {
  SE.facets = [];
  seAddFacet([1, 1, 1], ""); seAddFacet([1, 0, 0], ""); seAddFacet([1, 1, 0], "");
}
function seAddFacet(hkl, g) {
  SE.facets.push({ hkl: [...hkl], gamma: g });
  seRenderFacets();
}
function seRenderFacets() {
  const box = $("#se-wulff-in");
  if (!box) return;
  box.innerHTML = "";
  SE.facets.forEach((f, k) => {
    const hk = h("input", { class: "inp", value: f.hkl.join(" "), title: "h k l" });
    hk.addEventListener("change", () => { const v = hk.value.trim().split(/[\s,]+/).map(Number); if (v.length === 3 && v.every(Number.isInteger)) f.hkl = v; else toast("h k l: three whole numbers", "warn"); });
    const gi = h("input", { class: "inp", type: "number", step: "any", value: f.gamma === "" || f.gamma == null ? "" : +(+f.gamma).toFixed(4), placeholder: unitLabel() });
    gi.addEventListener("change", () => { f.gamma = gi.value; });
    box.append(h("div", { class: "se-facet" }, h("span", { class: "dot", style: `background:${SE_COL[k % SE_COL.length]}` }), hk, gi, h("span", { class: "muted small" }, unitLabel()),
      h("button", { class: "btn small", title: "Remove", onclick: () => { SE.facets.splice(k, 1); seRenderFacets(); } }, "×")));
  });
}
function seFacetsFromResults() {
  if (!SE.res) return;
  const got = SE.res.facets.filter((f) => f.gamma != null);
  if (!got.length) return;
  // one entry per hkl: the lowest γ over terminations
  const best = {};
  for (const f of got) { const k = f.hkl.join(" "); if (!best[k] || f.gamma < best[k].gamma) best[k] = f; }
  for (const f of Object.values(best)) {
    const e = SE.facets.find((x) => x.hkl.join(" ") === f.hkl.join(" "));
    const val = +conv(f.gamma).toFixed(4);
    if (e) e.gamma = val; else SE.facets.push({ hkl: f.hkl, gamma: val });
  }
  seRenderFacets();
}
async function seWulff() {
  const facets = SE.facets.filter((f) => f.gamma !== "" && f.gamma != null).map((f) => ({ hkl: f.hkl, gamma: +f.gamma }));
  if (!facets.length) { toast("Give γ for at least one facet", "warn"); return; }
  SE.wulff = await api("/api/surfen/wulff", { structure: seBulkStructure(), facets });
  SE.wulffColors = SE.facets.filter((f) => f.gamma !== "" && f.gamma != null).map((f) => SE_COL[SE.facets.indexOf(f) % SE_COL.length]);
  SE.rot = seRotation(-0.55, 0.75);
  seRenderWulff();
}
function seRotation(ax, ay) {
  const cx = Math.cos(ax), sx = Math.sin(ax), cy = Math.cos(ay), sy = Math.sin(ay);
  const Rx = [[1, 0, 0], [0, cx, -sx], [0, sx, cx]], Ry = [[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]];
  return seMul(Rx, Ry);
}
function seMul(A, B) { return A.map((r) => [0, 1, 2].map((j) => r[0] * B[0][j] + r[1] * B[1][j] + r[2] * B[2][j])); }
function seRenderWulff() {
  const box = $("#se-wulff");
  if (!box) return;
  box.innerHTML = "";
  const w = SE.wulff;
  if (!w) return;
  const W = 340, H = 300;
  const rmax = Math.max(...w.vertices.map((v) => Math.hypot(v[0], v[1], v[2]))) || 1;
  const sc = 128 / rmax;
  const g = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart se-wulff-svg" });
  const draw3 = () => {
    g.innerHTML = "";
    const R = SE.rot;
    const P = w.vertices.map((v) => [0, 1, 2].map((i) => R[i][0] * v[0] + R[i][1] * v[1] + R[i][2] * v[2]));
    const light = [-0.35, -0.5, 0.8];
    const faces = w.faces.map((f) => {
      const n = [0, 1, 2].map((i) => R[i][0] * f.normal[0] + R[i][1] * f.normal[1] + R[i][2] * f.normal[2]);
      const z = f.vertices.reduce((s, i) => s + P[i][2], 0) / f.vertices.length;
      return { f, n, z };
    }).filter((x) => x.n[2] > 1e-6).sort((a, b) => a.z - b.z);
    for (const { f, n } of faces) {
      const col = SE.wulffColors[f.family] || "#33b8a5";
      const shade = 0.45 + 0.55 * Math.max(0, n[0] * light[0] + n[1] * light[1] + n[2] * light[2]);
      const pts = f.vertices.map((i) => `${(W / 2 + sc * P[i][0]).toFixed(1)},${(H / 2 - sc * P[i][1]).toFixed(1)}`).join(" ");
      g.append(svg("polygon", { points: pts, fill: col, "fill-opacity": 0.35 + 0.6 * shade, stroke: "#0c1016", "stroke-width": 1 }));
      if (f.area > 0.02 * w.area / Math.max(1, w.faces.length / 6) && n[2] > 0.35) {
        const cx = f.vertices.reduce((s, i) => s + P[i][0], 0) / f.vertices.length, cy = f.vertices.reduce((s, i) => s + P[i][1], 0) / f.vertices.length;
        g.append(svg("text", { x: W / 2 + sc * cx, y: H / 2 - sc * cy + 3, "text-anchor": "middle", class: "se-wulff-label" }, hklText(f.hkl)));
      }
    }
  };
  draw3();
  let drag = null;
  g.addEventListener("pointerdown", (e) => { drag = [e.clientX, e.clientY]; g.setPointerCapture(e.pointerId); });
  g.addEventListener("pointermove", (e) => {
    if (!drag) return;
    const dx = e.clientX - drag[0], dy = e.clientY - drag[1];
    drag = [e.clientX, e.clientY];
    SE.rot = seMul(seRotation(dy * 0.01, dx * 0.01), SE.rot);
    draw3();
  });
  g.addEventListener("pointerup", () => { drag = null; });
  box.append(seChartBox("Wulff shape (drag to turn)", g, "wulff_shape", w.families, ["h", "k", "l", "gamma", "area_fraction"], (f) => [...f.hkl, f.gamma, f.area_fraction]));
  const t = h("table", { class: "list" });
  t.append(h("thead", {}, h("tr", {}, h("th", {}, "Facet"), h("th", {}, `γ (${unitLabel()})`), h("th", {}, "Faces"), h("th", {}, "Area"))));
  const tb = h("tbody");
  w.families.forEach((f, k) => tb.append(h("tr", {}, h("td", {}, h("span", { class: "dot", style: `background:${SE.wulffColors[k]}` }), `{${f.hkl.join("")}}`),
    h("td", {}, fmt(f.gamma, gDigits())), h("td", {}, f.shows ? f.multiplicity : "does not show"), h("td", {}, `${fmt(100 * f.area_fraction, 1)} %`))));
  t.append(tb);
  box.append(t);
  const hidden = w.families.filter((f) => !f.shows);
  if (hidden.length) box.append(h("div", { class: "small muted", style: "margin-top:4px" }, `${hidden.map((f) => `{${f.hkl.join("")}}`).join(", ")}: γ too high to appear on the equilibrium shape.`));
}

// ------------------------------------------------------------------ start-up
(function seBoot() {
  buildSurfaceEnergyTab();
  // halos on fixed atoms whenever the viewer redraws a slab cut here
  const base = draw;
  draw = function (fit = false) { base(fit); try { seOverlay(fit); } catch (e) { /* viewer not ready */ } };
  // after studio.js's start() has read the session token
  window.addEventListener("DOMContentLoaded", () => setTimeout(() => seInit().catch(() => {}), 0));
  ["#h", "#k", "#l"].forEach((k) => {
    const el = $(`#se-${k.slice(1)}`);
    if (el) el.addEventListener("change", () => seLoadUnit().catch(() => {}));
  });
  document.addEventListener("click", (e) => { if (e.target.closest('#tabs button[data-tab="calc"], #prog-grid')) setTimeout(seCheckProgram, 0); });
})();
