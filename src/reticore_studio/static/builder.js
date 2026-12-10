/* Reticore Studio: the Build tab.
 *
 * Builds periodic COFs and MOFs from a node, a linker and a topology (net),
 * and polymers from a repeat unit (SMILES or drawn), previews the result in
 * a small 3D view with a check report, and loads it into the main view,
 * ready for the Calculation tab. Loaded after studio.js and uses its helpers
 * ($, h, api, toast, field, setModel, draw, showTab, fmt, structure).
 */
"use strict";

const B = {
  opts: null, mode: "framework",
  linkage: "", net: "hcb", nodeA: "tapb", nodeB: "", linker: "pda_cho",
  custom: { nodeA: "", nodeB: "", linker: "" },   // SMILES for "custom"
  metal: { nodeA: "", nodeB: "" },
  stacking: "AA", interlayer: "", offset: 1.4, offsetDir: "a", vacuum: 20, catenation: 1, conventional: false,
  poly: { example: "polyethylene", smiles: "[*]CC[*]", source: "smiles", mode: "periodic", units: 1, vacuum: 12, interlayer: "" },
  result: null, preset: null, viewer: null, cells: 2,
};

const CUSTOM = "__smiles", DRAWN = "__drawn", NONE = "__none", SAME = "__same";

// ------------------------------------------------------------------ helpers
const bsec = (title, ...kids) => h("div", { class: "section" }, h("h3", {}, title), ...kids);
const bbtn = (label, fn, primary = false, extra = {}) => h("button", { class: `btn small ${primary ? "primary" : ""}`, onclick: () => Promise.resolve().then(fn).catch(() => {}), ...extra }, label);
function bselect(options, value, onchange) {
  const s = h("select", {});
  for (const o of options) {
    if (o.group) { const g = h("optgroup", { label: o.group }); for (const x of o.items) g.append(h("option", { value: x[0], selected: x[0] === value }, x[1])); s.append(g); continue; }
    s.append(h("option", { value: o[0], selected: o[0] === value }, o[1]));
  }
  s.addEventListener("change", () => onchange(s.value));
  return s;
}
function binput(value, onchange, attrs = {}) {
  const i = h("input", { value: value ?? "", ...attrs });
  i.addEventListener("change", () => onchange(i.value));
  return i;
}
const netOf = (k) => B.opts.nets.find((n) => n.key === k);
const blockOf = (k) => B.opts.blocks.find((b) => b.key === k);

// ------------------------------------------------------------------ shell
function injectBuildTab() {
  if ($("#tab-build")) return;
  const link = h("link", { rel: "stylesheet", href: "/static/builder.css" });
  document.head.append(link);
  const tabBtn = h("button", { "data-tab": "build", title: "Build COFs, MOFs and polymers from building blocks" }, "Build");
  const first = $('#tabs button[data-tab="structure"]');
  first.after(tabBtn);
  tabBtn.addEventListener("click", () => showTab("build"));
  const sec = h("section", { class: "tab", id: "tab-build" }, h("p", { class: "muted small" }, "Loading the builder…"));
  $("#tab-structure").after(sec);
}

function openBuilder(mode) {
  if (mode) B.mode = mode;
  showTab("build");
  renderBuild();
}

async function startBuilder() {
  injectBuildTab();
  try { B.opts = await api("/api/build/options", undefined, { quiet: true }); }
  catch (e) { $("#tab-build").innerHTML = ""; $("#tab-build").append(h("p", { class: "muted" }, `The builder could not start: ${e.message}`)); return; }
  renderBuild();
}

function renderBuild() {
  const box = $("#tab-build");
  if (!box || !B.opts) return;
  box.innerHTML = "";
  box.append(h("div", { class: "bld-modes" },
    h("button", { class: B.mode === "framework" ? "active" : "", onclick: () => { B.mode = "framework"; renderBuild(); } }, h("b", {}, "Framework"), h("span", {}, "COF or MOF from a net")),
    h("button", { class: B.mode === "polymer" ? "active" : "", onclick: () => { B.mode = "polymer"; renderBuild(); } }, h("b", {}, "Polymer"), h("span", {}, "chain or 1D/2D/3D from a repeat unit"))));
  if (B.mode === "framework") renderFramework(box); else renderPolymer(box);
  box.append(h("div", { id: "bld-result" }));
  renderResult_();
}

// ------------------------------------------------------------------ framework form
function renderFramework(box) {
  const presets = Object.entries(B.opts.presets);
  const chips = h("div", { class: "bld-presets" });
  for (const kind of ["COF", "MOF"]) {
    chips.append(h("div", { class: "bld-pre-k" }, kind));
    for (const [name, p] of presets.filter(([, p]) => p.kind === kind)) {
      chips.append(h("button", { class: `bld-chip ${B.preset === name ? "active" : ""}`, title: p.note, onclick: () => applyPreset(name) }, name));
    }
  }
  box.append(bsec("Start from a known framework", chips,
    B.preset ? h("div", { class: "small muted", style: "margin-top:6px" }, B.opts.presets[B.preset].note) : null));

  const net = netOf(B.net);
  const nets2 = B.opts.nets.filter((n) => n.dim === 2), nets3 = B.opts.nets.filter((n) => n.dim === 3);
  box.append(bsec("Topology",
    field("Net", bselect([{ group: "2D layers", items: nets2.map((n) => [n.key, `${n.name}, ${n.coordination}-c`]) }, { group: "3D frameworks", items: nets3.map((n) => [n.key, `${n.name}, ${n.coordination}-c`]) }],
      B.net, (v) => { B.net = v; B.preset = null; fixBlocksForNet(); renderBuild(); })),
    h("div", { class: "small muted" }, net.note, net.examples ? ` Examples: ${net.examples}.` : ""),
    h("div", { class: "bld-netpic" }, netPicture(net))));

  const coord = net.coordination;
  const byLink = (b) => !B.linkage || (b.linkages || []).includes(B.linkage);
  const nodeOptions = (allowSame) => {
    const fit = B.opts.blocks.filter((b) => b.connectivity === coord && byLink(b));
    const sbu = fit.filter((b) => b.kind === "sbu"), org = fit.filter((b) => b.kind !== "sbu");
    const out = [];
    if (allowSame) out.push([SAME, "Same as node A"]);
    if (sbu.length) out.push({ group: "Metal clusters (SBUs)", items: sbu.map((b) => [b.key, b.label]) });
    if (org.length) out.push({ group: `Organic ${coord}-connected`, items: org.map((b) => [b.key, b.label]) });
    out.push({ group: "Your own", items: [[CUSTOM, "SMILES with [*] at each connection…"], [DRAWN, "Drawn in the 3D view (selected atoms = connections)"]] });
    return out;
  };
  const linkOptions = () => [
    [NONE, "None: join the nodes directly"],
    { group: "Linkers", items: B.opts.blocks.filter((b) => b.connectivity === 2 && byLink(b)).map((b) => [b.key, b.label]) },
    { group: "Your own", items: [[CUSTOM, "SMILES with two [*]…"], [DRAWN, "Drawn in the 3D view (select 2 end atoms)"]] },
  ];
  const blocks = bsec("Building blocks");
  blocks.append(field("Linkage", bselect([["", "Any linkage"], ...Object.entries(B.opts.linkages)], B.linkage, (v) => {
    B.linkage = v; if (B.preset) B.from = B.preset; B.preset = null; pickForLinkage(); renderBuild();
  })));
  blocks.append(blockRow("Node A", "nodeA", nodeOptions(false)));
  if (net.kinds.length > 1) blocks.append(blockRow("Node B", "nodeB", nodeOptions(true)));
  blocks.append(blockRow("Linker", "linker", linkOptions()));
  blocks.append(h("div", { class: "small muted" }, "Connection points are written as the fragment left after the linking reaction: an amine as N=[*] and an aldehyde as C=[*] make an imine; carboxylate carbons of a metal cluster bond to ring carbons [*]c."));
  box.append(blocks);

  if (net.dim === 2) {
    const st = h("div");
    st.append(field("Stacking", bselect(Object.keys(B.opts.stackings).map((k) => [k, k]), B.stacking, (v) => { B.stacking = v; renderBuild(); })));
    st.append(h("div", { class: "small muted" }, B.opts.stackings[B.stacking]));
    if (B.stacking === "monolayer") st.append(field("Vacuum (Å)", binput(B.vacuum, (v) => (B.vacuum = +v || 20), { type: "number", step: "1" })));
    else st.append(field("Interlayer (Å)", binput(B.interlayer, (v) => (B.interlayer = v), { type: "number", step: "0.05", placeholder: "auto (3.6 for COFs)" })));
    if (["serrated", "inclined"].includes(B.stacking)) {
      st.append(field("Slip (Å)", binput(B.offset, (v) => (B.offset = +v), { type: "number", step: "0.1" })));
      st.append(field("Slip along", bselect([["a", "a"], ["b", "b"], ["ab", "a + b"]], B.offsetDir, (v) => (B.offsetDir = v))));
    }
    box.append(bsec("Layer stacking", st));
  } else {
    const st = h("div");
    st.append(field("Interpenetration", bselect([["1", "none (1 net)"], ["2", "2-fold"]], String(B.catenation), (v) => (B.catenation = +v))));
    if (["dia", "fcu", "srs"].includes(B.net)) {
      const c = h("input", { type: "checkbox" }); c.checked = B.conventional;
      c.addEventListener("change", () => (B.conventional = c.checked));
      st.append(field("Conventional cubic cell", c));
      st.append(h("div", { class: "small muted" }, "Off: the smaller primitive cell (fewer atoms, faster DFT). On: the familiar cubic cell."));
    }
    box.append(bsec("Framework", st));
  }
  box.append(h("div", { class: "btn-row bld-go" }, bbtn("Build framework", buildFramework, true)));
}

function blockRow(label, slot, options) {
  const wrap = h("div", { class: "bld-block" });
  const cur = B[slot] || (slot === "nodeB" ? SAME : slot === "linker" ? NONE : "");
  wrap.append(field(label, bselect(options, cur, (v) => { B[slot] = v; if (B.preset) B.from = B.preset; B.preset = null; renderBuild(); })));
  const info = blockOf(cur);
  if (info && info.metals && info.metals.length) {
    wrap.append(field("Metal", bselect(info.metals.map((m) => [m, m]), B.metal[slot] || info.metal, (v) => (B.metal[slot] = v))));
  }
  if (cur === CUSTOM) {
    wrap.append(field("SMILES", binput(B.custom[slot], (v) => (B.custom[slot] = v.trim()), { placeholder: slot === "linker" ? "[*]c1ccc([*])cc1" : "[*]=Nc1ccc(cc1)…", spellcheck: "false" })));
    if (!B.opts.smiles) wrap.append(h("div", { class: "msg warn" }, "RDKit is not installed, so SMILES cannot be read in this copy."));
  }
  if (cur === DRAWN) {
    wrap.append(h("div", { class: "small muted" }, `Uses the structure in the 3D view. Select one atom at each connection (for example an H): it stands in for the partner and is removed. Selected now: ${S.sel.size}.`));
  }
  if (info) wrap.append(h("div", { class: "small muted bld-note" }, info.note || "", " ", h("a", { href: "#", onclick: (e) => { e.preventDefault(); showBlock(slot).catch(() => {}); } }, "Show")));
  else if (cur === CUSTOM || cur === DRAWN) wrap.append(h("div", { class: "small" }, h("a", { href: "#", onclick: (e) => { e.preventDefault(); showBlock(slot).catch(() => {}); } }, "Show this block")));
  return wrap;
}

function specFor(slot) {
  const v = B[slot];
  if (!v || v === NONE) return null;
  if (v === SAME) return null;
  if (v === CUSTOM) { if (!B.custom[slot]) throw toastErr("Type the SMILES of your block, with [*] at each connection point."); return { smiles: B.custom[slot] }; }
  if (v === DRAWN) {
    if (!needModel()) throw new Error("no model");
    if (!S.sel.size) throw toastErr("Select the atoms that mark the connection points in the 3D view first.");
    return { structure: structure(), points: [...S.sel] };
  }
  const spec = { library: v };
  if (B.metal[slot]) spec.metal = B.metal[slot];
  return spec;
}
function toastErr(msg) { toast(msg, "warn"); return new Error(msg); }

function fixBlocksForNet() {
  const coord = netOf(B.net).coordination;
  for (const slot of ["nodeA", "nodeB"]) {
    const b = blockOf(B[slot]);
    if (b && b.connectivity !== coord) {
      const first = B.opts.blocks.find((x) => x.connectivity === coord);
      B[slot] = slot === "nodeB" ? SAME : (first ? first.key : CUSTOM);
    }
  }
  if (!netOf(B.net).kinds.includes("B")) B.nodeB = SAME;
}

// After a change of linkage, swap any block that cannot make it for one that can.
function pickForLinkage() {
  if (!B.linkage) return;
  const coord = netOf(B.net).coordination;
  const ok = (k) => { const b = blockOf(k); return !b || (b.linkages || []).includes(B.linkage); };
  const first = (n) => B.opts.blocks.find((b) => b.connectivity === n && (b.linkages || []).includes(B.linkage));
  if (!ok(B.nodeA)) {
    let f = first(coord);
    if (!f) {
      // no node of this coordination makes the linkage: move to a net that has one
      f = B.opts.blocks.find((b) => b.connectivity > 2 && (b.linkages || []).includes(B.linkage));
      const n = f && B.opts.nets.find((x) => x.coordination === f.connectivity);
      if (n) B.net = n.key; else f = null;
    }
    B.nodeA = f ? f.key : CUSTOM;
  }
  if (B.nodeB !== SAME && !ok(B.nodeB)) B.nodeB = SAME;
  if (B.linker !== NONE && !ok(B.linker)) { const f = first(2); B.linker = f ? f.key : NONE; }
}

function applyPreset(name) {
  const p = B.opts.presets[name];
  B.preset = name; B.from = null;
  const la = (blockOf(p.node_a) || {}).linkages || [], ll = p.linker ? ((blockOf(p.linker) || {}).linkages || []) : la;
  B.linkage = la.find((x) => ll.includes(x)) || "";
  B.net = p.net; B.nodeA = p.node_a; B.nodeB = p.node_b || SAME; B.linker = p.linker || NONE;
  B.metal = { nodeA: "", nodeB: "" };
  if (p.stacking) B.stacking = p.stacking;
  B.catenation = p.catenation || 1;
  B.interlayer = "";
  renderBuild();
  return buildFramework();
}

async function buildFramework() {
  const req = {
    net: B.net,
    node_a: specFor("nodeA"),
    node_b: netOf(B.net).kinds.includes("B") ? specFor("nodeB") : null,
    linker: specFor("linker"),
    stacking: B.stacking, offset: +B.offset || 0, offset_dir: B.offsetDir,
    interlayer: B.interlayer === "" || B.interlayer == null ? null : +B.interlayer,
    catenation: B.catenation, conventional: B.conventional, vacuum: +B.vacuum || 20,
    name: B.preset ? B.preset.replace(/\s+/g, "-") : B.from ? `${B.from.replace(/\s+/g, "-")}-variant` : null,
  };
  if (!req.node_a) { toast("Choose node A", "warn"); return; }
  const r = await api("/api/build/framework", req);
  B.scroll = true;
  B.result = { ...r, kind: "framework", title: B.preset || r.model.name };
  if (!B.preset && B.from) B.result.note = `${B.from} with your changes`;
  renderResult_();
}

async function showBlock(slot) {
  const spec = specFor(slot === "nodeB" && B.nodeB === SAME ? "nodeA" : slot);
  if (!spec) { toast("No block chosen here", "warn"); return; }
  const r = await api("/api/build/block", spec);
  B.scroll = true;
  B.result = { ...r, kind: "block", title: r.block.label };
  renderResult_();
}

// ------------------------------------------------------------------ polymer form
function renderPolymer(box) {
  const P = B.poly;
  const ex = Object.entries(B.opts.polymers);
  const src = h("div");
  src.append(field("Repeat unit from", bselect([["smiles", "SMILES"], ["drawn", "Drawn in the 3D view"]], P.source, (v) => { P.source = v; renderBuild(); })));
  if (P.source === "smiles") {
    src.append(field("Example", bselect([["", "choose…"], ...ex.map(([k, v]) => [k, v.label])], P.example, (v) => { P.example = v; if (v) P.smiles = B.opts.polymers[v].smiles; renderBuild(); })));
    src.append(field("SMILES", binput(P.smiles, (v) => { P.smiles = v.trim(); P.example = ""; }, { spellcheck: "false" })));
    src.append(h("div", { class: "small muted" }, "Mark the head and tail with [*]: [*]CC[*] is polyethylene. For a 2D or 3D polymer label the pairs by direction: [1*]…[1*] joins along a, [2*]…[2*] along b, [3*]…[3*] along c."));
    if (!B.opts.smiles) src.append(h("div", { class: "msg warn" }, "RDKit is not installed, so SMILES cannot be read in this copy."));
  } else {
    src.append(h("div", { class: "small muted" }, `Draw one repeat unit in the 3D view with an extra atom at each end, then select those end atoms in pairs: head and tail for a (then for b and c). They stand in for the neighbouring units. Selected now: ${S.sel.size}.`));
  }
  box.append(bsec("Repeat unit", src));
  const opt = h("div");
  opt.append(field("Build", bselect([["periodic", "Periodic polymer (infinite, in a cell)"], ["chain", "Finite chain (oligomer, H-capped)"]], P.mode, (v) => { P.mode = v; renderBuild(); })));
  opt.append(field(P.mode === "chain" ? "Repeat units" : "Units per cell", binput(P.units, (v) => (P.units = Math.max(1, +v || 1)), { type: "number", min: 1, max: 200, step: 1 })));
  opt.append(field(P.mode === "chain" ? "Box margin (Å)" : "Vacuum (Å)", binput(P.vacuum, (v) => (P.vacuum = +v || 12), { type: "number", step: 1 })));
  if (P.mode === "periodic") {
    opt.append(field("2D: interlayer (Å)", binput(P.interlayer, (v) => (P.interlayer = v), { type: "number", step: 0.1, placeholder: "blank: vacuum" })));
    opt.append(h("div", { class: "small muted" }, "A linear polymer gets vacuum around the chain; a 2D sheet gets vacuum above it, or stacks at the interlayer distance you give."));
  }
  box.append(bsec("Options", opt));
  box.append(h("div", { class: "btn-row bld-go" }, bbtn("Build polymer", buildPolymer, true)));
}

async function buildPolymer() {
  const P = B.poly;
  const req = { mode: P.mode, units: +P.units || 1, vacuum: +P.vacuum || 12, interlayer: P.interlayer === "" ? null : +P.interlayer,
    name: P.example || "polymer" };
  if (P.source === "smiles") {
    if (!P.smiles) { toast("Type the SMILES of the repeat unit", "warn"); return; }
    req.smiles = P.smiles;
  } else {
    if (!needModel()) return;
    if (S.sel.size < 2) { toast("Select the end atoms in pairs (head, tail) in the 3D view first", "warn"); return; }
    req.structure = structure(); req.points = [...S.sel];
  }
  const r = await api("/api/build/polymer", req);
  B.scroll = true;
  B.result = { ...r, kind: "polymer", title: P.example ? B.opts.polymers[P.example].label : r.model.name };
  renderResult_();
}

// ------------------------------------------------------------------ result + preview
function renderResult_() {
  const box = $("#bld-result");
  if (!box) return;
  box.innerHTML = "";
  const r = B.result;
  if (!r) return;
  const rep = r.report || {}, m = r.model;
  const ok = r.kind === "block" ? true : rep.ok;
  const head = h("h3", {}, r.kind === "block" ? "Building block" : "Built structure",
    r.kind === "block" ? h("span", { class: "badge ok" }, `${r.block.connectivity} connections`) : h("span", { class: `badge ${ok ? (rep.warnings?.length ? "warn" : "ok") : "bad"}` }, ok ? (rep.warnings?.length ? "check notes" : "checks passed") : "check problems"));
  const view = h("div", { class: "bld-view", id: "bld-view" });
  const periodic = m.pbc.some(Boolean) && r.kind !== "block";
  const reps = periodic ? h("div", { class: "bld-reps" }, h("span", { class: "small muted" }, "Show"),
    ...[1, 2, 3].map((n) => h("button", { class: `bld-chip ${B.cells === n ? "active" : ""}`, onclick: () => { B.cells = n; renderResult_(); } }, n === 1 ? "1 cell" : `${n} × ${n}`))) : null;
  const sec = h("div", { class: "section bld-res" }, head, h("div", { class: "bld-title" }, r.title || m.name), view, reps);
  const rows = [["Formula", m.formula], ["Atoms", m.natoms]];
  if (m.lattice) {
    const L = m.lattice;
    rows.push(["a, b, c (Å)", `${fmt(L.a, 2)}, ${fmt(L.b, 2)}, ${fmt(L.c, 2)}`], ["α, β, γ (°)", `${fmt(L.alpha, 1)}, ${fmt(L.beta, 1)}, ${fmt(L.gamma, 1)}`]);
  }
  if (r.kind === "block") {
    rows.push(["Connects through", r.block.anchors.join(", ")], ["Bond order", r.block.orders.join(", ")]);
  } else {
    if (rep.stacking) rows.push(["Layers", rep.stacking]);
    if (rep.dimension === 0) rows.push(["Chain", `${rep.units} repeat units, H-capped`]);
    else if (rep.units) rows.push(["Repeat", `${rep.units} unit${rep.units > 1 ? "s" : ""} per cell, ${fmt(rep.repeat_length, 2)} Å each along a`]);
    if (rep.new_bonds) rows.push(["New bonds", `${rep.new_bonds}, ${fmt(rep.new_bond_min, 2)}–${fmt(rep.new_bond_max, 2)} Å`]);
    if (rep.min_distance != null) rows.push(["Shortest contact", `${fmt(rep.min_distance, 2)} Å`]);
    if (rep.density) rows.push(["Density", `${fmt(rep.density, 3)} g/cm³`]);
    if (rep.pore_diameter) rows.push(["Largest cavity", `≈ ${fmt(rep.pore_diameter, 1)} Å (sphere between vdW surfaces)`]);
  }
  const kv = h("div", { class: "kv" });
  for (const [k, v] of rows) kv.append(h("div", {}, k), h("div", {}, String(v)));
  sec.append(kv);
  for (const w of rep.warnings || []) sec.append(h("div", { class: "msg warn" }, w));
  if (r.kind !== "block") {
    sec.append(h("div", { class: "btn-row" },
      bbtn("Load into the 3D view", () => loadBuilt(false), true),
      bbtn("Load and set up a calculation", () => loadBuilt(true))));
    sec.append(h("div", { class: "btn-row" },
      bbtn("Save CIF…", () => saveBuilt("CIF")),
      bbtn("Save POSCAR…", () => saveBuilt("VASP POSCAR")),
      bbtn("Save XYZ…", () => saveBuilt("XYZ"))));
    sec.append(h("div", { class: "small muted", style: "margin-top:6px" }, "A starting geometry: relax it (cell and atoms) before computing properties."));
  }
  box.append(sec);
  if (B.scroll) { B.scroll = false; sec.scrollIntoView({ block: "start", behavior: "smooth" }); }
  requestAnimationFrame(() => drawPreview(r));
}

async function saveBuilt(format) {
  const m = B.result && B.result.model;
  if (!m) return;
  const name = (B.result.title || m.name || "structure").replace(/[^A-Za-z0-9._-]+/g, "-");
  const r = await api("/api/export", { structure: { name, symbols: m.symbols, positions: m.positions, cell: m.cell, pbc: m.pbc }, format });
  await saveFile(r.filename, r.content_b64);
}

function loadBuilt(calc) {
  const r = B.result;
  if (!r || !r.model) return;
  setModel(r.model);
  draw(true);
  toast(`Loaded ${r.title || r.model.name}: ${r.model.natoms} atoms`);
  if (calc) showTab("calc");
}

function drawPreview(r) {
  const el = $("#bld-view");
  if (!el || S.no3d || typeof $3Dmol === "undefined") return;
  let v;
  try { v = $3Dmol.createViewer(el, { backgroundColor: S.light ? "#f4f6f8" : "#0d1218", antialias: true }); }
  catch (e) { el.append(h("div", { class: "small muted" }, "3D preview unavailable")); return; }
  B.viewer = v;
  const m = r.model;
  const n = r.kind === "block" || !m.pbc.some(Boolean) ? 1 : (B.cells || 1);
  if (n > 1) {
    // repeat the cell for the preview; 3Dmol finds the bonds by distance
    const dim = r.report?.dimension;
    const nc = dim === 3 ? Math.min(n, 2) : 1, nb = dim === 1 ? 1 : n, na = n;
    const lines = [];
    for (let i = 0; i < na; i++) for (let j = 0; j < nb; j++) for (let k = 0; k < nc; k++) {
      const t = [0, 1, 2].map((q) => i * m.cell[0][q] + j * m.cell[1][q] + k * m.cell[2][q]);
      m.symbols.forEach((e, a) => lines.push(`${e} ${m.positions[a][0] + t[0]} ${m.positions[a][1] + t[1]} ${m.positions[a][2] + t[2]}`));
    }
    const model = v.addModel(`${lines.length}\n\n${lines.join("\n")}`, "xyz");
    model.setStyle({}, lines.length > 1500 ? { stick: { radius: 0.12, colorscheme: "Jmol" } } : { stick: { radius: 0.12, colorscheme: "Jmol" }, sphere: { scale: 0.22, colorscheme: "Jmol" } });
    v.zoomTo(); v.render();
    return;
  }
  const atoms = m.symbols.map((el2, i) => ({ elem: el2, x: m.positions[i][0], y: m.positions[i][1], z: m.positions[i][2], serial: i, bonds: [], bondOrder: [] }));
  const link = (i, j) => { atoms[i].bonds.push(j); atoms[i].bondOrder.push(1); atoms[j].bonds.push(i); atoms[j].bondOrder.push(1); };
  for (const [i, j] of m.bonds) link(i, j);
  for (const g of m.ghosts || []) {
    const k = atoms.length;
    atoms.push({ elem: m.symbols[g.atom], x: g.position[0], y: g.position[1], z: g.position[2], serial: k, bonds: [], bondOrder: [] });
    for (const i of g.bonded_to) link(i, k);
  }
  const model = v.addModel();
  model.addAtoms(atoms);
  const big = m.natoms > 600;
  model.setStyle({}, big ? { stick: { radius: 0.12, colorscheme: "Jmol" } } : { stick: { radius: 0.12, colorscheme: "Jmol" }, sphere: { scale: 0.22, colorscheme: "Jmol" } });
  if (m.pbc.some(Boolean) && r.kind !== "block") {
    const [a, b, c] = m.cell;
    const add = (u, w) => u.map((x, i) => x + w[i]);
    const o = [0, 0, 0];
    const C = { o, a, b, c, ab: add(a, b), ac: add(a, c), bc: add(b, c), abc: add(add(a, b), c) };
    const P = (k) => ({ x: C[k][0], y: C[k][1], z: C[k][2] });
    for (const [p, q] of [["o", "a"], ["o", "b"], ["o", "c"], ["a", "ab"], ["a", "ac"], ["b", "ab"], ["b", "bc"], ["c", "ac"], ["c", "bc"], ["ab", "abc"], ["ac", "abc"], ["bc", "abc"]]) {
      v.addCylinder({ start: P(p), end: P(q), radius: 0.05, color: "#7d8da0", fromCap: 1, toCap: 1 });
    }
  }
  for (const p of r.points || []) v.addSphere({ center: { x: p[0], y: p[1], z: p[2] }, radius: 0.45, color: "#e9a23b", opacity: 0.85 });
  v.zoomTo();
  if (m.pbc.some(Boolean) && r.kind !== "block") v.setView(v.getView()); // keep the fitted view
  v.render();
}

// ------------------------------------------------------------------ net sketches
function netPicture(net) {
  // a small schematic of each net, so the choice is visual
  const SV = "http://www.w3.org/2000/svg";
  const s = document.createElementNS(SV, "svg");
  s.setAttribute("viewBox", "0 0 120 70"); s.setAttribute("class", "bld-netsvg");
  const line = (x1, y1, x2, y2) => { const l = document.createElementNS(SV, "line"); Object.entries({ x1, y1, x2, y2 }).forEach(([k, v]) => l.setAttribute(k, v)); s.append(l); };
  const dot = (x, y, c = "A") => { const d = document.createElementNS(SV, "circle"); d.setAttribute("cx", x); d.setAttribute("cy", y); d.setAttribute("r", 3.2); d.setAttribute("class", c === "B" ? "b" : "a"); s.append(d); };
  const pts = [];
  const add = (x, y, k) => pts.push([x, y, k]);
  const E = [];
  const edge = (i, j) => E.push([i, j]);
  if (net.key === "sql") {
    for (let i = 0; i < 5; i++) for (let j = 0; j < 3; j++) add(20 + i * 20, 15 + j * 20, "A");
    for (let i = 0; i < 5; i++) for (let j = 0; j < 3; j++) { const k = i * 3 + j; if (i < 4) edge(k, k + 3); if (j < 2) edge(k, k + 1); }
  } else if (net.key === "hcb" || net.key === "hxl" || net.key === "kgm") {
    const r = 12, w = r * Math.sqrt(3);
    if (net.key === "hcb") {
      const cs = [[28, 35], [28 + w, 35], [28 + 2 * w, 35]];
      for (const [cx, cy] of cs) for (let k = 0; k < 6; k++) { const a = Math.PI / 6 + k * Math.PI / 3; add(cx + r * Math.cos(a), cy + r * Math.sin(a), k % 2 ? "B" : "A"); }
      for (let c = 0; c < 3; c++) for (let k = 0; k < 6; k++) edge(c * 6 + k, c * 6 + (k + 1) % 6);
    } else if (net.key === "hxl") {
      for (let i = 0; i < 6; i++) for (let j = 0; j < 3; j++) add(15 + i * 18 + (j % 2) * 9, 15 + j * 18, "A");
      for (let a = 0; a < pts.length; a++) for (let b = a + 1; b < pts.length; b++) { const d = Math.hypot(pts[a][0] - pts[b][0], pts[a][1] - pts[b][1]); if (d < 19) edge(a, b); }
    } else {
      for (let i = 0; i < 7; i++) for (let j = 0; j < 3; j++) { const x = 12 + i * 16 + (j % 2) * 8, y = 12 + j * 22; if (j % 2 === 0 || i % 2 === 0) add(x, y, "A"); }
      for (let a = 0; a < pts.length; a++) for (let b = a + 1; b < pts.length; b++) { const d = Math.hypot(pts[a][0] - pts[b][0], pts[a][1] - pts[b][1]); if (d < 23.5 && d > 1) edge(a, b); }
    }
  } else {
    // 3D nets: a labelled cube sketch with the vertex figure
    const fig = { dia: 4, pcu: 6, fcu: 12, srs: 3 }[net.key] || net.coordination;
    add(60, 35, "A");
    for (let k = 0; k < fig; k++) { const a = 2 * Math.PI * k / fig + 0.3; add(60 + 26 * Math.cos(a), 35 + 22 * Math.sin(a) * 0.9, "B"); edge(0, k + 1); }
  }
  for (const [i, j] of E) line(pts[i][0], pts[i][1], pts[j][0], pts[j][1]);
  for (const [x, y, k] of pts) dot(x, y, k);
  return s;
}

// ------------------------------------------------------------------ start
// The tab is added as soon as this (deferred) script runs, before the page's
// DOMContentLoaded handlers, so theme decorations see it like the other tabs.
injectBuildTab();
window.addEventListener("DOMContentLoaded", () => { setTimeout(() => startBuilder().catch(() => {}), 0); });
