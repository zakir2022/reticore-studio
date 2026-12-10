/* Reticore Studio: the Conformers tab.
 *
 * Conformer search (RDKit ETKDG or a systematic torsion grid, MMFF94 or UFF,
 * duplicates removed by RMSD, Boltzmann populations), a torsion scan, the
 * stereochemistry of the molecule (R/S, E/Z, stereoisomers, mirror image)
 * and job folders that send the chosen conformers on to ORCA or Gaussian.
 * The tab button and panel are added from here, so index.html only loads
 * this script. Uses the helpers of studio.js and tools.js.
 */
"use strict";

const CF = {
  source: "viewer",       // viewer | smiles
  smiles: "",
  charge: 0,
  stereo: null,           // report for the molecule in the viewer (or the SMILES)
  stereoModel: null,      // the S.model the report belongs to
  labels: null,           // {model, elements}: R/S and E/Z labels drawn in 3D
  showLabels: true,
  isomers: null, isoEvery: false,
  opts: { method: "etkdg", n_conf: "", ff: "MMFF94", window: 10, rms: 0.5, temperature: 298.15, stereo: "as-is", step: 120, polar_h: true, seed: 42, max_keep: 100 },
  res: null,              // search result
  temperature: 298.15,
  unit: "kcal",
  sort: { key: "rel", dir: 1 },
  ticked: new Set(),
  current: null,          // id of the conformer in the viewer
  model: null,            // the S.model that shows a conformer
  overlay: false,
  qm: {},                 // id -> parsed QM result
  scan: null, scanBond: 0, scanStep: 15, scanRelax: true,
  job: { program: "orca", method: "", basis: "", nprocs: 4, opt: true, freq: true, solvent: "", ecd: false, nstates: 30, ecd_method: "CAM-B3LYP", vcd: false, optrot: false },
  cd: { kind: "ecd", isomer: null, sigma: 0.3, shift: 0, gamma: 6, scale: 1, perConf: false, sticks: true, uv: false, exp: null, xmin: "", xmax: "" },
  cdData: null,
  cdAlone: null,          // ECD/VCD outputs opened without a search: {name, conformers, groups, qm}
};

const CF_R = 0.0019872043;          // kcal/(mol K)
const CF_HARTREE = 627.509474;      // kcal/mol
const CF_EXAMPLES = [
  ["CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O", "(S)-ibuprofen"],
  ["C[C@H](N)C(=O)O", "L-alanine"],
  ["CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", "(−)-menthol"],
  ["CC[C@@H](C)O", "(R)-butan-2-ol"],
  ["OC(C(O)C(=O)O)C(=O)O", "tartaric acid (stereo not set)"],
  ["CCCC", "butane"],
  ["C/C=C/C(=O)OCC", "ethyl (E)-crotonate"],
  ["COc1ccc2[nH]cc(CCNC(C)=O)c2c1", "melatonin"],
];

const cfE = (kcal) => (kcal == null ? null : CF.unit === "kJ" ? kcal * 4.184 : kcal);
const cfU = () => (CF.unit === "kJ" ? "kJ/mol" : "kcal/mol");
const cfFmt = (x, d = 2) => (x == null || Number.isNaN(x) ? "–" : Number(x).toFixed(d));
const cfActive = () => CF.model && S.model === CF.model;
const cfGroup = (i) => CF.res.groups.find((g) => g.index === i);

// ------------------------------------------------------------------ source molecule
function cfSource() {
  if (CF.source === "smiles") {
    if (!CF.smiles.trim()) { toast("Type a SMILES first", "warn"); throw new Error("no smiles"); }
    const ex = CF_EXAMPLES.find(([v]) => v === CF.smiles.trim());
    return { smiles: CF.smiles.trim(), charge: 0, name: ex ? ex[1].replace(/ \(.*\)$/, "") : null };
  }
  if (!needModel()) throw new Error("no model");
  return { structure: structure(), charge: +CF.charge || 0 };
}

// ------------------------------------------------------------------ 3D overlay
function drawConformers() {
  if (S.no3d || !S.model) return;
  const P = (p) => ({ x: p[0], y: p[1], z: p[2] });
  // stereo labels on the molecule they were worked out for
  if (CF.showLabels && CF.labels && CF.labels.model === S.model) {
    for (const e of CF.labels.elements) {
      const ps = e.atoms.map((i) => S.model.positions[i]).filter(Boolean);
      if (!ps.length) continue;
      const c = ps[0].map((_, k) => ps.reduce((s, p) => s + p[k], 0) / ps.length);
      const text = e.specified ? (e.label || "?") : "?";
      V.addLabel(text, { position: P(c), fontSize: 13, fontColor: e.specified ? "#0c1016" : "#fff", backgroundColor: e.specified ? (e.kind === "centre" ? "#e9a23b" : "#4fa3ff") : "#d0534f", backgroundOpacity: 0.92, inFront: true, alignment: "center" });
    }
  }
  if (!cfActive() || !CF.res) return;
  const cur = CF.res.conformers.find((c) => c.id === CF.current);
  if (CF.overlay && cur) {
    const others = CF.res.conformers.filter((c) => c.isomer === cur.isomer && c.id !== cur.id);
    const syms = CF.res.symbols;
    for (const c of others) {
      const xyz = `${syms.length}\n${c.id}\n` + syms.map((s, i) => `${s} ${c.positions[i].join(" ")}`).join("\n");
      const m = V.addModel(xyz, "xyz");
      m.setStyle({}, { stick: { radius: 0.05, opacity: 0.35, color: "#8fa3b8" } });
      m.setStyle({ elem: "H" }, { stick: { hidden: true } });
    }
  }
  // the bond of the torsion scan
  if (CF.scan && CF.scan.atoms) {
    const [, j, k] = CF.scan.atoms;
    const pj = S.model.positions[j], pk = S.model.positions[k];
    if (pj && pk) V.addCylinder({ start: P(pj), end: P(pk), radius: 0.2, color: "#e9a23b", opacity: 0.55, fromCap: 1, toCap: 1 });
  }
}
{
  // draw() in studio.js calls drawSites() last; add the conformer layer after it
  const base = drawSites;
  drawSites = function () { base(); drawConformers(); };
}

// ------------------------------------------------------------------ tab shell
function buildConformersTab() {
  const tabs = $("#tabs");
  const b = h("button", { "data-tab": "conformers", onclick: () => { showTab("conformers"); cfRenderSource(); } }, "Conformers");
  tabs.insertBefore(b, $('#tabs button[data-tab="calc"]'));
  const secEl = h("section", { class: "tab", id: "tab-conformers" });
  $("#side").insertBefore(secEl, $("#tab-calc"));
  renderConformers();
}

function renderConformers() {
  const box = $("#tab-conformers");
  box.innerHTML = "";
  // 1. molecule
  const srcSel = h("div", { class: "cf-seg" },
    h("button", { class: CF.source === "viewer" ? "on" : "", onclick: () => { CF.source = "viewer"; renderConformers(); } }, "Structure in the viewer"),
    h("button", { class: CF.source === "smiles" ? "on" : "", onclick: () => { CF.source = "smiles"; renderConformers(); } }, "Type a SMILES"));
  const molSec = sec("Molecule", srcSel);
  if (CF.source === "smiles") {
    const si = h("input", { id: "cf-smiles", list: "cf-examples", placeholder: "e.g. CC(O)C(=O)O", value: CF.smiles, spellcheck: "false" });
    si.addEventListener("input", () => { CF.smiles = si.value; });
    molSec.append(h("datalist", { id: "cf-examples" }, ...CF_EXAMPLES.map(([v, l]) => h("option", { value: v }, l))),
      field("SMILES", si),
      h("div", { class: "cf-examples" }, ...CF_EXAMPLES.slice(0, 5).map(([v, l]) => h("button", { class: "cf-chip", onclick: () => { CF.smiles = v; si.value = v; cfCheckStereo(); } }, l))),
      h("div", { class: "btn-row" }, btn("Show in 3D", cfBuild), btn("Check stereochemistry", cfCheckStereo)));
  } else {
    const ch = h("input", { type: "number", step: 1, value: CF.charge, style: "width:70px" });
    ch.addEventListener("input", () => { CF.charge = +ch.value || 0; });
    molSec.append(h("div", { class: "small muted", id: "cf-src-info" }),
      field("Total charge", ch),
      h("div", { class: "small muted" }, "Bonds and bond orders are read from the 3D structure, so all hydrogens must be there (Structure › Add hydrogens)."));
  }
  box.append(molSec);

  // 2. stereochemistry
  box.append(sec("Chirality and stereoisomers",
    h("div", { class: "small muted" }, "Stereocentres (R/S) and double bonds (E/Z) by the CIP rules. Red “?” marks a centre whose configuration is not set."),
    h("div", { class: "btn-row" }, btn("Check stereochemistry", cfCheckStereo, true), btn("Mirror image", cfMirror),
      h("label", { class: "cf-check" }, h("input", { type: "checkbox", checked: CF.showLabels, onchange: (e) => { CF.showLabels = e.target.checked; draw(); } }), "Labels in 3D")),
    h("div", { id: "cf-stereo" }),
    h("div", { class: "btn-row" }, btn("List stereoisomers", cfIsomers),
      h("label", { class: "cf-check", title: "Off: only fill in the centres that are not set. On: every stereoisomer of this molecule." }, h("input", { type: "checkbox", checked: CF.isoEvery, onchange: (e) => { CF.isoEvery = e.target.checked; } }), "All, not only unset")),
    h("div", { id: "cf-isomers" })));

  // 3. search
  const o = CF.opts;
  const bindO = (key, input, conv = (x) => x) => {
    if (input.type === "checkbox") { input.checked = !!o[key]; input.addEventListener("change", () => { o[key] = input.checked; }); }
    else { input.value = o[key] ?? ""; input.addEventListener(input.tagName === "SELECT" ? "change" : "input", () => { o[key] = conv(input.value); if (key === "method") renderConformers(); }); }
    return input;
  };
  const adv = h("details", { class: "cf-adv" }, h("summary", { class: "small muted" }, "More settings"),
    field("RMSD to merge (Å)", bindO("rms", h("input", { type: "number", step: 0.05, min: 0.05 }), Number)),
    field("Count OH/NH hydrogens", bindO("polar_h", h("input", { type: "checkbox", title: "Treat two conformers as different when only an OH or NH points another way (hydrogen bonds)" }))),
    o.method === "systematic" ? field("Grid step (°)", bindO("step", sel("cf-step", [["120", "120 (3 per bond)"], ["60", "60 (6 per bond)"], ["30", "30 (12 per bond)"]], String(o.step)), Number)) : null,
    field("Keep at most", bindO("max_keep", h("input", { type: "number", min: 1, step: 10 }), Number)),
    field("Random seed", bindO("seed", h("input", { type: "number", step: 1 }), Number)));
  box.append(sec("Conformer search",
    field("Method", bindO("method", sel("cf-method", [["etkdg", "Random (ETKDG), recommended"], ["systematic", "Systematic torsion grid"]], o.method))),
    field("Structures to try", bindO("n_conf", h("input", { type: "number", min: 1, step: 10, placeholder: "auto, by flexibility" }), (x) => (x === "" ? "" : +x))),
    field("Force field", bindO("ff", sel("cf-ff", [["MMFF94", "MMFF94"], ["MMFF94s", "MMFF94s"], ["UFF", "UFF (any element)"]], o.ff))),
    field(`Energy window (kcal/mol)`, bindO("window", h("input", { type: "number", step: 1, min: 0 }), Number)),
    field("Temperature (K)", bindO("temperature", h("input", { type: "number", step: 5, min: 1 }), Number)),
    field("Stereoisomers", bindO("stereo", sel("cf-stereo-mode", [["as-is", "As loaded (unset ones: each)"], ["all", "All stereoisomers"]], o.stereo))),
    adv,
    h("div", { class: "btn-row" }, btn("Find conformers", cfSearch, true)),
    h("div", { id: "cf-notes" })));

  // 4. ensemble
  box.append(h("div", { id: "cf-ensemble" }));
  // 5. torsion scan
  box.append(h("div", { id: "cf-scan-sec" }));
  // 6. QM
  box.append(h("div", { id: "cf-qm-sec" }));
  // 7. circular dichroism
  box.append(h("div", { id: "cf-cd-sec" }));
  cfRenderSource(); cfRenderStereo(); cfRenderIsomers(); cfRenderEnsemble(); cfRenderScan(); cfRenderQm(); cfRenderCd().catch(() => {});
}

function cfRenderSource() {
  const el = $("#cf-src-info");
  if (!el) return;
  const m = S.model;
  el.textContent = m && m.natoms ? `${m.name || "Structure"}: ${m.formula}, ${m.natoms} atoms${m.pbc.some(Boolean) ? " (periodic: cut out one molecule first)" : ""}` : "Nothing loaded yet. Open a molecule, or type a SMILES instead.";
}

// ------------------------------------------------------------------ stereochemistry
async function cfCheckStereo() {
  const src = cfSource();
  const r = await api("/api/conformers/stereo", src);
  CF.stereo = r;
  CF.stereoModel = CF.source === "viewer" ? S.model : null;
  CF.labels = CF.stereoModel ? { model: S.model, elements: r.elements } : null;
  CF.isomers = null;
  cfRenderStereo(); cfRenderIsomers();
  draw();
}

function cfRenderStereo() {
  const out = $("#cf-stereo");
  if (!out) return;
  out.innerHTML = "";
  const r = CF.stereo;
  if (!r) return;
  out.append(h("div", { class: `small ${r.unassigned ? "cf-warn" : r.chiral ? "cf-ok" : "muted"}`, style: "margin:6px 0" }, r.summary));
  out.append(kvTable([["SMILES", r.smiles], ["Stereo elements", r.n_isomers ? `${r.elements.length} (${r.n_isomers}${r.n_isomers >= 32 ? "+" : ""} stereoisomer${r.n_isomers === 1 ? "" : "s"} in all)` : String(r.elements.length)], ["Rotatable bonds", r.rotors.length]]));
  if (!r.elements.length) return;
  const viewerMatches = CF.stereoModel && CF.stereoModel === S.model;
  const tb = h("tbody");
  for (const e of r.elements) {
    const label = e.specified ? h("span", { class: `cf-badge ${e.kind === "centre" ? "rs" : "ez"}` }, e.label || "set") : h("span", { class: "cf-badge unset" }, "not set");
    const act = e.kind === "centre" && e.specified && viewerMatches ? h("button", { class: "btn small", onclick: () => cfInvert(e.atoms[0]).catch(() => {}) }, "Invert") : "";
    const row = h("tr", { class: "cf-row" }, h("td", {}, e.name), h("td", {}, e.kind), h("td", {}, label), h("td", {}, act));
    if (viewerMatches) row.addEventListener("click", (ev) => { if (ev.target.tagName === "BUTTON") return; S.sel = new Set(e.atoms); draw(); renderSelection(); });
    tb.append(row);
  }
  out.append(h("table", { class: "list cf-table" }, h("thead", {}, h("tr", {}, h("th", {}, "Atom"), h("th", {}, "Type"), h("th", {}, "Label"), h("th", {}, ""))), tb));
}

async function cfMirror() {
  if (!needModel()) return;
  const m = await api("/api/conformers/mirror", structure());
  setModel(m); draw(true);
  if (CF.stereo && CF.source === "viewer") await cfCheckStereo().catch(() => {});
  toast("Mirror image loaded (Ctrl+Z goes back)");
}

async function cfInvert(atom) {
  const m = await api("/api/conformers/invert", { structure: structure(), charge: +CF.charge || 0, atom });
  const rep = m.stereo; delete m.stereo;
  setModel(m); draw();
  CF.stereo = { ...CF.stereo, ...rep }; CF.stereoModel = S.model;
  CF.labels = { model: S.model, elements: rep.elements };
  cfRenderStereo(); draw();
  toast(`Inverted ${S.model.symbols[atom]}${atom + 1}: now ${rep.descriptor || "no labels"}`);
}

async function cfIsomers() {
  const src = cfSource();
  const r = await api("/api/conformers/isomers", { ...src, every: CF.isoEvery });
  CF.isomers = r;
  cfRenderIsomers();
}

function cfRenderIsomers() {
  const out = $("#cf-isomers");
  if (!out) return;
  out.innerHTML = "";
  const r = CF.isomers;
  if (!r) return;
  if (r.isomers.length === 1 && r.isomers[0].relation === "same") {
    out.append(h("div", { class: "small muted" }, "Only the loaded isomer: tick “All, not only unset” to see the others."));
  }
  const e0 = Math.min(...r.isomers.map((x) => x.energy));
  const tb = h("tbody");
  r.isomers.forEach((x, k) => {
    tb.append(h("tr", {},
      h("td", {}, String(k + 1)), h("td", { title: x.smiles }, x.descriptor),
      h("td", {}, h("span", { class: `cf-rel ${x.relation.split(" ")[0]}` }, x.relation)),
      h("td", {}, x.chiral ? "chiral" : "achiral"),
      h("td", { title: "Single MMFF94 minimum; run a conformer search to compare isomers properly" }, cfFmt(cfE(x.energy - e0), 1)),
      h("td", {}, h("button", { class: "btn small", onclick: () => { setModel(x.model); draw(true); CF.source = "viewer"; cfCheckStereo().catch(() => {}); renderConformers(); } }, "Load"))));
  });
  out.append(h("table", { class: "list cf-table" }, h("thead", {}, h("tr", {}, h("th", {}, "#"), h("th", {}, "Configuration"), h("th", {}, "To the loaded one"), h("th", {}, ""), h("th", {}, `ΔE (${cfU()})`), h("th", {}, ""))), tb));
  if (r.truncated) out.append(h("div", { class: "small cf-warn" }, "Only the first 32 are listed."));
}

async function cfBuild() {
  if (!CF.smiles.trim()) { toast("Type a SMILES first", "warn"); return; }
  const m = await api("/api/conformers/build", cfSource());
  setModel(m); draw(true);
  CF.source = "viewer";
  renderConformers();
  await cfCheckStereo().catch(() => {});
}

// ------------------------------------------------------------------ search
async function cfSearch() {
  const src = cfSource();
  const o = { ...CF.opts };
  if (o.n_conf === "" || o.n_conf == null) delete o.n_conf;
  const r = await api("/api/conformers/search", { ...src, ...o });
  CF.res = r;
  CF.temperature = r.temperature;
  CF.qm = {};
  CF.scan = null;
  CF.sort = { key: "rel", dir: 1 };
  cfPopulations();
  CF.ticked = new Set(cfDefaultPick());
  CF.model = null;
  cfShow(r.conformers[0].id);
  cfRenderEnsemble(); cfRenderScan(); cfRenderQm(); cfRenderCd().catch(() => {});
  const n = r.conformers.length, g = r.groups.length;
  toast(`${n} conformer${n === 1 ? "" : "s"}${g > 1 ? ` in ${g} stereoisomers` : ""}`);
}

// Boltzmann populations inside each stereoisomer, from FF energies (and QM, when read)
function cfPopulations() {
  const T = Math.max(+CF.temperature || 298.15, 1e-6);
  const byIso = {};
  for (const c of CF.res.conformers) (byIso[c.isomer] = byIso[c.isomer] || []).push(c);
  for (const list of Object.values(byIso)) {
    const e0 = Math.min(...list.map((c) => c.rel));
    const w = list.map((c) => Math.exp(-(c.rel - e0) / (CF_R * T)));
    const s = w.reduce((a, b) => a + b, 0);
    list.forEach((c, k) => { c.population = w[k] / s; });
    // QM: use the Gibbs energy when every conformer of this isomer has one
    const have = list.filter((c) => CF.qm[c.id] && !CF.qm[c.id].error && CF.qm[c.id].energy != null);
    list.forEach((c) => { c.qrel = null; c.qpop = null; });
    if (have.length) {
      const useG = have.every((c) => CF.qm[c.id].gibbs != null);
      const val = (c) => (useG ? CF.qm[c.id].gibbs : CF.qm[c.id].energy) * CF_HARTREE;
      const q0 = Math.min(...have.map(val));
      const qw = have.map((c) => Math.exp(-(val(c) - q0) / (CF_R * T)));
      const qs = qw.reduce((a, b) => a + b, 0);
      have.forEach((c, k) => { c.qrel = val(c) - q0; c.qpop = qw[k] / qs; c.qkind = useG ? "ΔG" : "ΔE"; });
    }
  }
}

// conformers that make up 95% of each isomer's population (at least one, at most 10)
function cfDefaultPick() {
  const out = [];
  for (const g of CF.res.groups) {
    const list = CF.res.conformers.filter((c) => c.isomer === g.index).sort((a, b) => b.population - a.population);
    let sum = 0;
    for (const c of list) { if (sum >= 0.95 || out.length >= 10 * (g.index + 1)) break; out.push(c.id); sum += c.population; }
  }
  return out;
}

function cfShow(id) {
  const c = CF.res.conformers.find((x) => x.id === id);
  if (!c) return;
  const g = cfGroup(c.isomer);
  const m = { ...CF.res.template, positions: c.positions, name: `${CF.res.name} ${c.id}${g.letter ? ` (${g.descriptor})` : ""}` };
  const first = !cfActive();
  CF.current = id;
  CF.model = m;
  if (first) setModel(m); else setModel(m, { record: false });
  // stereo labels follow the conformer shown
  CF.labels = { model: m, elements: g.elements };
  draw();
  $$("#cf-ensemble tr.cf-row").forEach((tr) => tr.classList.toggle("sel", tr.dataset.id === id));
}

function cfStep(d) {
  const list = cfSorted();
  if (!list.length) return;
  const k = list.findIndex((c) => c.id === CF.current);
  cfShow(list[(k + d + list.length) % list.length].id);
}

function cfSorted() {
  const { key, dir } = CF.sort;
  const v = (c) => (key === "id" ? c.id : key === "qrel" ? (c.qrel ?? Infinity) : c[key]);
  return [...CF.res.conformers].sort((a, b) => (a.isomer - b.isomer) || (v(a) > v(b) ? dir : v(a) < v(b) ? -dir : 0));
}

function cfRenderEnsemble() {
  const out = $("#cf-ensemble");
  if (!out) return;
  out.innerHTML = "";
  const notes = $("#cf-notes");
  if (notes) notes.innerHTML = "";
  const r = CF.res;
  if (!r) return;
  if (notes) for (const n of r.notes) notes.append(h("div", { class: "small cf-warn" }, n));
  const hasQm = r.conformers.some((c) => c.qrel != null);
  const T = h("input", { type: "number", step: 5, min: 1, value: CF.temperature, style: "width:72px" });
  T.addEventListener("change", () => { CF.temperature = +T.value || 298.15; cfPopulations(); cfRenderEnsemble(); });
  const unit = sel("cf-unit", [["kcal", "kcal/mol"], ["kJ", "kJ/mol"]], CF.unit);
  unit.addEventListener("change", () => { CF.unit = unit.value; cfRenderEnsemble(); cfRenderIsomers(); cfRenderScan(); });
  const head = (key, label, title = "") => {
    const arrow = CF.sort.key === key ? (CF.sort.dir > 0 ? " ▲" : " ▼") : "";
    return h("th", { class: "cf-sort", title, onclick: () => { CF.sort = { key, dir: CF.sort.key === key ? -CF.sort.dir : 1 }; cfRenderEnsemble(); } }, label + arrow);
  };
  const allBox = h("input", { type: "checkbox", title: "Tick or untick all", checked: CF.ticked.size === r.conformers.length });
  allBox.addEventListener("change", () => { CF.ticked = allBox.checked ? new Set(r.conformers.map((c) => c.id)) : new Set(); cfRenderEnsemble(); cfRenderQm(); });
  const thead = h("thead", {}, h("tr", {}, h("th", {}, allBox), head("id", "Conformer"), head("rel", `ΔE`, `Force-field energy above the lowest conformer of the same stereoisomer (${cfU()})`),
    head("population", "Pop."), head("rmsd", "RMSD", "RMSD to the lowest conformer (Å)"),
    hasQm ? head("qrel", r.conformers.find((c) => c.qkind)?.qkind + " QM", `QM energy above the lowest (${cfU()})`) : null,
    hasQm ? h("th", {}, "Pop. QM") : null));
  const tb = h("tbody");
  let lastIso = null;
  const multi = r.groups.length > 1;
  for (const c of cfSorted()) {
    if (multi && c.isomer !== lastIso) {
      const g = cfGroup(c.isomer);
      lastIso = c.isomer;
      tb.append(h("tr", { class: "cf-iso" }, h("td", { colspan: hasQm ? 7 : 5 },
        h("b", {}, `Isomer ${g.letter}: ${g.descriptor}`), " ",
        h("span", { class: `cf-rel ${g.relation.split(" ")[0]}` }, g.relation), " ",
        h("span", { class: "muted" }, `${g.kept} conformers, lowest +${cfFmt(cfE(g.rel_isomer), 2)} ${cfU()}`))));
    }
    const box = h("input", { type: "checkbox", checked: CF.ticked.has(c.id) });
    box.addEventListener("change", () => { box.checked ? CF.ticked.add(c.id) : CF.ticked.delete(c.id); cfRenderQm(); });
    const bar = h("div", { class: "cf-bar" }, h("i", { style: `width:${Math.max(1, 100 * c.population).toFixed(1)}%` }), h("span", {}, `${(100 * c.population).toFixed(1)}%`));
    const qm = CF.qm[c.id];
    const tr = h("tr", { class: `cf-row ${c.id === CF.current ? "sel" : ""}`, "data-id": c.id },
      h("td", {}, box),
      h("td", {}, c.id, c.from_input ? h("span", { class: "cf-tag", title: "Your loaded structure minimises to this conformer" }, "yours") : null,
        c.converged ? null : h("span", { class: "cf-tag warn", title: "The force-field minimisation stopped before it converged" }, "!")),
      h("td", {}, cfFmt(cfE(c.rel), 2)), h("td", {}, bar), h("td", {}, cfFmt(c.rmsd, 2)),
      hasQm ? h("td", { title: qm ? `${qm.filename}${qm.ok ? "" : " (did not finish normally)"}${qm.imaginary ? `, ${qm.imaginary} imaginary frequencies` : ""}` : "no QM output read" },
        c.qrel != null ? cfFmt(cfE(c.qrel), 2) : "–", qm && (!qm.ok || qm.imaginary) ? h("span", { class: "cf-tag warn" }, "!") : null) : null,
      hasQm ? h("td", {}, c.qpop != null ? `${(100 * c.qpop).toFixed(1)}%` : "–") : null);
    tr.addEventListener("click", (ev) => { if (ev.target.tagName === "INPUT") return; cfShow(c.id); });
    tb.append(tr);
  }
  const g0 = r.groups[0];
  const summary = `${r.conformers.length} conformer${r.conformers.length === 1 ? "" : "s"} from ${r.groups.reduce((s, g) => s + g.embedded, 0)} tried, ${g0.force_field}` + (r.settings.method === "systematic" ? ", systematic grid" : ", ETKDG");
  out.append(sec("Conformers",
    h("div", { class: "small muted" }, summary),
    h("div", { class: "cf-tools" },
      h("button", { class: "btn small", title: "Previous", onclick: () => cfStep(-1) }, "◀"),
      h("button", { class: "btn small", title: "Next", onclick: () => cfStep(1) }, "▶"),
      h("label", { class: "cf-check" }, h("input", { type: "checkbox", checked: CF.overlay, onchange: (e) => { CF.overlay = e.target.checked; draw(); } }), "Overlay all"),
      h("span", { class: "cf-grow" }),
      h("span", { class: "small muted" }, "T (K) "), T, unit),
    h("div", { class: "cf-scroll" }, h("table", { class: "list cf-table cf-ens" }, thead, tb)),
    h("div", { class: "small muted", style: "margin-top:4px" }, `Populations are Boltzmann weights at ${CF.temperature} K inside each stereoisomer, from ${hasQm ? "the QM energies where read and " : ""}force-field energies. Click a row to see it; tick the ones to send on.`),
    h("div", { class: "btn-row" },
      btn("Tick 95% of population", () => { CF.ticked = new Set(cfDefaultPick()); cfRenderEnsemble(); cfRenderQm(); }),
      btn("Tick within 3 kcal/mol", () => { CF.ticked = new Set(r.conformers.filter((c) => c.rel <= 3).map((c) => c.id)); cfRenderEnsemble(); cfRenderQm(); }),
      btn("Untick all", () => { CF.ticked = new Set(); cfRenderEnsemble(); cfRenderQm(); })),
    h("div", { class: "btn-row" },
      h("span", { class: "small muted" }, "Save the ticked ones:"),
      btn("XYZ", () => cfExport("xyz")), btn("SDF", () => cfExport("sdf")), btn("CSV table", () => cfExport("csv")))));
}

function cfPayload(list) {
  return list.map((c) => {
    const g = cfGroup(c.isomer);
    return { id: c.id, positions: c.positions, energy: c.energy, rel: c.rel, population: c.population, isomer: g.letter ? `${g.letter} ${g.descriptor}` : g.descriptor };
  });
}
const cfTicked = () => cfSorted().filter((c) => CF.ticked.has(c.id));

async function cfExport(fmt) {
  const list = cfTicked();
  if (!list.length) { toast("Tick at least one conformer", "warn"); return; }
  const g = cfGroup(list[0].isomer);
  const r = await api("/api/conformers/export", { name: CF.res.name, symbols: CF.res.symbols, conformers: cfPayload(list), format: fmt, molblock: g.molblock });
  await saveFile(r.filename, r.content_b64);
}

// ------------------------------------------------------------------ torsion scan
function cfRenderScan() {
  const out = $("#cf-scan-sec");
  if (!out) return;
  out.innerHTML = "";
  if (!CF.res) return;
  const g = cfGroup(CF.res.conformers.find((c) => c.id === CF.current)?.isomer ?? 0) || CF.res.groups[0];
  const rot = g.rotors;
  if (!rot.length) {
    out.append(sec("Torsion scan", h("div", { class: "small muted" }, "No rotatable bonds between heavy atoms.")));
    return;
  }
  if (CF.scanBond >= rot.length) CF.scanBond = 0;
  const bondSel = sel("cf-scan-bond", rot.map((r, k) => [String(k), `${r.name}${r.amide ? " (amide)" : ""}`]), String(CF.scanBond));
  bondSel.addEventListener("change", () => { CF.scanBond = +bondSel.value; CF.scan = { atoms: rot[CF.scanBond].atoms }; draw(); });
  const step = sel("cf-scan-step", [["30", "30°"], ["15", "15°"], ["10", "10°"], ["5", "5°"]], String(CF.scanStep));
  step.addEventListener("change", () => { CF.scanStep = +step.value; });
  const relax = h("input", { type: "checkbox", checked: CF.scanRelax });
  relax.addEventListener("change", () => { CF.scanRelax = relax.checked; });
  const s = sec("Torsion scan",
    h("div", { class: "small muted" }, "Turns one bond of the conformer in the viewer in steps and gives the energy profile: the barrier to rotation and where the minima are."),
    field("Bond", bondSel), field("Step", step), field("Relax the rest", relax),
    h("div", { class: "btn-row" }, btn("Scan this bond", cfScan, true)),
    h("div", { id: "cf-scan-out" }));
  out.append(s);
  cfRenderScanResult();
}

async function cfScan() {
  if (!cfActive()) { toast("Click a conformer in the table first", "warn"); return; }
  const c = CF.res.conformers.find((x) => x.id === CF.current);
  const g = cfGroup(c.isomer);
  const rot = g.rotors[CF.scanBond];
  const r = await api("/api/conformers/scan", { molblock: g.molblock, positions: S.model.positions, atoms: rot.atoms, step: CF.scanStep, ff: CF.opts.ff, relax: CF.scanRelax });
  r.name = rot.name;
  r.from = CF.current;
  CF.scan = r;
  cfRenderScanResult();
  draw();
}

function cfRenderScanResult() {
  const out = $("#cf-scan-out");
  if (!out) return;
  out.innerHTML = "";
  const r = CF.scan;
  if (!r || !r.points) return;
  const W = 300, H = 150, L = 40, B = 28, Tp = 8, Rp = 8;
  const pts = r.points;
  const ys = pts.map((p) => cfE(p.rel));
  const ymax = Math.max(1, ...ys) * 1.08;
  const X = (a) => L + ((a + 180) / 360) * (W - L - Rp);
  const Y = (e) => H - B - (e / ymax) * (H - B - Tp);
  const g = svg("svg", { viewBox: `0 0 ${W} ${H}`, width: "100%", class: "cf-chart" });
  for (const a of [-180, -90, 0, 90, 180]) {
    g.append(svg("line", { x1: X(a), x2: X(a), y1: Tp, y2: H - B, class: "grid" }));
    g.append(svg("text", { x: X(a), y: H - B + 13, "text-anchor": "middle" }, String(a)));
  }
  for (const t of ticks(0, ymax, 4)) {
    if (t > ymax) continue;
    g.append(svg("line", { x1: L, x2: W - Rp, y1: Y(t), y2: Y(t), class: "grid" }));
    g.append(svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, String(+t.toFixed(1))));
  }
  g.append(svg("text", { x: (L + W) / 2, y: H - 2, "text-anchor": "middle" }, `${r.name} dihedral (°)`));
  g.append(svg("text", { x: 10, y: (H - B) / 2, transform: `rotate(-90 10 ${(H - B) / 2})`, "text-anchor": "middle" }, `ΔE (${cfU()})`));
  const sorted = [...pts].sort((a, b) => a.angle - b.angle);
  // close the curve over ±180
  const ext = [{ ...sorted[sorted.length - 1], angle: sorted[sorted.length - 1].angle - 360 }, ...sorted, { ...sorted[0], angle: sorted[0].angle + 360 }].filter((p) => p.angle >= -200 && p.angle <= 200);
  const path = ext.map((p, k) => `${k ? "L" : "M"}${X(Math.max(-180, Math.min(180, p.angle))).toFixed(1)},${Y(cfE(p.rel)).toFixed(1)}`).join(" ");
  g.append(svg("path", { d: path, class: "line" }));
  for (const p of sorted) {
    const dot = svg("circle", { cx: X(p.angle), cy: Y(cfE(p.rel)), r: 3.2, class: "pt" });
    dot.append(svg("title", {}, `${p.angle.toFixed(0)}°: ${cfFmt(cfE(p.rel), 2)} ${cfU()} (click to view)`));
    dot.addEventListener("click", () => { setModel({ ...CF.res.template, positions: p.positions, name: `${CF.res.name} ${r.name} ${p.angle.toFixed(0)}°` }, { record: false }); CF.model = S.model; draw(); });
    g.append(dot);
  }
  out.append(g, kvTable([["Lowest at", `${r.minimum.toFixed(0)}°`], ["Highest barrier", `${cfFmt(cfE(r.barrier), 2)} ${cfU()}`], ["Force field", `${r.force_field}${r.relaxed ? ", rest relaxed" : ", rigid"}`]]));
}

// ------------------------------------------------------------------ QM
function cfRenderQm() {
  const out = $("#cf-qm-sec");
  if (!out) return;
  out.innerHTML = "";
  if (!CF.res) return;
  const j = CF.job;
  const defaults = { orca: ["PBE0", "def2-SVP"], gaussian: ["PBE1PBE", "def2SVP"] };
  if (!j.method) [j.method, j.basis] = defaults[j.program];
  const prog = h("div", { class: "cf-seg" }, ...[["orca", "ORCA"], ["gaussian", "Gaussian"]].map(([k, l]) =>
    h("button", { class: j.program === k ? "on" : "", onclick: () => { j.program = k; [j.method, j.basis] = defaults[k]; cfRenderQm(); } }, l)));
  const bind = (key, input) => {
    if (input.type === "checkbox") { input.checked = !!j[key]; input.addEventListener("change", () => { j[key] = input.checked; }); }
    else { input.value = j[key] ?? ""; input.addEventListener("input", () => { j[key] = input.value; }); }
    return input;
  };
  const methods = j.program === "orca" ? ["PBE0", "B3LYP", "r2SCAN-3c", "wB97X-D3", "TPSSh"] : ["PBE1PBE", "B3LYP", "wB97XD", "M062X", "CAM-B3LYP"];
  const bases = j.program === "orca" ? ["def2-SVP", "def2-TZVP", "ma-def2-SVP"] : ["def2SVP", "def2TZVP", "6-31G(d)", "6-311+G(d,p)"];
  const n = CF.ticked.size;
  const chg = CF.res.charge ?? 0, mult = CF.res.multiplicity ?? 1;
  out.append(sec("Optimise with ORCA or Gaussian",
    h("div", { class: "small muted" }, "Writes one input per ticked conformer, a script that runs them all, and the ensemble table. Then read the outputs back here to rank the conformers by the QM energy."),
    prog,
    h("datalist", { id: "cf-methods" }, ...methods.map((x) => h("option", { value: x }))),
    h("datalist", { id: "cf-bases" }, ...bases.map((x) => h("option", { value: x }))),
    field("Method", bind("method", h("input", { list: "cf-methods" }))),
    field("Basis set", bind("basis", h("input", { list: "cf-bases" }))),
    field("Solvent", bind("solvent", h("input", { placeholder: j.program === "orca" ? "none, e.g. water (CPCM)" : "none, e.g. water (SMD)" }))),
    field("Optimise geometry", bind("opt", h("input", { type: "checkbox" }))),
    field("Frequencies (for ΔG)", bind("freq", h("input", { type: "checkbox" }))),
    h("div", { class: "cf-sub" }, "Chirality: circular dichroism and optical rotation"),
    field("ECD (TD-DFT)", bind("ecd", h("input", { type: "checkbox", title: "Electronic circular dichroism: a TD-DFT step on the optimised geometry" }))),
    field("Excited states", bind("nstates", h("input", { type: "number", min: 5, step: 5 }))),
    field("ECD functional", bind("ecd_method", h("input", { list: "cf-ecd-methods" }))),
    h("datalist", { id: "cf-ecd-methods" }, ...["CAM-B3LYP", "wB97X-D3", "PBE0", "B3LYP"].map((x) => h("option", { value: j.program === "gaussian" ? x.replace("wB97X-D3", "wB97XD") : x }))),
    field("VCD", bind("vcd", h("input", { type: "checkbox", title: "Vibrational circular dichroism, from the frequency job" }))),
    j.program === "gaussian" ? field("[α]D (589 nm)", bind("optrot", h("input", { type: "checkbox", title: "Specific rotation at the sodium D line (Polar=OptRot)" }))) : null,
    field("CPU cores", bind("nprocs", h("input", { type: "number", min: 1 }))),
    h("div", { class: "small muted" }, `Charge ${chg}, multiplicity ${mult}${j.method.toLowerCase().endsWith("-3c") ? ". Composite -3c methods bring their own basis set and dispersion." : "; D3(BJ) dispersion is added."}`),
    h("div", { class: "btn-row" },
      h("button", { class: "btn small primary", disabled: n === 0, onclick: () => cfSaveQm().catch(() => {}) }, n ? `Save ${n} job${n === 1 ? "" : "s"}…` : "Tick conformers first"),
      btn("Read QM results…", cfReadQm)),
    h("div", { id: "cf-qm-out" })));
}

async function cfSaveQm() {
  const list = cfTicked();
  const j = CF.job;
  const options = { method: j.method, basis: j.basis, solvent: j.solvent.trim(), opt: j.opt, freq: j.freq, nprocs: +j.nprocs || 4, charge: CF.res.charge ?? 0, multiplicity: CF.res.multiplicity ?? 1,
    ecd: j.ecd, nstates: +j.nstates || 30, ecd_method: j.ecd_method, vcd: j.vcd, optrot: j.program === "gaussian" && j.optrot };
  if (j.program === "orca" && /-3c$/i.test(j.method)) options.basis = "";
  const r = await api("/api/conformers/qm", { name: CF.res.name, symbols: CF.res.symbols, conformers: cfPayload(list), program: j.program, options });
  await saveZip(r, `${list.length} ${j.program === "orca" ? "ORCA" : "Gaussian"} jobs saved`);
}

async function cfReadQm() {
  const files = await pickFiles({ multiple: true, accept: ".out,.log,.txt,.dat,.csv" });
  if (!files.length) return;
  const fd = new FormData();
  for (const f of files) fd.append("files", f);
  const r = await api("/api/conformers/qm-read", fd);
  let matched = 0;
  const errs = [];
  for (const x of r.results) {
    if (x.error) { errs.push(`${x.filename}: ${x.error}`); continue; }
    if (x.id && CF.res.conformers.some((c) => c.id === x.id)) { CF.qm[x.id] = x; matched++; }
    else errs.push(`${x.filename}: no conformer of this search has that name`);
  }
  cfPopulations();
  if (matched) CF.sort = { key: "qrel", dir: 1 };
  cfRenderEnsemble();
  const out = $("#cf-qm-out");
  if (out) {
    out.innerHTML = "";
    out.append(h("div", { class: `small ${matched ? "cf-ok" : "cf-warn"}` }, `${matched} of ${r.results.length} output${r.results.length === 1 ? "" : "s"} matched to conformers.`));
    for (const e of errs) out.append(h("div", { class: "small cf-warn" }, e));
  }
  CF.cdAlone = null;
  CF.cd.isomer = null;
  await cfRenderCd();
}

// ------------------------------------------------------------------ circular dichroism
// the enantiomer's labels: R and S swap; E/Z and pseudo-asymmetric r/s stay
const cfMirrorLabel = (d) => d.replace(/\b([RS])\b/g, (m) => (m === "R" ? "S" : "R"));
// the conformers the panel draws: those of the search, or outputs opened on their own
const cfCdSet = () => CF.cdAlone || CF.res;
const cfCdQm = (id) => (CF.cdAlone ? CF.cdAlone.qm : CF.qm)[id];
const cfCdGroup = (i) => cfCdSet().groups.find((g) => g.index === i);
// names of the two curves: the calculated stereoisomer and its mirror image
const cfCdNames = (desc) => (CF.cdAlone ? ["calculated", "other enantiomer"] : [desc, cfMirrorLabel(desc)]);
const cfCdKinds = () => {
  const k = new Set();
  if (!cfCdSet()) return k;
  for (const q of Object.values(CF.cdAlone ? CF.cdAlone.qm : CF.qm)) for (const x of Object.keys(q.chiro || {})) k.add(x);
  return k;
};

// conformers of one stereoisomer with this property, weighted by QM populations
// when every one of them has a QM energy, otherwise by the force-field ones
function cfCdItems(kind, iso) {
  const list = cfCdSet().conformers.filter((c) => c.isomer === iso && cfCdQm(c.id)?.chiro?.[kind]);
  const useQm = list.length && list.every((c) => c.qpop != null);
  const items = list.map((c) => {
    const ch = cfCdQm(c.id).chiro[kind];
    return { id: c.id, weight: useQm ? c.qpop : c.population, data: kind === "ecd" ? ch.transitions : kind === "vcd" ? ch.modes : ch };
  });
  return { items, useQm };
}

async function cfRenderCd() {
  const out = $("#cf-cd-sec");
  if (!out) return;
  out.innerHTML = "";
  const kinds = cfCdKinds();
  const open = btn(CF.cdAlone || !kinds.size ? "Open ECD / VCD outputs…" : "Open other outputs…", () => cfOpenCd().catch(() => {}), !kinds.size);
  if (!kinds.size) {
    out.append(sec("Circular dichroism (ECD and VCD)",
      h("div", { class: "small muted" }, "Open finished ORCA or Gaussian outputs with excited states (TD-DFT) or VCD, or a plain table of energy (eV or nm), rotatory strength R and oscillator strength f. Several conformers of one molecule are averaged by their QM energies (Gibbs free energies when every output has them)."),
      h("div", { class: "small muted" }, "No outputs yet? Find conformers above, then tick ECD or VCD under Optimise with ORCA or Gaussian to write the jobs."),
      h("div", { class: "btn-row" }, open)));
    return;
  }
  const d = CF.cd;
  if (!kinds.has(d.kind) && (kinds.has("ecd") || kinds.has("vcd"))) d.kind = kinds.has("ecd") ? "ecd" : "vcd";
  const isos = [...new Set(cfCdSet().conformers.filter((c) => cfCdQm(c.id)?.chiro).map((c) => c.isomer))];
  if (d.isomer == null || !isos.includes(d.isomer)) d.isomer = isos[0];
  const g = cfCdGroup(d.isomer);
  const seg = h("div", { class: "cf-seg" }, ...[["ecd", "ECD"], ["vcd", "VCD"]].filter(([k]) => kinds.has(k)).map(([k, l]) =>
    h("button", { class: d.kind === k ? "on" : "", onclick: () => { d.kind = k; d.xmin = d.xmax = ""; cfRenderCd(); } }, l)));
  const ctl = [];
  const numIn = (key, step, title) => {
    const i = h("input", { type: "number", step, value: d[key], title, style: "width:64px" });
    i.addEventListener("change", () => { d[key] = i.value === "" ? "" : +i.value; cfDrawCd(); });
    return i;
  };
  if (d.kind === "ecd") ctl.push(h("span", { class: "small muted" }, "σ (eV)"), numIn("sigma", 0.05, "Gaussian half-width at 1/e; 0.2–0.4 eV is usual"), h("span", { class: "small muted" }, "shift (eV)"), numIn("shift", 0.05, "Shift every band, e.g. to line up with the experimental maximum"));
  if (d.kind === "vcd") ctl.push(h("span", { class: "small muted" }, "γ (cm⁻¹)"), numIn("gamma", 1, "Lorentzian half-width at half height; 4–8 cm⁻¹ is usual"), h("span", { class: "small muted" }, "scale"), numIn("scale", 0.005, "Frequency scale factor (about 0.97–0.98 for B3LYP)"));
  const range = [h("span", { class: "small muted" }, d.kind === "ecd" ? "nm" : "cm⁻¹"), numIn("xmin", 10, "From"), h("span", { class: "small muted" }, "–"), numIn("xmax", 10, "To")];
  const check = (key, label) => h("label", { class: "cf-check" }, h("input", { type: "checkbox", checked: d[key], onchange: (e) => { d[key] = e.target.checked; cfDrawCd(); } }), label);
  const isoSel = isos.length > 1 ? (() => {
    const s = sel("cf-cd-iso", isos.map((i) => [String(i), `Isomer ${cfCdGroup(i).letter}: ${cfCdGroup(i).descriptor}`]), String(d.isomer));
    s.addEventListener("change", () => { d.isomer = +s.value; cfRenderCd(); });
    return field("Stereoisomer", s);
  })() : null;
  const desc = g.descriptor === "no stereo labels" ? "this isomer" : g.descriptor;
  const alone = CF.cdAlone ? h("div", { class: "small" }, `${CF.cdAlone.name}: ${CF.cdAlone.conformers.length} output${CF.cdAlone.conformers.length === 1 ? "" : "s"} opened on their own.`) : null;
  out.append(sec("Circular dichroism (ECD and VCD)",
    h("div", { class: "small muted" }, "The Boltzmann-averaged spectrum of the conformers, and the mirror image: the other enantiomer has the same spectrum with every band's sign flipped. Compare the sign pattern with the experimental spectrum to assign the absolute configuration."),
    alone,
    h("div", { class: "btn-row" }, open, CF.cdAlone ? btn("Close", () => { CF.cdAlone = null; CF.cd.isomer = null; cfRenderCd(); }) : null),
    seg, isoSel,
    h("div", { class: "cf-tools" }, ...ctl), h("div", { class: "cf-tools" }, ...range),
    h("div", { class: "cf-tools" }, check("perConf", "Each conformer"), check("sticks", "Bands"), d.kind === "ecd" ? check("uv", "UV") : null,
      h("span", { class: "cf-grow" }), btn("Experimental…", cfLoadExp)),
    h("div", { id: "cf-cd-plot" }),
    h("div", { id: "cf-cd-info" }),
    h("div", { class: "btn-row" }, btn("Save spectrum (CSV)", cfSaveCd), btn("Save picture (SVG)", cfSaveCdSvg))));
  cfRenderOptRot(desc);
  await cfDrawCd();
}

function cfRenderOptRot(desc) {
  const info = $("#cf-cd-info");
  if (!info) return;
  const { items, useQm } = cfCdItems("optrot", CF.cd.isomer);
  if (!items.length) return;
  const wsum = items.reduce((s, it) => s + it.weight, 0) || 1;
  const byWl = {};
  for (const it of items) for (const r of it.data) (byWl[r.wavelength.toFixed(1)] = byWl[r.wavelength.toFixed(1)] || []).push(it.weight * r.alpha / wsum);
  const rows = Object.entries(byWl).map(([wl, v]) => {
    const a = v.reduce((s, x) => s + x, 0);
    const [me, other] = cfCdNames(desc);
    return [`[α] at ${wl} nm`, `${me}: ${a >= 0 ? "+" : "−"}${Math.abs(a).toFixed(1)}°   ·   ${other}: ${a >= 0 ? "−" : "+"}${Math.abs(a).toFixed(1)}°`];
  });
  info.append(kvTable(rows), h("div", { class: "small muted" }, `Specific rotation in deg dm⁻¹ (g/mL)⁻¹, Boltzmann-averaged over ${items.length} conformer${items.length === 1 ? "" : "s"} (${useQm ? "QM" : "force-field"} populations).`));
}

async function cfDrawCd() {
  const plot = $("#cf-cd-plot");
  if (!plot) return;
  const d = CF.cd;
  const { items, useQm } = cfCdItems(d.kind, d.isomer);
  plot.innerHTML = "";
  if (!items.length) { plot.append(h("div", { class: "small muted" }, `No ${d.kind.toUpperCase()} data was read for this stereoisomer.`)); return; }
  const r = await api("/api/conformers/spectrum", { kind: d.kind, items, sigma: +d.sigma || 0.3, shift: +d.shift || 0, gamma: +d.gamma || 6, scale: +d.scale || 1,
    xmin: d.xmin === "" ? null : +d.xmin, xmax: d.xmax === "" ? null : +d.xmax });
  CF.cdData = r;
  const g = cfCdGroup(d.isomer);
  const desc = g.descriptor === "no stereo labels" ? "this isomer" : g.descriptor;
  const W = 330, H = 220, L = 46, B = 30, T = 10, R = 10;
  const xs = r.x, x0 = xs[0], x1 = xs[xs.length - 1];
  const vcd = d.kind === "vcd";
  // VCD: wavenumber falls from left to right, as spectra are usually drawn
  const X = (x) => L + (vcd ? (x1 - x) : (x - x0)) / (x1 - x0) * (W - L - R);
  let ymax = Math.max(1e-9, ...r.average.map(Math.abs));
  if (d.perConf) for (const c of r.conformers) ymax = Math.max(ymax, ...c.y.map((v) => Math.abs(v * c.weight)));
  ymax *= 1.1;
  const Y = (v) => T + (H - B - T) / 2 * (1 - v / ymax);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, width: "100%", class: "cf-chart cf-cd" });
  for (const t of ticks(x0, x1, 5)) {
    s.append(svg("line", { x1: X(t), x2: X(t), y1: T, y2: H - B, class: "grid" }));
    s.append(svg("text", { x: X(t), y: H - B + 12, "text-anchor": "middle" }, String(Math.round(t))));
  }
  for (const t of ticks(-ymax, ymax, 4)) {
    s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), class: t === 0 ? "zero" : "grid" }));
    s.append(svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, String(+t.toPrecision(3))));
  }
  s.append(svg("text", { x: (L + W - R) / 2, y: H - 3, "text-anchor": "middle" }, vcd ? "wavenumber (cm⁻¹)" : "wavelength (nm)"));
  s.append(svg("text", { x: 10, y: (H - B) / 2, transform: `rotate(-90 10 ${(H - B) / 2})`, "text-anchor": "middle" }, "Δε (L mol⁻¹ cm⁻¹)"));
  const path = (ys, cls) => s.append(svg("path", { d: ys.map((v, k) => `${k ? "L" : "M"}${X(xs[k]).toFixed(1)},${Y(v).toFixed(1)}`).join(" "), class: cls }));
  if (d.uv && r.uv) {
    const umax = Math.max(1e-9, ...r.uv);
    path(r.uv.map((v) => (v / umax) * ymax * 0.9), "uv");
  }
  if (d.sticks) {
    const smax = Math.max(1e-9, ...r.sticks.map((k) => Math.abs(k.R)));
    for (const k of r.sticks) s.append(svg("line", { x1: X(k.x), x2: X(k.x), y1: Y(0), y2: Y((k.R / smax) * ymax * 0.35), class: "stick" }));
  }
  if (d.perConf) for (const c of r.conformers) path(c.y.map((v) => v * c.weight), "conf");
  if (d.exp && d.exp.kind === d.kind) {
    const pts = d.exp.points.filter(([x]) => x >= Math.min(x0, x1) && x <= Math.max(x0, x1));
    const emax = Math.max(1e-9, ...pts.map(([, y]) => Math.abs(y)));
    if (pts.length) s.append(svg("path", { d: pts.map(([x, y], k) => `${k ? "L" : "M"}${X(x).toFixed(1)},${Y((y / emax) * ymax / 1.1).toFixed(1)}`).join(" "), class: "exp" }));
  }
  path(r.mirror, "mirror");
  path(r.average, "line");
  plot.append(s);
  const legend = h("div", { class: "cf-legend" },
    h("span", {}, h("i", { class: "l-avg" }), cfCdNames(desc)[0]),
    h("span", {}, h("i", { class: "l-mir" }), `${cfCdNames(desc)[1]} (mirror image)`),
    d.exp && d.exp.kind === d.kind ? h("span", {}, h("i", { class: "l-exp" }), `experiment (scaled): ${d.exp.name}`) : null);
  plot.append(legend);
  // the strongest bands of the average, with their sign
  const peaks = [];
  for (let k = 1; k < r.average.length - 1; k++) {
    const a = r.average;
    if (Math.abs(a[k]) > 0.08 * ymax && Math.abs(a[k]) >= Math.abs(a[k - 1]) && Math.abs(a[k]) >= Math.abs(a[k + 1]) && Math.sign(a[k]) === Math.sign(a[k - 1])) peaks.push([xs[k], a[k]]);
  }
  peaks.sort((p, q) => Math.abs(q[1]) - Math.abs(p[1]));
  const top = peaks.slice(0, 4).sort((p, q) => (vcd ? q[0] - p[0] : p[0] - q[0]));
  plot.append(h("div", { class: "small", style: "margin-top:4px" },
    h("span", { class: "muted" }, vcd ? "Bands: " : "Cotton effects: "),
    ...top.map(([x, y]) => h("span", { class: `cf-cotton ${y > 0 ? "pos" : "neg"}` }, `${y > 0 ? "+" : "−"} ${Math.round(x)}${vcd ? "" : " nm"}`))),
    h("div", { class: "small muted" }, `${items.length} conformer${items.length === 1 ? "" : "s"}, ${CF.cdAlone ? CF.cdAlone.weighting : `${useQm ? "QM" : "force-field"} Boltzmann weights at ${CF.temperature} K`}: ` + r.conformers.map((c) => `${c.id} ${(100 * c.weight).toFixed(0)}%`).join(", ")));
}

// ECD/VCD outputs without a search: matched to the search's conformers when
// their names fit (conf_01.out ...), otherwise drawn as an ensemble of their own
async function cfOpenCd() {
  const files = await pickFiles({ multiple: true, accept: ".out,.log,.txt,.dat,.csv" });
  if (!files.length) return;
  const fd = new FormData();
  for (const f of files) fd.append("files", f);
  const r = await api("/api/conformers/qm-read", fd);
  const errs = r.results.filter((x) => x.error).map((x) => `${x.filename}: ${x.error}`);
  const good = r.results.filter((x) => !x.error);
  if (CF.res && good.some((x) => x.id && CF.res.conformers.some((c) => c.id === x.id))) {
    for (const x of good) if (x.id && CF.res.conformers.some((c) => c.id === x.id)) CF.qm[x.id] = x;
    CF.cdAlone = null;
    cfPopulations(); cfRenderEnsemble();
  } else {
    const rows = good.filter((x) => x.chiro);
    for (const x of good) if (!x.chiro) errs.push(`${x.filename}: no ECD, VCD or optical rotation in this file`);
    if (!rows.length) { toast(errs[0] || "No ECD or VCD found", "warn"); return; }
    // weights: Gibbs energies when every file has one, else electronic energies, else equal
    const key = rows.every((x) => x.gibbs != null) ? "gibbs" : rows.every((x) => x.energy != null) ? "energy" : null;
    const T = CF.temperature || 298.15;
    let w = rows.map(() => 1);
    if (key && rows.length > 1) {
      const e = rows.map((x) => x[key] * CF_HARTREE), e0 = Math.min(...e);
      w = e.map((v) => Math.exp(-(v - e0) / (CF_R * T)));
    }
    const sum = w.reduce((a, b) => a + b, 0);
    const qm = {}, used = new Set();
    const conformers = rows.map((x, k) => {
      let id = x.id || x.stem || `output_${k + 1}`;
      while (used.has(id)) id += "'";
      used.add(id); qm[id] = x;
      return { id, isomer: 0, population: w[k] / sum, qpop: w[k] / sum };
    });
    // the name the files share: "menthol_conf_01", "menthol_conf_02" -> "menthol"
    let stem = rows[0].stem;
    for (const x of rows) while (!x.stem.startsWith(stem)) stem = stem.slice(0, -1);
    stem = stem.replace(/[_\-\s.]*(conf_?[A-Za-z]?\d*)?$/i, "") || "molecule";
    CF.cdAlone = { name: rows.length === 1 ? rows[0].stem : stem, conformers, qm,
      groups: [{ index: 0, letter: "", descriptor: "no stereo labels" }],
      weighting: rows.length === 1 ? "one output" : key ? `Boltzmann weights from the ${key === "gibbs" ? "Gibbs" : "electronic"} energies at ${T} K` : "equal weights (not every file has an energy)" };
  }
  for (const e of errs) toast(e, "warn");
  CF.cd.isomer = null;
  await cfRenderCd();
}

async function cfLoadExp() {
  const [f] = await pickFiles({ accept: ".csv,.txt,.dat" });
  if (!f) return;
  const text = await f.text();
  const points = [];
  for (const line of text.split(/\r?\n/)) {
    const n = line.split(/[\s,;]+/).map(Number).filter((x) => !Number.isNaN(x));
    if (n.length >= 2 && line.trim() && !/^[#a-z]/i.test(line.trim())) points.push([n[0], n[1]]);
  }
  if (points.length < 3) { toast("Need two columns: wavelength (nm) or wavenumber (cm⁻¹), and Δε or mdeg", "warn"); return; }
  CF.cd.exp = { name: f.name, kind: CF.cd.kind, points };
  await cfRenderCd();
}

async function cfSaveCd() {
  const r = CF.cdData;
  if (!r) return;
  const g = cfCdGroup(CF.cd.isomer);
  const head = [CF.cd.kind === "ecd" ? "wavelength_nm" : "wavenumber_cm-1", `de_${g.descriptor.replace(/\W+/g, "")}`, `de_mirror`, ...r.conformers.map((c) => `de_${c.id}_x${c.weight.toFixed(3)}`)];
  const lines = [head.join(",")];
  r.x.forEach((x, k) => lines.push([x, r.average[k], r.mirror[k], ...r.conformers.map((c) => c.y[k])].join(",")));
  const b64 = btoa(unescape(encodeURIComponent(lines.join("\n") + "\n")));
  await saveFile(`${(cfCdSet().name || "molecule").replace(/\W+/g, "_")}_${CF.cd.kind}.csv`, b64);
}

async function cfSaveCdSvg() {
  const el = $("#cf-cd-plot svg");
  if (!el) return;
  const c = el.cloneNode(true);
  c.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  c.setAttribute("width", "660"); c.setAttribute("height", "440");
  const style = "<style>text{font:9.5px Arial;fill:#333}.grid{stroke:#ddd}.zero{stroke:#888}.line{fill:none;stroke:#1f7a6d;stroke-width:1.8}.mirror{fill:none;stroke:#c77a12;stroke-width:1.5;stroke-dasharray:5 3}.conf{fill:none;stroke:#999;stroke-width:.7}.stick{stroke:#555;stroke-width:1}.uv{fill:none;stroke:#6c8ebf;stroke-width:1}.exp{fill:none;stroke:#000;stroke-width:1.2}</style>";
  const text = c.outerHTML.replace(/^<svg([^>]*)>/, `<svg$1>${style}`);
  await saveFile(`${(cfCdSet().name || "molecule").replace(/\W+/g, "_")}_${CF.cd.kind}.svg`, btoa(unescape(encodeURIComponent(text))));
}

// ------------------------------------------------------------------ start
// deferred script: runs after the page and studio.js are parsed, before DOMContentLoaded
window.addEventListener("DOMContentLoaded", () => {
  buildConformersTab();
  // keep the source line up to date when another structure is loaded
  const base = render;
  render = function (...a) { base(...a); cfRenderSource(); };
});
