/* Reticore Studio: the Orbitals tab.
 *
 * Frontier orbitals (HOMO, LUMO, HOMO-n, LUMO+n) side by side with two-colour
 * lobes, electrostatic potential mapped on the density surface, Bader charges
 * on the atoms and charge-density differences, with PNG/SVG export for papers.
 * The tab button and panel are added from here, and the pictures are drawn in a
 * stage laid over the 3D view. Loaded after studio.js and uses its helpers
 * ($, $$, h, api, toast, fmt, field, saveFile, S).
 */
"use strict";

const O = {
  caps: null,
  vols: [],                 // orbital-like grids from /api/volumes/open
  vd: new WeakMap(),        // grid -> $3Dmol.VolumeData (parsed once)
  view: null,               // "orbitals" | "esp" | "bader" | "diff" | null (stage hidden)
  layout: "pair", left: 0, right: 1,
  iso: 0.03, pair: "redblue", custom: ["#d1293d", "#2a63c9"], opacity: 0.9, wire: false,
  mol: "ballstick", captions: true, bg: "white",
  esp: null, espFiles: {}, espIso: 0.001, espRange: null, espUnit: "kcal", espScheme: "rwb", espOpacity: 1,
  bader: null, baderFiles: {}, baderLabels: true, baderZval: {}, baderPick: null,
  diff: null, diffIso: null, diffFiles: {}, diffPair: "yellowcyan",
  viewers: [],
};

const ORB_PAIRS = {
  redblue: ["Red / blue", "#d1293d", "#2a63c9"],
  blueyellow: ["Blue / yellow", "#2a63c9", "#f2c12e"],
  purpleorange: ["Purple / orange", "#7b3fb0", "#f08a24"],
  greenmagenta: ["Green / magenta", "#2ca25f", "#c51b7d"],
  tealgold: ["Teal / gold", "#1f9e89", "#e9a23b"],
  yellowcyan: ["Yellow / cyan (VESTA)", "#f2c12e", "#22b5c9"],
  custom: ["Custom…", null, null],
};
const ESP_SCHEMES = {
  rwb: ["Red – white – blue", ["#b2182b", "#d6604d", "#f4a582", "#f7f7f7", "#92c5de", "#4393c3", "#2166ac"]],
  rainbow: ["Rainbow (GaussView style)", ["#ff0000", "#ff8000", "#ffff00", "#00ff00", "#0000ff"]],
  ryb: ["Red – yellow – blue", ["#d73027", "#fc8d59", "#fee090", "#ffffbf", "#e0f3f8", "#91bfdb", "#4575b4"]],
};
const HARTREE = { kcal: 627.5095, ev: 27.211386, au: 1 };
const UNIT_LABEL = { kcal: "kcal/mol", ev: "V", au: "a.u." };

// ------------------------------------------------------------------ helpers
const osec = (title, ...kids) => h("div", { class: "section" }, h("h3", {}, title), ...kids);
const obtn = (label, fn, cls = "") => h("button", { class: `btn small ${cls}`, onclick: () => Promise.resolve().then(fn).catch(() => {}) }, label);
function opick(accept = "", multiple = false) {
  return new Promise((resolve) => {
    const i = h("input", { type: "file", multiple, accept, style: "display:none" });
    i.addEventListener("change", () => { resolve([...i.files]); i.remove(); });
    document.body.append(i); i.click();
  });
}
// a file "slot": one button per input, so no dialog ever has to open a second dialog
function slot(store, key, label, multiple = false) {
  const f = store[key];
  const names = !f ? "not chosen" : Array.isArray(f) ? f.map((x) => x.name).join(", ") : f.name;
  return h("div", { class: "field" }, h("label", {}, label),
    h("div", { style: "display:flex;gap:6px;align-items:center;min-width:0" },
      obtn("Choose…", async () => {
        const fs = await opick("", multiple);
        if (!fs.length) return;
        store[key] = multiple ? fs : fs[0];
        orbRender();
      }),
      h("span", { class: "small " + (f ? "" : "muted"), style: "overflow:hidden;text-overflow:ellipsis;white-space:nowrap" }, names)));
}
const pairColors = (key, custom) => (key === "custom" ? custom : ORB_PAIRS[key].slice(1));
const hex2rgb = (c) => { const x = parseInt(c.slice(1), 16); return [(x >> 16) & 255, (x >> 8) & 255, x & 255]; };
const rgb2hex = (r) => "#" + r.map((v) => Math.round(v).toString(16).padStart(2, "0")).join("");
const sig = (x, d = 3) => (x == null || !isFinite(x) ? "–" : Number(Number(x).toPrecision(d)).toString());
const signed = (x, d = 2) => (x > 0 ? "+" : x < 0 ? "−" : "") + Math.abs(x).toFixed(d);

// Linear colour scale over evenly spaced stops; the same function colours the
// surface (through 3Dmol's volscheme) and draws the colour bar.
function rampColor(stops, lo, hi, v) {
  const t = hi === lo ? 0.5 : Math.min(1, Math.max(0, (v - lo) / (hi - lo)));
  const x = t * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(x)), f = x - i;
  const a = hex2rgb(stops[i]), b = hex2rgb(stops[i + 1]);
  return a.map((c, k) => c + f * (b[k] - c));
}
function ramp(stops, lo, hi) {
  const g = new $3Dmol.Gradient.CustomLinear(lo, hi, stops);
  g.range = () => [lo, hi];
  g.valueToHex = (v) => { const [r, gg, b] = rampColor(stops, lo, hi, v); return (Math.round(r) << 16) | (Math.round(gg) << 8) | Math.round(b); };
  return g;
}
function volData(v) {
  if (!O.vd.has(v)) O.vd.set(v, new $3Dmol.VolumeData(v.cube, "cube"));
  return O.vd.get(v);
}
function xyzText(symbols, positions) {
  return `${symbols.length}\n\n` + symbols.map((s, i) => `${s} ${positions[i].join(" ")}`).join("\n");
}
// fraction of |psi|^2 (or of |value|) inside the surface at this isovalue
function enclosed(v, iso, squared = true) {
  const d = volData(v).data;
  let tot = 0, inside = 0;
  for (let i = 0; i < d.length; i++) {
    if (!Number.isFinite(d[i])) continue;
    const w = squared ? d[i] * d[i] : Math.abs(d[i]);
    tot += w; if (Math.abs(d[i]) >= iso) inside += w;
  }
  return tot > 0 ? inside / tot : 0;
}

// ------------------------------------------------------------------ tab
function orbInstallTab() {
  if ($("#tab-orbitals")) return;
  document.head.append(h("link", { rel: "stylesheet", href: "/static/orbitals.css" }));
  const btn = h("button", { "data-tab": "orbitals", title: "HOMO/LUMO orbitals, ESP maps, Bader charges and density differences" }, "Orbitals");
  const results = $('#tabs button[data-tab="results"]');
  (results ? results.after(btn) : $("#tabs").append(btn));
  btn.addEventListener("click", () => showTab("orbitals"));
  const sec = h("section", { class: "tab", id: "tab-orbitals" });
  const tools = $("#tab-tools");
  tools ? tools.before(sec) : $("#side").append(sec);
  const stage = h("div", { id: "orb-stage" },
    h("div", { id: "orb-bar" },
      h("span", { id: "orb-title" }),
      h("span", { id: "orb-gap", class: "muted" }),
      h("span", { style: "flex:1" }),
      obtn("Reset view", () => { O.viewers[0]?.v.zoomTo(); O.viewers.forEach((p) => p.v.render()); }),
      obtn("PNG", () => orbExport("png")),
      obtn("SVG", () => orbExport("svg")),
      obtn("× Back to structure", () => orbShowStage(null))),
    h("div", { id: "orb-panels" }),
    h("div", { id: "orb-cbar" }));
  $("#viewer-wrap").append(stage);
  window.addEventListener("resize", () => O.viewers.forEach((p) => p.v.resize()));
  orbRender();
}

function orbRender() {
  const tab = $("#tab-orbitals");
  if (!tab) return;
  tab.innerHTML = "";
  tab.append(orbOrbitalsSection(), orbEspSection(), orbBaderSection(), orbDiffSection(), orbFigureSection(), orbHelpSection());
}

// ------------------------------------------------------------------ orbitals
function orbOrbitalsSection() {
  const wf = O.caps?.wavefunction;
  const accept = ".cube,.cub" + (wf ? ",.fchk,.fch,.molden,.input,.wfn,.wfx" : "") + ",*";
  const s = osec("Frontier orbitals",
    h("div", { class: "small muted" },
      "Open cube files of HOMO, LUMO and other orbitals (Gaussian cubegen, ORCA %plots or orca_plot, PySCF, Multiwfn) ",
      wf ? "or a .fchk / .molden file, " : "", "or VASP PARCHG files. Several orbitals can be opened at once."),
    h("div", { class: "btn-row" }, obtn("Open orbital files…", orbOpen, "primary"),
      O.vols.length ? obtn("Clear", () => { O.vols = []; if (O.view === "orbitals") orbShowStage(null); orbRender(); }) : null));
  if (wf) {
    s.append(h("div", { class: "small muted", style: "margin-top:6px" }, "From a .fchk or .molden file, make these orbitals:"),
      field("Down to HOMO −", h("input", { id: "orb-below", type: "number", min: 0, max: 10, value: 1 })),
      field("Up to LUMO +", h("input", { id: "orb-above", type: "number", min: 0, max: 10, value: 1 })));
  }
  if (!O.vols.length) return s;

  const opts = (sel) => O.vols.map((v, i) => h("option", { value: i, selected: i === sel }, orbName(v)));
  const left = h("select", { onchange: (e) => { O.left = +e.target.value; orbAutoIso(); orbShowStage("orbitals"); } }, opts(O.left));
  const right = h("select", { onchange: (e) => { O.right = +e.target.value; orbShowStage("orbitals"); } }, opts(O.right));
  const layout = h("select", { onchange: (e) => { O.layout = e.target.value; orbRender(); orbShowStage("orbitals"); } },
    [["pair", "Two side by side"], ["single", "One"], ["all", `All ${O.vols.length} in a grid`]].map(([k, l]) => h("option", { value: k, selected: O.layout === k }, l)));
  s.append(field("Layout", layout), field(O.layout === "single" ? "Orbital" : "Left", left));
  if (O.layout === "pair") s.append(field("Right", right));

  // isovalue: log slider between 1e-4 and 0.95 of the largest value
  const ref = O.vols[O.left] || O.vols[0];
  const top = Math.max(Math.abs(ref.stats.min), Math.abs(ref.stats.max)) || 1;
  const lo = Math.log10(top * 1e-4), hi = Math.log10(top * 0.95);
  const isoNum = h("input", { type: "number", step: "any", value: sig(O.iso), style: "width:90px" });
  const isoSl = h("input", { type: "range", min: 0, max: 1000, value: Math.round(((Math.log10(O.iso) - lo) / (hi - lo)) * 1000), style: "flex:1" });
  const frac = h("div", { class: "small muted", id: "orb-frac" });
  const setIso = (v, from) => {
    if (!(v > 0)) return;
    O.iso = v;
    if (from !== "num") isoNum.value = sig(v);
    if (from !== "sl") isoSl.value = Math.round(((Math.log10(v) - lo) / (hi - lo)) * 1000);
    orbFrac();
    orbRedrawSurfaces();
  };
  isoSl.addEventListener("input", () => setIso(10 ** (lo + (+isoSl.value / 1000) * (hi - lo)), "sl"));
  isoNum.addEventListener("change", () => setIso(+isoNum.value, "num"));
  s.append(h("div", { class: "field" }, h("label", {}, "Isovalue (a.u.)"), h("div", { style: "display:flex;gap:6px;align-items:center" }, isoSl, isoNum)), frac);

  const pairSel = h("select", { onchange: (e) => { O.pair = e.target.value; orbRender(); orbRedrawSurfaces(); } },
    Object.entries(ORB_PAIRS).filter(([k]) => k !== "yellowcyan").map(([k, [l]]) => h("option", { value: k, selected: O.pair === k }, l)));
  s.append(field("Lobe colours", pairSel));
  if (O.pair === "custom") {
    const c1 = h("input", { type: "color", value: O.custom[0], oninput: (e) => { O.custom[0] = e.target.value; orbRedrawSurfaces(); } });
    const c2 = h("input", { type: "color", value: O.custom[1], oninput: (e) => { O.custom[1] = e.target.value; orbRedrawSurfaces(); } });
    s.append(h("div", { class: "field" }, h("label", {}, "Positive / negative"), h("div", { style: "display:flex;gap:8px" }, c1, c2)));
  }
  s.append(h("div", { class: "field" }, h("label", {}, "Opacity"),
    h("input", { type: "range", min: 20, max: 100, value: Math.round(O.opacity * 100), oninput: (e) => { O.opacity = +e.target.value / 100; orbRedrawSurfaces(); } })));
  s.append(h("div", { class: "field" }, h("label", {}, "Mesh surface"),
    h("input", { type: "checkbox", checked: O.wire, onchange: (e) => { O.wire = e.target.checked; orbRedrawSurfaces(); } })));
  s.append(h("div", { class: "btn-row" }, obtn("Show orbitals", () => orbShowStage("orbitals"), "primary"),
    obtn("Save cube…", () => { const v = O.vols[O.left]; saveFile(`${orbName(v).replace(/[^A-Za-z0-9+-]+/g, "_")}.cube`, btoa(v.cube)); })));
  setTimeout(orbFrac, 0);
  return s;
}

function orbName(v) {
  let n = v.label || v.file || "grid";
  if (v.mo && !/\d/.test(n)) n += ` (MO ${v.mo})`;
  if (v.energy != null) n += `  ${v.energy.toFixed(2)} eV`;
  if (v.kind === "partial") n += "  |ψ|²";
  return n;
}
function orbFrac() {
  const el = $("#orb-frac"), v = O.vols[O.left];
  if (!el || !v) return;
  if (v.edge_max && v.edge_max >= O.iso) { el.textContent = `At this isovalue the surface reaches the edge of the cube box (largest value there ${sig(v.edge_max)}), so lobes are cut. Use a higher isovalue or a larger box.`; el.className = "small msg warn"; return; }
  el.className = "small muted";
  if (v.kind === "orbital") el.textContent = `This surface holds ${(enclosed(v, O.iso) * 100).toFixed(0)}% of the orbital (|ψ|²). 0.02–0.05 a.u. is usual for papers.`;
  else el.textContent = `Values ${sig(v.stats.min)} to ${sig(v.stats.max)} ${v.units || ""}.`;
}
function orbAutoIso() {
  const v = O.vols[O.left];
  if (v) O.iso = v.isovalue;
}

async function orbOpen() {
  const files = await opick("", true);
  if (!files.length) return;
  const fd = new FormData();
  for (const f of files) fd.append("files", f);
  fd.append("below", $("#orb-below")?.value || 1);
  fd.append("above", $("#orb-above")?.value || 1);
  const r = await api("/api/volumes/open", fd);
  const order = (v) => { const m = /^(HOMO|LUMO)([+-]\d+)?$/.exec(v.label || ""); if (!m) return 1e6 + (v.mo || 0); return (m[1] === "HOMO" ? 0 : 1) + (+(m[2] || 0)) ; };
  const add = r.volumes.filter((v) => !["density", "esp"].includes(v.kind) || r.volumes.length === 1);
  if (!add.length) { toast("These look like density or ESP files: use Open density + ESP below.", "warn"); return; }
  O.vols = [...O.vols, ...add].sort((a, b) => order(a) - order(b));
  const homo = O.vols.findIndex((v) => v.label === "HOMO"), lumo = O.vols.findIndex((v) => v.label === "LUMO");
  O.left = homo >= 0 ? homo : 0;
  O.right = lumo >= 0 ? lumo : Math.min(1, O.vols.length - 1);
  if (O.vols.length === 1) O.layout = "single";
  orbAutoIso();
  orbRender();
  orbShowStage("orbitals");
  const cut = add.find((v) => v.coarsened > 1);
  if (cut) toast(`Large grid: drawn with every ${cut.coarsened}nd point; numbers use the full grid.`);
}

// ------------------------------------------------------------------ ESP
function orbEspSection() {
  const s = osec("Electrostatic potential map",
    h("div", { class: "small muted" },
      "The ESP coloured on the electron-density surface (0.001 a.u. by default). Open two cube files: the density and the potential ",
      "(Gaussian cubegen Density=SCF and Potential=SCF, ORCA orca_plot types 2 and 43). VASP: CHGCAR with LOCPOT. ",
      "Red is electron-rich (negative), blue electron-poor (positive)."),
    h("div", { class: "btn-row" }, obtn("Open density + ESP…", orbOpenEsp, "primary")),
    slot(O.espFiles, "dens", "Density file"), slot(O.espFiles, "pot", "ESP file"),
    O.espFiles.dens && O.espFiles.pot && !O.esp ? h("div", { class: "btn-row" }, obtn("Make the ESP map", orbEspMap, "primary")) : null);
  if (!O.esp) return s;
  const e = O.esp.esp;
  const f = HARTREE[O.espUnit] * (e.units === "eV" ? 1 / 27.211386 : 1);
  const uSel = h("select", { onchange: (ev) => { O.espUnit = ev.target.value; orbRender(); orbShowStage("esp"); } },
    Object.entries(UNIT_LABEL).map(([k, l]) => h("option", { value: k, selected: O.espUnit === k }, k === "ev" ? "V (eV per e)" : l)));
  const lo = h("input", { type: "number", step: "any", value: sig(O.espRange[0] * f, 4), style: "width:90px" });
  const hi = h("input", { type: "number", step: "any", value: sig(O.espRange[1] * f, 4), style: "width:90px" });
  const apply = () => { O.espRange = [+lo.value / f, +hi.value / f]; orbShowStage("esp"); };
  lo.addEventListener("change", apply); hi.addEventListener("change", apply);
  const iso = h("input", { type: "number", step: "any", value: O.espIso, onchange: (ev) => { O.espIso = +ev.target.value; orbShowStage("esp"); } });
  s.append(
    h("div", { class: "kv small", style: "margin-top:6px" },
      h("div", {}, "On the surface"), h("div", {}, `${sig(e.min * f, 4)} to ${sig(e.max * f, 4)} ${UNIT_LABEL[O.espUnit]}`),
      h("div", {}, "Files"), h("div", {}, `${O.esp.density.file}, ${e.file}${e.regridded ? " (ESP re-gridded onto the density grid)" : ""}${e.sign_flipped ? "; LOCPOT sign flipped to give the ESP" : ""}`)),
    e.warning ? h("div", { class: "msg warn" }, e.warning) : "",
    field("Units", uSel),
    h("div", { class: "field" }, h("label", {}, "Colour range"), h("div", { style: "display:flex;gap:6px;align-items:center" }, lo, "to", hi)),
    h("div", { class: "btn-row" },
      obtn("Symmetric", () => { const m = Math.max(Math.abs(e.p2), Math.abs(e.p98)); O.espRange = [-m, m]; orbRender(); orbShowStage("esp"); }),
      obtn("Full range", () => { O.espRange = [e.min, e.max]; orbRender(); orbShowStage("esp"); })),
    field("Density isovalue", iso),
    field("Colours", h("select", { onchange: (ev) => { O.espScheme = ev.target.value; orbShowStage("esp"); } },
      Object.entries(ESP_SCHEMES).map(([k, [l]]) => h("option", { value: k, selected: O.espScheme === k }, l)))),
    h("div", { class: "field" }, h("label", {}, "Opacity"),
      h("input", { type: "range", min: 30, max: 100, value: Math.round(O.espOpacity * 100), oninput: (ev) => { O.espOpacity = +ev.target.value / 100; orbShowStage("esp"); } })),
    h("div", { class: "btn-row" }, obtn("Show ESP map", () => orbShowStage("esp"), "primary")));
  return s;
}

async function orbOpenEsp() {
  const files = await opick("", true);
  if (!files.length) return;
  const isPot = (f) => /esp|pot|mep|vpot|locpot/i.test(f.name);
  const pot = files.find(isPot), dens = files.find((f) => f !== pot);
  O.espFiles = { dens: dens || null, pot: pot || null };
  O.esp = null;
  if (!O.espFiles.dens || !O.espFiles.pot) {
    toast(files.length < 2 ? "Choose the other file with its Choose… button" : "Could not tell which file is the ESP: set them with the Choose… buttons", "warn");
    orbRender();
    return;
  }
  await orbEspMap();
}
async function orbEspMap() {
  const { dens, pot } = O.espFiles;
  const fd = new FormData();
  fd.append("density", dens); fd.append("potential", pot); fd.append("isovalue", O.espIso);
  O.esp = await api("/api/volumes/esp", fd);
  const e = O.esp.esp, m = Math.max(Math.abs(e.p2), Math.abs(e.p98));
  O.espRange = [-m, m];
  if (e.units === "eV") O.espUnit = "ev";
  orbRender();
  orbShowStage("esp");
}

// ------------------------------------------------------------------ Bader
function orbBaderSection() {
  const st = O.caps?.bader;
  const s = osec("Bader charges",
    h("div", { class: "small muted" },
      "Reads ACF.dat from the Henkelman group's bader program and gives net charges (valence − Bader population). ",
      "Add the structure it was run on (CHGCAR, POSCAR or the cube file) and, for VASP, the POTCAR or OUTCAR for the valences. ",
      h("a", { href: "https://henkelmanlab.org/code/bader/", target: "_blank", rel: "noopener" }, "Get bader"),
      st ? " (found on this computer)." : " (separate download, not bundled)."),
    h("div", { class: "btn-row" },
      obtn("Open ACF.dat + files…", orbOpenBader, "primary"),
      st ? obtn("Run bader…", orbRunBader) : null,
      obtn("Make CHGCAR_sum…", orbChgsum)),
    slot(O.baderFiles, "acf", "ACF.dat"), slot(O.baderFiles, "structure", "Structure"), slot(O.baderFiles, "valence", "POTCAR / OUTCAR"),
    O.baderFiles.acf && O.baderFiles.structure ? h("div", { class: "btn-row" }, obtn(O.bader ? "Recalculate" : "Show charges", orbBaderTable, O.bader ? "" : "primary")) : null);
  if (!O.bader) return s;
  const b = O.bader;
  const els = Object.keys(b.zval).filter((e) => b.symbols.includes(e));
  const zv = h("div", { style: "display:flex;flex-wrap:wrap;gap:6px" }, els.map((e) =>
    h("label", { class: "small", style: "display:flex;gap:4px;align-items:center" }, e,
      h("input", { type: "number", step: "any", value: b.zval[e], style: "width:58px", "data-el": e, class: "inp orb-zval" }))));
  const tbl = h("table", { class: "list" }, h("thead", {}, h("tr", {}, ["#", "El", "ZVAL", "Population", "Charge"].map((x) => h("th", {}, x)))));
  const body = h("tbody");
  for (const r of b.rows) {
    const tr = h("tr", { style: "cursor:pointer", class: O.baderPick === r.index - 1 ? "sel" : "",
      onclick: () => { O.baderPick = O.baderPick === r.index - 1 ? null : r.index - 1; orbRender(); if (O.view === "bader") orbShowStage("bader"); } },
      h("td", {}, r.index), h("td", {}, r.element), h("td", {}, sig(r.zval)), h("td", {}, r.population.toFixed(3)),
      h("td", { style: `color:${r.charge > 0 ? "#6fa8ff" : r.charge < 0 ? "#ff7b72" : "inherit"}` }, signed(r.charge, 3)));
    body.append(tr);
  }
  tbl.append(body);
  s.append(
    h("div", { class: "kv small", style: "margin-top:6px" },
      h("div", {}, "Sum of charges"), h("div", {}, `${signed(b.total_charge, 3)} e`),
      h("div", {}, "Valences from"), h("div", {}, b.zval_source),
      ...b.by_element.flatMap((r) => [h("div", {}, `${r.element} (${r.count})`), h("div", {}, `mean ${signed(r.mean, 3)}, ${signed(r.min, 2)} to ${signed(r.max, 2)}`)])),
    h("div", { class: "field" }, h("label", {}, "Valence (ZVAL)"), zv),
    h("div", { class: "scroll" }, tbl),
    h("div", { class: "field" }, h("label", {}, "Charge labels"),
      h("input", { type: "checkbox", checked: O.baderLabels, onchange: (e) => { O.baderLabels = e.target.checked; orbShowStage("bader"); } })),
    h("div", { class: "btn-row" }, obtn("Colour atoms by charge", () => orbShowStage("bader"), "primary"),
      obtn("Save CSV…", () => saveFile("bader_charges.csv", btoa(b.csv)))));
  if (Math.abs(b.total_charge) > 0.1)
    s.append(h("div", { class: "msg warn" }, `The charges add up to ${signed(b.total_charge, 2)} e. For a neutral cell this points to a coarse grid (VASP: raise NGXF/NGYF/NGZF and use CHGCAR_sum as the reference) or wrong valences.`));
  return s;
}

async function orbOpenBader() {
  const files = await opick("", true);
  if (!files.length) return;
  const fb = O.baderFiles = {};
  for (const f of files) {
    const n = f.name.toUpperCase();
    if (n.includes("ACF")) fb.acf = f;
    else if (n.includes("POTCAR") || n.includes("OUTCAR")) fb.valence = f;
    else if (!fb.structure || /CHGCAR$|\.CUBE$|POSCAR|CONTCAR/.test(n)) fb.structure = f;
  }
  O.bader = null; O.baderZval = {};
  if (!fb.acf || !fb.structure) {
    toast(!fb.acf ? "ACF.dat was not among the files: add it with its Choose… button" : "Add the structure (CHGCAR, POSCAR or cube) with its Choose… button", "warn");
    orbRender();
    return;
  }
  await orbBaderTable();
}

async function orbBaderTable() {
  const fb = O.baderFiles;
  if (!fb.acf) return;
  for (const i of $$(".orb-zval")) O.baderZval[i.dataset.el] = i.value;
  const fd = new FormData();
  fd.append("acf", fb.acf); fd.append("structure", fb.structure);
  if (fb.valence) fd.append("valence", fb.valence);
  fd.append("zval", JSON.stringify(O.baderZval));
  O.bader = await api("/api/bader/table", fd);
  orbRender();
  orbShowStage("bader");
}

async function orbRunBader() {
  toast("Choose CHGCAR and CHGCAR_sum (VASP), or one density cube file");
  const files = await opick("", true);
  if (!files.length) return;
  const ref = files.find((f) => /CHGCAR_SUM/i.test(f.name));
  const main = files.find((f) => f !== ref);
  const fd = new FormData();
  fd.append("main", main); if (ref) fd.append("ref", ref);
  const r = await api("/api/bader/run", fd);
  toast(`Ran: ${r.command}`);
  O.baderFiles = { acf: new File([r.acf], "ACF.dat"), structure: main };
  O.baderZval = {};
  await orbBaderTable();
}

async function orbChgsum() {
  toast("Choose AECCAR0 and AECCAR2");
  const files = await opick("", true);
  const a0 = files.find((f) => /AECCAR0/i.test(f.name)), a2 = files.find((f) => /AECCAR2/i.test(f.name));
  if (!a0 || !a2) { toast("Pick both AECCAR0 and AECCAR2", "warn"); return; }
  const fd = new FormData(); fd.append("aeccar0", a0); fd.append("aeccar2", a2);
  const r = await api("/api/bader/chgsum", fd);
  saveFile(r.filename, r.content_b64);
}

// ------------------------------------------------------------------ density difference
function orbDiffSection() {
  const s = osec("Charge-density difference",
    h("div", { class: "small muted" },
      "Δρ = ρ(AB) − ρ(A) − ρ(B), drawn with two colours: yellow where electrons gather, cyan where they leave. ",
      "Open the whole system first, then the fragments; all grids must match (same cell and FFT grid, or the same cube box)."),
    slot(O.diffFiles, "ab", "Whole system (AB)"), slot(O.diffFiles, "parts", "Fragments (A, B…)", true),
    h("div", { class: "btn-row" }, obtn("Compute Δρ", orbOpenDiff, "primary")));
  if (!O.diff) return s;
  const d = O.diff;
  const top = Math.max(Math.abs(d.stats.min), Math.abs(d.stats.max)) || 1;
  const lo = Math.log10(top * 1e-4), hi = Math.log10(top * 0.95);
  const num = h("input", { type: "number", step: "any", value: sig(O.diffIso), style: "width:90px" });
  const sl = h("input", { type: "range", min: 0, max: 1000, value: Math.round(((Math.log10(O.diffIso) - lo) / (hi - lo)) * 1000), style: "flex:1" });
  sl.addEventListener("input", () => { O.diffIso = 10 ** (lo + (+sl.value / 1000) * (hi - lo)); num.value = sig(O.diffIso); orbRedrawSurfaces(); });
  num.addEventListener("change", () => { if (+num.value > 0) { O.diffIso = +num.value; orbShowStage("diff"); } });
  s.append(
    h("div", { class: "kv small", style: "margin-top:6px" },
      h("div", {}, "Files"), h("div", {}, d.files.join(", ")),
      h("div", {}, "Range"), h("div", {}, `${sig(d.stats.min)} to ${sig(d.stats.max)} ${d.units}`),
      h("div", {}, "Net Δρ"), h("div", {}, `${sig(d.stats.integral, 3)} e (should be close to 0)`)),
    h("div", { class: "field" }, h("label", {}, `Isovalue (${d.units})`), h("div", { style: "display:flex;gap:6px;align-items:center" }, sl, num)),
    field("Colours", h("select", { onchange: (e) => { O.diffPair = e.target.value; orbRedrawSurfaces(); } },
      Object.entries(ORB_PAIRS).filter(([k]) => k !== "custom").map(([k, [l]]) => h("option", { value: k, selected: O.diffPair === k }, l)))),
    h("div", { class: "btn-row" }, obtn("Show Δρ", () => orbShowStage("diff"), "primary"),
      obtn("Save cube…", () => saveFile("density_difference.cube", btoa(d.cube))),
      obtn("Save profile CSV…", () => {
        const p = d.profile;
        const csv = `${p.axis}_angstrom,delta_rho_line_e_per_angstrom,delta_q_cumulative_e\n` + p.z.map((z, i) => `${z},${p.line[i]},${p.cumulative[i]}`).join("\n") + "\n";
        saveFile("density_difference_profile.csv", btoa(csv));
      })),
    h("div", { class: "small muted", style: "margin-top:8px" }, `Plane-averaged Δρ along ${d.profile.axis} (solid) and the charge moved up to each plane, Δq (dashed)`),
    orbProfileChart(d.profile));
  return s;
}

function orbProfileChart(p) {
  const W = 360, H = 170, L = 44, R = 44, T = 10, B = 28;
  const svgEl = svg("svg", { viewBox: `0 0 ${W} ${H}`, width: "100%", class: "chart" });
  const x0 = p.z[0], x1 = p.z[p.z.length - 1];
  const ext = (a) => { const m = Math.max(...a.map(Math.abs)) || 1; return [-m, m]; };
  const [a0, a1] = ext(p.line), [c0, c1] = ext(p.cumulative);
  const X = (x) => L + ((x - x0) / (x1 - x0 || 1)) * (W - L - R);
  const Y = (y, lo, hi) => T + (1 - (y - lo) / (hi - lo)) * (H - T - B);
  const line = (vals, lo, hi) => vals.map((v, i) => `${i ? "L" : "M"}${X(p.z[i]).toFixed(1)},${Y(v, lo, hi).toFixed(1)}`).join("");
  const axis = "#8b9aab";
  svgEl.append(svg("line", { x1: L, x2: W - R, y1: Y(0, a0, a1), y2: Y(0, a0, a1), stroke: axis, "stroke-width": 0.6, "stroke-dasharray": "3 3" }));
  svgEl.append(svg("path", { d: line(p.line, a0, a1), fill: "none", stroke: "#33b8a5", "stroke-width": 1.4 }));
  svgEl.append(svg("path", { d: line(p.cumulative, c0, c1), fill: "none", stroke: "#e9a23b", "stroke-width": 1.2, "stroke-dasharray": "4 3" }));
  svgEl.append(svg("rect", { x: L, y: T, width: W - L - R, height: H - T - B, fill: "none", stroke: axis, "stroke-width": 0.6 }));
  for (const [v, lo, hi, x, anchor, col] of [[a1, a0, a1, L - 4, "end", "#33b8a5"], [a0, a0, a1, L - 4, "end", "#33b8a5"], [c1, c0, c1, W - R + 4, "start", "#e9a23b"], [c0, c0, c1, W - R + 4, "start", "#e9a23b"]])
    svgEl.append(svg("text", { x, y: Y(v, lo, hi) + 4, "text-anchor": anchor, "font-size": 9, fill: col }, sig(v, 2)));
  svgEl.append(svg("text", { x: L, y: H - 8, "font-size": 9, fill: axis }, sig(x0, 3)));
  svgEl.append(svg("text", { x: W - R, y: H - 8, "font-size": 9, fill: axis, "text-anchor": "end" }, `${sig(x1, 3)} Å`));
  svgEl.append(svg("text", { x: (L + W - R) / 2, y: H - 8, "font-size": 9, fill: axis, "text-anchor": "middle" }, `${p.axis} (Å)`));
  return svgEl;
}

async function orbOpenDiff() {
  const { ab, parts } = O.diffFiles;
  if (!ab || !parts?.length) { toast("Choose the whole system and the fragments first", "warn"); return; }
  const fd = new FormData();
  fd.append("whole", ab);
  for (const p of parts) fd.append("parts", p);
  fd.append("axis", 2);
  O.diff = await api("/api/volumes/diff", fd);
  O.diffIso = O.diff.isovalue;
  orbRender();
  orbShowStage("diff");
}

// ------------------------------------------------------------------ figure settings
function orbFigureSection() {
  const sel = (id, list, val, fn) => h("select", { id, onchange: (e) => fn(e.target.value) }, list.map(([k, l]) => h("option", { value: k, selected: val === k }, l)));
  return osec("Pictures",
    field("Molecule", sel("orb-mol", [["ballstick", "Ball and stick"], ["stick", "Sticks"], ["line", "Thin sticks"], ["none", "Hidden"]], O.mol, (v) => { O.mol = v; orbShowStage(O.view); })),
    field("Background", sel("orb-bg", [["white", "White (papers)"], ["dark", "Dark"], ["transparent", "Transparent (export)"]], O.bg, (v) => { O.bg = v; orbShowStage(O.view); })),
    h("div", { class: "field" }, h("label", {}, "Captions"), h("input", { type: "checkbox", checked: O.captions, onchange: (e) => { O.captions = e.target.checked; orbShowStage(O.view); } })),
    field("Export width", sel("orb-width", [["85", "Single column (85 mm)"], ["178", "Double column (178 mm)"], ["screen", "As on screen"]], "85", () => {})),
    field("Resolution", sel("orb-dpi", [["600", "600 dpi"], ["300", "300 dpi"]], "600", () => {})),
    h("div", { class: "small muted" }, "SVG keeps captions and the colour bar as vector text and shapes; the 3D pictures inside it are 600 dpi images. Rotate the view first: every panel turns together."),
    h("div", { class: "btn-row" }, obtn("Export PNG…", () => orbExport("png")), obtn("Export SVG…", () => orbExport("svg"))));
}

// ------------------------------------------------------------------ how to make the files
function orbHelpSection() {
  const sym = (S.model?.symbols?.length ? S.model.symbols : null) || O.vols[0]?.symbols || O.esp?.density?.symbols || [];
  const charge = (typeof calcState !== "undefined" && calcState.charge) || 0;
  const mult = (typeof calcState !== "undefined" && calcState.multiplicity) || 1;
  const prog = h("select", { id: "orb-h-prog" }, [["gaussian", "Gaussian"], ["orca", "ORCA"], ["vasp", "VASP"]].map(([k, l]) => h("option", { value: k }, l)));
  const out = h("div", { id: "orb-h-out" });
  const make = async () => {
    const req = { program: prog.value, name: $("#orb-h-name").value, symbols: sym, charge: +$("#orb-h-q").value, multiplicity: +$("#orb-h-m").value,
      below: +$("#orb-h-b").value, above: +$("#orb-h-a").value, nelect: $("#orb-h-ne").value ? +$("#orb-h-ne").value : null, grid: $("#orb-h-grid").value };
    if (req.program !== "vasp" && !sym.length) { toast("Load a structure first (or open a cube file) so the electrons can be counted", "warn"); return; }
    const r = await api("/api/volumes/inputs", req);
    out.innerHTML = "";
    for (const [name, text] of Object.entries(r.files)) {
      out.append(h("div", { class: "small", style: "margin-top:8px;display:flex;justify-content:space-between;align-items:center" }, h("b", {}, name),
        h("span", {}, obtn("Copy", () => navigator.clipboard?.writeText(text).then(() => toast("Copied"))), " ", obtn("Save…", () => saveFile(name, btoa(unescape(encodeURIComponent(text))))))),
      h("pre", { class: "code", style: "max-height:220px" }, text));
    }
    for (const n of r.notes) out.append(h("div", { class: "msg" }, n));
  };
  const d = h("details", {}, h("summary", { class: "muted small" }, "Commands and input lines for Gaussian, ORCA and VASP"),
    field("Program", prog),
    field("Job name", h("input", { id: "orb-h-name", value: (S.model?.name || "job").replace(/[^A-Za-z0-9_.-]+/g, "_") })),
    field("Charge", h("input", { id: "orb-h-q", type: "number", value: charge })),
    field("Multiplicity", h("input", { id: "orb-h-m", type: "number", min: 1, value: mult })),
    field("Down to HOMO −", h("input", { id: "orb-h-b", type: "number", min: 0, value: 1 })),
    field("Up to LUMO +", h("input", { id: "orb-h-a", type: "number", min: 0, value: 1 })),
    field("Gaussian grid", h("select", { id: "orb-h-grid" }, [["medium", "Medium (6 pts/bohr)"], ["fine", "Fine (12 pts/bohr, Bader)"], ["coarse", "Coarse"], ["80", "80³ points"]].map(([k, l]) => h("option", { value: k }, l)))),
    field("VASP NELECT", h("input", { id: "orb-h-ne", type: "number", placeholder: "from OUTCAR" })),
    h("div", { class: "btn-row" }, obtn("Show the lines", make, "primary")),
    out);
  return osec("How to make the files", h("div", { class: "small muted" }, sym.length ? `For the ${sym.length}-atom structure that is loaded.` : "Load a structure to count electrons."), d);
}

// ------------------------------------------------------------------ stage
function orbBackground() {
  return O.bg === "dark" ? "#11161d" : "#ffffff";
}
function orbPanels(view) {
  if (view === "orbitals") {
    if (O.layout === "single") return [{ type: "orbital", vol: O.vols[O.left] }];
    if (O.layout === "all") return O.vols.map((v) => ({ type: "orbital", vol: v }));
    return [{ type: "orbital", vol: O.vols[O.left] }, { type: "orbital", vol: O.vols[O.right] }];
  }
  if (view === "esp") return [{ type: "esp" }];
  if (view === "bader") return [{ type: "bader" }];
  if (view === "diff") return [{ type: "diff" }];
  return [];
}
function orbDisposeViewers() {
  for (const p of O.viewers) {
    try { p.v.getCanvas().getContext("webgl2")?.getExtension("WEBGL_lose_context")?.loseContext(); } catch (_) { /* already gone */ }
  }
  O.viewers = [];
  $("#orb-panels").innerHTML = "";
}

function orbShowStage(view) {
  const stage = $("#orb-stage");
  if (!stage) return;
  if (!view || S.no3d) {
    O.view = null; orbDisposeViewers(); stage.classList.remove("open");
    if (view && S.no3d) toast("3D graphics are not available on this computer", "warn");
    return;
  }
  const keepView = O.viewers[0]?.v.getView();
  const sameAtoms = O.view && keepView && O.lastAtoms === orbAtomsKey(view);
  O.view = view;
  orbDisposeViewers();
  stage.classList.add("open");
  stage.classList.toggle("light", O.bg !== "dark");
  const panels = orbPanels(view).filter((p) => p.type !== "orbital" || p.vol);
  const box = $("#orb-panels");
  const n = panels.length, cols = n <= 2 ? n : n <= 4 ? 2 : 3;
  box.style.gridTemplateColumns = `repeat(${cols}, 1fr)`;
  for (const p of panels) {
    const gl = h("div", { class: "orb-gl" });
    const cap = h("div", { class: "orb-cap" });
    box.append(h("div", { class: "orb-panel" }, gl, cap));
    const v = $3Dmol.createViewer(gl, { backgroundColor: orbBackground(), antialias: true });
    O.viewers.push({ v, spec: p, cap });
  }
  for (const p of O.viewers) orbDrawPanel(p.v, p.spec, p.cap);
  if (sameAtoms) O.viewers.forEach((p) => p.v.setView(keepView));
  else {
    O.viewers.forEach((p) => p.v.zoomTo());
    if (view !== "bader") {
      O.viewers[0].v.rotate(-35, "x");
      const vw = O.viewers[0].v.getView();
      O.viewers.forEach((p) => p.v.setView(vw));
    }
  }
  O.viewers.forEach((p) => orbOpenSlab(p.v));
  // link after the first view is set, so turning one panel turns them all
  for (const a of O.viewers) for (const b of O.viewers) if (a !== b) a.v.linkViewer(b.v);
  O.lastAtoms = orbAtomsKey(view);
  O.viewers.forEach((p) => p.v.render());
  orbHeader();
  orbColorBar();
}
// zoomTo() sets the clipping slab from the atoms alone, which cuts the front of
// surfaces that reach further out; open it wide
function orbOpenSlab(v) {
  try { v.setSlab(-200, 200); } catch (_) { /* older 3Dmol */ }
}
function orbAtomsKey(view) {
  const p = orbPanels(view)[0];
  const src = p?.vol || (view === "esp" ? O.esp?.density : view === "bader" ? O.bader : view === "diff" ? O.diff : null);
  return src ? `${src.symbols.length}:${src.positions[0]}` : "";
}

function orbHeader() {
  const t = { orbitals: "Frontier orbitals", esp: "Electrostatic potential on the density surface", bader: "Bader charges", diff: "Charge-density difference" }[O.view] || "";
  $("#orb-title").textContent = t;
  let gap = "";
  if (O.view === "orbitals") {
    const ho = O.vols.find((v) => v.label === "HOMO"), lu = O.vols.find((v) => v.label === "LUMO");
    if (ho?.energy != null && lu?.energy != null) gap = `HOMO–LUMO gap ${(lu.energy - ho.energy).toFixed(2)} eV`;
  }
  $("#orb-gap").textContent = gap;
}

function orbAddMolecule(v, symbols, positions, cell, colorBy) {
  const m = v.addModel(xyzText(symbols, positions), "xyz");
  const st = { ballstick: { stick: { radius: 0.12, colorscheme: "Jmol" }, sphere: { scale: 0.25, colorscheme: "Jmol" } },
    stick: { stick: { radius: 0.15, colorscheme: "Jmol" } }, line: { stick: { radius: 0.06, colorscheme: "Jmol" } }, none: {} }[O.mol];
  m.setStyle({}, st);
  if (colorBy) {
    m.atoms.forEach((a, i) => {
      const c = colorBy(i);
      const s = O.mol === "none" ? { sphere: { scale: 0.35, color: c } } : { stick: { ...(st.stick || { radius: 0.12 }), color: c }, sphere: { scale: Math.max(0.3, st.sphere?.scale || 0.3), color: c } };
      m.setStyle({ index: i }, s);
    });
  }
  if (cell) {
    const [a, b, c] = cell, add = (u, w) => u.map((x, i) => x + w[i]), o = [0, 0, 0];
    const k = { o, a, b, c, ab: add(a, b), ac: add(a, c), bc: add(b, c), abc: add(add(a, b), c) };
    const P = (q) => ({ x: k[q][0], y: k[q][1], z: k[q][2] });
    for (const [p, q] of [["o", "a"], ["o", "b"], ["o", "c"], ["a", "ab"], ["a", "ac"], ["b", "ab"], ["b", "bc"], ["c", "ac"], ["c", "bc"], ["ab", "abc"], ["ac", "abc"], ["bc", "abc"]])
      v.addCylinder({ start: P(p), end: P(q), radius: 0.03, color: O.bg === "dark" ? "#7d8da0" : "#555555", fromCap: 1, toCap: 1 });
  }
  return m;
}

function orbSurfaces(v, spec) {
  if (spec.type === "orbital") {
    const vd = volData(spec.vol);
    const [cp, cn] = pairColors(O.pair, O.custom);
    const common = { opacity: O.opacity, wireframe: O.wire, smoothness: 2 };
    v.addIsosurface(vd, { isoval: O.iso, color: cp, ...common });
    if (spec.vol.kind === "orbital" || spec.vol.kind === "spin" || spec.vol.stats.min < 0)
      v.addIsosurface(vd, { isoval: -O.iso, color: cn, ...common });
  } else if (spec.type === "diff") {
    const vd = volData(O.diff);
    const [cp, cn] = ORB_PAIRS[O.diffPair].slice(1);
    v.addIsosurface(vd, { isoval: O.diffIso, color: cp, opacity: O.opacity, smoothness: 2 });
    v.addIsosurface(vd, { isoval: -O.diffIso, color: cn, opacity: O.opacity, smoothness: 2 });
  } else if (spec.type === "esp") {
    const dens = volData(O.esp.density);
    if (!O.esp._vd) O.esp._vd = new $3Dmol.VolumeData(O.esp.esp.cube, "cube");
    const stops = ESP_SCHEMES[O.espScheme][1];
    const [lo, hi] = O.espRange;
    v.addIsosurface(dens, { isoval: O.espIso, voldata: O.esp._vd, volscheme: ramp(stops, lo, hi), opacity: O.espOpacity, smoothness: 2 });
  }
}

function orbDrawPanel(v, spec, cap) {
  let src;
  if (spec.type === "orbital") src = spec.vol;
  else if (spec.type === "esp") src = O.esp.density;
  else if (spec.type === "diff") src = O.diff;
  else src = O.bader;
  let colorBy = null;
  if (spec.type === "bader") {
    const m = Math.max(...O.bader.rows.map((r) => Math.abs(r.charge))) || 1;
    O.baderMax = m;
    const stops = ESP_SCHEMES.rwb[1];
    colorBy = (i) => rgb2hex(rampColor(stops, -m, m, O.bader.rows[i].charge));
  }
  orbAddMolecule(v, src.symbols, src.positions, src.cell, colorBy);
  if (spec.type === "bader") {
    O.bader.rows.forEach((r, i) => {
      const p = O.bader.positions[i];
      if (O.baderLabels) v.addLabel(signed(r.charge, 2), { position: { x: p[0], y: p[1], z: p[2] }, fontSize: 12, fontColor: "#111111", backgroundColor: "#ffffff", backgroundOpacity: 0.8, borderThickness: 0, inFront: true, alignment: "center", font: "Arial" });
      if (O.baderPick === i) v.addSphere({ center: { x: p[0], y: p[1], z: p[2] }, radius: 0.7, color: "#33b8a5", opacity: 0.45 });
    });
  } else orbSurfaces(v, spec);
  cap.textContent = O.captions ? orbCaption(spec) : "";
  cap.style.display = O.captions ? "" : "none";
}
function orbCaption(spec) {
  if (spec.type === "orbital") {
    const v = spec.vol;
    return (v.label || v.file) + (v.energy != null ? `   ${v.energy.toFixed(2)} eV` : "") + (v.kind === "partial" ? "   |ψ|²" : "");
  }
  if (spec.type === "esp") return `ESP on ρ = ${O.espIso} a.u.`;
  if (spec.type === "diff") return `Δρ, isovalue ±${sig(O.diffIso, 2)} ${O.diff.units}`;
  return O.baderFiles.structure?.name || "Bader charges";
}

let orbRedrawTimer = null;
function orbRedrawSurfaces() {
  if (!O.view) return;
  clearTimeout(orbRedrawTimer);
  orbRedrawTimer = setTimeout(() => {
    if (O.view === "orbitals" && O.viewers.length !== orbPanels("orbitals").length) { orbShowStage("orbitals"); return; }
    for (const p of O.viewers) {
      if (p.spec.type === "bader") continue;
      p.v.removeAllShapes();
      orbSurfaces(p.v, p.spec);
      p.cap.textContent = O.captions ? orbCaption(p.spec) : "";
      p.v.render();
    }
    orbColorBar();
  }, 40);
}

// colour bar (ESP, Bader) as SVG, reused in the exported figure
function orbBarSpec() {
  if (O.view === "esp") {
    const e = O.esp.esp, f = HARTREE[O.espUnit] * (e.units === "eV" ? 1 / 27.211386 : 1);
    return { stops: ESP_SCHEMES[O.espScheme][1], lo: O.espRange[0] * f, hi: O.espRange[1] * f, title: `ESP (${UNIT_LABEL[O.espUnit]})` };
  }
  if (O.view === "bader") return { stops: ESP_SCHEMES.rwb[1], lo: -O.baderMax, hi: O.baderMax, title: "Net charge (e)" };
  if (O.view === "orbitals" || O.view === "diff") {
    const [cp, cn] = O.view === "diff" ? ORB_PAIRS[O.diffPair].slice(1) : pairColors(O.pair, O.custom);
    return { legend: O.view === "diff" ? [[cp, "gain of electrons"], [cn, "loss of electrons"]] : [[cp, "positive phase"], [cn, "negative phase"]] };
  }
  return null;
}
function orbBarSvg(spec, w, fs, fg) {
  const NS = "http://www.w3.org/2000/svg";
  if (spec.legend) {
    const H = fs * 1.8;
    const g = document.createElementNS(NS, "svg");
    g.setAttribute("viewBox", `0 0 ${w} ${H}`); g.setAttribute("width", w); g.setAttribute("height", H);
    let x = w / 2 - fs * 9;
    for (const [c, label] of spec.legend) {
      g.append(svg("rect", { x, y: H / 2 - fs * 0.45, width: fs * 0.9, height: fs * 0.9, rx: fs * 0.15, fill: c }));
      g.append(svg("text", { x: x + fs * 1.3, y: H / 2 + fs * 0.35, "font-size": fs, fill: fg, "font-family": "Arial, Helvetica, sans-serif" }, label));
      x += fs * 9.5;
    }
    return g;
  }
  const bw = Math.min(w * 0.6, fs * 24), bh = fs * 0.9, x0 = (w - bw) / 2, H = fs * 4.2;
  const g = document.createElementNS(NS, "svg");
  g.setAttribute("viewBox", `0 0 ${w} ${H}`); g.setAttribute("width", w); g.setAttribute("height", H);
  const id = "orbgrad" + Math.random().toString(36).slice(2, 7);
  const lg = svg("linearGradient", { id, x1: 0, x2: 1, y1: 0, y2: 0 });
  spec.stops.forEach((c, i) => lg.append(svg("stop", { offset: i / (spec.stops.length - 1), "stop-color": c })));
  const defs = svg("defs"); defs.append(lg); g.append(defs);
  g.append(svg("text", { x: w / 2, y: fs * 1.0, "font-size": fs, fill: fg, "text-anchor": "middle", "font-family": "Arial, Helvetica, sans-serif" }, spec.title));
  g.append(svg("rect", { x: x0, y: fs * 1.4, width: bw, height: bh, fill: `url(#${id})`, stroke: fg, "stroke-width": Math.max(0.5, fs / 14) }));
  const ticks = [spec.lo, (spec.lo + spec.hi) / 2, spec.hi];
  ticks.forEach((t, i) => {
    const x = x0 + (i / 2) * bw;
    g.append(svg("line", { x1: x, x2: x, y1: fs * 1.4 + bh, y2: fs * 1.4 + bh + fs * 0.35, stroke: fg, "stroke-width": Math.max(0.5, fs / 14) }));
    g.append(svg("text", { x, y: fs * 1.4 + bh + fs * 1.35, "font-size": fs * 0.92, fill: fg, "text-anchor": "middle", "font-family": "Arial, Helvetica, sans-serif" }, signed(Number(t.toPrecision(3)), Math.abs(t) >= 10 ? 1 : 2)));
  });
  return g;
}
function orbColorBar() {
  const el = $("#orb-cbar");
  el.innerHTML = "";
  const spec = orbBarSpec();
  if (!spec) return;
  el.append(orbBarSvg(spec, Math.max(320, el.clientWidth || 600), 12, O.bg === "dark" ? "#dfe6ee" : "#222"));
}

// ------------------------------------------------------------------ export
function loadImg(src) { return new Promise((res, rej) => { const i = new Image(); i.onload = () => res(i); i.onerror = rej; i.src = src; }); }

async function orbPanelImage(p, wpx, hpx, bg) {
  // draw the same scene in an off-screen viewer at the export size
  const holder = h("div", { style: `position:fixed;left:-20000px;top:0;width:${wpx}px;height:${hpx}px` });
  document.body.append(holder);
  const v = $3Dmol.createViewer(holder, { backgroundColor: bg === "transparent" ? "white" : orbBackground(), antialias: true });
  if (bg === "transparent") v.setBackgroundColor(0xffffff, 0);
  orbDrawPanel(v, p.spec, h("div"));
  v.setView(p.v.getView());
  orbOpenSlab(v);
  v.render();
  await new Promise((r) => setTimeout(r, 60));
  const uri = v.pngURI();
  try { v.getCanvas().getContext("webgl2")?.getExtension("WEBGL_lose_context")?.loseContext(); } catch (_) { /* ignore */ }
  holder.remove();
  return uri;
}

async function orbExport(fmt) {
  if (!O.view || !O.viewers.length) { toast("Show orbitals, an ESP map, Bader charges or Δρ first", "warn"); return; }
  const wsel = $("#orb-width")?.value || "85", dpi = +($("#orb-dpi")?.value || 600);
  const box = $("#orb-panels").getBoundingClientRect();
  const n = O.viewers.length, cols = n <= 2 ? n : n <= 4 ? 2 : 3, rows = Math.ceil(n / cols);
  const cell0 = O.viewers[0].v.getCanvas().getBoundingClientRect();
  const aspect = cell0.height / cell0.width || 0.8;
  const ratio = window.devicePixelRatio || 1;
  const W = wsel === "screen" ? Math.round(box.width * 2) : Math.round((+wsel / 25.4) * dpi);
  const pxPerPt = wsel === "screen" ? 2 * 1.333 : dpi / 72;
  const fs = 7 * pxPerPt;                         // 7 pt text, as journals ask
  const cw = Math.floor(W / cols), ch = Math.round(cw * aspect);
  const capH = O.captions ? Math.round(fs * 1.9) : 0;
  const bar = orbBarSpec();
  const fg = O.bg === "dark" ? "#dfe6ee" : "#222222";
  const barSvg = bar ? orbBarSvg(bar, W, fs, fg) : null;
  const barH = barSvg ? +barSvg.getAttribute("height") : 0;
  const H = rows * (ch + capH) + barH;
  busy(true);
  try {
    const imgs = [];
    for (const p of O.viewers) imgs.push(await orbPanelImage(p, Math.round(cw / ratio), Math.round(ch / ratio), O.bg));
    const bgFill = O.bg === "transparent" ? null : orbBackground();
    const base = `${O.view}_${new Date().toISOString().slice(0, 10)}`;
    if (fmt === "svg") {
      const NS = "http://www.w3.org/2000/svg";
      const root = document.createElementNS(NS, "svg");
      const mmW = wsel === "screen" ? null : +wsel;
      root.setAttribute("xmlns", NS);
      root.setAttribute("viewBox", `0 0 ${W} ${H}`);
      if (mmW) { root.setAttribute("width", `${mmW}mm`); root.setAttribute("height", `${(mmW * H / W).toFixed(2)}mm`); }
      if (bgFill) root.append(svg("rect", { x: 0, y: 0, width: W, height: H, fill: bgFill }));
      O.viewers.forEach((p, i) => {
        const x = (i % cols) * cw, y = Math.floor(i / cols) * (ch + capH);
        const im = document.createElementNS(NS, "image");
        im.setAttribute("x", x); im.setAttribute("y", y); im.setAttribute("width", cw); im.setAttribute("height", ch);
        im.setAttribute("href", imgs[i]);
        root.append(im);
        if (capH) root.append(svg("text", { x: x + cw / 2, y: y + ch + fs * 1.2, "font-size": fs, fill: fg, "text-anchor": "middle", "font-family": "Arial, Helvetica, sans-serif" }, orbCaption(p.spec)));
      });
      if (barSvg) { const g = svg("g", { transform: `translate(0 ${H - barH})` }); [...barSvg.childNodes].forEach((c) => g.append(c)); root.append(g); }
      const text = new XMLSerializer().serializeToString(root);
      saveFile(`${base}.svg`, btoa(unescape(encodeURIComponent(text))));
    } else {
      const c = h("canvas", { width: W, height: H });
      const g = c.getContext("2d");
      if (bgFill) { g.fillStyle = bgFill; g.fillRect(0, 0, W, H); }
      for (let i = 0; i < imgs.length; i++) {
        const x = (i % cols) * cw, y = Math.floor(i / cols) * (ch + capH);
        g.drawImage(await loadImg(imgs[i]), x, y, cw, ch);
        if (capH) {
          g.fillStyle = fg; g.font = `${fs}px Arial, Helvetica, sans-serif`; g.textAlign = "center";
          g.fillText(orbCaption(O.viewers[i].spec), x + cw / 2, y + ch + fs * 1.2);
        }
      }
      if (barSvg) {
        barSvg.setAttribute("xmlns", "http://www.w3.org/2000/svg");
        const url = "data:image/svg+xml;base64," + btoa(unescape(encodeURIComponent(new XMLSerializer().serializeToString(barSvg))));
        g.drawImage(await loadImg(url), 0, H - barH, W, barH);
      }
      const b64 = await orbPngWithDpi(c, wsel === "screen" ? 144 : dpi);
      saveFile(`${base}.png`, b64);
    }
  } finally { busy(false); }
}

// PNG with a pHYs chunk so Word and journals see the right print size
async function orbPngWithDpi(canvas, dpi) {
  const blob = await new Promise((r) => canvas.toBlob(r, "image/png"));
  const bytes = new Uint8Array(await blob.arrayBuffer());
  const ppm = Math.round(dpi / 0.0254);
  const chunk = new Uint8Array(21);
  const dv = new DataView(chunk.buffer);
  dv.setUint32(0, 9); chunk.set([112, 72, 89, 115], 4); dv.setUint32(8, ppm); dv.setUint32(12, ppm); chunk[16] = 1;
  dv.setUint32(17, crc32(chunk.subarray(4, 17)));
  const out = new Uint8Array(bytes.length + 21);
  out.set(bytes.subarray(0, 33)); out.set(chunk, 33); out.set(bytes.subarray(33), 54);
  let s = "";
  for (let i = 0; i < out.length; i += 0x8000) s += String.fromCharCode.apply(null, out.subarray(i, i + 0x8000));
  return btoa(s);
}
function crc32(buf) {
  let c, crc = 0xffffffff;
  for (let n = 0; n < buf.length; n++) {
    c = (crc ^ buf[n]) & 0xff;
    for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
    crc = (crc >>> 8) ^ c;
  }
  return (crc ^ 0xffffffff) >>> 0;
}

// ------------------------------------------------------------------ start
async function startOrbitals() {
  orbInstallTab();
  try { O.caps = await api("/api/volumes/capabilities", undefined, { quiet: true }); } catch (_) { O.caps = {}; }
  orbRender();
}
// deferred script: runs before DOMContentLoaded, after the page (and studio.js) are parsed
window.addEventListener("DOMContentLoaded", () => setTimeout(() => startOrbitals().catch(() => {}), 0));
