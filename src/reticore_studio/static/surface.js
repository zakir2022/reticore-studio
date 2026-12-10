/* Reticore Studio: the Surface tab.
 *
 * Work functions from slab potentials (VASP LOCPOT, cube files from QE
 * pp.x, QE average.x output), band-alignment diagrams for several
 * materials, and the input lines for a work-function run. Loaded after
 * studio.js and uses its helpers (h, $, api, toast, modal, saveFile, svg,
 * ticks, fmt, structure, setModel).
 */
"use strict";

const SF = {
  res: null,               // last work-function result
  file: null,              // last potential file name
  mats: [],                // band-alignment rows
  align: null,             // last band-alignment result
  flags: null,
};

const SF_COLORS = {
  planar: "#33b8a5", macro: "#e9a23b", vac: "#9fb3c8", ef: "#e0605b",
  vb: "#3b82c4", cb: "#c0563f", metal: "#e9a23b", redox: "#57c27a",
  text: "#1a1a1a", muted: "#5f5f5f", grid: "#d8d8d8", bg: "#ffffff", slab: "rgba(51,184,165,.08)",
};

// ------------------------------------------------------------------ small helpers
const sfBtn = (label, fn, primary = false) =>
  h("button", { class: `btn small ${primary ? "primary" : ""}`, onclick: () => Promise.resolve().then(fn).catch(() => {}) }, label);
const sfField = (label, input, hint) =>
  h("div", { class: "field" }, h("label", { title: hint || "" }, label), input);
const sfSel = (id, options, value) => {
  const s = h("select", { id });
  for (const [v, l] of options) s.append(h("option", { value: v, selected: v === value }, l));
  return s;
};
const sfNum = (id, value = "", placeholder = "") => h("input", { id, type: "number", step: "any", value, placeholder });
const sfVal = (id) => { const v = $(`#${id}`).value.trim(); return v === "" ? null : +v; };
const b64text = (s) => btoa(unescape(encodeURIComponent(s)));
const sfKv = (rows) => {
  const kv = h("div", { class: "kv" });
  for (const [k, v] of rows) kv.append(h("div", {}, k), h("div", {}, v == null ? "–" : v));
  return kv;
};
function sfPick(accept = "") {
  return new Promise((resolve) => {
    const i = h("input", { type: "file", accept, style: "display:none" });
    i.addEventListener("change", () => { resolve(i.files[0] || null); i.remove(); });
    document.body.append(i); i.click();
  });
}
async function sfCopy(text) {
  try { await navigator.clipboard.writeText(text); }
  catch (e) {
    const ta = h("textarea", { style: "position:fixed;left:-9999px" }); ta.value = text;
    document.body.append(ta); ta.select(); document.execCommand("copy"); ta.remove();
  }
  toast("Copied to the clipboard");
}

// Save an SVG chart as .svg or as a 3x PNG
async function sfSaveChart(el, stem, kind) {
  const clone = el.cloneNode(true);
  const vb = el.viewBox.baseVal;
  clone.setAttribute("xmlns", SVGNS);
  clone.setAttribute("width", vb.width); clone.setAttribute("height", vb.height);
  const text = new XMLSerializer().serializeToString(clone);
  if (kind === "svg") { await saveFile(`${stem}.svg`, b64text(text)); return; }
  const img = new Image();
  await new Promise((ok, fail) => { img.onload = ok; img.onerror = fail; img.src = "data:image/svg+xml;base64," + b64text(text); });
  const k = 3, c = h("canvas", { width: vb.width * k, height: vb.height * k });
  const g = c.getContext("2d"); g.scale(k, k); g.drawImage(img, 0, 0);
  await saveFile(`${stem}.png`, c.toDataURL("image/png").split(",")[1]);
}

// ------------------------------------------------------------------ tab
function buildSurfaceTab() {
  const tabs = $("#tabs");
  if (!tabs || $("#tab-surface")) return;
  const b = h("button", { "data-tab": "surface" }, "Surface");
  b.addEventListener("click", () => showTab("surface"));
  tabs.append(b);
  const pane = h("section", { class: "tab", id: "tab-surface" });
  $("#side").append(pane);

  pane.append(h("div", { class: "section" },
    h("h3", {}, "Work function"),
    h("div", { class: "small muted" },
      "Open the electrostatic potential of a slab: a VASP LOCPOT written with LVHAR = .TRUE., a cube file from QE pp.x (plot_num = 11), or the avg.dat from QE average.x."),
    sfField("Fermi level E_F (eV)", sfNum("sf-ef", "", "from the same run"), "E-fermi in OUTCAR, or 'the Fermi energy is' in the pw.x output"),
    h("div", { class: "btn-row", style: "margin-top:0" }, sfBtn("Read E_F from OUTCAR / pw.x output…", sfReadFermi)),
    h("details", { style: "margin-top:6px" }, h("summary", { class: "muted small" }, "Axis, units and averaging"),
      sfField("Surface normal", sfSel("sf-axis", [["auto", "auto (largest vacuum)"], ["a", "a"], ["b", "b"], ["c", "c"]], "auto")),
      sfField("Units in the file", sfSel("sf-unit", [["auto", "auto (LOCPOT eV, cube/avg Ry)"], ["eV", "eV"], ["Ry", "Ry"], ["Ha", "Hartree"]], "auto")),
      sfField("Window λ (Å)", sfNum("sf-win", "", "auto: layer spacing"), "Running-average length: the period of the atomic layers"),
      sfField("Second window (Å)", sfNum("sf-win2", "", "optional"), "For an interface between two materials with different layer spacings")),
    h("div", { class: "btn-row" }, sfBtn("Open potential file…", sfOpenPotential, true), sfBtn("Recalculate", sfRecalc)),
    h("div", { id: "sf-wf" })));

  pane.append(h("div", { class: "section" },
    h("h3", {}, "Band alignment"),
    h("div", { class: "small muted" },
      "Band edges against the vacuum level (eV, negative), or a metal's work function, for several materials. Gives band offsets, the heterojunction type and Schottky barriers."),
    h("div", { id: "sf-mats" }),
    h("div", { class: "btn-row" },
      sfBtn("Add semiconductor", () => sfAddMat({ kind: "semiconductor" })),
      sfBtn("Add metal", () => sfAddMat({ kind: "metal" }))),
    sfField("Water redox levels", h("input", { type: "checkbox", id: "sf-redox" })),
    sfField("pH", sfNum("sf-ph", 0)),
    h("div", { class: "btn-row" }, sfBtn("Draw alignment", sfAlign, true)),
    h("div", { id: "sf-align" })));

  pane.append(h("div", { class: "section" },
    h("h3", {}, "Input for a work-function run"),
    h("div", { class: "small muted" },
      "Lines to add to a slab calculation so it writes the potential and corrects the slab dipole. The dipole centre is taken from the loaded slab."),
    sfField("Program", sfSel("sf-prog", [["vasp", "VASP"], ["qe", "Quantum ESPRESSO"]], "vasp")),
    h("div", { class: "btn-row" }, sfBtn("Write input lines", sfFlags, true)),
    h("div", { id: "sf-flags" })));

  renderMats();
}

// ------------------------------------------------------------------ work function
async function sfReadFermi() {
  const f = await sfPick();
  if (!f) return;
  const fd = new FormData(); fd.append("file", f);
  const r = await api("/api/surface/fermi", fd);
  $("#sf-ef").value = r.efermi;
  toast(`E_F = ${fmt(r.efermi, 4)} eV from ${f.name}${r.dipole ? " (dipole correction on)" : ""}`);
  if (r.note) toast(r.note, "warn");
  if (SF.res) await sfRecalc();
}

async function sfOpenPotential() {
  const f = await sfPick();
  if (!f) return;
  const fd = new FormData();
  fd.append("file", f);
  fd.append("unit", $("#sf-unit").value);
  fd.append("axis", $("#sf-axis").value);
  for (const [k, id] of [["efermi", "sf-ef"], ["window", "sf-win"], ["window2", "sf-win2"]]) fd.append(k, $(`#${id}`).value.trim());
  SF.res = await api("/api/surface/potential", fd);
  SF.file = f.name;
  if (!$("#sf-win").value && SF.res.window) $("#sf-win").placeholder = `auto: ${fmt(SF.res.window, 3)}`;
  renderWf();
}

async function sfRecalc() {
  if (!SF.res) { toast("Open a potential file first", "warn"); return; }
  const r = SF.res;
  const out = await api("/api/surface/analyse", {
    z: r.z, planar: r.planar, length: r.length, efermi: sfVal("sf-ef"),
    window: sfVal("sf-win"), window2: sfVal("sf-win2"), atoms_z: r.atoms_z, area: r.area,
  });
  SF.res = { ...r, ...out, notes: [...(out.notes || [])] };
  renderWf();
}

function renderWf() {
  const box = $("#sf-wf"), r = SF.res;
  box.innerHTML = "";
  if (!r) return;
  const chart = wfChart(r);
  box.append(h("div", { class: "small muted", style: "margin-top:8px" }, `${SF.file} · ${r.source || ""} · normal along ${r.axis || "c"}`), chart);
  const rows = [];
  for (const p of r.plateaus) {
    rows.push([`Vacuum, ${p.side}`, `${fmt(p.level, 3)} eV`]);
    if (p.work_function != null) rows.push([h("b", {}, `Φ, ${p.side}`), h("b", {}, `${fmt(p.work_function, 3)} eV`)]);
  }
  rows.push(["Fermi level", r.efermi == null ? "not given: enter E_F above" : `${fmt(r.efermi, 3)} eV`]);
  if (r.dipole_step != null) rows.push(["Dipole step ΔV", `${fmt(r.dipole_step, 3)} eV`]);
  if (r.dipole_moment) rows.push(["Slab dipole", `${fmt(r.dipole_moment.debye, 3)} D (${fmt(r.dipole_moment.eA, 4)} e·Å per cell)`]);
  if (r.window) rows.push(["Window λ", `${fmt(r.window, 3)} Å${r.window2 ? ` and ${fmt(r.window2, 3)} Å` : ""}`]);
  if (r.slab) rows.push(["Vacuum gap", `${fmt(r.slab.vacuum, 1)} Å`]);
  box.append(sfKv(rows));
  if (r.plateaus.length === 2) box.append(h("div", { class: "small muted", style: "margin-top:4px" }, `Top face: the side facing +${r.axis || "c"}.`));
  if (r.notes && r.notes.length) box.append(h("ul", { class: "small muted", style: "margin:6px 0 0 16px;padding:0" }, ...r.notes.map((n) => h("li", {}, n))));
  const stem = (SF.file || "potential").replace(/\.[^.]+$/, "");
  box.append(h("div", { class: "btn-row" },
    sfBtn("Save PNG", () => sfSaveChart(chart, `${stem}_work_function`, "png")),
    sfBtn("Save SVG", () => sfSaveChart(chart, `${stem}_work_function`, "svg")),
    sfBtn("Save CSV", () => sfSaveCsv(stem)),
    r.structure ? sfBtn("Show slab in 3D", () => { setModel(r.structure); toast("Slab loaded in the viewer"); }) : null,
    sfBtn("Add to band alignment", sfAddFromWf)));
}

function sfSaveCsv(stem) {
  const r = SF.res;
  const lines = ["z_angstrom,planar_eV" + (r.macro ? ",macroscopic_eV" : "")];
  r.z.forEach((z, i) => lines.push([z, r.planar[i], ...(r.macro ? [r.macro[i]] : [])].join(",")));
  const head = [`# ${SF.file}`, `# E_F = ${r.efermi ?? ""} eV`,
    ...r.plateaus.map((p) => `# vacuum ${p.side}: ${p.level} eV, work function ${p.work_function ?? ""} eV`)];
  saveFile(`${stem}_planar_average.csv`, b64text([...head, ...lines].join("\n") + "\n"));
}

function sfAddFromWf() {
  const r = SF.res;
  const wf = r.plateaus.map((p) => p.work_function).filter((x) => x != null);
  if (!wf.length) { toast("Enter the Fermi level first", "warn"); return; }
  const body = h("div", { style: "max-width:420px" },
    h("p", { class: "small muted" }, "Add this slab as a metal (its work function), or as a semiconductor with band edges taken from the same calculation and shifted by the vacuum level."),
    sfField("Name", h("input", { id: "sf-add-name", value: (SF.file || "slab").replace(/\.[^.]+$/, "") })),
    sfField("Face", sfSel("sf-add-face", r.plateaus.map((p, i) => [String(i), p.side]), "0")),
    sfField("As", sfSel("sf-add-kind", [["metal", "metal (Φ)"], ["semiconductor", "semiconductor (VBM, CBM)"]], "metal")),
    sfField("VBM in this run (eV)", sfNum("sf-add-vbm", "", "same reference as E_F")),
    sfField("CBM in this run (eV)", sfNum("sf-add-cbm", "", "same reference as E_F")));
  modal("Add to band alignment", body, [["Add", () => {
    const p = r.plateaus[+$("#sf-add-face").value], name = $("#sf-add-name").value || "slab";
    if ($("#sf-add-kind").value === "metal") {
      if (p.work_function == null) { toast("No work function for that face", "warn"); return false; }
      sfAddMat({ name, kind: "metal", wf: +p.work_function.toFixed(3) });
    } else {
      const v = sfVal("sf-add-vbm"), c = sfVal("sf-add-cbm");
      if (v == null || c == null) { toast("Enter the VBM and CBM from the same run", "warn"); return false; }
      sfAddMat({ name, kind: "semiconductor", vbm: +(v - p.level).toFixed(3), cbm: +(c - p.level).toFixed(3) });
    }
    toast(`Added ${name} to the band alignment`);
  }], ["Cancel", null]]);
}

function wfChart(r) {
  const W = 380, H = 250, L = 46, R = 10, T = 14, B = 34;
  const x0 = 0, x1 = r.length;
  let lo = Math.min(...r.planar), hi = Math.max(...r.planar);
  if (r.efermi != null) { lo = Math.min(lo, r.efermi); hi = Math.max(hi, r.efermi); }
  const pad = (hi - lo) * 0.06 || 1; lo -= pad; hi += pad;
  const X = (x) => L + ((x - x0) / (x1 - x0)) * (W - L - R);
  const Y = (y) => T + (1 - (y - lo) / (hi - lo)) * (H - T - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "sf-chart", "font-family": "Segoe UI, system-ui, sans-serif", "font-size": "10" });
  s.append(svg("rect", { x: 0, y: 0, width: W, height: H, fill: SF_COLORS.bg }));
  // slab region
  if (r.slab) {
    const a = r.slab.bottom, b = r.slab.top;
    const band = (u, v) => s.append(svg("rect", { x: X(u), y: T, width: Math.max(0, X(v) - X(u)), height: H - T - B, fill: SF_COLORS.slab }));
    if (b >= a) band(a, b); else { band(a, x1); band(x0, b); }
  }
  for (const t of ticks(lo, hi, 6)) s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), stroke: SF_COLORS.grid }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end", fill: SF_COLORS.muted }, t));
  for (const t of ticks(x0, x1, 6)) s.append(svg("text", { x: X(t), y: H - B + 13, "text-anchor": "middle", fill: SF_COLORS.muted }, t));
  s.append(svg("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, stroke: SF_COLORS.muted }), svg("line", { x1: L, x2: L, y1: T, y2: H - B, stroke: SF_COLORS.muted }));
  s.append(svg("text", { x: (L + W - R) / 2, y: H - 4, "text-anchor": "middle", fill: SF_COLORS.muted }, "distance along the surface normal (Å)"));
  s.append(svg("text", { x: 11, y: (T + H - B) / 2, transform: `rotate(-90 11 ${(T + H - B) / 2})`, "text-anchor": "middle", fill: SF_COLORS.muted }, "potential energy (eV)"));
  // atom heights
  for (const z of r.atoms_z || []) s.append(svg("line", { x1: X(z), x2: X(z), y1: H - B, y2: H - B - 5, stroke: SF_COLORS.muted }));
  const line = (ys, color, width, dash) => {
    const d = ys.map((y, i) => `${i ? "L" : "M"}${X(r.z[i]).toFixed(1)},${Y(y).toFixed(1)}`).join("");
    s.append(svg("path", { d, fill: "none", stroke: color, "stroke-width": width, ...(dash ? { "stroke-dasharray": dash } : {}) }));
  };
  line(r.planar, SF_COLORS.planar, 1.3);
  if (r.macro) line(r.macro, SF_COLORS.macro, 1.6);
  // Fermi level
  if (r.efermi != null) {
    s.append(svg("line", { x1: L, x2: W - R, y1: Y(r.efermi), y2: Y(r.efermi), stroke: SF_COLORS.ef, "stroke-dasharray": "5 3", "stroke-width": 1.2 }));
    s.append(svg("text", { x: W - R - 2, y: Y(r.efermi) + 12, "text-anchor": "end", fill: SF_COLORS.ef }, `E_F = ${r.efermi.toFixed(2)} eV`));
  }
  // vacuum plateaus and Φ arrows
  r.plateaus.forEach((p, k) => {
    const segs = p.end >= p.start ? [[p.start, p.end]] : [[p.start, x1], [x0, p.end]];
    for (const [u, v] of segs) s.append(svg("line", { x1: X(u), x2: X(v), y1: Y(p.level), y2: Y(p.level), stroke: SF_COLORS.vac, "stroke-width": 2.4 }));
    const [u, v] = segs.reduce((a, b) => (b[1] - b[0] > a[1] - a[0] ? b : a));
    const xm = X((u + v) / 2);
    s.append(svg("text", { x: xm, y: Y(p.level) - 6, "text-anchor": "middle", fill: SF_COLORS.text, stroke: SF_COLORS.bg, "stroke-width": 3, "paint-order": "stroke" }, `V_vac = ${p.level.toFixed(2)} eV`));
    if (p.work_function != null && r.efermi != null) {
      const ya = Y(p.level) + 3, yb = Y(r.efermi) - 3;
      s.append(svg("line", { x1: xm, x2: xm, y1: ya, y2: yb, stroke: SF_COLORS.text, "stroke-width": 1 }));
      s.append(svg("path", { d: `M${xm - 3},${ya + 5}L${xm},${ya}L${xm + 3},${ya + 5}M${xm - 3},${yb - 5}L${xm},${yb}L${xm + 3},${yb - 5}`, fill: "none", stroke: SF_COLORS.text }));
      const right = xm > W * 0.62;
      s.append(svg("text", { x: right ? xm - 5 : xm + 5, y: (ya + yb) / 2 + 4, "text-anchor": right ? "end" : "start", fill: SF_COLORS.text, "font-weight": "600", "font-size": "11", stroke: SF_COLORS.bg, "stroke-width": 3, "paint-order": "stroke" }, `Φ = ${p.work_function.toFixed(2)} eV`));
    }
  });
  // legend
  const lg = [["planar average", SF_COLORS.planar], ...(r.macro ? [["macroscopic average", SF_COLORS.macro]] : []), ["vacuum level", SF_COLORS.vac]];
  lg.forEach(([label, c], i) => {
    const y = H - B - 40 + i * 12;
    s.append(svg("line", { x1: L + 8, x2: L + 22, y1: y, y2: y, stroke: c, "stroke-width": 2 }), svg("text", { x: L + 26, y: y + 3, fill: SF_COLORS.muted }, label));
  });
  return s;
}

// ------------------------------------------------------------------ band alignment
function sfAddMat(m) {
  SF.mats.push({ name: m.name || (m.kind === "metal" ? `Metal ${SF.mats.length + 1}` : `Material ${SF.mats.length + 1}`), kind: m.kind, vbm: m.vbm ?? "", cbm: m.cbm ?? "", wf: m.wf ?? "" });
  renderMats();
}
function renderMats() {
  const box = $("#sf-mats");
  if (!box) return;
  box.innerHTML = "";
  if (!SF.mats.length) { box.append(h("div", { class: "small muted", style: "margin-top:6px" }, "No materials yet. Add them below, or use ‘Add to band alignment’ after a work-function run.")); return; }
  const t = h("table", { class: "list sf-mats" }, h("thead", {}, h("tr", {}, h("th", {}, "Name"), h("th", {}, "VBM"), h("th", {}, "CBM / Φ"), h("th", {}, ""))));
  const tb = h("tbody");
  SF.mats.forEach((m, i) => {
    const set = (k) => (e) => { m[k] = e.target.value; };
    const name = h("input", { value: m.name, oninput: set("name") });
    let c2, c3;
    if (m.kind === "metal") {
      c2 = h("td", { class: "muted small" }, "metal");
      c3 = h("td", {}, h("input", { type: "number", step: "any", value: m.wf, placeholder: "Φ (eV)", oninput: set("wf") }));
    } else {
      c2 = h("td", {}, h("input", { type: "number", step: "any", value: m.vbm, placeholder: "VBM", oninput: set("vbm") }));
      c3 = h("td", {}, h("input", { type: "number", step: "any", value: m.cbm, placeholder: "CBM", oninput: set("cbm") }));
    }
    tb.append(h("tr", {}, h("td", {}, name), c2, c3, h("td", {}, h("button", { class: "btn small", title: "Remove", onclick: () => { SF.mats.splice(i, 1); renderMats(); } }, "×"))));
  });
  t.append(tb);
  box.append(h("div", { class: "small muted", style: "margin-top:6px" }, "eV against vacuum: band edges negative, work function positive."), t);
}

async function sfAlign() {
  if (!SF.mats.length) { toast("Add at least one material", "warn"); return; }
  const mats = SF.mats.map((m) => (m.kind === "metal" ? { name: m.name, kind: "metal", wf: m.wf === "" ? null : +m.wf } : { name: m.name, kind: "semiconductor", vbm: m.vbm === "" ? null : +m.vbm, cbm: m.cbm === "" ? null : +m.cbm }));
  if (mats.some((m) => (m.kind === "metal" ? m.wf == null : m.vbm == null || m.cbm == null))) { toast("Fill in every energy", "warn"); return; }
  SF.align = await api("/api/surface/alignment", { materials: mats, pH: $("#sf-redox").checked ? +$("#sf-ph").value : null });
  renderAlign();
}

function renderAlign() {
  const box = $("#sf-align"), r = SF.align;
  box.innerHTML = "";
  if (!r) return;
  const chart = alignChart(r);
  box.append(chart);
  const t = h("table", { class: "list" }, h("thead", {}, h("tr", {}, h("th", {}, "Pair"), h("th", {}, "Offsets (eV)"), h("th", {}, "Junction"))));
  const tb = h("tbody");
  for (const p of r.pairs) {
    let off = "";
    if (p.kind === "heterojunction") off = `ΔEv ${fmt(p.dEv, 2)}, ΔEc ${fmt(p.dEc, 2)}`;
    else if (p.kind === "schottky") off = `Φn ${fmt(p.phi_n, 2)}, Φp ${fmt(p.phi_p, 2)}`;
    else off = `ΔΦ ${fmt(p.dwf, 2)}`;
    tb.append(h("tr", {}, h("td", {}, `${p.a} / ${p.b}`), h("td", {}, off), h("td", { class: "small" }, p.type ? h("b", {}, `Type ${p.type}: `) : null, p.detail)));
  }
  t.append(tb);
  if (r.pairs.length) box.append(h("div", { style: "margin-top:6px" }, t));
  const semis = r.materials.filter((m) => m.kind === "semiconductor");
  if (semis.length) box.append(sfKv(semis.map((m) => [m.name, `gap ${fmt(m.gap, 2)} eV · IP ${fmt(m.ip, 2)} · EA ${fmt(m.ea, 2)}${m.splits_water != null ? (m.splits_water ? " · straddles both water levels" : " · does not straddle both water levels") : ""}`])));
  if (r.notes.length) box.append(h("div", { class: "small muted", style: "margin-top:6px" }, r.notes.join(" ")));
  const csv = () => {
    const rows = ["name,kind,vbm_eV,cbm_eV,gap_eV,work_function_eV", ...r.materials.map((m) => [m.name, m.kind, m.vbm ?? "", m.cbm ?? "", m.gap ?? "", m.wf ?? ""].join(","))];
    saveFile("band_alignment.csv", b64text(rows.join("\n") + "\n"));
  };
  box.append(h("div", { class: "btn-row" }, sfBtn("Save PNG", () => sfSaveChart(chart, "band_alignment", "png")), sfBtn("Save SVG", () => sfSaveChart(chart, "band_alignment", "svg")), sfBtn("Save CSV", csv)));
}

function alignChart(r) {
  const mats = r.materials, n = mats.length;
  const W = 380, H = 270, L = 40, R = r.redox ? 58 : 10, T = 18, B = 40;
  const ys = [0];
  for (const m of mats) m.kind === "metal" ? ys.push(m.ef) : ys.push(m.vbm, m.cbm);
  if (r.redox) ys.push(...Object.values(r.redox));
  let lo = Math.min(...ys) - 1.2, hi = 0.3;
  const Y = (y) => T + (1 - (y - lo) / (hi - lo)) * (H - T - B);
  const slot = (W - L - R) / Math.max(n, 1), bw = Math.min(64, slot * 0.62);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "sf-chart", "font-family": "Segoe UI, system-ui, sans-serif", "font-size": "10" });
  s.append(svg("rect", { x: 0, y: 0, width: W, height: H, fill: SF_COLORS.bg }));
  for (const t of ticks(lo, hi, 6)) s.append(svg("line", { x1: L, x2: W - R, y1: Y(t), y2: Y(t), stroke: SF_COLORS.grid }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end", fill: SF_COLORS.muted }, t));
  s.append(svg("line", { x1: L, x2: L, y1: T, y2: H - B, stroke: SF_COLORS.muted }));
  s.append(svg("text", { x: 11, y: (T + H - B) / 2, transform: `rotate(-90 11 ${(T + H - B) / 2})`, "text-anchor": "middle", fill: SF_COLORS.muted }, "energy vs vacuum (eV)"));
  s.append(svg("line", { x1: L, x2: W - R, y1: Y(0), y2: Y(0), stroke: SF_COLORS.vac, "stroke-dasharray": "4 3" }), svg("text", { x: L + 4, y: Y(0) - 4, fill: SF_COLORS.vac }, "vacuum level"));
  if (r.redox) {
    for (const [lab, e] of Object.entries(r.redox)) {
      s.append(svg("line", { x1: L, x2: W - R, y1: Y(e), y2: Y(e), stroke: SF_COLORS.redox, "stroke-dasharray": "6 3" }));
      s.append(svg("text", { x: W - R + 3, y: Y(e) + 3, fill: SF_COLORS.redox }, lab));
    }
    s.append(svg("text", { x: W - R + 3, y: H - B + 14, fill: SF_COLORS.muted }, `pH ${r.pH}`));
  }
  const maxc = Math.max(4, Math.floor(slot / 5.6));
  const halo = { stroke: SF_COLORS.bg, "stroke-width": 3, "paint-order": "stroke" };
  mats.forEach((m, i) => {
    const cx = L + slot * (i + 0.5), xa = cx - bw / 2;
    if (m.kind === "metal") {
      s.append(svg("rect", { x: xa, y: Y(m.ef), width: bw, height: Y(lo) - Y(m.ef), fill: SF_COLORS.metal, "fill-opacity": 0.22 }));
      s.append(svg("line", { x1: xa, x2: xa + bw, y1: Y(m.ef), y2: Y(m.ef), stroke: SF_COLORS.metal, "stroke-width": 2.5 }));
      s.append(svg("text", { x: cx, y: Y(m.ef) - 5, "text-anchor": "middle", fill: SF_COLORS.text, ...halo }, `E_F ${m.ef.toFixed(2)}`));
      s.append(svg("text", { x: cx, y: (Y(m.ef) + Y(0)) / 2 + 3, "text-anchor": "middle", fill: SF_COLORS.muted }, `Φ ${m.wf.toFixed(2)}`));
    } else {
      s.append(svg("rect", { x: xa, y: Y(m.vbm), width: bw, height: Y(lo) - Y(m.vbm), fill: SF_COLORS.vb, "fill-opacity": 0.55 }));
      s.append(svg("rect", { x: xa, y: Y(0), width: bw, height: Y(m.cbm) - Y(0), fill: SF_COLORS.cb, "fill-opacity": 0.5 }));
      s.append(svg("text", { x: cx, y: Y(m.cbm) - 4, "text-anchor": "middle", fill: SF_COLORS.text }, m.cbm.toFixed(2)));
      s.append(svg("text", { x: cx, y: Y(m.vbm) + 12, "text-anchor": "middle", fill: SF_COLORS.text }, m.vbm.toFixed(2)));
      s.append(svg("text", { x: cx, y: (Y(m.vbm) + Y(m.cbm)) / 2 + 3, "text-anchor": "middle", fill: SF_COLORS.text, ...halo }, `${m.gap.toFixed(2)} eV`));
    }
    s.append(svg("text", { x: cx, y: H - B + 14, "text-anchor": "middle", fill: SF_COLORS.text }, m.name.length > maxc ? m.name.slice(0, maxc - 1) + "…" : m.name));
  });
  s.append(svg("text", { x: (L + W - R) / 2, y: H - 6, "text-anchor": "middle", fill: SF_COLORS.muted }, "blue: valence band · red: conduction band · amber: metal"));
  return s;
}

// ------------------------------------------------------------------ input flags
async function sfFlags() {
  const body = { program: $("#sf-prog").value, axis: $("#sf-axis").value };
  if (S.model && S.model.natoms) body.structure = structure();
  SF.flags = await api("/api/surface/flags", body);
  const box = $("#sf-flags"), r = SF.flags;
  box.innerHTML = "";
  if (r.vacuum != null) box.append(h("div", { class: "small muted", style: "margin-top:6px" }, `Slab centre ${fmt(r.centre, 4)} along ${r.axis}; vacuum ${fmt(r.vacuum, 1)} Å.`));
  for (const [name, text] of Object.entries(r.files)) {
    box.append(h("h4", { style: "margin:10px 0 4px" }, name), h("pre", { class: "code" }, text), h("div", { class: "btn-row", style: "margin-top:2px" }, sfBtn("Copy", () => sfCopy(text))));
  }
  box.append(h("ul", { class: "small muted", style: "margin:6px 0 0 16px;padding:0" }, ...r.notes.map((n) => h("li", {}, n))));
}

window.addEventListener("DOMContentLoaded", buildSurfaceTab);
