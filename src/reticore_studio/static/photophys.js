/* Reticore Studio: the Excited states tab.
 *
 * A guided ISC/RISC study in five steps: Gaussian S0/S1/T1 optimisations
 * and frequencies, the Hessian handoff to ORCA, ORCA SOC-TD-DFT couplings,
 * ORCA_ESD rates, and a Jablonski diagram with PNG/SVG export. Loaded after
 * studio.js and uses its helpers ($, h, api, toast, field, saveFile, fmt).
 */
"use strict";

const X = {
  opts: null, step: 1,
  gfiles: {},          // role -> File  (s0, s1, t1, s0_log, s1_log, t1_log)
  handoff: null,       // /api/isc/handoff result
  soc: {},             // "T1" | "S1" -> parsed SOC output
  rates: {},           // role -> combined rate result
  preview: null, previewSel: null,
  diagram: null,       // numbers currently drawn
};

const XREFS = [
  ["ORCA 6.1 manual, Excited State Dynamics (ESD): fluorescence, phosphorescence and intersystem crossing rates", "https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/esd.html"],
  ["B. de Souza, F. Neese, R. Izsák, J. Chem. Phys. 148, 034104 (2018): fluorescence rates with the path integral approach", "https://doi.org/10.1063/1.5010895"],
  ["B. de Souza, G. Farias, F. Neese, R. Izsák, J. Chem. Theory Comput. 15, 1896 (2019): phosphorescence rates with TD-DFT and the path integral approach", "https://doi.org/10.1021/acs.jctc.8b00841"],
];

// ------------------------------------------------------------------ helpers
const xsec = (title, help, ...kids) => {
  const head = h("h3", { "data-help": help || "isc" }, title);
  return h("div", { class: "section" }, head, ...kids);
};
const xbtn = (label, fn, primary = false) => h("button", { class: `btn small ${primary ? "primary" : ""}`, onclick: () => Promise.resolve().then(fn).catch(() => {}) }, label);
const xin = (id, value, type = "number", extra = {}) => h("input", { id, type, value, step: "any", ...extra });
const xsel = (id, options, value, labels = {}) => {
  const s = h("select", { id });
  for (const o of options) s.append(h("option", { value: o, selected: o === value }, labels[o] || o));
  return s;
};
const sup = (n) => String(n).replace(/[-0-9]/g, (c) => "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"["-0123456789".indexOf(c)]);
function sci(x, d = 2) {
  if (x == null || !isFinite(x)) return "–";
  if (x === 0) return "0";
  const e = Math.floor(Math.log10(Math.abs(x)));
  if (e >= -2 && e <= 3) return Number(x.toPrecision(d + 1)).toString();
  return `${(x / 10 ** e).toFixed(d)} × 10${sup(e)}`;
}
const rateText = (k) => (k == null ? "–" : `${sci(k)} s⁻¹`);
function pick(accept = "", multiple = false) {
  return new Promise((resolve) => {
    const i = h("input", { type: "file", multiple, accept, style: "display:none" });
    i.addEventListener("change", () => { resolve([...i.files]); i.remove(); });
    document.body.append(i); i.click();
  });
}
function settings() {
  const v = (id) => $(`#${id}`).value;
  return {
    name: v("x-name"), charge: +v("x-charge"), functional: v("x-func"), basis: v("x-basis"),
    dispersion: $("#x-disp").checked, solvent: v("x-solv"), t1_method: v("x-t1"), nstates: +v("x-nstates"),
    nprocs: +v("x-nprocs"), mem_gb: +v("x-mem"), maxcore: +v("x-maxcore"), temperature: +v("x-temp"),
    herzberg_teller: $("#x-ht")?.checked || false, fluorescence: $("#x-fl")?.checked ?? true,
    phosphorescence: $("#x-ph")?.checked ?? true,
  };
}
function showFiles(box, files) {
  box.innerHTML = "";
  const names = Object.keys(files).filter((n) => !n.endsWith(".hess"));
  if (!X.previewSel || !names.includes(X.previewSel)) X.previewSel = names[0];
  const tabs = h("div", { class: "file-tabs" });
  const view = h("pre", { class: "code", style: "max-height:260px" }, files[X.previewSel]);
  for (const n of names) tabs.append(h("button", { class: n === X.previewSel ? "active" : "", onclick: () => { X.previewSel = n; showFiles(box, files); } }, n));
  box.append(tabs, view);
}
function stepBadge(n, done) {
  return h("span", { class: `badge ${done ? "ok" : "warn"}`, style: "margin-right:6px" }, done ? `✓ ${n}` : `${n}`);
}

// ------------------------------------------------------------------ panel
async function startExcited() {
  try { X.opts = await api("/api/isc/options", undefined, { quiet: true }); } catch (e) { return; }
  renderExcited();
}

function renderExcited() {
  const box = $("#tab-excited");
  if (!box || !X.opts) return;
  const d = X.opts.defaults;
  const keep = {};
  for (const el of box.querySelectorAll("input, select")) {
    if (!el.id) continue;
    if (el.type === "checkbox") keep[el.id] = el.checked;
    else if (el.value !== "") keep[el.id] = el.value;  // empty fields take the values from the steps
  }
  box.innerHTML = "";

  box.append(h("div", { class: "section" },
    h("h3", { "data-help": "isc" }, "ISC and RISC rates: Gaussian → ORCA"),
    h("div", { class: "small muted" },
      "S0, S1 and T1 are optimised in Gaussian, the Hessians go to ORCA, ORCA computes the S1–T1 spin–orbit coupling and the ESD rates, and the Studio draws the energy diagram. Work through the steps in order."),
    h("div", { style: "margin-top:6px" },
      stepBadge("1 Gaussian", !!X.gwritten), stepBadge("2 Handoff", !!X.handoff), stepBadge("3 SOC", !!(X.soc.T1 && X.soc.S1)),
      stepBadge("4 Rates", !!(X.rates.isc && X.rates.risc)), stepBadge("5 Diagram", !!X.diagram))));

  // step 1
  const s1 = xsec("1 · Level of theory and Gaussian inputs", "isc",
    h("div", { class: "small muted" }, "Uses the molecule in the viewer. The same functional and basis are written for ORCA later."),
    field("Job name", xin("x-name", S.model?.name ? S.model.name.replace(/[^A-Za-z0-9_.-]/g, "_").slice(0, 40) : d.name, "text")),
    field("Charge", xin("x-charge", d.charge)),
    field("Functional", xsel("x-func", X.opts.functionals, d.functional)),
    field("Basis set", xsel("x-basis", X.opts.bases, d.basis)),
    field("Dispersion (D3)", h("input", { type: "checkbox", id: "x-disp", checked: d.dispersion })),
    field("Solvent (PCM / CPCM)", xsel("x-solv", X.opts.solvents, d.solvent)),
    field("T1 from", xsel("x-t1", ["udft", "tddft"], d.t1_method, { udft: "unrestricted DFT (triplet)", tddft: "TD-DFT triplet root" })),
    field("Excited states", xin("x-nstates", d.nstates)),
    field("Cores", xin("x-nprocs", d.nprocs)),
    field("Gaussian memory (GB)", xin("x-mem", d.mem_gb)),
    field("ORCA maxcore (MB)", xin("x-maxcore", d.maxcore)),
    field("Temperature (K)", xin("x-temp", d.temperature)),
    h("div", { class: "btn-row" }, xbtn("Preview Gaussian inputs", () => writeGaussian(false)), xbtn("Save Gaussian job folder…", () => writeGaussian(true), true)),
    h("div", { id: "x-gprev" }));
  box.append(s1);

  // step 2
  const roles = [["s0", "S0 .fchk"], ["s1", "S1 .fchk"], ["t1", "T1 .fchk"], ["s0_log", "S0 .log"], ["s1_log", "S1 .log"], ["t1_log", "T1 .log"]];
  const slots = h("div", { class: "kv" });
  for (const [k, lab] of roles) slots.append(h("div", {}, lab), h("div", {}, X.gfiles[k] ? X.gfiles[k].name : h("span", { class: "muted" }, k.endsWith("log") ? "optional" : "needed")));
  const s2 = xsec("2 · Load Gaussian results, write ORCA SOC inputs", "isc",
    h("div", { class: "small muted" }, "Pick S0.fchk, S1.fchk, T1.fchk (from formchk) and the three .log files together. Files are matched by S0, S1 and T1 in their names. The Hessians are converted to ORCA .hess files, so ORCA needs no new frequency run."),
    h("div", { class: "btn-row" }, xbtn("Choose Gaussian files…", chooseGaussian, true), xbtn("Clear", () => { X.gfiles = {}; X.handoff = null; renderExcited(); })),
    h("div", { style: "margin-top:6px" }, slots),
    h("div", { class: "btn-row" }, xbtn("Check and save ORCA SOC folder…", runHandoff, true)),
    h("div", { id: "x-hand" }));
  box.append(s2);
  if (X.handoff) renderHandoff();

  // step 3
  const s3 = xsec("3 · Load ORCA SOC outputs, write ESD inputs", "isc",
    h("div", { class: "small muted" }, "Load 04_soc_T1geom.out and 04_soc_S1geom.out. The S1–T1 coupling is summed over the three triplet sublevels for ISC and averaged for RISC, as the ORCA manual prescribes."),
    h("div", { class: "btn-row" }, xbtn("Choose SOC outputs…", chooseSoc, true)),
    h("div", { id: "x-soc" }),
    field("Herzberg–Teller", h("input", { type: "checkbox", id: "x-ht", checked: d.herzberg_teller, title: "Three TD-DFT jobs per direction (TROOTSSL 1, 0, -1) with SOC derivatives. Slower; needed when the SOCME is small (< ~5 cm-1)." })),
    field("Fluorescence k_F", h("input", { type: "checkbox", id: "x-fl", checked: d.fluorescence })),
    field("Phosphorescence k_P", h("input", { type: "checkbox", id: "x-ph", checked: d.phosphorescence })),
    h("div", { class: "btn-row" }, xbtn("Preview ESD inputs", () => writeEsd(false)), xbtn("Save ORCA ESD folder…", () => writeEsd(true), true)),
    h("div", { id: "x-eprev" }));
  box.append(s3);
  renderSoc();

  // step 4
  const rl = [["isc", "k_ISC  S1 → T1", "05_isc_S1_to_T1.out"], ["risc", "k_RISC  T1 → S1", "06_risc_T1_to_S1.out"],
    ["fluorescence", "k_F  S1 → S0", "07_fluorescence_S1.out"], ["phosphorescence", "k_P  T1 → S0", "08_phosphorescence_T1.out"]];
  const rt = h("div", { class: "kv", style: "grid-template-columns:120px 1fr" });
  for (const [role, lab, file] of rl) {
    const r = X.rates[role];
    rt.append(h("div", {}, lab), h("div", {}, r ? `${rateText(r.rate)}  ` : h("span", { class: "muted" }, file), r ? h("span", { class: "muted small" }, `(${r.how})`) : ""));
  }
  const s4 = xsec("4 · Load ORCA ESD outputs", "isc",
    h("div", { class: "small muted" }, "Pick the .out files of step 3 together; they are matched by name. A file with three sublevel jobs is summed for ISC and averaged for RISC and phosphorescence."),
    h("div", { class: "btn-row" }, xbtn("Choose ESD outputs…", chooseEsd, true)),
    h("div", { style: "margin-top:6px" }, rt),
    h("div", { id: "x-rwarn" }));
  box.append(s4);

  // step 5
  const lv = X.handoff?.levels || {};
  const pre = (k, v) => (keep[k] !== undefined ? keep[k] : v);
  const s5 = xsec("5 · Energy diagram", "isc",
    h("div", { class: "small muted" }, "Filled in from the steps above; you can also type values from a paper or another program."),
    field("S1 (eV)", xin("x-dS1", pre("x-dS1", lv.S1_eV != null ? lv.S1_eV.toFixed(3) : ""))),
    field("T1 (eV)", xin("x-dT1", pre("x-dT1", lv.T1_eV != null ? lv.T1_eV.toFixed(3) : ""))),
    field("k_ISC (s⁻¹)", xin("x-dkisc", pre("x-dkisc", X.rates.isc ? X.rates.isc.rate.toExponential(3) : ""), "text")),
    field("k_RISC (s⁻¹)", xin("x-dkrisc", pre("x-dkrisc", X.rates.risc ? X.rates.risc.rate.toExponential(3) : ""), "text")),
    field("k_F (s⁻¹)", xin("x-dkf", pre("x-dkf", X.rates.fluorescence ? X.rates.fluorescence.rate.toExponential(3) : ""), "text")),
    field("k_P (s⁻¹)", xin("x-dkp", pre("x-dkp", X.rates.phosphorescence ? X.rates.phosphorescence.rate.toExponential(3) : ""), "text")),
    field("Title", xin("x-dtitle", pre("x-dtitle", X.handoff ? $("#x-name")?.value || "" : ""), "text")),
    h("div", { class: "btn-row" }, xbtn("Draw diagram", drawJablonski, true), xbtn("Fill with an example", exampleDiagram),
      xbtn("Enlarge", enlargeDiagram), xbtn("Save SVG…", () => exportDiagram("svg")), xbtn("Save PNG…", () => exportDiagram("png"))),
    h("div", { id: "x-diag", style: "margin-top:8px" }));
  box.append(s5);

  box.append(h("details", { class: "section" }, h("summary", { class: "muted small" }, "Method and references"),
    h("div", { class: "small", style: "margin-top:6px;line-height:1.5" },
      "Rates come from ORCA_ESD, which evaluates Fermi's golden rule with a path-integral correlation function in the harmonic approximation (Duschinsky rotation on). ",
      "DELE is the adiabatic electronic energy difference without zero-point energy, initial minus final state, each at its own geometry, so it is negative for RISC. ",
      "Everything is evaluated at the geometry of the final state. ",
      "The check under the diagram compares k_RISC with detailed balance, k_RISC ≈ (k_ISC / 3) · exp(−ΔE_ST / k_BT): the 1/3 is the three triplet sublevels."),
    ...XREFS.map(([t, u]) => h("div", { class: "cite-box" }, t, h("br"), h("a", { href: "#", onclick: (e) => { e.preventDefault(); openLink(u); } }, u)))));

  for (const [id, v] of Object.entries(keep)) { const el = $(`#${id}`, box); if (!el) continue; if (el.type === "checkbox") el.checked = v; else el.value = v; }
  if (typeof applyHelp === "function") applyHelp(box);
  if (X.diagram) drawJablonski({ quiet: true });
}
function openLink(u) {
  if (window.pywebview && window.pywebview.api && window.pywebview.api.open_url) window.pywebview.api.open_url(u);
  else window.open(u, "_blank", "noopener");
}

// ------------------------------------------------------------------ step 1
async function writeGaussian(save) {
  if (!needModel()) return;
  const r = await api("/api/isc/gaussian", { structure: structure(), settings: settings() });
  X.gwritten = true;
  showFiles($("#x-gprev"), r.files);
  for (const n of r.notes || []) $("#x-gprev").append(h("div", { class: "msg warn" }, n));
  if (save) await saveFile(r.filename, r.content_b64);
}

// ------------------------------------------------------------------ step 2
async function chooseGaussian() {
  const files = await pick(".fchk,.fch,.log,.out", true);
  for (const f of files) {
    const n = f.name.toLowerCase(), st = (n.match(/(s0|s1|t1)/) || [])[1];
    if (!st) { toast(`${f.name}: name it with S0, S1 or T1`, "warn"); continue; }
    X.gfiles[n.endsWith(".fchk") || n.endsWith(".fch") ? st : `${st}_log`] = f;
  }
  renderExcited();
}
async function runHandoff() {
  for (const k of ["s0", "s1", "t1"]) if (!X.gfiles[k]) { toast(`Load the ${k.toUpperCase()} .fchk file first`, "warn"); return; }
  const fd = new FormData();
  fd.append("settings", JSON.stringify(settings()));
  for (const [k, f] of Object.entries(X.gfiles)) fd.append(k, f);
  X.handoff = await api("/api/isc/handoff", fd);
  for (const k of ["x-dS1", "x-dT1"]) { const el = $(`#${k}`); if (el) el.value = ""; }
  if (X.handoff.charge !== undefined) $("#x-charge").value = X.handoff.charge;
  renderExcited();
  await saveFile(X.handoff.filename, X.handoff.content_b64);
}
function renderHandoff() {
  const r = X.handoff, lv = r.levels, out = $("#x-hand");
  out.innerHTML = "";
  const rows = [["S1 (adiabatic)", `${fmt(lv.S1_eV, 3)} eV`], ["T1 (adiabatic)", `${fmt(lv.T1_eV, 3)} eV`],
    ["ΔE_ST", `${fmt(lv.dEST_eV, 3)} eV = ${fmt(lv.dEST_cm, 0)} cm⁻¹`], ["DELE ISC / RISC", `${fmt(lv.dele_isc_cm, 0)} / ${fmt(lv.dele_risc_cm, 0)} cm⁻¹`]];
  if (lv.zpe_corrected) rows.push(["With ZPE (0–0)", `S1 ${fmt(lv.zpe_corrected.S1_eV, 3)}, T1 ${fmt(lv.zpe_corrected.T1_eV, 3)} eV`]);
  for (const k of ["S0", "S1", "T1"]) rows.push([`${k} lowest modes`, (r.frequencies[k] || []).map((x) => x.toFixed(0)).join(", ") + " cm⁻¹"]);
  out.append(h("div", { class: "kv", style: "margin-top:8px;grid-template-columns:120px 1fr" }, ...rows.flatMap(([a, b]) => [h("div", {}, a), h("div", {}, b)])));
  if (!r.warnings.length) out.append(h("div", { class: "msg" }, h("span", { class: "badge ok" }, "checks passed"), " minima, same molecule, energies in order"));
  for (const w of r.warnings) out.append(h("div", { class: "msg warn" }, w));
  for (const n of r.notes || []) out.append(h("div", { class: "msg" }, n));
  out.append(h("div", { class: "small muted", style: "margin-top:4px" }, `Saved: ${r.file_names.join(", ")}. Run run_orca_soc.sh in that folder.`));
}

// ------------------------------------------------------------------ step 3
async function readFile(f) { const fd = new FormData(); fd.append("file", f); return api("/api/isc/read", fd); }
async function chooseSoc() {
  for (const f of await pick(".out,.log,.txt", true)) {
    const r = await readFile(f);
    if (r.type !== "orca_soc") { toast(`${f.name} has no SOCME table`, "warn"); continue; }
    const n = f.name.toLowerCase();
    const geom = n.includes("t1geom") || n.includes("t1") ? "T1" : n.includes("s1") ? "S1" : (X.soc.T1 ? "S1" : "T1");
    X.soc[geom] = r;
  }
  renderExcited();
}
function renderSoc() {
  const out = $("#x-soc");
  if (!out) return;
  out.innerHTML = "";
  const kv = h("div", { class: "kv", style: "margin-top:6px;grid-template-columns:120px 1fr" });
  for (const [g, use] of [["T1", "ISC"], ["S1", "RISC"]]) {
    const r = X.soc[g];
    kv.append(h("div", {}, `At ${g} geometry`), h("div", {}, r ? `|SOC(S1,T1)| = ${fmt(r.socme_total_cm, 2)} cm⁻¹ → ${use} SOCME ${(use === "ISC" ? r.socme_isc_au : r.socme_risc_au).toExponential(3)} a.u.` : h("span", { class: "muted" }, `04_soc_${g}geom.out`)));
  }
  out.append(kv);
  const r = X.soc.T1;
  if (r) {
    const t = h("table", { class: "list", style: "margin-top:6px" }, h("thead", {}, h("tr", {}, ...["T", "S", "|Z|", "|X|", "|Y|", "total cm⁻¹"].map((c) => h("th", {}, c)))));
    const tb = h("tbody");
    const ab = (v) => Math.hypot(v[0], v[1]);
    for (const row of r.rows.slice(0, 12)) tb.append(h("tr", {}, h("td", {}, row.T), h("td", {}, row.S), h("td", {}, fmt(ab(row.z), 2)), h("td", {}, fmt(ab(row.x), 2)), h("td", {}, fmt(ab(row.y), 2)), h("td", {}, fmt(row.total_cm, 2))));
    t.append(tb);
    out.append(h("div", { class: "scroll" }, t));
    if (r.socme_total_cm < 5) out.append(h("div", { class: "msg warn" }, "The S1–T1 coupling is below ~5 cm⁻¹: the Herzberg–Teller term may matter. Consider switching it on, and check S1 → T2 if T2 lies below S1 (El-Sayed rule)."));
  }
}
async function writeEsd(save) {
  if (!X.handoff) { toast("Do step 2 first: the ESD inputs need the energies from Gaussian", "warn"); return; }
  const st = settings();
  let socme = null;
  if (!st.herzberg_teller) {
    if (!X.soc.T1 || !X.soc.S1) { toast("Load both SOC outputs, or switch on Herzberg–Teller", "warn"); return; }
    socme = { isc_au: X.soc.T1.socme_isc_au, risc_au: X.soc.S1.socme_risc_au };
  }
  const r = await api("/api/isc/esd", { settings: st, levels: X.handoff.levels, socme });
  showFiles($("#x-eprev"), r.files);
  if (save) await saveFile(r.filename, r.content_b64);
}

// ------------------------------------------------------------------ step 4
async function chooseEsd() {
  const warn = [];
  for (const f of await pick(".out,.log,.txt", true)) {
    const n = f.name.toLowerCase();
    const role = n.includes("risc") ? "risc" : n.includes("isc") ? "isc" : n.includes("fluor") ? "fluorescence" : n.includes("phos") ? "phosphorescence" : null;
    if (!role) { toast(`${f.name}: put isc, risc, fluor or phos in the name`, "warn"); continue; }
    const fd = new FormData(); fd.append("role", role); fd.append("file", f);
    const r = await api("/api/isc/combine", fd);
    X.rates[role] = r;
    warn.push(...r.warnings.map((w) => `${f.name}: ${w}`));
  }
  for (const k of ["x-dkisc", "x-dkrisc", "x-dkf", "x-dkp"]) { const el = $(`#${k}`); if (el) el.value = ""; }
  renderExcited();
  const box = $("#x-rwarn");
  for (const w of warn) box.append(h("div", { class: "msg warn" }, w));
}

// ------------------------------------------------------------------ step 5
function exampleDiagram() {
  $("#x-dS1").value = "2.150"; $("#x-dT1").value = "1.708";
  $("#x-dkisc").value = "1.54e10"; $("#x-dkrisc").value = "2.17e2";
  $("#x-dkf").value = ""; $("#x-dkp").value = ""; $("#x-dtitle").value = "Example";
  drawJablonski();
}
function numOrNull(id) { const v = $(`#${id}`).value.trim(); if (!v) return null; const x = Number(v); return isFinite(x) ? x : null; }
async function drawJablonski(opts = {}) {
  const S1 = numOrNull("x-dS1"), T1 = numOrNull("x-dT1");
  if (S1 == null || T1 == null) { if (!opts.quiet) toast("Enter S1 and T1 energies (or finish step 2)", "warn"); return; }
  const rates = { isc: numOrNull("x-dkisc"), risc: numOrNull("x-dkrisc"), fluorescence: numOrNull("x-dkf"), phosphorescence: numOrNull("x-dkp") };
  for (const k of Object.keys(rates)) if (rates[k] == null) delete rates[k];
  const temperature = +$("#x-temp").value || 298.15;
  const sm = await api("/api/isc/summary", { levels: { S1_eV: S1, T1_eV: T1, dEST_eV: S1 - T1 }, rates, temperature });
  X.diagram = { S1, T1, rates, title: $("#x-dtitle").value, summary: sm };
  const out = $("#x-diag");
  out.innerHTML = "";
  out.append(jablonskiSVG(X.diagram, "dark"));
  const kv = h("div", { class: "kv", style: "margin-top:6px;grid-template-columns:140px 1fr" });
  const add = (a, b) => kv.append(h("div", {}, a), h("div", {}, b));
  add("ΔE_ST", `${(S1 - T1).toFixed(3)} eV`);
  if (sm.tau_isc_ps) add("ISC time 1/k_ISC", sm.tau_isc_ps >= 1000 ? `${sci(sm.tau_isc_ps / 1000)} ns` : `${sci(sm.tau_isc_ps)} ps`);
  if (sm.risc_detailed_balance) add("k_RISC from balance", rateText(sm.risc_detailed_balance));
  if (sm.phi_isc_upper != null) add("Φ_ISC upper bound", `${(sm.phi_isc_upper * 100).toFixed(1)} % (k_ISC / (k_ISC + k_F))`);
  add("TADF candidate", sm.tadf_like ? "possible: ΔE_ST below 0.2 eV" : "unlikely: ΔE_ST above 0.2 eV, a triplet former");
  out.append(kv);
  for (const c of sm.checks) out.append(h("div", { class: `msg ${c.ok ? "" : "warn"}` }, h("span", { class: `badge ${c.ok ? "ok" : "warn"}` }, c.name), " ", c.text, c.ok ? " (consistent)" : " (check DELE and SOCME of both runs)"));
}

const THEMES = {
  dark: { bg: null, text: "#dfe6ee", muted: "#8b9aab", s: "#e9a23b", t: "#4fa3ff", g: "#8b9aab", isc: "#33b8a5", fl: "#e86fa5", ph: "#6f8cff" },
  light: { bg: "#ffffff", text: "#1b2430", muted: "#5d6b7a", s: "#c77d12", t: "#1f6fd1", g: "#56616d", isc: "#14897a", fl: "#d0467f", ph: "#3c5bd6" },
};
function jablonskiSVG(dg, theme = "dark") {
  const c = THEMES[theme];
  const W = 600, H = 420, L = 54, B = 30, T = dg.title ? 44 : 24;
  const top = Math.max(dg.S1, dg.T1) * 1.18 || 1;
  const Y = (e) => H - B - (e / top) * (H - B - T);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart", xmlns: SVGNS, "font-family": "Helvetica, Arial, sans-serif" });
  const defs = svg("defs");
  for (const [id, col] of Object.entries({ aisc: c.isc, afl: c.fl, aph: c.ph })) {
    const m = svg("marker", { id: `${theme}-${id}`, viewBox: "0 0 10 10", refX: 9, refY: 5, markerWidth: 5, markerHeight: 5, orient: "auto-start-reverse" });
    m.append(svg("path", { d: "M0,0 L10,5 L0,10 z", fill: col }));
    defs.append(m);
  }
  s.append(defs);
  if (c.bg) s.append(svg("rect", { x: 0, y: 0, width: W, height: H, fill: c.bg }));
  const txt = (x, y, t, a = {}) => s.append(svg("text", { x, y, fill: c.text, "font-size": 16, ...a }, t));
  // label with real sub- and superscripts: "k" + sub + " = m × 10" + sup(e) + " s" + sup(-1)
  const rich = (x, y, name, k, a = {}) => {
    const t = svg("text", { x, y, fill: c.text, "font-size": 16, ...a });
    const sp = (str, shift) => { const e = svg("tspan", shift ? { "baseline-shift": shift, "font-size": "70%" } : {}, str); t.append(e); };
    sp("k"); sp(name, "sub");
    const e = k === 0 ? 0 : Math.floor(Math.log10(Math.abs(k)));
    if (e >= -2 && e <= 3) sp(` = ${Number(k.toPrecision(3))} s`);
    else { sp(` = ${(k / 10 ** e).toFixed(2)} × 10`); sp(String(e).replace("-", "−"), "super"); sp(" s"); }
    sp("−1", "super");
    s.append(t);
  };
  if (dg.title) txt(W / 2, 22, dg.title, { "text-anchor": "middle", "font-weight": 600, "font-size": 19 });
  // energy axis
  s.append(svg("line", { x1: L, x2: L, y1: T, y2: H - B, stroke: c.muted }));
  for (const t of ticks(0, top, 5)) {
    s.append(svg("line", { x1: L - 4, x2: L, y1: Y(t), y2: Y(t), stroke: c.muted }));
    txt(L - 7, Y(t) + 4, String(t), { "text-anchor": "end", fill: c.muted, "font-size": 14 });
  }
  txt(16, (T + H - B) / 2, "Energy (eV)", { transform: `rotate(-90 16 ${(T + H - B) / 2})`, "text-anchor": "middle", fill: c.muted, "font-size": 15 });
  // levels
  const sx = [90, 250], tx = [350, 505], gx = [78, 515];
  const lvl = (x, y, col, lab, val) => {
    s.append(svg("line", { x1: x[0], x2: x[1], y1: y, y2: y, stroke: col, "stroke-width": 4, "stroke-linecap": "round" }));
    txt(x[0], y - 9, lab, { "font-weight": 700, fill: col, "font-size": 19 });
    if (val != null) txt(x[0] + 30, y - 9, `${val.toFixed(2)} eV`, { fill: c.text });
  };
  const yS = Y(dg.S1), yT = Y(dg.T1), yG = Y(0);
  lvl(gx, yG, c.g, "S₀", null);
  lvl(sx, yS, c.s, "S₁", dg.S1);
  lvl(tx, yT, c.t, "T₁", dg.T1);
  const k = dg.rates;
  // fluorescence and phosphorescence
  if (k.fluorescence != null) {
    s.append(svg("line", { x1: 135, x2: 135, y1: yS + 6, y2: yG - 6, stroke: c.fl, "stroke-width": 2.5, "marker-end": `url(#${theme}-afl)` }));
    rich(141, (yS + yG) / 2, "F", k.fluorescence, { fill: c.fl, "font-size": 15 });
  }
  if (k.phosphorescence != null) {
    s.append(svg("line", { x1: 455, x2: 455, y1: yT + 6, y2: yG - 6, stroke: c.ph, "stroke-width": 2.5, "marker-end": `url(#${theme}-aph)` }));
    rich(449, (yT + yG) / 2, "P", k.phosphorescence, { fill: c.ph, "font-size": 15, "text-anchor": "end" });
  }
  // ISC (S1 -> T1) and RISC (T1 -> S1)
  const x0 = sx[1] + 6, x1 = tx[0] - 6;
  if (k.isc != null) {
    s.append(svg("path", { d: `M${x0},${yS + 4} C${x0 + 45},${yS + 4} ${x1 - 45},${yT - 14} ${x1},${yT - 14}`, fill: "none", stroke: c.isc, "stroke-width": 2.5, "marker-end": `url(#${theme}-aisc)` }));
    rich((x0 + x1) / 2, Math.min(yS, yT - 14) - 10, "ISC", k.isc, { "text-anchor": "middle", fill: c.isc, "font-size": 15, "font-weight": 600 });
  }
  if (k.risc != null) {
    s.append(svg("path", { d: `M${x1},${yT + 8} C${x1 - 45},${yT + 8} ${x0 + 45},${yS + 22} ${x0},${yS + 22}`, fill: "none", stroke: c.isc, "stroke-width": 2, "stroke-dasharray": "6 4", "marker-end": `url(#${theme}-aisc)` }));
    rich((x0 + x1) / 2, Math.max(yT + 8, yS + 22) + 22, "RISC", k.risc, { "text-anchor": "middle", fill: c.isc, "font-size": 15, "font-weight": 600 });
  }
  // ΔE_ST bracket
  const bx = tx[1] + 18;
  s.append(svg("path", { d: `M${bx - 5},${yS} H${bx} V${yT} H${bx - 5}`, fill: "none", stroke: c.muted, "stroke-width": 1.2 }));
  s.append(svg("line", { x1: tx[1] - 10, x2: bx - 5, y1: yS, y2: yS, stroke: c.muted, "stroke-dasharray": "2 3" }));
  { const t = svg("text", { x: bx + 4, y: (yS + yT) / 2 - 2, fill: c.text, "font-size": 14 }, "ΔE"); t.append(svg("tspan", { "baseline-shift": "sub", "font-size": "70%" }, "ST")); s.append(t); }
  txt(bx + 4, (yS + yT) / 2 + 20, `${(dg.S1 - dg.T1).toFixed(2)} eV`, { fill: c.text, "font-size": 14 });
  return s;
}
function enlargeDiagram() {
  if (!X.diagram) { toast("Draw the diagram first", "warn"); return; }
  const el = jablonskiSVG(X.diagram, "dark");
  el.setAttribute("style", "width:min(80vw,900px);height:auto;display:block");
  modal("ISC / RISC energy diagram", el, [["Save PNG…", () => { exportDiagram("png"); return false; }], ["Close", null, true]]);
}
function svgString() {
  const el = jablonskiSVG(X.diagram, "light");
  el.setAttribute("width", 600); el.setAttribute("height", 420); el.removeAttribute("class");
  return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(el);
}
async function exportDiagram(kind) {
  if (!X.diagram) { toast("Draw the diagram first", "warn"); return; }
  const base = (X.diagram.title || "jablonski").replace(/[^A-Za-z0-9_.-]+/g, "_") + "_isc_risc";
  const str = svgString();
  const b64 = btoa(unescape(encodeURIComponent(str)));
  if (kind === "svg") { await saveFile(`${base}.svg`, b64); return; }
  const img = new Image();
  await new Promise((res, rej) => { img.onload = res; img.onerror = rej; img.src = `data:image/svg+xml;base64,${b64}`; });
  const scale = 4, cv = document.createElement("canvas");
  cv.width = 600 * scale; cv.height = 420 * scale;
  const ctx = cv.getContext("2d");
  ctx.fillStyle = "#ffffff"; ctx.fillRect(0, 0, cv.width, cv.height);
  ctx.drawImage(img, 0, 0, cv.width, cv.height);
  await saveFile(`${base}.png`, cv.toDataURL("image/png").split(",")[1]);
}

function syncJobName() {
  const el = $("#x-name");
  if (!el || !S.model?.name || (el.value && el.value !== X.opts?.defaults.name)) return;
  el.value = S.model.name.replace(/[^A-Za-z0-9_.-]/g, "_").slice(0, 40) || X.opts.defaults.name;
}
window.addEventListener("DOMContentLoaded", () => {
  setTimeout(startExcited, 0);
  $('#tabs button[data-tab="excited"]').addEventListener("click", syncJobName);
});
