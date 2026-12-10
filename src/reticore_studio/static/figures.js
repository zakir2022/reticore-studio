// Publication figures (Results tab): pick data, style it for a journal, export.
// The server draws every preview with matplotlib, so what you see is exactly
// what is exported.
"use strict";

const F = { options: null, datasets: {}, kind: null, opts: {}, style: {}, timer: null, last: null };

const FIG_SPECS = {
  common: [["xlabel", "x-axis title", "text", ""], ["ylabel", "y-axis title", "text", ""]],
  dos: [
    ["reference", "Energy zero", "select", "fermi", [["fermi", "Fermi level"], ["absolute", "Absolute"]]],
    ["efermi", "E_F (eV)", "number", ""],
    ["emin", "From (eV)", "number", -6], ["emax", "To (eV)", "number", 4],
    ["spin_mode", "Spin", "select", "mirror", [["mirror", "Down below axis"], ["overlay", "Overlay"], ["sum", "Sum up + down"]], (d) => d.spin],
    ["orientation", "Orientation", "select", "horizontal", [["horizontal", "Energy on x"], ["vertical", "Energy on y (next to bands)"]]],
    ["show_total", "Total DOS", "check", true], ["fill", "Fill PDOS", "check", true],
    ["hide_dos_ticks", "Hide DOS values", "check", true],
    ["smear_fwhm", "Extra smearing FWHM (eV)", "number", ""],
  ],
  bands: [
    ["reference", "Energy zero", "select", "fermi", [["fermi", "Fermi level"], ["absolute", "Absolute"]]],
    ["efermi", "E_F (eV)", "number", ""],
    ["emin", "From (eV)", "number", -4], ["emax", "To (eV)", "number", 4],
    ["tick_labels", "k-point labels", "text", ""],
    ["mark_gap", "Mark VBM and CBM", "check", true], ["annotate_gap", "Write the gap", "check", true],
  ],
  vibrations: [
    ["mode", "Spectrum", "select", "ir", [["ir", "IR"], ["raman", "Raman"]], (d) => d.raman],
    ["scale", "Frequency scale factor", "number", 1],
    ["shape", "Line shape", "select", "lorentzian", [["lorentzian", "Lorentzian"], ["gaussian", "Gaussian"]]],
    ["fwhm", "FWHM (cm⁻¹)", "number", 10],
    ["xmin", "From (cm⁻¹)", "number", 400], ["xmax", "To (cm⁻¹)", "number", 4000],
    ["ir_y", "IR y-axis", "select", "absorbance", [["absorbance", "Absorbance (norm.)"], ["epsilon", "ε (L mol⁻¹ cm⁻¹)"], ["transmittance", "Transmittance (%)"]]],
    ["raman_y", "Raman y-axis", "select", "intensity", [["intensity", "Intensity (from activity)"], ["activity", "Activity"]], (d) => d.raman],
    ["laser_nm", "Laser λ₀ (nm)", "number", 532, null, (d) => d.raman],
    ["temperature", "Temperature (K)", "number", 298.15, null, (d) => d.raman],
    ["sticks", "Sticks", "check", true], ["reverse_x", "High wavenumber on the left", "check", true],
    ["show_fwhm", "Print the FWHM", "check", true], ["series_label", "Legend entry", "text", ""],
  ],
  uvvis: [
    ["xunit", "x-axis", "select", "nm", [["nm", "Wavelength (nm)"], ["ev", "Energy (eV)"], ["cm-1", "Wavenumber (cm⁻¹)"]]],
    ["xmin", "From", "number", ""], ["xmax", "To", "number", ""],
    ["shape", "Line shape", "select", "gaussian", [["gaussian", "Gaussian"], ["lorentzian", "Lorentzian"]]],
    ["fwhm", "FWHM (eV)", "number", 0.3],
    ["yunit", "y-axis", "select", "epsilon", [["epsilon", "ε (10⁴ L mol⁻¹ cm⁻¹)"], ["norm", "Absorbance (norm.)"]]],
    ["shift_ev", "Shift energies (eV)", "number", 0],
    ["sticks", "Sticks", "check", true], ["f_axis", "Oscillator-strength axis", "check", true],
    ["show_fwhm", "Print the FWHM", "check", true], ["series_label", "Legend entry", "text", ""],
  ],
  fed: [
    ["state_labels", "State labels", "text", ""],
    ["show_values", "Write ΔG values", "check", true], ["annotate_UL", "Write U_L", "check", true],
    ["label_rotation", "Label angle (°)", "number", 0],
  ],
  convergence: [
    ["energy_unit", "Energy unit", "select", "meV", [["meV", "meV"], ["eV", "eV"]]],
    ["scf_step", "SCF of", "select", "last", [["last", "Last ionic step"], ["first", "First ionic step"], ["all", "All ionic steps"]]],
  ],
  volcano: [
    ["line", "Line", "select", "auto", [["auto", "Automatic"], ["her", "HER: U_L = −|ΔG_H|"], ["fit", "Fit two legs"], ["none", "None"]]],
    ["annotate", "Label points", "check", false],
  ],
};

function figInput(key, type, value, choices, onchange) {
  let el;
  if (type === "select") {
    el = h("select", { "data-k": key });
    for (const [v, l] of choices) el.append(h("option", { value: v, selected: String(v) === String(value) }, l));
  } else if (type === "check") {
    el = h("input", { type: "checkbox", "data-k": key, checked: !!value });
  } else {
    el = h("input", { type, "data-k": key, value: value ?? "", step: "any" });
  }
  el.addEventListener(type === "text" || type === "number" ? "input" : "change", onchange);
  return el;
}
const figVal = (el) => (el.type === "checkbox" ? el.checked : el.type === "number" ? (el.value === "" ? null : +el.value) : el.value);

async function figOpenFiles(files) {
  if (!files || !files.length) return;
  const fd = new FormData();
  for (const f of files) fd.append("files", f, f.name);
  const r = await api("/api/figure/read", fd);
  F.datasets = r.datasets;
  for (const n of r.notes || []) toast(n, "warn");
  figShow(Object.keys(r.datasets)[0]);
}
function figShowData(kind, data) { F.datasets = { ...F.datasets, [kind]: data }; figShow(kind); }

async function figOptions() {
  if (!F.options) F.options = await api("/api/figure/options");
  return F.options;
}

async function figShow(kind) {
  await figOptions();
  showTab("results");
  F.kind = kind;
  F.opts = {};
  const box = $("#fig-body");
  box.innerHTML = "";
  const data = F.datasets[kind];
  const kinds = Object.keys(F.datasets);
  const ksel = h("select", {}, ...kinds.map((k) => h("option", { value: k, selected: k === kind }, F.options.kinds[k] || k)));
  ksel.onchange = () => figShow(ksel.value);
  box.append(field("Figure", ksel));

  // ---- preview and export first, then the controls
  box.append(h("div", { id: "fig-preview", class: "fig-preview" }, h("div", { class: "small muted" }, "Drawing…")),
    h("div", { id: "fig-notes" }),
    h("div", { class: "btn-row" },
      ...["svg", "pdf", "png", "tiff"].map((f) => h("button", { class: f === "tiff" ? "btn primary" : "btn", "data-fig-export": f, onclick: () => figExport(f) }, f.toUpperCase())),
      h("button", { class: "btn", "data-fig-export": "csv", onclick: () => figExport("csv"), title: "The plotted numbers, to redraw the figure anywhere" }, "Data CSV")));

  // ---- style
  const st = F.style = { journal: "acs", width: "single", palette: "okabe-ito", font: "Arial", dpi: 600, ticks_in: true, minor_ticks: true, frame: true, legend: true, ...F.style };
  const styleBox = h("details", { open: true }, h("summary", { class: "muted small" }, "Journal style"));
  const J = F.options.journals;
  const jsel = figInput("journal", "select", st.journal, Object.entries(J).map(([k, v]) => [k, v.label]), () => { st.journal = jsel.value; fillWidths(); figPreview(); });
  const wsel = h("select");
  const fillWidths = () => {
    const ws = J[st.journal].widths;
    const names = { single: "Single column", onehalf: "1.5 column", double: "Double column" };
    wsel.innerHTML = "";
    for (const [k, mm] of Object.entries(ws)) wsel.append(h("option", { value: k, selected: k === st.width }, `${names[k] || k} (${mm} mm)`));
    wsel.append(h("option", { value: "custom", selected: st.width === "custom" }, "Custom width"));
    if (![...wsel.options].some((o) => o.selected)) { st.width = "single"; wsel.value = "single"; }
    wmm.parentElement.style.display = st.width === "custom" ? "" : "none";
    fsz.placeholder = `${J[st.journal].font_size} (journal)`;
    lw.placeholder = `${J[st.journal].line_width} (journal)`;
  };
  wsel.onchange = () => { st.width = wsel.value; fillWidths(); figPreview(); };
  const num = (k, ph) => { const e = figInput(k, "number", st[k] ?? "", null, () => { st[k] = figVal(e); figPreview(); }); e.placeholder = ph; return e; };
  const wmm = num("width_mm", "mm"), hmm = num("height_mm", "automatic"), fsz = num("font_size", ""), lw = num("line_width", "");
  const pal = figInput("palette", "select", st.palette, Object.entries(F.options.palettes).map(([k, v]) => [k, v.label]), () => { st.palette = pal.value; swatch(); figPreview(); });
  const sw = h("div", { class: "fig-swatch" });
  const swatch = () => { sw.innerHTML = ""; for (const c of F.options.palettes[st.palette].colors) sw.append(h("span", { style: `background:${c}` })); };
  const font = figInput("font", "select", st.font, F.options.fonts.map((f) => [f, f]), () => { st.font = font.value; figPreview(); });
  const dpi = figInput("dpi", "select", st.dpi, [[300, "300 dpi"], [600, "600 dpi"], [1200, "1200 dpi (line art)"]], () => { st.dpi = +dpi.value; });
  const plab = figInput("panel_label", "text", st.panel_label || "", null, () => { st.panel_label = plab.value; figPreview(); });
  plab.placeholder = "e.g. a or (a)";
  const chk = (k, l) => field(l, figInput(k, "check", st[k], null, (e) => { st[k] = e.target.checked; figPreview(); }));
  styleBox.append(field("Journal", jsel), field("Width", wsel), field("Width (mm)", wmm), field("Height (mm)", hmm),
    field("Colours", pal), sw, field("Font", font), field("Font size (pt)", fsz), field("Line width (pt)", lw),
    field("Panel label", plab), field("PNG/TIFF resolution", dpi),
    chk("ticks_in", "Ticks inside"), chk("frame", "Box frame"), chk("minor_ticks", "Minor ticks"), chk("legend", "Legend"));
  box.append(styleBox);
  fillWidths(); swatch();

  // ---- data options
  const optBox = h("details", { open: true }, h("summary", { class: "muted small" }, "Data and labels"));
  const onch = (e) => { F.opts[e.target.dataset.k] = figVal(e.target); figPreview(); };
  for (const [k, label, type, def, choices, when] of [...(FIG_SPECS[kind] || []), ...FIG_SPECS.common]) {
    if (when && !when(data)) continue;
    let v = def;
    if (kind === "bands" && k === "tick_labels") v = (data.labels || []).join(", ");
    if (kind === "fed" && k === "state_labels") v = "";
    if (kind === "uvvis" && (k === "xmin" || k === "xmax")) v = "";
    const el = figInput(k, type, v, choices, onch);
    if ((k === "efermi") && data.efermi != null) el.placeholder = `${fmt(data.efermi, 3)} (from file)`;
    if (k === "efermi" && data.efermi == null) el.placeholder = "not in the files";
    if (k === "xlabel" || k === "ylabel") el.placeholder = "automatic";
    if (k === "state_labels") el.placeholder = (data.diagrams?.[0]?.steps || []).map((s) => s[0]).join(", ");
    if (k === "scale") el.title = "Typical harmonic scale factors: B3LYP/6-31G(d) 0.961, B3LYP/def2-TZVP 0.965, ωB97X-D/def2-TZVP 0.955 (check the CCCBDB for your level).";
    if (type !== "text" || v !== "") F.opts[k] = type === "check" ? !!v : v === "" ? null : v;
    optBox.append(field(label, el));
  }
  if (kind === "uvvis") { F.opts.xmin = null; F.opts.xmax = null; }
  if (kind === "fed") F.opts.state_labels = null;
  if (kind === "dos") optBox.append(figProjections(data));
  if (kind === "convergence") optBox.append(figPanels(data));
  box.append(optBox);

  figPreview(true);
  $("#fig-sec").scrollIntoView({ block: "start" });
}

function figProjections(data) {
  const wrap = h("div", { class: "fig-proj" }, h("div", { class: "small muted", style: "margin-top:6px" }, "Projected DOS (tick to plot; edit the legend text):"));
  const pd = data.pdos || {};
  const on = new Set(data.default_projections || []);
  F.opts.projections = [...on];
  F.opts.labels = {};
  const update = () => {
    F.opts.projections = $$("input[type=checkbox]", wrap).filter((c) => c.checked).map((c) => c.dataset.p);
    F.opts.labels = Object.fromEntries($$("input[type=text]", wrap).filter((t) => t.value.trim()).map((t) => [t.dataset.p, t.value]));
    figPreview();
  };
  if (!Object.keys(pd).length) wrap.append(h("div", { class: "small muted" }, "No projections in these files (only the total DOS)."));
  for (const [el, ls] of Object.entries(pd)) {
    for (const l of ["s", "p", "d", "f"].filter((x) => x in ls)) {
      const key = `${el}:${l}`;
      const c = h("input", { type: "checkbox", "data-p": key, checked: on.has(key) });
      const t = h("input", { type: "text", "data-p": key, placeholder: `${el} ${l}`, class: "inp" });
      c.onchange = update; t.oninput = update;
      wrap.append(h("div", { class: "fig-proj-row" }, c, h("span", {}, `${el} ${l}`), t));
    }
  }
  return wrap;
}

function figPanels(data) {
  const avail = [["energy", "Energy per ionic step", data.energy.length > 1], ["force", "Max force", (data.max_force || []).length > 1], ["scf", "SCF |ΔE|", (data.scf || []).length > 0]];
  const wrap = h("div", {}, h("div", { class: "small muted", style: "margin-top:6px" }, "Panels:"));
  const update = () => { F.opts.panels = $$("input", wrap).filter((c) => c.checked).map((c) => c.dataset.p); figPreview(); };
  for (const [k, l, ok] of avail) {
    if (!ok) continue;
    const c = h("input", { type: "checkbox", "data-p": k, checked: true });
    c.onchange = update;
    wrap.append(h("label", { class: "small", style: "display:block" }, c, ` ${l}`));
  }
  F.opts.panels = avail.filter((a) => a[2]).map((a) => a[0]);
  return wrap;
}

function figRequest(format) {
  const opts = { ...F.opts };
  if (typeof opts.tick_labels === "string") opts.tick_labels = opts.tick_labels.split(",").map((s) => s.trim());
  if (typeof opts.state_labels === "string") opts.state_labels = opts.state_labels.split(",").map((s) => s.trim());
  if (opts.mode === "raman" && opts.fwhm == null) opts.fwhm = 10;
  const style = Object.fromEntries(Object.entries(F.style).filter(([, v]) => v !== null && v !== ""));
  const base = (F.datasets[F.kind].source || F.kind).replace(/\.[^.]+$/, "");
  return { kind: F.kind, data: F.datasets[F.kind], options: opts, style, format, name: `${base}-${F.kind}` };
}

function figPreview(now = false) {
  clearTimeout(F.timer);
  F.timer = setTimeout(async () => {
    const box = $("#fig-preview");
    if (!box) return;
    let r;
    try { r = await api("/api/figure/render", figRequest("svg"), { quiet: true }); } catch (e) {
      box.innerHTML = ""; box.append(h("div", { class: "msg warn" }, e.message)); return;
    }
    F.last = r;
    const svgText = new TextDecoder().decode(Uint8Array.from(atob(r.content_b64), (c) => c.charCodeAt(0)));
    box.innerHTML = svgText.replace(/^[\s\S]*?(<svg)/, "$1");
    const notes = $("#fig-notes");
    notes.innerHTML = "";
    notes.append(h("div", { class: "small muted" }, `${r.size_mm[0]} × ${r.size_mm[1]} mm · ${r.font}${r.font === F.style.font ? "" : ` (${F.style.font} is not installed; exported SVG and PDF still name ${F.style.font} first)`}`));
    for (const w of r.warnings) notes.append(h("div", { class: "msg warn" }, w));
    for (const n of r.notes) notes.append(h("div", { class: "small muted" }, n));
  }, now ? 0 : 350);
}

async function figExport(format) {
  const r = await api("/api/figure/render", figRequest(format));
  await saveFile(r.filename, r.content_b64);
}

// ---- entry points from other panels
async function figFromResultFile() {
  if (!S.resultFile) return;
  await figOpenFiles([S.resultFile]);
}
async function figFromFed(req) {
  const r = await api("/api/figure/fed", { ...req, at_limiting: true });
  figShowData("fed", { ...r, source: `${r.pathway}` });
}
function figFromOfc(rows, xk, yk) {
  const lab = (k) => k.startsWith("dG_") ? `Δ$G$(*${k.slice(3)}) (eV)` : k.startsWith("U_L_") ? `$U_\\mathrm{L}$(${k.slice(4)}) (V vs RHE)` : k;
  const points = rows.filter((r) => typeof r[xk] === "number" && typeof r[yk] === "number")
    .map((r) => ({ x: r[xk], y: r[yk], group: r.metal, label: `${r.framework} ${r.site}` }));
  figShowData("volcano", { points, x_key: xk, y_key: yk, x_label: lab(xk), y_label: lab(yk), source: "openframecat" });
}

document.addEventListener("click", async (e) => {
  const b = e.target.closest("[data-act='fig-open']");
  if (!b) return;
  const files = await pickFiles({ multiple: true });
  figOpenFiles(files).catch(() => {});
});
