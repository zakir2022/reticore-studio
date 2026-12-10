/* Reticore Studio: the Vibrations tab.
 *
 * Normal modes from Gaussian, ORCA, VASP, Quantum ESPRESSO and Molden files,
 * animated in the 3D view with displacement arrows, a mode table and an IR
 * spectrum that select each other, and phonopy phonons: set-up of the
 * displaced supercells, then the band structure and DOS with imaginary
 * branches flagged. Loaded after studio.js and uses its helpers.
 */
"use strict";

const VIB = {
  set: null,        // the mode set being shown: {program, structure, modes, ...}
  cur: 0,           // index into set.modes
  active: false,    // the 3D view shows the animation instead of the structure
  playing: true,
  amp: 0.35,        // Angstrom for the atom that moves most
  speed: 1,
  arrows: true,
  fwhm: 20,         // IR line width, cm-1
  fitNext: true,
  phonon: null,     // band structure / DOS data
  unit: "cm-1",
  source: "modes",  // which mode set the table shows: "modes" or "gamma"
  modesSet: null,
};
const PH_UNITS = { "cm-1": 1, THz: 1 / 33.35641, meV: 1 / 8.065544 };

// ------------------------------------------------------------------ 3D animation
const _baseDraw = draw;
draw = function (fit = false) {
  if (VIB.active && VIB.set && !S.no3d) return vibDraw(fit);
  return _baseDraw(fit);
};
const _baseSetModel = setModel;
setModel = function (...args) {
  stopVib(false);
  return _baseSetModel(...args);
};

function vibFrames(m, vec, amp, n = 24) {
  let out = "";
  const nat = m.symbols.length;
  for (let f = 0; f < n; f++) {
    const s = Math.sin((2 * Math.PI * f) / n) * amp;
    out += `${nat}\nframe ${f}\n`;
    for (let i = 0; i < nat; i++) {
      const p = m.positions[i], d = vec[i];
      out += `${m.symbols[i]} ${(p[0] + s * d[0]).toFixed(5)} ${(p[1] + s * d[1]).toFixed(5)} ${(p[2] + s * d[2]).toFixed(5)}\n`;
    }
  }
  return out;
}

function vibDraw(fit = false) {
  const view = V.getView();
  V.stopAnimate && V.stopAnimate();
  V.clear();
  $("#empty").style.display = "none";
  const m = VIB.set.structure, mode = VIB.set.modes[VIB.cur];
  V.addModelsAsFrames(vibFrames(m, mode.vector, VIB.amp), "xyz");
  V.setStyle({}, styleSpec());
  if (VIB.arrows) {
    const col = mode.imaginary ? "#e0605b" : "#e9a23b";
    m.positions.forEach((p, i) => {
      const d = mode.vector[i], len = Math.hypot(...d);
      if (len < 0.06) return;
      const k = 1.1 + 2.2 * VIB.amp;  // long enough to clear the atom spheres
      V.addArrow({
        start: { x: p[0], y: p[1], z: p[2] },
        end: { x: p[0] + k * d[0], y: p[1] + k * d[1], z: p[2] + k * d[2] },
        radius: 0.055, radiusRatio: 2.1, mid: 0.72, color: col,
      });
    });
  }
  if (S.showCell && m.pbc && m.pbc.some(Boolean)) drawCell(m.cell);
  if (fit || VIB.fitNext || !view) { V.zoomTo(); VIB.fitNext = false; } else V.setView(view);
  if (VIB.playing) V.animate({ loop: "forward", interval: Math.round(42 / VIB.speed) });
  V.render();
  vibBanner();
}

function vibBanner() {
  let b = $("#vib-banner");
  if (!VIB.active) { if (b) b.remove(); return; }
  if (!b) { b = h("div", { id: "vib-banner" }); $("#viewer-wrap").append(b); }
  const mode = VIB.set.modes[VIB.cur];
  b.innerHTML = "";
  b.append(
    h("span", { class: mode.imaginary ? "imag" : "" }, `Mode ${mode.index} · ${freqText(mode.freq)} cm⁻¹${mode.sym ? " · " + mode.sym : ""}`),
    h("button", { class: "btn small", title: "Previous mode", onclick: () => pickMode(Math.max(0, VIB.cur - 1)) }, "‹"),
    h("button", { class: "btn small", title: "Next mode", onclick: () => pickMode(Math.min(VIB.set.modes.length - 1, VIB.cur + 1)) }, "›"),
    h("button", { class: "btn small", onclick: togglePlay }, VIB.playing ? "Pause" : "Play"),
    h("button", { class: "btn small", onclick: () => stopVib() }, "Stop"),
  );
}

function stopVib(redraw = true) {
  if (!VIB.active) return;
  VIB.active = false;
  V.stopAnimate && V.stopAnimate();
  vibBanner();
  $$("#vib-modes tr.sel").forEach((r) => r.classList.remove("sel"));
  renderIR();
  renderVibControls();
  if (redraw) _baseDraw();
}
function togglePlay() {
  VIB.playing = !VIB.playing;
  if (VIB.active) draw();
  renderVibControls();
}

function pickMode(k, { show = true } = {}) {
  if (!VIB.set) return;
  VIB.cur = k;
  if (show) {
    if (!VIB.active) VIB.fitNext = VIB.fitNext || !S.model || S.model.natoms !== VIB.set.structure.natoms;
    VIB.active = true;
  }
  draw();
  renderVibControls();
  $$("#vib-modes tbody tr").forEach((r, i) => r.classList.toggle("sel", i === k && VIB.active));
  const row = $$("#vib-modes tbody tr")[k];
  if (row && VIB.active) row.scrollIntoView({ block: "nearest" });
  renderIR();
}

// ------------------------------------------------------------------ helpers
const freqText = (f) => (f < 0 ? `${Math.abs(f).toFixed(1)}i` : f.toFixed(1));
function vibSec(title, ...kids) { return h("div", { class: "section" }, h("h3", {}, title), ...kids); }
function vbtn(label, fn, primary = false, title = "") {
  return h("button", { class: `btn small ${primary ? "primary" : ""}`, title, onclick: () => Promise.resolve().then(fn).catch(() => {}) }, label);
}
function vibPick({ multiple = false, accept = "" } = {}) {
  return new Promise((resolve) => {
    const i = h("input", { type: "file", multiple, accept, style: "display:none" });
    i.addEventListener("change", () => { resolve([...i.files]); i.remove(); });
    document.body.append(i); i.click();
  });
}

// ------------------------------------------------------------------ loading modes
async function openModes(file) {
  if (!file) [file] = await vibPick();
  if (!file) return;
  const fd = new FormData(); fd.append("file", file);
  const r = await api("/api/vib/modes", fd);
  showModeSet(r, "modes");
  toast(`${r.modes.length} modes read from ${r.filename}`);
}

function showModeSet(set, source) {
  VIB.set = set; VIB.source = source;
  if (source === "modes") VIB.modesSet = set;
  setModel(set.structure);        // also stops any running animation
  draw(true);
  renderModes();
  // open on the first imaginary mode, else the strongest IR band, else the first mode
  let k = set.modes.findIndex((m) => m.freq < -10);
  if (k < 0 && set.has_ir) k = set.modes.reduce((b, m, i) => ((m.ir || 0) > (set.modes[b].ir || 0) ? i : b), 0);
  if (k < 0) k = set.modes.findIndex((m) => Math.abs(m.freq) > 10);
  VIB.fitNext = true;
  pickMode(Math.max(0, k));
}

// ------------------------------------------------------------------ panel
function renderVibTab() {
  const box = $("#vib-panel");
  box.innerHTML = "";
  box.append(vibSec("Normal modes",
    h("div", { class: "small muted" }, "Open a frequency calculation to animate its modes: Gaussian or ORCA output, VASP OUTCAR (IBRION 5–8), a ph.x .dyn file or a Molden file."),
    h("div", { class: "btn-row" }, vbtn("Open frequency output…", () => openModes(), true)),
  ));
  box.append(h("div", { id: "vib-result" }));
  box.append(phononSection());
  box.append(h("div", { id: "ph-result" }));
  renderModes();
  renderPhonons();
}

function renderModes() {
  const box = $("#vib-result");
  if (!box) return;
  box.innerHTML = "";
  const set = VIB.set;
  if (!set) return;
  const head = vibSec(VIB.source === "gamma" ? "Γ-point phonon modes" : set.filename || "Modes");
  const n = set.modes.length;
  head.append(h("div", { class: "kv" },
    h("div", {}, "Program"), h("div", {}, set.program),
    h("div", {}, "Structure"), h("div", {}, `${set.structure.formula} · ${set.structure.natoms} atoms`),
    h("div", {}, "Modes"), h("div", {}, `${n}`, " ",
      set.n_imaginary ? h("span", { class: "badge bad" }, `${set.n_imaginary} imaginary`) : h("span", { class: "badge ok" }, "no imaginary modes")),
  ));
  for (const msg of set.messages || []) head.append(h("div", { class: "msg warn" }, msg));
  box.append(head);

  box.append(h("div", { id: "vib-controls" }));
  renderVibControls();

  if (set.has_ir) {
    const ir = vibSec("IR spectrum");
    ir.append(h("div", { id: "vib-ir" }));
    const w = h("input", { type: "range", min: 2, max: 80, step: 1, value: VIB.fwhm });
    const wl = h("span", { class: "small muted" }, `${VIB.fwhm} cm⁻¹`);
    w.addEventListener("input", () => { VIB.fwhm = +w.value; wl.textContent = `${VIB.fwhm} cm⁻¹`; renderIR(); });
    ir.append(h("div", { class: "field" }, h("label", {}, "Line width (FWHM)"), h("div", { class: "vib-range" }, w, wl)));
    ir.append(h("div", { class: "small muted" }, "Click a band to animate its mode."));
    ir.append(h("div", { class: "btn-row" }, vbtn("Save spectrum (CSV)", saveSpectrumCsv), vbtn("Save picture (SVG)", () => saveSvg("#vib-ir svg", "ir-spectrum.svg"))));
    box.append(ir);
  }

  const t = h("table", { class: "list", id: "vib-modes" },
    h("thead", {}, h("tr", {}, h("th", {}, "#"), h("th", {}, "cm⁻¹"), h("th", {}, "sym"), h("th", {}, set.has_ir ? "IR km/mol" : ""))));
  const tb = h("tbody");
  set.modes.forEach((m, i) => {
    tb.append(h("tr", { class: m.freq < 0 ? "imag" : "", onclick: () => pickMode(i) },
      h("td", {}, m.index), h("td", {}, freqText(m.freq)), h("td", {}, m.sym || ""),
      h("td", {}, m.ir == null ? "" : h("span", { class: "ir-bar", style: `--w:${Math.min(100, (100 * m.ir) / (maxIR(set) || 1)).toFixed(0)}%` }, m.ir.toFixed(1)))));
  });
  t.append(tb);
  box.append(vibSec("Modes", h("div", { class: "scroll" }, t),
    h("div", { class: "btn-row" }, vbtn("Save table (CSV)", saveModesCsv))));
  renderIR();
}
const maxIR = (set) => Math.max(0, ...set.modes.map((m) => m.ir || 0));

function renderVibControls() {
  const box = $("#vib-controls");
  if (!box || !VIB.set) return;
  box.innerHTML = "";
  const s = vibSec("Animation");
  const amp = h("input", { type: "range", min: 0.05, max: 1.2, step: 0.05, value: VIB.amp });
  const ampL = h("span", { class: "small muted" }, `${VIB.amp.toFixed(2)} Å`);
  amp.addEventListener("input", () => { VIB.amp = +amp.value; ampL.textContent = `${VIB.amp.toFixed(2)} Å`; });
  amp.addEventListener("change", () => { if (VIB.active) draw(); });
  const sp = h("input", { type: "range", min: 0.25, max: 3, step: 0.25, value: VIB.speed });
  sp.addEventListener("change", () => { VIB.speed = +sp.value; if (VIB.active) draw(); });
  const ar = h("input", { type: "checkbox", checked: VIB.arrows });
  ar.addEventListener("change", () => { VIB.arrows = ar.checked; if (VIB.active) draw(); });
  s.append(
    h("div", { class: "field" }, h("label", {}, "Amplitude"), h("div", { class: "vib-range" }, amp, ampL)),
    h("div", { class: "field" }, h("label", {}, "Speed"), sp),
    h("div", { class: "field" }, h("label", {}, "Displacement arrows"), ar),
    h("div", { class: "btn-row" },
      vbtn(VIB.active ? (VIB.playing ? "Pause" : "Play") : "Animate", () => (VIB.active ? togglePlay() : pickMode(VIB.cur)), true),
      vbtn("Stop", () => stopVib()),
      vbtn("Save animation (XYZ)", saveAnimation, false, "Multi-frame XYZ for VMD, Jmol, OVITO or a slide"),
      vbtn("Push along mode", displaceAlongMode, false, "Replace the structure with one displaced along this mode, to restart an optimisation off a saddle point")),
  );
  box.append(s);
}

// ------------------------------------------------------------------ IR spectrum
function irCurve(modes, fwhm, x0, x1, n = 700) {
  const g = fwhm / 2, xs = [], ys = [];
  for (let k = 0; k < n; k++) {
    const x = x0 + ((x1 - x0) * k) / (n - 1);
    let y = 0;
    for (const m of modes) if (m.ir && m.freq > 0) y += (m.ir * g * g) / ((x - m.freq) ** 2 + g * g);
    xs.push(x); ys.push(y);
  }
  return [xs, ys];
}

function renderIR() {
  const box = $("#vib-ir");
  if (!box || !VIB.set || !VIB.set.has_ir) return;
  box.innerHTML = "";
  const modes = VIB.set.modes;
  const fmax = Math.max(...modes.map((m) => m.freq));
  const x0 = Math.max(4000, Math.ceil((fmax + 200) / 500) * 500), x1 = 0; // high to low, as IR is drawn
  const [xs, ys] = irCurve(modes, VIB.fwhm, x1, x0);
  const W = 360, H = 200, L = 42, R = 10, T = 12, B = 30;
  const ymax = Math.max(...ys, ...modes.map((m) => m.ir || 0)) * 1.08 || 1;
  const X = (v) => L + ((x0 - v) / (x0 - x1)) * (W - L - R);
  const Y = (v) => H - B - (v / ymax) * (H - T - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart ir-chart" });
  for (const t of ticks(x1, x0, 8)) s.append(svg("line", { x1: X(t), x2: X(t), y1: T, y2: H - B, class: "grid" }), svg("text", { x: X(t), y: H - B + 13, "text-anchor": "middle" }, t));
  for (const t of ticks(0, ymax, 4)) s.append(svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, t));
  s.append(svg("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, class: "axis" }), svg("line", { x1: L, x2: L, y1: T, y2: H - B, class: "axis" }));
  s.append(svg("text", { x: (L + W - R) / 2, y: H - 3, "text-anchor": "middle" }, "wavenumber (cm⁻¹)"));
  s.append(svg("text", { x: 10, y: (T + H - B) / 2, transform: `rotate(-90 10 ${(T + H - B) / 2})`, "text-anchor": "middle" }, "intensity (km/mol)"));
  const d = xs.map((x, i) => `${i ? "L" : "M"}${X(x).toFixed(1)},${Y(ys[i]).toFixed(1)}`).join("");
  s.append(svg("path", { d, fill: "rgba(51,184,165,.12)", stroke: "#33b8a5", "stroke-width": 1.6 }));
  modes.forEach((m, i) => {
    if (m.ir == null || m.freq <= 0) return;
    const sel = VIB.active && i === VIB.cur;
    const line = svg("line", { x1: X(m.freq), x2: X(m.freq), y1: H - B, y2: Y(m.ir), stroke: sel ? "#ffffff" : "#e9a23b", "stroke-width": sel ? 2.4 : 1.3, class: "ir-stick" });
    const hit = svg("rect", { x: X(m.freq) - 4, y: T, width: 8, height: H - T - B, fill: "transparent", class: "ir-hit" });
    const tip = svg("title", {}, `Mode ${m.index}: ${m.freq.toFixed(1)} cm⁻¹, ${m.ir.toFixed(1)} km/mol`);
    hit.append(tip);
    hit.addEventListener("click", () => pickMode(i));
    s.append(line, hit);
  });
  if (VIB.active) {
    const m = modes[VIB.cur];
    if (m.freq > 0) s.append(svg("text", { x: X(m.freq), y: T + 2, "text-anchor": "middle", fill: "#fff", class: "ir-label" }, `${m.freq.toFixed(0)}`));
  }
  box.append(s);
}

// ------------------------------------------------------------------ saving
function csvDownload(name, text) { saveFile(name, btoa(unescape(encodeURIComponent(text)))); }
function saveModesCsv() {
  const set = VIB.set;
  const rows = ["mode,frequency_cm-1,imaginary,symmetry,ir_km_mol"].concat(set.modes.map((m) => `${m.index},${m.freq},${m.freq < 0},${m.sym || ""},${m.ir == null ? "" : m.ir}`));
  csvDownload(`${set.structure.name || "modes"}_modes.csv`, rows.join("\n") + "\n");
}
function saveSpectrumCsv() {
  const fmax = Math.max(...VIB.set.modes.map((m) => m.freq));
  const [xs, ys] = irCurve(VIB.set.modes, VIB.fwhm, 0, Math.max(4000, fmax + 200), 4001);
  csvDownload(`${VIB.set.structure.name || "ir"}_ir_fwhm${VIB.fwhm}.csv`, "wavenumber_cm-1,intensity\n" + xs.map((x, i) => `${x.toFixed(2)},${ys[i].toFixed(6)}`).join("\n") + "\n");
}
function saveSvg(sel, name) {
  const el = $(sel);
  if (!el) return;
  const c = el.cloneNode(true);
  c.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  c.insertBefore(svg("style", {}, "text{font:10px sans-serif;fill:#333}.grid{stroke:#e4e4e4}.axis{stroke:#555}"), c.firstChild);
  csvDownload(name, c.outerHTML);
}
function saveAnimation() {
  const set = VIB.set, m = set.modes[VIB.cur];
  const xyz = vibFrames(set.structure, m.vector, VIB.amp, 30).replace(/frame (\d+)/g, (_x, f) => `mode ${m.index} ${m.freq} cm-1 frame ${f}`);
  csvDownload(`${set.structure.name || "mode"}_mode${m.index}.xyz`, xyz);
}
async function displaceAlongMode() {
  const set = VIB.set, m = set.modes[VIB.cur];
  const r = await api("/api/vib/displace", { structure: structure(), vector: m.vector, amplitude: VIB.amp });
  setModel(r);
  toast(`Structure pushed ${VIB.amp.toFixed(2)} Å along mode ${m.index}. Save it and optimise again.`);
}

// ------------------------------------------------------------------ phonons
function defaultSupercell() {
  const m = S.model;
  if (!m || !m.lattice) return [2, 2, 2];
  return [m.lattice.a, m.lattice.b, m.lattice.c].map((L, i) => (m.pbc[i] ? Math.max(1, Math.ceil(10 / L)) : 1));
}
function phononSection() {
  const sc = defaultSupercell();
  const s = vibSec("Phonons (phonopy)");
  s.append(h("div", { class: "small muted" }, "Finite displacements: write the displaced supercells for the current crystal, run them, then read the forces back for the band structure and DOS."));
  const prog = h("select", { id: "ph-prog" }, h("option", { value: "vasp" }, "VASP"), h("option", { value: "qe" }, "Quantum ESPRESSO"));
  const cut = h("input", { id: "ph-cut", type: "number", value: 520, step: 10 });
  prog.addEventListener("change", () => { cut.value = prog.value === "vasp" ? 520 : 60; $("#ph-cut-l").textContent = prog.value === "vasp" ? "ENCUT (eV)" : "ecutwfc (Ry)"; });
  s.append(
    h("div", { class: "field" }, h("label", {}, "Program"), prog),
    h("div", { class: "field" }, h("label", {}, "Supercell"), h("div", { class: "inline3" }, ...sc.map((n, i) => h("input", { id: `ph-sc${i}`, type: "number", min: 1, max: 12, value: n })))),
    h("div", { class: "field" }, h("label", {}, "Displacement (Å)"), h("input", { id: "ph-dist", type: "number", value: 0.01, step: 0.005, min: 0.001 })),
    h("div", { class: "field" }, h("label", { id: "ph-cut-l" }, "ENCUT (eV)"), cut),
    h("div", { class: "btn-row" }, vbtn("Save displaced supercells…", phononSetup, true)),
    h("hr", { class: "vib-hr" }),
    h("div", { class: "small muted" }, "Read finished runs: choose phonopy_disp.yaml together with every vasprun.xml, OUTCAR or pw.x output (and BORN for LO–TO splitting). Outputs are matched to displacements by their positions, so names do not matter."),
    h("div", { class: "btn-row" },
      vbtn("Read finished runs…", phononCollect, true),
      vbtn("Plot band.yaml…", phononPlotYaml, false, "Plot phonopy's band.yaml, with total_dos.dat if you pick it too")),
  );
  return s;
}

async function phononSetup() {
  if (!needModel()) return;
  if (!S.model.pbc.some(Boolean)) { toast("Phonons need a periodic crystal. Load a CIF or POSCAR first.", "warn"); return; }
  const prog = $("#ph-prog").value;
  const cut = +$("#ph-cut").value;
  const options = prog === "vasp" ? { incar: { ENCUT: cut } } : { ecutwfc: cut, ecutrho: cut * 8 };
  const r = await api("/api/phonons/setup", {
    structure: structure(), program: prog,
    supercell: [0, 1, 2].map((i) => +$(`#ph-sc${i}`).value || 1),
    distance: +$("#ph-dist").value || 0.01, options,
  });
  await saveFile(r.filename, r.content_b64);
  toast(`${r.n_displacements} displaced supercell${r.n_displacements > 1 ? "s" : ""} of ${r.supercell_atoms} atoms written (k-mesh ${r.kpts.join("×")}).`);
}

async function phononCollect() {
  const files = await vibPick({ multiple: true });
  if (!files.length) return;
  const fd = new FormData();
  for (const f of files) fd.append("files", f, f.name);
  VIB.phonon = await api("/api/phonons/collect", fd);
  renderPhonons();
  toast(`Force constants from ${VIB.phonon.n_outputs} runs${VIB.phonon.nac ? ", with LO–TO splitting" : ""}.`);
}

async function phononPlotYaml() {
  const files = await vibPick({ multiple: true, accept: ".yaml,.yml,.dat" });
  const band = files.find((f) => /\.ya?ml$/i.test(f.name));
  if (!band) { if (files.length) toast("Pick band.yaml (and optionally total_dos.dat)", "warn"); return; }
  const dos = files.find((f) => /dos/i.test(f.name) && f !== band);
  const fd = new FormData(); fd.append("band", band); if (dos) fd.append("dos", dos);
  VIB.phonon = await api("/api/phonons/plot", fd);
  renderPhonons();
}

function renderPhonons() {
  const box = $("#ph-result");
  if (!box) return;
  box.innerHTML = "";
  const P = VIB.phonon;
  if (!P) return;
  const s = vibSec("Phonon band structure",
    h("span", { class: `badge ${P.stability.stable ? "ok" : "bad"}` }, P.stability.stable ? "stable" : "imaginary modes"));
  s.querySelector("h3").append(s.querySelector(".badge"));
  s.append(h("div", { class: `msg ${P.stability.stable ? "" : "err"}` }, P.stability.message));
  const unit = h("select", {}, ...Object.keys(PH_UNITS).map((u) => h("option", { value: u, selected: u === VIB.unit }, u)));
  unit.addEventListener("change", () => { VIB.unit = unit.value; renderPhonons(); });
  s.append(h("div", { id: "ph-plot" }, phononChart(P)));
  s.append(h("div", { class: "field" }, h("label", {}, "Units"), unit));
  const row = h("div", { class: "btn-row" }, vbtn("Save picture (SVG)", () => saveSvg("#ph-plot svg", "phonons.svg")));
  if (P.download) row.append(vbtn("Save FORCE_SETS + data…", () => saveFile(P.download.filename, P.download.content_b64)));
  if (P.gamma) row.append(vbtn("Animate Γ modes", () => { showModeSet(P.gamma, "gamma"); }, true));
  s.append(row);
  box.append(s);
}

function phononChart(P) {
  const f = PH_UNITS[VIB.unit];
  const segs = P.bands.segments, ticksX = P.bands.ticks;
  const hasDos = P.dos && P.dos.x && P.dos.x.length;
  const W = 360, H = 260, L = 40, T = 10, B = 24, DW = hasDos ? 62 : 0, gap = hasDos ? 6 : 0, R = 8;
  const bw = W - L - R - DW - gap;
  const xmax = segs[segs.length - 1].x[segs[segs.length - 1].x.length - 1];
  let ymin = Infinity, ymax = -Infinity;
  for (const sg of segs) for (const b of sg.bands) for (const v of b) { ymin = Math.min(ymin, v); ymax = Math.max(ymax, v); }
  ymin = Math.min(0, ymin) * f; ymax = ymax * f * 1.05 || 1;
  if (ymin < 0) ymin *= 1.1;
  const X = (v) => L + (v / xmax) * bw;
  const Y = (v) => H - B - ((v - ymin) / (ymax - ymin)) * (H - T - B);
  const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, class: "chart ph-chart" });
  if (ymin < 0) s.append(svg("rect", { x: L, y: Y(0), width: bw, height: Y(ymin) - Y(0), fill: "rgba(224,96,91,.10)" }));
  for (const t of ticks(ymin, ymax, 6)) s.append(svg("line", { x1: L, x2: L + bw, y1: Y(t), y2: Y(t), class: "grid" }), svg("text", { x: L - 4, y: Y(t) + 3, "text-anchor": "end" }, t));
  for (const t of ticksX) {
    s.append(svg("line", { x1: X(t.x), x2: X(t.x), y1: T, y2: H - B, class: "axis" }));
    s.append(svg("text", { x: X(t.x), y: H - B + 13, "text-anchor": "middle", class: "ph-label" }, t.label));
  }
  s.append(svg("line", { x1: L, x2: L + bw, y1: Y(0), y2: Y(0), stroke: "rgba(255,255,255,.25)", "stroke-dasharray": "3 3" }));
  s.append(svg("text", { x: 10, y: (T + H - B) / 2, transform: `rotate(-90 10 ${(T + H - B) / 2})`, "text-anchor": "middle" }, `frequency (${VIB.unit === "cm-1" ? "cm⁻¹" : VIB.unit})`));
  for (const sg of segs) {
    for (const b of sg.bands) {
      const d = sg.x.map((x, i) => `${i ? "L" : "M"}${X(x).toFixed(1)},${Y(b[i] * f).toFixed(1)}`).join("");
      const neg = Math.min(...b) < -10;
      s.append(svg("path", { d, fill: "none", stroke: neg ? "#e0605b" : "#33b8a5", "stroke-width": 1.3 }));
    }
  }
  s.append(svg("rect", { x: L, y: T, width: bw, height: H - T - B, fill: "none", class: "axis", stroke: "var(--line)" }));
  if (hasDos) {
    const x0 = L + bw + gap;
    const dmax = Math.max(...P.dos.y) || 1;
    const DX = (v) => x0 + (v / dmax) * (DW - 4);
    const d = P.dos.x.map((x, i) => `${i ? "L" : "M"}${DX(P.dos.y[i]).toFixed(1)},${Y(x * f).toFixed(1)}`).join("");
    s.append(svg("path", { d: d + `L${x0},${Y(P.dos.x[P.dos.x.length - 1] * f)}L${x0},${Y(P.dos.x[0] * f)}Z`, fill: "rgba(233,162,59,.18)", stroke: "#e9a23b", "stroke-width": 1.2 }));
    s.append(svg("rect", { x: x0, y: T, width: DW, height: H - T - B, fill: "none", stroke: "var(--line)" }));
    s.append(svg("text", { x: x0 + DW / 2, y: H - B + 13, "text-anchor": "middle" }, "DOS"));
  }
  return s;
}

// ------------------------------------------------------------------ start
function startVibrations() {
  renderVibTab();
  // keep the supercell guess in step with the structure that is loaded
  const tabBtn = $('#tabs button[data-tab="vib"]');
  if (tabBtn) tabBtn.addEventListener("click", () => {
    defaultSupercell().forEach((n, i) => { const el = $(`#ph-sc${i}`); if (el && !el.dataset.touched) el.value = n; });
  });
  $$('[id^="ph-sc"]').forEach((el) => el.addEventListener("input", () => { el.dataset.touched = "1"; }));
}
window.addEventListener("DOMContentLoaded", startVibrations);
