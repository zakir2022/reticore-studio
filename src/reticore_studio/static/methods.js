/* Reticore Studio: the Methods paragraph panel (Results tab).
 *
 * Reads the job the Calculation tab writes, or input and output files the
 * user opens, and writes the "Computational details" paragraph with a
 * citation for each method. Export as BibTeX or RIS. Uses the helpers in
 * studio.js (api, h, $, toast, saveFile); everything else stays inside this
 * file so it does not clash with the other panels.
 */
"use strict";

(() => {
  const M = { settings: null, files: {}, result: null, style: "numeric", studio: true, ase: false, timer: null };

  const PROGRAMS = [["", "–"], ["vasp", "VASP"], ["qe", "Quantum ESPRESSO"], ["cp2k", "CP2K"], ["orca", "ORCA"], ["gaussian", "Gaussian"], ["gamess", "GAMESS"]];
  const DISPERSION = [["", "none"], ["D2", "D2"], ["D3(0)", "D3 (zero damping)"], ["D3(BJ)", "D3 (Becke–Johnson)"], ["D4", "D4"], ["TS", "Tkatchenko–Scheffler"], ["MBD", "MBD"]];
  const SOLVATION = [["", "none"], ["CPCM", "CPCM"], ["SMD", "SMD"], ["IEFPCM", "IEFPCM"], ["PCM", "PCM"], ["VASPsol", "VASPsol"]];
  const PSEUDO_LIB = [["", "not named"], ["SSSP", "SSSP"], ["pslibrary", "PSlibrary"], ["GBRV", "GBRV"], ["SG15", "SG15"], ["PseudoDojo", "PseudoDojo"], ["ONCV", "ONCV"]];
  const STYLES = [["numeric", "Numbered [1]"], ["authoryear", "Author–year"], ["latex", "LaTeX \\cite{}"]];
  const PERIODIC = new Set(["vasp", "qe", "cp2k"]);

  // ------------------------------------------------------------------ helpers
  function b64(text) {
    const bytes = new TextEncoder().encode(text);
    let s = "";
    for (let i = 0; i < bytes.length; i += 0x8000) s += String.fromCharCode(...bytes.subarray(i, i + 0x8000));
    return btoa(s);
  }
  async function copy(text, what) {
    try { await navigator.clipboard.writeText(text); }
    catch (e) {
      const ta = h("textarea", { style: "position:fixed;left:-9999px" }); ta.value = text;
      document.body.append(ta); ta.select(); document.execCommand("copy"); ta.remove();
    }
    toast(`${what} copied`);
  }
  function openUrl(url) {
    if (window.pywebview && window.pywebview.api && window.pywebview.api.open_url) window.pywebview.api.open_url(url);
    else window.open(url, "_blank", "noopener");
  }
  function pick() {
    return new Promise((resolve) => {
      const i = h("input", { type: "file", multiple: true, style: "display:none" });
      i.addEventListener("change", () => { resolve([...i.files]); i.remove(); });
      document.body.append(i); i.click();
    });
  }
  const btn = (label, fn, cls = "") => h("button", { class: `btn small ${cls}`, onclick: () => Promise.resolve().then(fn).catch(() => {}) }, label);
  const select = (options, value, onchange) => {
    const s = h("select", { onchange: (e) => onchange(e.target.value) });
    for (const [v, l] of options) s.append(h("option", { value: v, selected: v === (value ?? "") }, l));
    return s;
  };
  const row = (label, input) => h("div", { class: "field" }, h("label", {}, label), input);

  // ------------------------------------------------------------------ reading
  async function fromFiles() {
    const files = await pick();
    if (!files.length) return;
    const fd = new FormData();
    for (const f of files) fd.append("files", f);
    const r = await api("/api/methods/read", fd);
    M.files = r.files;
    M.settings = r.settings;
    await write();
  }

  async function fromCalculation() {
    if (!needModel()) return;
    const opts = calcOptions();
    const job = await api("/api/inputs", { structure: structure(), program: S.program, options: opts });
    const molecular = !S.info.programs[S.program]?.periodic;
    const hints = { elements: [...new Set(S.model.symbols)] };
    if (molecular) {
      if (opts.method) hints.functional = opts.method;
      if (opts.basis) hints.basis = opts.basis;
    }
    const r = await api("/api/methods/read-text", { files: job.files, hints });
    M.files = r.files;
    M.settings = r.settings;
    showTab("results");
    await write();
    $("#methods-sec").scrollIntoView({ behavior: "smooth", block: "start" });
  }

  async function write() {
    if (!M.settings) return;
    M.result = await api("/api/methods/write", { settings: M.settings, style: M.style, studio: M.studio, ase: M.ase });
    render();
  }
  function rewriteSoon() { clearTimeout(M.timer); M.timer = setTimeout(() => write().catch(() => {}), 350); }

  // ------------------------------------------------------------------ settings editor
  function setKey(key, value) {
    if (value === "" || value == null) delete M.settings[key];
    else M.settings[key] = value;
    rewriteSoon();
  }
  function textField(label, key, conv = (x) => x) {
    const v = M.settings[key];
    const i = h("input", { value: v == null ? "" : Array.isArray(v) ? v.join(" ") : v, placeholder: "not found" });
    i.addEventListener("input", () => setKey(key, i.value.trim() === "" ? "" : conv(i.value.trim())));
    return row(label, i);
  }
  const num = (x) => (Number.isFinite(+x) ? +x : x);
  const grid = (x) => { const k = x.split(/[\s,x×]+/).map(Number).filter(Boolean); return k.length === 3 ? k : ""; };

  function editor() {
    const s = M.settings;
    const prog = s.program || "";
    const box = h("details", { class: "methods-edit", open: (M.result?.missing || []).length > 0 },
      h("summary", { class: "muted small" }, "Settings found in the files (edit to correct)"));
    box.append(row("Program", select(PROGRAMS, prog, (v) => { setKey("program", v); s.periodic = PERIODIC.has(v); renderSoon(); })));
    box.append(textField("Version", "version"));
    box.append(textField("Functional", "functional"));
    if (!PERIODIC.has(prog) || prog === "cp2k") box.append(textField("Basis set", "basis"));
    box.append(row("Dispersion", select(DISPERSION, s.dispersion, (v) => setKey("dispersion", v))));
    if (prog === "vasp") box.append(textField("Cutoff (eV)", "cutoff_ev", num));
    if (prog === "qe" || prog === "cp2k") box.append(textField("Cutoff (Ry)", "cutoff_ry", num));
    if (prog === "qe") box.append(row("Pseudopotentials", select(PSEUDO_LIB, s.pseudo_lib, (v) => setKey("pseudo_lib", v))));
    if (PERIODIC.has(prog)) box.append(textField("k-points", "kpoints", grid));
    box.append(row("Solvation", select(SOLVATION, s.solvation, (v) => setKey("solvation", v))));
    box.append(textField("Solvent", "solvent"));
    if (!PERIODIC.has(prog)) {
      box.append(textField("Charge", "charge", num));
      box.append(textField("Multiplicity", "multiplicity", num));
    }
    const read = Object.entries(M.files || {}).map(([n, k]) => `${n}${k ? "" : " (not recognised)"}`);
    if (read.length) box.append(h("div", { class: "small muted", style: "margin-top:4px" }, `Read: ${read.join(", ")}`));
    return box;
  }
  let renderTimer = null;
  function renderSoon() { clearTimeout(renderTimer); renderTimer = setTimeout(render, 400); }

  // ------------------------------------------------------------------ output
  function render() {
    const out = $("#methods-out");
    out.innerHTML = "";
    const r = M.result;
    if (!r) return;
    out.append(h("div", { class: "field" }, h("label", {}, "Citations"),
      select(STYLES, M.style, (v) => { M.style = v; write().catch(() => {}); })));
    const studio = h("input", { type: "checkbox", checked: M.studio, onchange: (e) => { M.studio = e.target.checked; write().catch(() => {}); } });
    const ase = h("input", { type: "checkbox", checked: M.ase, onchange: (e) => { M.ase = e.target.checked; write().catch(() => {}); } });
    out.append(h("div", { class: "methods-opts small" },
      h("label", {}, studio, " Cite Reticore Studio"), h("label", {}, ase, " Cite ASE")));

    out.append(h("div", { class: "methods-text", tabindex: 0 }, r.text));
    out.append(h("div", { class: "btn-row" },
      btn("Copy paragraph", () => copy(r.text, "Paragraph"), "primary"),
      btn("Copy references", () => copy(r.references.map((x) => `[${x.n}] ${x.text}`).join("\n"), "References")),
      btn("Save BibTeX…", () => saveFile("methods-references.bib", b64(r.bibtex))),
      btn("Save RIS…", () => saveFile("methods-references.ris", b64(r.ris)))));

    if (r.missing?.length) {
      const miss = h("div", { class: "methods-missing" }, h("div", { class: "small muted" }, "Check before you submit:"));
      for (const m of r.missing) miss.append(h("div", { class: "msg warn" }, m));
      out.append(miss);
    }
    out.append(editor());

    const list = h("ol", { class: "methods-refs" });
    for (const ref of r.references) {
      const li = h("li", {}, h("span", {}, ref.text.replace(/\s*https:\/\/doi\.org\/\S+$/, " ")));
      if (ref.doi) li.append(h("a", { href: "#", onclick: (e) => { e.preventDefault(); openUrl(`https://doi.org/${ref.doi}`); } }, `doi:${ref.doi}`));
      list.append(li);
    }
    out.append(h("div", { class: "small muted", style: "margin-top:8px" }, `References (${r.references.length})`), list);
  }

  // ------------------------------------------------------------------ build
  const CSS = `
  .methods-text { background: #ffffff; border: 1px solid var(--line); border-radius: 4px; padding: 9px 10px; margin: 8px 0 4px;
    font-size: 12.5px; line-height: 1.55; user-select: text; -webkit-user-select: text; white-space: normal; }
  .methods-opts { display: flex; gap: 14px; margin: 2px 0 4px; color: var(--muted); }
  .methods-opts label { display: flex; align-items: center; gap: 5px; cursor: pointer; }
  .methods-missing { margin-top: 8px; }
  .methods-edit { margin-top: 8px; }
  .methods-edit summary { cursor: pointer; padding: 3px 0; }
  .methods-refs { margin: 4px 0 0; padding-left: 22px; font-size: 11.5px; line-height: 1.45; color: var(--text); }
  .methods-refs li { margin-bottom: 4px; }
  .methods-refs a { color: var(--accent); text-decoration: none; word-break: break-all; }
  `;

  function build() {
    document.head.append(h("style", {}, CSS));
    const sec = h("div", { class: "section", id: "methods-sec" },
      h("h3", {}, "Methods paragraph"),
      h("div", { class: "small muted" },
        "Writes the Computational details section with a reference for the program, functional, basis set or pseudopotentials, dispersion, solvation and more. Use the job from the Calculation tab, or open input and output files (INCAR, KPOINTS, POTCAR, OUTCAR, vasprun.xml, pw.x, CP2K, ORCA, Gaussian or GAMESS). Every DOI is checked against Crossref."),
      h("div", { class: "btn-row" },
        btn("From the Calculation tab", fromCalculation, "primary"),
        btn("Open calculation files…", fromFiles)),
      h("div", { id: "methods-out" }));
    $("#tab-results").append(sec);
    // A shortcut next to "Save job folder" in the Calculation tab
    const save = $('[data-act="save-inputs"]');
    if (save) save.parentElement.append(h("button", { class: "btn", onclick: () => fromCalculation().catch(() => {}) }, "Methods paragraph"));
  }

  window.addEventListener("DOMContentLoaded", build);
  window.ReticoreMethods = { fromCalculation, write, state: M };
})();
