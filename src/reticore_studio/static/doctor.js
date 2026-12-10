/* Reticore Studio: the error doctor.
 *
 * Drop in the output of a failed run (and, if you have it, the input), get
 * the likely cause, the evidence lines, what to change with the source of
 * each advice, and a corrected input file. Loaded after studio.js and
 * tools.js and uses their helpers (h, $, api, modal, toast, saveFile).
 */
"use strict";

const D = { output: null, inputs: [], result: null, fileTab: 0, view: "diff", examples: null };

(function injectStyle() {
  const css = `
  .doc-wrap { width: min(980px, calc(92vw - 34px)); }
  .doc-pick { display: grid; grid-template-columns: 1fr 1fr; gap: 10px; }
  @media (max-width: 720px) { .doc-pick { grid-template-columns: 1fr; } }
  .doc-drop { border: 1.5px dashed var(--line); border-radius: 8px; padding: 12px; background: #ffffff; min-height: 92px; }
  .doc-drop.over { border-color: var(--accent); background: rgba(51,184,165,.08); }
  .doc-drop b { display: block; margin-bottom: 4px; }
  .doc-chip { display: inline-flex; align-items: center; gap: 6px; padding: 2px 8px; margin: 4px 4px 0 0; border: 1px solid var(--line); border-radius: 12px; font-size: 12px; background: var(--panel-2); }
  .doc-chip button { background: none; border: 0; color: var(--muted); cursor: pointer; padding: 0; font-size: 14px; line-height: 1; }
  .doc-bar { display: flex; align-items: center; gap: 10px; flex-wrap: wrap; margin: 12px 0 4px; }
  .doc-head { display: flex; align-items: center; gap: 10px; flex-wrap: wrap; padding: 10px 12px; border-radius: 8px; border: 1px solid var(--line); background: var(--panel-2); margin-top: 12px; }
  .doc-head .doc-prog { font-weight: 700; }
  .doc-head .sum { flex-basis: 100%; color: var(--muted); }
  .doc-card { border: 1px solid var(--line); border-left: 4px solid var(--danger); border-radius: 8px; padding: 10px 12px; margin-top: 10px; background: var(--panel-2); }
  .doc-card.warning { border-left-color: var(--accent-2); }
  .doc-card.info { border-left-color: var(--accent); }
  .doc-card h4 { margin: 0 0 6px; font-size: 14px; }
  .doc-card p { margin: 4px 0 8px; line-height: 1.45; }
  .doc-card .lbl { color: var(--muted); font-size: 11px; font-weight: 600; margin: 8px 0 3px; }
  .doc-card ul { margin: 2px 0 4px 18px; padding: 0; line-height: 1.45; }
  .doc-ev { margin: 0; background: #ffffff; border: 1px solid var(--line); border-radius: 4px; padding: 6px 8px; font: 11.5px/1.45 "Cascadia Mono", Consolas, "SF Mono", Menlo, monospace; white-space: pre-wrap; word-break: break-all; }
  .doc-ev .ln { color: var(--muted); user-select: none; }
  .doc-change { display: inline-block; margin: 3px 4px 0 0; padding: 2px 8px; border-radius: 4px; font: 12px "Cascadia Mono", Consolas, Menlo, monospace; background: #e8f0fb; color: var(--accent); }
  .doc-src a { color: var(--accent); }
  .doc-src li { margin: 2px 0; }
  .doc-files { margin-top: 14px; }
  .doc-diff { margin: 0; background: #ffffff; border: 1px solid var(--line); border-radius: 0 4px 4px 4px; padding: 6px 0; max-height: 340px; overflow: auto; font: 11.5px/1.5 "Cascadia Mono", Consolas, "SF Mono", Menlo, monospace; }
  .doc-diff div { padding: 0 10px; white-space: pre; }
  .doc-diff .add { background: #e6f4ea; color: #1e6b34; }
  .doc-diff .add::before { content: "+ "; color: var(--ok); }
  .doc-diff .del { background: #fbe9e8; color: #a3261f; text-decoration: line-through; text-decoration-color: rgba(224,96,91,.5); }
  .doc-diff .del::before { content: "- "; color: var(--danger); }
  .doc-diff .same::before { content: "  "; }
  .doc-diff .same { color: var(--muted); }
  .doc-note { font-size: 12px; color: var(--muted); margin: 6px 0; }
  .doc-ok { border-left-color: var(--ok); }
  #doc-results-card .btn { margin-top: 6px; }
  `;
  document.head.append(h("style", {}, css));
})();

const b64utf8 = (s) => btoa(unescape(encodeURIComponent(s)));
const doctorOpenLink = (url) => (typeof openExternal === "function" ? openExternal(url) : window.open(url, "_blank", "noopener"));

// ------------------------------------------------------------------ entry points
function openDoctor() {
  const body = h("div", { class: "doc-wrap" });
  body.append(h("p", { class: "small muted", style: "margin-top:0" },
    "Drop in the output of a run that failed. The doctor finds the error, explains the likely cause, cites the manual or developers' forum, and writes a corrected input. ",
    "Works with VASP, Quantum ESPRESSO, CP2K, ORCA, Gaussian, GAMESS, Siesta, Jaguar and QuantumATK."));

  const outBox = drop("Failed output", "OUTCAR, vasp.out or OSZICAR; pw.x, CP2K, ORCA, Gaussian (.log), GAMESS, Siesta, Jaguar or QuantumATK output.", false);
  const inBox = drop("Input files (optional)", "Add the input to get a corrected copy: INCAR/KPOINTS, .in, .inp, .gjf, .fdf or .py. ORCA, Gaussian, GAMESS and Siesta outputs carry their input, so this is optional for them.", true);
  body.append(h("div", { class: "doc-pick" }, outBox, inBox));

  const exSel = h("select", { class: "inp", style: "width:auto;max-width:100%" }, h("option", { value: "" }, "Try an example failure…"));
  exSel.addEventListener("change", () => { if (exSel.value) runExample(exSel.value); });
  body.append(h("div", { class: "doc-bar" },
    h("button", { class: "btn primary", id: "doc-run", onclick: runDoctor }, "Diagnose"),
    exSel,
    h("button", { class: "btn", onclick: sourcesDialog }, "What it knows…")));
  body.append(h("div", { id: "doc-out" }));

  modal("Error doctor", body, [["Close", null]]);
  renderPicked();
  if (D.result) renderDiagnosis();
  (D.examples ? Promise.resolve(D.examples) : api("/api/doctor/examples", undefined, { quiet: true }))
    .then((list) => { D.examples = list; for (const e of list) exSel.append(h("option", { value: e.name }, e.about)); })
    .catch(() => {});
}

function drop(title, hint, multiple) {
  const fileIn = h("input", { type: "file", hidden: true, multiple });
  const box = h("div", { class: "doc-drop", "data-kind": multiple ? "inputs" : "output" },
    h("b", {}, title), h("div", { class: "small muted" }, hint),
    h("div", { class: "doc-list" }),
    h("div", { class: "btn-row" }, h("button", { class: "btn", onclick: () => fileIn.click() }, multiple ? "Add input files…" : "Choose output…")),
    fileIn);
  const take = (files) => {
    if (!files.length) return;
    if (multiple) D.inputs.push(...files); else D.output = files[0];
    renderPicked();
  };
  fileIn.addEventListener("change", () => { take([...fileIn.files]); fileIn.value = ""; });
  box.addEventListener("dragover", (e) => { e.preventDefault(); box.classList.add("over"); });
  box.addEventListener("dragleave", () => box.classList.remove("over"));
  box.addEventListener("drop", (e) => { e.preventDefault(); box.classList.remove("over"); take([...e.dataTransfer.files]); });
  return box;
}

function renderPicked() {
  const outList = $('.doc-drop[data-kind="output"] .doc-list');
  const inList = $('.doc-drop[data-kind="inputs"] .doc-list');
  if (!outList) return;
  outList.innerHTML = ""; inList.innerHTML = "";
  if (D.output) outList.append(h("span", { class: "doc-chip" }, D.output.name, h("button", { title: "Remove", onclick: () => { D.output = null; renderPicked(); } }, "×")));
  D.inputs.forEach((f, i) => inList.append(h("span", { class: "doc-chip" }, f.name, h("button", { title: "Remove", onclick: () => { D.inputs.splice(i, 1); renderPicked(); } }, "×"))));
}

async function runDoctor() {
  if (!D.output) { toast("Choose the output of the failed run first", "warn"); return; }
  const fd = new FormData();
  fd.append("output", D.output);
  for (const f of D.inputs) fd.append("inputs", f);
  D.result = await api("/api/doctor", fd);
  D.fileTab = 0; D.view = "diff";
  renderDiagnosis();
}

async function runExample(name) {
  D.result = await api(`/api/doctor/example/${encodeURIComponent(name)}`);
  D.output = { name: D.result.example.output_name };
  D.inputs = D.result.example.inputs.map((n) => ({ name: n }));
  D.fileTab = 0; D.view = "diff";
  renderPicked();
  renderDiagnosis();
}

// ------------------------------------------------------------------ results
const STATUS = {
  failed: ["bad", "failed"], warning: ["warn", "warnings"], ok: ["ok", "finished normally"],
  stopped: ["warn", "stopped early"], unknown: ["warn", "not recognised"],
};

function renderDiagnosis() {
  const box = $("#doc-out");
  if (!box) return;
  const r = D.result;
  box.innerHTML = "";
  const [cls, word] = STATUS[r.status] || ["warn", r.status];
  box.append(h("div", { class: "doc-head" },
    r.program_label ? h("span", { class: "doc-prog" }, r.program_label) : null,
    h("span", { class: "muted" }, r.filename),
    h("span", { class: `badge ${cls}` }, word),
    h("div", { class: "sum" }, r.summary)));

  for (const f of r.findings) box.append(findingCard(f));

  const changed = r.files.filter((f) => f.changed || f.new);
  if (changed.length) box.append(filesPanel(changed));
  if (r.snippet.length) {
    const byFile = {};
    for (const s of r.snippet) (byFile[s.file] = byFile[s.file] || []).push(s.label);
    const sec = h("div", { class: "doc-card info" }, h("h4", {}, "Settings to change"),
      h("p", { class: "small muted" }, "Add the input file above to get a ready corrected copy. Until then, these are the changes:"));
    for (const [file, labels] of Object.entries(byFile)) {
      sec.append(h("div", { class: "lbl" }, file === "input" ? "input file" : file));
      sec.append(h("div", {}, ...labels.map((l) => h("span", { class: "doc-change" }, l))));
    }
    box.append(sec);
  }
}

function findingCard(f) {
  const card = h("div", { class: `doc-card ${f.severity}` });
  card.append(h("h4", {}, f.title));
  card.append(h("p", {}, f.cause));
  if (f.evidence.length) {
    card.append(h("div", { class: "lbl" }, "Found in the output"));
    const pre = h("pre", { class: "doc-ev" });
    for (const e of f.evidence) pre.append(h("span", { class: "ln" }, `line ${e.line}: `), e.text.trim(), "\n");
    card.append(pre);
  }
  card.append(h("div", { class: "lbl" }, "What to do"));
  card.append(h("ul", {}, ...f.advice.map((a) => h("li", {}, a))));
  if (f.changes.length) {
    card.append(h("div", { class: "lbl" }, "Changed in the corrected input"));
    card.append(h("div", {}, ...f.changes.map((c) => h("span", { class: "doc-change", title: c.file }, c.label))));
  }
  card.append(h("div", { class: "lbl" }, "Sources"));
  card.append(h("ul", { class: "doc-src small" }, ...f.sources.map((s) =>
    h("li", {}, h("a", { href: s.url, onclick: (e) => { e.preventDefault(); doctorOpenLink(s.url); } }, s.title)))));
  return card;
}

function filesPanel(files) {
  const wrap = h("div", { class: "doc-files" });
  const tab = Math.min(D.fileTab, files.length - 1);
  const f = files[tab];
  wrap.append(h("div", { class: "lbl small muted", style: "font-weight:600" }, "Corrected input"));
  const tabs = h("div", { class: "file-tabs" });
  files.forEach((x, i) => tabs.append(h("button", { class: i === tab ? "active" : "", onclick: () => { D.fileTab = i; renderDiagnosis(); } }, x.name)));
  for (const [v, label] of [["diff", "Changes"], ["full", "Full file"]])
    tabs.append(h("button", { class: D.view === v ? "active" : "", style: v === "diff" ? "margin-left:auto" : "", onclick: () => { D.view = v; renderDiagnosis(); } }, label));
  wrap.append(tabs);
  const pre = h("div", { class: "doc-diff" });
  if (D.view === "full") for (const line of f.corrected.split("\n")) pre.append(h("div", { class: "same" }, line));
  else {
    // show changed lines with three lines of context
    const d = f.diff, keep = new Set();
    d.forEach((x, i) => { if (x.op !== "=") for (let k = i - 3; k <= i + 3; k++) keep.add(k); });
    let gap = false;
    d.forEach((x, i) => {
      if (!keep.has(i)) { if (!gap) pre.append(h("div", { class: "same" }, "…")); gap = true; return; }
      gap = false;
      pre.append(h("div", { class: x.op === "+" ? "add" : x.op === "-" ? "del" : "same" }, x.text));
    });
  }
  wrap.append(pre);
  if (f.rebuilt) wrap.append(h("div", { class: "doc-note" }, "No input was given, so the doctor rebuilt it from the copy the program prints into its output."));
  if (f.new) wrap.append(h("div", { class: "doc-note" }, "A new file written by the doctor."));
  wrap.append(h("div", { class: "btn-row" },
    h("button", { class: "btn primary", onclick: () => saveFile(f.name, b64utf8(f.corrected)) }, `Save ${f.name}…`),
    h("button", { class: "btn", onclick: () => (typeof copyText === "function" ? copyText(f.corrected) : navigator.clipboard.writeText(f.corrected)) }, "Copy")));
  return wrap;
}

async function sourcesDialog() {
  const d = await api("/api/doctor/sources");
  const list = h("ul", { class: "doc-src small", style: "max-height:60vh;overflow:auto;margin:0;padding-left:18px" },
    ...d.sources.map((s) => h("li", {}, h("a", { href: s.url, onclick: (e) => { e.preventDefault(); doctorOpenLink(s.url); } }, s.title))));
  const progs = {};
  for (const r of d.rules) progs[r.program] = (progs[r.program] || 0) + 1;
  const close = modal("What the error doctor knows", h("div", { style: "max-width:640px" },
    h("p", { class: "small" }, `${d.rules.length} failure checks: ` + Object.entries(progs).map(([p, n]) => `${p} ${n}`).join(", ") + "."),
    h("p", { class: "small muted" }, "Every check cites the program's manual or wiki, or an answer from the developers or experienced users on the program's forum or mailing list:"),
    list), [["Back", () => { setTimeout(openDoctor, 0); }]]);
  return close;
}

// ------------------------------------------------------------------ Results tab card
(function addResultsCard() {
  const tab = document.getElementById("tab-results");
  if (!tab) return;
  const card = h("div", { class: "section", id: "doc-results-card" },
    h("h3", {}, "Run failed?"),
    h("div", { class: "small muted" }, "The error doctor reads the output, explains the error with sources, and writes a corrected input."),
    h("button", { class: "btn primary", onclick: openDoctor }, "Open the error doctor…"));
  tab.insertBefore(card, tab.children[1] || null);
})();
