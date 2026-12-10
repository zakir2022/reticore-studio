/* Reticore Studio: the project notebook.
 *
 * Every calculation built (Calculation > Save job folder), read (Results >
 * Open output file), submitted to a cluster or read back from a cluster
 * folder is saved in the open project with its structure, inputs, key
 * results, status, tags and notes. The project is a folder holding one
 * SQLite file, so it can be copied or synced like any other folder.
 *
 * This file stands on its own: it adds the Notebook tab and its styles to
 * the page, and it notices the calculations by watching the page's own API
 * replies, so the other panels need no changes to feed it. Loaded before
 * studio.js; it only uses studio.js helpers once the page has started.
 */
"use strict";

const NB = {
  state: null,            // {project, recent, auto, tags, statuses}
  entries: [],
  q: "", tag: "", status: "", program: "",
  picked: new Set(),      // ticked entries (compare / export)
  sort: { key: "id", dir: 1 },
  unit: "eV",
  ref: null,              // reference entry for relative energies
  lastSig: null,
  ready: false,
};
const NB_UNITS = { eV: 1, "kJ/mol": 96.485332, "kcal/mol": 23.060548, meV: 1000 };
const NB_STATUS_CLASS = { planned: "", submitted: "warn", running: "warn", done: "ok", failed: "bad" };

// ------------------------------------------------------------------ watching the page's API calls
(function watchApi() {
  const realFetch = window.fetch.bind(window);
  window.fetch = async (input, init = {}) => {
    const resp = await realFetch(input, init);
    try {
      const url = typeof input === "string" ? input : input.url;
      const path = new URL(url, location.href).pathname;
      if (resp.ok && NB.ready && !path.startsWith("/api/notebook")) nbObserve(path, init, resp.clone()).catch(() => {});
    } catch (e) { /* never get in the way of the page */ }
    return resp;
  };
})();

async function nbObserve(path, init, resp) {
  if (!NB.state?.auto) return;
  const body = () => (typeof init.body === "string" ? JSON.parse(init.body) : null);
  if (path === "/api/inputs/zip") return nbRecordInputs(body());
  if (path === "/api/result" && init.body instanceof FormData) return nbRecordResult(init.body.get("file"), await resp.json());
  let m = path.match(/^\/api\/remote\/([^/]+)\/submit$/);
  if (m) return nbRecordJob(m[1], body(), await resp.json());
  m = path.match(/^\/api\/remote\/([^/]+)\/result$/);
  if (m) return nbRecordRemoteResult(body(), await resp.json());
}

// Like studio.js api(), plus PATCH and DELETE.
async function nbApi(path, body, opts = {}) {
  const headers = { "X-Studio-Token": S.token || "" };
  const init = { method: opts.method || (body === undefined ? "GET" : "POST"), headers };
  if (body instanceof FormData) init.body = body;
  else if (body !== undefined && body !== null) { headers["Content-Type"] = "application/json"; init.body = JSON.stringify(body); }
  busy(true);
  try {
    const r = await fetch(path, init);
    const data = await r.json().catch(() => ({}));
    if (!r.ok) throw new Error(typeof data.detail === "string" ? data.detail : r.statusText);
    return data;
  } catch (e) {
    if (!opts.quiet) toast(e.message, "err");
    throw e;
  } finally { busy(false); }
}
const nbPost = (path, body) => nbApi(path, body, { quiet: true });

async function nbRecordInputs(req) {
  if (!req?.structure) return;
  const sig = JSON.stringify([req.structure.symbols, req.structure.positions, req.program, req.options]);
  if (sig === NB.lastSig) return;
  NB.lastSig = sig;
  let files = {};
  try { files = (await nbPost("/api/inputs", req)).files; } catch (e) { /* keep the entry without files */ }
  const e = await nbPost("/api/notebook/entries", {
    kind: "input", title: req.structure.name || "", program: req.program, structure: req.structure,
    options: req.options, files, status: "planned",
  });
  toast(`Saved in the notebook as #${e.id}`);
  nbRefresh();
}

async function nbRecordResult(file, res) {
  if (!res) return;
  const title = (res.filename || "").replace(/\.[^.]+$/, "") || res.structure?.name || "";
  const e = await nbPost("/api/notebook/entries", { kind: "result", title, results: res, link: true });
  if (file && file.size <= 25 * 1024 * 1024) {
    const fd = new FormData(); fd.append("file", file); fd.append("parse", "false");
    try { await nbApi(`/api/notebook/entries/${e.id}/output`, fd, { quiet: true }); } catch (err) { /* results are kept anyway */ }
  }
  toast(e.linked ? `Result added to notebook entry #${e.id}` : `Saved in the notebook as #${e.id}`);
  nbRefresh();
}

async function nbRecordJob(cid, req, rec) {
  if (!rec?.id) return;
  let files = {};
  if (req?.structure) {
    // the inputs as submitted, kept in case no entry for them exists yet
    const { cluster, ...plain } = req.options || {};
    try { files = (await nbPost("/api/inputs", { structure: req.structure, program: req.program, options: plain })).files; } catch (e) { /* keep the job anyway */ }
  }
  const e = await nbPost("/api/notebook/job", {
    server: rec.server, id: String(rec.id), folder: rec.folder, program: rec.program, name: rec.name,
    scheduler: rec.scheduler, submitted: rec.submitted, structure: req?.structure, options: req?.options, files,
  });
  toast(`Job ${rec.id} recorded in notebook entry #${e.id}`);
  nbRefresh();
}

async function nbRecordRemoteResult(req, res) {
  if (!req?.path || !res) return;
  const r = await nbPost("/api/notebook/job-result", { path: req.path, results: res });
  if (r.matched) { toast(`Result added to notebook entry #${r.entry.id}`); nbRefresh(); }
  else nbRecordResult(null, res);
}

// ------------------------------------------------------------------ the tab
function nbInstall() {
  if (!$("#nb-css")) document.head.append(h("link", { id: "nb-css", rel: "stylesheet", href: "/static/notebook.css" }));
  if (!$('#tabs button[data-tab="notebook"]')) {
    const b = h("button", { "data-tab": "notebook" }, "Notebook");
    b.addEventListener("click", () => { showTab("notebook"); nbRefresh(); });
    $("#tabs").append(b);
    $("#side").append(h("section", { class: "tab", id: "tab-notebook" }));
  }
}

async function nbStart() {
  nbInstall();
  try { NB.state = await nbApi("/api/notebook", undefined, { quiet: true }); } catch (e) { $("#tab-notebook").append(h("p", { class: "muted" }, `The notebook could not open: ${e.message}`)); return; }
  NB.ready = true;
  await nbRefresh();
}

let nbTimer = null;
function nbRefreshSoon() { clearTimeout(nbTimer); nbTimer = setTimeout(nbRefresh, 220); }
async function nbRefresh() {
  if (!NB.ready) return;
  const qs = new URLSearchParams({ q: NB.q, tag: NB.tag, status: NB.status, program: NB.program });
  try {
    const [st, list] = await Promise.all([nbApi("/api/notebook", undefined, { quiet: true }), nbApi(`/api/notebook/entries?${qs}`, undefined, { quiet: true })]);
    NB.state = st; NB.entries = list.entries;
  } catch (e) { return; }
  const ids = new Set(NB.entries.map((e) => e.id));
  NB.picked.forEach((i) => { if (!ids.has(i)) NB.picked.delete(i); });
  nbRender();
}

function nbRender() {
  const box = $("#tab-notebook");
  const focus = document.activeElement?.id;
  const scrolled = $(".nb-list", box)?.scrollTop || 0;
  box.innerHTML = "";
  const p = NB.state.project;
  box.append(h("div", { class: "section nb-project" },
    h("div", { class: "nb-proj-row" },
      h("div", { class: "nb-proj-name" },
        h("span", { class: "nb-proj-icon" }, "▤"),
        h("div", {}, h("b", {}, p.name), h("div", { class: "small muted nb-path", title: p.folder }, p.folder))),
      h("button", { class: "btn small", onclick: nbProjectDialog }, "Switch…")),
    h("label", { class: "nb-auto small" }, h("input", { type: "checkbox", checked: NB.state.auto, onchange: (e) => nbSetAuto(e.target.checked) }),
      " Save every calculation I build, read or submit")));

  const search = h("input", { id: "nb-q", class: "inp", type: "search", placeholder: "Search titles, notes, tags, formula, job…", value: NB.q,
    oninput: (e) => { NB.q = e.target.value; nbRefreshSoon(); } });
  const filt = (id, label, options, key) => {
    const s = h("select", { id, class: "inp", onchange: (e) => { NB[key] = e.target.value; nbRefresh(); } }, h("option", { value: "" }, label));
    for (const o of options) s.append(h("option", { value: o, selected: NB[key] === o }, o));
    return s;
  };
  const progs = Object.keys(S.info?.programs || {});
  box.append(h("div", { class: "section" },
    h("h3", {}, "Calculations", h("span", { class: "muted small" }, `${NB.entries.length} of ${p.entries}`)),
    search,
    h("div", { class: "nb-filters" },
      filt("nb-tag", "All tags", NB.state.tags, "tag"),
      filt("nb-status", "Any status", NB.state.statuses, "status"),
      filt("nb-prog", "Any program", progs, "program")),
    h("div", { class: "btn-row nb-actions" },
      h("button", { id: "nb-cmp-btn", class: "btn primary small", onclick: nbCompare }),
      h("button", { id: "nb-exp-btn", class: "btn small", onclick: () => nbBundle() }),
      h("button", { class: "btn small", onclick: nbAddCurrent, title: "Add the structure in the 3D view as a planned calculation" }, "+ Current structure")),
    nbList()));
  nbButtons();
  $(".nb-list", box).scrollTop = scrolled;
  if (focus && $(`#${focus}`)) { const el = $(`#${focus}`); el.focus(); if (el.setSelectionRange && el.type === "search") el.setSelectionRange(el.value.length, el.value.length); }
}

function nbList() {
  const wrap = h("div", { class: "nb-list" });
  if (!NB.entries.length) {
    wrap.append(h("div", { class: "nb-empty" }, NB.state.project.entries
      ? "Nothing matches the search."
      : h("span", {}, "No calculations yet. Save a job folder from the ", h("b", {}, "Calculation"), " tab or open an output in ", h("b", {}, "Results"), ", and it appears here.")));
    return wrap;
  }
  for (const e of NB.entries) {
    const tick = h("input", { type: "checkbox", checked: NB.picked.has(e.id), title: "Tick to compare or export",
      onclick: (ev) => {
        ev.stopPropagation();
        ev.target.checked ? NB.picked.add(e.id) : NB.picked.delete(e.id);
        ev.target.closest(".nb-card").classList.toggle("sel", ev.target.checked);
        nbButtons();
      } });
    const nums = [];
    if (e.energy_ev != null) nums.push(h("span", {}, "E ", h("b", {}, fmt(e.energy_ev, 4)), " eV"));
    if (e.gap_ev != null) nums.push(h("span", {}, "gap ", h("b", {}, fmt(e.gap_ev, 2)), " eV"));
    if (e.job) nums.push(h("span", { class: "nb-job" }, `job ${e.job.id}${e.job.server ? ` @ ${e.job.server}` : ""}`));
    wrap.append(h("div", { class: `nb-card ${NB.picked.has(e.id) ? "sel" : ""}`, onclick: () => nbOpen(e.id) },
      tick,
      h("div", { class: "nb-card-main" },
        h("div", { class: "nb-card-top" },
          h("span", { class: "nb-id" }, `#${e.id}`),
          h("b", { class: "nb-title" }, e.title || e.formula || "Untitled"),
          h("span", { class: `badge ${NB_STATUS_CLASS[e.status] || ""} nb-status` }, e.status)),
        h("div", { class: "small muted" }, [nbProgLabel(e.program), e.formula, e.natoms ? `${e.natoms} atoms` : null, nbWhen(e.created)].filter(Boolean).join(" · ")),
        nums.length ? h("div", { class: "small nb-nums" }, ...nums) : null,
        e.tags ? h("div", { class: "nb-tags" }, ...e.tags.split(", ").map((t) => h("span", { class: "nb-tag", onclick: (ev) => { ev.stopPropagation(); NB.tag = t; nbRefresh(); } }, t))) : null,
        e.notes ? h("div", { class: "small nb-note" }, e.notes.split("\n")[0].slice(0, 140)) : null)));
  }
  return wrap;
}

function nbButtons() {
  const n = NB.picked.size;
  $("#nb-cmp-btn").textContent = n > 1 ? `Compare ${n} ticked` : "Compare in a table";
  $("#nb-exp-btn").textContent = n ? `Export ${n} as bundle…` : "Export bundle…";
}

const nbProgLabel = (k) => (k ? S.info?.programs?.[k]?.label?.replace(/ \(.*\)$/, "") || k.toUpperCase() : null);
function nbWhen(t) {
  const d = new Date(t * 1000), now = new Date();
  return d.toDateString() === now.toDateString() ? d.toLocaleTimeString([], { hour: "2-digit", minute: "2-digit" }) : d.toLocaleDateString();
}

async function nbSetAuto(on) {
  const r = await nbApi("/api/notebook/settings", { auto: on });
  NB.state.auto = r.auto;
  toast(on ? "New calculations are saved in the notebook" : "The notebook only keeps what you add yourself");
}

// ------------------------------------------------------------------ projects
function nbProjectDialog() {
  const p = NB.state.project;
  const folder = h("input", { value: p.folder, style: "width:100%" });
  const name = h("input", { value: p.name, style: "width:100%" });
  const desc = h("textarea", { class: "inp", rows: 3, placeholder: "What this project is about (goes into the bundle README)" });
  desc.value = p.description || "";
  const browse = window.pywebview?.api?.pick_folder
    ? h("button", { class: "btn small", onclick: async () => { const f = await window.pywebview.api.pick_folder(); if (f) folder.value = f; } }, "Browse…") : null;
  const recent = h("div", { class: "nb-recent" });
  for (const r of NB.state.recent) {
    if (r.folder === p.folder) continue;
    recent.append(h("button", { class: "nb-recent-item", disabled: !r.exists, title: r.exists ? r.folder : "This folder is gone", onclick: () => { folder.value = r.folder; name.value = r.name; } },
      h("b", {}, r.name), h("span", { class: "small muted" }, r.folder)));
  }
  modal("Project", h("div", { style: "width:520px" },
    h("p", { class: "small muted" }, "A project is a folder. Its notebook is one file in it, reticore-notebook.sqlite, so you can copy, sync or back up the folder and open it on another computer. Type a new folder to start a new project."),
    field("Folder", h("div", { class: "nb-folder-row" }, folder, browse)),
    field("Name", name),
    h("div", { class: "field nb-desc" }, h("label", {}, "Description"), desc),
    recent.childElementCount ? h("div", {}, h("h4", { class: "nb-h4" }, "Recent projects"), recent) : null),
  [["Cancel", null], ["Open project", async () => {
    try { NB.state = await nbApi("/api/notebook/project", { folder: folder.value, name: name.value || null, description: desc.value }); }
    catch (e) { return false; }
    NB.picked.clear(); NB.tag = ""; NB.q = "";
    toast(`Project ${NB.state.project.name} is open`);
    nbRefresh();
  }, true]]);
}

// ------------------------------------------------------------------ one entry
async function nbAddCurrent() {
  if (!needModel()) return;
  const e = await nbPost("/api/notebook/entries", { kind: "input", title: S.model.name || "", program: S.program, structure: structure(), status: "planned" });
  await nbRefresh();
  nbOpen(e.id);
}

async function nbOpen(id) {
  NB.lastOpen = id;
  const e = await nbApi(`/api/notebook/entries/${id}`, undefined);
  const title = h("input", { value: e.title || "", placeholder: e.formula || "Title", style: "width:100%" });
  const status = h("select", {}, ...NB.state.statuses.map((s) => h("option", { value: s, selected: s === e.status }, s)));
  const tags = h("input", { value: e.tags, placeholder: "e.g. HER, Co-porphyrin, PBE+U", list: "nb-taglist", style: "width:100%" });
  const taglist = h("datalist", { id: "nb-taglist" }, ...NB.state.tags.map((t) => h("option", { value: t })));
  const notes = h("textarea", { class: "inp nb-notes", rows: 6, placeholder: "What you changed, why, what you saw. Plain text." });
  notes.value = e.notes || "";
  const save = async (quietly = false) => {
    const changes = { title: title.value, status: status.value, tags: tags.value, notes: notes.value };
    await nbApi(`/api/notebook/entries/${id}`, changes, { method: "PATCH" });
    if (!quietly) toast(`Saved #${id}`);
    nbRefresh();
  };

  const res = e.results || {};
  const lv = res.levels || {};
  const rows = [["Program", nbProgLabel(e.program) || "–"], ["Formula", e.formula ? `${e.formula} (${e.natoms ?? "?"} atoms${e.periodic ? ", periodic" : ""})` : "–"]];
  if (e.energy_ev != null) rows.push(["Energy", `${fmt(e.energy_ev, 6)} eV  (${fmt(e.energy_ev / 27.211386, 8)} Eh)`]);
  if (e.converged != null) rows.push(["Converged", e.converged ? "yes" : "no"]);
  if (lv.homo_ev != null && lv.lumo_ev != null) rows.push(["HOMO / LUMO", `${fmt(lv.homo_ev, 3)} / ${fmt(lv.lumo_ev, 3)} eV`]);
  if (lv.vbm_ev != null && lv.cbm_ev != null) rows.push(["VBM / CBM", `${fmt(lv.vbm_ev, 3)} / ${fmt(lv.cbm_ev, 3)} eV`]);
  if (e.gap_ev != null) rows.push(["Gap", `${fmt(e.gap_ev, 3)} eV`]);
  if (e.fermi_ev != null) rows.push(["Fermi level", `${fmt(e.fermi_ev, 3)} eV`]);
  if (e.max_force != null) rows.push(["Max force", `${fmt(e.max_force, 4)} eV/Å`]);
  if (e.magnetization != null) rows.push(["Magnetisation", `${fmt(e.magnetization, 3)} μB`]);
  if (res.n_ionic_steps != null) rows.push(["Ionic steps", res.n_ionic_steps]);
  if (res.excitations?.length) rows.push(["Excitations", `${res.excitations.length}, first at ${fmt(res.excitations[0].wavelength_nm, 1)} nm`]);
  const opts = e.options ? Object.entries(e.options).filter(([k, v]) => v !== "" && v != null && v !== false && k !== "cluster") : [];
  if (opts.length) rows.push(["Settings", opts.map(([k, v]) => `${k}=${Array.isArray(v) ? v.join("×") : v}`).join(", ")]);
  rows.push(["Saved", `${new Date(e.created * 1000).toLocaleString()}${e.updated - e.created > 60 ? `, changed ${new Date(e.updated * 1000).toLocaleString()}` : ""}`]);
  const kv = h("div", { class: "kv nb-kv" });
  for (const [k, v] of rows) kv.append(h("div", {}, k), h("div", {}, String(v)));

  const files = h("div", { class: "nb-files" });
  for (const f of e.files) {
    files.append(h("div", { class: "nb-file" },
      h("span", { class: `nb-role ${f.role}` }, f.role === "input" ? "in" : "out"),
      h("span", { class: "nb-fname" }, f.name), h("span", { class: "muted small" }, nbSize(f.size)),
      f.stored ? h("button", { class: "btn small", onclick: () => nbViewFile(f) }, "View") : h("span", { class: "muted small" }, "too large, not kept"),
      f.stored ? h("button", { class: "btn small", onclick: async () => { const r = await nbApi(`/api/notebook/files/${f.id}`); saveFile(r.filename, r.content_b64); } }, "Save…") : null));
  }
  if (!e.files.length) files.append(h("div", { class: "muted small" }, "No files kept yet."));

  const jobBox = e.job ? nbJobBox(e) : null;
  const geo = (s, label) => s ? h("button", { class: "btn", onclick: () => { $("#modal-back").classList.remove("open"); nbRebuild(s); } }, label) : null;
  const body = h("div", { class: "nb-detail" },
    h("div", { class: "nb-detail-grid" },
      h("div", {},
        field("Title", title), field("Status", status), field("Tags", tags), taglist,
        h("h4", { class: "nb-h4" }, "Notes"), notes),
      h("div", {}, h("h4", { class: "nb-h4", style: "margin-top:0" }, "Results"), kv, jobBox)),
    h("h4", { class: "nb-h4" }, "Files"), files,
    h("div", { class: "btn-row" },
      geo(e.structure, "Load structure in 3D"),
      geo(res.final_structure, "Load final geometry"),
      e.options && e.program ? h("button", { class: "btn", onclick: () => nbReuse(e) }, "Reuse settings in Calculation") : null,
      h("button", { class: "btn", onclick: () => nbAttach(id) }, "Attach output file…"),
      h("button", { class: "btn", onclick: () => nbBundle([id]) }, "Export bundle…"),
      h("button", { class: "btn nb-danger", onclick: () => nbDelete(e) }, "Delete")));
  modal(`#${e.id} ${e.title || e.formula || "Calculation"}`, body, [["Close", null], ["Save", () => save(), true]]);
}

async function nbRebuild(s) {
  // the stored structure has no bonds; let the server rebuild the view model
  try { const m = await api("/api/model", s); setModel(m); draw(true); toast("Loaded in the 3D view"); } catch (e) { /* toast shown */ }
}

function nbReuse(e) {
  const o = { ...e.options };
  if (o.metal_index != null && o.metal_index !== "") o.metal_index = +o.metal_index + 1; else o.metal_index = "";
  if (Array.isArray(o.kpts)) o.kpts = o.kpts.join(" "); else if (o.kpts == null) o.kpts = "";
  for (const k of Object.keys(calcState)) if (k in o && typeof o[k] !== "object") calcState[k] = o[k] ?? calcState[k];
  if (S.info.programs[e.program]) S.program = e.program;
  S.files = null;
  if (e.structure) nbRebuild(e.structure);
  $("#modal-back").classList.remove("open");
  showTab("calc");
  renderCalcForm();
  toast(`Calculation tab set up as #${e.id}`);
}

async function nbAttach(id) {
  const f = await new Promise((resolve) => {
    const i = h("input", { type: "file", style: "display:none" });
    i.addEventListener("change", () => { resolve(i.files[0]); i.remove(); });
    document.body.append(i); i.click();
  });
  if (!f) return;
  const fd = new FormData(); fd.append("file", f);
  try { await nbApi(`/api/notebook/entries/${id}/output`, fd); } catch (e) { nbRefresh(); return; }
  toast(`Read ${f.name} into #${id}`);
  await nbRefresh();
  nbOpen(id);
}

async function nbViewFile(f) {
  const r = await nbApi(`/api/notebook/files/${f.id}`);
  let text;
  try { text = new TextDecoder().decode(Uint8Array.from(atob(r.content_b64), (c) => c.charCodeAt(0))); } catch (e) { text = "(binary file)"; }
  const back = () => { nbOpen(NB.lastOpen); return false; };
  modal(f.name, h("pre", { class: "code nb-file-view" }, text.length > 400000 ? `${text.slice(0, 400000)}\n…` : text), [["Back", back]]);
}

async function nbDelete(e) {
  const yes = await new Promise((resolve) => modal("Delete from the notebook", h("p", {}, `Delete #${e.id} ${e.title || e.formula || ""} and its kept files from the notebook? Files elsewhere on your computer or cluster are not touched.`),
    [["Keep it", () => resolve(false)], ["Delete", () => resolve(true), true]]));
  if (!yes) return;
  await nbApi(`/api/notebook/entries/${e.id}`, undefined, { method: "DELETE" });
  NB.picked.delete(e.id);
  toast(`Deleted #${e.id}`);
  nbRefresh();
}

const nbSize = (n) => (n > 1e6 ? `${(n / 1e6).toFixed(1)} MB` : n > 1e3 ? `${(n / 1e3).toFixed(0)} kB` : `${n} B`);

// ------------------------------------------------------------------ cluster jobs (when the Server window is there)
const nbHasServer = () => typeof showServer === "function" && typeof SV !== "undefined";

function nbJobBox(e) {
  const j = e.job;
  const out = h("div", { class: "nb-jobbox" },
    h("h4", { class: "nb-h4" }, "Cluster job"),
    h("div", { class: "kv" },
      h("div", {}, "Job"), h("div", {}, `${j.id || "–"}${j.scheduler ? ` (${j.scheduler})` : ""}`),
      h("div", {}, "Server"), h("div", {}, j.server || "–"),
      h("div", {}, "Folder"), h("div", { class: "nb-path" }, j.folder || "–"),
      j.submitted ? h("div", {}, "Submitted") : null, j.submitted ? h("div", {}, new Date(j.submitted * 1000).toLocaleString()) : null),
    h("div", { id: "nb-jobstate", class: "small" }));
  if (nbHasServer()) {
    out.append(h("div", { class: "btn-row" },
      h("button", { class: "btn small", onclick: () => nbJobCheck(e) }, "Check the queue"),
      h("button", { class: "btn small", onclick: () => nbJobFolder(e) }, "Open the folder")));
  } else out.append(h("div", { class: "small muted" }, "Connect to the server in the Server window to check this job."));
  return out;
}

async function nbConnFor(job) {
  const list = (await nbApi("/api/remote/connections", undefined, { quiet: true })).connections || [];
  return list.find((c) => c.name === job.server) || null;
}

async function nbJobCheck(e) {
  const box = $("#nb-jobstate");
  const c = await nbConnFor(e.job).catch(() => null);
  if (!c) { box.textContent = `Not connected to ${e.job.server}. Connect in the Server window first.`; return; }
  box.textContent = "Asking the scheduler…";
  let q;
  try { q = await nbApi(`/api/remote/${c.id}/queue${e.job.scheduler ? `?scheduler=${e.job.scheduler}` : ""}`, undefined, { quiet: true }); }
  catch (err) { box.textContent = err.message; return; }
  const live = (q.jobs || []).find((x) => String(x.id) === String(e.job.id));
  let status = e.status;
  if (live) {
    box.innerHTML = "";
    box.append(h("span", { class: "badge warn" }, live.state), ` ${live.elapsed ? `for ${live.elapsed}` : ""} ${live.reason && live.reason !== "None" ? `(${live.reason})` : ""}`);
    status = /run/i.test(live.state) ? "running" : "submitted";
  } else {
    box.textContent = "No longer in the queue: it has finished or was cancelled. Open the folder and read the output into the notebook.";
  }
  if (status !== e.status && e.status !== "done" && e.status !== "failed") {
    await nbApi(`/api/notebook/entries/${e.id}`, { status }, { method: "PATCH" });
    nbRefresh();
  }
}

async function nbJobFolder(e) {
  const c = await nbConnFor(e.job).catch(() => null);
  if (!c) { toast(`Connect to ${e.job.server} in the Server window first`, "warn"); showServer(true); return; }
  $("#modal-back").classList.remove("open");
  SV.active = c.id;
  showServer(true);
  if (typeof showSTab === "function") showSTab("files");
  if (typeof loadRemote === "function") loadRemote(e.job.folder);
}

// ------------------------------------------------------------------ compare table
const NB_COLS = [
  ["id", "#"], ["title", "Title"], ["program", "Program"], ["formula", "Formula"], ["natoms", "Atoms"],
  ["status", "Status"], ["energy_ev", "Energy (eV)"], ["rel", "ΔE"], ["gap_ev", "Gap (eV)"], ["fermi_ev", "E_F (eV)"],
  ["max_force", "F max (eV/Å)"], ["magnetization", "μ (μB)"], ["tags", "Tags"], ["job", "Job"], ["created", "Saved"],
];

function nbCompare() {
  const rows = NB.picked.size > 1 ? NB.entries.filter((e) => NB.picked.has(e.id)) : NB.entries;
  if (!rows.length) { toast("Nothing in the notebook yet", "warn"); return; }
  NB.compareIds = rows.map((r) => r.id);
  modal(`Compare: ${NB.state.project.name}`, h("div", { id: "nb-compare" }), [["Close", null]]);
  nbCompareRender();
}

function nbCompareRender() {
  const box = $("#nb-compare");
  if (!box) return;
  box.innerHTML = "";
  const rows = NB.entries.filter((e) => NB.compareIds.includes(e.id));
  const withE = rows.filter((r) => r.energy_ev != null);
  const ref = withE.find((r) => r.id === NB.ref) || withE.reduce((a, b) => (a && a.energy_ev <= b.energy_ev ? a : b), null);
  const f = NB_UNITS[NB.unit];
  const val = (r, k) => (k === "rel" ? (r.energy_ev != null && ref ? (r.energy_ev - ref.energy_ev) * f : null) : k === "job" ? (r.job ? r.job.id : null) : r[k]);
  const { key, dir } = NB.sort;
  rows.sort((a, b) => {
    const x = val(a, key), y = val(b, key);
    if (x == null && y == null) return 0;
    if (x == null) return 1;
    if (y == null) return -1;
    return (typeof x === "number" ? x - y : String(x).localeCompare(String(y))) * dir;
  });

  const unit = h("select", { class: "inp", onchange: (e) => { NB.unit = e.target.value; nbCompareRender(); } }, ...Object.keys(NB_UNITS).map((u) => h("option", { selected: u === NB.unit }, u)));
  const refSel = h("select", { class: "inp", onchange: (e) => { NB.ref = +e.target.value || null; nbCompareRender(); } },
    h("option", { value: "" }, "lowest energy"), ...withE.map((r) => h("option", { value: r.id, selected: r.id === NB.ref }, `#${r.id} ${r.title || r.formula}`)));
  box.append(h("div", { class: "nb-cmp-bar" },
    h("label", {}, "ΔE relative to ", refSel), h("label", {}, "in ", unit),
    h("span", { class: "muted small" }, `${rows.length} calculations. Click a heading to sort, a row to open it.`),
    h("span", { style: "flex:1" }),
    h("button", { class: "btn small", onclick: async () => { const r = await nbApi("/api/notebook/csv", { ids: NB.compareIds }); saveFile(r.filename, r.content_b64); } }, "Save as CSV…"),
    h("button", { class: "btn small primary", onclick: () => nbBundle(NB.compareIds) }, "Export bundle…")));

  const maxRel = Math.max(1e-9, ...rows.map((r) => Math.abs(val(r, "rel") ?? 0)));
  const head = h("tr", {}, ...NB_COLS.map(([k, l]) => h("th", { class: `sortable ${key === k ? "sorted" : ""}`, onclick: () => { NB.sort = { key: k, dir: key === k ? -dir : 1 }; nbCompareRender(); } },
    k === "rel" ? `ΔE (${NB.unit})` : l, key === k ? (dir > 0 ? " ▲" : " ▼") : "")));
  const tb = h("tbody");
  for (const r of rows) {
    const rel = val(r, "rel");
    const cells = {
      id: r.id, title: r.title || "–", program: nbProgLabel(r.program) || "–", formula: r.formula || "–", natoms: r.natoms ?? "–",
      status: h("span", { class: `badge ${NB_STATUS_CLASS[r.status] || ""}` }, r.status),
      energy_ev: r.energy_ev == null ? "–" : fmt(r.energy_ev, 5),
      rel: rel == null ? "–" : h("div", { class: "nb-bar-cell" }, h("span", { class: "nb-bar", style: `width:${Math.round((Math.abs(rel) / maxRel) * 60)}px` }), fmt(rel, NB.unit === "eV" ? 4 : 2)),
      gap_ev: r.gap_ev == null ? "–" : fmt(r.gap_ev, 3), fermi_ev: r.fermi_ev == null ? "–" : fmt(r.fermi_ev, 3),
      max_force: r.max_force == null ? "–" : fmt(r.max_force, 3), magnetization: r.magnetization == null ? "–" : fmt(r.magnetization, 2),
      tags: r.tags || "", job: r.job ? `${r.job.id} @ ${r.job.server || "?"}` : "–", created: nbWhen(r.created),
    };
    tb.append(h("tr", { class: ref && r.id === ref.id ? "nb-ref" : "", onclick: () => nbOpen(r.id) },
      ...NB_COLS.map(([k]) => h("td", { class: ["energy_ev", "rel", "gap_ev", "fermi_ev", "max_force", "magnetization", "natoms", "id"].includes(k) ? "num" : "" }, cells[k]))));
  }
  box.append(h("div", { class: "nb-cmp-wrap" }, h("table", { class: "list nb-cmp" }, h("thead", {}, head), tb)));
}

// ------------------------------------------------------------------ export
async function nbBundle(ids) {
  const list = ids || (NB.picked.size ? [...NB.picked] : []);
  const r = await nbApi("/api/notebook/bundle", { ids: list });
  await saveFile(r.filename, r.content_b64);
  toast(`Bundle of ${list.length || "all"} calculation${list.length === 1 ? "" : "s"} ready`);
}

window.addEventListener("DOMContentLoaded", () => setTimeout(nbStart, 0));
