/* Reticore Studio: the Server window.
 *
 * One SSH connection per cluster carries the file browser (SFTP), the
 * terminals and the scheduler commands, so nobody needs PuTTY, MobaXterm or
 * WinSCP next to Studio. Passwords are sent to the local Studio server only
 * to log in; they are never kept in the page.
 */
"use strict";

const SV = {
  saved: { last: null, servers: [] },
  keychain: { available: false, reason: "" },
  conns: {},            // connection id -> info
  active: null,         // connection id shown in the window
  local: { path: null, data: null, sel: new Set(), hidden: false },
  remote: {},           // connection id -> { path, data, sel }
  terms: [],            // { id, cid, term, fit, ws, el, title }
  termActive: null,
  xferTimer: null,
  stab: "files",
};

const fmtSize = (n) => {
  if (n == null) return "";
  if (n < 1024) return `${n} B`;
  const u = ["KB", "MB", "GB", "TB"];
  let i = -1;
  do { n /= 1024; i++; } while (n >= 1024 && i < u.length - 1);
  return `${n.toFixed(n < 10 ? 1 : 0)} ${u[i]}`;
};
const fmtTime = (t) => {
  if (!t) return "";
  const d = new Date(t * 1000), now = new Date();
  const pad = (x) => String(x).padStart(2, "0");
  const day = `${d.getFullYear()}-${pad(d.getMonth() + 1)}-${pad(d.getDate())}`;
  return d.toDateString() === now.toDateString() ? `${pad(d.getHours())}:${pad(d.getMinutes())}` : day;
};
const rjoin = (dir, name) => (dir.endsWith("/") ? dir + name : `${dir}/${name}`);
const ljoin = (dir, name) => {
  const sep = SV.local.data?.sep || "/";
  return dir.endsWith(sep) ? dir + name : dir + sep + name;
};
const OUTPUT_RE = /\.(out|log|xml)$|^OUTCAR/i;
const conn = () => (SV.active ? SV.conns[SV.active] : null);


// In-page questions: the browser's own pop-up dialogs are not available in every desktop web view.
function askYes(title, text, yes = "OK") {
  return new Promise((resolve) => {
    let answered = false;
    modal(title, h("p", { style: "max-width:480px" }, text), [["Cancel", () => { answered = true; resolve(false); }], [yes, () => { answered = true; resolve(true); }, true]]);
    const back = $("#modal-back");
    const watch = new MutationObserver(() => { if (!back.classList.contains("open")) { watch.disconnect(); if (!answered) resolve(false); } });
    watch.observe(back, { attributes: true, attributeFilter: ["class"] });
  });
}
function askText(title, label, value = "") {
  return new Promise((resolve) => {
    let answered = false;
    const inp = h("input", { value, spellcheck: "false" });
    const done = () => { answered = true; resolve(inp.value.trim() || null); };
    inp.addEventListener("keydown", (e) => { if (e.key === "Enter") { done(); $("#modal-back").classList.remove("open"); } });
    modal(title, h("div", { style: "width:380px" }, field(label, inp)), [["Cancel", () => { answered = true; resolve(null); }], ["OK", done, true]]);
    const back = $("#modal-back");
    const watch = new MutationObserver(() => { if (!back.classList.contains("open")) { watch.disconnect(); if (!answered) resolve(null); } });
    watch.observe(back, { attributes: true, attributeFilter: ["class"] });
  });
}

// ------------------------------------------------------------------ window

function showServer(on) {
  $("#app").classList.toggle("server", on);
  $$("#modes button").forEach((b) => b.classList.toggle("active", (b.dataset.mode === "server") === on));
  if (on) {
    renderServerView();
    if (!SV.local.data) loadLocal(null);
    setTimeout(fitTerminals, 30);
  }
}

function showSTab(name) {
  SV.stab = name;
  $$("#srv-tabs button").forEach((b) => b.classList.toggle("active", b.dataset.stab === name));
  $$(".stab").forEach((t) => t.classList.toggle("active", t.id === `stab-${name}`));
  if (name === "terminal") { if (conn() && !SV.terms.some((t) => t.cid === SV.active)) newTerminal(); setTimeout(fitTerminals, 30); }
  if (name === "jobs") refreshJobs();
}

async function loadServers() {
  try {
    const r = await api("/api/servers", undefined, { quiet: true });
    SV.saved = { last: r.last, servers: r.servers };
    SV.keychain = r.keychain;
    for (const c of r.connections) SV.conns[c.id] = c;
  } catch { /* the window still opens */ }
  renderServerView();
}

function renderServerView() {
  renderServerList();
  const c = conn();
  $("#srv-dot").classList.toggle("on", Object.keys(SV.conns).length > 0);
  $("#srv-title").innerHTML = "";
  $("#srv-title").append(c
    ? h("span", {}, h("b", {}, c.name), `  ${c.address}`)
    : h("span", { class: "muted" }, "Not connected"));
  $("#srv-keychain").textContent = SV.keychain.available
    ? `Saved passwords go to the system keychain (${SV.keychain.backend}).`
    : `Passwords are not saved: ${SV.keychain.reason || "no system keychain"}.`;
  renderServerFiles();
  renderTerminalTab();
  if (SV.stab === "jobs") renderJobs();
}

function renderServerList() {
  const box = $("#srv-list");
  box.innerHTML = "";
  if (!SV.saved.servers.length && !Object.keys(SV.conns).length) {
    box.append(h("p", { class: "muted small" }, "No servers yet. Add one with + New, or import the hosts you already use with ssh."));
  }
  const live = Object.values(SV.conns);
  for (const p of SV.saved.servers) {
    const c = live.find((x) => x.name === p.name);
    const card = h("div", { class: `srv-card ${c && c.id === SV.active ? "active" : ""}` },
      h("b", {}, h("span", { class: "dot", style: `background:${c ? "var(--ok)" : "var(--line)"}` }), p.name),
      h("div", { class: "addr" }, `${p.username}@${p.host}${p.port !== 22 ? ":" + p.port : ""}`),
      h("div", { class: "btn-row" },
        c ? h("button", { class: "btn small", onclick: (e) => { e.stopPropagation(); disconnect(c.id); } }, "Disconnect")
          : h("button", { class: "btn small primary", onclick: (e) => { e.stopPropagation(); quickConnect(p); } }, "Connect"),
        h("button", { class: "btn small", onclick: (e) => { e.stopPropagation(); serverDialog(p); } }, "Edit")));
    card.addEventListener("click", () => { if (c) { SV.active = c.id; renderServerView(); } else quickConnect(p); });
    box.append(card);
  }
  // connections made without saving the profile
  for (const c of live.filter((x) => !SV.saved.servers.some((p) => p.name === x.name))) {
    const card = h("div", { class: `srv-card ${c.id === SV.active ? "active" : ""}` },
      h("b", {}, h("span", { class: "dot", style: "background:var(--ok)" }), c.name),
      h("div", { class: "addr" }, c.address),
      h("div", { class: "btn-row" }, h("button", { class: "btn small", onclick: (e) => { e.stopPropagation(); disconnect(c.id); } }, "Disconnect")));
    card.addEventListener("click", () => { SV.active = c.id; renderServerView(); });
    box.append(card);
  }
}

// ------------------------------------------------------------------ connect

function serverDialog(p = null, opts = {}) {
  const defaults = { name: "", host: "", port: 22, username: "", auth: "key", key_file: "", jump: "", workdir: "~/reticore-jobs", cluster: "", remember: false };
  const f = { ...defaults, ...(p || {}) };
  const original = p?.name;
  const inp = (key, attrs = {}) => {
    const e = h("input", { ...attrs, spellcheck: "false", autocomplete: "off" });
    e.value = f[key] ?? "";
    e.addEventListener("input", () => { f[key] = e.value; });
    return e;
  };
  const secret = { password: "", passphrase: "", otp: "" };
  const pw = h("input", { type: "password", autocomplete: "off" });
  pw.addEventListener("input", () => { secret[f.auth === "password" ? "password" : "passphrase"] = pw.value; });
  const otp = h("input", { autocomplete: "one-time-code", placeholder: "only if the server asks (Duo: passcode or 1 for push)" });
  otp.addEventListener("input", () => { secret.otp = otp.value; });
  const auth = h("select", {}, h("option", { value: "key" }, "Key file"), h("option", { value: "password" }, "Password"), h("option", { value: "agent" }, "SSH agent / Pageant"));
  auth.value = f.auth;
  const clusterSel = h("select", {}, h("option", { value: "" }, "(choose when submitting)"),
    ...cluster.saved.profiles.map((x) => h("option", { value: x.name }, `${x.name} (${S.info.schedulers[x.scheduler] || x.scheduler})`)));
  clusterSel.value = f.cluster;
  clusterSel.addEventListener("change", () => { f.cluster = clusterSel.value; });
  const remember = h("input", { type: "checkbox", disabled: !SV.keychain.available });
  remember.checked = !!f.remember && SV.keychain.available;
  remember.addEventListener("change", () => { f.remember = remember.checked; });

  const keyRow = field("Key file", h("div", { style: "display:flex;gap:4px" }, inp("key_file", { placeholder: "e.g. ~/.ssh/id_ed25519" }),
    window.pywebview?.api?.pick_file ? h("button", { class: "btn small", onclick: async () => {
      const path = await window.pywebview.api.pick_file("Choose your private key");
      if (path) { f.key_file = path; keyRow.querySelector("input").value = path; }
    } }, "Browse…") : null));
  const pwRow = field("", pw);
  const rememberRow = field("", h("label", { class: "small", style: "display:flex;gap:6px;align-items:center" }, remember,
    SV.keychain.available ? "Remember in the system keychain" : `Cannot remember: ${SV.keychain.reason}`));
  const sync = () => {
    f.auth = auth.value;
    keyRow.style.display = f.auth === "key" ? "" : "none";
    pwRow.style.display = f.auth === "agent" ? "none" : "";
    rememberRow.style.display = f.auth === "agent" ? "none" : "";
    pwRow.querySelector("label").textContent = f.auth === "password" ? "Password" : "Passphrase";
    pw.placeholder = f.auth === "password"
      ? (f.remember ? "leave empty to use the saved one" : "")
      : (f.remember ? "leave empty to use the saved one" : "only if the key has one");
    pw.value = "";
  };
  auth.addEventListener("change", sync);

  const body = h("div", { style: "width:520px" },
    opts.message ? h("div", { class: "msg warn", style: "margin-bottom:8px" }, opts.message) : null,
    field("Name", inp("name", { placeholder: "e.g. Hawk" })),
    field("Host", inp("host", { placeholder: "login.cluster.example.edu" })),
    field("Port", inp("port", { type: "number", min: 1, max: 65535 })),
    field("User name", inp("username")),
    field("Log in with", auth),
    keyRow, pwRow, field("Second factor", otp), rememberRow,
    h("details", {}, h("summary", { class: "muted small" }, "More: gateway, jobs folder, cluster settings"),
      field("Gateway (jump host)", inp("jump", { placeholder: "none, or user@gateway.example.edu" })),
      field("Jobs folder", inp("workdir")),
      field("Cluster settings", clusterSel),
      h("p", { class: "muted small" }, "The gateway is logged in with the same key or password. Jobs submitted from Studio get a folder of their own under the jobs folder; the cluster settings decide the scheduler (from Calculation > Cluster job script).")),
    h("p", { class: "muted small" }, "Studio checks the server's host key like ssh does, and never writes your password or passphrase to a file."));
  sync();

  const profile = () => ({ ...f, name: (f.name || f.host).trim(), port: +f.port || 22 });
  const save = async () => {
    const pr = profile();
    if (original && original !== pr.name) await api(`/api/servers/${encodeURIComponent(original)}`, null, { method: "DELETE", quiet: true }).catch(() => {});
    const r = await api("/api/servers", { profile: pr });
    SV.saved = { last: r.last, servers: r.servers };
    renderServerList();
    return pr;
  };
  const buttons = [
    ...(original ? [["Delete", async () => {
      if (!(await askYes("Delete server", `Delete the server ${original}? Saved passwords for it are removed from the keychain too.`, "Delete"))) return;
      const r = await api(`/api/servers/${encodeURIComponent(original)}`, null, { method: "DELETE" });
      SV.saved = { last: r.last, servers: r.servers };
      renderServerList();
    }]] : []),
    ["Save", async () => { try { await save(); } catch { return false; } }],
    ["Connect", async () => {
      let pr;
      try { pr = await save(); } catch { return false; }
      connectTo(pr, { ...secret });
    }, true],
  ];
  modal(original ? `Server: ${original}` : "Add a server", body, buttons);
}

function quickConnect(p) {
  // a key without passphrase or the agent needs no questions; otherwise ask
  if (p.auth === "agent" || p.remember || p.auth === "key") connectTo(p, {}, { askOnFail: true });
  else serverDialog(p);
}

async function connectTo(profile, secret = {}, opts = {}) {
  toast(`Connecting to ${profile.host}…`);
  let info;
  try {
    info = await api("/api/remote/connect", { profile, ...secret }, { quiet: true });
  } catch (e) {
    const d = e.data || {};
    if (d.hostkey) { hostKeyDialog(profile, secret, d); return; }
    if (d.hostkey_changed) {
      modal("Host key changed", h("div", { style: "max-width:520px" }, h("p", {}, e.message), h("code", { class: "fp" }, d.hostkey_changed.fingerprint)), [["Close", null]]);
      return;
    }
    if (e.status === 401 && d.prompt) { secondFactorDialog(profile, secret, d.prompt); return; }
    if (opts.askOnFail && /passphrase|password|refused/i.test(e.message)) { serverDialog(profile, { message: e.message }); return; }
    toast(e.message, "err");
    return;
  }
  SV.conns[info.id] = info;
  SV.active = info.id;
  SV.remote[info.id] = { path: info.home, data: null, sel: new Set() };
  toast(`Connected to ${info.name}`);
  renderServerView();
  loadRemote(info.home);
}

function hostKeyDialog(profile, secret, d) {
  const k = d.hostkey;
  modal("Is this the right server?", h("div", { style: "max-width:540px" },
    h("p", {}, `This is the first connection to ${k.host}. Its ${k.type} key has the fingerprint:`),
    h("code", { class: "fp" }, k.fingerprint),
    h("p", { class: "muted small" }, "Compare it with the fingerprint your cluster's documentation or support lists. If it matches, Studio remembers it and will warn you if it ever changes. If it does not match, do not connect.")),
  [["Cancel", null], ["Trust and connect", () => { connectTo(profile, { ...secret, trust: k.fingerprint }); }, true]]);
}

function secondFactorDialog(profile, secret, prompt) {
  const code = h("input", { autocomplete: "one-time-code" });
  modal("Second factor", h("div", { style: "max-width:460px" },
    h("p", {}, "The server asks:"), h("p", {}, h("b", {}, prompt)), field("Answer", code),
    h("p", { class: "muted small" }, "For Duo, type a passcode, or 1 for a push to your phone.")),
  [["Cancel", null], ["Connect", () => { connectTo(profile, { ...secret, otp: code.value }); }, true]]);
}

async function disconnect(cid) {
  await api(`/api/remote/${cid}/disconnect`, {}, { quiet: true }).catch(() => {});
  SV.terms.filter((t) => t.cid === cid).forEach(closeTerminal);
  delete SV.conns[cid];
  delete SV.remote[cid];
  if (SV.active === cid) SV.active = Object.keys(SV.conns)[0] || null;
  renderServerView();
}

// A call that finds the connection gone marks it closed in the window.
async function rapi(path, body, opts) {
  try { return await api(path, body, opts); }
  catch (e) {
    if (e.status === 410 || e.status === 404) {
      const cid = path.split("/")[3];
      if (SV.conns[cid]) { delete SV.conns[cid]; if (SV.active === cid) SV.active = Object.keys(SV.conns)[0] || null; renderServerView(); }
    }
    throw e;
  }
}

async function importSshConfig() {
  const r = await api("/api/servers/ssh-config");
  if (!r.hosts.length) { toast("No hosts found in ~/.ssh/config", "warn"); return; }
  const picks = r.hosts.map((x) => ({ x, box: h("input", { type: "checkbox" }) }));
  picks.forEach((p) => { p.box.checked = !SV.saved.servers.some((s) => s.name === p.x.name); });
  modal("Import from ~/.ssh/config", h("div", { style: "min-width:420px" },
    ...picks.map((p) => h("label", { style: "display:flex;gap:8px;align-items:center;margin:4px 0" }, p.box,
      h("b", {}, p.x.name), h("span", { class: "muted small" }, `${p.x.username || "?"}@${p.x.host}${p.x.jump ? " via " + p.x.jump : ""}`)))),
  [["Cancel", null], ["Import", async () => {
    for (const p of picks.filter((q) => q.box.checked)) {
      const prof = { ...p.x, username: p.x.username || "", workdir: "~/reticore-jobs" };
      if (!prof.username) { toast(`${prof.name}: no User in ~/.ssh/config, add it with Edit`, "warn"); continue; }
      const res = await api("/api/servers", { profile: prof }).catch(() => null);
      if (res) SV.saved = { last: res.last, servers: res.servers };
    }
    renderServerList();
  }, true]]);
}

async function knownHostsDialog() {
  const r = await api("/api/known-hosts");
  const list = h("div", { style: "min-width:520px" });
  const draw = (hosts) => {
    list.innerHTML = "";
    if (!hosts.length) list.append(h("p", { class: "muted" }, "Studio has not saved any host keys yet. Keys in ~/.ssh/known_hosts are trusted as well."));
    for (const k of hosts) {
      list.append(h("div", { class: "msg", style: "display:flex;justify-content:space-between;gap:10px;align-items:center" },
        h("div", {}, h("b", {}, k.host), h("div", { class: "muted small" }, `${k.type} ${k.fingerprint}`)),
        h("button", { class: "btn small", onclick: async () => {
          if (await askYes("Forget host key", `Forget the key of ${k.host}? You will be asked to check its fingerprint again next time.`, "Forget")) {
            await api(`/api/known-hosts?host=${encodeURIComponent(k.host)}`, null, { method: "DELETE" }).catch(() => {});
          }
          knownHostsDialog();
        } }, "Forget")));
    }
  };
  draw(r.hosts);
  modal("Known hosts", h("div", {}, list, h("p", { class: "muted small" }, `Saved in ${r.file}`)));
}

// ------------------------------------------------------------------ files

function renderServerFiles() {
  const box = $("#stab-files");
  box.innerHTML = "";
  if (!conn()) {
    box.append(h("div", { class: "srv-empty" }, h("h2", {}, "Connect to your cluster"),
      h("p", {}, "Upload inputs, download results, open a terminal and submit jobs, all from here. Add a server on the left, or import the hosts you already reach with ssh."),
      h("div", { class: "btn-row", style: "justify-content:center" }, h("button", { class: "btn primary", onclick: () => serverDialog() }, "Add a server"))));
    return;
  }
  const local = paneEl("local"), rem = paneEl("remote");
  const mid = h("div", { class: "mid-col" },
    h("button", { class: "btn primary", title: "Upload the selected local files to the server folder", onclick: () => transfer("upload") }, "Upload →"),
    h("button", { class: "btn primary", title: "Download the selected server files to the local folder", onclick: () => transfer("download") }, "← Download"));
  box.append(h("div", { class: "panes" }, local, mid, rem), h("div", { class: "transfers", id: "xfers" }));
  drawPane("local");
  drawPane("remote");
  pollTransfers();
}

function paneState(side) {
  if (side === "local") return SV.local;
  return (SV.remote[SV.active] ||= { path: conn()?.home || "~", data: null, sel: new Set() });
}

function paneEl(side) {
  const st = paneState(side);
  const path = h("input", { value: st.data?.path || st.path || "" });
  path.addEventListener("keydown", (e) => { if (e.key === "Enter") side === "local" ? loadLocal(path.value) : loadRemote(path.value); });
  const up = h("button", { class: "btn small", title: "Up one folder", onclick: () => { if (st.data?.parent) side === "local" ? loadLocal(st.data.parent) : loadRemote(st.data.parent); } }, "↑");
  const refresh = h("button", { class: "btn small", title: "Refresh", onclick: () => side === "local" ? loadLocal(st.data?.path) : loadRemote(st.data?.path) }, "⟳");
  const head = h("div", { class: "pane-head" }, h("span", { class: "who" }, side === "local" ? "This computer" : conn().name));
  if (side === "local" && st.data?.roots?.length > 1) {
    const drives = h("select", {}, ...st.data.roots.map((r) => h("option", { value: r }, r)));
    drives.value = st.data.roots.find((r) => st.data.path.toUpperCase().startsWith(r.toUpperCase())) || st.data.roots[0];
    drives.addEventListener("change", () => loadLocal(drives.value));
    head.append(drives);
  }
  if (side === "remote") head.append(h("button", { class: "btn small", title: "Home folder", onclick: () => loadRemote("~") }, "~"));
  head.append(path, up, refresh);

  const body = h("div", { class: "pane-body", id: `pane-${side}` });
  const foot = h("div", { class: "pane-foot" },
    h("button", { class: "btn small", onclick: () => newFolder(side) }, "New folder"));
  if (side === "remote") {
    foot.append(
      h("button", { class: "btn small", onclick: () => openRemoteSel() }, "View / edit"),
      h("button", { class: "btn small", onclick: () => openRemoteResult() }, "Open in Results"),
      h("button", { class: "btn small", onclick: () => renameRemote() }, "Rename"),
      h("button", { class: "btn small", onclick: () => deleteRemote() }, "Delete"),
      h("button", { class: "btn small", onclick: () => { showSTab("terminal"); newTerminal(st.data?.path); } }, "Terminal here"));
  } else {
    foot.append(h("label", { class: "small muted", style: "display:flex;gap:4px;align-items:center;margin-left:auto" },
      (() => { const c = h("input", { type: "checkbox" }); c.checked = !SV.local.hidden; c.addEventListener("change", () => { SV.local.hidden = !c.checked; drawPane("local"); }); return c; })(),
      "Show hidden"));
  }
  const pane = h("div", { class: "pane", "data-side": side }, head, body, foot);

  // drag from the other pane, or files from the desktop onto the server pane
  pane.addEventListener("dragover", (e) => {
    const t = e.dataTransfer.types;
    if (t.includes(`studio/${side === "local" ? "remote" : "local"}`) || (side === "remote" && t.includes("Files"))) {
      e.preventDefault(); pane.classList.add("drop");
    }
  });
  pane.addEventListener("dragleave", (e) => { if (!pane.contains(e.relatedTarget)) pane.classList.remove("drop"); });
  pane.addEventListener("drop", (e) => {
    pane.classList.remove("drop");
    const other = e.dataTransfer.getData(`studio/${side === "local" ? "remote" : "local"}`);
    if (other) { e.preventDefault(); transfer(side === "remote" ? "upload" : "download", JSON.parse(other)); return; }
    if (side === "remote" && e.dataTransfer.files.length) { e.preventDefault(); uploadDropped(e.dataTransfer.files); }
  });
  return pane;
}

function drawPane(side) {
  const body = $(`#pane-${side}`);
  if (!body) return;
  const st = paneState(side);
  body.innerHTML = "";
  if (!st.data) { body.append(h("p", { class: "muted small", style: "padding:8px" }, "Loading…")); return; }
  const entries = st.data.entries.filter((e) => !(side === "local" && SV.local.hidden && e.name.startsWith(".")));
  const tb = h("tbody");
  let anchor = null;
  entries.forEach((e, i) => {
    const full = side === "local" ? ljoin(st.data.path, e.name) : rjoin(st.data.path, e.name);
    const tr = h("tr", { class: st.sel.has(full) ? "sel" : "", draggable: "true" },
      h("td", {}, h("span", { class: `fi ${e.dir ? "dir" : ""}` }, e.dir ? "▸" : "·"), e.name + (e.link ? " ↪" : "")),
      h("td", { class: "num" }, e.dir ? "" : fmtSize(e.size)),
      h("td", { class: "dim" }, fmtTime(e.mtime)),
      side === "remote" ? h("td", { class: "dim" }, e.mode) : null);
    tr.addEventListener("click", (ev) => {
      if (ev.shiftKey && anchor != null) {
        const [a, b] = [Math.min(anchor, i), Math.max(anchor, i)];
        if (!(ev.ctrlKey || ev.metaKey)) st.sel.clear();
        entries.slice(a, b + 1).forEach((x) => st.sel.add(side === "local" ? ljoin(st.data.path, x.name) : rjoin(st.data.path, x.name)));
      } else if (ev.ctrlKey || ev.metaKey) {
        st.sel.has(full) ? st.sel.delete(full) : st.sel.add(full); anchor = i;
      } else { st.sel.clear(); st.sel.add(full); anchor = i; }
      $$("tr", tb).forEach((row, k) => row.classList.toggle("sel", st.sel.has(side === "local" ? ljoin(st.data.path, entries[k].name) : rjoin(st.data.path, entries[k].name))));
    });
    tr.addEventListener("dblclick", () => {
      if (e.dir) side === "local" ? loadLocal(full) : loadRemote(full);
      else if (side === "remote") (OUTPUT_RE.test(e.name) && e.size > MAX_VIEW ? openRemoteResult([full]) : viewRemote(full));
    });
    tr.addEventListener("dragstart", (ev) => {
      if (!st.sel.has(full)) { st.sel.clear(); st.sel.add(full); }
      ev.dataTransfer.setData(`studio/${side}`, JSON.stringify([...st.sel]));
      ev.dataTransfer.effectAllowed = "copy";
    });
    tb.append(tr);
  });
  const head = h("tr", {}, h("th", {}, "Name"), h("th", {}, "Size"), h("th", {}, "Modified"), side === "remote" ? h("th", {}, "Mode") : null);
  body.append(h("table", {}, h("thead", {}, head), tb));
  if (!entries.length) body.append(h("p", { class: "muted small", style: "padding:8px" }, "Empty folder"));
}
const MAX_VIEW = 2 * 1024 * 1024;

async function loadLocal(path) {
  try {
    const d = await api(`/api/local/ls?path=${encodeURIComponent(path || "~")}`);
    SV.local.data = d; SV.local.path = d.path; SV.local.sel.clear();
  } catch { return; }
  if (conn()) renderServerFiles();
}

async function loadRemote(path) {
  const cid = SV.active;
  if (!cid) return;
  const st = paneState("remote");
  try {
    const d = await rapi(`/api/remote/${cid}/ls?path=${encodeURIComponent(path || "~")}`);
    st.data = d; st.path = d.path; st.sel.clear();
  } catch { return; }
  if (SV.active === cid) renderServerFiles();
}

async function transfer(direction, sources = null, overwrite = false) {
  const cid = SV.active;
  const src = sources || [...paneState(direction === "upload" ? "local" : "remote").sel];
  if (!src.length) { toast(`Select ${direction === "upload" ? "local" : "server"} files first`, "warn"); return; }
  const dest = direction === "upload" ? paneState("remote").data?.path : SV.local.data?.path;
  try {
    await rapi(`/api/remote/${cid}/transfer`, { direction, sources: src, dest, overwrite }, { quiet: true });
  } catch (e) {
    if (e.status === 409 && e.data?.exists) {
      if (await askYes("Replace files?", `${e.data.exists.join(", ")} already ${e.data.exists.length > 1 ? "exist" : "exists"} in ${dest}. Replace?`, "Replace")) transfer(direction, src, true);
      return;
    }
    toast(e.message, "err");
    return;
  }
  pollTransfers(true);
}

async function uploadDropped(files) {
  const cid = SV.active, dest = paneState("remote").data?.path;
  const fd = new FormData();
  fd.append("path", dest);
  [...files].forEach((f) => fd.append("files", f, f.name));
  try {
    const r = await rapi(`/api/remote/${cid}/upload-files`, fd);
    toast(`Uploaded ${r.uploaded} file(s) to ${r.path}`);
    loadRemote(dest);
  } catch { /* toast shown */ }
}

let xferSeen = new Set();
async function pollTransfers(force = false) {
  clearTimeout(SV.xferTimer);
  let list;
  try { list = (await api("/api/transfers", undefined, { quiet: true })).transfers; } catch { return; }
  const box = $("#xfers");
  if (box) {
    box.innerHTML = "";
    for (const t of list) {
      const pct = t.total ? Math.min(100, (100 * t.done) / t.total) : (t.state === "done" ? 100 : 0);
      const icon = { running: "⇅", done: "✓", failed: "!", cancelled: "×" }[t.state];
      box.append(h("div", { class: `xfer ${t.state}` },
        h("span", {}, icon),
        h("span", { title: t.current || t.target }, `${t.kind === "upload" ? "↑" : "↓"} ${t.label}`, h("span", { class: "muted" }, `  → ${t.target}`)),
        h("div", { class: "bar" }, h("i", { style: `width:${pct}%` })),
        h("span", { class: "muted" }, `${fmtSize(t.done)} / ${fmtSize(t.total)}`),
        t.state === "running" ? h("button", { class: "btn small", onclick: () => api(`/api/transfers/${t.id}/cancel`, {}) }, "Cancel") : h("span", { class: "muted" }, `${t.files_done}/${t.files_total} files`),
        t.error ? h("div", { class: "err" }, t.error) : null));
    }
  }
  // refresh the folder a finished transfer went into
  for (const t of list) {
    if (t.state !== "running" && !xferSeen.has(t.id)) {
      xferSeen.add(t.id);
      if (t.state === "done" && Date.now() / 1000 - t.finished < 10) {
        if (t.kind === "download" && SV.local.data?.path === t.target) loadLocal(t.target);
        if (t.kind === "upload" && paneState("remote").data?.path === t.target) loadRemote(t.target);
        toast(`${t.kind === "upload" ? "Uploaded" : "Downloaded"} ${t.label}`);
      }
      if (t.state === "failed") toast(`${t.label}: ${t.error}`, "err");
    }
  }
  if (list.some((t) => t.state === "running") || force) SV.xferTimer = setTimeout(pollTransfers, 400);
}

async function newFolder(side) {
  const name = await askText("New folder", "Name");
  if (!name) return;
  const st = paneState(side);
  if (side === "local") { await api("/api/local/mkdir", { path: ljoin(st.data.path, name) }); loadLocal(st.data.path); }
  else { await rapi(`/api/remote/${SV.active}/mkdir`, { path: rjoin(st.data.path, name) }); loadRemote(st.data.path); }
}

function oneRemote() {
  const sel = [...paneState("remote").sel];
  if (sel.length !== 1) { toast("Select one file on the server", "warn"); return null; }
  return sel[0];
}

async function renameRemote() {
  const p = oneRemote();
  if (!p) return;
  const dir = p.slice(0, p.lastIndexOf("/")) || "/", old = p.slice(p.lastIndexOf("/") + 1);
  const name = await askText("Rename", "New name", old);
  if (!name || name === old) return;
  await rapi(`/api/remote/${SV.active}/rename`, { src: p, dst: rjoin(dir, name) });
  loadRemote(dir);
}

async function deleteRemote() {
  const sel = [...paneState("remote").sel];
  if (!sel.length) { toast("Select files on the server first", "warn"); return; }
  const names = sel.map((p) => p.slice(p.lastIndexOf("/") + 1));
  if (!(await askYes("Delete on the server", `Delete ${names.length > 3 ? names.length + " items" : names.join(", ")} on ${conn().name}? Folders are deleted with everything in them. This cannot be undone.`, "Delete"))) return;
  await rapi(`/api/remote/${SV.active}/delete`, { paths: sel });
  loadRemote(paneState("remote").data.path);
}

function openRemoteSel() { const p = oneRemote(); if (p) viewRemote(p); }

async function viewRemote(path) {
  const cid = SV.active;
  let r;
  try { r = await rapi(`/api/remote/${cid}/text?path=${encodeURIComponent(path)}`); } catch { return; }
  const ta = h("textarea", { class: "editor", spellcheck: "false" });
  ta.value = r.text;
  const name = path.slice(path.lastIndexOf("/") + 1);
  modal(name, h("div", {}, h("div", { class: "muted small", style: "margin-bottom:6px" }, r.path), ta), [
    ...(OUTPUT_RE.test(name) ? [["Open in Results", () => { openRemoteResult([path]); }]] : []),
    ["Close", null],
    ["Save to server", async () => {
      try { await rapi(`/api/remote/${cid}/text`, { path: r.path, text: ta.value }); toast(`Saved ${name}`); }
      catch { return false; }
      loadRemote(paneState("remote").data?.path);
    }, true],
  ]);
}

async function openRemoteResult(paths = null) {
  const p = paths ? paths[0] : oneRemote();
  if (!p) return;
  try { S.result = await rapi(`/api/remote/${SV.active}/result`, { path: p }); } catch { return; }
  showServer(false);
  showTab("results");
  renderResult();
}

// ------------------------------------------------------------------ terminal

function renderTerminalTab() {
  const box = $("#stab-terminal");
  if (!box.querySelector(".term-host")) {
    box.innerHTML = "";
    box.append(h("div", { class: "term-tabs", id: "term-tabs" }), h("div", { class: "term-host", id: "term-host" }));
  }
  const tabs = $("#term-tabs");
  tabs.innerHTML = "";
  if (!conn() && !SV.terms.length) {
    tabs.append(h("span", { class: "muted" }, "Connect to a server to open a terminal."));
  }
  for (const t of SV.terms) {
    const b = h("button", { class: `tt ${t.id === SV.termActive ? "active" : ""}`, onclick: () => activateTerminal(t.id) },
      t.title, h("span", { class: "x", title: "Close", onclick: (e) => { e.stopPropagation(); closeTerminal(t); } }, "×"));
    tabs.append(b);
  }
  if (conn()) tabs.append(h("button", { class: "btn small", onclick: () => newTerminal() }, "+ New terminal"));
  tabs.append(h("span", { class: "muted small", style: "margin-left:auto" }, "Ctrl+Shift+C copies, Ctrl+Shift+V pastes"));
}

function newTerminal(cwd = null) {
  const c = conn();
  if (!c) { toast("Connect to a server first", "warn"); return; }
  if (typeof Terminal === "undefined") { toast("The terminal component did not load", "err"); return; }
  const TermClass = Terminal.Terminal || Terminal;
  const FitClass = typeof FitAddon !== "undefined" ? (FitAddon.FitAddon || FitAddon) : null;
  const term = new TermClass({
    cursorBlink: true, fontSize: 13, scrollback: 10000, allowProposedApi: false,
    fontFamily: '"Cascadia Mono", Consolas, "SF Mono", Menlo, "DejaVu Sans Mono", monospace',
    theme: { background: "#0b0f14", foreground: "#dfe6ee", cursor: "#33b8a5", selectionBackground: "rgba(51,184,165,.35)" },
  });
  const fit = FitClass ? new FitClass() : null;
  if (fit) term.loadAddon(fit);
  const el = h("div");
  $("#term-host").append(el);
  const n = SV.terms.filter((x) => x.cid === c.id).length + 1;
  const t = { id: Math.random().toString(36).slice(2), cid: c.id, term, fit, el, ws: null, title: `${c.name}${n > 1 ? " " + n : ""}` };
  SV.terms.push(t);
  activateTerminal(t.id);
  term.open(el);
  try { fit?.fit(); } catch { /* hidden */ }

  term.attachCustomKeyEventHandler((e) => {
    if (e.type !== "keydown") return true;
    const mod = e.ctrlKey || e.metaKey;
    if (mod && e.shiftKey && e.code === "KeyC") { const s = term.getSelection(); if (s) navigator.clipboard?.writeText(s).catch(() => {}); return false; }
    if (mod && e.shiftKey && e.code === "KeyV") return false;  // the browser's own paste event follows
    if (e.metaKey && e.code === "KeyC" && term.hasSelection()) { navigator.clipboard?.writeText(term.getSelection()).catch(() => {}); return false; }
    if (e.metaKey && e.code === "KeyV") return false;
    return true;
  });

  const ws = new WebSocket(`${location.protocol === "https:" ? "wss" : "ws"}://${location.host}/api/remote/${c.id}/terminal`);
  ws.binaryType = "arraybuffer";
  t.ws = ws;
  const enc = new TextEncoder();
  ws.onopen = () => {
    ws.send(JSON.stringify({ token: S.token, cols: term.cols, rows: term.rows, cwd }));
    term.focus();
  };
  ws.onmessage = (ev) => {
    if (typeof ev.data === "string") {
      const m = JSON.parse(ev.data);
      if (m.error) term.write(`\r\n\x1b[31m${m.error}\x1b[0m\r\n`);
      if (m.closed) term.write("\r\n\x1b[90m[session closed]\x1b[0m\r\n");
      return;
    }
    term.write(new Uint8Array(ev.data));
  };
  ws.onclose = () => { if (!t.closed) term.write("\r\n\x1b[90m[disconnected]\x1b[0m\r\n"); };
  term.onData((d) => { if (ws.readyState === 1) ws.send(enc.encode(d)); });
  term.onResize(({ cols, rows }) => { if (ws.readyState === 1) ws.send(JSON.stringify({ resize: [cols, rows] })); });
  renderTerminalTab();
}

function activateTerminal(id) {
  SV.termActive = id;
  SV.terms.forEach((t) => t.el.classList.toggle("active", t.id === id));
  $$("#term-tabs .tt").forEach((b, i) => b.classList.toggle("active", SV.terms[i]?.id === id));
  setTimeout(() => { fitTerminals(); SV.terms.find((t) => t.id === id)?.term.focus(); }, 20);
}

function closeTerminal(t) {
  t.closed = true;
  try { t.ws?.close(); } catch { /* already closed */ }
  t.term.dispose();
  t.el.remove();
  SV.terms = SV.terms.filter((x) => x !== t);
  if (SV.termActive === t.id) SV.termActive = SV.terms.at(-1)?.id || null;
  if (SV.termActive) activateTerminal(SV.termActive);
  renderTerminalTab();
}

function fitTerminals() {
  const t = SV.terms.find((x) => x.id === SV.termActive);
  if (t && t.el.offsetParent) { try { t.fit?.fit(); } catch { /* not visible */ } }
}
new ResizeObserver(() => fitTerminals()).observe(document.body);

// ------------------------------------------------------------------ jobs

let jobsData = null;
async function refreshJobs() {
  const c = conn();
  if (!c) { jobsData = null; renderJobs(); return; }
  try { jobsData = { cid: c.id, ...(await rapi(`/api/remote/${c.id}/queue`, undefined, { quiet: true })) }; }
  catch (e) { jobsData = { cid: c.id, error: e.message, jobs: [], history: [] }; }
  renderJobs();
}

function renderJobs() {
  const box = $("#stab-jobs");
  box.innerHTML = "";
  const c = conn();
  if (!c) { box.append(h("div", { class: "srv-empty" }, h("p", {}, "Connect to a server to see your jobs."))); return; }
  const d = jobsData && jobsData.cid === c.id ? jobsData : null;
  const wrap = h("div", { class: "jobs-wrap" });
  const head = h("div", { class: "btn-row", style: "margin:0;align-items:center" },
    h("button", { class: "btn", onclick: refreshJobs }, "Refresh"),
    h("button", { class: "btn primary", onclick: () => submitJob() }, "Submit the current job…"),
    h("span", { class: "muted small" }, d?.scheduler ? `Scheduler: ${S.info.schedulers[d.scheduler] || d.scheduler}` : ""));
  wrap.append(head);
  if (d?.error) wrap.append(h("div", { class: "msg err" }, d.error));
  const goFolder = (folder) => { if (!folder) return; showSTab("files"); loadRemote(folder); };

  const q = h("div", { class: "section" }, h("h3", {}, "In the queue"));
  if (!d) q.append(h("p", { class: "muted small" }, "Loading…"));
  else if (!d.jobs.length) q.append(h("p", { class: "muted small" }, "No jobs of yours are queued or running."));
  else {
    const tb = h("tbody");
    for (const j of d.jobs) {
      tb.append(h("tr", {},
        h("td", {}, j.id), h("td", {}, j.name), h("td", { class: `state-${j.state}` }, j.state),
        h("td", {}, j.elapsed), h("td", {}, j.limit), h("td", {}, j.queue), h("td", { class: "muted" }, j.reason),
        h("td", {}, j.workdir ? h("button", { class: "btn small", onclick: () => goFolder(j.workdir) }, "Folder") : null,
          " ", h("button", { class: "btn small", onclick: () => cancelJob(j) }, "Cancel"))));
    }
    q.append(h("div", { class: "scroll wide", style: "max-height:none" }, h("table", { class: "list" },
      h("thead", {}, h("tr", {}, ...["Job", "Name", "State", "Time", "Limit", "Queue", "Reason", ""].map((x) => h("th", {}, x)))), tb)));
  }
  wrap.append(q);

  const hist = h("div", { class: "section" }, h("h3", {}, "Submitted from Studio"));
  const items = d?.history || [];
  if (!items.length) hist.append(h("p", { class: "muted small" }, "Jobs you submit from the Calculation tab appear here with their folders."));
  else {
    const live = new Set((d?.jobs || []).map((j) => String(j.id)));
    const tb = h("tbody");
    for (const j of items) {
      tb.append(h("tr", {},
        h("td", {}, j.id), h("td", {}, j.name), h("td", {}, j.program),
        h("td", { class: live.has(String(j.id)) ? "state-Running" : "muted" }, live.has(String(j.id)) ? "in queue" : "finished or gone"),
        h("td", { class: "muted" }, new Date(j.submitted * 1000).toLocaleString()),
        h("td", {}, h("button", { class: "btn small", onclick: () => goFolder(j.folder) }, "Folder"), " ",
          h("button", { class: "btn small", onclick: () => { showSTab("terminal"); newTerminal(j.folder); } }, "Terminal"), " ",
          h("button", { class: "btn small", title: "Remove from this list (the folder stays)", onclick: async () => {
            await rapi(`/api/remote/${c.id}/history/${encodeURIComponent(j.id)}`, null, { method: "DELETE" });
            refreshJobs();
          } }, "Forget"))));
    }
    hist.append(h("table", { class: "list" }, h("thead", {}, h("tr", {}, ...["Job", "Name", "Program", "Status", "Submitted", ""].map((x) => h("th", {}, x)))), tb));
  }
  wrap.append(hist);
  box.append(wrap);
}

async function cancelJob(j) {
  if (!(await askYes("Cancel job", `Cancel job ${j.id} (${j.name})?`, "Cancel job"))) return;
  try { await rapi(`/api/remote/${SV.active}/cancel`, { job_id: String(j.id), scheduler: jobsData?.scheduler }); toast(`Cancelled ${j.id}`); }
  catch { return; }
  setTimeout(refreshJobs, 800);
}

// ------------------------------------------------------------------ submit from the Calculation tab

async function submitJob() {
  if (!S.model) { toast("Load or build a structure first", "warn"); return; }
  if (!S.info.cluster_programs?.[S.program]) { toast(`No cluster script for ${S.info.programs[S.program]?.label || S.program} yet`, "warn"); return; }
  const live = Object.values(SV.conns);
  if (!live.length) {
    toast("Connect to your cluster first, then submit again", "warn");
    showServer(true);
    if (!SV.saved.servers.length) serverDialog();
    return;
  }
  // the server's own cluster settings, if it names some and none are chosen here
  if (!cluster.enabled) {
    const c0 = conn() || live[0];
    const named = cluster.saved.profiles.find((x) => x.name === c0?.profile?.cluster);
    if (named) { cluster.p = structuredClone(named); }
    cluster.enabled = true;
    renderClusterForm();
    if (!named) { showTab("calc"); toast("Fill in the cluster job script settings, then submit again", "warn"); return; }
  }
  const pick = h("select", {}, ...live.map((c) => h("option", { value: c.id }, `${c.name} (${c.address})`)));
  pick.value = SV.active && SV.conns[SV.active] ? SV.active : live[0].id;
  const folder = h("input", { placeholder: "default: a new folder in the jobs folder" });
  const p = clusterProfile();
  modal("Submit to the cluster", h("div", { style: "width:480px" },
    field("Server", pick),
    field("Remote folder", folder),
    h("div", { class: "msg" }, `${S.info.programs[S.program]?.label || S.program} job on ${S.info.schedulers[p.scheduler]}: ${p.nodes} node(s) × ${p.cores} cores, ${p.mem_gb} GB per node, ${p.walltime}.`),
    h("p", { class: "muted small" }, "Studio writes the inputs and the submit script into the folder and runs the scheduler's submit command there.")),
  [["Cancel", null], ["Submit", async () => {
    let r;
    try {
      r = await rapi(`/api/remote/${pick.value}/submit`, { structure: structure(), program: S.program, options: calcOptions(), folder: folder.value.trim() || null });
    } catch { return false; }
    toast(`Submitted job ${r.id} to ${SV.conns[pick.value]?.name}`);
    (r.notes || []).forEach((n) => toast(n, "warn"));
    SV.active = pick.value;
    showServer(true);
    showSTab("jobs");
  }, true]]);
}

// ------------------------------------------------------------------ wiring

$$("#modes button").forEach((b) => b.addEventListener("click", () => showServer(b.dataset.mode === "server")));
$$("#srv-tabs button").forEach((b) => b.addEventListener("click", () => showSTab(b.dataset.stab)));
$("#srv-new").addEventListener("click", () => serverDialog());
$("#srv-import").addEventListener("click", importSshConfig);
$("#srv-hosts").addEventListener("click", knownHostsDialog);
window.addEventListener("DOMContentLoaded", () => setTimeout(loadServers, 50));
