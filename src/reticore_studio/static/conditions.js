/* Conditions panel: one set of reaction conditions for every program.
 *
 * Temperature, pressure, solvent, electrolyte, pH and electrode potential are
 * kept in `COND` and sent with every input request; the server maps them onto
 * each program's own keywords (conditions.py). Each row shows what the chosen
 * program writes, or why it writes nothing, with the manual it comes from.
 * U, pH and T are shared with the free-energy diagram in the Results tab.
 */
"use strict";

const COND = {
  temperature: 298.15, pressure: 1, thermo: false, cell_pressure: "",
  solvent: "none", model: "smd", electrolyte: 0,
  pH: 0, U: 0, reference: "SHE",
  constant_potential: false, cp_method: "", nelect_steps: "-1 -0.5 0 0.5 1", she_absolute: 4.44,
};
const CINFO = { data: null };

function conditionsPayload() {
  const sup = CINFO.data && CINFO.data.support[S.program];
  const o = { ...COND };
  if (sup && sup.models.length && !sup.models.includes(o.model)) o.model = sup.models[0];
  if (o.cell_pressure === "" || +o.cell_pressure === 0) o.cell_pressure = null;
  if (!o.constant_potential) o.cp_method = "";
  return o;
}

function condTemperature() { return +COND.temperature || 298.15; }

function condBadge(row) {
  if (!row) return null;
  const sym = { yes: "✓", partial: "≈", no: "—" }[row.status];
  const tip = row.ref ? `${row.how}\n\nSource: ${row.ref}${row.url ? "\n" + row.url : ""}` : row.how;
  const b = h("div", { class: `cond-how ${row.status}`, title: tip }, h("span", { class: "cond-sym" }, sym), " ", row.how);
  if (row.url) b.append(" ", h("a", { href: row.url, target: "_blank", rel: "noopener", class: "cond-ref" }, "manual"));
  else if (row.ref) b.append(h("div", { class: "cond-src" }, row.ref));
  return b;
}

function condBind(key, input, after) {
  if (input.type === "checkbox") {
    input.checked = !!COND[key];
    input.addEventListener("change", () => { COND[key] = input.checked; if (after) after(); });
  } else {
    input.value = COND[key] ?? "";
    input.addEventListener(input.tagName === "SELECT" ? "change" : "input", () => { COND[key] = input.value; if (after) after(); });
  }
  return input;
}

async function loadConditions() {
  if (CINFO.data) return CINFO.data;
  CINFO.data = await api("/api/conditions", undefined, { quiet: true });
  return CINFO.data;
}

function renderConditions() {
  const box = $("#cond-form");
  if (!box) return;
  if (!CINFO.data) { loadConditions().then(renderConditions).catch(() => {}); return; }
  const sup = CINFO.data.support[S.program];
  if (!sup) { box.innerHTML = ""; return; }
  const prog = S.info.programs[S.program];
  const periodic = !!(prog && prog.periodic);
  box.innerHTML = "";
  const rerender = () => renderConditions();
  const grp = (title, rows, badge) => {
    const g = h("div", { class: "cond-group" }, h("div", { class: "cond-title" }, title));
    rows.forEach((r) => r && g.append(r));
    if (badge) g.append(condBadge(badge));
    box.append(g);
    return g;
  };

  // Thermodynamic state
  const tRows = [
    field("Temperature (K)", condBind("temperature", h("input", { type: "number", step: 5, min: 1 }), syncFed)),
  ];
  if (!periodic || sup.thermo.status !== "no") {
    tRows.push(field("Gas pressure (atm)", condBind("pressure", h("input", { type: "number", step: 0.1, min: 0.001 }))));
    if (!periodic) tRows.push(field("Thermochemistry at T and P", condBind("thermo", h("input", { type: "checkbox", disabled: sup.thermo.status === "no" }))));
  }
  grp("Temperature and pressure", tRows, periodic && sup.thermo.status === "no" ? sup.md : sup.thermo);
  if (periodic) {
    grp("Pressure on the cell", [
      field("Hydrostatic pressure (GPa)", condBind("cell_pressure", h("input", { type: "number", step: 0.5, placeholder: "none (fixed cell)", disabled: sup.cell_pressure.status === "no" }))),
    ], sup.cell_pressure);
  }

  // Solvent and electrolyte
  const solv = h("select", { disabled: sup.solvent.status === "no" }, h("option", { value: "none" }, "None (gas phase / vacuum)"),
    ...Object.entries(CINFO.data.solvents).map(([k, v]) => h("option", { value: k, disabled: !sup.solvents.includes(k) }, `${v.label} (ε = ${v.eps})`)));
  const sRows = [field("Solvent", condBind("solvent", solv, rerender))];
  if (sup.models.length && COND.solvent !== "none") {
    if (!sup.models.includes(COND.model)) COND.model = sup.models[0];
    const names = { pcm: "PCM (IEF-PCM)", cpcm: "C-PCM", smd: "SMD" };
    sRows.push(field("Model", condBind("model", h("select", {}, ...sup.models.map((m) => h("option", { value: m }, names[m]))))));
  }
  if (periodic) sRows.push(field("Electrolyte, 1:1 salt (mol/L)", condBind("electrolyte", h("input", { type: "number", step: 0.1, min: 0, disabled: sup.electrolyte.status === "no" }))));
  const sg = grp("Solvent", sRows, sup.solvent);
  if (periodic && COND.solvent !== "none") sg.append(condBadge(sup.electrolyte));

  // Electrochemistry
  const ref = h("select", {}, h("option", { value: "SHE" }, "vs SHE"), h("option", { value: "RHE" }, "vs RHE"));
  const eRows = [
    field("Electrode potential U (V)", condBind("U", h("input", { type: "number", step: 0.05 }), syncFed)),
    field("Reference", condBind("reference", ref, syncFed)),
    field("pH", condBind("pH", h("input", { type: "number", step: 0.5, min: -2, max: 16 }), syncFed)),
  ];
  const methods = Object.entries(sup.cp_methods || {});
  eRows.push(field("Constant potential", condBind("constant_potential", h("input", { type: "checkbox", disabled: !methods.length }), rerender)));
  if (COND.constant_potential && methods.length) {
    if (!sup.cp_methods[COND.cp_method]) COND.cp_method = methods[0][0];
    eRows.push(field("Method", condBind("cp_method", h("select", {}, ...methods.map(([k, v]) => h("option", { value: k }, v))), rerender)));
    if (COND.cp_method === "nelect") eRows.push(field("NELECT offsets", condBind("nelect_steps", h("input", {}))));
    eRows.push(field("SHE vs vacuum (V)", condBind("she_absolute", h("input", { type: "number", step: 0.01 }))));
  }
  const eg = grp("Electrochemistry", eRows, sup.constant_potential);
  eg.append(condBadge(sup.fed));
  const shift = (0.0001984 * condTemperature() * (+COND.pH || 0));
  eg.append(h("div", { class: "small muted", style: "margin-top:4px" },
    `kT ln10 · pH = ${shift.toFixed(3)} eV at ${condTemperature()} K` + (COND.reference === "RHE" ? `; U(SHE) = ${((+COND.U || 0) - shift).toFixed(3)} V` : "")));
  syncFed();
}

// Keep the free-energy diagram's U and pH in step with the panel, both ways.
function syncFed() {
  const u = $("#fed-U"), p = $("#fed-pH"), r = $("#fed-ref"), t = $("#fed-T");
  if (u) u.value = COND.U;
  if (p) p.value = COND.pH;
  if (r) r.value = COND.reference;
  if (t) t.value = COND.temperature;
}

function setupFedConditions() {
  const det = $("#fed-pH") && $("#fed-pH").closest("details");
  if (!det || $("#fed-ref")) return;
  const ref = h("select", { id: "fed-ref" }, h("option", { value: "SHE" }, "vs SHE"), h("option", { value: "RHE" }, "vs RHE"));
  const t = h("input", { id: "fed-T", type: "number", step: 5, min: 1 });
  det.append(field("U reference", ref), field("Temperature (K)", t),
    h("div", { class: "small muted" }, "Shared with the Conditions panel of the Calculation tab. The pH term uses kT ln10 at this temperature."));
  const back = () => {
    COND.U = $("#fed-U").value; COND.pH = $("#fed-pH").value; COND.reference = ref.value; COND.temperature = t.value;
    renderConditions();
  };
  for (const el of [$("#fed-U"), $("#fed-pH"), t]) el.addEventListener("input", back);
  ref.addEventListener("change", back);
  syncFed();
}

// ------------------------------------------------------------------ hooks
// The panel plugs into studio.js without editing it: requests for inputs carry
// the conditions, the free-energy request carries T and the U reference, and the
// panel is redrawn whenever the program form is.
function installConditionsHooks() {
  const apiOrig = window.api;
  window.api = (path, body, opts) => {
    if ((path === "/api/inputs" || path === "/api/inputs/zip") && body && !(body instanceof FormData)) {
      body = { ...body, conditions: conditionsPayload() };
    } else if (/^\/api\/remote\/[^/]+\/submit$/.test(path) && body) {
      // jobs sent to a cluster from the Server window carry the same conditions
      body = { ...body, options: { ...body.options, conditions: conditionsPayload() } };
    } else if (path === "/api/fed" && body) {
      body = { ...body, reference: $("#fed-ref") ? $("#fed-ref").value : "SHE", temperature: $("#fed-T") ? +$("#fed-T").value || 298.15 : 298.15 };
    }
    const p = apiOrig(path, body, opts);
    if (path === "/api/fed") p.then(labelFedResult).catch(() => {});
    return p;
  };
  const formOrig = window.renderCalcForm;
  window.renderCalcForm = (...args) => {
    const out = formOrig(...args);
    // the old GAMESS-only solvent box is replaced by the shared Solvent row
    for (const f of $$("#calc-form .field")) if (/^Solvent/.test(f.textContent)) f.style.display = "none";
    renderConditions();
    return out;
  };
}

function labelFedResult(r) {
  setTimeout(() => {
    const kv = $("#fed-out .kv");
    if (kv && kv.children[1] && r.reference) kv.children[1].textContent = `${fmt(r.U_L, 3)} V vs ${r.reference}`;
  }, 0);
}

function mountConditions() {
  if (!$("#cond-sec")) {
    const settings = $("#calc-form").closest(".section");
    settings.after(h("div", { class: "section", id: "cond-sec" },
      h("h3", {}, "Conditions"),
      h("div", { class: "small muted" }, "Shared by every program. Each line says what the chosen program writes, or why it writes nothing; hover for the manual."),
      h("div", { id: "cond-form" })));
  }
  if (!document.querySelector('link[href="/static/conditions.css"]')) {
    document.head.append(h("link", { rel: "stylesheet", href: "/static/conditions.css" }));
  }
}

// Loaded with defer, so studio.js has defined its functions; its start() runs on
// DOMContentLoaded, after this.
installConditionsHooks();
window.addEventListener("DOMContentLoaded", () => {
  mountConditions();
  // studio.js loads the program list first; wait for it, then draw the panel once.
  const wait = setInterval(() => {
    if (S.info) {
      clearInterval(wait);
      setupFedConditions();
      renderConditions();
    }
  }, 100);
});
