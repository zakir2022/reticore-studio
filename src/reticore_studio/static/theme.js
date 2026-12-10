// Reticore Studio theme layer: the 3D view background, the start-up window
// and the About credit. Loaded in <head> so the
// theme is set before the page is drawn; everything else waits for the page.
(function () {
  "use strict";
  const KEY = "reticore-theme";
  const root = document.documentElement;
  const saved = (() => { try { return localStorage.getItem(KEY); } catch (e) { return null; } })();
  // One light theme. The saved value from older versions is ignored; the
  // View menu still switches the 3D background to black.
  void saved;
  root.dataset.theme = "light";

  const isLight = () => root.dataset.theme === "light";
  const cssVar = (name) => getComputedStyle(root).getPropertyValue(name).trim();
  const svg = (paths) => `<svg viewBox="0 0 24 24" aria-hidden="true">${paths}</svg>`;

  const SUN = '<circle cx="12" cy="12" r="4"/><path d="M12 2v2M12 20v2M4.9 4.9l1.4 1.4M17.7 17.7l1.4 1.4M2 12h2M20 12h2M4.9 19.1l1.4-1.4M17.7 6.3l1.4-1.4"/>';
  const MOON = '<path d="M20 14.5A8 8 0 1 1 9.5 4a6.5 6.5 0 0 0 10.5 10.5z"/>';

  // The 3D view: transparent over the themed backdrop, solid when the
  // user picks the other background from the View menu or saves a picture.
  let solid = false;
  function viewerReady() { return typeof V !== "undefined" && V && typeof S !== "undefined"; }
  function applyViewer() {
    if (!viewerReady()) return;
    S.light = isLight();
    if (typeof draw === "function") window.setBackground();
  }
  function hookViewer() {
    if (typeof window.setBackground === "function") {
      window.setBackground = function () {
        if (!viewerReady()) return;
        const own = S.light === isLight();
        const col = S.light ? "#ffffff" : "#000000";
        V.setBackgroundColor(own && !solid ? cssVar("--viewer-bg") || col : col, own && !solid ? 0 : 1);
        draw();
      };
    }
    if (typeof window.savePicture === "function") {
      const save = window.savePicture;
      window.savePicture = function () {
        solid = true; window.setBackground();
        try { return save.apply(this, arguments); } finally { solid = false; window.setBackground(); }
      };
    }
  }


  // Opening card and About credit.
  const AUTHOR = "Zakir Ullah";
  const AFFIL = "Chungnam National University";
  const DOI = "10.5281/zenodo.24967543";
  const LOGO = '<img src="/static/logo-mark.svg" alt="">';
  const LINKS = [
    ["Website", "https://sites.google.com/view/zullahwebsite/about", '<circle cx="12" cy="12" r="9"/><path d="M3 12h18M12 3c2.5 2.7 3.8 5.7 3.8 9s-1.3 6.3-3.8 9c-2.5-2.7-3.8-5.7-3.8-9S9.5 5.7 12 3z"/>'],
    ["ORCID", "https://orcid.org/0000-0001-8647-1986", '<circle cx="12" cy="12" r="9"/><path d="M9 10v6M9 7.5v.01M12 10h2a3 3 0 0 1 0 6h-2z"/>'],
    ["Google Scholar", "https://scholar.google.com/citations?hl=en&user=AuVVlNIAAAAJ", '<path d="M2 9l10-6 10 6-10 6z"/><path d="M6 11.5V16c3.5 3 8.5 3 12 0v-4.5"/>'],
    ["GitHub", "https://github.com/zakir2022", '<path d="M9 19c-4 1.3-4-2-6-2.5M15 21v-3.5c0-1 .1-1.4-.5-2 2.8-.3 5.5-1.4 5.5-6a4.6 4.6 0 0 0-1.3-3.2 4.2 4.2 0 0 0-.1-3.2s-1.1-.3-3.5 1.3a12 12 0 0 0-6.2 0C6.5 2.8 5.4 3.1 5.4 3.1a4.2 4.2 0 0 0-.1 3.2A4.6 4.6 0 0 0 4 9.5c0 4.6 2.7 5.7 5.5 6-.6.6-.6 1.2-.5 2V21"/>'],
  ];
  function openLink(url) {
    const api = window.pywebview && window.pywebview.api;
    if (api && api.open_url) api.open_url(url); else window.open(url, "_blank", "noopener");
  }
  function creditBlock() {
    const d = document.createElement("div");
    d.className = "credit";
    d.innerHTML = `<div class="credit-by">Developed by <b>${AUTHOR}</b></div><div class="credit-aff">${AFFIL}</div>` +
      `<div class="credit-links">${LINKS.map(([t, u, i]) => `<a href="${u}" data-ext="${u}" title="${u}">${svg(i)}${t}</a>`).join("")}</div>` +
      `<div class="credit-cite">Please cite: <a href="https://doi.org/${DOI}" data-ext="https://doi.org/${DOI}">doi.org/${DOI}</a></div>`;
    d.addEventListener("click", (e) => {
      const a = e.target.closest("a[data-ext]");
      if (a) { e.preventDefault(); e.stopPropagation(); openLink(a.dataset.ext); }
    });
    return d;
  }
  function showSplash() {
    const sp = document.createElement("div");
    sp.id = "splash";
    sp.innerHTML = `<div class="splash-card"><div class="splash-logo">${LOGO}</div><h1>Reticore Studio</h1>` +
      `<div class="splash-ver" id="splash-ver"></div><div class="splash-tag">Framework models, metal sites, DFT inputs and results</div></div>`;
    sp.querySelector(".splash-card").append(creditBlock());
    sp.querySelector(".splash-card").insertAdjacentHTML("beforeend", '<div class="splash-bar"><i></i></div><div class="splash-hint">Click anywhere to start</div>');
    let gone = false;
    const close = () => { if (gone) return; gone = true; sp.classList.add("out"); setTimeout(() => sp.remove(), 450); };
    sp.addEventListener("click", (e) => { if (!e.target.closest("a")) close(); });
    document.addEventListener("keydown", close, { once: true });
    document.body.append(sp);
    // Close after a few seconds, but not while the pointer is over the card.
    let timer = setTimeout(close, 4000);
    const card = sp.querySelector(".splash-card");
    card.addEventListener("mouseenter", () => { clearTimeout(timer); card.classList.add("hold"); });
    card.addEventListener("mouseleave", () => { timer = setTimeout(close, 1500); });
  }
  function hookAbout() {
    if (typeof window.aboutDialog !== "function") return;
    const about = window.aboutDialog;
    window.aboutDialog = function () {
      const r = about.apply(this, arguments);
      const body = document.querySelector("#modal .body > div") || document.querySelector("#modal .body");
      if (body && !body.querySelector(".credit")) body.prepend(creditBlock());
      return r;
    };
  }

  function setTheme(t) {
    root.dataset.theme = t;
    try { localStorage.setItem(KEY, t); } catch (e) { /* private mode */ }
    document.querySelectorAll("#theme-toggle button").forEach((b) => b.classList.toggle("on", b.dataset.theme === t));
    applyViewer();
  }
  window.ReticoreTheme = { set: setTheme, get: () => root.dataset.theme };

  function decorate() {
    const bar = document.getElementById("titlebar");
    if (bar && !document.getElementById("theme-toggle") && window.RETICORE_THEME_SWITCH) {
      const box = document.createElement("div");
      box.id = "theme-toggle";
      box.title = "Light or dark theme";
      for (const [t, icon, label] of [["light", SUN, "Light theme"], ["dark", MOON, "Dark theme"]]) {
        const b = document.createElement("button");
        b.dataset.theme = t; b.title = label; b.setAttribute("aria-label", label);
        b.innerHTML = svg(icon);
        b.classList.toggle("on", root.dataset.theme === t);
        b.addEventListener("click", () => setTheme(t));
        box.append(b);
      }
      bar.append(box);
    }
    document.addEventListener("click", (e) => {
      const b = e.target.closest("[data-goto-tab]");
      if (b && typeof showTab === "function") showTab(b.dataset.gotoTab);
    });
  }

  // Wait for the app to finish starting, then theme the 3D view and show the version.
  function whenStarted(tries) {
    if (viewerReady() && S.info) {
      applyViewer();
      const v = document.getElementById("welcome-ver");
      if (v && S.info.version) v.textContent = `v${S.info.version}`;
      const sv = document.getElementById("splash-ver");
      if (sv && S.info.version) sv.textContent = `Version ${S.info.version}`;
      return;
    }
    if (tries > 0) setTimeout(() => whenStarted(tries - 1), 150);
  }

  window.addEventListener("DOMContentLoaded", () => {
    hookViewer();
    hookAbout();
    decorate();
    showSplash();
    whenStarted(200);
  });
})();
