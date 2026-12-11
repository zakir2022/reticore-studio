# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Start Reticore Studio in its own desktop window.

Double-clicking the installed app runs :func:`main`: it starts the local
server on a free port of 127.0.0.1 and opens a native window (pywebview).
If no native web view is available it falls back to the default browser.
"""

from __future__ import annotations

import argparse
import base64
import faulthandler
import json
import os
import secrets
import logging
import socket
import subprocess
import sys
import threading
import time
import webbrowser
from pathlib import Path

import uvicorn

from . import __version__
from .app import create_app


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class DesktopBridge:
    """Functions the page can call through ``window.pywebview.api``.

    pywebview exposes every public attribute of this object to the page and
    walks into nested objects to do so. The window handle is therefore kept
    in a private (underscore) attribute: walking into the window object
    calls its GUI getters from a background thread, which froze the app on
    Windows with a busy cursor and no window.
    """

    def __init__(self):
        self._window = None

    def save_file(self, filename: str, content_b64: str) -> str | None:
        import webview

        target = self._window.create_file_dialog(
            webview.SAVE_DIALOG, save_filename=filename
        )
        if not target:
            return None
        path = Path(target if isinstance(target, str) else target[0])
        path.write_bytes(base64.b64decode(content_b64))
        return str(path)

    def pick_file(self, title: str = "Choose a file") -> str | None:
        """A file chosen in the system's open dialog (the Server window's key file)."""
        import webview

        start = Path.home() / ".ssh"
        picked = self._window.create_file_dialog(
            webview.OPEN_DIALOG, directory=str(start if start.is_dir() else Path.home())
        )
        if not picked:
            return None
        return str(picked if isinstance(picked, str) else picked[0])

    def open_url(self, url: str) -> bool:
        """Open a web link (a tool's DOI page) in the system browser, not in the app window."""
        if not isinstance(url, str) or not url.startswith("https://"):
            return False
        return webbrowser.open(url)

    def pick_folder(self) -> str | None:
        """A folder chosen in the system dialog (the notebook's project folder, the VASP potential folder)."""
        import webview

        picked = self._window.create_file_dialog(webview.FOLDER_DIALOG, directory=str(Path.home()))
        if not picked:
            return None
        return str(picked if isinstance(picked, str) else picked[0])


SPLASH = """<!DOCTYPE html><html><body style="margin:0;height:100vh;display:flex;
align-items:center;justify-content:center;background:#11161d;color:#dfe6ee;
font-family:Segoe UI,system-ui,sans-serif"><div style="text-align:center">
<div style="font-size:20px;font-weight:600">Reticore Studio</div>
<div id="m" style="color:#8b9aab;margin-top:8px">Starting&hellip;</div></div></body></html>"""


def log_dir() -> Path:
    """Per-user folder for the app's log file."""
    if sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local")
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Logs"
    else:
        base = Path(os.environ.get("XDG_STATE_HOME") or Path.home() / ".local" / "state")
    return base / "ReticoreStudio"


def ensure_streams() -> Path | None:
    """Give the process a stdout/stderr when it has none.

    An app started by double-click on Windows (PyInstaller ``console=False``)
    has ``sys.stdout`` and ``sys.stderr`` set to ``None``; anything that
    writes to them or asks ``isatty()`` (uvicorn's logging does) then
    crashes. They are pointed at a log file instead, which also leaves a
    trace for bug reports. Returns the log path, or None if nothing changed.
    """
    if sys.stdout is not None and sys.stderr is not None:
        return None
    path = None
    try:
        d = log_dir()
        d.mkdir(parents=True, exist_ok=True)
        path = d / "reticore-studio.log"
        stream = open(path, "a", encoding="utf-8", buffering=1)
    except OSError:
        stream = open(os.devnull, "w", encoding="utf-8")
    if sys.stdout is None:
        sys.stdout = stream
    if sys.stderr is None:
        sys.stderr = stream
    return path


def _serve(app, port: int) -> uvicorn.Server:
    # log_config=None: keep uvicorn away from its console formatter, which
    # probes the terminal; plain logging to stderr is set up in main().
    config = uvicorn.Config(
        app, host="127.0.0.1", port=port, log_level="warning", log_config=None, use_colors=False
    )
    server = uvicorn.Server(config)
    errors: list[BaseException] = []

    def run():
        try:
            server.run()
        except BaseException as exc:  # surfaced below instead of dying silently
            errors.append(exc)

    threading.Thread(target=run, daemon=True).start()
    for _ in range(400):
        if server.started or errors:
            break
        time.sleep(0.05)
    if errors:
        raise RuntimeError(f"The Reticore Studio server could not start: {errors[0]}") from errors[0]
    if not server.started:
        raise RuntimeError("The Reticore Studio server did not start within 20 seconds")
    return server


def window_responds(window, timeout: float = 10.0) -> bool:
    """True if the window's GUI thread answers a trivial script in time."""
    answer = []
    t = threading.Thread(target=lambda: answer.append(window.evaluate_js("1+1")), daemon=True)
    t.start()
    t.join(timeout)
    return bool(answer) and answer[0] == 2


def _watchdog(window, page_ready: threading.Event, url: str, log: logging.Logger,
              wait: float = 25.0) -> None:
    """Fall back to the web browser if the desktop window does not come up.

    Some PCs have a web view that loads the page but never hands control
    back to the window (busy cursor, clicks ignored). Rather than leave the
    user stuck, the same app is then opened in the default browser.
    """
    ok_page = page_ready.wait(wait)
    ok_gui = ok_page and window_responds(window)
    if ok_page and ok_gui:
        log.info("window is up and responding")
        return
    log.warning(
        "desktop window not usable (page ready: %s, window responding: %s); "
        "opening the web browser instead", ok_page, ok_gui,
    )
    faulthandler.dump_traceback(file=sys.stderr, all_threads=True)
    webbrowser.open(url)


#: Self-test script: one real call into each bundled tool, and a publication figure
#: exported as TIFF and PDF (checks the matplotlib backends are in the app), results
#: in window.__toolRuns.
TOOL_RUNS = """
window.__toolRuns = {};
(async () => {
  const s = structure(), q = { quiet: true };
  const run = async (k, fn) => { try { await fn(); window.__toolRuns[k] = true; } catch (e) { window.__toolRuns[k] = String(e.message); } };
  await run("framegap", () => api("/api/framegap/pathway", { structure: s }, q));
  await run("frameflaw", async () => {
    const m = await api("/api/frameflaw/model", { linkage: "imine" }, q);
    await api("/api/frameflaw/defects", { structure: { name: m.name, symbols: m.symbols, positions: m.positions, cell: m.cell, pbc: m.pbc } }, q);
  });
  await run("mxhetero", () => api("/api/mxhetero/matches", { mxene: "Ti3C2", termination: "O", top: "cof366" }, q));
  await run("openframecat", () => api("/api/openframecat/plan", { structure: s, metals: ["Co"], reactions: ["HER"] }, q));
  await run("figures", async () => {
    const data = { excitations: [{ energy_ev: 3.0, f_osc: 0.5 }] };
    for (const format of ["tiff", "pdf", "svg"]) {
      const r = await api("/api/figure/render", { kind: "uvvis", data, format }, q);
      if (!r.content_b64 || r.content_b64.length < 1000) throw new Error(`empty ${format}`);
    }
  });
})();
'started'
"""


def _selftest(window, out: Path, log: logging.Logger) -> None:
    """Drive the window like a user and write what happened to ``out``.

    Used by the installer build to check the frozen app end to end on each
    platform: page loads, the bridge is ready, an example opens and is drawn.
    Stack traces of all threads are dumped every 15 s while it runs, so a
    hang shows where it is stuck.
    """
    faulthandler.dump_traceback_later(15, repeat=True, file=sys.stderr)
    result: dict = {"steps": []}

    def step(name, script, wait=0.0):
        t0 = time.time()
        try:
            value = window.evaluate_js(script)
            result["steps"].append({"step": name, "ok": True, "value": value, "s": round(time.time() - t0, 2)})
        except Exception as exc:
            result["steps"].append({"step": name, "ok": False, "error": repr(exc)})
        log.info("selftest %s -> %s", name, result["steps"][-1])
        time.sleep(wait)

    try:
        window.events.loaded.wait(60)
        time.sleep(3)
        step("title", "document.title")
        step("info", "S.info ? S.info.version : null")
        step("bridge", "!!(window.pywebview && window.pywebview.api && window.pywebview.api.save_file)")
        step("open-example", "loadExample('porphine'); 'started'", wait=4)
        step("atoms", "S.model ? S.model.natoms : null")
        step("menu", "document.querySelectorAll('#menubar .menu').length")
        step("webgl", "!S.no3d")
        step("tools", "T.list.filter((t) => t.available).length")
        step("server-window", "showServer(true); const ok = typeof Terminal !== 'undefined' && !!SV; showServer(false); ok")
        try:  # the Server window's SSH, keychain and WebSocket parts made it into the app
            import keyring  # noqa: F401
            import paramiko  # noqa: F401
            import websockets  # noqa: F401
            from .remote import Secrets

            result["server_modules"] = {"ok": True, "keychain": Secrets().backend or Secrets().reason}
        except Exception as exc:
            result["server_modules"] = {"ok": False, "error": repr(exc)}
        step("codes", "['siesta', 'jaguar', 'quantumatk'].every((k) => S.info.programs[k]) && typeof renderSchemaForm === 'function'")
        step("tool-runs-start", TOOL_RUNS, wait=30)
        step("tool-runs", "JSON.stringify(window.__toolRuns)")
        steps = {r["step"]: r for r in result["steps"]}
        try:
            runs = json.loads(steps["tool-runs"].get("value") or "{}")
        except ValueError:
            runs = {}
        result["tools_ok"] = steps["tools"].get("value") == 4 and len(runs) == 5 and all(v is True for v in runs.values())
        result["ok"] = bool(
            steps["info"].get("value")
            and steps["bridge"].get("value")
            and (steps["atoms"].get("value") or 0) > 0
            and (steps["menu"].get("value") or 0) > 0
            and result["tools_ok"]
            and steps["server-window"].get("value")
            and result["server_modules"]["ok"]
            and steps["codes"].get("value") is True
        )
    except Exception as exc:
        result["ok"] = False
        result["error"] = repr(exc)
    finally:
        # Write the result first: cancelling the stack-dump timer waits for its
        # thread, and a dump caught in the middle of an import (the first-run
        # matplotlib font cache on macOS) can block it, which killed the
        # v0.3.0 macOS self-test with no result written.
        out.write_text(json.dumps(result, indent=2, default=str))
        log.info("selftest finished: ok=%s", result.get("ok"))
        threading.Thread(target=faulthandler.cancel_dump_traceback_later, daemon=True).start()
        window.destroy()


def _probe_gui() -> int:
    """Exit code 0 when a window toolkit can start here (run in a child process)."""
    try:
        from PyQt6.QtWidgets import QApplication
        from PyQt6 import QtWebEngineWidgets  # noqa: F401

        QApplication(["reticore-studio-probe"])
        return 0
    except ImportError:
        pass
    try:
        import gi

        gi.require_version("Gtk", "3.0")
        from gi.repository import Gtk

        return 0 if Gtk.init_check()[0] else 1
    except Exception:
        return 1


def gui_available(log: logging.Logger) -> bool:
    """Whether the app window can open. Only Linux needs a check.

    On Linux the window needs a display and a working Qt or GTK. A broken
    toolkit can abort the whole process instead of raising, so the check runs
    in a child process and only its exit code counts.
    """
    if not sys.platform.startswith("linux"):
        return True
    if not (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")):
        log.warning("no display found")
        return False
    if getattr(sys, "frozen", False):
        cmd = [sys.executable, "--probe-gui"]
    else:
        cmd = [sys.executable, "-m", "reticore_studio", "--probe-gui"]
    try:
        r = subprocess.run(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                           stderr=subprocess.PIPE, timeout=30)
    except Exception as exc:
        log.warning("window toolkit check failed to run: %s", exc)
        return False
    if r.returncode != 0:
        log.warning("window toolkit check failed (exit %s): %s", r.returncode,
                    r.stderr.decode(errors="replace")[-600:])
    return r.returncode == 0


def _run_window(webview, token: str, port: int, url: str, state: dict, log: logging.Logger) -> None:
    """Show the app in its own window until it is closed.

    The window opens at once with a "Starting" page, the server starts in the
    background, then the app is loaded into the window.
    """
    bridge = DesktopBridge()
    window = webview.create_window(
        "Reticore Studio", html=SPLASH, js_api=bridge, width=1440, height=900,
        min_size=(1024, 640),
    )
    bridge._window = window
    page_ready = threading.Event()

    def boot():
        try:
            state["server"] = _serve(create_app(token=token, on_ready=page_ready.set), port)
            log.info("server listening on 127.0.0.1:%d", port)
            log.info("web view: %s, pywebview %s", getattr(webview, "renderer", "?"), getattr(webview, "__version__", "?"))
            window.load_url(url)
            threading.Thread(
                target=_watchdog, args=(window, page_ready, url, log), daemon=True
            ).start()
            if os.environ.get("RETICORE_STUDIO_SELFTEST"):
                _selftest(window, Path(os.environ["RETICORE_STUDIO_SELFTEST"]), log)
        except Exception as exc:
            log.exception("start-up failed")
            msg = str(exc).replace("<", "&lt;")
            window.load_html(SPLASH.replace("Starting&hellip;", f"Could not start: {msg}"))

    webview.start(boot)
    if "server" in state:
        state["server"].should_exit = True
    log.info("window closed")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="reticore-studio", description="Reticore Studio")
    ap.add_argument("--browser", action="store_true", help="open in the web browser instead")
    ap.add_argument("--port", type=int, default=0)
    ap.add_argument("--debug", action="store_true", help="verbose log")
    ap.add_argument("--version", action="version", version=__version__)
    ap.add_argument("--probe-gui", action="store_true", help=argparse.SUPPRESS)
    args = ap.parse_args(argv)
    if args.probe_gui:
        sys.exit(_probe_gui())
    ensure_streams()
    logging.basicConfig(
        level=logging.WARNING, format="%(asctime)s %(levelname)s %(name)s: %(message)s"
    )
    if args.debug:
        logging.getLogger().setLevel(logging.DEBUG)
    try:  # Python-level crashes and hangs end up in the log
        faulthandler.enable(file=sys.stderr, all_threads=True)
    except (AttributeError, ValueError, OSError):
        pass

    if sys.platform.startswith("linux"):
        # Let the Qt web view fall back to software 3D when the GPU is blocked.
        os.environ.setdefault(
            "QTWEBENGINE_CHROMIUM_FLAGS", "--ignore-gpu-blocklist --enable-unsafe-swiftshader"
        )
    log = logging.getLogger("reticore_studio")
    log.setLevel(logging.INFO)
    log.info("Reticore Studio %s starting (%s)", __version__, sys.platform)
    token = os.environ.get("RETICORE_STUDIO_TOKEN") or secrets.token_urlsafe(24)
    port = args.port or _free_port()
    url = f"http://127.0.0.1:{port}/#token={token}"

    webview = None
    if not args.browser:
        if not gui_available(log):
            log.warning("no usable window toolkit; using the web browser")
        else:
            try:
                import webview
            except Exception as exc:  # ImportError, or a toolkit that fails to load
                log.warning("pywebview is not available (%s); using the web browser", exc)

    if webview is not None:
        state: dict = {}
        try:
            _run_window(webview, token, port, url, state, log)
            return
        except Exception:
            # pywebview raises when no window toolkit (Qt or GTK) can start;
            # the README promises the web browser then, so fall through to it.
            log.exception("the app window could not open; using the web browser")
            if "server" in state:
                state["server"].should_exit = True
                port = _free_port()
                url = f"http://127.0.0.1:{port}/#token={token}"

    server = _serve(create_app(token=token), port)
    webbrowser.open(url)
    print(f"Reticore Studio is running at {url}\nClose this window to quit.", flush=True)
    try:
        while True:
            time.sleep(1)
    except KeyboardInterrupt:
        server.should_exit = True


if __name__ == "__main__":
    main()
