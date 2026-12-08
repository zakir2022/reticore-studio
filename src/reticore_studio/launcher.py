"""Start Reticore Studio in its own desktop window.

Double-clicking the installed app runs :func:`main`: it starts the local
server on a free port of 127.0.0.1 and opens a native window (pywebview).
If no native web view is available it falls back to the default browser.
"""

from __future__ import annotations

import argparse
import base64
import os
import secrets
import logging
import socket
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


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="reticore-studio", description="Reticore Studio")
    ap.add_argument("--browser", action="store_true", help="open in the web browser instead")
    ap.add_argument("--port", type=int, default=0)
    ap.add_argument("--debug", action="store_true", help="verbose log")
    ap.add_argument("--version", action="version", version=__version__)
    args = ap.parse_args(argv)
    ensure_streams()
    logging.basicConfig(
        level=logging.WARNING, format="%(asctime)s %(levelname)s %(name)s: %(message)s"
    )
    if args.debug:
        logging.getLogger().setLevel(logging.DEBUG)

    log = logging.getLogger("reticore_studio")
    log.setLevel(logging.INFO)
    log.info("Reticore Studio %s starting (%s)", __version__, sys.platform)
    token = os.environ.get("RETICORE_STUDIO_TOKEN") or secrets.token_urlsafe(24)
    port = args.port or _free_port()
    url = f"http://127.0.0.1:{port}/#token={token}"

    webview = None
    if not args.browser:
        try:
            import webview
        except ImportError:
            log.warning("pywebview is not available; using the web browser")

    if webview is not None:
        # Show the window at once with a "Starting" page, start the server
        # in the background, then load the app into the window.
        bridge = DesktopBridge()
        window = webview.create_window(
            "Reticore Studio", html=SPLASH, js_api=bridge, width=1440, height=900,
            min_size=(1024, 640),
        )
        bridge._window = window
        state = {}

        def boot():
            try:
                state["server"] = _serve(create_app(token=token), port)
                log.info("server listening on 127.0.0.1:%d", port)
                window.load_url(url)
            except Exception as exc:
                log.exception("start-up failed")
                msg = str(exc).replace("<", "&lt;")
                window.load_html(SPLASH.replace("Starting&hellip;", f"Could not start: {msg}"))

        webview.start(boot)
        if "server" in state:
            state["server"].should_exit = True
        log.info("window closed")
        return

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
