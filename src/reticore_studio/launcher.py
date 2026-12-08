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
    """Functions the page can call through ``window.pywebview.api``."""

    def __init__(self):
        self.window = None

    def save_file(self, filename: str, content_b64: str) -> str | None:
        import webview

        target = self.window.create_file_dialog(
            webview.SAVE_DIALOG, save_filename=filename
        )
        if not target:
            return None
        path = Path(target if isinstance(target, str) else target[0])
        path.write_bytes(base64.b64decode(content_b64))
        return str(path)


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
    ap.add_argument("--version", action="version", version=__version__)
    args = ap.parse_args(argv)
    ensure_streams()
    logging.basicConfig(
        level=logging.WARNING, format="%(asctime)s %(levelname)s %(name)s: %(message)s"
    )

    token = os.environ.get("RETICORE_STUDIO_TOKEN") or secrets.token_urlsafe(24)
    port = args.port or _free_port()
    server = _serve(create_app(token=token), port)
    url = f"http://127.0.0.1:{port}/#token={token}"

    if not args.browser:
        try:
            import webview
        except ImportError:
            webview = None
        if webview is not None:
            bridge = DesktopBridge()
            bridge.window = webview.create_window(
                "Reticore Studio", url, js_api=bridge, width=1440, height=900,
                min_size=(1024, 640),
            )
            webview.start()
            server.should_exit = True
            return

    webbrowser.open(url)
    print(f"Reticore Studio is running at {url}\nClose this window to quit.", flush=True)
    try:
        while True:
            time.sleep(1)
    except KeyboardInterrupt:
        server.should_exit = True


if __name__ == "__main__":
    main()
