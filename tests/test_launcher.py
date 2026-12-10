# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""The double-click app on Windows starts with no console: stdout/stderr are None."""

import subprocess
import sys
import textwrap
import urllib.request


def test_server_starts_without_console(tmp_path):
    # Run in a child process so the None streams cannot disturb pytest itself.
    code = textwrap.dedent(
        f"""
        import os, sys
        os.environ["LOCALAPPDATA"] = {str(tmp_path)!r}
        os.environ["XDG_STATE_HOME"] = {str(tmp_path)!r}
        os.environ["HOME"] = {str(tmp_path)!r}
        real = sys.__stdout__
        sys.stdout = None
        sys.stderr = None
        from reticore_studio import launcher
        log = launcher.ensure_streams()
        assert log is not None and sys.stdout is not None and sys.stderr is not None
        import logging
        logging.basicConfig(level=logging.WARNING)
        port = launcher._free_port()
        server = launcher._serve(launcher.create_app(token="t"), port)
        assert server.started
        import urllib.request
        req = urllib.request.Request(f"http://127.0.0.1:{{port}}/api/info", headers={{"x-studio-token": "t"}})
        body = urllib.request.urlopen(req, timeout=10).read()
        assert b"reticore" in body
        server.should_exit = True
        real.write("OK\\n")
        """
    )
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr
    assert "OK" in r.stdout


def test_ensure_streams_is_noop_with_console():
    from reticore_studio.launcher import ensure_streams

    assert ensure_streams() is None


def test_bridge_hides_window_from_pywebview():
    """pywebview exposes public attributes recursively; the window must stay private."""
    from reticore_studio.launcher import DesktopBridge

    public = [n for n in vars(DesktopBridge()) if not n.startswith("_")]
    assert public == []


def test_ready_endpoint_calls_back():
    from fastapi.testclient import TestClient

    from reticore_studio.app import create_app

    hits = []
    c = TestClient(create_app(on_ready=lambda: hits.append(1)))
    assert c.post("/api/ready").status_code == 200
    assert hits == [1]


class _HungWindow:
    def evaluate_js(self, script):
        import time

        time.sleep(60)


class _GoodWindow:
    def evaluate_js(self, script):
        return 2


def test_watchdog_opens_browser_when_window_hangs(monkeypatch):
    import logging
    import threading

    from reticore_studio import launcher

    opened = []
    monkeypatch.setattr(launcher.webbrowser, "open", opened.append)
    monkeypatch.setattr(launcher, "window_responds", lambda w, timeout=10.0: False)
    ev = threading.Event()
    ev.set()
    launcher._watchdog(_HungWindow(), ev, "http://x", logging.getLogger("t"), wait=0.1)
    assert opened == ["http://x"]


def test_window_responds():
    from reticore_studio.launcher import window_responds

    assert window_responds(_GoodWindow(), 1.0)
    assert not window_responds(_HungWindow(), 0.3)


def test_watchdog_quiet_when_all_good(monkeypatch):
    import logging
    import threading

    from reticore_studio import launcher

    opened = []
    monkeypatch.setattr(launcher.webbrowser, "open", opened.append)
    ev = threading.Event()
    ev.set()
    launcher._watchdog(_GoodWindow(), ev, "http://x", logging.getLogger("t"), wait=0.1)
    assert opened == []


def test_falls_back_to_browser_when_webview_cannot_start(monkeypatch):
    """pywebview raises at start() on Linux without Qt or GTK; the browser must open instead."""
    import sys
    import types

    from reticore_studio import launcher

    fake = types.ModuleType("webview")

    class WebViewException(Exception):
        pass

    def start(*a, **k):
        raise WebViewException("You must have either QT or GTK with Python extensions installed")

    fake.create_window = lambda *a, **k: types.SimpleNamespace()
    fake.start = start
    monkeypatch.setitem(sys.modules, "webview", fake)
    opened, served = [], []
    monkeypatch.setattr(launcher.webbrowser, "open", lambda url: opened.append(url))
    monkeypatch.setattr(launcher, "_serve", lambda app, port: served.append(port) or types.SimpleNamespace(should_exit=False))

    def stop(_):
        raise KeyboardInterrupt

    monkeypatch.setattr(launcher.time, "sleep", stop)
    launcher.main(["--port", "8799"])
    assert served == [8799] and opened and opened[0].startswith("http://127.0.0.1:8799/")


def test_bridge_opens_only_web_pages(monkeypatch):
    from reticore_studio import launcher

    opened = []
    monkeypatch.setattr(launcher.webbrowser, "open", lambda url: opened.append(url) or True)
    bridge = launcher.DesktopBridge()
    assert bridge.open_url("https://github.com/zakir2022/reticore-studio/blob/main/docs/user-guide.md")
    assert not bridge.open_url("file:///etc/passwd")
    assert not bridge.open_url("http://example.com/")  # https pages only (guide, DOIs, manuals)
    assert opened == ["https://github.com/zakir2022/reticore-studio/blob/main/docs/user-guide.md"]


def test_no_display_means_browser(monkeypatch):
    import logging

    from reticore_studio import launcher

    monkeypatch.setattr(launcher.sys, "platform", "linux")
    monkeypatch.delenv("DISPLAY", raising=False)
    monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)
    assert launcher.gui_available(logging.getLogger("t")) is False


def test_broken_toolkit_falls_back_to_browser(monkeypatch):
    """A toolkit that aborts in the probe, or a window that raises, opens the browser."""
    import logging
    import subprocess
    import sys
    import types

    from reticore_studio import launcher

    monkeypatch.setattr(launcher.sys, "platform", "linux")
    monkeypatch.setenv("DISPLAY", ":99")
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: types.SimpleNamespace(returncode=-6, stderr=b"qt.qpa.plugin: Could not load"))
    assert launcher.gui_available(logging.getLogger("t")) is False

    # the window itself fails: pywebview's "You must have either QT or GTK" error
    fake = types.ModuleType("webview")
    fake.create_window = lambda *a, **k: types.SimpleNamespace()
    def start(*a, **k):
        raise RuntimeError("You must have either QT or GTK with Python extensions installed")
    fake.start = start
    monkeypatch.setitem(sys.modules, "webview", fake)
    monkeypatch.setattr(launcher, "gui_available", lambda log: True)
    opened = []
    monkeypatch.setattr(launcher.webbrowser, "open", opened.append)
    served = []

    class FakeServer:
        should_exit = False

    monkeypatch.setattr(launcher, "_serve", lambda app, port: served.append(port) or FakeServer())

    def stop(_):
        raise KeyboardInterrupt

    monkeypatch.setattr(launcher.time, "sleep", stop)
    launcher.main([])
    assert opened and opened[0].startswith("http://127.0.0.1:")
    assert served
