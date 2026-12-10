# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""HTTP and WebSocket routes for the Server window (see :mod:`.remote`).

Everything here runs on the user's own computer, behind the same
127.0.0.1-only server and per-session token as the rest of Studio. The
terminal is a WebSocket; browsers cannot put headers on one, so its first
message carries the token instead, and connections from other web pages are
turned away by their Origin.
"""

from __future__ import annotations

import asyncio
import json
import posixpath
import shlex
import tempfile
import threading
import time
from pathlib import Path
from typing import Callable
from urllib.parse import urlparse

from fastapi import APIRouter, File, Form, HTTPException, Query, UploadFile, WebSocket, WebSocketDisconnect
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import JSONResponse, StreamingResponse
from pydantic import BaseModel, Field

from . import jobscripts, remote

MAX_REMOTE_RESULT = 500 * 1024 * 1024  # largest output file read into the Results panel


class ConnectRequest(BaseModel):
    profile: dict
    password: str | None = None
    passphrase: str | None = None
    otp: str | None = None
    trust: str | None = None  # host key fingerprint the user accepted


class ProfileRequest(BaseModel):
    profile: dict


class PathRequest(BaseModel):
    path: str


class PathsRequest(BaseModel):
    paths: list[str]


class RenameRequest(BaseModel):
    src: str
    dst: str


class TextRequest(BaseModel):
    path: str
    text: str


class TransferRequest(BaseModel):
    direction: str  # upload | download
    sources: list[str]
    dest: str
    overwrite: bool = False


class SubmitRequest(BaseModel):
    structure: dict
    program: str
    options: dict = Field(default_factory=dict)
    folder: str | None = None  # remote folder; default: <workdir>/<name>_<program>_<time>


class CancelRequest(BaseModel):
    job_id: str
    scheduler: str | None = None


def _err(exc: Exception) -> JSONResponse:
    """A JSON error the window can act on (host key to confirm, code to type)."""
    if isinstance(exc, remote.HostKeyUnknown):
        return JSONResponse(
            {"detail": str(exc), "hostkey": {"host": exc.host, "fingerprint": exc.fingerprint, "type": exc.key_type}},
            status_code=409,
        )
    if isinstance(exc, remote.HostKeyChanged):
        return JSONResponse({"detail": str(exc), "hostkey_changed": {"host": exc.host, "fingerprint": exc.fingerprint}}, status_code=409)
    if isinstance(exc, remote.SecondFactorNeeded):
        return JSONResponse({"detail": str(exc), "prompt": exc.prompt}, status_code=401)
    if isinstance(exc, (remote.RemoteError, ValueError, OSError)):
        return JSONResponse({"detail": str(exc) or type(exc).__name__}, status_code=400)
    raise exc


def make_router(
    token: str | None,
    config_dir: Path | None,
    build_job: Callable[[dict, str, dict], tuple[dict[str, bytes], list[str], str]],
    parse_result: Callable[[Path, str, str], dict],
    use_keyring: bool = True,
    system_known_hosts: Path | None = None,
) -> APIRouter:
    """Routes for servers, files, transfers, terminals and jobs.

    ``build_job(structure, program, options)`` returns the job folder's files,
    notes and the scheduler; ``parse_result`` reads an output file for the
    Results panel.
    """
    router = APIRouter()
    servers = remote.ServerStore(config_dir)
    hostkeys = remote.HostKeys(config_dir, system_known_hosts)
    secrets = remote.Secrets(enabled=use_keyring)
    transfers = remote.TransferManager()
    history = remote.JobHistory(config_dir)
    clusters = jobscripts.ProfileStore(config_dir)
    conns: dict[str, remote.Connection] = {}
    lock = threading.Lock()

    def conn_of(cid: str) -> remote.Connection:
        c = conns.get(cid)
        if c is None:
            raise HTTPException(404, "Not connected to that server any more. Connect again.")
        if not c.alive:
            with lock:
                conns.pop(cid, None)
            c.close()
            raise HTTPException(410, f"The connection to {c.profile.host} was closed. Connect again.")
        return c

    def scheduler_of(c: remote.Connection, given: str | None = None) -> str:
        if given:
            if given not in jobscripts.SCHEDULERS:
                raise HTTPException(400, f"Unknown scheduler {given!r}")
            return given
        if c.profile.cluster:
            for p in clusters.list()["profiles"]:
                if p["name"] == c.profile.cluster:
                    return p["scheduler"]
        return "slurm"

    # ------------------------------------------------------------ profiles

    @router.get("/api/servers")
    def list_servers():
        return {
            **servers.list(),
            "keychain": {"available": secrets.available, "backend": secrets.backend, "reason": secrets.reason},
            "connections": [c.info() for c in conns.values() if c.alive],
        }

    @router.post("/api/servers")
    def save_server(req: ProfileRequest):
        try:
            profile = remote.ServerProfile.from_dict(req.profile)
        except (TypeError, ValueError) as exc:
            raise HTTPException(400, str(exc)) from exc
        if not profile.remember:
            secrets.forget(profile)
        return servers.save(profile)

    @router.delete("/api/servers/{name}")
    def delete_server(name: str):
        try:
            secrets.forget(servers.get(name))
            return servers.delete(name)
        except KeyError as exc:
            raise HTTPException(404, f"No server named {name!r}") from exc

    @router.get("/api/servers/ssh-config")
    def from_ssh_config():
        return {"hosts": remote.ssh_config_hosts()}

    @router.get("/api/known-hosts")
    def known_hosts():
        return {"hosts": hostkeys.list(), "file": str(hostkeys.path)}

    @router.delete("/api/known-hosts")
    def forget_host(host: str = Query(...)):
        if not hostkeys.remove(host):
            raise HTTPException(404, f"{host} is not in Studio's known hosts")
        return {"hosts": hostkeys.list()}

    # ------------------------------------------------------------ connect

    @router.post("/api/remote/connect")
    def connect(req: ConnectRequest):
        try:
            profile = remote.ServerProfile.from_dict(req.profile)
        except (TypeError, ValueError) as exc:
            raise HTTPException(400, str(exc)) from exc
        kind = "password" if profile.auth == "password" else "passphrase"
        typed = req.password if kind == "password" else req.passphrase
        secret = typed or (secrets.get(profile, kind) if profile.remember else None)
        creds = {"password": req.password or "", "passphrase": req.passphrase or "", "otp": req.otp or ""}
        if secret:
            creds[kind] = secret
        c = remote.Connection(profile)
        try:
            c.open(hostkeys, creds, trust=req.trust)
        except Exception as exc:
            return _err(exc)
        finally:
            creds.clear()
        if profile.remember and typed:
            if not secrets.set(profile, kind, typed):
                profile.remember = False
        elif not profile.remember:
            secrets.forget(profile)
        with lock:
            conns[c.id] = c
        return c.info()

    @router.post("/api/remote/{cid}/disconnect")
    def disconnect(cid: str):
        with lock:
            c = conns.pop(cid, None)
        if c:
            c.close()
        return {"ok": True}

    @router.get("/api/remote/connections")
    def connections():
        return {"connections": [c.info() for c in conns.values() if c.alive]}

    # ------------------------------------------------------------ files

    def guarded(fn, *args):
        try:
            return fn(*args)
        except HTTPException:
            raise
        except Exception as exc:
            return _err(exc)

    @router.get("/api/remote/{cid}/ls")
    def ls(cid: str, path: str = "~"):
        return guarded(remote.remote_list, conn_of(cid), path)

    @router.post("/api/remote/{cid}/mkdir")
    def mkdir(cid: str, req: PathRequest):
        c = conn_of(cid)
        path = c.resolve(req.path)
        return guarded(lambda: (c.sftp_call(lambda s: s.mkdir(path)), {"path": path})[1])

    @router.post("/api/remote/{cid}/rename")
    def rename(cid: str, req: RenameRequest):
        c = conn_of(cid)
        src, dst = c.resolve(req.src), c.resolve(req.dst)
        return guarded(lambda: (c.sftp_call(lambda s: s.rename(src, dst)), {"path": dst})[1])

    @router.post("/api/remote/{cid}/delete")
    def delete(cid: str, req: PathsRequest):
        return guarded(lambda: {"deleted": remote.remote_remove(conn_of(cid), req.paths)})

    @router.get("/api/remote/{cid}/text")
    def read_text(cid: str, path: str):
        return guarded(remote.remote_read_text, conn_of(cid), path)

    @router.post("/api/remote/{cid}/text")
    def write_text(cid: str, req: TextRequest):
        return guarded(remote.remote_write_text, conn_of(cid), req.path, req.text)

    @router.post("/api/remote/{cid}/upload-files")
    def upload_files(cid: str, path: str = Form(...), files: list[UploadFile] = File(...)):
        """Files dropped on the window (they come from the page, not from a path)."""
        c = conn_of(cid)
        dest = c.resolve(path)

        def put_all(s):
            for f in files:
                name = posixpath.basename((f.filename or "file").replace("\\", "/"))
                f.file.seek(0)
                s.putfo(f.file, posixpath.join(dest, name), confirm=True)
            return len(files)

        return guarded(lambda: {"uploaded": c.sftp_call(put_all), "path": dest})

    @router.get("/api/remote/{cid}/download")
    def download(cid: str, path: str):
        """Stream one file to the page (used when Studio runs in a web browser)."""
        c = conn_of(cid)
        rpath = c.resolve(path)
        try:
            s = c.new_sftp()
            f = s.open(rpath, "rb")
            f.prefetch()
        except Exception as exc:
            return _err(exc)

        def chunks():
            try:
                while True:
                    data = f.read(256 * 1024)
                    if not data:
                        break
                    yield data
            finally:
                f.close()
                s.close()

        name = posixpath.basename(rpath).replace('"', "")
        return StreamingResponse(
            chunks(), media_type="application/octet-stream",
            headers={"Content-Disposition": f'attachment; filename="{name}"'},
        )

    @router.post("/api/remote/{cid}/transfer")
    def transfer(cid: str, req: TransferRequest):
        c = conn_of(cid)
        if req.direction not in ("upload", "download"):
            raise HTTPException(400, "direction must be upload or download")
        if not req.sources:
            raise HTTPException(400, "Nothing selected")
        try:
            if not req.overwrite:
                if req.direction == "upload":
                    names = [Path(p).name for p in req.sources]
                else:
                    names = [posixpath.basename(c.resolve(p)) for p in req.sources]
                clash = remote.existing_names(c, names, req.dest, remote=req.direction == "upload")
                if clash:
                    return JSONResponse(
                        {"detail": f"Already there: {', '.join(clash)}", "exists": clash}, status_code=409
                    )
            if req.direction == "upload":
                t = transfers.upload(c, req.sources, req.dest)
            else:
                t = transfers.download(c, req.sources, req.dest)
        except Exception as exc:
            return _err(exc)
        return t.to_dict()

    @router.get("/api/transfers")
    def list_transfers():
        return {"transfers": transfers.list()}

    @router.post("/api/transfers/{tid}/cancel")
    def cancel_transfer(tid: str):
        try:
            transfers.cancel(tid)
        except KeyError as exc:
            raise HTTPException(404, "No such transfer") from exc
        return {"ok": True}

    @router.get("/api/local/ls")
    def local_ls(path: str = "~"):
        return guarded(remote.local_list, path)

    @router.post("/api/local/mkdir")
    def local_mkdir(req: PathRequest):
        def make():
            p = Path(req.path).expanduser()
            p.mkdir()
            return {"path": str(p)}

        return guarded(make)

    @router.post("/api/remote/{cid}/result")
    def remote_result(cid: str, req: PathRequest):
        """Read an output file on the server into the Results panel."""
        c = conn_of(cid)
        rpath = c.resolve(req.path)

        def work():
            size = c.sftp_call(lambda s: s.stat(rpath).st_size or 0)
            if size > MAX_REMOTE_RESULT:
                raise remote.RemoteError(f"{posixpath.basename(rpath)} is {size / 1e6:.0f} MB, too large to read here")
            fname = posixpath.basename(rpath)
            with tempfile.TemporaryDirectory() as tmp:
                p = Path(tmp) / fname
                s = c.new_sftp()
                try:
                    s.get(rpath, str(p))
                finally:
                    s.close()
                text = p.read_bytes()[:400000].decode(errors="replace")
                try:
                    out = parse_result(p, fname, text)
                except Exception as exc:
                    raise remote.RemoteError(f"Could not read {fname}: {exc}") from exc
            out["filename"] = fname
            return out

        return guarded(work)

    # ------------------------------------------------------------ jobs

    @router.post("/api/remote/{cid}/submit")
    def submit(cid: str, req: SubmitRequest):
        c = conn_of(cid)

        def work():
            files, notes, scheduler = build_job(req.structure, req.program, req.options)
            script = jobscripts.SCHEDULERS[scheduler][1]
            if script not in files:
                raise remote.RemoteError("Tick Add submit script and fill in the cluster settings first")
            stamp = time.strftime("%Y%m%d-%H%M%S")
            name = remote.safe_folder_name(f"{req.structure.get('name') or 'job'}_{req.program}_{stamp}")
            folder = c.resolve(req.folder or posixpath.join(c.profile.workdir, name))
            code, out, err = c.run(f"mkdir -p {shlex.quote(folder)}", timeout=30)
            if code != 0:
                raise remote.RemoteError(f"Could not make {folder}: {err.strip() or out.strip()}")

            def put_all(s):
                for rel, data in files.items():
                    target = posixpath.join(folder, rel)
                    parent = posixpath.dirname(target)
                    if parent != folder:
                        try:
                            s.mkdir(parent)
                        except OSError:
                            pass
                    with s.open(target, "wb") as f:
                        f.write(data)
                    if rel.endswith((".slurm", ".pbs", ".sge", ".sh")):
                        s.chmod(target, 0o755)

            c.sftp_call(put_all)
            cmd = f"cd {shlex.quote(folder)} && {remote.submit_command(scheduler, script)}"
            code, out, err = c.run(cmd, timeout=60)
            job_id = remote.parse_submit(scheduler, out)
            if code != 0 or not job_id:
                raise remote.RemoteError(
                    f"The files are in {folder}, but the scheduler refused the job: {(err or out).strip()[-600:]}"
                )
            record = {
                "server": c.profile.name, "id": job_id, "folder": folder, "program": req.program,
                "name": req.structure.get("name") or "job", "scheduler": scheduler, "submitted": time.time(),
            }
            history.add(record)
            return {**record, "notes": notes, "output": out.strip()}

        return guarded(work)

    @router.get("/api/remote/{cid}/queue")
    def queue(cid: str, scheduler: str | None = None):
        c = conn_of(cid)
        sched = scheduler_of(c, scheduler)

        def work():
            code, out, err = c.run(remote.queue_command(sched), timeout=60)
            if code != 0:
                raise remote.RemoteError(f"Could not read the queue: {(err or out).strip()[-400:]}")
            return {"scheduler": sched, "jobs": remote.parse_queue(sched, out), "history": history.list(c.profile.name)}

        return guarded(work)

    @router.post("/api/remote/{cid}/cancel")
    def cancel_job(cid: str, req: CancelRequest):
        c = conn_of(cid)
        sched = scheduler_of(c, req.scheduler)

        def work():
            code, out, err = c.run(remote.cancel_command(sched, req.job_id), timeout=60)
            if code != 0:
                raise remote.RemoteError(f"Could not cancel job {req.job_id}: {(err or out).strip()[-400:]}")
            return {"ok": True}

        return guarded(work)

    @router.delete("/api/remote/{cid}/history/{job_id}")
    def forget_job(cid: str, job_id: str):
        history.forget(conn_of(cid).profile.name, job_id)
        return {"ok": True}

    # ------------------------------------------------------------ terminal

    @router.websocket("/api/remote/{cid}/terminal")
    async def terminal(ws: WebSocket, cid: str):
        origin = ws.headers.get("origin")
        if origin and urlparse(origin).hostname not in ("127.0.0.1", "localhost", "testserver"):
            await ws.close(code=1008)
            return
        await ws.accept()
        try:
            hello = json.loads(await asyncio.wait_for(ws.receive_text(), 10))
        except Exception:
            await ws.close(code=1008)
            return
        if token and hello.get("token") != token:
            await ws.close(code=1008)
            return
        c = conns.get(cid)
        if c is None or not c.alive:
            await ws.send_text(json.dumps({"error": "Not connected to that server any more. Connect again."}))
            await ws.close()
            return
        try:
            chan = await run_in_threadpool(c.shell, int(hello.get("cols") or 120), int(hello.get("rows") or 32))
        except Exception as exc:
            await ws.send_text(json.dumps({"error": f"Could not open a terminal: {exc}"}))
            await ws.close()
            return
        if hello.get("cwd"):
            chan.send(f"cd {shlex.quote(c.resolve(hello['cwd']))} && clear\n".encode())

        loop = asyncio.get_running_loop()
        out_q: asyncio.Queue = asyncio.Queue()

        def reader():
            try:
                while True:
                    data = chan.recv(32768)
                    if not data:
                        break
                    loop.call_soon_threadsafe(out_q.put_nowait, data)
            except Exception:
                pass
            loop.call_soon_threadsafe(out_q.put_nowait, None)

        threading.Thread(target=reader, name="terminal-reader", daemon=True).start()

        async def pump_out():
            while True:
                data = await out_q.get()
                if data is None:
                    break
                await ws.send_bytes(data)
            await ws.send_text(json.dumps({"closed": True}))
            await ws.close()

        task = asyncio.create_task(pump_out())
        try:
            while True:
                msg = await ws.receive()
                if msg["type"] == "websocket.disconnect":
                    break
                if msg.get("bytes") is not None:
                    await run_in_threadpool(chan.sendall, msg["bytes"])
                elif msg.get("text"):
                    ctl = json.loads(msg["text"])
                    if "resize" in ctl:
                        cols, rows = (int(x) for x in ctl["resize"])
                        chan.resize_pty(width=max(10, cols), height=max(4, rows))
                    elif "data" in ctl:
                        await run_in_threadpool(chan.sendall, str(ctl["data"]).encode())
        except (WebSocketDisconnect, RuntimeError):
            pass
        finally:
            chan.close()
            task.cancel()

    def close_all():
        with lock:
            items = list(conns.values())
            conns.clear()
        for c in items:
            c.close()

    router.close_all = close_all  # type: ignore[attr-defined]
    return router
