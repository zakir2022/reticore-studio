# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Server connection: profiles, host keys, SFTP, transfers, terminal and job submission.

The end-to-end tests start a private OpenSSH server on a free port of
127.0.0.1 (no root needed) and are skipped where ``sshd`` is not installed.
"""

import getpass
import json
import os
import shutil
import socket
import subprocess
import time
from pathlib import Path

import paramiko
import pytest
from fastapi.testclient import TestClient

from reticore_studio import remote
from reticore_studio.app import create_app

SSHD = shutil.which("sshd") or ("/usr/sbin/sshd" if Path("/usr/sbin/sshd").exists() else None)
KEYGEN = shutil.which("ssh-keygen")

WATER = {
    "name": "water",
    "symbols": ["O", "H", "H"],
    "positions": [[0, 0, 0.117], [0, 0.757, -0.469], [0, -0.757, -0.469]],
    "cell": None,
    "pbc": False,
}


# --------------------------------------------------------------------------- pure functions


def test_profile_validation():
    p = remote.ServerProfile.from_dict({"name": " Hawk ", "host": "hawk.example.edu", "username": "zu", "port": "2222"})
    assert p.name == "Hawk" and p.port == 2222 and p.address == "zu@hawk.example.edu:2222"
    for bad in ({"host": "", "username": "u"}, {"host": "a b", "username": "u"}, {"host": "h", "username": ""},
                {"host": "h", "username": "u", "port": 0}, {"host": "h", "username": "u", "auth": "telnet"},
                {"host": "h", "username": "u", "jump": "not a host!"}):
        with pytest.raises(ValueError):
            remote.ServerProfile.from_dict(bad)
    assert remote.parse_jump("gw.example.edu", "zu") == ("zu", "gw.example.edu", 22)
    assert remote.parse_jump("me@gw:2200", "zu") == ("me", "gw", 2200)


def test_profiles_hold_no_secrets(tmp_path):
    store = remote.ServerStore(tmp_path)
    store.save(remote.ServerProfile.from_dict(
        {"name": "Hawk", "host": "h", "username": "u", "password": "hunter2", "passphrase": "x"}
    ))
    text = (tmp_path / "servers.json").read_text()
    assert "hunter2" not in text and "passphrase\"" not in text
    assert store.list()["servers"][0]["name"] == "Hawk"
    assert store.delete("Hawk")["servers"] == []


def test_plaintext_keyring_is_refused(monkeypatch):
    import keyring
    from keyring.backend import KeyringBackend

    class PlaintextKeyring(KeyringBackend):
        priority = 1

        def get_password(self, *a):
            return None

        def set_password(self, *a):
            raise AssertionError("must not be used")

        def delete_password(self, *a):
            pass

    monkeypatch.setattr(keyring, "get_keyring", lambda: PlaintextKeyring())
    s = remote.Secrets()
    assert not s.available and "secure" in s.reason
    prof = remote.ServerProfile.from_dict({"host": "h", "username": "u"})
    assert s.set(prof, "password", "pw") is False


def test_ssh_config_import(tmp_path):
    cfg = tmp_path / "config"
    cfg.write_text(
        "Host hawk\n  HostName hawk.example.edu\n  User zu\n  Port 2222\n  IdentityFile ~/.ssh/id_hawk\n"
        "  ProxyJump gw.example.edu\nHost *\n  ServerAliveInterval 30\n"
    )
    hosts = remote.ssh_config_hosts(cfg)
    assert len(hosts) == 1
    h = hosts[0]
    assert h["host"] == "hawk.example.edu" and h["username"] == "zu" and h["port"] == 2222
    assert h["auth"] == "key" and h["key_file"].endswith("id_hawk") and h["jump"] == "gw.example.edu"


def test_ppk_key_gets_a_clear_message(tmp_path):
    k = tmp_path / "key.ppk"
    k.write_text("PuTTY-User-Key-File-3: ssh-ed25519\n")
    with pytest.raises(remote.RemoteError, match="PuTTYgen"):
        remote.load_private_key(str(k), None)


def test_submit_and_queue_parsing():
    assert remote.parse_submit("slurm", "Submitted batch job 81234\n") == "81234"
    assert remote.parse_submit("pbs", "motd line\n4567.pbs01\n") == "4567.pbs01"
    assert remote.parse_submit("torque", "12.head\n") == "12.head"
    assert remote.parse_submit("sge", 'Your job 99 ("water") has been submitted\n') == "99"
    assert remote.parse_submit("slurm", "sbatch: error: invalid partition") is None
    assert remote.submit_command("slurm", "run.slurm") == "sbatch run.slurm"

    sq = "81234|water|RUNNING|1:02|1-00:00:00|1|compute|node017|/home/zu/jobs/water\n"
    j = remote.parse_queue("slurm", sq)[0]
    assert j["id"] == "81234" and j["state"] == "Running" and j["workdir"].endswith("water")

    pbs = (
        "\npbs01:\n                                                            Req'd  Req'd   Elap\n"
        "Job ID          Username Queue    Jobname    SessID NDS TSK Memory Time  S Time\n"
        "--------------- -------- -------- ---------- ------ --- --- ------ ----- - -----\n"
        "4567.pbs01      zu       workq    water       12345   1   8   32gb 24:00 R 00:10\n"
    )
    j = remote.parse_queue("pbs", pbs)[0]
    assert j["id"] == "4567.pbs01" and j["state"] == "Running" and j["queue"] == "workq"

    sge = (
        "job-ID  prior   name       user         state submit/start at     queue                          slots ja-task-ID\n"
        "-----------------------------------------------------------------------------------------------------------------\n"
        "     99 0.55500 water      zu           r     12/09/2026 10:00:00 all.q@node01                       8\n"
    )
    j = remote.parse_queue("sge", sge)[0]
    assert j["id"] == "99" and j["state"] == "Running"

    assert remote.cancel_command("slurm", "81234") == "scancel 81234"
    with pytest.raises(remote.RemoteError):
        remote.cancel_command("slurm", "1; rm -rf ~")


def test_terminal_refuses_other_origins_and_bad_tokens(tmp_path):
    app = create_app(token="secret", config_dir=tmp_path, use_keyring=False)
    client = TestClient(app)
    from starlette.websockets import WebSocketDisconnect

    with pytest.raises(WebSocketDisconnect) as exc:
        with client.websocket_connect("/api/remote/nope/terminal", headers={"origin": "https://evil.example"}):
            pass
    assert exc.value.code == 1008
    with client.websocket_connect("/api/remote/nope/terminal") as ws:
        ws.send_text(json.dumps({"token": "wrong"}))
        with pytest.raises(WebSocketDisconnect) as exc:
            ws.receive_text()
    assert exc.value.code == 1008
    # the HTTP routes are behind the token as well
    assert client.get("/api/servers").status_code == 403


# --------------------------------------------------------------------------- a real sshd


def _free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


@pytest.fixture(scope="module")
def sshd(tmp_path_factory):
    if not SSHD or not KEYGEN:
        pytest.skip("OpenSSH server not installed")
    if os.name == "nt":
        # This private server is set up the POSIX way (sftp-server path, sh commands,
        # /tmp-style paths); the Windows OpenSSH service on CI runners is a different server.
        pytest.skip("test sshd set-up needs a POSIX OpenSSH server")
    d = tmp_path_factory.mktemp("sshd")
    os.chmod(d, 0o700)
    subprocess.run([KEYGEN, "-q", "-t", "ed25519", "-N", "", "-f", str(d / "host")], check=True)
    subprocess.run([KEYGEN, "-q", "-t", "ed25519", "-N", "", "-f", str(d / "user")], check=True)
    subprocess.run([KEYGEN, "-q", "-t", "ed25519", "-N", "open sesame", "-f", str(d / "locked")], check=True)
    auth = d / "authorized_keys"
    auth.write_text((d / "user.pub").read_text() + (d / "locked.pub").read_text())
    os.chmod(auth, 0o600)
    port = _free_port()
    sftp = next((p for p in ("/usr/lib/openssh/sftp-server", "/usr/libexec/openssh/sftp-server",
                             "/usr/libexec/sftp-server", "/usr/lib/ssh/sftp-server") if Path(p).exists()), "internal-sftp")
    cfg = d / "sshd_config"
    cfg.write_text(
        f"Port {port}\nListenAddress 127.0.0.1\nHostKey {d / 'host'}\nPidFile {d / 'sshd.pid'}\n"
        f"AuthorizedKeysFile {auth}\nPasswordAuthentication no\nKbdInteractiveAuthentication no\n"
        "PubkeyAuthentication yes\nStrictModes no\nUsePAM no\nPermitRootLogin prohibit-password\n"
        f"Subsystem sftp {sftp}\n"
    )
    proc = subprocess.Popen([SSHD, "-D", "-e", "-f", str(cfg)], stderr=subprocess.PIPE)
    for _ in range(100):
        try:
            socket.create_connection(("127.0.0.1", port), timeout=0.2).close()
            break
        except OSError:
            if proc.poll() is not None:
                pytest.skip(f"sshd did not start: {proc.stderr.read().decode()[-300:]}")
            time.sleep(0.05)
    host_key = paramiko.PKey.from_path(str(d / "host"))
    yield {"port": port, "dir": d, "fingerprint": remote.fingerprint(host_key)}
    proc.terminate()
    proc.wait(5)


@pytest.fixture()
def studio(tmp_path, sshd):
    app = create_app(config_dir=tmp_path / "cfg", use_keyring=False, system_known_hosts=tmp_path / "none")
    client = TestClient(app)
    profile = {
        "name": "local", "host": "127.0.0.1", "port": sshd["port"], "username": getpass.getuser(),
        "auth": "key", "key_file": str(sshd["dir"] / "user"), "workdir": str(tmp_path / "jobs"),
    }
    return client, profile, tmp_path


def _connect(client, profile, sshd, **extra):
    r = client.post("/api/remote/connect", json={"profile": profile, **extra})
    if r.status_code == 409 and "hostkey" in r.json():
        assert r.json()["hostkey"]["fingerprint"] == sshd["fingerprint"]
        r = client.post("/api/remote/connect", json={"profile": profile, "trust": sshd["fingerprint"], **extra})
    assert r.status_code == 200, r.text
    return r.json()["id"]


def test_host_key_is_asked_then_remembered(studio, sshd):
    client, profile, _ = studio
    r = client.post("/api/remote/connect", json={"profile": profile})
    assert r.status_code == 409 and r.json()["hostkey"]["fingerprint"] == sshd["fingerprint"]
    # a wrong fingerprint is not accepted
    r = client.post("/api/remote/connect", json={"profile": profile, "trust": "SHA256:nope"})
    assert r.status_code == 409
    cid = _connect(client, profile, sshd)
    client.post(f"/api/remote/{cid}/disconnect")
    # second time no question
    r = client.post("/api/remote/connect", json={"profile": profile})
    assert r.status_code == 200
    assert client.get("/api/known-hosts").json()["hosts"][0]["fingerprint"] == sshd["fingerprint"]


def test_changed_host_key_is_refused(studio, sshd):
    client, profile, tmp = studio
    other = paramiko.RSAKey.generate(2048)
    remote.HostKeys(tmp / "cfg").add("127.0.0.1", sshd["port"], other)
    r = client.post("/api/remote/connect", json={"profile": profile, "trust": sshd["fingerprint"]})
    assert r.status_code == 409 and "hostkey_changed" in r.json()


def test_key_passphrase(studio, sshd):
    client, profile, _ = studio
    locked = {**profile, "key_file": str(sshd["dir"] / "locked")}
    r = client.post("/api/remote/connect", json={"profile": locked, "trust": sshd["fingerprint"]})
    assert r.status_code == 400 and "passphrase" in r.json()["detail"]
    r = client.post("/api/remote/connect", json={"profile": locked, "passphrase": "wrong"})
    assert r.status_code == 400 and "wrong passphrase" in r.json()["detail"]
    _connect(client, locked, sshd, passphrase="open sesame")


def test_files_transfers_and_results(studio, sshd):
    client, profile, tmp = studio
    cid = _connect(client, profile, sshd)
    work = tmp / "remote"
    work.mkdir()
    assert client.post(f"/api/remote/{cid}/mkdir", json={"path": str(work / "a")}).status_code == 200
    ls = client.get(f"/api/remote/{cid}/ls", params={"path": str(work)}).json()
    assert [e["name"] for e in ls["entries"]] == ["a"] and ls["entries"][0]["dir"]

    # text view and edit
    client.post(f"/api/remote/{cid}/text", json={"path": str(work / "a" / "run.slurm"), "text": "#!/bin/bash\necho hi\n"})
    assert client.get(f"/api/remote/{cid}/text", params={"path": str(work / "a" / "run.slurm")}).json()["text"].endswith("hi\n")

    # upload a folder tree in the background
    local = tmp / "local" / "job"
    (local / "sub").mkdir(parents=True)
    (local / "INCAR").write_text("ENCUT = 520\n")
    (local / "sub" / "big.bin").write_bytes(os.urandom(300_000))
    t = client.post(f"/api/remote/{cid}/transfer", json={"direction": "upload", "sources": [str(local)], "dest": str(work)}).json()
    for _ in range(200):
        state = next(x for x in client.get("/api/transfers").json()["transfers"] if x["id"] == t["id"])
        if state["state"] != "running":
            break
        time.sleep(0.05)
    assert state["state"] == "done", state
    assert state["files_done"] == 2 and state["done"] == state["total"]
    assert (work / "job" / "sub" / "big.bin").read_bytes() == (local / "sub" / "big.bin").read_bytes()

    # the same again needs overwrite
    r = client.post(f"/api/remote/{cid}/transfer", json={"direction": "upload", "sources": [str(local)], "dest": str(work)})
    assert r.status_code == 409 and r.json()["exists"] == ["job"]

    # download back
    back = tmp / "back"
    back.mkdir()
    t = client.post(f"/api/remote/{cid}/transfer", json={"direction": "download", "sources": [str(work / "job")], "dest": str(back)}).json()
    for _ in range(200):
        state = next(x for x in client.get("/api/transfers").json()["transfers"] if x["id"] == t["id"])
        if state["state"] != "running":
            break
        time.sleep(0.05)
    assert state["state"] == "done", state
    assert (back / "job" / "INCAR").read_text() == "ENCUT = 520\n"
    assert not list(back.rglob("*.part"))

    # dropped files and streaming download
    r = client.post(f"/api/remote/{cid}/upload-files", data={"path": str(work)}, files=[("files", ("note.txt", b"dropped"))])
    assert r.json()["uploaded"] == 1
    assert client.get(f"/api/remote/{cid}/download", params={"path": str(work / "note.txt")}).content == b"dropped"

    # rename, delete
    client.post(f"/api/remote/{cid}/rename", json={"src": str(work / "note.txt"), "dst": str(work / "n2.txt")})
    assert (work / "n2.txt").exists()
    assert client.post(f"/api/remote/{cid}/delete", json={"paths": [str(work / "job")]}).json()["deleted"] == 4
    assert not (work / "job").exists()
    r = client.post(f"/api/remote/{cid}/delete", json={"paths": ["~"]})
    assert r.status_code == 400

    # local pane
    loc = client.get("/api/local/ls", params={"path": str(tmp / "local")}).json()
    assert loc["entries"][0]["name"] == "job"


def test_open_remote_output_in_results(studio, sshd):
    client, profile, tmp = studio
    cid = _connect(client, profile, sshd)
    out = tmp / "water.out"
    out.write_text("not a known output\n")
    r = client.post(f"/api/remote/{cid}/result", json={"path": str(out)})
    assert r.status_code == 400 and "Could not read water.out" in r.json()["detail"]


def test_terminal(studio, sshd):
    client, profile, tmp = studio
    cid = _connect(client, profile, sshd)
    with client.websocket_connect(f"/api/remote/{cid}/terminal") as ws:
        ws.send_text(json.dumps({"token": None, "cols": 100, "rows": 30, "cwd": str(tmp)}))
        ws.send_text(json.dumps({"resize": [120, 40]}))
        ws.send_bytes(b"echo $((6*7))xyz; stty size\n")
        seen = b""
        deadline = time.time() + 10
        while (b"42xyz" not in seen or b"40 120" not in seen) and time.time() < deadline:
            msg = ws.receive()
            seen += msg.get("bytes") or b""
        assert b"42xyz" in seen and b"40 120" in seen
        ws.send_bytes(b"exit\n")


def test_submit_job_and_queue(studio, sshd, monkeypatch):
    client, profile, tmp = studio
    # no scheduler on the test machine: run the script and answer like sbatch / squeue
    monkeypatch.setattr(remote, "submit_command", lambda sched, script: f"bash {script} > ran.txt 2>&1; echo Submitted batch job 4242")
    monkeypatch.setattr(remote, "queue_command", lambda sched: "echo '4242|water|PENDING|0:00|1:00:00|1|short|(Priority)|/x'")
    cid = _connect(client, profile, sshd)
    cluster = {"name": "local", "scheduler": "slurm", "cores": 2, "mem_gb": 4, "walltime": "1:00:00",
               "executables": {"orca": "/bin/echo"}}
    body = {"structure": WATER, "program": "orca", "options": {"method": "B3LYP", "basis": "def2-SVP", "cluster": cluster}}
    r = client.post(f"/api/remote/{cid}/submit", json=body)
    assert r.status_code == 200, r.text
    job = r.json()
    assert job["id"] == "4242" and job["folder"].startswith(str(tmp / "jobs"))
    folder = Path(job["folder"])
    assert (folder / "run.slurm").exists() and os.access(folder / "run.slurm", os.X_OK)
    assert "%pal nprocs 2" in (folder / "water.inp").read_text()

    q = client.get(f"/api/remote/{cid}/queue").json()
    assert q["jobs"][0]["id"] == "4242" and q["jobs"][0]["state"] == "Pending"
    assert q["history"][0]["folder"] == job["folder"]

    # without a cluster script nothing is sent
    body["options"].pop("cluster")
    assert client.post(f"/api/remote/{cid}/submit", json=body).status_code == 400


# --------------------------------------------------------------------------- password and second factor


class _MfaServer(paramiko.ServerInterface):
    """Asks for a password and then a Duo-style code, like many HPC logins."""

    def get_allowed_auths(self, username):
        return "keyboard-interactive"

    def check_auth_interactive(self, username, submethods):
        q = paramiko.InteractiveQuery("", "")
        q.add_prompt("Password: ", False)
        q.add_prompt("Passcode or option (1-1): ", True)
        return q

    def check_auth_interactive_response(self, responses):
        ok = list(responses) == ["hunter2", "1"]
        return paramiko.AUTH_SUCCESSFUL if ok else paramiko.AUTH_FAILED

    def check_channel_request(self, kind, chanid):
        return paramiko.OPEN_SUCCEEDED


@pytest.fixture()
def mfa_server():
    host_key = paramiko.RSAKey.generate(2048)
    lsock = socket.socket()
    lsock.bind(("127.0.0.1", 0))
    lsock.listen(5)
    port = lsock.getsockname()[1]
    stop = []

    def serve():
        lsock.settimeout(0.2)
        while not stop:
            try:
                sock, _ = lsock.accept()
            except OSError:
                continue
            t = paramiko.Transport(sock)
            t.add_server_key(host_key)
            try:
                t.start_server(server=_MfaServer())
            except Exception:
                pass

    import threading

    threading.Thread(target=serve, daemon=True).start()
    yield port, remote.fingerprint(host_key)
    stop.append(1)
    lsock.close()


def test_password_and_second_factor(tmp_path, mfa_server):
    port, fp = mfa_server
    hk = remote.HostKeys(tmp_path, tmp_path / "none")
    prof = remote.ServerProfile.from_dict({"host": "127.0.0.1", "port": port, "username": "zu", "auth": "password"})

    c = remote.Connection(prof)
    with pytest.raises(remote.SecondFactorNeeded) as exc:
        c._login("127.0.0.1", port, "zu", None, hk, {"password": "hunter2"}, fp)
    assert "Passcode or option" in exc.value.prompt
    c = remote.Connection(prof)
    with pytest.raises(remote.RemoteError):
        c._login("127.0.0.1", port, "zu", None, hk, {"password": "wrong", "otp": "1"}, None)
    t = remote.Connection(prof)._login("127.0.0.1", port, "zu", None, hk, {"password": "hunter2", "otp": "1"}, None)
    assert t.is_authenticated()
    t.close()
