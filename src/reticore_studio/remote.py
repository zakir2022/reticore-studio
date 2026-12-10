# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Built-in connection to a cluster over SSH: files, a terminal and job submission.

Studio talks to the cluster itself, so nobody needs PuTTY, MobaXterm or
WinSCP next to it. One SSH connection per server carries everything: the
file browser (SFTP), any number of terminals and the scheduler commands, so
a login that asks for a second factor asks only once.

Security
--------
* Passwords, key passphrases and one-time codes are never written to disk by
  Studio. They are used to log in and then dropped. If the user ticks
  *Remember*, the password or passphrase goes to the operating system's own
  credential store through ``keyring`` (Windows Credential Manager, the macOS
  Keychain, or the Secret Service / KWallet on Linux). Plain-text keyring
  back ends are refused, so a secret is stored encrypted or not at all.
* Server profiles (``servers.json``) hold only the host, user, port, key file
  path and folders.
* Host keys are checked like OpenSSH does. Keys already in ``~/.ssh/known_hosts``
  are trusted; a new server's fingerprint is shown to the user and saved in
  Studio's own ``known_hosts`` only after they accept it; a key that changed
  is refused outright.
"""

from __future__ import annotations

import base64
import hashlib
import json
import os
import posixpath
import re
import shlex
import socket
import stat
import string
import sys
import threading
import time
import uuid
from dataclasses import asdict, dataclass, fields
from pathlib import Path

import paramiko

from .jobscripts import config_dir

KEYRING_SERVICE = "Reticore Studio"
CONNECT_TIMEOUT = 15
KEEPALIVE = 30  # seconds; keeps idle connections through campus firewalls
MAX_TEXT = 2 * 1024 * 1024  # largest file shown or edited in the viewer


class RemoteError(Exception):
    """A problem the user can act on; the message is shown as is."""


class HostKeyUnknown(RemoteError):
    def __init__(self, host: str, key: paramiko.PKey):
        self.host = host
        self.key_type = key.get_name()
        self.fingerprint = fingerprint(key)
        super().__init__(
            f"First connection to {host}. Check that its key fingerprint is {self.fingerprint} "
            "(your cluster's documentation or support lists it) before you trust it."
        )


class HostKeyChanged(RemoteError):
    def __init__(self, host: str, key: paramiko.PKey):
        self.host = host
        self.fingerprint = fingerprint(key)
        super().__init__(
            f"The key of {host} has changed (now {self.fingerprint}). This can mean someone is "
            "intercepting the connection, or that the cluster was reinstalled. Ask the cluster's "
            "support before you connect; if they confirm the change, remove the old key under "
            "Server > Known hosts."
        )


class SecondFactorNeeded(RemoteError):
    def __init__(self, prompt: str):
        self.prompt = prompt.strip()
        super().__init__(
            f"The server asks: “{self.prompt}”. Type the answer in the Second factor field "
            "(for Duo, a passcode or 1 for a push) and connect again."
        )


def fingerprint(key: paramiko.PKey) -> str:
    """OpenSSH-style SHA256 fingerprint, as ``ssh-keygen -lf`` prints it."""
    digest = hashlib.sha256(key.asbytes()).digest()
    return "SHA256:" + base64.b64encode(digest).decode().rstrip("=")


# --------------------------------------------------------------------------- profiles


_HOST_RE = re.compile(r"^[A-Za-z0-9_.:\[\]-]+$")
_USER_RE = re.compile(r"^[A-Za-z0-9_.@\\-]+$")


@dataclass
class ServerProfile:
    """How to reach one cluster. Holds no secrets."""

    name: str = "My cluster"
    host: str = ""
    port: int = 22
    username: str = ""
    auth: str = "key"  # key | password | agent
    key_file: str = ""  # private key in OpenSSH or PEM format
    jump: str = ""  # optional gateway, user@host:port, logged in with the same credentials
    workdir: str = "~/reticore-jobs"  # where submitted jobs get their folders
    cluster: str = ""  # name of the cluster (job script) profile used for submission
    remember: bool = False  # password / passphrase kept in the system keychain

    @classmethod
    def from_dict(cls, d: dict | None) -> "ServerProfile":
        d = dict(d or {})
        known = {f.name for f in fields(cls)}
        p = cls(**{k: v for k, v in d.items() if k in known and v is not None})
        p.validate()
        return p

    def to_dict(self) -> dict:
        return asdict(self)

    def validate(self) -> None:
        self.name = str(self.name).strip() or "My cluster"
        self.host = str(self.host).strip()
        self.username = str(self.username).strip()
        if not self.host or not _HOST_RE.match(self.host):
            raise ValueError("Give the server's host name, e.g. login.cluster.example.edu")
        if not self.username or not _USER_RE.match(self.username):
            raise ValueError("Give your user name on the server")
        try:
            self.port = int(self.port)
        except (TypeError, ValueError) as exc:
            raise ValueError("Port must be a number") from exc
        if not 0 < self.port < 65536:
            raise ValueError("Port must be between 1 and 65535")
        if self.auth not in ("key", "password", "agent"):
            raise ValueError("Log in with a key, a password or the SSH agent")
        self.key_file = str(self.key_file or "").strip()
        self.jump = str(self.jump or "").strip()
        if self.jump:
            parse_jump(self.jump, self.username)
        self.workdir = str(self.workdir or "").strip() or "~/reticore-jobs"
        self.cluster = str(self.cluster or "").strip()
        self.remember = bool(self.remember)

    @property
    def address(self) -> str:
        return f"{self.username}@{self.host}" + (f":{self.port}" if self.port != 22 else "")


def parse_jump(text: str, default_user: str) -> tuple[str, str, int]:
    """``[user@]host[:port]`` -> (user, host, port)."""
    m = re.fullmatch(r"(?:([^@\s]+)@)?([A-Za-z0-9_.-]+)(?::(\d+))?", text.strip())
    if not m:
        raise ValueError(f"Gateway {text!r} is not [user@]host[:port]")
    return m.group(1) or default_user, m.group(2), int(m.group(3) or 22)


class JsonStore:
    """A small JSON file in the settings folder, replaced atomically on save."""

    def __init__(self, path: Path, empty: dict):
        self.path = path
        self._empty = empty

    def read(self) -> dict:
        try:
            data = json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return json.loads(json.dumps(self._empty))
        return data if isinstance(data, dict) else json.loads(json.dumps(self._empty))

    def write(self, data: dict) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=2), encoding="utf-8")
        tmp.replace(self.path)


class ServerStore:
    """Named server profiles in ``servers.json``."""

    def __init__(self, directory: Path | None = None):
        self._store = JsonStore(Path(directory or config_dir()) / "servers.json", {"last": None, "servers": {}})

    def list(self) -> dict:
        data = self._store.read()
        out = []
        for d in (data.get("servers") or {}).values():
            try:
                out.append(ServerProfile.from_dict(d).to_dict())
            except (TypeError, ValueError):
                continue
        return {"last": data.get("last"), "servers": sorted(out, key=lambda p: p["name"].lower())}

    def get(self, name: str) -> ServerProfile:
        d = (self._store.read().get("servers") or {}).get(name)
        if d is None:
            raise KeyError(name)
        return ServerProfile.from_dict(d)

    def save(self, profile: ServerProfile) -> dict:
        profile.validate()
        data = self._store.read()
        data.setdefault("servers", {})[profile.name] = profile.to_dict()
        data["last"] = profile.name
        self._store.write(data)
        return self.list()

    def delete(self, name: str) -> dict:
        data = self._store.read()
        if name not in (data.get("servers") or {}):
            raise KeyError(name)
        del data["servers"][name]
        if data.get("last") == name:
            data["last"] = None
        self._store.write(data)
        return self.list()


def ssh_config_hosts(path: Path | None = None) -> list[dict]:
    """Hosts from ``~/.ssh/config`` as profile drafts, for one-click import."""
    path = path or Path.home() / ".ssh" / "config"
    if not path.is_file():
        return []
    try:
        cfg = paramiko.SSHConfig.from_path(str(path))
    except Exception:
        return []
    out = []
    for alias in sorted(cfg.get_hostnames()):
        if any(c in alias for c in "*?!") or alias == "":
            continue
        e = cfg.lookup(alias)
        keys = e.get("identityfile") or []
        jump = (e.get("proxyjump") or "").split(",")[0].strip()
        if jump.lower() == "none":
            jump = ""
        out.append({
            "name": alias,
            "host": e.get("hostname", alias),
            "port": int(e.get("port", 22)),
            "username": e.get("user", ""),
            "auth": "key" if keys else "agent",
            "key_file": str(Path(os.path.expanduser(keys[0]))) if keys else "",
            "jump": jump,
        })
    return out


# --------------------------------------------------------------------------- secrets


class Secrets:
    """Passwords and passphrases in the operating system's credential store."""

    def __init__(self, enabled: bool = True):
        self._kr = None
        self.reason = "Not enabled"
        if not enabled:
            return
        try:
            import keyring
            from keyring.backends import fail
        except Exception:
            self.reason = "The keyring package is not installed"
            return
        try:
            kr = keyring.get_keyring()
        except Exception as exc:  # pragma: no cover - depends on the desktop
            self.reason = f"No system keychain: {exc}"
            return
        backends = getattr(kr, "backends", None) or [kr]
        safe = [b for b in backends if self._is_safe(b, fail)]
        if not safe:
            self.reason = "No secure system keychain found (on Linux, install GNOME Keyring or KWallet)"
            return
        self._kr = safe[0] if len(safe) == 1 else kr
        self.reason = ""

    @staticmethod
    def _is_safe(backend, fail) -> bool:
        if isinstance(backend, fail.Keyring):
            return False
        name = f"{type(backend).__module__}.{type(backend).__name__}".lower()
        # keyrings.alt ships plain-text and weakly encrypted file stores: never use them
        return "plaintext" not in name and "keyrings.alt" not in name and "null" not in name

    @property
    def available(self) -> bool:
        return self._kr is not None

    @property
    def backend(self) -> str:
        return type(self._kr).__name__ if self._kr else ""

    @staticmethod
    def _key(profile: ServerProfile, kind: str) -> str:
        return f"{profile.username}@{profile.host}:{profile.port}/{kind}"

    def get(self, profile: ServerProfile, kind: str) -> str | None:
        if not self._kr:
            return None
        try:
            return self._kr.get_password(KEYRING_SERVICE, self._key(profile, kind))
        except Exception:
            return None

    def set(self, profile: ServerProfile, kind: str, value: str) -> bool:
        if not self._kr or not value:
            return False
        try:
            self._kr.set_password(KEYRING_SERVICE, self._key(profile, kind), value)
            return True
        except Exception:
            return False

    def forget(self, profile: ServerProfile) -> None:
        if not self._kr:
            return
        for kind in ("password", "passphrase"):
            try:
                self._kr.delete_password(KEYRING_SERVICE, self._key(profile, kind))
            except Exception:
                pass


# --------------------------------------------------------------------------- host keys


class HostKeys:
    """``~/.ssh/known_hosts`` (read only) plus Studio's own ``known_hosts``."""

    def __init__(self, directory: Path | None = None, system_file: Path | None = None):
        self.path = Path(directory or config_dir()) / "known_hosts"
        self.system_file = system_file if system_file is not None else Path.home() / ".ssh" / "known_hosts"
        self._lock = threading.Lock()

    @staticmethod
    def entry(host: str, port: int) -> str:
        return host if port == 22 else f"[{host}]:{port}"

    def _load(self, path: Path) -> paramiko.HostKeys:
        keys = paramiko.HostKeys()
        if path.is_file():
            try:
                keys.load(str(path))
            except Exception:
                pass
        return keys

    def check(self, host: str, port: int, key: paramiko.PKey) -> str:
        """'ok', 'unknown' or 'changed'."""
        known = self._known(host, port)
        if not known:
            return "unknown"
        # as OpenSSH: a known host must show one of its known keys. The
        # connection asks for the known key types first (see prefer_types),
        # so a different key here means the server is not the one we know.
        return "ok" if any(k == key for k in known) else "changed"

    def _known(self, host: str, port: int) -> list[paramiko.PKey]:
        out = []
        for keys in (self._load(self.path), self._load(self.system_file)):
            entry = keys.lookup(self.entry(host, port))
            if entry:
                out += list(entry.values())
        return out

    def prefer_types(self, host: str, port: int, available: tuple[str, ...]) -> tuple[str, ...]:
        """Host key algorithms with the ones already known for ``host`` first."""
        names = {k.get_name() for k in self._known(host, port)}
        if "ssh-rsa" in names:
            names |= {"rsa-sha2-512", "rsa-sha2-256"}
        first = [t for t in available if t in names or any(t.startswith(n + "-cert") for n in names)]
        return tuple(first + [t for t in available if t not in first])

    def add(self, host: str, port: int, key: paramiko.PKey) -> None:
        with self._lock:
            keys = self._load(self.path)
            keys.add(self.entry(host, port), key.get_name(), key)
            self.path.parent.mkdir(parents=True, exist_ok=True)
            keys.save(str(self.path))

    def list(self) -> list[dict]:
        out = []
        keys = self._load(self.path)
        for host in keys.keys():
            for ktype, key in keys[host].items():
                out.append({"host": host, "type": ktype, "fingerprint": fingerprint(key)})
        return out

    def remove(self, host: str) -> bool:
        with self._lock:
            keys = self._load(self.path)
            if host not in keys:
                return False
            del keys[host]
            keys.save(str(self.path))
            return True


# --------------------------------------------------------------------------- connection


def load_private_key(path: str, passphrase: str | None) -> paramiko.PKey:
    p = Path(os.path.expanduser(path))
    if not p.is_file():
        raise RemoteError(f"Key file {p} not found")
    head = p.read_bytes()[:64]
    if head.startswith(b"PuTTY-User-Key-File"):
        raise RemoteError(
            "This is a PuTTY .ppk key. Open it in PuTTYgen and use Conversions > Export OpenSSH key, "
            "then choose the exported file here."
        )
    try:
        return paramiko.PKey.from_path(str(p), passphrase.encode() if passphrase else None)
    except paramiko.PasswordRequiredException as exc:
        raise RemoteError("This key is protected by a passphrase: type it in the Passphrase field") from exc
    except TypeError as exc:  # newer paramiko passes cryptography's error through
        if "password" in str(exc).lower() and not passphrase:
            raise RemoteError("This key is protected by a passphrase: type it in the Passphrase field") from exc
        raise RemoteError(f"Could not read the key file {p.name}: {exc}") from exc
    except (paramiko.SSHException, ValueError) as exc:
        if passphrase:
            raise RemoteError(f"Could not open the key: wrong passphrase? ({exc})") from exc
        raise RemoteError(f"Could not read the key file {p.name}: {exc}") from exc


class Connection:
    """One logged-in SSH connection; SFTP and terminals share it."""

    def __init__(self, profile: ServerProfile):
        self.id = uuid.uuid4().hex
        self.profile = profile
        self.transport: paramiko.Transport | None = None
        self._jump: paramiko.Transport | None = None
        self._sftp: paramiko.SFTPClient | None = None
        self._lock = threading.RLock()
        self.home = "/"
        self.connected_at = time.time()

    # -- login -----------------------------------------------------------

    def open(self, hostkeys: HostKeys, secrets: dict, trust: str | None = None) -> None:
        p = self.profile
        try:
            sock = None
            if p.jump:
                juser, jhost, jport = parse_jump(p.jump, p.username)
                self._jump = self._login(jhost, jport, juser, None, hostkeys, secrets, trust)
                try:
                    sock = self._jump.open_channel("direct-tcpip", (p.host, p.port), ("127.0.0.1", 0))
                except paramiko.ChannelException as exc:
                    raise RemoteError(f"The gateway {jhost} could not reach {p.host}:{p.port}") from exc
            self.transport = self._login(p.host, p.port, p.username, sock, hostkeys, secrets, trust)
        except BaseException:
            self.close()
            raise
        self.home = self.sftp_call(lambda s: s.normalize("."))

    def _login(self, host, port, user, sock, hostkeys: HostKeys, secrets: dict, trust):
        p = self.profile
        if sock is None:
            try:
                sock = socket.create_connection((host, port), timeout=CONNECT_TIMEOUT)
            except socket.gaierror as exc:
                raise RemoteError(f"Host {host} not found. Check the name, or your VPN.") from exc
            except (TimeoutError, socket.timeout) as exc:
                raise RemoteError(f"{host}:{port} did not answer. Is the VPN on, or the port right?") from exc
            except OSError as exc:
                raise RemoteError(f"Could not reach {host}:{port}: {exc.strerror or exc}") from exc
        t = paramiko.Transport(sock)
        try:
            opts = t.get_security_options()
            opts.key_types = hostkeys.prefer_types(host, port, tuple(opts.key_types))
            t.start_client(timeout=CONNECT_TIMEOUT)
            key = t.get_remote_server_key()
            state = hostkeys.check(host, port, key)
            if state == "changed":
                raise HostKeyChanged(HostKeys.entry(host, port), key)
            if state == "unknown":
                if trust and trust == fingerprint(key):
                    hostkeys.add(host, port, key)
                else:
                    raise HostKeyUnknown(HostKeys.entry(host, port), key)
            self._authenticate(t, user, secrets)
            t.set_keepalive(KEEPALIVE)
            return t
        except paramiko.SSHException as exc:
            t.close()
            if isinstance(exc, paramiko.AuthenticationException):
                raise RemoteError(f"{user}@{host} refused the login: {exc}") from exc
            raise RemoteError(f"SSH error from {host}: {exc}") from exc
        except BaseException:
            t.close()
            raise

    def _authenticate(self, t: paramiko.Transport, user: str, secrets: dict) -> None:
        p = self.profile
        password = secrets.get("password") or ""
        otp = (secrets.get("otp") or "").strip()
        remaining: list[str] | None = None

        def try_keys(keys) -> list[str] | None:
            last = None
            for k in keys:
                try:
                    return t.auth_publickey(user, k)
                except paramiko.AuthenticationException as exc:
                    last = exc
            if last:
                raise last
            return None

        if p.auth == "key":
            if not p.key_file:
                raise RemoteError("Choose your private key file, or log in with a password")
            key = load_private_key(p.key_file, secrets.get("passphrase"))
            remaining = try_keys([key])
        elif p.auth == "agent":
            agent_keys = paramiko.Agent().get_keys()
            if not agent_keys:
                raise RemoteError(
                    "The SSH agent has no keys. Start it and add your key (ssh-add, or Pageant on Windows)."
                )
            remaining = try_keys(agent_keys)
        if t.is_authenticated():
            return

        # password, or a second step after the key (e.g. key + Duo)
        asked: list[str] = []

        def handler(_title, _instructions, prompts):
            answers = []
            used_password = False
            for text, _echo in prompts:
                low = text.lower()
                if "password" in low and password and not used_password:
                    answers.append(password)
                    used_password = True
                elif otp:
                    answers.append(otp)
                else:
                    asked.append(text)
                    answers.append("")
            return answers

        allowed = remaining or ["password", "keyboard-interactive"]
        if p.auth == "password" and "password" in allowed and password:
            try:
                t.auth_password(user, password, fallback=False)
                if t.is_authenticated():
                    return
            except paramiko.BadAuthenticationType as exc:
                allowed = exc.allowed_types
            except paramiko.AuthenticationException:
                if "keyboard-interactive" not in allowed:
                    raise
        if p.auth == "password" and not password and not otp:
            raise RemoteError("Type your password")
        if "keyboard-interactive" in allowed:
            try:
                t.auth_interactive(user, handler)
            except paramiko.AuthenticationException:
                if asked:
                    raise SecondFactorNeeded(asked[0]) from None
                raise
            if not t.is_authenticated() and asked:
                raise SecondFactorNeeded(asked[0])
        if not t.is_authenticated():
            raise RemoteError(f"Login not complete; the server also wants: {', '.join(allowed)}")

    # -- use ---------------------------------------------------------------

    @property
    def alive(self) -> bool:
        return bool(self.transport and self.transport.is_active())

    def _ensure(self) -> paramiko.Transport:
        if not self.alive:
            raise RemoteError(f"The connection to {self.profile.host} was closed. Connect again.")
        return self.transport

    def sftp_call(self, fn):
        """Run ``fn(sftp)`` on the shared SFTP session (one request at a time)."""
        with self._lock:
            t = self._ensure()
            if self._sftp is None or self._sftp.sock.closed:
                self._sftp = paramiko.SFTPClient.from_transport(t)
            return fn(self._sftp)

    def new_sftp(self) -> paramiko.SFTPClient:
        """A separate SFTP session, for a transfer that runs alongside browsing."""
        return paramiko.SFTPClient.from_transport(self._ensure())

    def run(self, command: str, timeout: float = 60) -> tuple[int, str, str]:
        """Run a command in a login shell (so modules and PATH are set as in a terminal)."""
        t = self._ensure()
        chan = t.open_session(timeout=CONNECT_TIMEOUT)
        try:
            chan.settimeout(timeout)
            chan.exec_command("bash -lc " + shlex.quote(command))
            out, err = bytearray(), bytearray()
            deadline = time.time() + timeout
            while True:
                if chan.recv_ready():
                    out += chan.recv(65536)
                elif chan.recv_stderr_ready():
                    err += chan.recv_stderr(65536)
                elif chan.exit_status_ready():
                    while chan.recv_ready():
                        out += chan.recv(65536)
                    while chan.recv_stderr_ready():
                        err += chan.recv_stderr(65536)
                    break
                elif time.time() > deadline:
                    raise RemoteError(f"The command did not finish within {int(timeout)} s: {command}")
                else:
                    time.sleep(0.02)
            return chan.recv_exit_status(), out.decode(errors="replace"), err.decode(errors="replace")
        finally:
            chan.close()

    def shell(self, cols: int = 120, rows: int = 32) -> paramiko.Channel:
        chan = self._ensure().open_session(timeout=CONNECT_TIMEOUT)
        chan.get_pty(term="xterm-256color", width=cols, height=rows)
        chan.invoke_shell()
        return chan

    def resolve(self, path: str | None) -> str:
        """An absolute remote path; ``~`` is the home folder."""
        path = (path or "").strip() or "~"
        if path == "~" or path.startswith("~/"):
            path = self.home.rstrip("/") + path[1:]
        if not path.startswith("/"):
            path = posixpath.join(self.home, path)
        return posixpath.normpath(path) if path != "/" else "/"

    def close(self) -> None:
        for obj in (self._sftp, self.transport, self._jump):
            try:
                if obj is not None:
                    obj.close()
            except Exception:
                pass
        self._sftp = self.transport = self._jump = None

    def info(self) -> dict:
        return {
            "id": self.id,
            "name": self.profile.name,
            "address": self.profile.address,
            "home": self.home,
            "alive": self.alive,
            "profile": self.profile.to_dict(),
        }


# --------------------------------------------------------------------------- file listings


def _mode_string(mode: int | None) -> str:
    return stat.filemode(mode) if mode is not None else ""


def remote_list(conn: Connection, path: str) -> dict:
    path = conn.resolve(path)

    def ls(s: paramiko.SFTPClient):
        try:
            attrs = s.listdir_attr(path)
        except FileNotFoundError as exc:
            raise RemoteError(f"{path} does not exist") from exc
        except PermissionError as exc:
            raise RemoteError(f"No permission to open {path}") from exc
        entries = []
        for a in attrs:
            is_link = stat.S_ISLNK(a.st_mode or 0)
            mode = a.st_mode
            if is_link:
                try:
                    mode = s.stat(posixpath.join(path, a.filename)).st_mode
                except OSError:
                    pass
            entries.append({
                "name": a.filename,
                "dir": stat.S_ISDIR(mode or 0),
                "link": is_link,
                "size": a.st_size or 0,
                "mtime": a.st_mtime or 0,
                "mode": _mode_string(a.st_mode),
            })
        return entries

    entries = conn.sftp_call(ls)
    entries.sort(key=lambda e: (not e["dir"], e["name"].lower()))
    return {"path": path, "parent": posixpath.dirname(path) if path != "/" else None, "entries": entries}


def local_roots() -> list[str]:
    if sys.platform.startswith("win"):
        return [f"{d}:\\" for d in string.ascii_uppercase if os.path.exists(f"{d}:\\")]
    return ["/"]


def local_list(path: str | None) -> dict:
    p = Path(os.path.expanduser(path or "~")).resolve()
    if not p.is_dir():
        raise RemoteError(f"{p} is not a folder on this computer")
    entries = []
    try:
        it = list(os.scandir(p))
    except PermissionError as exc:
        raise RemoteError(f"No permission to open {p}") from exc
    for e in it:
        try:
            st = e.stat()
            entries.append({
                "name": e.name,
                "dir": e.is_dir(),
                "link": e.is_symlink(),
                "size": st.st_size if not e.is_dir() else 0,
                "mtime": st.st_mtime,
                "mode": "",
            })
        except OSError:
            continue
    entries.sort(key=lambda e: (not e["dir"], e["name"].lower()))
    parent = str(p.parent) if p.parent != p else None
    return {"path": str(p), "parent": parent, "entries": entries, "roots": local_roots(), "sep": os.sep}


def remote_read_text(conn: Connection, path: str) -> dict:
    path = conn.resolve(path)

    def read(s):
        st = s.stat(path)
        if stat.S_ISDIR(st.st_mode or 0):
            raise RemoteError(f"{path} is a folder")
        if (st.st_size or 0) > MAX_TEXT:
            raise RemoteError(f"{posixpath.basename(path)} is {st.st_size / 1e6:.1f} MB; download it to look at it")
        with s.open(path, "rb") as f:
            return f.read()

    data = conn.sftp_call(read)
    if b"\0" in data[:8192]:
        raise RemoteError(f"{posixpath.basename(path)} is not a text file; download it instead")
    return {"path": path, "text": data.decode("utf-8", errors="replace")}


def remote_write_text(conn: Connection, path: str, text: str) -> dict:
    path = conn.resolve(path)

    def write(s):
        with s.open(path, "wb") as f:
            f.write(text.encode("utf-8"))

    conn.sftp_call(write)
    return {"path": path}


def remote_remove(conn: Connection, paths: list[str]) -> int:
    """Delete files and folders (folders with everything in them)."""
    count = 0

    def rm(s: paramiko.SFTPClient, path: str):
        nonlocal count
        st = s.lstat(path)
        if stat.S_ISDIR(st.st_mode or 0):
            for a in s.listdir_attr(path):
                rm(s, posixpath.join(path, a.filename))
            s.rmdir(path)
        else:
            s.remove(path)
        count += 1

    for raw in paths:
        path = conn.resolve(raw)
        if path in ("/", conn.home.rstrip("/") or "/"):
            raise RemoteError(f"Refusing to delete {path}")
        conn.sftp_call(lambda s, p=path: rm(s, p))
    return count


# --------------------------------------------------------------------------- transfers


class Cancelled(Exception):
    pass


@dataclass
class Transfer:
    id: str
    kind: str  # upload | download
    label: str
    state: str = "running"  # running | done | failed | cancelled
    total: int = 0
    done: int = 0
    files_total: int = 0
    files_done: int = 0
    current: str = ""
    error: str = ""
    started: float = 0.0
    finished: float = 0.0
    target: str = ""
    cancel: bool = False

    def to_dict(self) -> dict:
        d = asdict(self)
        d.pop("cancel")
        return d


def _local_tree(src: Path, dest_dir: str) -> list[tuple[Path | None, str, int]]:
    """(local file or None for a folder, remote path, size) for an upload."""
    items = []
    top = posixpath.join(dest_dir, src.name)
    if src.is_dir():
        items.append((None, top, 0))
        for root, dirs, files in os.walk(src):
            dirs.sort()
            rel = Path(root).relative_to(src).as_posix()
            base = top if rel == "." else posixpath.join(top, rel)
            for d in dirs:
                items.append((None, posixpath.join(base, d), 0))
            for f in sorted(files):
                lp = Path(root) / f
                try:
                    items.append((lp, posixpath.join(base, f), lp.stat().st_size))
                except OSError:
                    continue
    else:
        items.append((src, top, src.stat().st_size))
    return items


def _remote_tree(s: paramiko.SFTPClient, src: str, dest_dir: Path) -> list[tuple[str | None, Path, int]]:
    """(remote file or None for a folder, local path, size) for a download."""
    items = []
    st = s.stat(src)
    top = dest_dir / posixpath.basename(src.rstrip("/"))
    if stat.S_ISDIR(st.st_mode or 0):
        items.append((None, top, 0))
        stack = [(src, top)]
        while stack:
            rdir, ldir = stack.pop()
            for a in sorted(s.listdir_attr(rdir), key=lambda a: a.filename):
                rp, lp = posixpath.join(rdir, a.filename), ldir / a.filename
                mode = a.st_mode or 0
                if stat.S_ISLNK(mode):
                    try:
                        mode = s.stat(rp).st_mode or 0
                    except OSError:
                        continue
                if stat.S_ISDIR(mode):
                    items.append((None, lp, 0))
                    stack.append((rp, lp))
                else:
                    items.append((rp, lp, a.st_size or 0))
    else:
        items.append((src, top, st.st_size or 0))
    return items


class TransferManager:
    def __init__(self):
        self._items: dict[str, Transfer] = {}
        self._lock = threading.Lock()

    def list(self) -> list[dict]:
        with self._lock:
            items = sorted(self._items.values(), key=lambda t: t.started, reverse=True)
            # forget finished transfers after the 40 newest
            for t in items[40:]:
                if t.state != "running":
                    self._items.pop(t.id, None)
            return [t.to_dict() for t in items[:40]]

    def get(self, tid: str) -> Transfer:
        return self._items[tid]

    def cancel(self, tid: str) -> None:
        self._items[tid].cancel = True

    def _start(self, kind: str, label: str, target: str, work) -> Transfer:
        t = Transfer(uuid.uuid4().hex, kind, label, started=time.time(), target=target)
        with self._lock:
            self._items[t.id] = t

        def run():
            try:
                work(t)
                t.state = "done"
            except Cancelled:
                t.state = "cancelled"
            except Exception as exc:
                t.state, t.error = "failed", str(exc) or type(exc).__name__
            finally:
                t.current = ""
                t.finished = time.time()

        threading.Thread(target=run, name=f"transfer-{t.id[:6]}", daemon=True).start()
        return t

    def upload(self, conn: Connection, local_paths: list[str], remote_dir: str) -> Transfer:
        srcs = [Path(os.path.expanduser(p)) for p in local_paths]
        for p in srcs:
            if not p.exists():
                raise RemoteError(f"{p} not found on this computer")
        dest = conn.resolve(remote_dir)
        label = srcs[0].name if len(srcs) == 1 else f"{len(srcs)} items"

        def work(t: Transfer):
            items = [it for src in srcs for it in _local_tree(src, dest)]
            t.total = sum(size for _, _, size in items)
            t.files_total = sum(1 for lp, _, _ in items if lp is not None)
            s = conn.new_sftp()
            try:
                for lp, rp, size in items:
                    if t.cancel:
                        raise Cancelled
                    if lp is None:
                        try:
                            s.mkdir(rp)
                        except OSError:
                            pass  # already there
                        continue
                    t.current = rp
                    base = t.done

                    def cb(sent, _total, base=base):
                        t.done = base + sent
                        if t.cancel:
                            raise Cancelled

                    try:
                        s.put(str(lp), rp, callback=cb, confirm=True)
                    except Cancelled:
                        try:
                            s.remove(rp)
                        except OSError:
                            pass
                        raise
                    try:
                        st = lp.stat()
                        s.utime(rp, (st.st_atime, st.st_mtime))
                        if os.access(lp, os.X_OK) or lp.suffix in (".sh", ".slurm", ".pbs", ".sge"):
                            s.chmod(rp, 0o755)
                    except OSError:
                        pass
                    t.done = base + size
                    t.files_done += 1
            finally:
                s.close()

        return self._start("upload", label, dest, work)

    def download(self, conn: Connection, remote_paths: list[str], local_dir: str) -> Transfer:
        dest = Path(os.path.expanduser(local_dir))
        if not dest.is_dir():
            raise RemoteError(f"{dest} is not a folder on this computer")
        srcs = [conn.resolve(p) for p in remote_paths]
        label = posixpath.basename(srcs[0]) if len(srcs) == 1 else f"{len(srcs)} items"

        def work(t: Transfer):
            s = conn.new_sftp()
            try:
                items = [it for src in srcs for it in _remote_tree(s, src, dest)]
                t.total = sum(size for _, _, size in items)
                t.files_total = sum(1 for rp, _, _ in items if rp is not None)
                for rp, lp, size in items:
                    if t.cancel:
                        raise Cancelled
                    if rp is None:
                        lp.mkdir(parents=True, exist_ok=True)
                        continue
                    t.current = rp
                    base = t.done

                    def cb(got, _total, base=base):
                        t.done = base + got
                        if t.cancel:
                            raise Cancelled

                    tmp = lp.with_name(lp.name + ".part")
                    try:
                        s.get(rp, str(tmp), callback=cb)
                        tmp.replace(lp)
                    except BaseException:
                        tmp.unlink(missing_ok=True)
                        raise
                    try:
                        st = s.stat(rp)
                        os.utime(lp, (st.st_atime, st.st_mtime))
                    except OSError:
                        pass
                    t.done = base + size
                    t.files_done += 1
            finally:
                s.close()

        return self._start("download", label, str(dest), work)


def existing_names(conn: Connection | None, names: list[str], dest: str, remote: bool) -> list[str]:
    """Which of ``names`` already exist in the destination folder."""
    if remote:
        path = conn.resolve(dest)
        present = set(conn.sftp_call(lambda s: s.listdir(path)))
    else:
        p = Path(os.path.expanduser(dest))
        present = set(os.listdir(p)) if p.is_dir() else set()
    return sorted(n for n in names if n in present)


# --------------------------------------------------------------------------- jobs

_JOB_ID_RE = re.compile(r"^[A-Za-z0-9_.\[\]-]+$")


def safe_folder_name(name: str) -> str:
    clean = re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("._-")
    return clean[:80] or "job"


def submit_command(scheduler: str, script: str) -> str:
    return ("sbatch " if scheduler == "slurm" else "qsub ") + shlex.quote(script)


def parse_submit(scheduler: str, out: str) -> str | None:
    """The job id from what sbatch / qsub printed."""
    if scheduler == "slurm":
        m = re.search(r"Submitted batch job (\d+)", out)
        return m.group(1) if m else None
    if scheduler == "sge":
        m = re.search(r"Your job(?:-array)? (\d+)", out)
        return m.group(1) if m else None
    for line in out.splitlines():  # PBS / Torque print the id alone, e.g. 1234.pbs01
        line = line.strip()
        if re.fullmatch(r"\d+(\[\])?(\.[A-Za-z0-9_.-]+)?", line):
            return line
    return None


def queue_command(scheduler: str) -> str:
    if scheduler == "slurm":
        return "squeue -u \"$USER\" -h -o '%i|%j|%T|%M|%l|%D|%P|%R|%Z'"
    return "qstat -u \"$USER\""


def parse_queue(scheduler: str, out: str) -> list[dict]:
    jobs = []
    if scheduler == "slurm":
        for line in out.splitlines():
            parts = line.strip().split("|")
            if len(parts) < 9:
                continue
            jid, name, state, elapsed, limit, nodes, part, reason, workdir = parts[:9]
            jobs.append({
                "id": jid, "name": name, "state": state.capitalize(), "elapsed": elapsed,
                "limit": limit, "nodes": nodes, "queue": part, "reason": reason, "workdir": workdir,
            })
        return jobs
    if scheduler == "sge":
        states = {"r": "Running", "qw": "Pending", "hqw": "Held", "t": "Transferring", "dr": "Deleting", "Eqw": "Error"}
        for line in out.splitlines():
            parts = line.split()
            if len(parts) >= 5 and parts[0].isdigit():
                jobs.append({
                    "id": parts[0], "name": parts[2], "state": states.get(parts[4], parts[4]),
                    "elapsed": "", "limit": "", "nodes": "", "queue": parts[7] if len(parts) > 8 and "@" in parts[7] else "",
                    "reason": "", "workdir": "",
                })
        return jobs
    states = {"R": "Running", "Q": "Pending", "H": "Held", "E": "Exiting", "C": "Completed", "F": "Finished", "B": "Running"}
    for line in out.splitlines():
        parts = line.split()
        # Job ID  Username Queue Jobname SessID NDS TSK Memory Time S Time
        if len(parts) >= 11 and re.match(r"^\d+", parts[0]):
            jobs.append({
                "id": parts[0], "name": parts[3], "state": states.get(parts[9], parts[9]),
                "elapsed": parts[10], "limit": parts[8], "nodes": parts[5], "queue": parts[2],
                "reason": "", "workdir": "",
            })
    return jobs


def cancel_command(scheduler: str, job_id: str) -> str:
    if not _JOB_ID_RE.match(job_id or ""):
        raise RemoteError(f"{job_id!r} is not a job id")
    return ("scancel " if scheduler == "slurm" else "qdel ") + shlex.quote(job_id)


class JobHistory:
    """Jobs submitted from Studio, so their folders are easy to find again."""

    def __init__(self, directory: Path | None = None):
        self._store = JsonStore(Path(directory or config_dir()) / "jobs.json", {"jobs": []})
        self._lock = threading.Lock()

    def list(self, server: str | None = None) -> list[dict]:
        jobs = self._store.read().get("jobs") or []
        return [j for j in jobs if server is None or j.get("server") == server]

    def add(self, job: dict) -> None:
        with self._lock:
            data = self._store.read()
            jobs = [job] + list(data.get("jobs") or [])
            data["jobs"] = jobs[:200]
            self._store.write(data)

    def forget(self, server: str, job_id: str) -> None:
        with self._lock:
            data = self._store.read()
            data["jobs"] = [j for j in data.get("jobs") or [] if not (j.get("server") == server and j.get("id") == job_id)]
            self._store.write(data)
