"""Optional HTTP Basic login backed by a JSON file of salted PBKDF2 password hashes.

The file maps user name -> {"salt": hex, "hash": hex, "iterations": int}. It is re-read when it changes,
so accounts can be added or removed without restarting the server. Plain HTTP sends credentials in
cleartext on the network; this keeps casual visitors out, it is not protection against eavesdropping.
"""

from __future__ import annotations
import base64, binascii, hashlib, hmac, json, os, secrets, threading
from pathlib import Path

ITERATIONS = 200_000
SHARED = "*"  # entry that accepts any user name with one common password
NAME_CHARS = set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-")


def hash_password(password, salt=None, iterations=ITERATIONS):
    salt = salt or secrets.token_bytes(16)
    digest = hashlib.pbkdf2_hmac("sha256", password.encode(), salt, iterations)
    return {"salt": salt.hex(), "hash": digest.hex(), "iterations": iterations}


def set_user(path, name, password):
    if name != SHARED and (not name or not set(name) <= NAME_CHARS or len(name) > 64):
        raise ValueError("User names may contain letters, digits, '.', '_' and '-' (max 64).")
    if len(password) < 8:
        raise ValueError("Use a password of at least 8 characters.")
    path = Path(path)
    users = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    users[name] = hash_password(password)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(users, indent=2), encoding="utf-8")
    os.replace(tmp, path)


def remove_user(path, name):
    path = Path(path)
    users = json.loads(path.read_text(encoding="utf-8"))
    if users.pop(name, None) is None:
        raise ValueError(f"No such user: {name}")
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(users, indent=2), encoding="utf-8")
    os.replace(tmp, path)


class Users:
    def __init__(self, path):
        self.path = Path(path).resolve()
        if not self.path.is_file():
            raise ValueError(
                f"Users file not found: {self.path}. Create it with: cli user add <name> --file ..."
            )
        self._lock = threading.Lock()
        self._mtime = None
        self._users = {}
        self._ok = {}  # (name, sha256(password)) -> verified, avoids PBKDF2 on every request
        self._load()
        if not self._users:
            raise ValueError(f"Users file {self.path} has no accounts.")

    def _load(self):
        mtime = self.path.stat().st_mtime_ns
        if mtime != self._mtime:
            self._users = json.loads(self.path.read_text(encoding="utf-8"))
            self._ok.clear()
            self._mtime = mtime

    def check(self, header):
        """Return the user name for a valid 'Authorization: Basic ...' header, else None."""
        if not header or not header.startswith("Basic "):
            return None
        try:
            name, _, password = base64.b64decode(header[6:], validate=True).decode().partition(":")
            name = "".join(ch for ch in name.strip() if ch.isprintable())[:64] or "anonymous"
        except (binascii.Error, UnicodeDecodeError):
            return None
        key = (name, hashlib.sha256(password.encode()).hexdigest())
        with self._lock:
            try:
                self._load()
            except (OSError, ValueError):
                return None
            if key in self._ok:
                return name
            records = [r for r in (self._users.get(name), self._users.get(SHARED)) if r]
        for record in records:
            expected = hash_password(password, bytes.fromhex(record["salt"]), record["iterations"])["hash"]
            if hmac.compare_digest(expected, record["hash"]):
                with self._lock:
                    self._ok[key] = True
                return name
        return None
