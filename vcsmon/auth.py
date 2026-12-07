"""Parola (PBKDF2) ve oturum yönetimi."""
from __future__ import annotations

import hashlib
import hmac
import secrets
import threading
import time

ITER = 200_000
SESSION_S = 12 * 3600


def hash_password(pw: str) -> str:
    salt = secrets.token_bytes(16)
    dk = hashlib.pbkdf2_hmac("sha256", pw.encode("utf-8"), salt, ITER)
    return f"pbkdf2${ITER}${salt.hex()}${dk.hex()}"


def check_password(pw: str, stored: str) -> bool:
    try:
        algo, it, salt, digest = stored.split("$")
        if algo != "pbkdf2":
            return False
        dk = hashlib.pbkdf2_hmac("sha256", pw.encode("utf-8"), bytes.fromhex(salt), int(it))
        return hmac.compare_digest(dk.hex(), digest)
    except (ValueError, AttributeError):
        return False


def password_problem(pw: str) -> str | None:
    if not isinstance(pw, str) or len(pw) < 6:
        return "Parola en az 6 karakter olmalı"
    if len(pw) > 128:
        return "Parola çok uzun"
    return None


class Sessions:
    def __init__(self):
        self._s: dict[str, float] = {}
        self._fail: dict[str, tuple[int, float]] = {}
        self._lock = threading.Lock()

    def create(self) -> str:
        tok = secrets.token_urlsafe(32)
        with self._lock:
            now = time.time()
            self._s = {k: v for k, v in self._s.items() if v > now}
            self._s[tok] = now + SESSION_S
        return tok

    def valid(self, tok: str | None) -> bool:
        if not tok:
            return False
        with self._lock:
            exp = self._s.get(tok)
            return bool(exp and exp > time.time())

    def drop(self, tok: str | None):
        with self._lock:
            self._s.pop(tok or "", None)

    def drop_all(self):
        with self._lock:
            self._s.clear()

    # basit kaba kuvvet koruması: 5 hatalı denemeden sonra 30 sn bekleme
    def locked(self, ip: str) -> float:
        with self._lock:
            n, until = self._fail.get(ip, (0, 0.0))
            return max(0.0, until - time.time())

    def failed(self, ip: str):
        with self._lock:
            n, until = self._fail.get(ip, (0, 0.0))
            n += 1
            self._fail[ip] = (0, time.time() + 30) if n >= 5 else (n, until)

    def succeeded(self, ip: str):
        with self._lock:
            self._fail.pop(ip, None)
