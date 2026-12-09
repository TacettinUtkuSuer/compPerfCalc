"""Gömülü web sunucusu (yalnızca standart kütüphane).

* GET  /               → arayüz
* GET  /api/stream     → canlı durum (Server-Sent Events)
* GET  /api/state, /api/history, /api/map, /api/config, /api/info
* GET  /api/rec, /api/rec/<id>/notes, /api/rec/<id>/data, /api/rec/<id>/zip, /api/rec/<id>/excel.csv
* POST /api/asv, /api/write, /api/config, /api/charts, /api/maps, /api/test, /api/stats/reset,
       /api/rec/start, /api/rec/stop, /api/rec/rename, /api/rec/note, /api/rec/delete (X-VCS başlığı gerekir)

Parola yoktur: ağdaki herkes izleyebilir ve ayar değiştirebilir. Her değişiklik,
yapan bilgisayarın IP adresiyle Olaylar listesine yazılır.
"""
from __future__ import annotations

import json
import logging
import mimetypes
import socket
import threading
import time
import urllib.parse
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from . import __version__
from .config import INPUTS, OUTPUTS, ConfigStore, validate_charts, validate_maps, validate_patch
from .engine import HIST_FIELDS, Engine
from .mapdata import maps
from .recorder import Recorder

log = logging.getLogger("vcsmon.web")
STATIC = Path(__file__).resolve().parent / "static"
REPO = "TacettinUtkuSuer/compPerfCalc"
MAX_SSE = 24


def _json(obj) -> bytes:
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode("utf-8")


class UpdateChecker(threading.Thread):
    def __init__(self, store: ConfigStore):
        super().__init__(name="vcs-update", daemon=True)
        self.store = store
        self.latest = None
        self.url = None

    def run(self):
        while True:
            if self.store.get("update_check", True) and "dev" not in __version__:
                try:
                    req = urllib.request.Request(f"https://api.github.com/repos/{REPO}/releases/latest",
                                                 headers={"Accept": "application/vnd.github+json",
                                                          "User-Agent": "vcs-monitor"})
                    with urllib.request.urlopen(req, timeout=5) as r:
                        d = json.loads(r.read().decode("utf-8"))
                    self.latest = str(d.get("tag_name", "")).lstrip("v") or None
                    self.url = d.get("html_url")
                except Exception:  # internet yoksa sessizce geç
                    pass
            time.sleep(6 * 3600)


def _newer(a: str | None, b: str) -> bool:
    try:
        return a is not None and tuple(map(int, a.split("."))) > tuple(map(int, b.split(".")))
    except ValueError:
        return False


class App:
    def __init__(self, store: ConfigStore, engine: Engine):
        self.store = store
        self.engine = engine
        self.updates = UpdateChecker(store)
        self.sse_count = 0
        self.sse_lock = threading.Lock()
        self.httpd: ThreadingHTTPServer | None = None
        if engine.recorder is None:
            engine.recorder = Recorder(store, engine.event)
        self.recorder: Recorder = engine.recorder

    def serve(self, port: int, bind: str = "0.0.0.0"):
        app = self

        class Handler(_Handler):
            pass
        Handler.app = app
        ThreadingHTTPServer.allow_reuse_address = False
        self.httpd = ThreadingHTTPServer((bind, port), Handler)
        self.httpd.daemon_threads = True
        self.updates.start()
        log.info("Web arayüzü: http://%s:%d", bind, port)
        self.httpd.serve_forever(poll_interval=0.5)

    def shutdown(self):
        if self.httpd:
            self.httpd.shutdown()
            self.httpd.server_close()


def local_ips() -> list[str]:
    ips = set()
    try:
        for info in socket.getaddrinfo(socket.gethostname(), None, socket.AF_INET):
            ips.add(info[4][0])
    except OSError:
        pass
    try:  # varsayılan ağ kartı (paket gönderilmez)
        with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as s:
            s.connect(("10.255.255.255", 1))
            ips.add(s.getsockname()[0])
    except OSError:
        pass
    return sorted(i for i in ips if not i.startswith(("127.", "0.")))


class _Handler(BaseHTTPRequestHandler):
    app: App
    server_version = "VCSMonitor"
    sys_version = ""
    protocol_version = "HTTP/1.1"

    def log_message(self, fmt, *args):  # erişim günlüğünü kapat
        pass

    # ---------------------------------------------------------------- yardımcılar
    def _send(self, code: int, body: bytes, ctype="application/json; charset=utf-8", headers=None):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Content-Security-Policy",
                         "default-src 'self'; img-src 'self' data:; style-src 'self' 'unsafe-inline'; "
                         "connect-src 'self'; frame-ancestors 'none'")
        for k, v in (headers or {}).items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _ok(self, obj=None, headers=None):
        self._send(200, _json({"ok": True} if obj is None else obj), headers=headers)

    def _err(self, code, msg):
        self._send(code, _json({"ok": False, "error": msg}))

    def _body(self) -> dict:
        n = int(self.headers.get("Content-Length") or 0)
        if n > 256 * 1024:
            raise ValueError("İstek çok büyük")
        raw = self.rfile.read(n) if n else b"{}"
        data = json.loads(raw.decode("utf-8") or "{}")
        if not isinstance(data, dict):
            raise ValueError("JSON nesnesi bekleniyor")
        return data

    # ---------------------------------------------------------------- GET
    def do_HEAD(self):
        self.do_GET()

    def do_GET(self):
        path, _, qs = self.path.partition("?")
        a = self.app
        if path == "/api/rec" or path.startswith("/api/rec/"):
            return self._rec_get(path, urllib.parse.parse_qs(qs))
        if path in ("/", "/index.html"):
            return self._static("index.html")
        if path.startswith("/static/"):
            return self._static(path[len("/static/"):])
        if path == "/favicon.ico":
            return self._static("favicon.svg")
        if path == "/api/stream":
            return self._sse()
        if path == "/api/state":
            return self._ok(a.engine.state)
        if path == "/api/history":
            return self._ok({"fields": HIST_FIELDS, "rows": list(a.engine.history)})
        if path == "/api/map":
            return self._ok(maps())
        if path == "/api/config":
            return self._ok({"config": a.store.snapshot(),
                             "inputs": [{"key": k, "label": l, "unit": u} for k, l, u in INPUTS],
                             "outputs": [{"key": k, "label": l, "unit": u, "group": g} for k, l, u, g in OUTPUTS]})
        if path == "/api/info":
            up = a.updates
            return self._ok({"version": __version__, "latest": up.latest, "latest_url": up.url,
                             "update_available": _newer(up.latest, __version__),
                             "data_dir": str(a.store.path.parent), "ips": local_ips(),
                             "port": a.store.get("web_port")})
        return self._err(404, "Bulunamadı")

    # ---------------------------------------------------------------- kayıtlar
    def _rec_get(self, path, q):
        rec = self.app.recorder
        if path == "/api/rec":
            return self._ok(rec.list())
        parts = path.split("/")  # ['', 'api', 'rec', id, what]
        if len(parts) != 5:
            return self._err(404, "Bulunamadı")
        rid, what = parts[3], parts[4]
        try:
            if what == "notes":
                return self._ok({"notes": rec.notes(rid)})
            if what == "data":
                def f(k):
                    v = (q.get(k) or [None])[0]
                    return float(v) if v not in (None, "") else None
                return self._ok(rec.data(rid, f("t0"), f("t1"), int(f("n") or 2000)))
            if what == "zip":
                name = rec.download_name(rid) + ".zip"
                rec._folder(rid)
                return self._stream(lambda w: rec.zip_to(rid, w), "application/zip", name)
            if what == "excel.csv":
                name = rec.download_name(rid) + " (Excel).csv"
                gen = rec.excel_lines(rid)
                return self._stream(lambda w: [w.write(b) for b in gen], "text/csv; charset=utf-8", name)
        except KeyError as e:
            return self._err(404, e.args[0] if e.args else "Bulunamadı")
        except ValueError as e:
            return self._err(400, str(e))
        return self._err(404, "Bulunamadı")

    def _stream(self, produce, ctype, filename):
        """Parça parça (chunked) gönderim: büyük kayıtlar belleğe alınmaz."""
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Transfer-Encoding", "chunked")
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        ascii_name = filename.encode("ascii", "replace").decode().replace("?", "_").replace('"', "_")
        self.send_header("Content-Disposition",
                         f"attachment; filename=\"{ascii_name}\"; filename*=UTF-8''{urllib.parse.quote(filename)}")
        self.end_headers()
        if self.command == "HEAD":
            return
        out = _Chunked(self.wfile)
        try:
            produce(out)
            out.close()
        except (OSError, ValueError) as e:
            log.warning("İndirme yarıda kaldı: %s", e)
            self.close_connection = True

    def _rec_post(self, path, body):
        rec, a, ip = self.app.recorder, self.app, self.client_address[0]
        try:
            if path == "/api/rec/start":
                return self._ok(rec.start(str(body.get("name") or ""), ip))
            if path == "/api/rec/stop":
                e = rec.stop(ip)
                return self._ok({"stopped": e})
            if path == "/api/rec/rename":
                return self._ok(rec.rename(body.get("id"), body.get("name")))
            if path == "/api/rec/note":
                return self._ok({"notes": rec.note(body.get("id"), body)})
            if path == "/api/rec/delete":
                return self._ok({"deleted": rec.delete(body.get("ids"), ip)})
        except KeyError as e:
            return self._err(404, e.args[0] if e.args else "Bulunamadı")
        except (ValueError, TypeError, RuntimeError, OSError) as e:
            return self._err(400, str(e))
        return self._err(404, "Bulunamadı")

    def _static(self, name: str):
        try:
            p = (STATIC / name).resolve()
            p.relative_to(STATIC)
            body = p.read_bytes()
        except (ValueError, OSError):
            return self._err(404, "Bulunamadı")
        ctype = mimetypes.guess_type(p.name)[0] or "application/octet-stream"
        if ctype.startswith("text/") or ctype in ("application/javascript", "image/svg+xml"):
            ctype += "; charset=utf-8"
        if p.suffix == ".js":
            ctype = "text/javascript; charset=utf-8"
        self._send(200, body, ctype)

    def _sse(self):
        a = self.app
        with a.sse_lock:
            if a.sse_count >= MAX_SSE:
                return self._err(503, "Çok fazla bağlantı")
            a.sse_count += 1
        try:
            self.send_response(200)
            self.send_header("Content-Type", "text/event-stream; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Connection", "keep-alive")
            self.send_header("X-Accel-Buffering", "no")
            self.end_headers()
            self.wfile.write(b"retry: 2000\n\n")
            seq = -1
            last_send = 0.0
            while True:
                hz = max(1, int(a.store.get("ui", {}).get("push_hz", 10)))
                new_seq, st = a.engine.wait_state(seq, 15.0)
                now = time.monotonic()
                if new_seq == seq:
                    self.wfile.write(b": ping\n\n")
                else:
                    wait = 1.0 / hz - (now - last_send)
                    if wait > 0:
                        time.sleep(wait)
                        new_seq, st = a.engine.seq, a.engine.state
                    seq = new_seq
                    last_send = time.monotonic()
                    self.wfile.write(b"data: " + _json(st) + b"\n\n")
                self.wfile.flush()
        except (OSError, ValueError):
            pass
        finally:
            with a.sse_lock:
                a.sse_count -= 1
            self.close_connection = True

    # ---------------------------------------------------------------- POST
    def do_POST(self):
        path = self.path.split("?", 1)[0]
        a = self.app
        # Tarayıcı dışı/başka siteden form gönderimini engeller (CSRF): özel başlık zorunlu
        if self.headers.get("X-VCS") != "1":
            return self._err(403, "Geçersiz istek")
        try:
            body = self._body()
        except (ValueError, UnicodeDecodeError) as e:
            return self._err(400, str(e))

        if path == "/api/asv":
            v = body.get("asv")
            if v not in (0, 1, True, False):
                return self._err(400, "ASV 0 veya 1 olmalı")
            v = int(v)
            if v != a.store.get("asv"):
                a.store.update({"asv": v})
                a.engine.event("info", f"ASV = {v} ({'açık / teyitsiz' if v else 'kapalı'}) — {self.client_address[0]}")
            return self._ok({"asv": v})
        if path == "/api/write":
            en = bool(body.get("enabled"))
            if en != a.store.get("write_enabled"):
                a.store.update({"write_enabled": en})
                a.engine.event("warn" if en else "info",
                               ("PLC'ye yazma AÇIK" if en else "PLC'ye yazma kapalı") + f" — {self.client_address[0]}")
            return self._ok({"enabled": en})
        if path == "/api/config":
            try:
                patch = validate_patch(body)
            except (ValueError, TypeError, AttributeError) as e:
                return self._err(400, str(e))
            if patch:
                a.store.update(patch)
                a.engine.event("info", f"Ayarlar güncellendi — {self.client_address[0]}")
            return self._ok({"config": a.store.snapshot()})
        if path == "/api/charts":
            try:
                charts = validate_charts(body.get("charts"))
            except (ValueError, TypeError, AttributeError) as e:
                return self._err(400, str(e))
            a.store.update({"charts": charts})
            return self._ok({"charts": a.store.get("charts")})
        if path == "/api/maps":
            try:
                maps = validate_maps(body.get("maps"))
            except (ValueError, TypeError, AttributeError) as e:
                return self._err(400, str(e))
            a.store.update({"maps": None})  # sözlükler birleştirilmesin: tamamen değiştir
            if maps is not None:
                a.store.update({"maps": maps})
            return self._ok({"maps": a.store.get("maps")})
        if path.startswith("/api/rec/"):
            return self._rec_post(path, body)
        if path == "/api/test":
            return self._ok(a.engine.test_connection())
        if path == "/api/stats/reset":
            a.engine.reset_stats()
            return self._ok()
        return self._err(404, "Bulunamadı")


class _Chunked:
    """HTTP/1.1 chunked yazıcı (zipfile ve üreteçler için dosya benzeri)."""

    def __init__(self, w):
        self.w = w

    def write(self, b):
        if b:
            self.w.write(b"%x\r\n" % len(b) + bytes(b) + b"\r\n")
        return len(b)

    def flush(self):
        self.w.flush()

    def close(self):
        self.w.write(b"0\r\n\r\n")
        self.w.flush()
