"""Motor + web sunucusunu birlikte başlatır/durdurur (servis ve konsol modu ortak)."""
from __future__ import annotations

import logging
import logging.handlers
import sys
import threading

from . import __version__
from .config import ConfigStore, data_dir
from .engine import Engine
from .web import App

log = logging.getLogger("vcsmon")


def setup_logging(console: bool):
    root = logging.getLogger()
    if root.handlers:
        return
    root.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(name)s: %(message)s")
    logs = data_dir() / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    fh = logging.handlers.RotatingFileHandler(logs / "vcsmon.log", maxBytes=1_000_000, backupCount=5, encoding="utf-8")
    fh.setFormatter(fmt)
    root.addHandler(fh)
    if console and sys.stderr:
        sh = logging.StreamHandler()
        sh.setFormatter(fmt)
        root.addHandler(sh)


def tune_windows_timing():
    """Windows: 1 ms zamanlayıcı çözünürlüğü ve yüksek süreç önceliği (jitter azaltır)."""
    if sys.platform != "win32":
        return
    try:
        import ctypes
        ctypes.windll.winmm.timeBeginPeriod(1)
        k = ctypes.windll.kernel32
        k.SetPriorityClass(k.GetCurrentProcess(), 0x00000080)  # HIGH_PRIORITY_CLASS
    except Exception:  # noqa: BLE001 - ayar yapılamazsa normal öncelikle devam
        log.warning("Windows zamanlama ayarı yapılamadı")


class Runtime:
    def __init__(self, port: int | None = None, sim: bool = False, store: ConfigStore | None = None):
        self.store = store or ConfigStore()
        if sim:
            self.store.update({"connection": {"mode": "sim"}})
        self.port = int(port or self.store.get("web_port"))
        self.engine = Engine(self.store)
        self.web = App(self.store, self.engine)
        self._web_thread: threading.Thread | None = None
        self.error: Exception | None = None

    def start(self):
        tune_windows_timing()
        log.info("VCS Monitor %s, veri klasörü: %s", __version__, self.store.path.parent)
        self.engine.start()

        def serve():
            try:
                self.web.serve(self.port, self.store.get("web_bind", "0.0.0.0"))
            except Exception as e:  # port kullanımda vb.
                self.error = e
                log.error("Web sunucusu başlatılamadı (port %s): %s", self.port, e)
        self._web_thread = threading.Thread(target=serve, name="vcs-web", daemon=True)
        self._web_thread.start()

    def stop(self):
        try:
            self.web.shutdown()
        finally:
            try:
                self.web.recorder.stop(reason="program kapatıldı")
            finally:
                self.engine.stop()
