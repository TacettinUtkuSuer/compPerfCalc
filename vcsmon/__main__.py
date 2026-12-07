"""VCS Monitor komut satırı.

  VCSMonitor.exe                 kurulum sihirbazı (çift tıklama)
  VCSMonitor.exe install --port 8990 [--password P] [--sim]
  VCSMonitor.exe uninstall [--purge]
  VCSMonitor.exe run [--port 8990] [--sim]     konsolda çalıştır (servissiz)
  VCSMonitor.exe service                       Windows servis girişi (SCM kullanır)
  VCSMonitor.exe --version
"""
from __future__ import annotations

import argparse
import sys
import time

from . import __version__


def _run_foreground(port, sim):
    from .app import Runtime, setup_logging
    setup_logging(console=True)
    rt = Runtime(port=port, sim=sim)
    rt.start()
    print(f"VCS Monitor {__version__} çalışıyor: http://localhost:{rt.port}  (durdurmak için Ctrl+C)")
    try:
        while True:
            time.sleep(0.5)
            if rt.error:
                return 1
    except KeyboardInterrupt:
        pass
    finally:
        rt.stop()
    return 0


def _utf8_console():
    """Çıktı bir dosyaya/boruya yönlendirildiğinde Windows cp1252 kullanır ve Türkçe
    karakterlerde hata verir; çıktıyı UTF-8'e sabitle."""
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError, OSError):
            pass


def main(argv=None) -> int:
    _utf8_console()
    argv = list(sys.argv[1:] if argv is None else argv)
    frozen = getattr(sys, "frozen", False)
    if not argv:
        if frozen and sys.platform == "win32":
            from .winservice import wizard
            return wizard()
        argv = ["run"]

    p = argparse.ArgumentParser(prog="VCSMonitor", description="VCS Monitor " + __version__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd")
    r = sub.add_parser("run", help="konsolda çalıştır")
    r.add_argument("--port", type=int)
    r.add_argument("--sim", action="store_true", help="PLC yerine simülasyon verisi")
    i = sub.add_parser("install", help="Windows servisi olarak kur / güncelle")
    i.add_argument("--port", type=int, default=None)
    i.add_argument("--password")
    i.add_argument("--sim", action="store_true")
    u = sub.add_parser("uninstall", help="servisi kaldır")
    u.add_argument("--purge", action="store_true", help="ayarları ve günlükleri de sil")
    sub.add_parser("service", help="(Windows servis yöneticisi için)")
    a = p.parse_args(argv)

    if a.cmd == "run":
        return _run_foreground(a.port, a.sim)
    if sys.platform != "win32":
        p.error("Bu komut yalnızca Windows'ta kullanılabilir")
    from . import winservice as ws
    if a.cmd == "service":
        ws.service_main()
        return 0
    if a.cmd == "install":
        from .config import DEFAULT_PORT, ConfigStore
        port = a.port or ConfigStore().get("web_port") or DEFAULT_PORT
        if a.password:
            from .auth import password_problem
            prob = password_problem(a.password)
            if prob:
                p.error(prob)
        return ws.install(port, a.password, a.sim)
    if a.cmd == "uninstall":
        if not ws.is_admin():
            return 0 if ws.relaunch_as_admin(["uninstall"] + (["--purge"] if a.purge else [])) else 2
        return ws.uninstall(a.purge)
    p.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
