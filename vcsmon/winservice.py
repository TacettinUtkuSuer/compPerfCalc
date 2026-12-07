"""Windows servisi, kurulum sihirbazı ve kaldırma (yalnızca Windows)."""
from __future__ import annotations

import ctypes
import getpass
import json
import os
import shutil
import socket
import subprocess
import sys
import time
import urllib.request
import webbrowser
from pathlib import Path

from . import __version__, auth
from .config import DEFAULT_PORT, DISPLAY_NAME, SERVICE_NAME, ConfigStore

INSTALL_DIR = Path(os.environ.get("PROGRAMFILES", r"C:\Program Files")) / DISPLAY_NAME
EXE_NAME = "VCSMonitor.exe"
UNINSTALL_KEY = r"Software\Microsoft\Windows\CurrentVersion\Uninstall\VCSMonitor"
FW_RULE = "VCS Monitor"
CREATE_NO_WINDOW = 0x08000000


# ====================================================================== servis
def service_main():
    import servicemanager
    import win32event
    import win32service
    import win32serviceutil

    from .app import Runtime, setup_logging

    class VCSService(win32serviceutil.ServiceFramework):
        _svc_name_ = SERVICE_NAME
        _svc_display_name_ = DISPLAY_NAME
        _svc_description_ = "Beckhoff PLC'den ADS ile kompresör harita hesabı ve web izleme"

        def __init__(self, args):
            super().__init__(args)
            self.stop_event = win32event.CreateEvent(None, 0, 0, None)

        def SvcStop(self):
            self.ReportServiceStatus(win32service.SERVICE_STOP_PENDING)
            win32event.SetEvent(self.stop_event)

        def SvcDoRun(self):
            self.ReportServiceStatus(win32service.SERVICE_RUNNING)
            setup_logging(console=False)
            rt = Runtime()
            rt.start()
            win32event.WaitForSingleObject(self.stop_event, win32event.INFINITE)
            rt.stop()

    servicemanager.Initialize()
    servicemanager.PrepareToHostSingle(VCSService)
    servicemanager.StartServiceCtrlDispatcher()


# ====================================================================== yardımcılar
def is_admin() -> bool:
    try:
        return bool(ctypes.windll.shell32.IsUserAnAdmin())
    except Exception:
        return False


def relaunch_as_admin(args: list[str]) -> bool:
    params = subprocess.list2cmdline(args)
    rc = ctypes.windll.shell32.ShellExecuteW(None, "runas", sys.executable, params, None, 1)
    return rc > 32


def _run(cmd: list[str], check=False) -> subprocess.CompletedProcess:
    r = subprocess.run(cmd, capture_output=True, text=True, creationflags=CREATE_NO_WINDOW,
                       encoding="oem", errors="replace")
    if check and r.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd[:2])} başarısız: {(r.stdout or '') + (r.stderr or '')}".strip())
    return r


def service_status() -> str | None:
    """None: kurulu değil, aksi halde RUNNING / STOPPED / ..."""
    try:
        import win32service
        import win32serviceutil
        st = win32serviceutil.QueryServiceStatus(SERVICE_NAME)[1]
    except Exception:
        return None
    names = {1: "STOPPED", 2: "START_PENDING", 3: "STOP_PENDING", 4: "RUNNING",
             5: "CONTINUE_PENDING", 6: "PAUSE_PENDING", 7: "PAUSED"}
    _ = win32service
    return names.get(st, str(st))


def stop_service(timeout=30):
    if service_status() in (None, "STOPPED"):
        return
    _run(["sc", "stop", SERVICE_NAME])
    t = time.time()
    while time.time() - t < timeout:
        if service_status() in (None, "STOPPED"):
            time.sleep(0.5)  # süreç tamamen kapansın
            return
        time.sleep(0.5)
    # takıldıysa süreci sonlandır
    _run(["taskkill", "/F", "/IM", EXE_NAME])
    time.sleep(1)


def start_service(timeout=30) -> bool:
    _run(["sc", "start", SERVICE_NAME])
    t = time.time()
    while time.time() - t < timeout:
        if service_status() == "RUNNING":
            return True
        time.sleep(0.5)
    return False


def installed_version() -> str | None:
    try:
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, UNINSTALL_KEY) as k:
            return winreg.QueryValueEx(k, "DisplayVersion")[0]
    except OSError:
        return None


def _register_uninstall(exe: Path, port: int):
    import winreg
    with winreg.CreateKeyEx(winreg.HKEY_LOCAL_MACHINE, UNINSTALL_KEY, 0, winreg.KEY_WRITE) as k:
        for name, val in (("DisplayName", DISPLAY_NAME), ("DisplayVersion", __version__),
                          ("Publisher", "compPerfCalc"), ("InstallLocation", str(exe.parent)),
                          ("DisplayIcon", str(exe)),
                          ("UninstallString", f'"{exe}" uninstall'),
                          ("URLInfoAbout", f"http://localhost:{port}")):
            winreg.SetValueEx(k, name, 0, winreg.REG_SZ, val)
        winreg.SetValueEx(k, "NoModify", 0, winreg.REG_DWORD, 1)
        winreg.SetValueEx(k, "NoRepair", 0, winreg.REG_DWORD, 1)


def _unregister_uninstall():
    try:
        import winreg
        winreg.DeleteKey(winreg.HKEY_LOCAL_MACHINE, UNINSTALL_KEY)
    except OSError:
        pass


def port_free(port: int) -> bool:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        try:
            s.bind(("0.0.0.0", port))
            return True
        except OSError:
            return False


def wait_http(port: int, timeout=30) -> dict | None:
    t = time.time()
    while time.time() - t < timeout:
        try:
            with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/info", timeout=2) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception:
            time.sleep(0.5)
    return None


def local_ips() -> list[str]:
    from .web import local_ips as f
    return f()


# ====================================================================== kurulum
def install(port: int, password: str | None, sim: bool = False, log=print) -> int:
    if not is_admin():
        log("Kurulum için yönetici yetkisi gerekiyor.")
        return 2
    store = ConfigStore()
    src = Path(sys.executable).resolve()
    dst = INSTALL_DIR / EXE_NAME

    log("• Servis durduruluyor..." if service_status() else "• Yeni kurulum")
    stop_service()

    same = dst.exists() and src == dst.resolve()
    if not same:
        INSTALL_DIR.mkdir(parents=True, exist_ok=True)
        for i in range(20):
            try:
                shutil.copy2(src, dst)
                break
            except OSError:
                if i == 19:
                    raise
                time.sleep(0.5)
        log(f"• Program kopyalandı: {dst}")

    patch = {"web_port": int(port)}
    if password:
        patch["password_hash"] = auth.hash_password(password)
    if sim:
        patch["connection"] = {"mode": "sim"}
    store.update(patch)
    log(f"• Ayarlar: {store.path}")

    bin_path = f'"{dst}" service'
    if service_status() is None:
        _run(["sc", "create", SERVICE_NAME, "binPath=", bin_path, "start=", "auto",
              "DisplayName=", DISPLAY_NAME], check=True)
    else:
        _run(["sc", "config", SERVICE_NAME, "binPath=", bin_path, "start=", "auto",
              "DisplayName=", DISPLAY_NAME], check=True)
    _run(["sc", "description", SERVICE_NAME,
          f"VCS Monitor {__version__} - Beckhoff ADS kompresör harita hesabı ve web izleme"])
    _run(["sc", "failure", SERVICE_NAME, "reset=", "86400", "actions=",
          "restart/5000/restart/5000/restart/30000"])
    log("• Windows servisi kaydedildi (otomatik başlatma, hata olursa yeniden başlatma)")

    _run(["netsh", "advfirewall", "firewall", "delete", "rule", f"name={FW_RULE}"])
    r = _run(["netsh", "advfirewall", "firewall", "add", "rule", f"name={FW_RULE}", "dir=in",
              "action=allow", "protocol=TCP", f"localport={port}", "profile=any"])
    log("• Güvenlik duvarı kuralı eklendi" if r.returncode == 0 else "! Güvenlik duvarı kuralı eklenemedi")

    _register_uninstall(dst, port)

    if not start_service():
        log("! Servis başlatılamadı. Günlük: " + str(store.path.parent / "logs" / "vcsmon.log"))
        return 1
    info = wait_http(port)
    if not info:
        log("! Servis çalışıyor ama web arayüzü yanıt vermiyor (port kullanımda olabilir).")
        return 1
    log(f"• Servis çalışıyor, sürüm {info.get('version')}")
    return 0


def uninstall(purge: bool = False, log=print) -> int:
    if not is_admin():
        log("Kaldırma için yönetici yetkisi gerekiyor.")
        return 2
    stop_service()
    if service_status() is not None:
        _run(["sc", "delete", SERVICE_NAME])
    _run(["netsh", "advfirewall", "firewall", "delete", "rule", f"name={FW_RULE}"])
    _unregister_uninstall()
    log("• Servis ve güvenlik duvarı kuralı kaldırıldı")
    if purge:
        from .config import data_dir
        shutil.rmtree(data_dir(), ignore_errors=True)
        log("• Ayarlar ve günlükler silindi")
    # Çalışan exe kendini silemez: birkaç saniye sonra klasörü silen ayrık bir komut
    if INSTALL_DIR.exists():
        subprocess.Popen(f'cmd /c ping -n 4 127.0.0.1 >nul & rmdir /s /q "{INSTALL_DIR}"',
                         creationflags=CREATE_NO_WINDOW | 0x00000008, close_fds=True)  # DETACHED_PROCESS
        log(f"• Program klasörü silinecek: {INSTALL_DIR}")
    return 0


# ====================================================================== sihirbaz
def _ask(prompt: str, default: str = "") -> str:
    try:
        v = input(prompt).strip()
    except EOFError:
        v = ""
    return v or default


def _ask_password() -> str:
    while True:
        p1 = getpass.getpass("  Web yönetici parolası (en az 6 karakter): ")
        prob = auth.password_problem(p1)
        if prob:
            print("  ! " + prob)
            continue
        p2 = getpass.getpass("  Parola tekrar: ")
        if p1 != p2:
            print("  ! Parolalar aynı değil")
            continue
        return p1


def wizard() -> int:
    os.system("")  # ANSI renkleri etkinleştir
    os.system(f"title {DISPLAY_NAME} {__version__} Kurulum")
    line = "=" * 58
    print(line)
    print(f"  {DISPLAY_NAME}  v{__version__}  -  Kurulum")
    print(line)
    if not is_admin():
        print("Yönetici izni isteniyor (Windows servisi kurmak için gerekli)...")
        if relaunch_as_admin([]):
            return 0
        print("Yönetici izni alınamadı. Kurulum yapılamıyor.")
        _ask("\nKapatmak için Enter'a basın.")
        return 2

    store = ConfigStore()
    status = service_status()
    prev_ver = installed_version()
    prev_port = None
    if status is not None or store.path.exists():
        prev_port = store.get("web_port")
    if status is not None:
        print(f"Mevcut kurulum: v{prev_ver or '?'}  |  port {prev_port}  |  servis {status}")
        print("  [1] Güncelle / yeniden kur (ayarlar korunur)")
        print("  [2] Kaldır")
        print("  [3] Çıkış")
        choice = _ask("Seçim [1]: ", "1")
        if choice == "2":
            purge = _ask("Ayarlar ve günlükler de silinsin mi? [h/E]: ", "h").lower().startswith("e")
            rc = uninstall(purge)
            _ask("\nKaldırma tamamlandı. Kapatmak için Enter'a basın.")
            return rc
        if choice != "1":
            return 0

    default_port = int(prev_port or DEFAULT_PORT)
    while True:
        note = f"(öneri: {DEFAULT_PORT})"
        v = _ask(f"\nWeb portu [{default_port}] {note}: ", str(default_port))
        try:
            port = int(v)
            if not 1 <= port <= 65535:
                raise ValueError
        except ValueError:
            print("  ! 1-65535 arasında bir sayı girin")
            continue
        if port != prev_port and not port_free(port):
            print(f"  ! {port} portu başka bir program tarafından kullanılıyor")
            continue
        break

    password = None
    if store.get("password_hash"):
        if _ask("Mevcut web parolası korunsun mu? [E/h]: ", "e").lower().startswith("h"):
            password = _ask_password()
    else:
        print("\nWeb arayüzünde ASV, PLC'ye yazma ve ayarlar bu parolayla korunur.")
        password = _ask_password()

    print()
    try:
        rc = install(port, password)
    except Exception as e:  # noqa: BLE001
        print(f"! Kurulum hatası: {e}")
        rc = 1
    if rc == 0:
        print("\n" + line)
        print("  Kurulum tamamlandı")
        print(f"  Bu bilgisayardan : http://localhost:{port}")
        for ip in local_ips():
            print(f"  Ağdan            : http://{ip}:{port}")
        print(line)
        try:
            webbrowser.open(f"http://localhost:{port}")
        except Exception:
            pass
    _ask("\nKapatmak için Enter'a basın.")
    return rc
