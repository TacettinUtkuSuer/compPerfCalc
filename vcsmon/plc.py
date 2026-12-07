"""PLC veri kaynakları: Beckhoff ADS (pyads) ve simülasyon.

ADS tarafı her çevrimde tek bir sum-read (tüm girdiler) ve tek bir sum-write
(tüm çıktılar) yapar. Sembol bilgisi ilk okumada bir kez alınır ve önbelleğe
yazılır; böylece çevrim başına yalnızca 2 ADS gidiş-dönüşü olur ve PLC'ye ek
yük bindirilmez.
"""
from __future__ import annotations

import math
import random
import threading
import time


class PlcError(Exception):
    pass


def _load_pyads():
    try:
        import pyads  # noqa: WPS433 - Windows'ta TcAdsDll.dll gerektirir
    except OSError as e:  # DLL bulunamadı
        raise PlcError("TwinCAT ADS kütüphanesi (TcAdsDll.dll) bulunamadı. "
                       "Bu bilgisayara TwinCAT ADS / XAE kurulu olmalı.") from e
    except ImportError as e:
        raise PlcError(f"pyads yüklenemedi: {e}") from e
    return pyads


class AdsSource:
    kind = "ads"

    def __init__(self, ams_net_id: str, ams_port: int, ip: str = ""):
        self.ams_net_id = ams_net_id
        self.ams_port = int(ams_port)
        self.ip = ip or None
        self._conn = None
        self._lock = threading.Lock()  # motor ve web 'test' isteği aynı bağlantıyı paylaşır

    @property
    def connected(self) -> bool:
        return self._conn is not None

    def open(self):
        pyads = _load_pyads()
        with self._lock:
            self._close_locked()
            try:
                conn = pyads.Connection(self.ams_net_id, self.ams_port, self.ip)
                conn.open()
                conn.read_state()  # bağlantıyı gerçekten doğrula
            except Exception as e:  # pyads.ADSError, OSError, ...
                try:
                    conn.close()
                except Exception:
                    pass
                raise PlcError(f"Bağlantı kurulamadı: {e}") from e
            self._conn = conn

    def _close_locked(self):
        if self._conn is not None:
            try:
                self._conn.close()
            except Exception:
                pass
        self._conn = None

    def close(self):
        with self._lock:
            self._close_locked()

    def _need(self):
        if self._conn is None:
            raise PlcError("Bağlı değil")
        return self._conn

    def read_state(self) -> tuple[int, int]:
        with self._lock:
            try:
                return tuple(self._need().read_state())
            except PlcError:
                raise
            except Exception as e:
                raise PlcError(f"Durum okunamadı: {e}") from e

    def read(self, names: list[str]) -> dict:
        with self._lock:
            try:
                raw = self._need().read_list_by_name(list(names))
            except PlcError:
                raise
            except Exception as e:
                raise PlcError(f"Okuma hatası: {e}") from e
        bad = {n: v for n, v in raw.items() if isinstance(v, str) or v is None}
        if bad:
            n, v = next(iter(bad.items()))
            raise PlcError(f"{n}: {v}")
        return raw

    def write(self, values: dict) -> None:
        if not values:
            return
        with self._lock:
            try:
                res = self._need().write_list_by_name(dict(values))
            except PlcError:
                raise
            except Exception as e:
                raise PlcError(f"Yazma hatası: {e}") from e
        bad = {k: v for k, v in res.items() if v != "no error"}
        if bad:
            n, v = next(iter(bad.items()))
            raise PlcError(f"{n}: {v}")

    def symbol_info(self, names: list[str]) -> dict:
        """Her sembol için tip bilgisi veya hata metni (Test düğmesi için)."""
        out = {}
        with self._lock:
            conn = self._need()
            for n in names:
                try:
                    sym = conn.get_symbol(n)
                    out[n] = {"ok": True, "type": str(sym.symbol_type)}
                except Exception as e:
                    out[n] = {"ok": False, "error": str(e)}
        return out


class SimSource:
    """PLC olmadan arayüzü ve hesap zincirini denemek için sentetik veri."""
    kind = "sim"

    def __init__(self):
        self._t0 = time.monotonic()
        self.written: dict = {}
        self.connected = False
        self._rng = random.Random(1)

    def open(self):
        self.connected = True

    def close(self):
        self.connected = False

    def read_state(self):
        return (5, 0)  # RUN

    def read(self, names: list[str]) -> dict:
        t = time.monotonic() - self._t0
        g = self._rng.gauss
        w = 2 * math.pi * t / 120.0
        rpm = 32000 + 700 * math.sin(w)
        f = rpm / 32000
        vals = [rpm + g(0, 15), 1.0 + g(0, .002), 20.0 + .3 * math.sin(w / 3) + g(0, .05),
                2.0 * (0.98 + .02 * f * f) + g(0, .003), 4.0 * (0.96 + .04 * f * f) + g(0, .006),
                71.48 + 1.2 * (f - 1) * 10 + g(0, .1)]
        return dict(zip(names, vals))

    def write(self, values: dict):
        self.written.update(values)

    def symbol_info(self, names):
        return {n: {"ok": True, "type": "SIM"} for n in names}


class SimAdsSource:
    """Girdiler simülasyondan, çıktılar ADS ile gerçek PLC'ye.

    PLC bağlantısını ve çıktı değişkenlerini, kompresör çalışmadan denemek için.
    Bağlantı, PLC durumu ve sembol kontrolü gerçek ADS üzerinden yapılır.
    """
    kind = "simads"

    def __init__(self, ams_net_id: str, ams_port: int, ip: str = ""):
        self.ads = AdsSource(ams_net_id, ams_port, ip)
        self.sim = SimSource()

    @property
    def connected(self) -> bool:
        return self.ads.connected

    def open(self):
        self.ads.open()
        self.sim.open()

    def close(self):
        self.ads.close()
        self.sim.close()

    def read_state(self):
        return self.ads.read_state()

    def read(self, names):
        return self.sim.read(names)

    def write(self, values):
        self.ads.write(values)

    def symbol_info(self, names):
        return self.ads.symbol_info(names)


def make_source(conn_cfg: dict):
    mode = conn_cfg.get("mode")
    if mode == "sim":
        return SimSource()
    if mode == "simads":
        return SimAdsSource(conn_cfg["ams_net_id"], conn_cfg["ams_port"], conn_cfg.get("ip", ""))
    return AdsSource(conn_cfg["ams_net_id"], conn_cfg["ams_port"], conn_cfg.get("ip", ""))
