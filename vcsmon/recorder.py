"""Veri kaydı: canlı değerleri okunabilir CSV dosyalarına yazar, sonra geri okur.

Her kayıt bir klasördür (varsayılan: <veri klasörü>\\kayitlar\\2026-12-09_14-30-05):

* ``veri.csv``   — her satır bir an: zaman, süre, durum, girdiler, sonuçlar (Türkçe başlık + birim).
                   100 MB'ı geçince ``veri_002.csv``, ``veri_003.csv``… ile devam eder.
* ``notlar.csv`` — kayıt sırasında / sonrasında yazılan notlar (zaman + metin).
* ``bilgi.json`` — ad, başlangıç/bitiş, kayıt hızı, sürüm, bağlantı ve değişken adları.

Motor her çevrimde yalnızca ``offer()`` çağırır: değerler bir kuyruğa bırakılır, biçimlendirme
ve diske yazma ayrı bir iş parçacığında yapılır. Kuyruk dolarsa (disk çok yavaşsa) satır atlanır
ve sayılır; motor hiçbir zaman beklemez.
"""
from __future__ import annotations

import csv
import io
import json
import logging
import math
import os
import queue
import re
import shutil
import threading
import time
import zipfile
from array import array
from bisect import bisect_left, bisect_right
from collections import OrderedDict
from pathlib import Path

from . import __version__
from .mapdata import surge_status

log = logging.getLogger("vcsmon.recorder")

PART_MAX = 100 * 1024 * 1024      # parça boyutu
MIN_FREE = 1024 ** 3              # bu kadar boş alan kalınca kayıt durur
FLUSH_S = 1.0
DISK_CHECK_S = 10.0
QUEUE_MAX = 20000
RATES = (0, 1, 2, 5, 10, 20)      # 0 = her çevrim
INDEX_STEP = 8                    # oynatma dizini: her 8 satırda bir konum
ID_RE = re.compile(r"^[0-9A-Za-z_\-]{1,64}$")

QUALITY_TR = {"valid": "geçerli", "warning": "uyarı", "trend": "eğilim (ASV açık)",
              "invalid": "geçersiz", "offline": "bağlantı yok"}
QUALITY_CODE = {"offline": 0, "invalid": 1, "warning": 2, "trend": 3, "valid": 4}
ZONE_TR = {"safe": "güvenli", "caution": "güvenli hat aşıldı", "check": "kontrol hattı aşıldı",
           "surge": "pompaj hattı aşıldı"}
ZONE_NONE = "hat aralığı dışı"

IN_KEYS = ["RPM", "P_suc_barA", "T_suc_C", "P_cross_barA", "P_dis_barA", "T_dis_C"]
RES_KEYS = ["Mdot_Corr_1", "Mdot_Corr_2", "PR_TT_1", "PR_TT_2", "Mdot_Real_1", "Mdot_Real_2",
            "Eta_1", "Eta_2", "RPM_Corr_1", "RPM_Corr_2", "Region_1", "Region_2",
            "Mdot_Bearing", "Bleed_pct", "SH_suc_K", "T_dis_pred_C", "Delta_T_dis_K"]

# (anahtar, başlık, ondalık (None = metin), çarpan)
COLUMNS = [("t", "Zaman", None, 1), ("el", "Süre [s]", 3, 1), ("q", "Durum", None, 1), ("asv", "ASV", 0, 1),
           ("RPM", "Mil devri [rpm]", 1, 1), ("P_suc_barA", "Emiş basıncı [barA]", 5, 1),
           ("T_suc_C", "Emiş sıcaklığı [°C]", 3, 1), ("P_cross_barA", "Ara basınç [barA]", 5, 1),
           ("P_dis_barA", "Basma basıncı [barA]", 5, 1), ("T_dis_C", "Basma sıcaklığı [°C]", 3, 1)]
for _i in (1, 2):
    COLUMNS += [(f"Mdot_Corr_{_i}", f"K{_i} harita debisi [kg/s]", 5, 1),
                (f"PR_TT_{_i}", f"K{_i} basınç oranı TT [-]", 5, 1),
                (f"Mdot_Real_{_i}", f"K{_i} gerçek debi [kg/s]", 5, 1),
                (f"Eta_{_i}", f"K{_i} verim [%]", 3, 100),
                (f"RPM_Corr_{_i}", f"K{_i} düzeltilmiş devir [rpm]", 1, 1),
                (f"Region_{_i}", f"K{_i} harita bölgesi", 0, 1),
                (f"Zone_{_i}", f"K{_i} pompaj durumu", None, 1),
                (f"Margin_{_i}", f"K{_i} pompaja PR payı [%]", 2, 1),
                (f"Choke_{_i}", f"K{_i} tıkanmaya debi payı [%]", 2, 1),
                (f"Alarm_{_i}", f"K{_i} alarm", 0, 1)]
COLUMNS += [("Mdot_Bearing", "Yatak debisi [kg/s]", 6, 1), ("Bleed_pct", "Yatak payı [%]", 3, 1),
            ("SH_suc_K", "Emiş kızgınlığı [K]", 3, 1), ("T_dis_pred_C", "Tahmini basma sıcaklığı [°C]", 3, 1),
            ("Delta_T_dis_K", "Basma sıcaklığı hatası [K]", 3, 1), ("solve_ms", "Çözüm süresi [ms]", 3, 1),
            ("Est_Mdot_Corr_1", "K1 tahmini harita debisi [kg/s]", 5, 1), ("Est_PR_TT_1", "K1 tahmini basınç oranı [-]", 5, 1),
            ("Est_Mdot_Corr_2", "K2 tahmini harita debisi [kg/s]", 5, 1), ("Est_PR_TT_2", "K2 tahmini basınç oranı [-]", 5, 1),
            ("Est_Mode", "Tahmin yöntemi", None, 1),
            ("Status", "Durum kodları", None, 1), ("Reason", "Neden", None, 1)]
EST_TR = {"SAT": "doymuş buhar kabulü", "MAP": "haritadan kaba tahmin"}
EST_REC = ("Est_Mdot_Corr_1", "Est_PR_TT_1", "Est_Mdot_Corr_2", "Est_PR_TT_2")
HEADER = [c[1] for c in COLUMNS]
TEXT_COLS = {c[1] for c in COLUMNS if c[2] is None and c[0] != "t"}  # Excel'de ondalığı değişmeyenler

# Oynatmada istemciye giden alanlar: canlı geçmişle (HIST_FIELDS) aynı sıra + ekler
REC_FIELDS = (["t"] + IN_KEYS +
              ["Mdot_Corr_1", "Mdot_Corr_2", "PR_TT_1", "PR_TT_2", "Mdot_Real_1", "Mdot_Real_2",
               "Eta_1", "Eta_2", "Delta_T_dis_K", "RPM_Corr_1", "RPM_Corr_2", "Mdot_Bearing", "T_dis_pred_C",
               "Margin_1", "Margin_2", "solve_ms", "q"] +
              ["el", "asv", "Region_1", "Region_2", "Zone_1", "Zone_2", "Bleed_pct", "SH_suc_K", "Status", "Reason",
               "Choke_1", "Choke_2", "Alarm_1", "Alarm_2", *EST_REC, "Est_Mode"])
EL_I = REC_FIELDS.index("el")
NOTE_HEADER = ["No", "Zaman", "Süre [s]", "Not"]


def _num(v):
    if v is None or isinstance(v, bool):
        return None if v is None else int(v)
    if isinstance(v, (int, float)) and math.isfinite(v):
        return v
    return None


def _ts(t: float) -> str:
    s = int(t)
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(s)) + f".{int((t - s) * 1000):03d}"


def _write_json(path: Path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, path)


def _part_name(n: int) -> str:
    return "veri.csv" if n == 1 else f"veri_{n:03d}.csv"


def _parts(folder: Path) -> list[Path]:
    out = []
    n = 1
    while (folder / _part_name(n)).exists():
        out.append(folder / _part_name(n))
        n += 1
    return out


def _tail_el(folder: Path):
    """Son veri satırındaki süre [s] (yarım kalan kayıtlar için)."""
    parts = _parts(folder)
    if not parts:
        return None
    try:
        with open(parts[-1], "rb") as f:
            f.seek(0, 2)
            size = f.tell()
            f.seek(max(0, size - 8192))
            lines = f.read().split(b"\n")
        for ln in reversed(lines):
            ln = ln.strip()
            if ln and not ln.startswith(b"Zaman"):
                try:
                    return float(ln.split(b",", 2)[1])
                except (IndexError, ValueError):
                    continue
    except OSError:
        pass
    return None


class _Rec:
    """Süren kaydın durumu (yazıcı iş parçacığı ile paylaşılır)."""

    def __init__(self, folder: Path, info: dict, rate: int):
        self.folder = folder
        self.info = info
        self.id = folder.name
        self.t0 = info["start_ms"] / 1000.0
        self.rate = rate
        self.period = 1.0 / rate if rate else 0.0
        self.last = -1e18
        self.q: queue.Queue = queue.Queue(maxsize=QUEUE_MAX)
        self.stopping = threading.Event()
        self.dropped = 0
        self.rows = 0
        self.bytes = 0          # tüm parçalar (yazılan)
        self.parts = 1
        self.last_el = 0.0
        self.stop_reason = None
        self.stopped_by = ""
        self.notes: list[dict] = []
        self.thread: threading.Thread | None = None


class Recorder:
    def __init__(self, store, event=None):
        self.store = store
        self._event = event or (lambda level, text: log.info(text))
        self.lock = threading.RLock()
        self.active: _Rec | None = None
        self._index: OrderedDict = OrderedDict()
        self._index_lock = threading.Lock()
        try:
            self._recover()
        except OSError as e:
            log.warning("Kayıt klasörü okunamadı: %s", e)

    # ------------------------------------------------------------------ klasör
    def base_dir(self) -> Path:
        d = (self.store.get("recording") or {}).get("dir") or ""
        p = Path(d) if d else Path(self.store.path).parent / "kayitlar"
        p.mkdir(parents=True, exist_ok=True)
        return p

    def _folder(self, rid: str) -> Path:
        if not isinstance(rid, str) or not ID_RE.match(rid):
            raise ValueError("Geçersiz kayıt kimliği")
        if self.active and self.active.id == rid:
            return self.active.folder
        p = self.base_dir() / rid
        if not (p / "bilgi.json").is_file():
            raise KeyError("Kayıt bulunamadı")
        return p

    def _info(self, folder: Path) -> dict:
        if self.active and self.active.folder == folder:
            return self.active.info
        return json.loads((folder / "bilgi.json").read_text(encoding="utf-8"))

    def _recover(self):
        """Elektrik kesintisi vb. ile kapanmamış kayıtları "yarım kaldı" olarak tamamla."""
        base = self.base_dir()
        for p in base.iterdir():
            f = p / "bilgi.json"
            if not f.is_file():
                continue
            try:
                info = json.loads(f.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            if info.get("end_ms"):
                continue
            el = _tail_el(p) or 0.0
            info["end_ms"] = int(info.get("start_ms", 0) + el * 1000)
            info["bitiş"] = _ts(info["end_ms"] / 1000.0)
            info["süre_s"] = round(el, 3)
            info["durdurma_nedeni"] = "yarım kaldı (program beklenmedik şekilde kapandı)"
            info["yarım"] = True
            _write_json(f, info)

    # ------------------------------------------------------------------ başlat / durdur
    def start(self, name: str = "", by: str = "") -> dict:
        with self.lock:
            if self.active:
                raise RuntimeError("Zaten kayıt yapılıyor")
            base = self.base_dir()
            free = shutil.disk_usage(base).free
            if free < MIN_FREE:
                raise RuntimeError(f"Diskte yeterli boş alan yok ({free / 1024 ** 3:.2f} GB)")
            now = time.time()
            rid = time.strftime("%Y-%m-%d_%H-%M-%S", time.localtime(now))
            folder = base / rid
            n = 2
            while folder.exists():
                folder = base / f"{rid}_{n}"
                n += 1
            folder.mkdir(parents=True)
            cfg = self.store.snapshot()
            rate = int((cfg.get("recording") or {}).get("rate_hz", 10))
            if rate not in RATES:
                rate = 10
            name = (name or "").strip()[:80] or time.strftime("Kayıt %d.%m.%Y %H:%M", time.localtime(now))
            c = cfg["connection"]
            info = {
                "ad": name,
                "başlangıç": _ts(now),
                "bitiş": None,
                "süre_s": 0,
                "kayıt_hızı": "her çevrim" if rate == 0 else f"{rate} Hz",
                "satır": 0,
                "atlanan_satır": 0,
                "parçalar": [_part_name(1)],
                "durdurma_nedeni": None,
                "başlatan": by,
                "sürüm": __version__,
                "bağlantı": {"mod": c["mode"], "ams_net_id": c["ams_net_id"], "ams_port": c["ams_port"]},
                "girdi_değişkenleri": dict(cfg["inputs"]),
                "çevrim_ms": cfg["cycle"]["min_interval_ms"],
                "sütunlar": {h: k for k, h, *_ in COLUMNS},
                "açıklama": ("veri.csv: virgülle ayrılmış, ondalık ayırıcı nokta. Boş hücre = o anda değer yok "
                             "(bağlantı yok veya hesap geçersiz; nedeni 'Neden' sütununda). "
                             "Verim yüzde olarak yazılır."),
                # makine için
                "id": folder.name, "start_ms": int(now * 1000), "end_ms": None, "rate_hz": rate,
            }
            _write_json(folder / "bilgi.json", info)
            self._write_notes(folder, [])
            rec = _Rec(folder, info, rate)
            rec.thread = threading.Thread(target=self._writer, args=(rec,), name="vcs-recorder", daemon=True)
            self.active = rec
            rec.thread.start()
        self._event("info", f"Kayıt başladı: {name} — {by}" if by else f"Kayıt başladı: {name}")
        return self.status()

    def stop(self, by: str = "", reason: str = "durduruldu", timeout=10.0) -> dict | None:
        with self.lock:
            rec = self.active
            if not rec:
                return None
            rec.stopped_by = by
            if not rec.stop_reason:
                rec.stop_reason = reason
            rec.stopping.set()
        if rec.thread and rec.thread is not threading.current_thread():
            rec.thread.join(timeout)
        return self.entry(rec.folder)

    # ------------------------------------------------------------------ motor tarafı (hızlı yol)
    def offer(self, t: float, asv, quality: str, inputs, res, reason=None, alarm=None):
        """Motor her çevrimde çağırır. Hiçbir zaman beklemez."""
        rec = self.active
        if rec is None or rec.stopping.is_set():
            return
        if rec.period and t - rec.last < rec.period * 0.98:
            return
        rec.last = t
        ins = tuple(inputs.get(k) for k in IN_KEYS) if inputs else None
        if res is not None:
            cur = bool(res.get("Current"))
            vals = tuple(res.get(k) for k in RES_KEYS) if cur else None
            extra = (res.get("Solve_ms"), res.get("Status"), res.get("Reason") or reason)
            est = None if cur or not res.get("Est_Mode") else (tuple(res.get(k) for k in EST_REC), res.get("Est_Mode"))
        else:
            vals, extra, est = None, (None, None, reason), None
        al = (alarm.get(1, 0), alarm.get(2, 0)) if alarm else (0, 0)
        try:
            rec.q.put_nowait((t, asv, quality, ins, vals, extra, est, al))
        except queue.Full:
            rec.dropped += 1

    # ------------------------------------------------------------------ yazıcı iş parçacığı
    def _format(self, rec: _Rec, item, cache):
        t, asv, quality, ins, vals, (solve_ms, status, reason), est, al = item
        el = t - rec.t0
        rec.last_el = el
        sec = int(t)
        if cache[0] != sec:
            cache[0] = sec
            cache[1] = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(sec))
        row = [f"{cache[1]}.{int((t - sec) * 1000):03d}", f"{el:.3f}", QUALITY_TR.get(quality, quality),
               "1" if asv else "0"]
        if ins:
            for v, d in zip(ins, (1, 5, 3, 5, 5, 3)):
                v = _num(v)
                row.append("" if v is None else f"{v:.{d}f}")
        else:
            row += [""] * 6
        r = dict(zip(RES_KEYS, vals)) if vals else {}
        for i in (1, 2):
            m, p = _num(r.get(f"Mdot_Corr_{i}")), _num(r.get(f"PR_TT_{i}"))
            eta, reg = _num(r.get(f"Eta_{i}")), _num(r.get(f"Region_{i}"))
            zone, margin, choke = "", None, None
            if m is not None and p is not None:
                s = surge_status(i, m, p, _num(r.get(f"RPM_Corr_{i}")))
                if s:
                    zone, margin, choke = ZONE_TR.get(s["zone"], ZONE_NONE), s["margin_pct"], s.get("choke_pct")
            for v, d in ((m, 5), (p, 5), (_num(r.get(f"Mdot_Real_{i}")), 5)):
                row.append("" if v is None else f"{v:.{d}f}")
            row.append("" if eta is None else f"{eta * 100:.3f}")
            v = _num(r.get(f"RPM_Corr_{i}"))
            row.append("" if v is None else f"{v:.1f}")
            row.append("" if reg is None else str(int(reg)))
            row.append(zone)
            row.append("" if margin is None else f"{margin:.2f}")
            row.append("" if choke is None else f"{choke:.2f}")
            row.append(str(int(al[i - 1])))
        for k, d in (("Mdot_Bearing", 6), ("Bleed_pct", 3), ("SH_suc_K", 3), ("T_dis_pred_C", 3), ("Delta_T_dis_K", 3)):
            v = _num(r.get(k))
            row.append("" if v is None else f"{v:.{d}f}")
        v = _num(solve_ms)
        row.append("" if v is None else f"{v:.3f}")
        if est:
            for v in est[0]:
                v = _num(v)
                row.append("" if v is None else f"{v:.5f}")
            row.append(EST_TR.get(est[1], est[1] or ""))
        else:
            row += [""] * 5
        row.append("" if not status or status == "OK" else str(status))
        row.append(str(reason) if reason else "")
        return row

    def _open_part(self, rec: _Rec, n: int):
        f = open(rec.folder / _part_name(n), "wb")
        b = (",".join(HEADER) + "\r\n").encode("utf-8")
        f.write(b)
        return f, len(b)

    def _writer(self, rec: _Rec):
        f = None
        try:
            f, part_bytes = self._open_part(rec, 1)
            rec.bytes = part_bytes
            sio = io.StringIO()
            w = csv.writer(sio, lineterminator="\r\n")
            cache = [None, ""]
            last_flush = last_disk = time.monotonic()
            while True:
                items = []
                try:
                    items.append(rec.q.get(timeout=0.2))
                    while len(items) < 2000:
                        items.append(rec.q.get_nowait())
                except queue.Empty:
                    pass
                for it in items:
                    w.writerow(self._format(rec, it, cache))
                if items:
                    data = sio.getvalue().encode("utf-8")
                    sio.seek(0)
                    sio.truncate()
                    if part_bytes + len(data) > PART_MAX and rec.rows:
                        f.close()
                        rec.parts += 1
                        f, part_bytes = self._open_part(rec, rec.parts)
                        rec.bytes += part_bytes
                        with self.lock:
                            rec.info["parçalar"] = [_part_name(n) for n in range(1, rec.parts + 1)]
                            _write_json(rec.folder / "bilgi.json", rec.info)
                    f.write(data)
                    part_bytes += len(data)
                    rec.bytes += len(data)
                    rec.rows += len(items)
                now = time.monotonic()
                done = rec.stopping.is_set() and rec.q.empty()
                if now - last_flush >= FLUSH_S or done:
                    f.flush()
                    last_flush = now
                if now - last_disk >= DISK_CHECK_S:
                    last_disk = now
                    free = shutil.disk_usage(rec.folder).free
                    if free < MIN_FREE:
                        rec.stop_reason = f"diskte boş alan azaldı ({free / 1024 ** 3:.2f} GB)"
                        rec.stopping.set()
                        self._event("warn", f"Kayıt durduruldu: {rec.stop_reason}")
                        continue
                if done:
                    break
        except OSError as e:
            rec.stop_reason = f"yazma hatası: {e}"
            rec.stopping.set()
            self._event("error", f"Kayıt durdu — {rec.stop_reason}")
        finally:
            if f:
                try:
                    f.close()
                except OSError:
                    pass
            self._finish(rec)

    def _finish(self, rec: _Rec):
        with self.lock:
            now = time.time()
            end = max(now, rec.t0 + rec.last_el)
            rec.info.update({"bitiş": _ts(end), "end_ms": int(end * 1000), "süre_s": round(end - rec.t0, 3),
                             "satır": rec.rows, "atlanan_satır": rec.dropped,
                             "durdurma_nedeni": rec.stop_reason or "durduruldu", "durduran": rec.stopped_by})
            try:
                _write_json(rec.folder / "bilgi.json", rec.info)
            except OSError as e:
                log.error("bilgi.json yazılamadı: %s", e)
            if self.active is rec:
                self.active = None
        by = f" — {rec.stopped_by}" if rec.stopped_by else ""
        self._event("info", f"Kayıt bitti: {rec.info['ad']} ({rec.rows} satır, {rec.bytes / 1e6:.1f} MB"
                    + (f", {rec.dropped} satır atlandı" if rec.dropped else "") + f"){by}")
        self._drop_index(rec.id)

    # ------------------------------------------------------------------ durum
    def status(self) -> dict:
        rec = self.active
        if not rec:
            return {"active": False}
        return {"active": True, "id": rec.id, "name": rec.info["ad"], "start_ms": rec.info["start_ms"],
                "elapsed_s": round(time.time() - rec.t0, 1), "bytes": rec.bytes, "rows": rec.rows,
                "dropped": rec.dropped, "notes": len(rec.notes), "rate_hz": rec.rate, "parts": rec.parts,
                "stopping": rec.stopping.is_set()}

    def entry(self, folder: Path) -> dict:
        info = self._info(folder)
        size = 0
        for p in folder.iterdir():
            try:
                size += p.stat().st_size
            except OSError:
                pass
        active = bool(self.active and self.active.folder == folder)
        dur = (time.time() * 1000 - info["start_ms"]) / 1000 if active else info.get("süre_s") or 0
        return {"id": folder.name, "name": info.get("ad", folder.name), "start_ms": info.get("start_ms"),
                "end_ms": info.get("end_ms"), "duration_s": round(dur, 1), "bytes": size,
                "rows": self.active.rows if active else info.get("satır"), "rate_hz": info.get("rate_hz"),
                "notes": self._note_count(folder), "active": active, "partial": bool(info.get("yarım")),
                "dropped": info.get("atlanan_satır") or 0, "reason": info.get("durdurma_nedeni")}

    def list(self) -> dict:
        base = self.base_dir()
        items = []
        for p in base.iterdir():
            if (p / "bilgi.json").is_file():
                try:
                    items.append(self.entry(p))
                except (OSError, ValueError, KeyError) as e:
                    log.warning("Kayıt okunamadı %s: %s", p, e)
        items.sort(key=lambda x: x.get("start_ms") or 0, reverse=True)
        du = shutil.disk_usage(base)
        return {"items": items, "total_bytes": sum(i["bytes"] for i in items), "dir": str(base),
                "free_bytes": du.free, "active": self.status()}

    # ------------------------------------------------------------------ ad / silme
    def rename(self, rid: str, name: str) -> dict:
        name = str(name or "").strip()[:80]
        if not name:
            raise ValueError("Ad boş olamaz")
        with self.lock:
            folder = self._folder(rid)
            info = self._info(folder)
            info["ad"] = name
            _write_json(folder / "bilgi.json", info)
        return self.entry(folder)

    def delete(self, ids, by: str = "") -> list[str]:
        if not isinstance(ids, list) or not ids:
            raise ValueError("Silinecek kayıt seçilmedi")
        done = []
        with self.lock:
            folders = []
            for rid in ids:
                if self.active and self.active.id == rid:
                    raise ValueError("Süren kayıt silinemez; önce durdurun")
                folders.append(self._folder(rid))
            base = self.base_dir().resolve()
            for p in folders:
                rp = p.resolve()
                if rp.parent != base:
                    raise ValueError("Geçersiz kayıt klasörü")
                name = self._info(p).get("ad", p.name)
                self._drop_index(p.name)
                shutil.rmtree(rp)
                done.append(name)
        if done:
            self._event("info", f"{len(done)} kayıt silindi: {', '.join(done[:5])}{' …' if len(done) > 5 else ''}"
                        + (f" — {by}" if by else ""))
        return done

    # ------------------------------------------------------------------ notlar
    @staticmethod
    def _read_notes(folder: Path) -> list[dict]:
        out = []
        try:
            with open(folder / "notlar.csv", encoding="utf-8-sig", newline="") as f:
                for i, row in enumerate(csv.reader(f)):
                    if i == 0 or len(row) < 4:
                        continue
                    try:
                        out.append({"no": int(row[0]), "time": row[1], "el": float(row[2]), "text": row[3]})
                    except ValueError:
                        continue
        except OSError:
            pass
        return out

    @staticmethod
    def _write_notes(folder: Path, notes: list[dict]):
        tmp = folder / "notlar.tmp"
        with open(tmp, "w", encoding="utf-8-sig", newline="") as f:
            w = csv.writer(f, lineterminator="\r\n")
            w.writerow(NOTE_HEADER)
            for n in sorted(notes, key=lambda n: n["el"]):
                w.writerow([n["no"], n["time"], f"{n['el']:.3f}", n["text"]])
        os.replace(tmp, folder / "notlar.csv")

    def _note_count(self, folder):
        if self.active and self.active.folder == folder:
            return len(self.active.notes)
        return len(self._read_notes(folder))

    def notes(self, rid: str) -> list[dict]:
        with self.lock:
            folder = self._folder(rid)
            if self.active and self.active.folder == folder:
                return sorted(self.active.notes, key=lambda n: n["el"])
            return sorted(self._read_notes(folder), key=lambda n: n["el"])

    def note(self, rid: str, body: dict) -> list[dict]:
        """Not ekle / düzenle / sil.

        Ekleme: {"text", "ago_ms"} (yazmaya başlanan an, şimdiden geriye) veya {"text", "el"} (kayıt içi saniye).
        Düzenleme: {"no", "text"}; silme: {"no", "delete": true}.
        """
        with self.lock:
            folder = self._folder(rid)
            info = self._info(folder)
            live = self.active and self.active.folder == folder
            notes = self.active.notes if live else self._read_notes(folder)
            start = info["start_ms"] / 1000.0
            text = str(body.get("text", "")).strip()[:500].replace("\r", " ").replace("\n", " ")
            if "no" in body:
                no = int(body["no"])
                hit = [n for n in notes if n["no"] == no]
                if not hit:
                    raise KeyError("Not bulunamadı")
                if body.get("delete"):
                    notes.remove(hit[0])
                else:
                    if not text:
                        raise ValueError("Not boş olamaz")
                    hit[0]["text"] = text
            else:
                if not text:
                    raise ValueError("Not boş olamaz")
                if "el" in body:
                    el = float(body["el"])
                else:
                    ago = min(max(float(body.get("ago_ms", 0)), 0.0), 3600 * 1000.0)
                    el = time.time() - ago / 1000.0 - start
                end = (info.get("end_ms") or time.time() * 1000) / 1000.0 - start
                el = min(max(el, 0.0), max(end, 0.0))
                notes.append({"no": max([n["no"] for n in notes] or [0]) + 1, "time": _ts(start + el),
                              "el": round(el, 3), "text": text})
            self._write_notes(folder, notes)
            return sorted(notes, key=lambda n: n["el"])

    # ------------------------------------------------------------------ geri okuma (oynatma)
    def _drop_index(self, rid):
        with self._index_lock:
            self._index.pop(rid, None)

    def _get_index(self, rid: str, folder: Path):
        """Her parça için: (yol, süre dizisi, konum dizisi, taranan bayt, başlık)."""
        with self._index_lock:
            idx = self._index.get(rid)
            if idx is None:
                idx = {"parts": [], "lock": threading.Lock()}
                self._index[rid] = idx
                while len(self._index) > 3:
                    self._index.popitem(last=False)
            else:
                self._index.move_to_end(rid)
        with idx["lock"]:
            paths = _parts(folder)
            while len(idx["parts"]) < len(paths):
                idx["parts"].append({"path": paths[len(idx["parts"])], "els": array("d"), "offs": array("q"),
                                     "pos": 0, "header": None, "n": 0, "end": 0})
            for part in idx["parts"]:
                self._scan(part)
            return idx

    @staticmethod
    def _scan(part):
        """Parçayı kaldığı yerden tara (süren kayıtta yalnızca yeni satırlar okunur)."""
        try:
            size = part["path"].stat().st_size
        except OSError:
            return
        if size <= part["pos"]:
            return
        with open(part["path"], "rb") as f:
            f.seek(part["pos"])
            pos = part["pos"]
            if part["header"] is None:
                line = f.readline()
                if not line.endswith(b"\n"):
                    return
                part["header"] = next(csv.reader([line.decode("utf-8-sig").rstrip("\r\n")]))
                pos += len(line)
            n = part["n"]
            els, offs = part["els"], part["offs"]
            for line in f:
                if not line.endswith(b"\n"):
                    break
                if n % INDEX_STEP == 0:
                    try:
                        el = float(line.split(b",", 2)[1])
                    except (IndexError, ValueError):
                        pos += len(line)
                        continue
                    els.append(el)
                    offs.append(pos)
                n += 1
                pos += len(line)
            part["n"], part["pos"], part["end"] = n, pos, pos

    @staticmethod
    def _converters(header):
        """Dosya başlığına göre: REC_FIELDS sırasında (sütun, dönüştürücü)."""
        col = {h: i for i, h in enumerate(header)}
        key2head = {k: h for k, h, *_ in COLUMNS}
        q_rev = {v: QUALITY_CODE[k] for k, v in QUALITY_TR.items()}
        z_rev = {v: k for k, v in ZONE_TR.items()}
        e_rev = {v: k for k, v in EST_TR.items()}

        def num(s):
            return float(s) if s else None

        def pct(s):
            return float(s) / 100.0 if s else None

        def text(s):
            return s or None

        out = []
        for k in REC_FIELDS:
            if k == "t":
                out.append((col.get("Süre [s]"), "t"))
            elif k == "q":
                out.append((col.get("Durum"), lambda s: q_rev.get(s, 0)))
            elif k.startswith("Zone_"):
                out.append((col.get(key2head[k]), lambda s: z_rev.get(s, "none" if s else None)))
            elif k == "Est_Mode":
                out.append((col.get(key2head[k]), lambda s: e_rev.get(s, s or None)))
            elif k in ("Status", "Reason"):
                out.append((col.get(key2head[k]), text))
            elif k.startswith("Eta_"):
                out.append((col.get(key2head[k]), pct))
            else:
                out.append((col.get(key2head.get(k, "")), num))
        return out

    def data(self, rid: str, t0=None, t1=None, n=2000) -> dict:
        folder = self._folder(rid)
        info = self._info(folder)
        start_ms = info["start_ms"]
        idx = self._get_index(rid, folder)
        n = max(10, min(int(n), 20000))
        parts = [p for p in idx["parts"] if p["header"] is not None]
        total_el = 0.0
        for p in parts:
            if p["els"]:
                total_el = max(total_el, p["els"][-1])
        if self.active and self.active.folder == folder:
            total_el = max(total_el, self.active.last_el)
        elif info.get("süre_s"):
            total_el = max(total_el, float(info["süre_s"]))
        lo = 0.0 if t0 is None else float(t0)
        hi = total_el if t1 is None else float(t1)
        # aralıktaki dizin noktaları
        spans = []
        count = 0
        for p in parts:
            els = p["els"]
            if not els:
                continue
            a = max(bisect_left(els, lo) - 1, 0)
            b = min(bisect_right(els, hi) + 1, len(els))
            if b > a:
                spans.append((p, a, b))
                count += (b - a) * INDEX_STEP
        rows = []
        if count <= n * 1.5:          # ayrıntı: aralıktaki tüm satırlar
            for p, a, b in spans:
                conv = self._converters(p["header"])
                end = p["offs"][b] if b < len(p["offs"]) else p["end"]
                with open(p["path"], "rb") as f:
                    f.seek(p["offs"][a])
                    chunk = f.read(end - p["offs"][a])
                for r in csv.reader(chunk.decode("utf-8").splitlines()):
                    row = self._row(r, conv, start_ms)
                    if row is not None and lo <= row[EL_I] <= hi:
                        rows.append(row)
            step = 1
        else:                          # seyreltme: eşit aralıklı dizin noktaları
            pts = sum(b - a for _, a, b in spans)
            k = max(1, pts // n)
            for p, a, b in spans:
                conv = self._converters(p["header"])
                with open(p["path"], "rb") as f:
                    for j in range(a, b, k):
                        f.seek(p["offs"][j])
                        line = f.readline()
                        if not line.endswith(b"\n"):
                            break
                        r = next(csv.reader([line.decode("utf-8").rstrip("\r\n")]))
                        row = self._row(r, conv, start_ms)
                        if row is not None and lo <= row[EL_I] <= hi:
                            rows.append(row)
            step = k * INDEX_STEP
        return {"fields": REC_FIELDS, "rows": rows, "t0": lo, "t1": hi, "duration_s": total_el,
                "start_ms": start_ms, "step": step}

    @staticmethod
    def _row(r, conv, start_ms):
        try:
            out = []
            for c, f in conv:
                s = r[c] if c is not None and c < len(r) else ""
                if f == "t":
                    out.append(start_ms + round(float(s) * 1000))
                else:
                    out.append(f(s))
            return out
        except (ValueError, IndexError):
            return None

    # ------------------------------------------------------------------ indirme
    def zip_to(self, rid: str, fp):
        """Kayıt klasörünü ZIP olarak akışa yaz (diskte geçici dosya oluşturmaz)."""
        folder = self._folder(rid)
        with zipfile.ZipFile(fp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
            for p in sorted(folder.iterdir()):
                if p.is_file() and p.suffix in (".csv", ".json"):
                    z.write(p, f"{folder.name}/{p.name}")

    def excel_lines(self, rid: str):
        """Türkçe Excel için CSV: ';' ayırıcı, ',' ondalık, UTF-8 BOM. Satır satır üretir."""
        folder = self._folder(rid)
        yield "﻿".encode("utf-8")
        first = True
        for path in _parts(folder):
            with open(path, encoding="utf-8", newline="") as f:
                reader = csv.reader(f)
                header = next(reader, None)
                if header is None:
                    continue
                text_idx = {i for i, h in enumerate(header) if h in TEXT_COLS}
                buf = io.StringIO()
                w = csv.writer(buf, delimiter=";", lineterminator="\r\n")
                if first:
                    w.writerow(header)
                    first = False
                for i, row in enumerate(reader):
                    w.writerow([c if j in text_idx else c.replace(".", ",") for j, c in enumerate(row)])
                    if i % 500 == 499:
                        yield buf.getvalue().encode("utf-8")
                        buf.seek(0)
                        buf.truncate()
                if buf.tell():
                    yield buf.getvalue().encode("utf-8")

    def download_name(self, rid: str) -> str:
        info = self._info(self._folder(rid))
        safe = re.sub(r'[\\/:*?"<>|\r\n]+', "_", info.get("ad") or rid).strip() or rid
        return safe
