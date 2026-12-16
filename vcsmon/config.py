"""Kalıcı ayarlar (JSON). Windows'ta %ProgramData%\\VCS Monitor\\config.json."""
from __future__ import annotations

import copy
import math
import json
import os
import sys
import tempfile
import threading
from pathlib import Path

DEFAULT_PORT = 8990
SERVICE_NAME = "VCSMonitor"
DISPLAY_NAME = "VCS Monitor"

# (VCS alanı, etiket, birim)
INPUTS = [
    ("RPM", "Mil devri", "rpm"),
    ("P_suc_barA", "Emiş basıncı", "barA"),
    ("T_suc_C", "Emiş sıcaklığı", "°C"),
    ("P_cross_barA", "Ara basınç", "barA"),
    ("P_dis_barA", "Basma basıncı", "barA"),
    ("T_dis_C", "Basma sıcaklığı", "°C"),
]

# (VCS alanı, etiket, birim, grup)  grup: main / aux
OUTPUTS = [
    ("Mdot_Corr_1", "Kademe 1 harita debisi", "kg/s", "main"),
    ("Mdot_Corr_2", "Kademe 2 harita debisi", "kg/s", "main"),
    ("PR_TT_1", "Kademe 1 basınç oranı", "-", "main"),
    ("PR_TT_2", "Kademe 2 basınç oranı", "-", "main"),
    ("Mdot_Real_1", "Kademe 1 gerçek debi", "kg/s", "main"),
    ("Mdot_Real_2", "Kademe 2 gerçek debi", "kg/s", "main"),
    ("RPM_Corr_1", "Kademe 1 düzeltilmiş devir", "rpm", "aux"),
    ("RPM_Corr_2", "Kademe 2 düzeltilmiş devir", "rpm", "aux"),
    ("Region_1", "Kademe 1 harita bölgesi", "DINT", "aux"),
    ("Region_2", "Kademe 2 harita bölgesi", "DINT", "aux"),
    ("Eta_1", "Kademe 1 verim", "0-1", "aux"),
    ("Eta_2", "Kademe 2 verim", "0-1", "aux"),
    ("Mdot_Bearing", "Yatak debisi", "kg/s", "aux"),
    ("T_dis_pred_C", "Tahmini basma sıcaklığı", "°C", "aux"),
    ("Delta_T_dis_K", "Basma sıcaklığı hatası", "K", "aux"),
    ("Alarm_1", "Kademe 1 alarm", "DINT", "alarm"),
    ("Alarm_2", "Kademe 2 alarm", "DINT", "alarm"),
]
INT_OUTPUTS = {"Region_1", "Region_2", "Alarm_1", "Alarm_2"}
INVALID_REGION = 99

# ADS sembol adlarında TwinCAT proje adı (PLC1.) yer almaz.
_DEFAULT_IN = {
    "RPM": "GVL_VCS.Scope_RPM",
    "P_suc_barA": "GVL_VCS.Comp_P_Suction",
    "T_suc_C": "GVL_VCS.Comp_T_Suction",
    "P_cross_barA": "GVL_VCS.Comp_P_Cross",
    "P_dis_barA": "GVL_VCS.Comp_P_Dis",
    "T_dis_C": "GVL_VCS.Comp_T_Dis",
}
_DEFAULT_OUT = {
    "Mdot_Corr_1": "GVL_VCS.Comp_Stage1_Map_mDot",
    "Mdot_Corr_2": "GVL_VCS.Comp_Stage2_Map_mDot",
    "PR_TT_1": "GVL_VCS.Comp_Stage1_Map_PR",
    "PR_TT_2": "GVL_VCS.Comp_Stage2_Map_PR",
    "Mdot_Real_1": "GVL_VCS.Comp_Stage1_Real_mDot",
    "Mdot_Real_2": "GVL_VCS.Comp_Stage2_Real_mDot",
    "RPM_Corr_1": "GVL_VCS.Comp_Stage1_Corrected_Speed",
    "RPM_Corr_2": "GVL_VCS.Comp_Stage2_Corrected_Speed",
    "Region_1": "GVL_VCS.Comp_Stage1_Map_Region",
    "Region_2": "GVL_VCS.Comp_Stage2_Map_Region",
    "Eta_1": "GVL_VCS.Comp_Stage1_Efficiency",
    "Eta_2": "GVL_VCS.Comp_Stage2_Efficiency",
    "Mdot_Bearing": "GVL_VCS.Comp_Bearing_mDot",
    "T_dis_pred_C": "GVL_VCS.Comp_T_Dis_Predicted",
    "Delta_T_dis_K": "GVL_VCS.Comp_T_Dis_Error",
    "Alarm_1": "GVL_VCS.Comp_Stage1_Alarm",
    "Alarm_2": "GVL_VCS.Comp_Stage2_Alarm",
}

DEFAULTS = {
    "web_port": DEFAULT_PORT,
    "web_bind": "0.0.0.0",
    "connection": {"mode": "ads", "ams_net_id": "169.254.108.133.1.1", "ams_port": 852, "ip": ""},
    "inputs": dict(_DEFAULT_IN),
    # alarm çıktıları varsayılan kapalı: PLC'de değişken yoksa yazma hata verir
    "outputs": {k: {"name": v, "enabled": not k.startswith("Alarm_")} for k, v in _DEFAULT_OUT.items()},
    "asv": 1,                       # güvenli taraf: teyitsiz
    "write_enabled": False,
    "write_when_asv": True,
    "cycle": {
        "min_interval_ms": 20,      # en hızlı çevrim aralığı
        "budget_ms": 80,            # tek çözüm için yumuşak süre sınırı
        "full_search_ms": 1000,     # takip modunda tam arama aralığı
        "filter": 1,                # 1 = süzgeç yok, 3/5 = medyan
        "frozen_s": 10,             # girdiler bu kadar süre hiç değişmezse uyarı
    },
    "ui": {"push_hz": 10},
    "charts": None,  # Grafikler sayfası düzeni (None = varsayılan düzen)
    "maps": None,  # harita görünümü: {"1": {"mode": "full|focus|fixed", xmin, xmax, ymin, ymax}, "2": ...}
    "recording": {"rate_hz": 10, "dir": ""},
    "alarm": {"choke_warn_pct": 5.0, "delay_s": 1.0},  # tıkanma uyarı payı [%], alarm gecikmesi [s]  # kayıt hızı (0 = her çevrim) ve klasörü ("" = veri klasörü\\kayitlar)
    "update_check": True,
}

LIMITS = {
    "min_interval_ms": (1, 10000),
    "budget_ms": (5, 5000),
    "full_search_ms": (100, 60000),
    "filter": (1, 9),
    "frozen_s": (1, 3600),
    "push_hz": (1, 30),
}


def data_dir() -> Path:
    env = os.environ.get("VCSMON_DATA")
    if env:
        p = Path(env)
    elif sys.platform == "win32":
        p = Path(os.environ.get("PROGRAMDATA", r"C:\ProgramData")) / DISPLAY_NAME
    else:
        p = Path.home() / ".vcsmonitor"
    p.mkdir(parents=True, exist_ok=True)
    return p


def _merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        if k in out and isinstance(out[k], dict) and isinstance(v, dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


class ConfigStore:
    """İş parçacığı güvenli ayar deposu. Her değişiklik diske atomik yazılır."""

    def __init__(self, path: Path | None = None):
        self.path = Path(path) if path else data_dir() / "config.json"
        self._lock = threading.RLock()
        self._data = self._load()
        self.version = 0  # her değişiklikte artar

    def _load(self) -> dict:
        try:
            raw = json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            raw = {}
        data = _merge(DEFAULTS, raw if isinstance(raw, dict) else {})
        # bilinmeyen çıktıları at, eksikleri ekle
        data["outputs"] = {k: _merge(DEFAULTS["outputs"][k], data["outputs"].get(k, {}))
                           for k in DEFAULTS["outputs"]}
        data["inputs"] = {k: str(data["inputs"].get(k, DEFAULTS["inputs"][k])) for k in DEFAULTS["inputs"]}
        data.pop("password_hash", None)  # eski sürümlerden kalan parola artık kullanılmıyor
        return data

    def snapshot(self) -> dict:
        with self._lock:
            return copy.deepcopy(self._data)

    def get(self, key, default=None):
        with self._lock:
            return copy.deepcopy(self._data.get(key, default))

    def update(self, patch: dict) -> dict:
        with self._lock:
            self._data = _merge(self._data, patch)
            self.version += 1
            self.save()
            return copy.deepcopy(self._data)

    def save(self):
        with self._lock:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            fd, tmp = tempfile.mkstemp(dir=self.path.parent, prefix=".cfg", suffix=".tmp")
            try:
                with os.fdopen(fd, "w", encoding="utf-8") as f:
                    json.dump(self._data, f, ensure_ascii=False, indent=2)
                os.replace(tmp, self.path)
            finally:
                try:
                    os.unlink(tmp)
                except OSError:
                    pass


def validate_patch(patch: dict) -> dict:
    """Web'den gelen ayar değişikliğini doğrular, temiz bir patch döndürür."""
    out: dict = {}
    if "connection" in patch:
        c = patch["connection"]
        conn = {}
        if "mode" in c:
            if c["mode"] not in ("ads", "sim", "simads"):
                raise ValueError("Bağlantı tipi ads, sim veya simads olmalı")
            conn["mode"] = c["mode"]
        if "ams_net_id" in c:
            parts = str(c["ams_net_id"]).strip().split(".")
            if len(parts) != 6 or not all(p.isdigit() and 0 <= int(p) <= 255 for p in parts):
                raise ValueError("AMS NetID 6 parçalı olmalı (ör. 5.12.34.56.1.1)")
            conn["ams_net_id"] = ".".join(str(int(p)) for p in parts)
        if "ams_port" in c:
            port = int(c["ams_port"])
            if not 1 <= port <= 65535:
                raise ValueError("ADS portu 1-65535 olmalı")
            conn["ams_port"] = port
        if "ip" in c:
            ip = str(c["ip"]).strip()
            parts = ip.split(".")
            if ip and (len(parts) != 4 or not all(p.isdigit() and 0 <= int(p) <= 255 for p in parts)):
                raise ValueError("IP adresi geçersiz")
            conn["ip"] = ip
        out["connection"] = conn
    if "inputs" in patch:
        ins = {}
        for k, v in patch["inputs"].items():
            if k not in DEFAULTS["inputs"]:
                raise ValueError(f"Bilinmeyen girdi: {k}")
            v = str(v).strip()
            if not v:
                raise ValueError(f"{k} için değişken adı boş olamaz")
            ins[k] = v
        out["inputs"] = ins
    if "outputs" in patch:
        outs = {}
        for k, v in patch["outputs"].items():
            if k not in DEFAULTS["outputs"]:
                raise ValueError(f"Bilinmeyen çıktı: {k}")
            item = {}
            if "name" in v:
                item["name"] = str(v["name"]).strip()
            if "enabled" in v:
                item["enabled"] = bool(v["enabled"])
            if item.get("enabled", True) and "name" in item and not item["name"]:
                raise ValueError(f"{k} için değişken adı boş olamaz")
            outs[k] = item
        out["outputs"] = outs
    if "cycle" in patch:
        cyc = {}
        for k, v in patch["cycle"].items():
            if k not in LIMITS:
                raise ValueError(f"Bilinmeyen ayar: {k}")
            lo, hi = LIMITS[k]
            v = int(v)
            if not lo <= v <= hi:
                raise ValueError(f"{k} {lo}-{hi} arasında olmalı")
            if k == "filter" and v % 2 == 0:
                raise ValueError("Medyan süzgeç penceresi tek sayı olmalı")
            cyc[k] = v
        out["cycle"] = cyc
    if "ui" in patch and "push_hz" in patch["ui"]:
        v = int(patch["ui"]["push_hz"])
        lo, hi = LIMITS["push_hz"]
        if not lo <= v <= hi:
            raise ValueError(f"Ekran yenileme {lo}-{hi} Hz olmalı")
        out["ui"] = {"push_hz": v}
    if "alarm" in patch:
        al = {}
        for k, (lo, hi, name) in {"choke_warn_pct": (0.0, 50.0, "Tıkanma uyarı payı"),
                                   "delay_s": (0.0, 30.0, "Alarm gecikmesi")}.items():
            if k in patch["alarm"]:
                v = float(patch["alarm"][k])
                if not (math.isfinite(v) and lo <= v <= hi):
                    raise ValueError(f"{name} {lo:g}–{hi:g} arasında olmalı")
                al[k] = v
        out["alarm"] = al
    if "recording" in patch:
        r = patch["recording"]
        rec = {}
        if "rate_hz" in r:
            v = int(r["rate_hz"])
            if v not in (0, 1, 2, 5, 10, 20):
                raise ValueError("Kayıt hızı 0 (her çevrim), 1, 2, 5, 10 veya 20 Hz olmalı")
            rec["rate_hz"] = v
        if "dir" in r:
            d = str(r["dir"] or "").strip()
            if d and not os.path.isabs(d):
                raise ValueError("Kayıt klasörü tam yol olmalı (ör. D:\\Kayitlar) veya boş bırakılmalı")
            if d:
                try:
                    Path(d).mkdir(parents=True, exist_ok=True)
                except OSError as e:
                    raise ValueError(f"Kayıt klasörü oluşturulamadı: {e}") from None
            rec["dir"] = d
        out["recording"] = rec
    for key in ("write_when_asv", "update_check"):
        if key in patch:
            out[key] = bool(patch[key])
    return out


# ---------------------------------------------------------------- grafik düzeni
CHART_FIELDS = {"RPM", "P_suc_barA", "T_suc_C", "P_cross_barA", "P_dis_barA", "T_dis_C",
                "Mdot_Corr_1", "Mdot_Corr_2", "PR_TT_1", "PR_TT_2", "Mdot_Real_1", "Mdot_Real_2",
                "Eta_1", "Eta_2", "Delta_T_dis_K", "RPM_Corr_1", "RPM_Corr_2", "Mdot_Bearing",
                "T_dis_pred_C", "Margin_1", "Margin_2", "solve_ms"}
CHART_MAX, SERIES_MAX = 16, 6


def validate_charts(body):
    """Grafikler sayfası düzenini doğrula. None → varsayılana dön."""
    if body is None:
        return None
    if not isinstance(body, dict):
        raise ValueError("Geçersiz grafik düzeni")
    cols = int(body.get("cols", 2))
    if not 1 <= cols <= 4:
        raise ValueError("Sütun sayısı 1-4 olmalı")
    win = int(body.get("window_s", 60))
    if win not in (60, 300, 600):
        raise ValueError("Zaman penceresi 60, 300 veya 600 sn olmalı")
    items = body.get("items")
    if not isinstance(items, list) or not 1 <= len(items) <= CHART_MAX:
        raise ValueError(f"1-{CHART_MAX} grafik olmalı")
    out = []
    for it in items:
        if not isinstance(it, dict):
            raise ValueError("Geçersiz grafik")
        keys = it.get("keys")
        if not isinstance(keys, list) or not 1 <= len(keys) <= SERIES_MAX:
            raise ValueError(f"Her grafikte 1-{SERIES_MAX} seri olmalı")
        if any(k not in CHART_FIELDS for k in keys) or len(set(keys)) != len(keys):
            raise ValueError("Bilinmeyen veya tekrarlanan seri")
        y = it.get("y", "auto")
        if y not in ("auto", "zero", "fixed"):
            raise ValueError("Y ekseni auto, zero veya fixed olmalı")
        c = {"title": str(it.get("title") or "")[:60], "keys": [str(k) for k in keys], "y": y,
             "span": max(1, min(4, int(it.get("span", 1)))), "rows": max(1, min(3, int(it.get("rows", 1))))}
        if y == "fixed":
            lo, hi = float(it.get("ymin")), float(it.get("ymax"))
            if not (math.isfinite(lo) and math.isfinite(hi) and lo < hi):
                raise ValueError("Sabit eksende alt sınır üst sınırdan küçük olmalı")
            c["ymin"], c["ymax"] = lo, hi
        out.append(c)
    return {"cols": cols, "window_s": win, "items": out}


# ---------------------------------------------------------------- harita görünümü
def validate_maps(body):
    """Harita görünüm ayarlarını doğrula. None → varsayılan (tam harita)."""
    if body is None:
        return None
    if not isinstance(body, dict):
        raise ValueError("Geçersiz harita ayarı")
    out = {}
    for st in ("1", "2"):
        it = body.get(st) or {"mode": "full"}
        mode = it.get("mode", "full")
        if mode not in ("full", "focus", "fixed"):
            raise ValueError("Görünüm full, focus veya fixed olmalı")
        c = {"mode": mode}
        if mode == "fixed":
            xmin, xmax, ymin, ymax = (float(it.get(k)) for k in ("xmin", "xmax", "ymin", "ymax"))
            if not all(math.isfinite(v) for v in (xmin, xmax, ymin, ymax)):
                raise ValueError("Sınırlar sayı olmalı")
            if not (0 <= xmin < xmax):
                raise ValueError(f"Kademe {st}: debi alt sınırı 0 veya üstü ve üst sınırdan küçük olmalı")
            if not (0 <= ymin < ymax):
                raise ValueError(f"Kademe {st}: PR alt sınırı 0 veya üstü ve üst sınırdan küçük olmalı")
            c.update(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax)
        out[st] = c
    return out
