"""Takip modlu hızlı tahminci.

Orijinal Estimator her çevrimde tüm olası kökleri çok başlangıçlı Newton ile arar
(~340 fonksiyon çağrısı). Burada son tam arama tek ve temiz bir kök bulduysa,
sonraki çevrimler yalnızca o kökten başlayan tek bir Newton çözümüyle ilerler
(~10-20 çağrı). Şu durumlarda her zaman tam arama yapılır:

* son tam aramanın üzerinden ``full_search_ms`` geçtiyse,
* girdiler son tam aramadaki değerlerden belirgin uzaklaştıysa,
* son tam arama birden fazla kök, zaman aşımı ya da geçersiz sonuç verdiyse,
* ASV = 1 ise (bu yol zaten ucuzdur),
* takip çözümü yakınsamaz ya da tutarsız çıkarsa (durum geri alınır, tam arama yapılır).

Tek kök durumunda takip ve tam arama aynı Newton köküne yakınsadığından
sonuçlar sayısal tolerans içinde aynıdır (tests/test_estimator.py).
"""
from __future__ import annotations

from . import vcs_core as core

Sample = core.Sample
Config = core.Config
MAIN = core.MAIN

# Tam aramayı tetikleyen girdi değişimi eşikleri
_REL_P = 0.03      # basınçlarda bağıl değişim
_ABS_T = 3.0       # sıcaklıklarda K
_REL_N = 0.03      # devirde bağıl değişim


def _far(a: Sample, b: Sample) -> bool:
    for k in ("P_suc_barA", "P_cross_barA", "P_dis_barA"):
        if abs(getattr(a, k) - getattr(b, k)) > _REL_P * abs(getattr(b, k)):
            return True
    for k in ("T_suc_C", "T_dis_C"):
        if abs(getattr(a, k) - getattr(b, k)) > _ABS_T:
            return True
    return abs(a.RPM - b.RPM) > _REL_N * abs(b.RPM) or a.ASV != b.ASV


class FastEstimator:
    """Tek kompresör için kalıcı tahminci. ``update`` her yeni örnekte çağrılır."""

    def __init__(self, config: Config | None = None, full_search_ms: float = 1000.0):
        self.model = core.Estimator(config or Config())
        self.full_search_ms = float(full_search_ms)
        self._full_ms = None
        self._full_x = None
        self._trackable = False
        self.full_count = 0
        self.track_count = 0
        self.fallback_count = 0

    @property
    def cfg(self) -> Config:
        return self.model.cfg

    def _snapshot(self):
        snap = dict(self.model.__dict__)
        snap["history"] = list(self.model.history)
        return snap

    def _restore(self, snap):
        self.model.__dict__.clear()
        self.model.__dict__.update(snap)

    def can_track(self, x: Sample, now: float) -> bool:
        m = self.model
        return (self._trackable and not x.ASV and m.last_root is not None
                and m.last_ms is not None and 0 <= now - m.last_ms <= m.cfg.max_seed_age_ms
                and self._full_ms is not None and 0 <= now - self._full_ms < self.full_search_ms
                and not _far(x, self._full_x))

    def update(self, x: Sample, now_ms: float) -> dict:
        if self.can_track(x, now_ms):
            snap = self._snapshot()
            try:
                r = self.model.update(x, now_ms, track=self.model.last_root)
            except core.ERR:
                r = None
            if (r is not None and r["Current"] and r["Root_Count"] == 1
                    and r["In_Map_Roots"] + r["Outside_Map_Roots"] == 1
                    and "TIME_BUDGET" not in r["Status"]
                    and "SEARCH_INCOMPLETE" not in r["Status"]):
                r["Solve_Mode"] = "TRACK"
                self.track_count += 1
                return r
            self._restore(snap)
            self.fallback_count += 1
        r = self.model.update(x, now_ms)
        r["Solve_Mode"] = "ASV" if x.ASV else "FULL"  # ASV=1 yolu kök araması yapmaz, ucuzdur
        self.full_count += 1
        self._full_ms = now_ms
        self._full_x = x
        self._trackable = bool(
            r["Current"] and not x.ASV and r["Root_Count"] == 1
            and r["In_Map_Roots"] + r["Outside_Map_Roots"] == 1
            and "TIME_BUDGET" not in r["Status"] and "SEARCH_INCOMPLETE" not in r["Status"])
        return r

    def force_full(self):
        self._trackable = False
