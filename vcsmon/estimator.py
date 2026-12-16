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

import copy
from dataclasses import replace
from math import isfinite, sqrt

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


SAT_MARGIN_K = 0.5   # kızgın olmayan ölçümde kabul edilen kızgınlık (yalnızca tahmini nokta)
EST_BASE = ("Mdot_Corr", "PR_TT", "Mdot_Real", "RPM_Corr", "Eta")
EST_KEYS = tuple(f"Est_{k}_{i}" for i in (1, 2) for k in EST_BASE)


def _fin(v):
    return float(v) if isinstance(v, (int, float)) and isfinite(v) else None


def _left_end(stage: int, nc: float) -> float:
    """Düzeltilmiş devirde hız eğrisinin sol (pompaj tarafı) ucu [kg/s]."""
    i, j, a, _ = core._bracket(stage, nc, 1.0)
    rows = core._MAPS[stage][1]
    return core._blend(rows[i].left, rows[j].left, a)


def map_estimate(x: Sample):
    """Yalnızca haritadan kaba nokta: statik PR ve ölçülen emiş sıcaklığı.

    Kademe 2 giriş sıcaklığı, kademe 1'in harita verimiyle sıkıştırmasından bulunur.
    PR hız eğrisinin çok üstündeyse (pompaj tarafı) harita debisi sıfırın altına düşer:
    nokta bu durumda eğrinin sol ucunda, ölçülen PR ile gösterilir.
    Dönüş: (alanlar, notlar) ya da hiçbir kademe çıkmazsa (None, notlar).
    """
    out, notes = {}, []
    try:
        p, px, pd = (v * 1e5 for v in (x.P_suc_barA, x.P_cross_barA, x.P_dis_barA))
        t = x.T_suc_C + 273.15
        if not (p > 0 and t > 0 and x.RPM > 0):
            return None, notes
    except (TypeError, ValueError):
        return None, notes

    def stage(i, p_in, t_in, pr):
        f = sqrt(288.15 / t_in)
        nc = x.RPM * f
        mc, _reg = core.maps.flow(i, nc, pr)
        if not (isfinite(mc) and mc > 0):
            mc = _left_end(i, nc)
            notes.append(f"K{i} debisi haritadan bulunamadı (PR {pr:.3f} hız eğrisinin üstünde, pompaj tarafı); "
                         "nokta eğrinin sol ucunda")
        eta, _ = core.maps.efficiency(i, nc, mc)
        out.update({f"Est_Mdot_Corr_{i}": mc, f"Est_PR_TT_{i}": pr, f"Est_RPM_Corr_{i}": nc, f"Est_Eta_{i}": eta,
                    f"Est_Mdot_Real_{i}": mc * (p_in / 101325.0) * f})
        return eta

    t2 = None
    try:
        pr1 = px / p
        if pr1 > 1:
            eta = stage(1, p, t, pr1)
            if 0 < eta <= 1:
                h1, s1, _ = core.fluid.tp(p, t)
                h1s, _ = core.ideal.h_is(px, s1)
                t2 = core.fluid.ph(px, h1 + (h1s - h1) / eta)
    except core.ERR:
        pass
    try:
        pr2 = pd / px
        if pr2 > 1 and t2:
            stage(2, px, t2, pr2)
    except core.ERR:
        pass
    return ({k: _fin(v) for k, v in out.items()} or None), notes


class FastEstimator:
    """Tek kompresör için kalıcı tahminci. ``update`` her yeni örnekte çağrılır."""

    def __init__(self, config: Config | None = None, full_search_ms: float = 1000.0):
        self.model = core.Estimator(config or Config())
        self._probe: FastEstimator | None = None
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
        r = self._solve(x, now_ms)
        for k in EST_KEYS:
            r[k] = None
        r["Est_Mode"] = r["Est_Note"] = ""
        if not r["Current"]:
            self._estimate(r, x, now_ms)
        return r

    # ------------------------------------------------------------ tahmini nokta
    def _estimate(self, r: dict, x: Sample, now_ms: float):
        """Hesap geçersizken haritada gösterilecek tahmini nokta (PLC'ye yazılmaz).

        * Emiş/basma kızgın buhar değilse: sıcaklık doyma + SAT_MARGIN_K kabul edilip
          ayrı bir tahminciyle tam hesap yapılır (sonuç yalnızca gösterim içindir).
        * Diğer hatalarda (çözüm bulunamadı, süre aşımı…) yalnızca haritadan kaba tahmin:
          statik basınç oranı + ölçülen emiş sıcaklığıyla düzeltilmiş devir.
        * Basınç sırası bozuk, PR ≤ 1, devir yok ya da sensör değeri geçersizse ilgili
          kademe için nokta çizilemez.
        """
        code = str(r.get("Reason") or "").split(":")[0].strip()
        if code in ("SENSOR_OR_ASV", "STOPPED", "PRESSURE_RANGE") or x.RPM <= 0:
            return
        xs, notes = x, []
        try:
            p, pd = x.P_suc_barA * 1e5, x.P_dis_barA * 1e5
            ts, td = core.fluid.tsat(p) - 273.15, core.fluid.tsat(pd) - 273.15
        except core.ERR:
            return
        if code == "NOT_SUPERHEATED":
            t_suc, t_dis = x.T_suc_C, x.T_dis_C
            if t_suc <= ts:
                notes.append(f"emiş {ts - t_suc:.1f} K doymanın altında (ölçülen {t_suc:.1f} °C, doyma {ts:.1f} °C)")
                t_suc = ts + SAT_MARGIN_K
            if t_dis <= td:
                notes.append(f"basma {td - t_dis:.1f} K doymanın altında (ölçülen {t_dis:.1f} °C, doyma {td:.1f} °C)")
                t_dis = td + SAT_MARGIN_K
            xs = replace(x, T_suc_C=t_suc, T_dis_C=t_dis)
            if self._probe is None:
                self._probe = FastEstimator(copy.copy(self.cfg), self.full_search_ms)
            try:
                pr = self._probe._solve(xs, now_ms)
            except core.ERR:
                pr = None
            if pr is not None and pr.get("Current"):
                for i in (1, 2):
                    for k in EST_BASE:
                        r[f"Est_{k}_{i}"] = _fin(pr.get(f"{k}_{i}"))
                r["Est_Mode"] = "SAT"
                r["Est_Note"] = ("; ".join(notes) + " — doymuş buhar kabulüyle tahmini nokta").replace(".", ",")
                return
        got, more = map_estimate(xs)
        notes += more
        if got:
            r.update(got)
            r["Est_Mode"] = "MAP"
            why = "; ".join(notes) + " — " if notes else ""
            r["Est_Note"] = (why + "haritadan kaba tahmin (statik basınç oranı)").replace(".", ",")
        elif notes:
            r["Est_Note"] = "; ".join(notes).replace(".", ",")

    def _solve(self, x: Sample, now_ms: float) -> dict:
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
