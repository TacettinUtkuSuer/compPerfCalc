"""Pompaj (surge) ve tıkanma (choke) uyarı / alarmları.

Seviye (kademe başına, PLC'ye DINT olarak da yazılabilir):

    -2 pompaj alarmı   : nokta pompaj hattının üstünde (ya da hattın solunda)
    -1 pompaj uyarısı  : nokta kontrol hattını aştı
     0 normal
    +1 tıkanma uyarısı : noktanın devrindeki harita sağ ucuna debi payı < choke_warn_pct
    +2 tıkanma alarmı  : nokta harita sağ ucunu aştı (hesaptaki "bölge +1")

İşaret, harita bölgesiyle aynı yöndedir (− sol/pompaj, + sağ/tıkanma).

Titreşimi önlemek için seviye yükselmesi ``delay_s`` boyunca sürmelidir; düşmesi
``CLEAR_S`` boyunca sürmelidir. Geçerli nokta yoksa tahmini nokta kullanılır; hiç nokta
yoksa seviye ``HOLD_S`` saniye korunur, sonra 0'a iner ("bilinmiyor" olarak işaretlenir).
Alarmlar yalnızca bildirimdir; hiçbir vana ya da güvenlik kararı vermez.
"""
from __future__ import annotations

CLEAR_S = 3.0
HOLD_S = 5.0
LEVEL_TEXT = {-2: "POMPAJ ALARMI", -1: "Pompaj uyarısı", 0: "Normal", 1: "Tıkanma uyarısı", 2: "TIKANMA ALARMI"}
LEVEL_LOWER = {-2: "pompaj alarmı", -1: "pompaj uyarısı", 0: "normal", 1: "tıkanma uyarısı", 2: "tıkanma alarmı"}


def raw_level(s: dict | None, choke_warn_pct: float):
    """Anlık seviye (gecikmesiz). s: mapdata.surge_status çıktısı."""
    if not s:
        return None
    ck = s.get("choke_pct")
    if s.get("zone") == "surge":
        return -2
    if ck is not None and ck < 0:
        return 2
    if s.get("zone") == "check":
        return -1
    if ck is not None and ck < choke_warn_pct:
        return 1
    return 0


def _worse(a: int, b: int) -> bool:
    """a, b'den daha kötü mü (daha yüksek mutlak seviye ya da yön değişimi)."""
    return abs(a) > abs(b) or (a != 0 and b != 0 and (a > 0) != (b > 0))


def _fmt(v, d=1):
    return f"{v:.{d}f}".replace(".", ",") if v is not None else "—"


class _Stage:
    def __init__(self):
        self.level = 0
        self.since = None
        self.esc = None      # daha kötü seviyenin başladığı an
        self.clr = None      # daha iyi seviyenin başladığı an
        self.seen = None     # son nokta zamanı
        self.unknown = True
        self.est = False
        self.status = None


class Alarms:
    def __init__(self, event=None):
        self._event = event or (lambda level, text: None)
        self.st = {1: _Stage(), 2: _Stage()}

    def reset(self):
        self.st = {1: _Stage(), 2: _Stage()}

    def update(self, now: float, points: dict, cfg: dict):
        """points: {kademe: (surge_status sözlüğü, tahmini mi, asv) ya da None}."""
        delay = float(cfg.get("delay_s", 1.0))
        warn = float(cfg.get("choke_warn_pct", 5.0))
        for i in (1, 2):
            a = self.st[i]
            p = points.get(i)
            raw = raw_level(p[0], warn) if p else None
            if raw is None:
                a.esc = a.clr = None
                if a.seen is not None and now - a.seen < HOLD_S:
                    continue
                if not a.unknown:
                    a.unknown = True
                    a.status = None
                    if a.level:
                        self._event("warn", f"Kademe {i}: {LEVEL_TEXT[a.level]} durumu bilinmiyor — "
                                            f"{HOLD_S:.0f} sn'dir haritada nokta yok")
                    a.level, a.since = 0, now
                continue
            a.seen, a.unknown, a.status, a.est = now, False, p[0], bool(p[1])
            if raw == a.level:
                a.esc = a.clr = None
                continue
            if _worse(raw, a.level):
                a.clr = None
                if a.esc is None:
                    a.esc = now
                if now - a.esc >= delay:
                    self._set(i, a, raw, now, p)
            else:
                a.esc = None
                if a.clr is None:
                    a.clr = now
                if now - a.clr >= CLEAR_S:
                    self._set(i, a, raw, now, p)

    def _set(self, i, a: _Stage, lvl: int, now: float, p):
        old = a.level
        a.level, a.since, a.esc, a.clr = lvl, now, None, None
        s, est, asv = p
        tag = " (tahmini nokta)" if est else " (ASV açık — eğilim)" if asv else ""
        if lvl == 0:
            self._event("info", f"Kademe {i}: {LEVEL_LOWER[old]} kalktı{tag}")
            return
        if lvl < 0:
            why = "pompaj hattı aşıldı" if lvl == -2 else "kontrol hattı aşıldı"
            extra = f", pompaja PR payı {_fmt(s.get('margin_pct'))} %" if s.get("margin_pct") is not None else ""
        else:
            why = "tıkanma hattı aşıldı" if lvl == 2 else "tıkanma hattına yaklaşıldı"
            extra = f", tıkanmaya debi payı {_fmt(s.get('choke_pct'))} %"
        self._event("error" if abs(lvl) == 2 else "warn", f"Kademe {i}: {LEVEL_TEXT[lvl]} — {why}{extra}{tag}")

    def levels(self) -> dict:
        return {i: self.st[i].level for i in (1, 2)}

    def state(self) -> dict:
        out = {}
        for i in (1, 2):
            a = self.st[i]
            out[str(i)] = {"level": a.level, "text": LEVEL_TEXT[a.level], "since": int(a.since * 1000) if a.since else None,
                           "unknown": a.unknown, "est": a.est,
                           "pending": a.esc is not None}
        return out
