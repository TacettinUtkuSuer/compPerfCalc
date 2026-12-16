"""Kompresör haritası çizim verisi ve pompaj (surge) hatları.

Hız eğrileri hesapta kullanılan gömülü tablolardan gelir. Pompaj, kontrol ve
güvenli hatlar ``vcsmon/data/Stage1_and_2_Lines.txt`` dosyasından okunur
(x: düzeltilmiş debi [kg/s], y: PR_TT). Bu hatlar yalnızca gösterim ve pompaj
payı hesabı içindir; harita hesabını (VCS) değiştirmez.
"""
from __future__ import annotations

import re
from bisect import bisect_left
from functools import lru_cache
from pathlib import Path

from . import vcs_core as core

LINES_FILE = Path(__file__).resolve().parent / "data" / "Stage1_and_2_Lines.txt"
LINE_KINDS = ("surge", "check", "safe")


def parse_lines(text: str) -> dict:
    """'StageN Surge/Check/Safe Line:' başlıklı, sekme ayrılmış iki sütunlu bloklar."""
    out: dict = {1: {}, 2: {}}
    cur = None
    for raw in text.splitlines():
        line = raw.strip()
        if not line or set(line) <= {"-"}:
            continue
        m = re.match(r"stage\s*([12])\s+(surge|check|safe)\s+line\s*:?\s*$", line, re.I)
        if m:
            cur = out[int(m.group(1))].setdefault(m.group(2).lower(), [])
            continue
        if cur is None:
            raise ValueError(f"Başlıksız satır: {raw!r}")
        x, y = (float(v.replace(",", ".")) for v in line.split())
        cur.append([x, y])
    for stage in (1, 2):
        for kind in LINE_KINDS:
            pts = out[stage].get(kind)
            if not pts or len(pts) < 2:
                raise ValueError(f"Stage{stage} {kind} hattı eksik")
            if any(b[0] <= a[0] for a, b in zip(pts, pts[1:])):
                raise ValueError(f"Stage{stage} {kind} hattında debi artan sırada değil")
    return out


@lru_cache(maxsize=1)
def control_lines() -> dict:
    return parse_lines(LINES_FILE.read_text(encoding="utf-8-sig"))


def _interp(pts, x):
    xs = [p[0] for p in pts]
    if not xs[0] <= x <= xs[-1]:
        return None
    j = min(max(bisect_left(xs, x), 1), len(xs) - 1)
    (x0, y0), (x1, y1) = pts[j - 1], pts[j]
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


@lru_cache(maxsize=1)
def choke_lines() -> dict:
    """Tıkanma (choke) hattı: harita hız eğrilerinin sağ uçları (devir sırasıyla).

    Hesap da bu uçların sağını "bölge +1 (tıkanma tarafı)" sayar.
    """
    out = {}
    for stage in (1, 2):
        _speeds, rows, _eff, _local = core._MAPS[stage]
        out[stage] = [[round(r.right, 6), round(r.y[-1], 6)] for r in rows]
    return out


def choke_margin(stage: int, mdot_corr, rpm_corr):
    """Noktanın düzeltilmiş devrinde tıkanma ucuna debi payı [%]: (m_uç - m) / m_uç * 100.

    Negatif = hat aşılmış. Devir harita aralığı dışındaysa en yakın hız eğrisi kullanılır.
    """
    if mdot_corr is None or rpm_corr is None:
        return None
    try:
        i, j, a, _ = core._bracket(stage, float(rpm_corr), 1.0)
        rows = core._MAPS[stage][1]
        mr = core._blend(rows[i].right, rows[j].right, a)
    except (ValueError, ArithmeticError, TypeError):
        return None
    return round((mr - mdot_corr) / mr * 100.0, 2) if mr > 0 else None


def surge_status(stage: int, mdot_corr, pr, rpm_corr=None):
    """Çalışma noktasının hatlara göre durumu.

    zone: safe (güvenli hattın altı) / caution (güvenli-kontrol arası) /
          check (kontrol-pompaj arası) / surge (pompaj hattının üstü) / None (hat aralığı dışı)
    margin_pct: aynı debide pompaj hattına PR payı, (PR_pompaj - PR) / PR * 100
    choke_pct: aynı PR'de tıkanma hattına debi payı (negatif = aşıldı)
    """
    if mdot_corr is None or pr is None:
        return None
    ck = choke_margin(stage, mdot_corr, rpm_corr)
    L = control_lines()[stage]
    ps, pc, pf = (_interp(L[k], mdot_corr) for k in ("surge", "check", "safe"))
    if ps is None or pc is None or pf is None:
        # pompaj hattı aralığının solunda kalan nokta (çok düşük debi) pompaj tarafındadır
        if ps is None and mdot_corr < L["surge"][0][0]:
            return {"zone": "surge", "margin_pct": None, "choke_pct": ck}
        return {"zone": None, "margin_pct": None, "choke_pct": ck}
    zone = "surge" if pr > ps else "check" if pr > pc else "caution" if pr > pf else "safe"
    return {"zone": zone, "margin_pct": round((ps - pr) / pr * 100.0, 2), "choke_pct": ck}


@lru_cache(maxsize=1)
def maps() -> dict:
    out = {}
    cl = control_lines()
    for stage in (1, 2):
        speeds, rows, _eff, _local = core._MAPS[stage]
        lines = []
        for n, row in zip(speeds, rows):
            span = row.right - row.left
            pts = [[round(row.left + x * span, 6), round(y, 6)] for x, y in zip(row.x, row.y)]
            lines.append({"rpm": n, "points": pts})
        out[str(stage)] = {"lines": lines, **{k: cl[stage][k] for k in LINE_KINDS}, "choke": choke_lines()[stage]}
    return out
