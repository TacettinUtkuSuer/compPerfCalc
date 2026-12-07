"""R1233zd(E) buhar tablosunu genişletir ve vcsmon/vcs_core.py içine gömer.

Orijinal tablo (anaKod/VCS.py) 0,35–12 barA aralığında, log-eşit aralıklı 161 basınç
düğümü × doyma sıcaklığından T_MAX=450 K'e 81 sıcaklık noktası içerir ve CoolProp ile
üretilmiştir (CoolProp 8.1 ile ~1e-12 bağıl farkla aynı).

Bu araç:
  * orijinal 161 satırı DEĞİŞTİRMEDEN korur (eski aralıkta sonuçlar birebir aynı kalır),
  * aynı log adımıyla aşağıya ve yukarıya yeni düğümler ekler (CoolProp ile),
  * gas.csv ve sat_liquid_entropy.csv girdilerini vcs_core.py'de yeniden yazar.

Yalnızca geliştirme sırasında çalıştırılır; çalışma anında CoolProp gerekmez.
    pip install CoolProp
    python tools/make_gas_table.py
"""
from __future__ import annotations

import base64
import math
import re
import sys
import zlib
from pathlib import Path

import CoolProp.CoolProp as CP

ROOT = Path(__file__).resolve().parents[1]
CORE = ROOT / "vcsmon" / "vcs_core.py"
FLUID = "R1233zd(E)"
P0, P1, N0 = 35000.0, 1200000.0, 160          # orijinal ızgara: P0..P1, 160 adım
P_LOW, P_HIGH = 5000.0, 3000000.0              # yeni hedef aralık (0,05–30 barA)
T_MAX, NX = 450.0, 80
LOG_STEP = math.log(P1 / P0) / N0


def node(i: int) -> float:
    return P0 * math.exp(LOG_STEP * i)


def fmt(v: float) -> str:
    return "%.15g" % v


def gas_rows(p: float) -> list[str]:
    ts = CP.PropsSI("T", "P", p, "Q", 1, FLUID)
    out = []
    for j in range(NX + 1):
        x = j / NX
        t = ts + x * (T_MAX - ts)
        if j == 0:
            h, s, d = (CP.PropsSI(k, "P", p, "Q", 1, FLUID) for k in ("H", "S", "D"))
        else:
            h, s, d = (CP.PropsSI(k, "P", p, "T", t, FLUID) for k in ("H", "S", "D"))
        out.append(",".join((fmt(p), fmt(ts), repr(x) if j else "0", fmt(h), fmt(s), fmt(d / p))))
    return out


def sf_row(p: float) -> str:
    return f"{fmt(p)},{fmt(CP.PropsSI('S', 'P', p, 'Q', 0, FLUID))}"


def embed(name: str, text: str) -> str:
    b = base64.b64encode(zlib.compress(text.encode("utf-8"), 9)).decode()
    lines = [b[i:i + 108] for i in range(0, len(b), 108)]
    return f"    '{name}': (\n" + "\n".join(f"        b'{ln}'" for ln in lines) + "\n    ),\n"


def main() -> int:
    sys.path.insert(0, str(ROOT))
    from vcsmon import vcs_core as core  # mevcut (gömülü) tablo

    old_gas = core._vcs_data("gas.csv").splitlines()
    old_sf = core._vcs_data("sat_liquid_entropy.csv").splitlines()
    head_g, body_g = old_gas[0], old_gas[1:]
    head_s, body_s = old_sf[0], old_sf[1:]
    old_p = [float(r.split(",")[0]) for r in body_s]
    if len(old_p) != N0 + 1 or any(abs(p - node(i)) / p > 1e-12 for i, p in enumerate(old_p)):
        # zaten genişletilmiş olabilir: orijinal düğümleri bul
        i0 = next(i for i, p in enumerate(old_p) if abs(p - P0) < 1e-6)
        i1 = next(i for i, p in enumerate(old_p) if abs(p - P1) < 1e-3)
        body_s = body_s[i0:i1 + 1]
        body_g = [r for r in body_g if P0 - 1e-6 <= float(r.split(",")[0]) <= P1 + 1e-3]
    assert len(body_s) == N0 + 1 and len(body_g) == (N0 + 1) * (NX + 1)

    lo = -math.floor(math.log(P0 / P_LOW) / LOG_STEP)
    hi = N0 + math.floor(math.log(P_HIGH / P1) / LOG_STEP)
    below = [node(i) for i in range(lo, 0)]
    above = [node(i) for i in range(N0 + 1, hi + 1)]

    gas = [head_g]
    sf = [head_s]
    for p in below:
        gas += gas_rows(p); sf.append(sf_row(p))
    gas += body_g; sf += body_s
    for p in above:
        gas += gas_rows(p); sf.append(sf_row(p))
    n_p = len(sf) - 1

    # tutarlılık: eski aralıkta CoolProp ile yeniden hesaplanan değerler gömülü tabloya eşit mi
    worst = 0.0
    for r in body_g[:: 97]:
        p, _, x, h, s, z = map(float, r.split(","))
        g = gas_rows(p)[round(x * NX)].split(",")
        worst = max(worst, abs(float(g[3]) - h) / h, abs(float(g[4]) - s) / s, abs(float(g[5]) - z) / z)
    print(f"Orijinal tablo ile CoolProp {CP.get_global_param_string('version')} en büyük bağıl fark: {worst:.2e}")

    src = CORE.read_text(encoding="utf-8")
    for name, text in (("gas.csv", "\n".join(gas) + "\n"), ("sat_liquid_entropy.csv", "\n".join(sf) + "\n")):
        pat = re.compile(r"    '" + re.escape(name) + r"': \(\n(?:        b'[^']*'\n)+    \),\n")
        src, n = pat.subn(lambda _m, t=text, nm=name: embed(nm, t), src)
        assert n == 1, name
    src = re.sub(r"if len\(rows\) != \d+ or", f"if len(rows) != {n_p} or", src)
    CORE.write_text(src, encoding="utf-8")
    print(f"{n_p} basınç düğümü: {below[0] / 1e5 if below else P0 / 1e5:.4f} – {(above[-1] if above else P1) / 1e5:.3f} barA")
    return 0


if __name__ == "__main__":
    sys.exit(main())
