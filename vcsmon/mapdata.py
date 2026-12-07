"""Arayüzde çizilecek kompresör haritası hız eğrileri (gömülü tablolardan)."""
from __future__ import annotations

from functools import lru_cache

from . import vcs_core as core


@lru_cache(maxsize=1)
def maps() -> dict:
    out = {}
    for stage in (1, 2):
        speeds, rows, _eff, _local = core._MAPS[stage]
        lines = []
        for n, row in zip(speeds, rows):
            span = row.right - row.left
            pts = [[round(row.left + x * span, 6), round(y, 6)] for x, y in zip(row.x, row.y)]
            lines.append({"rpm": n, "points": pts})
        # pompaj (surge) hattı: her hız eğrisinin en sol noktası
        surge = [ln["points"][0] for ln in lines]
        choke = [ln["points"][-1] for ln in lines]
        out[str(stage)] = {"lines": lines, "surge": surge, "choke": choke}
    return out
