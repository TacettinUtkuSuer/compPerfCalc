"""Genişletilmiş R1233zd(E) tablosu: aralık, orijinal ile eşlik, aralık dışı mesajı."""
import importlib.util
import math
import sys
from pathlib import Path

import pytest

from vcsmon import vcs_core as core

ROOT = Path(__file__).resolve().parents[1]


def _original():
    spec = importlib.util.spec_from_file_location("vcs_orig_gas", ROOT / "anaKod" / "VCS.py")
    m = importlib.util.module_from_spec(spec)
    sys.modules["vcs_orig_gas"] = m
    spec.loader.exec_module(m)
    return m


def test_range_extended():
    assert core.P_MIN < 0.051e5 and core.P_MAX > 29.6e5
    assert len(core._P) == 290


def test_original_rows_unchanged():
    o = _original()
    i0 = core._P.index(o._P[0])
    assert core._P[i0:i0 + len(o._P)] == o._P
    assert core._ROWS[i0:i0 + len(o._P)] == o._ROWS
    assert core._SF[i0:i0 + len(o._P)] == o._SF
    for p in (0.4e5, 1e5, 3.3e5, 11e5):
        assert core.tsat(p) == pytest.approx(o.tsat(p), rel=1e-12)
        t = core.tsat(p) + 12
        assert core.tp(p, t) == pytest.approx(o.tp(p, t), rel=1e-12)


def test_low_pressure_now_solves():
    e = core.Estimator()
    r = e.update(core.Sample(0.30, 5.0, 0.6, 1.2, 60.0, 30000, 0), now_ms=1000)
    assert not r["Reason"].startswith("PRESSURE_RANGE")
    assert math.isfinite(r["Mdot_Corr_1"]) and r["Mdot_Corr_1"] > 0


def test_out_of_range_message():
    e = core.Estimator()
    r = e.update(core.Sample(0.0, 20.0, 2.0, 4.0, 71.0, 32000, 0), now_ms=1000)
    assert r["Status"] == "INITIALIZING" and r["Region_1"] == 99
    assert r["Reason"].startswith("PRESSURE_RANGE: Emiş basıncı 0 barA")
    r = core.Estimator().update(core.Sample(1.0, 20.0, 2.0, 45.0, 71.0, 32000, 0), now_ms=1000)
    assert "Basma basıncı 45 barA" in r["Reason"] and "0,05–29,7" in r["Reason"]
