"""Kademe kontrol hatları (pompaj/kontrol/güvenli) dosyası ve bölge hesabı."""
import pytest

from vcsmon.mapdata import control_lines, maps, parse_lines, surge_status


def test_lines_loaded():
    cl = control_lines()
    for st in (1, 2):
        for k in ("surge", "check", "safe"):
            pts = cl[st][k]
            assert len(pts) >= 3
            assert all(b[0] > a[0] for a, b in zip(pts, pts[1:]))
    m = maps()
    assert m["1"]["lines"] and m["1"]["surge"] and m["2"]["check"] and m["2"]["safe"]


def test_parse_rejects_garbage():
    with pytest.raises(ValueError):
        parse_lines("nothing here")


def test_surge_status_readme_point():
    s1 = surge_status(1, 0.40348450, 2.00823998)
    s2 = surge_status(2, 0.25, 2.00823998)
    assert s1["zone"] in ("safe", "caution", "check", "surge") and s1["margin_pct"] is not None
    assert s2["zone"] is not None
    # pompaj hattının üstünde bir nokta pompaj bölgesindedir
    surge = control_lines()[1]["surge"]
    x, y = surge[len(surge) // 2]
    assert surge_status(1, x, y * 1.05)["zone"] == "surge"
    assert surge_status(1, x, y * 1.05)["margin_pct"] < 0
    assert surge_status(1, None, 2.0) is None
