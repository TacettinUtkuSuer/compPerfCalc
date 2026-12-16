"""Tahmini nokta, tıkanma payı ve pompaj/tıkanma alarm mantığı."""
import pytest

from vcsmon import mapdata
from vcsmon.alarms import Alarms, raw_level
from vcsmon.config import ConfigStore, validate_patch
from vcsmon.estimator import Config, FastEstimator, Sample, map_estimate

GOOD = (1, 20, 2, 4, 71.48, 32000)


def test_valid_point_has_no_estimate():
    r = FastEstimator(Config(), 1000).update(Sample(*GOOD, 0), 0)
    assert r["Current"]
    assert r["Est_Mode"] == "" and r["Est_Mdot_Corr_1"] is None


def test_not_superheated_gives_saturated_estimate():
    v = list(GOOD)
    v[1] = -60.0          # emiş doymanın çok altında
    f = FastEstimator(Config(), 1000)
    r = f.update(Sample(*v, 0), 0)
    assert not r["Current"] and "NOT_SUPERHEATED" in r["Reason"]
    assert r["Est_Mode"] in ("SAT", "MAP")
    assert r["Est_Mdot_Corr_1"] > 0 and r["Est_PR_TT_1"] > 1
    assert "tahmin" in r["Est_Note"]


def test_map_estimate_left_of_surge_is_clamped():
    est, notes = map_estimate(Sample(1, 20, 3.0, 6, 110, 32000, 0))
    assert est is not None
    assert est["Est_Mdot_Corr_1"] > 0
    assert any("pompaj" in n for n in notes)


def test_choke_margin_sign():
    lines = mapdata.choke_lines()[1]
    m, pr = lines[len(lines) // 2]
    s = mapdata.surge_status(1, m * 0.5, 1.5, 32000)
    assert s["choke_pct"] > 0
    assert mapdata.choke_margin(1, 10.0, 32000) < 0


@pytest.mark.parametrize("s,lvl", [
    ({"zone": "surge", "choke_pct": 50}, -2),
    ({"zone": "check", "choke_pct": 50}, -1),
    ({"zone": "safe", "choke_pct": 3}, 1),
    ({"zone": "safe", "choke_pct": -1}, 2),
    ({"zone": "safe", "choke_pct": 30}, 0),
    (None, None),
])
def test_raw_level(s, lvl):
    assert raw_level(s, 5.0) == lvl


def test_alarm_delay_clear_and_hold():
    ev = []
    a = Alarms(lambda k, t: ev.append((k, t)))
    cfg = {"delay_s": 1.0, "choke_warn_pct": 5.0}
    surge = {1: ({"zone": "surge", "margin_pct": -5, "choke_pct": 40}, False, 0), 2: None}
    ok = {1: ({"zone": "safe", "margin_pct": 20, "choke_pct": 40}, False, 0), 2: None}
    a.update(0.0, surge, cfg)
    assert a.levels()[1] == 0                 # gecikme dolmadı
    a.update(1.1, surge, cfg)
    assert a.levels()[1] == -2 and ev[-1][0] == "error"
    a.update(2.0, ok, cfg)
    a.update(4.0, ok, cfg)
    assert a.levels()[1] == -2                # 3 sn dolmadan kalkmaz
    a.update(5.1, ok, cfg)
    assert a.levels()[1] == 0 and "kalktı" in ev[-1][1]
    a.update(6.0, surge, cfg)
    a.update(7.1, surge, cfg)
    assert a.levels()[1] == -2
    a.update(10.0, {1: None, 2: None}, cfg)   # nokta yok: tutulur
    assert a.levels()[1] == -2
    a.update(12.5, {1: None, 2: None}, cfg)   # 5 sn'den uzun: bilinmiyor
    assert a.levels()[1] == 0 and a.state()["1"]["unknown"]


def test_estimated_point_tag():
    ev = []
    a = Alarms(lambda k, t: ev.append(t))
    p = {1: ({"zone": "surge", "choke_pct": 40}, True, 0), 2: None}
    a.update(0, p, {"delay_s": 0})
    assert "tahmini nokta" in ev[-1]


def test_alarm_config_defaults_and_validation(tmp_path):
    c = ConfigStore(tmp_path / "c.json").snapshot()
    assert c["alarm"]["choke_warn_pct"] == 5.0
    assert c["outputs"]["Alarm_1"]["enabled"] is False
    with pytest.raises(ValueError):
        validate_patch({"alarm": {"choke_warn_pct": 80}})
