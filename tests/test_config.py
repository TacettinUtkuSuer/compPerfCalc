import pytest

from vcsmon.config import ConfigStore, validate_patch


def test_defaults_and_persist(tmp_path):
    s = ConfigStore(tmp_path / "c.json")
    assert s.get("web_port") == 8990
    assert s.get("asv") == 1 and s.get("write_enabled") is False
    assert s.get("connection")["ams_port"] == 852
    s.update({"asv": 0, "cycle": {"min_interval_ms": 15}})
    s2 = ConfigStore(tmp_path / "c.json")
    assert s2.get("asv") == 0 and s2.get("cycle")["min_interval_ms"] == 15
    assert s2.get("cycle")["budget_ms"] == 80  # birleşim korunur


@pytest.mark.parametrize("patch", [
    {"connection": {"ams_net_id": "1.2.3.4.1"}},
    {"connection": {"ams_port": 0}},
    {"connection": {"ip": "300.1.1.1"}},
    {"connection": {"mode": "x"}},
    {"inputs": {"RPM": " "}},
    {"inputs": {"BAD": "a"}},
    {"cycle": {"min_interval_ms": 0}},
    {"cycle": {"filter": 4}},
    {"outputs": {"Eta_1": {"name": "", "enabled": True}}},
])
def test_invalid_patches(patch):
    with pytest.raises(ValueError):
        validate_patch(patch)


def test_valid_patch_normalizes():
    p = validate_patch({"connection": {"ams_net_id": " 5.1.2.3.1.1 ", "ams_port": "851", "ip": ""},
                        "outputs": {"Eta_1": {"enabled": False, "name": ""}}, "write_when_asv": 0})
    assert p["connection"] == {"ams_net_id": "5.1.2.3.1.1", "ams_port": 851, "ip": ""}
    assert p["outputs"]["Eta_1"]["enabled"] is False
    assert p["write_when_asv"] is False


def test_validate_charts():
    import pytest
    from vcsmon.config import CHART_FIELDS, validate_charts
    from vcsmon.engine import HIST_FIELDS
    assert CHART_FIELDS <= set(HIST_FIELDS)
    assert validate_charts(None) is None
    ok = validate_charts({"cols": 3, "window_s": 300, "items": [
        {"title": "x" * 99, "keys": ["Eta_1", "Margin_2"], "y": "fixed", "ymin": 0, "ymax": 100, "span": 9, "rows": 2}]})
    assert ok["cols"] == 3 and ok["items"][0]["span"] == 4 and len(ok["items"][0]["title"]) == 60
    for bad in ({"cols": 5, "items": [{"keys": ["RPM"]}]}, {"items": []}, {"items": [{"keys": ["yok"]}]},
                {"items": [{"keys": ["RPM", "RPM"]}]}, {"items": [{"keys": ["RPM"], "y": "fixed", "ymin": 2, "ymax": 1}]},
                {"window_s": 61, "items": [{"keys": ["RPM"]}]}, {"items": [{"keys": list(CHART_FIELDS)[:7]}]}):
        with pytest.raises(ValueError):
            validate_charts(bad)
