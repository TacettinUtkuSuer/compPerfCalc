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
