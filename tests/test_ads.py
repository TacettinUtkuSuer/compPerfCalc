"""Gerçek ADS protokolü: pyads test sunucusuna karşı okuma/yazma (Linux)."""
import struct
import sys
import time

import pytest

if sys.platform == "win32":
    pytest.skip("pyads test sunucusu Linux'ta çalıştırılır", allow_module_level=True)
pyads = pytest.importorskip("pyads")
from pyads import constants  # noqa: E402
from pyads.testserver import AdsTestServer, AdvancedHandler, PLCVariable  # noqa: E402

from vcsmon.config import DEFAULTS, ConfigStore  # noqa: E402
from vcsmon.engine import Engine  # noqa: E402

INPUT_VALUES = {"GVL_VCS.Scope_RPM": 32000.0, "GVL_VCS.Comp_P_Suction": 1.0, "GVL_VCS.Comp_T_Suction": 20.0,
                "GVL_VCS.Comp_P_Cross": 2.0, "GVL_VCS.Comp_P_Dis": 4.0, "GVL_VCS.Comp_T_Dis": 71.48}


@pytest.fixture(scope="module")
def server():
    h = AdvancedHandler()
    for n, v in INPUT_VALUES.items():
        h.add_variable(PLCVariable(n, struct.pack("<d", v), constants.ADST_REAL64, "LREAL"))
    for k, o in DEFAULTS["outputs"].items():
        if "Region" in k:
            h.add_variable(PLCVariable(o["name"], struct.pack("<i", 5), constants.ADST_INT32, "DINT"))
        else:
            h.add_variable(PLCVariable(o["name"], struct.pack("<d", 0), constants.ADST_REAL64, "LREAL"))
    srv = AdsTestServer(handler=h, ip_address="127.0.0.1", port=48898, logging=False)
    srv.start()
    time.sleep(0.5)
    pyads.open_port()
    pyads.set_local_address("127.0.0.1.1.2")
    yield h
    srv.stop()


def _val(h, name, fmt):
    return struct.unpack(fmt, h.get_variable_by_name(name).value)[0]


def test_engine_over_ads(server, tmp_path):
    store = ConfigStore(tmp_path / "c.json")
    store.update({"connection": {"mode": "ads", "ams_net_id": "127.0.0.1.1.1", "ams_port": 851, "ip": "127.0.0.1"},
                  "asv": 0, "write_enabled": True})
    e = Engine(store)
    e.start()
    try:
        deadline = time.time() + 15
        while time.time() < deadline and e.n_writes < 20:
            time.sleep(0.2)
    finally:
        e.stop()
    assert e.n_writes >= 20, list(e.events)
    assert _val(server, "GVL_VCS.Comp_Stage1_Map_mDot", "<d") == pytest.approx(0.40348450, abs=1e-7)
    assert _val(server, "GVL_VCS.Comp_Stage2_Map_PR", "<d") == pytest.approx(2.00823998, abs=1e-7)
    assert _val(server, "GVL_VCS.Comp_Stage1_Map_Region", "<i") == 0
    s = e.stats()
    assert s["read"]["p50"] < 20 and s["errors"] == 0


def test_simads_writes_to_plc(server, tmp_path):
    """Simülasyon → PLC: girdiler sentetik, sonuçlar ADS ile yazılır."""
    for k, o in DEFAULTS["outputs"].items():
        server.get_variable_by_name(o["name"]).value = struct.pack("<i" if "Region" in k else "<d", 7 if "Region" in k else 0)
    store = ConfigStore(tmp_path / "c.json")
    store.update({"connection": {"mode": "simads", "ams_net_id": "127.0.0.1.1.1", "ams_port": 851, "ip": "127.0.0.1"},
                  "asv": 0, "write_enabled": True})
    e = Engine(store)
    e.start()
    try:
        deadline = time.time() + 15
        while time.time() < deadline and e.n_writes < 20:
            time.sleep(0.2)
    finally:
        e.stop()
    assert e.n_writes >= 20, list(e.events)
    m = _val(server, "GVL_VCS.Comp_Stage1_Map_mDot", "<d")
    assert 0.2 < m < 0.6
    assert _val(server, "GVL_VCS.Comp_Stage1_Map_Region", "<i") in (0, -1, 1, -2, -3)
    # girdiler PLC'den okunmadı: sunucudaki RPM değeri sabit 32000 kaldı
    assert _val(server, "GVL_VCS.Scope_RPM", "<d") == 32000.0
