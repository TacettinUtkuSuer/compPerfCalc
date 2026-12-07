"""Simülasyon modunda motor + web API uçtan uca."""
import json
import socket
import time
import urllib.error
import urllib.request

import pytest

from vcsmon.app import Runtime
from vcsmon.config import INVALID_REGION, ConfigStore
from vcsmon.engine import Engine


def _free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


@pytest.fixture(scope="module")
def rt(tmp_path_factory):
    store = ConfigStore(tmp_path_factory.mktemp("d") / "config.json")
    r = Runtime(port=_free_port(), sim=True, store=store)
    r.start()
    base = f"http://127.0.0.1:{r.port}"
    for _ in range(50):
        try:
            urllib.request.urlopen(base + "/api/info", timeout=1)
            break
        except OSError:
            time.sleep(0.1)
    yield r, base
    r.stop()


class Client:
    def __init__(self, base):
        self.base = base
        self.cookie = None

    def req(self, path, body=None, header=True):
        data = None if body is None else json.dumps(body).encode()
        rq = urllib.request.Request(self.base + path, data=data, method="POST" if body is not None else "GET")
        rq.add_header("Content-Type", "application/json")
        if header:
            rq.add_header("X-VCS", "1")
        if self.cookie:
            rq.add_header("Cookie", self.cookie)
        try:
            with urllib.request.urlopen(rq, timeout=5) as r:
                c = r.headers.get("Set-Cookie")
                if c:
                    self.cookie = c.split(";")[0]
                return r.status, json.loads(r.read())
        except urllib.error.HTTPError as e:
            return e.code, json.loads(e.read())


def test_web_flow(rt):
    r, base = rt
    c = Client(base)
    assert c.req("/api/asv", {"asv": 0}, header=False)[0] == 403  # CSRF başlığı
    assert c.req("/api/session")[0] == 404  # parola/oturum yok
    assert c.req("/api/asv", {"asv": 0}) == (200, {"asv": 0})
    assert r.store.get("asv") == 0
    assert c.req("/api/write", {"enabled": True})[1]["enabled"] is True
    assert c.req("/api/config", {"cycle": {"min_interval_ms": 0}})[0] == 400
    assert c.req("/api/config", {"cycle": {"min_interval_ms": 10}})[0] == 200
    time.sleep(2.5)
    st, s = c.req("/api/state")
    assert s["quality"] == "valid", s["result"]
    assert s["result"]["Solve_Mode"] in ("TRACK", "FULL")
    written = r.engine.source.written
    assert written["GVL_VCS.Comp_Stage1_Map_Region"] == 0
    assert isinstance(written["GVL_VCS.Comp_Stage1_Map_mDot"], float)
    assert len(written) == 15
    # test düğmesi
    st, t = c.req("/api/test", {})
    assert t["ok"] is True and "GVL_VCS.Scope_RPM" in t["values"]
    # parola yok: başka bir istemci de doğrudan değiştirebilir
    assert Client(base).req("/api/write", {"enabled": False}) [1]["enabled"] is False
    # pompaj bölgesi yayınlanıyor
    assert s["surge"]["1"]["zone"] in ("safe", "caution", "check", "surge", None)
    # statik dosyalar ve harita
    with urllib.request.urlopen(base + "/") as h:
        assert b"VCS Monitor" in h.read()
    # grafik düzeni sunucuda saklanır
    lay = {"cols": 1, "window_s": 600, "items": [{"title": "Verim", "keys": ["Eta_1", "Eta_2"], "y": "zero"}]}
    assert c.req("/api/charts", {"charts": lay}, header=False)[0] == 403
    st2, d2 = c.req("/api/charts", {"charts": lay})
    assert st2 == 200 and d2["charts"]["cols"] == 1 and r.store.get("charts")["items"][0]["keys"] == ["Eta_1", "Eta_2"]
    assert c.req("/api/charts", {"charts": {"items": []}})[0] == 400
    assert c.req("/api/config")[1]["config"]["charts"]["window_s"] == 600
    assert c.req("/api/charts", {"charts": None})[1]["charts"] is None
    h = c.req("/api/history")[1]
    assert "Margin_1" in h["fields"] and len(h["rows"][-1]) == len(h["fields"])
    mp = c.req("/api/map")[1]
    assert mp["1"]["lines"] and mp["1"]["surge"] and mp["2"]["safe"]
    with pytest.raises(urllib.error.HTTPError):
        urllib.request.urlopen(base + "/static/../config.py")


def test_sse_stream(rt):
    _, base = rt
    with urllib.request.urlopen(base + "/api/stream", timeout=5) as r:
        assert r.headers["Content-Type"].startswith("text/event-stream")
        for _ in range(10):
            line = r.readline()
            if line.startswith(b"data: "):
                assert json.loads(line[6:])["version"]
                break
        else:
            pytest.fail("SSE verisi gelmedi")


def test_invalid_result_writes_region_99():
    cfg = ConfigStore.__new__(ConfigStore)
    from vcsmon.config import DEFAULTS
    vals = Engine._output_values(DEFAULTS, {"Current": False, "Mdot_Corr_1": 0.4, "Region_1": 0})
    assert vals == {"GVL_VCS.Comp_Stage1_Map_Region": INVALID_REGION, "GVL_VCS.Comp_Stage2_Map_Region": INVALID_REGION}
    assert Engine._output_values(DEFAULTS, None)["GVL_VCS.Comp_Stage2_Map_Region"] == INVALID_REGION
    del cfg
