"""Harita görünüm ayarları (eksen sınırları) doğrulama ve saklama."""
import pytest

from vcsmon.config import validate_maps


def test_validate_maps():
    assert validate_maps(None) is None
    v = validate_maps({"1": {"mode": "fixed", "xmin": 0.2, "xmax": 0.6, "ymin": 1.5, "ymax": 2.5}, "2": {"mode": "focus"}})
    assert v["1"] == {"mode": "fixed", "xmin": 0.2, "xmax": 0.6, "ymin": 1.5, "ymax": 2.5}
    assert v["2"] == {"mode": "focus"}
    assert validate_maps({})["1"] == {"mode": "full"}
    # fixed dışındaki modlarda sınırlar saklanmaz
    assert validate_maps({"1": {"mode": "full", "xmin": 1}})["1"] == {"mode": "full"}
    for bad in ({"1": {"mode": "zoom"}},
                {"1": {"mode": "fixed", "xmin": 0.6, "xmax": 0.2, "ymin": 1, "ymax": 2}},
                {"1": {"mode": "fixed", "xmin": -0.1, "xmax": 0.2, "ymin": 1, "ymax": 2}},
                {"1": {"mode": "fixed", "xmin": 0.1, "xmax": 0.2, "ymin": 3, "ymax": 2}},
                {"1": {"mode": "fixed", "xmin": 0.1, "xmax": 0.2}}):
        with pytest.raises((ValueError, TypeError)):
            validate_maps(bad)


def test_maps_endpoint(tmp_path):
    import json
    import socket
    import time
    import urllib.request
    from vcsmon.app import Runtime
    from vcsmon.config import ConfigStore

    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    rt = Runtime(port=port, sim=True, store=ConfigStore(tmp_path / "c.json"))
    rt.start()
    try:
        base = f"http://127.0.0.1:{port}"
        for _ in range(50):
            try:
                urllib.request.urlopen(base + "/api/info", timeout=1)
                break
            except OSError:
                time.sleep(0.1)

        def post(body):
            rq = urllib.request.Request(base + "/api/maps", data=json.dumps(body).encode(), method="POST",
                                        headers={"Content-Type": "application/json", "X-VCS": "1"})
            try:
                with urllib.request.urlopen(rq, timeout=5) as r:
                    return r.status, json.loads(r.read())
            except urllib.error.HTTPError as e:
                return e.code, json.loads(e.read())

        st, d = post({"maps": {"1": {"mode": "fixed", "xmin": 0.2, "xmax": 0.6, "ymin": 1.5, "ymax": 2.5}}})
        assert st == 200 and d["maps"]["1"]["xmax"] == 0.6 and d["maps"]["2"] == {"mode": "full"}
        # fixed → focus: eski sınırlar kalmamalı (birleştirme değil, değiştirme)
        st, d = post({"maps": {"1": {"mode": "focus"}, "2": {"mode": "full"}}})
        assert d["maps"]["1"] == {"mode": "focus"} and rt.store.get("maps")["1"] == {"mode": "focus"}
        assert post({"maps": {"1": {"mode": "fixed", "xmin": 1, "xmax": 0, "ymin": 1, "ymax": 2}}})[0] == 400
        assert post({"maps": None})[1]["maps"] is None
    finally:
        rt.stop()
