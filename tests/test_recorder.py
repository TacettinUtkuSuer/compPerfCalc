"""Kayıt: başlat/durdur, notlar, ad, okunabilir CSV, parçalama, oynatma verisi, indirme, silme."""
import csv
import io
import json
import socket
import time
import urllib.error
import urllib.request
import zipfile

import pytest

from vcsmon import recorder as recmod
from vcsmon.app import Runtime
from vcsmon.config import ConfigStore
from vcsmon.recorder import HEADER, REC_FIELDS, Recorder


def _free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def _req(base, path, body=None):
    data = None if body is None else json.dumps(body).encode()
    rq = urllib.request.Request(base + path, data=data, method="POST" if body is not None else "GET")
    rq.add_header("Content-Type", "application/json")
    rq.add_header("X-VCS", "1")
    try:
        with urllib.request.urlopen(rq, timeout=10) as r:
            raw = r.read()
            if r.headers.get("Content-Type", "").startswith("application/json"):
                return r.status, json.loads(raw)
            return r.status, (raw, dict(r.headers))
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


@pytest.fixture()
def rt(tmp_path):
    store = ConfigStore(tmp_path / "config.json")
    store.update({"recording": {"rate_hz": 0}})
    r = Runtime(port=_free_port(), sim=True, store=store)
    r.start()
    base = f"http://127.0.0.1:{r.port}"
    for _ in range(50):
        try:
            urllib.request.urlopen(base + "/api/info", timeout=1)
            break
        except OSError:
            time.sleep(0.1)
    yield r, base, tmp_path
    r.stop()


def test_record_flow(rt):
    r, base, tmp = rt
    time.sleep(1.0)  # simülasyon ısınsın
    code, st = _req(base, "/api/rec/start", {})
    assert code == 200 and st["active"]
    rid = st["id"]
    assert _req(base, "/api/rec/start", {})[0] == 400          # ikinci kez başlatılamaz
    time.sleep(1.5)
    # not: yazmaya 300 ms önce başlanmış
    code, d = _req(base, "/api/rec/note", {"id": rid, "text": "vana açıldı", "ago_ms": 300})
    assert code == 200 and d["notes"][0]["text"] == "vana açıldı"
    assert 0.5 < d["notes"][0]["el"] < 2.5
    assert _req(base, "/api/rec/rename", {"id": rid, "name": "Deneme 1"})[1]["name"] == "Deneme 1"
    # yayınlanan durumda kayıt bilgisi
    time.sleep(0.3)
    st = r.engine.state["rec"]
    assert st["active"] and st["name"] == "Deneme 1" and st["rows"] > 10
    assert _req(base, "/api/rec/delete", {"ids": [rid]})[0] == 400  # süren kayıt silinemez
    time.sleep(0.5)
    code, d = _req(base, "/api/rec/stop", {})
    assert code == 200 and d["stopped"]["name"] == "Deneme 1"
    assert not r.engine.recorder.status()["active"]

    folder = tmp / "kayitlar" / rid
    # elle okunabilir CSV: Türkçe başlıklar, nokta ondalık
    with open(folder / "veri.csv", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f))
    assert rows[0] == HEADER and "Emiş basıncı [barA]" in rows[0]
    assert len(rows) > 30
    i_p = rows[0].index("Emiş basıncı [barA]")
    assert float(rows[5][i_p]) > 0
    assert rows[5][2] in ("geçerli", "uyarı", "eğilim (ASV açık)", "geçersiz")
    info = json.loads((folder / "bilgi.json").read_text(encoding="utf-8"))
    assert info["ad"] == "Deneme 1" and info["end_ms"] and info["satır"] == len(rows) - 1
    notes = (folder / "notlar.csv").read_text(encoding="utf-8-sig").splitlines()
    assert notes[0] == "No,Zaman,Süre [s],Not" and "vana açıldı" in notes[1]

    # liste
    code, lst = _req(base, "/api/rec")
    it = lst["items"][0]
    assert it["id"] == rid and it["notes"] == 1 and it["bytes"] > 1000 and not it["active"]
    assert lst["total_bytes"] >= it["bytes"]

    # oynatma verisi: tamamı ve yakınlaştırılmış
    code, d = _req(base, f"/api/rec/{rid}/data?n=50")
    assert d["fields"] == REC_FIELDS and 0 < len(d["rows"]) <= 120
    el = REC_FIELDS.index("el")
    assert d["rows"][0][el] <= d["rows"][-1][el]
    code, d2 = _req(base, f"/api/rec/{rid}/data?t0=0.5&t1=1.0&n=5000")
    assert d2["step"] == 1 and all(0.5 <= x[el] <= 1.0 for x in d2["rows"]) and d2["rows"]
    tq = REC_FIELDS.index("t")
    assert d2["rows"][0][tq] == info["start_ms"] + round(d2["rows"][0][el] * 1000)

    # not düzenle / sil (kayıt bittikten sonra)
    _req(base, "/api/rec/note", {"id": rid, "text": "sonradan", "el": 0.2})
    code, d = _req(base, "/api/rec/note", {"id": rid, "no": 1, "text": "vana %50 açıldı"})
    assert [n["text"] for n in d["notes"]] == ["sonradan", "vana %50 açıldı"]
    code, d = _req(base, "/api/rec/note", {"id": rid, "no": 2, "delete": True})
    assert [n["text"] for n in d["notes"]] == ["vana %50 açıldı"]

    # ZIP
    code, (raw, hdr) = _req(base, f"/api/rec/{rid}/zip")
    assert code == 200 and "attachment" in hdr["Content-Disposition"]
    z = zipfile.ZipFile(io.BytesIO(raw))
    assert sorted(n.split("/")[1] for n in z.namelist()) == ["bilgi.json", "notlar.csv", "veri.csv"]
    assert z.read(f"{rid}/veri.csv") == (folder / "veri.csv").read_bytes()
    # Excel (TR)
    code, (raw, hdr) = _req(base, f"/api/rec/{rid}/excel.csv")
    txt = raw.decode("utf-8")
    assert txt.startswith("﻿Zaman;Süre [s];Durum")
    line = txt.splitlines()[5].split(";")
    assert "," in line[1] and "." not in line[i_p]

    # silme
    assert _req(base, "/api/rec/delete", {"ids": [rid]})[0] == 200
    assert not folder.exists()
    assert _req(base, "/api/rec")[1]["items"] == []


def test_offer_never_blocks_and_rotates(tmp_path, monkeypatch):
    monkeypatch.setattr(recmod, "PART_MAX", 20000)
    store = ConfigStore(tmp_path / "config.json")
    store.update({"recording": {"rate_hz": 0}})
    rec = Recorder(store)
    rec.start("parça testi")
    res = {"Current": True, "Mdot_Corr_1": 0.5, "PR_TT_1": 1.8, "Eta_1": 0.71, "Region_1": 0,
           "Status": "OK", "Reason": "", "Solve_ms": 0.4}
    ins = {"RPM": 30000, "P_suc_barA": 1.0, "T_suc_C": 20, "P_cross_barA": 2, "P_dis_barA": 4, "T_dis_C": 80}
    t0 = time.time()
    for k in range(3000):
        rec.offer(t0 + k * 0.001, 0, "valid", ins, res)
    assert time.time() - t0 < 1.0
    rec.offer(t0 + 3.1, 0, "offline", None, None, "Bağlantı yok")
    info = rec.stop()
    folder = tmp_path / "kayitlar" / info["id"]
    parts = sorted(p.name for p in folder.glob("veri*.csv"))
    assert len(parts) >= 2 and parts[0] == "veri.csv" and parts[1] == "veri_002.csv"
    total = 0
    for p in folder.glob("veri*.csv"):
        lines = p.read_text(encoding="utf-8").splitlines()
        assert lines[0].split(",")[0] == "Zaman"
        total += len(lines) - 1
    assert total + info["dropped"] == 3001
    last = (folder / parts[-1]).read_text(encoding="utf-8").splitlines()[-1]
    assert "bağlantı yok" in last and last.endswith("Bağlantı yok")
    d = rec.data(info["id"], n=100)
    assert len(d["rows"]) <= 200
    eta = REC_FIELDS.index("Eta_1")
    assert abs(d["rows"][0][eta] - 0.71) < 1e-9
    d = rec.data(info["id"], 1.0, 1.05, n=1000)
    assert d["step"] == 1 and len(d["rows"]) >= 40


def test_interrupted_recording_is_recovered(tmp_path):
    store = ConfigStore(tmp_path / "config.json")
    rec = Recorder(store)
    rec.start("kesinti")
    rid = rec.active.id
    rec.offer(time.time(), 0, "offline", None, None, "x")
    time.sleep(1.3)
    # programın çöktüğünü taklit et: bitiş yazılmadan yeni Recorder
    rec.active.stopping.set()
    rec.active.thread.join(3)
    info_path = tmp_path / "kayitlar" / rid / "bilgi.json"
    info = json.loads(info_path.read_text(encoding="utf-8"))
    info["end_ms"] = None
    info_path.write_text(json.dumps(info), encoding="utf-8")
    rec2 = Recorder(store)
    e = rec2.list()["items"][0]
    assert e["partial"] and e["end_ms"]
