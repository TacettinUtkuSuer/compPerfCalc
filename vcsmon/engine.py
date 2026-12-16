"""Gerçek zamanlı çevrim: PLC oku → çöz → PLC'ye yaz → arayüze yayınla.

Tek iş parçacığı ve "en yeni örnek kazanır" mantığı: her çevrim başında PLC'den
o anki değerler tek seferde okunur; çözüm sürerken PLC'de oluşan ara değerler
beklemeye alınmaz, sonraki çevrim yine en güncel değeri okur. Böylece kuyruk
birikmez ve gecikme bir çevrimi geçmez.
"""
from __future__ import annotations

import logging
import math
import statistics
import threading
import time
import traceback
from collections import deque

from . import __version__
from .config import INPUTS, INT_OUTPUTS, INVALID_REGION, OUTPUTS, ConfigStore
from .alarms import Alarms
from .estimator import EST_KEYS, Config, FastEstimator, Sample
from .mapdata import surge_status
from .plc import PlcError, make_source

log = logging.getLogger("vcsmon.engine")

ADS_STATES = {0: "INVALID", 1: "IDLE", 2: "RESET", 3: "INIT", 4: "START", 5: "RUN", 6: "STOP",
              7: "SAVECFG", 8: "LOADCFG", 9: "POWERFAILURE", 10: "POWERGOOD", 11: "ERROR",
              12: "SHUTDOWN", 13: "SUSPEND", 14: "RESUME", 15: "CONFIG", 16: "RECONFIG"}

RESULT_KEYS = [k for k, *_ in OUTPUTS] + [
    "Status", "Reason", "Selection", "Current", "Calculation_Valid", "Show_Point", "Solve_Mode",
    "Status_Word", "Bleed_pct", "Solve_ms", "Function_Calls", "Root_Count", "SH_suc_K",
    "Tt_1in_C", "Tt_2in_C", "P_t1in_barA", "P_t1out_barA", "P_t2in_barA", "P_t2out_barA",
    "Display_Age_ms", "Last_Valid_Age_ms", *EST_KEYS, "Est_Mode", "Est_Note"]

HIST_INPUTS = ["RPM", "P_suc_barA", "T_suc_C", "P_cross_barA", "P_dis_barA", "T_dis_C"]
HIST_RESULTS = ["Mdot_Corr_1", "Mdot_Corr_2", "PR_TT_1", "PR_TT_2", "Mdot_Real_1", "Mdot_Real_2",
                "Eta_1", "Eta_2", "Delta_T_dis_K", "RPM_Corr_1", "RPM_Corr_2", "Mdot_Bearing", "T_dis_pred_C"]
HIST_FIELDS = ["t"] + HIST_INPUTS + HIST_RESULTS + ["Margin_1", "Margin_2", "solve_ms", "q"]
QUALITY_CODE = {"offline": 0, "invalid": 1, "warning": 2, "trend": 3, "valid": 4}


def _clean(v):
    if isinstance(v, float) and not math.isfinite(v):
        return None
    return v


class Window:
    """Son N ölçümün özet istatistikleri."""

    def __init__(self, n=2000):
        self.d = deque(maxlen=n)

    def add(self, v):
        self.d.append(v)

    def summary(self):
        if not self.d:
            return {"mean": None, "p50": None, "p99": None, "max": None, "n": 0}
        s = sorted(self.d)
        n = len(s)
        return {"mean": round(sum(s) / n, 3), "p50": round(s[n // 2], 3),
                "p99": round(s[min(n - 1, int(.99 * n))], 3), "max": round(s[-1], 3), "n": n}


class Engine:
    def __init__(self, store: ConfigStore):
        self.store = store
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self.cond = threading.Condition()
        self.seq = 0
        self.state: dict = {}
        self.history = deque(maxlen=6000)
        self.events = deque(maxlen=200)
        self._event_seq = 0
        self.source = None
        self.source_lock = threading.Lock()
        self._reset_stats()
        self.started_unix = time.time()
        self.recorder = None  # Recorder (app tarafından bağlanır)
        self.alarms = Alarms(self.event)
        self._surge = None

    # ------------------------------------------------------------------ olaylar
    def event(self, level: str, text: str):
        self._event_seq += 1
        self.events.append({"id": self._event_seq, "t": int(time.time() * 1000), "level": level, "text": text})
        getattr(log, "warning" if level == "warn" else "error" if level == "error" else "info")(text)

    def _reset_stats(self):
        self.w_read, self.w_solve, self.w_write, self.w_work, self.w_period = (Window() for _ in range(5))
        self.w_track, self.w_full = Window(), Window(200)
        self.n_cycles = self.n_errors = self.n_reconnects = self.n_writes = 0
        self.n_full = self.n_track = 0
        self.stats_since = time.time()

    def reset_stats(self):
        self._reset_stats()
        self.event("info", "İstatistikler sıfırlandı")

    # ------------------------------------------------------------------ yaşam döngüsü
    def start(self):
        self._stop.clear()
        self._thread = threading.Thread(target=self._run, name="vcs-engine", daemon=True)
        self._thread.start()

    def stop(self, timeout=5.0):
        self._stop.set()
        if self._thread:
            self._thread.join(timeout)
        with self.source_lock:
            if self.source:
                self.source.close()

    # ------------------------------------------------------------------ ana döngü
    def _run(self):
        self.event("info", f"VCS Monitor {__version__} başladı")
        cfg_ver = -1
        cfg = None
        conn_key = None
        est = None
        est_key = None
        next_connect = 0.0
        backoff = 1.0
        conn_error = None
        plc_state = None
        next_state_check = 0.0
        last_pub = 0.0
        filt: list[deque] = []
        last_raw = None
        frozen_since = None
        frozen_warned = False
        write_error = None
        res = None
        inputs = None
        last_period_start = None

        while not self._stop.is_set():
            # ---- ayarlar
            if self.store.version != cfg_ver:
                cfg_ver = self.store.version
                cfg = self.store.snapshot()
                c = cfg["connection"]
                new_key = (c["mode"], c["ams_net_id"], c["ams_port"], c.get("ip", ""))
                if new_key != conn_key:
                    conn_key = new_key
                    with self.source_lock:
                        if self.source:
                            self.source.close()
                        self.source = make_source(c)
                    next_connect = 0.0
                    backoff = 1.0
                    plc_state = None
                    est = None
                    self.event("info", {"sim": "Simülasyon modu (PLC kullanılmıyor)",
                                        "simads": f"Simülasyon → PLC modu: girdiler simülasyondan, çıktılar {c['ams_net_id']}:{c['ams_port']}"}
                               .get(c["mode"], f"Hedef PLC: {c['ams_net_id']}:{c['ams_port']}"))
                cyc = cfg["cycle"]
                k = (cyc["budget_ms"], cyc["full_search_ms"])
                if k != est_key:
                    est_key = k
                    est = None
                n = int(cyc["filter"])
                if len(filt) != 6 or (filt and filt[0].maxlen != n):
                    filt = [deque(maxlen=n) for _ in range(6)]
            cyc = cfg["cycle"]
            src = self.source
            t_start = time.perf_counter()
            now_wall = time.time()

            # ---- bağlantı
            if not src.connected:
                if t_start >= next_connect:
                    try:
                        src.open()
                        conn_error = None
                        backoff = 1.0
                        plc_state = None
                        next_state_check = 0.0
                        self.event("info", "Simülasyon başladı" if src.kind == "sim" else "PLC bağlantısı kuruldu")
                    except PlcError as e:
                        msg = str(e)
                        if msg != conn_error:
                            self.event("error", msg)
                        conn_error = msg
                        next_connect = t_start + backoff
                        backoff = min(backoff * 2, 10.0)
                if not src.connected:
                    res = None
                    self._lines(now_wall, cfg, None)
                    self._record(now_wall, cfg, None, None, "offline", conn_error or "Bağlantı yok")
                    self._publish(cfg, src, conn_error, plc_state, inputs, None, frozen_since, write_error, force=False)
                    self._stop.wait(0.2)
                    continue

            # ---- PLC durumu (saniyede bir)
            if t_start >= next_state_check:
                next_state_check = t_start + 1.0
                try:
                    st = src.read_state()[0]
                    if st != plc_state:
                        if plc_state is not None or st != 5:
                            self.event("info" if st == 5 else "warn", f"PLC durumu: {ADS_STATES.get(st, st)}")
                        if plc_state is not None and plc_state != 5 and st == 5:
                            # Program yeniden yüklenmiş olabilir: sembol önbelleğini yenile
                            src.close()
                            plc_state = st
                            continue
                        plc_state = st
                except PlcError as e:
                    conn_error = self._drop(src, f"PLC durumu okunamadı: {e}", conn_error)
                    next_connect = t_start + 1.0
                    continue
            if plc_state != 5:
                res = None
                self._lines(now_wall, cfg, None)
                self._record(now_wall, cfg, None, None, "offline",
                             f"PLC durumu: {ADS_STATES.get(plc_state, plc_state)}")
                self._publish(cfg, src, conn_error, plc_state, inputs, None, frozen_since, write_error)
                self._stop.wait(0.2)
                continue

            # ---- okuma
            names = [cfg["inputs"][k] for k, *_ in INPUTS]
            try:
                raw = src.read(names)
                vals = [float(raw[n]) for n in names]
            except (PlcError, KeyError, TypeError, ValueError) as e:
                self.n_errors += 1
                msg = str(e)
                if "symbol" in msg.lower() or "1808" in msg:
                    msg += " — sembol adını kontrol edin (ADS adında 'PLC1.' gibi proje öneki olmaz)"
                conn_error = self._drop(src, msg, conn_error)
                next_connect = time.perf_counter() + 1.0
                continue
            t_read = time.perf_counter()

            # süzgeç (medyan)
            if filt[0].maxlen > 1:
                for q, v in zip(filt, vals):
                    q.append(v)
                vals_f = [statistics.median(q) for q in filt]
            else:
                vals_f = vals
            inputs = dict(zip([k for k, *_ in INPUTS], vals_f))

            # donmuş veri kontrolü
            raw_t = tuple(vals)
            if raw_t != last_raw:
                last_raw = raw_t
                frozen_since = None
                if frozen_warned:
                    self.event("info", "Girdi değerleri yeniden değişiyor")
                frozen_warned = False
            elif frozen_since is None:
                frozen_since = now_wall
            elif not frozen_warned and now_wall - frozen_since >= cyc["frozen_s"]:
                frozen_warned = True
                self.event("warn", f"Girdi değerleri {cyc['frozen_s']} sn'dir hiç değişmiyor")

            # ---- çözüm
            asv = 1 if cfg["asv"] else 0
            x = Sample(inputs["P_suc_barA"], inputs["T_suc_C"], inputs["P_cross_barA"],
                       inputs["P_dis_barA"], inputs["T_dis_C"], inputs["RPM"], asv)
            if est is None:
                est = FastEstimator(Config(budget_ms=float(cyc["budget_ms"])), cyc["full_search_ms"])
            try:
                res = est.update(x, time.monotonic() * 1000.0)
            except Exception as e:  # beklenmeyen hata: tahminciyi sıfırla, döngü sürsün
                self.n_errors += 1
                self.event("error", f"Hesap hatası: {e}")
                log.debug(traceback.format_exc())
                est = None
                res = None
            t_solve = time.perf_counter()
            if res is not None:
                if res.get("Solve_Mode") in ("TRACK", "ASV"):
                    self.n_track += 1
                    self.w_track.add((t_solve - t_read) * 1000)
                else:
                    self.n_full += 1
                    self.w_full.add((t_solve - t_read) * 1000)

            self._lines(now_wall, cfg, res)

            # ---- yazma
            wrote = False
            if cfg["write_enabled"] and (asv == 0 or cfg["write_when_asv"]):
                vals_out = self._output_values(cfg, res, self.alarms.levels())
                if vals_out:
                    try:
                        src.write(vals_out)
                        wrote = True
                        self.n_writes += 1
                        if write_error:
                            self.event("info", "PLC'ye yazma düzeldi")
                        write_error = None
                    except PlcError as e:
                        self.n_errors += 1
                        msg = str(e)
                        if msg != write_error:
                            self.event("error", f"Yazma hatası: {msg}")
                        write_error = msg
            else:
                write_error = None
            t_end = time.perf_counter()

            # ---- istatistik
            self.n_cycles += 1
            self.w_read.add((t_read - t_start) * 1000)
            self.w_solve.add((t_solve - t_read) * 1000)
            if wrote:
                self.w_write.add((t_end - t_solve) * 1000)
            self.w_work.add((t_end - t_start) * 1000)
            if last_period_start is not None:
                self.w_period.add((t_start - last_period_start) * 1000)
            last_period_start = t_start
            self._record(now_wall, cfg, inputs, res, self.quality(True, plc_state, res, cfg["asv"]), None)

            # ---- yayın
            now = time.perf_counter()
            if now - last_pub >= 1.0 / cfg["ui"]["push_hz"]:
                last_pub = now
                self._publish(cfg, src, conn_error, plc_state, inputs, res, frozen_since, write_error,
                              wrote=wrote, hist=True)

            # ---- bekleme
            rest = cyc["min_interval_ms"] / 1000.0 - (time.perf_counter() - t_start)
            if rest > 0:
                if rest > 0.05:
                    self._stop.wait(rest)
                else:
                    time.sleep(rest)

        self.event("info", "VCS Monitor durdu")

    def _lines(self, now, cfg, res):
        """Noktanın hatlara göre durumu (geçerli nokta, yoksa tahmini nokta) ve alarmlar."""
        pts = {}
        if res is not None:
            cur = bool(res.get("Current"))
            pre = "" if cur else "Est_"
            for i in (1, 2):
                m, pr, nc = (res.get(f"{pre}{k}_{i}") for k in ("Mdot_Corr", "PR_TT", "RPM_Corr"))
                if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in (m, pr)) or m <= 0 or pr < 1:
                    continue
                st = surge_status(i, m, pr, nc if isinstance(nc, (int, float)) and math.isfinite(nc) else None)
                if st:
                    pts[i] = ({**st, "est": not cur}, not cur, bool(cfg["asv"]))
        self._surge = {str(i): v[0] for i, v in pts.items()} or None
        self.alarms.update(now, pts, cfg.get("alarm") or {})

    def _record(self, t, cfg, inputs, res, q, reason):
        rec = self.recorder
        if rec is not None and rec.active is not None:
            try:
                rec.offer(t, cfg["asv"], q, inputs, res, reason, self.alarms.levels())
            except Exception as e:  # kayıt hatası hesabı asla durdurmaz
                log.debug("kayıt: %s", e)

    def _drop(self, src, msg, last):
        if msg != last:
            self.event("error", msg)
        self.n_reconnects += 1
        src.close()
        return msg

    @staticmethod
    def _output_values(cfg, res, alarms=None) -> dict:
        outs = cfg["outputs"]
        vals = {}
        current = bool(res and res.get("Current"))
        for key, *_ in OUTPUTS:
            o = outs.get(key) or {}
            if not o.get("enabled") or not o.get("name"):
                continue
            if key.startswith("Alarm_"):
                vals[o["name"]] = int((alarms or {}).get(int(key[-1]), 0))
            elif key in INT_OUTPUTS:
                v = res.get(key) if current else INVALID_REGION
                vals[o["name"]] = int(v) if v is not None else INVALID_REGION
            elif current:
                v = res.get(key)
                if isinstance(v, (int, float)) and math.isfinite(v):
                    vals[o["name"]] = float(v)
        return vals

    # ------------------------------------------------------------------ yayın
    @staticmethod
    def quality(connected, plc_state, res, asv):
        if not connected or plc_state != 5 or res is None:
            return "offline"
        if not res.get("Current"):
            return "invalid"
        if asv:
            return "trend"
        return "valid" if res.get("Calculation_Valid") else "warning"

    def stats(self):
        work = self.w_work.summary()
        track = self.w_track.summary()
        rd, wr = self.w_read.summary(), self.w_write.summary()
        # Önerilen aralık: olağan (takip) çevriminin p99 süresi + okuma/yazma, %50 pay.
        # Saniyede bir yapılan tam arama yalnızca o çevrimi uzatır, birikme yaratmaz.
        base = track["p99"] if track["p99"] is not None else work["p99"]
        rec = None
        if base is not None:
            base += (rd["p99"] or 0) + (wr["p99"] or 0)
            rec = max(5, int(math.ceil(base * 1.5 / 5.0) * 5))
        per = self.w_period.summary()
        return {"read": rd, "solve": self.w_solve.summary(), "write": wr,
                "track": track, "full": self.w_full.summary(),
                "work": work, "period": per,
                "hz": round(1000.0 / per["mean"], 1) if per["mean"] else None,
                "cycles": self.n_cycles, "n_full": self.n_full, "n_track": self.n_track,
                "errors": self.n_errors, "reconnects": self.n_reconnects, "writes": self.n_writes,
                "recommended_interval_ms": rec, "since": int(self.stats_since * 1000)}

    def _publish(self, cfg, src, conn_error, plc_state, inputs, res, frozen_since, write_error,
                 wrote=False, hist=False, force=True):
        connected = bool(src and src.connected)
        q = self.quality(connected, plc_state, res, cfg["asv"])
        r = None
        if res is not None:
            r = {k: _clean(res.get(k)) for k in RESULT_KEYS}
        now = time.time()
        st = {
            "version": __version__,
            "t": int(now * 1000),
            "uptime_s": int(now - self.started_unix),
            "conn": {"mode": cfg["connection"]["mode"], "connected": connected,
                     "target": f"{cfg['connection']['ams_net_id']}:{cfg['connection']['ams_port']}",
                     "plc_state": ADS_STATES.get(plc_state) if plc_state is not None else None,
                     "error": conn_error if not connected or plc_state != 5 else None},
            "asv": cfg["asv"],
            "write": {"enabled": cfg["write_enabled"], "active": wrote, "error": write_error,
                      "when_asv": cfg["write_when_asv"]},
            "inputs": inputs if connected else None,
            "frozen_s": round(now - frozen_since, 1) if frozen_since else 0,
            "result": r,
            "surge": self._surge if res is not None else None,
            "alarm": self.alarms.state(),
            "quality": q,
            "stats": self.stats(),
            "events": list(self.events)[-25:],
            "min_interval_ms": cfg["cycle"]["min_interval_ms"],
            "rec": self.recorder.status() if self.recorder else {"active": False},
        }
        if hist and inputs is not None:
            row = [st["t"]] + [_clean(inputs.get(k)) for k in HIST_INPUTS]
            row += [(_clean(res.get(k)) if res and res.get("Current") else None) for k in HIST_RESULTS]
            sg = (st["surge"] or {}) if res and res.get("Current") else {}
            row += [_clean((sg.get(i) or {}).get("margin_pct")) for i in ("1", "2")]
            row += [round(res["Solve_ms"], 3) if res else None, QUALITY_CODE[q]]
            self.history.append(row)
            st["hist"] = row
        with self.cond:
            self.state = st
            self.seq += 1
            self.cond.notify_all()

    def wait_state(self, last_seq, timeout):
        with self.cond:
            if self.seq == last_seq:
                self.cond.wait(timeout)
            return self.seq, self.state

    # ------------------------------------------------------------------ test
    def test_connection(self) -> dict:
        """Girdileri bir kez okur, tüm sembollerin varlığını ve tipini kontrol eder. Yazmaz."""
        cfg = self.store.snapshot()
        names_in = [cfg["inputs"][k] for k, *_ in INPUTS]
        names_out = [o["name"] for o in cfg["outputs"].values() if o.get("enabled") and o.get("name")]
        src = self.source
        temp = None
        try:
            if src is None or not src.connected:
                temp = make_source(cfg["connection"])
                temp.open()
                src = temp
            t0 = time.perf_counter()
            st = src.read_state()
            rtt = (time.perf_counter() - t0) * 1000
            info = src.symbol_info(names_in + names_out)
            values = {}
            try:
                values = src.read(names_in)
            except PlcError as e:
                values = {"_error": str(e)}
            return {"ok": all(v["ok"] for v in info.values()), "plc_state": ADS_STATES.get(st[0], st[0]),
                    "rtt_ms": round(rtt, 2), "symbols": info, "values": values}
        except PlcError as e:
            return {"ok": False, "error": str(e)}
        finally:
            if temp is not None:
                temp.close()
