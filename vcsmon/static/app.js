/* VCS Monitor — arayüz mantığı */
(function () {
  "use strict";
  const { TimeChart, MapChart, spark, fmt, resetColors } = window.VCSCharts;
  const $ = (s, r = document) => r.querySelector(s);
  const $$ = (s, r = document) => Array.from(r.querySelectorAll(s));
  const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

  const STATUS_TR = {
    OK: "Hesap geçerli", ASV_OPEN: "ASV açık / teyitsiz — yalnızca eğilim", NOT_CONVERGED: "Çözüm yakınsamadı",
    EXTRAPOLATED: "Harita dışı (ekstrapolasyon)", LIMITED: "Verim sınırlandı veya devir üst sınırda",
    BLEED_INVALID: "Yatak debisi geçersiz", MIX_OFF: "Yatak karışımı kapalı", DISCHARGE_INVALID: "Basma sıcaklığı hesaplanamadı",
    HOLD: "Önceki değer tutuluyor", INITIALIZING: "Başlatılıyor / ilk çözüm yok", BEARING_RANGE: "Yatak karışımı aralık dışı",
    MULTIPLE_ROOTS: "Birden fazla olası çözüm", DISCHARGE_MISMATCH: "Basma sıcaklığı ölçümle uyuşmuyor",
    SEARCH_INCOMPLETE: "Arama tamamlanamadı", MAP_CONFLICT: "Harita içi/dışı çözüm çelişkisi", TIME_BUDGET: "Çözüm süre sınırı aşıldı",
  };
  const REASON_TR = {
    STOPPED: "Kompresör duruyor (RPM ≤ 0)", NOT_SUPERHEATED: "Emiş veya basma kızgın buhar değil",
    PRESSURE_ORDER: "Basınç sırası hatalı (emiş < ara < basma olmalı)", SENSOR_OR_ASV: "Geçersiz sensör değeri",
    PR_RANGE: "Basınç oranı ≤ 1", NUMERIC: "Sayısal hata", NO_RESULT: "Çözüm bulunamadı", TIME_BUDGET: "Süre sınırı aşıldı",
    "Unresolved branch": "Çözüm dalı bulunamadı",
  };
  const REGION_TR = { 0: "harita içi", "-1": "sol (pompaj tarafı)", 1: "sağ (tıkanma tarafı)", "-2": "düşük devir", "-3": "yüksek devir", 99: "geçersiz" };
  const QUALITY = {
    valid: ["good", "i-check", "Geçerli"], warning: ["warning", "i-alert", "Uyarı"], trend: ["serious", "i-trend", "Eğilim"],
    invalid: ["critical", "i-x", "Geçersiz"], offline: ["neutral", "i-plug", "Bağlantı yok"],
  };

  const S = { session: { authed: false }, cfg: null, meta: null, hist: [], idx: {}, map: null, st: null, info: null, win: 60, dirty: false };

  /* ------------------------------------------------------------------ ağ */
  async function api(path, body) {
    const opt = body === undefined ? {} : { method: "POST", headers: { "Content-Type": "application/json", "X-VCS": "1" }, body: JSON.stringify(body) };
    const r = await fetch(path, Object.assign({ credentials: "same-origin" }, opt));
    let d = {};
    try { d = await r.json(); } catch (e) { /* boş */ }
    if (!r.ok || d.ok === false) { const err = new Error(d.error || `HTTP ${r.status}`); err.status = r.status; throw err; }
    return d;
  }
  function toast(msg, kind = "") {
    const t = document.createElement("div"); t.className = "toast " + kind; t.textContent = msg;
    $("#toasts").appendChild(t); setTimeout(() => t.remove(), kind === "err" ? 6000 : 3500);
  }
  async function guarded(fn) {
    if (!S.session.authed) { const ok = await login(); if (!ok) return; }
    try { await fn(); } catch (e) { if (e.status === 401) { S.session.authed = false; renderSession(); toast("Oturum süresi doldu, yeniden giriş yapın", "err"); } else toast(e.message, "err"); }
  }

  /* ------------------------------------------------------------------ tema & sekmeler */
  function applyThemeIcon() { $("#theme use").setAttribute("href", document.documentElement.dataset.theme === "light" ? "#i-moon" : "#i-sun"); }
  $("#theme").onclick = () => {
    const t = document.documentElement.dataset.theme === "light" ? "dark" : "light";
    document.documentElement.dataset.theme = t; localStorage.setItem("vcs-theme", t); resetColors(); applyThemeIcon(); redrawAll();
  };
  applyThemeIcon();
  function showView(v) {
    $$(".tab").forEach((b) => b.classList.toggle("active", b.dataset.view === v));
    $$(".view").forEach((s) => s.classList.toggle("active", s.id === "view-" + v));
    history.replaceState(null, "", "#" + v);
    requestAnimationFrame(redrawAll);
  }
  $$(".tab").forEach((b) => (b.onclick = () => showView(b.dataset.view)));

  /* ------------------------------------------------------------------ oturum */
  let modalResolve = null;
  function openModal(setup) {
    $("#m-title").textContent = setup ? "Yönetici parolası belirleyin" : "Giriş";
    $("#m-desc").textContent = setup ? "Henüz parola belirlenmemiş. ASV, PLC'ye yazma ve ayarlar bu parolayla korunacak." : "ASV, PLC'ye yazma ve ayarlar için yönetici parolası gerekir.";
    $("#m-pw2-f").classList.toggle("hidden", !setup);
    $("#m-ok").textContent = setup ? "Belirle" : "Giriş yap";
    $("#m-err").textContent = ""; $("#m-pw").value = ""; $("#m-pw2").value = "";
    $("#modal").classList.remove("hidden"); $("#modal").dataset.setup = setup ? "1" : "";
    setTimeout(() => $("#m-pw").focus(), 30);
    return new Promise((res) => (modalResolve = res));
  }
  function closeModal(v) { $("#modal").classList.add("hidden"); if (modalResolve) modalResolve(v); modalResolve = null; }
  $("#m-cancel").onclick = () => closeModal(false);
  $("#modal").addEventListener("mousedown", (e) => { if (e.target.id === "modal") closeModal(false); });
  document.addEventListener("keydown", (e) => { if (e.key === "Escape" && !$("#modal").classList.contains("hidden")) closeModal(false); });
  $("#login-form").onsubmit = async (e) => {
    e.preventDefault();
    const setup = $("#modal").dataset.setup === "1", pw = $("#m-pw").value;
    if (setup && pw !== $("#m-pw2").value) { $("#m-err").textContent = "Parolalar aynı değil"; return; }
    $("#m-ok").disabled = true;
    try { await api(setup ? "/api/setup" : "/api/login", { password: pw }); S.session.authed = true; S.session.has_password = true; renderSession(); closeModal(true); toast("Giriş yapıldı", "ok"); }
    catch (err) { $("#m-err").textContent = err.message; }
    finally { $("#m-ok").disabled = false; }
  };
  async function login() {
    if (!S.session.has_password) {
      if (!S.session.local) { toast("Önce bu sunucunun kurulu olduğu bilgisayardan parola belirlenmeli", "err"); return false; }
      return openModal(true);
    }
    return openModal(false);
  }
  $("#login-btn").onclick = async () => {
    if (S.session.authed) { await api("/api/logout", {}).catch(() => {}); S.session.authed = false; renderSession(); toast("Çıkış yapıldı"); }
    else login();
  };
  $("#set-login").onclick = (e) => { e.preventDefault(); login(); };
  function renderSession() {
    const a = S.session.authed;
    $("#login-btn span").textContent = a ? "Çıkış" : "Giriş";
    $("#login-btn use").setAttribute("href", a ? "#i-out" : "#i-user");
    $("#asv-lock").classList.toggle("hidden", a); $("#write-lock").classList.toggle("hidden", a);
    $("#asv").classList.toggle("locked", !a);
    $("#set-locked").classList.toggle("hidden", a);
    $$("#view-settings input, #view-settings select, #view-settings .seg button, #view-settings .tgl, #save, #revert, #test-btn, #pw-btn, #pf-apply, #pf-reset")
      .forEach((el) => (el.disabled = !a));
  }

  /* ------------------------------------------------------------------ ASV & yazma */
  $("#asv").onclick = () => guarded(async () => {
    const v = S.st && S.st.asv ? 0 : 1;
    const r = await api("/api/asv", { asv: v }); if (S.st) S.st.asv = r.asv; renderAsv(r.asv);
  });
  function renderAsv(v) {
    const sw = $("#asv"); sw.classList.toggle("on", !!v); sw.setAttribute("aria-checked", v ? "true" : "false");
    $("#asv-title").textContent = v ? "ASV = 1 · Açık / teyitsiz" : "ASV = 0 · Kapalı (teyitli)";
    $("#asv-desc").textContent = v ? "Sonuçlar yalnızca eğilim takibi içindir" : "Tam hesap; harita noktaları geçerli sayılabilir";
  }
  $("#write-tgl").onclick = () => guarded(async () => {
    const en = !(S.st && S.st.write.enabled);
    if (en && !confirm("PLC'ye yazma açılsın mı?\n\nHesaplanan değerler, Ayarlar sayfasındaki çıktı değişkenlerine her çevrimde yazılacak.")) return;
    const r = await api("/api/write", { enabled: en }); if (S.st) S.st.write.enabled = r.enabled; renderWrite(S.st);
  });
  function renderWrite(st) {
    const w = st.write, on = w.enabled;
    $("#write-tgl").classList.toggle("on", on); $("#write-tgl").setAttribute("aria-checked", on ? "true" : "false");
    let title = on ? "Açık" : "Kapalı", desc = "Hesaplanan değerler PLC'ye yazılmıyor", dot = "";
    if (on) {
      if (w.error) { title = "Hata"; desc = w.error; dot = "critical"; }
      else if (st.asv && !w.when_asv) { title = "Açık · beklemede"; desc = "ASV açıkken yazma kapalı (Ayarlar)"; dot = "warning"; }
      else if (w.active) { title = "Açık · yazılıyor"; desc = `${st.stats.hz ? fmt(st.stats.hz, 0) + " Hz" : ""} — her çevrimde tek ADS isteği`; dot = "good pulse"; }
      else { desc = "Bağlantı bekleniyor"; dot = "warning"; }
    }
    $("#write-title").textContent = title; $("#write-desc").textContent = desc;
    const p = $("#pill-write"); p.querySelector(".dot").className = "dot " + dot; p.lastElementChild.textContent = on ? "Yazma açık" : "Yazma kapalı";
  }

  /* ------------------------------------------------------------------ canlı durum */
  function setVal(el, v) {
    const d = +el.dataset.d || 0;
    const unit = el.querySelector("small");
    let txt;
    if (el.dataset.pct) txt = v == null ? "—" : fmt(v * 100, 1) + " %";
    else txt = (el.dataset.sign && v > 0 ? "+" : "") + fmt(v, d) + (el.dataset.u ? " " + el.dataset.u : "");
    if (unit) { el.firstChild.nodeValue = txt; } else el.textContent = txt;
  }
  function render(st) {
    S.st = st;
    $("#ver").textContent = "v" + st.version;
    // bağlantı rozeti
    const c = st.conn, pc = $("#pill-conn");
    let cdot = "critical", ctext = "Bağlantı yok";
    if (c.connected && c.plc_state === "RUN") { cdot = "good"; ctext = c.mode === "sim" ? "Simülasyon" : "PLC · " + c.target; }
    else if (c.connected) { cdot = "warning"; ctext = "PLC " + (c.plc_state || "?"); }
    pc.querySelector(".dot").className = "dot " + cdot; pc.lastElementChild.textContent = ctext; pc.title = c.error || c.target;
    renderAsv(st.asv); renderWrite(st);
    // durum
    const q = QUALITY[st.quality] || QUALITY.offline, r = st.result;
    const b = $("#st-badge"); b.className = "badge " + q[0];
    let label = q[2];
    if (st.quality === "offline") label = !c.connected ? "Bağlantı yok" : c.plc_state !== "RUN" ? "PLC çalışmıyor" : "Hesap bekleniyor";
    b.innerHTML = `<svg><use href="#${q[1]}"/></svg><span>${esc(label)}</span>`;
    let reason = "";
    if (st.quality === "offline") reason = c.error || "";
    else if (r && r.Reason) reason = REASON_TR[r.Reason] || r.Reason;
    $("#st-reason").textContent = reason;
    const MODE = { TRACK: "Takip", FULL: "Tam arama", ASV: "ASV açık" };
    $("#st-mode").textContent = r ? `${MODE[r.Solve_Mode] || r.Solve_Mode} · ${fmt(r.Solve_ms, 1)} ms` : "";
    const age = st.inputs ? "şimdi" : "—";
    $("#st-kv").innerHTML = r ? [["Çözüm sayısı", fmt(r.Root_Count, 0)], ["Yatak payı (bleed)", fmt(r.Bleed_pct, 2) + " %"],
      ["Emiş kızgınlığı", fmt(r.SH_suc_K, 1) + " K"], ["Son hesap", r.Current ? age : `${fmt((r.Display_Age_ms || 0) / 1000, 1)} sn önce`]]
      .map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("") : "";
    $("#st-codes").innerHTML = r ? r.Status.split("|").filter((x) => x !== "OK").map((k) => `<span class="code" title="${esc(STATUS_TR[k] || k)}">${esc(STATUS_TR[k] || k)}</span>`).join("") : "";
    // değerler
    const stale = !r || !r.Current;
    $$("[data-k]").forEach((el) => setVal(el, r ? r[el.dataset.k] : null));
    $("#stage1").classList.toggle("stale", stale); $("#stage2").classList.toggle("stale", stale);
    for (const i of [1, 2]) {
      const g = r ? r["Region_" + i] : null;
      $("#reg" + i).textContent = g == null ? "" : `Bölge ${g} · ${REGION_TR[g] || ""}`;
    }
    // girdiler
    const ins = st.inputs || {};
    if (S.meta) S.meta.inputs.forEach((m) => {
      const el = $(`#in-${m.key} .val`); if (!el) return;
      el.firstChild.nodeValue = fmt(ins[m.key], m.key === "RPM" ? 0 : m.unit === "°C" ? 2 : 4);
    });
    $("#frozen").textContent = st.frozen_s >= 3 ? `· değerler ${fmt(st.frozen_s, 0)} sn'dir değişmiyor` : "";
    $("#mini-perf").innerHTML = st.stats.hz ? `${fmt(st.stats.hz, 0)}<small>Hz</small> · ${fmt(st.stats.solve.p50, 1)}<small>ms</small>` : "—";
    // geçmiş
    if (st.hist && (!S.hist.length || st.hist[0] > S.hist[S.hist.length - 1][0])) {
      S.hist.push(st.hist);
      if (S.hist.length > 6000) S.hist.splice(0, S.hist.length - 6000);
    }
    renderEvents(st.events);
    scheduleDraw();
  }

  /* ------------------------------------------------------------------ çizim */
  let maps = [], tcharts = [], perfChart = null, drawPending = false;
  function scheduleDraw() { if (!drawPending) { drawPending = true; requestAnimationFrame(() => { drawPending = false; redrawAll(); }); } }
  function redrawAll() {
    const view = ($(".view.active") || {}).id;
    const now = Date.now();
    if (view === "view-panel") {
      const t0 = now - 60000, I = S.idx;
      const recent = S.hist.filter((r) => r[0] >= t0);
      $$("canvas[data-spark]").forEach((cv) => spark(cv, recent.map((r) => r[I[cv.dataset.spark]]), cv.dataset.spark.endsWith("1") ? "--series-1" : "--series-2"));
      const r = S.st && S.st.result, valid = S.st && ["valid", "warning", "trend"].includes(S.st.quality);
      maps.forEach((m, k) => {
        const i = k + 1, mx = I["Mdot_Corr_" + i], pr = I["PR_TT_" + i];
        const trail = recent.filter((x) => x[mx] != null).map((x) => [x[mx], x[pr]]);
        const pt = r && r["Mdot_Corr_" + i] != null && r.Current !== null ? [r["Mdot_Corr_" + i], r["PR_TT_" + i]] : null;
        const info = r ? `<div class="r">Harita debisi<b>${fmt(r["Mdot_Corr_" + i], 4)} kg/s</b></div><div class="r">PR (TT)<b>${fmt(r["PR_TT_" + i], 4)}</b></div><div class="r">Düz. devir<b>${fmt(r["RPM_Corr_" + i], 0)} rpm</b></div><div class="r">Verim<b>${fmt(r["Eta_" + i] * 100, 1)} %</b></div>` : "";
        m.set(pt, trail, !!(valid && r && r.Current), info);
      });
    } else if (view === "view-charts") {
      const t0 = now - S.win * 1000; let lo = 0;
      while (lo < S.hist.length && S.hist[lo][0] < t0) lo++;
      const rows = S.hist.slice(lo);
      tcharts.forEach((c) => c.set(rows, S.idx, t0, now));
    } else if (view === "view-perf") {
      renderPerf();
      const t0 = now - 300000; let lo = 0;
      while (lo < S.hist.length && S.hist[lo][0] < t0) lo++;
      if (perfChart) perfChart.set(S.hist.slice(lo), S.idx, t0, now);
    }
  }
  function buildCharts() {
    const box = $("#charts"); box.innerHTML = "";
    const defs = [
      ["Harita debisi", "kg/s", 4, [["Mdot_Corr_1", "Kademe 1", "--series-1"], ["Mdot_Corr_2", "Kademe 2", "--series-2"]]],
      ["Basınç oranı (TT)", "", 4, [["PR_TT_1", "Kademe 1", "--series-1"], ["PR_TT_2", "Kademe 2", "--series-2"]]],
      ["Gerçek debi", "kg/s", 4, [["Mdot_Real_1", "Kademe 1", "--series-1"], ["Mdot_Real_2", "Kademe 2", "--series-2"]]],
      ["Verim", "", 4, [["Eta_1", "Kademe 1", "--series-1"], ["Eta_2", "Kademe 2", "--series-2"]]],
      ["Mil devri", "rpm", 0, [["RPM", "Ölçülen", "--series-1"]]],
      ["Basma sıcaklığı hatası", "K", 2, [["Delta_T_dis_K", "Tahmin − ölçüm", "--series-3"]]],
      ["Basınçlar", "barA", 4, [["P_suc_barA", "Emiş", "--series-1"], ["P_cross_barA", "Ara", "--series-2"], ["P_dis_barA", "Basma", "--series-3"]]],
      ["Sıcaklıklar", "°C", 2, [["T_suc_C", "Emiş", "--series-1"], ["T_dis_C", "Basma", "--series-2"]]],
    ];
    tcharts = defs.map(([title, unit, d, series]) => {
      const card = document.createElement("div"); card.className = "card";
      const legend = series.length > 1 ? `<span class="right legend">${series.map(([, l, c]) => `<span><i style="background:var(${c})"></i>${l}</span>`).join("")}</span>` : "";
      card.innerHTML = `<h3>${title}${unit ? ` <span class="muted" style="text-transform:none;letter-spacing:0">[${unit}]</span>` : ""}${legend}</h3><div class="chart"></div>`;
      box.appendChild(card);
      return new TimeChart(card.querySelector(".chart"), { unit, digits: d, series: series.map(([key, label, color]) => ({ key, label, color })) });
    });
    perfChart = new TimeChart($("#perf-chart"), { unit: "ms", digits: 2, height: 200, zero: true, series: [{ key: "solve_ms", label: "Çözüm süresi", color: "--series-1" }] });
  }
  $$("#win button").forEach((b) => (b.onclick = () => { $$("#win button").forEach((x) => x.classList.toggle("active", x === b)); S.win = +b.dataset.s; redrawAll(); }));

  /* ------------------------------------------------------------------ performans */
  function renderPerf() {
    const st = S.st; if (!st) return; const s = st.stats;
    $("#pf-hz").innerHTML = s.hz ? `${fmt(s.hz, 1)}<small>Hz</small>` : "—";
    $("#pf-hz-sub").textContent = s.period.mean ? `ortalama aralık ${fmt(s.period.mean, 1)} ms · ayar ${st.min_interval_ms} ms` : "";
    $("#pf-track").innerHTML = s.track.p99 != null ? `${fmt(s.track.p99, 2)}<small>ms</small>` : "—";
    $("#pf-track-sub").textContent = s.full.max != null ? `tam arama en kötü ${fmt(s.full.max, 1)} ms` : "";
    $("#pf-read").innerHTML = s.read.p99 != null ? `${fmt(s.read.p99, 2)}<small>ms</small>` : "—";
    $("#pf-read-sub").textContent = s.write.p99 != null ? `yazma p99 ${fmt(s.write.p99, 2)} ms` : "yazma kapalı";
    $("#pf-rec").innerHTML = s.recommended_interval_ms ? `${s.recommended_interval_ms}<small>ms</small>` : "—";
    $("#pf-cur").textContent = `şu an ${st.min_interval_ms} ms`;
    const rows = [["ADS okuma", s.read], ["Çözüm (tümü)", s.solve], ["· takip", s.track], ["· tam arama", s.full], ["ADS yazma", s.write], ["Toplam iş", s.work], ["Çevrim aralığı", s.period]];
    $("#pf-table").innerHTML = rows.map(([n, w]) => `<tr><td>${n}</td><td class="r">${fmt(w.mean, 2)}</td><td class="r">${fmt(w.p50, 2)}</td><td class="r">${fmt(w.p99, 2)}</td><td class="r">${fmt(w.max, 2)}</td><td class="r muted">${w.n}</td></tr>`).join("");
    const since = new Date(s.since).toLocaleString("tr-TR");
    const kv = [["Toplam çevrim", fmt(s.cycles, 0)], ["Takip / tam arama", `${fmt(s.n_track, 0)} / ${fmt(s.n_full, 0)}`], ["PLC yazma", fmt(s.writes, 0)],
      ["Hata", fmt(s.errors, 0)], ["Yeniden bağlanma", fmt(s.reconnects, 0)], ["Çalışma süresi", dur(st.uptime_s)], ["İstatistik başlangıcı", since]];
    $("#pf-counts").innerHTML = kv.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("");
  }
  function dur(s) { const d = Math.floor(s / 86400), h = Math.floor((s % 86400) / 3600), m = Math.floor((s % 3600) / 60); return (d ? d + " g " : "") + h + " sa " + m + " dk"; }
  $("#pf-apply").onclick = () => guarded(async () => {
    const v = S.st && S.st.stats.recommended_interval_ms; if (!v) return;
    await api("/api/config", { cycle: { min_interval_ms: v } }); await loadConfig(); toast(`Minimum çevrim aralığı ${v} ms yapıldı`, "ok");
  });
  $("#pf-reset").onclick = () => guarded(async () => { await api("/api/stats/reset", {}); toast("İstatistikler sıfırlandı", "ok"); });

  /* ------------------------------------------------------------------ olaylar */
  let lastEv = -1;
  function renderEvents(evs) {
    if (!evs || !evs.length || evs[evs.length - 1].id === lastEv) return;
    lastEv = evs[evs.length - 1].id;
    const icon = { info: "i-info", warn: "i-alert", error: "i-x" };
    $("#events").innerHTML = evs.slice().reverse().map((e) => `<li class="${e.level}"><svg><use href="#${icon[e.level] || "i-info"}"/></svg><span class="muted num">${new Date(e.t).toLocaleString("tr-TR")}</span><span>${esc(e.text)}</span></li>`).join("");
  }

  /* ------------------------------------------------------------------ ayarlar */
  function fillSettings() {
    const c = S.cfg, m = S.meta;
    $$("#c-mode button").forEach((b) => b.classList.toggle("active", b.dataset.v === c.connection.mode));
    $("#c-net").value = c.connection.ams_net_id; $("#c-port").value = c.connection.ams_port; $("#c-ip").value = c.connection.ip || "";
    $("#in-table").innerHTML = m.inputs.map((x) => `<tr><td>${x.label}</td><td class="muted">${x.unit}</td><td><input type="text" class="mono" data-in="${x.key}" value="${esc(c.inputs[x.key])}"></td></tr>`).join("");
    let html = "", grp = "";
    for (const x of m.outputs) {
      if (x.group !== grp) { grp = x.group; html += `<tr class="grp"><td colspan="4">${grp === "main" ? "Ana çıktılar" : "İkincil çıktılar"}</td></tr>`; }
      const o = c.outputs[x.key];
      html += `<tr><td><button class="tgl ${o.enabled ? "on" : ""}" data-oen="${x.key}" role="switch"></button></td><td>${x.label}</td><td class="muted">${x.unit === "DINT" ? "DINT" : x.unit + " · LREAL"}</td><td><input type="text" class="mono" data-out="${x.key}" value="${esc(o.name)}"></td></tr>`;
    }
    $("#out-table").innerHTML = html;
    $$("[data-oen]").forEach((b) => (b.onclick = () => { b.classList.toggle("on"); markDirty(); }));
    $("#s-wasv").classList.toggle("on", c.write_when_asv); $("#s-upd").classList.toggle("on", c.update_check);
    const cy = c.cycle;
    $("#s-min").value = cy.min_interval_ms; $("#s-budget").value = cy.budget_ms; $("#s-full").value = cy.full_search_ms;
    $("#s-filter").value = cy.filter; $("#s-frozen").value = cy.frozen_s; $("#s-push").value = c.ui.push_hz;
    // girdi kutucukları
    $("#inputs").innerHTML = m.inputs.map((x) => `<div class="tile" id="in-${x.key}"><div class="lbl">${x.label}</div><div class="val">—<small>${x.unit}</small></div><div class="nm" title="${esc(c.inputs[x.key])}">${esc(c.inputs[x.key])}</div></div>`).join("");
    S.dirty = false; renderDirty(); renderSession();
  }
  function collect() {
    const ins = {}, outs = {};
    $$("[data-in]").forEach((i) => (ins[i.dataset.in] = i.value.trim()));
    $$("[data-out]").forEach((i) => (outs[i.dataset.out] = { name: i.value.trim(), enabled: $(`[data-oen="${i.dataset.out}"]`).classList.contains("on") }));
    return {
      connection: { mode: $("#c-mode .active").dataset.v, ams_net_id: $("#c-net").value.trim(), ams_port: +$("#c-port").value, ip: $("#c-ip").value.trim() },
      inputs: ins, outputs: outs,
      cycle: { min_interval_ms: +$("#s-min").value, budget_ms: +$("#s-budget").value, full_search_ms: +$("#s-full").value, filter: +$("#s-filter").value, frozen_s: +$("#s-frozen").value },
      ui: { push_hz: +$("#s-push").value },
      write_when_asv: $("#s-wasv").classList.contains("on"), update_check: $("#s-upd").classList.contains("on"),
    };
  }
  function markDirty() { S.dirty = true; renderDirty(); }
  function renderDirty() { $("#save-state").textContent = "Kaydedilmemiş değişiklikler var"; $("#savebar").classList.toggle("hidden", !S.dirty); }
  $("#view-settings").addEventListener("input", (e) => { if (e.target.matches("[data-in],[data-out],#c-net,#c-port,#c-ip,#s-min,#s-budget,#s-full,#s-frozen,#s-push")) markDirty(); });
  $("#view-settings").addEventListener("change", (e) => { if (e.target.matches("#s-filter")) markDirty(); });
  $$("#c-mode button").forEach((b) => (b.onclick = () => { $$("#c-mode button").forEach((x) => x.classList.toggle("active", x === b)); markDirty(); }));
  ["#s-wasv", "#s-upd"].forEach((id) => ($(id).onclick = () => { $(id).classList.toggle("on"); markDirty(); }));
  $("#revert").onclick = () => fillSettings();
  $("#save").onclick = () => guarded(async () => {
    const d = await api("/api/config", collect()); S.cfg = d.config; fillSettings(); toast("Ayarlar kaydedildi ve uygulandı", "ok");
  });
  window.addEventListener("beforeunload", (e) => { if (S.dirty) { e.preventDefault(); e.returnValue = ""; } });
  $("#test-btn").onclick = () => guarded(async () => {
    if (S.dirty) { toast("Önce değişiklikleri kaydedin", "err"); return; }
    const out = $("#test-out"); out.classList.remove("hidden"); out.innerHTML = `<span class="muted">Test ediliyor…</span>`;
    const r = await api("/api/test", {});
    if (r.error) { out.innerHTML = `<div class="notice err"><svg><use href="#i-x"/></svg><div>${esc(r.error)}</div></div>`; return; }
    const vals = r.values || {};
    const head = r.ok ? `<div class="notice"><svg><use href="#i-check"/></svg><div>Tüm semboller bulundu. PLC durumu <b>${esc(r.plc_state)}</b>, ADS gidiş-dönüş ${fmt(r.rtt_ms, 2)} ms.</div></div>`
      : `<div class="notice err"><svg><use href="#i-alert"/></svg><div>Bazı semboller bulunamadı. PLC durumu ${esc(r.plc_state)}.</div></div>`;
    const rows = Object.entries(r.symbols).map(([n, s]) => `<tr><td class="mono">${esc(n)}</td><td>${s.ok ? `<span style="color:var(--good)">✓</span> ${esc(s.type)}` : `<span style="color:var(--critical)">✗ ${esc(s.error)}</span>`}</td><td class="r num">${n in vals ? fmt(vals[n], 4) : ""}</td></tr>`).join("");
    out.innerHTML = head + `<table class="mt"><thead><tr><th>Sembol</th><th>Tip</th><th class="r">Okunan değer</th></tr></thead><tbody>${rows}</tbody></table>` + (vals._error ? `<div class="err-text">${esc(vals._error)}</div>` : "");
  });
  $("#pw-btn").onclick = () => guarded(async () => {
    await api("/api/password", { old: $("#pw-old").value, new: $("#pw-new").value });
    $("#pw-old").value = $("#pw-new").value = ""; toast("Parola değiştirildi", "ok");
  });

  /* ------------------------------------------------------------------ başlangıç */
  async function loadConfig() { const d = await api("/api/config"); S.cfg = d.config; S.meta = { inputs: d.inputs, outputs: d.outputs }; fillSettings(); }
  async function loadInfo() {
    const i = await api("/api/info"); S.info = i;
    $("#ver").textContent = "v" + i.version; document.title = `VCS Monitor v${i.version}`;
    $("#foot").textContent = `VCS Monitor v${i.version}`;
    const u = $("#upd"); if (i.update_available) { u.classList.remove("hidden"); u.textContent = `Yeni sürüm v${i.latest}`; u.href = i.latest_url; }
    const kv = [["Sürüm", "v" + i.version], ["Son yayınlanan sürüm", i.latest ? "v" + i.latest : "bilinmiyor (internet yok olabilir)"],
      ["Ayar ve günlük klasörü", `<span class="mono">${esc(i.data_dir)}</span>`],
      ["Ağ adresleri", (i.ips.length ? i.ips : ["—"]).map((ip) => `<span class="mono">http://${esc(ip)}:${i.port}</span>`).join("<br>")]];
    $("#about").innerHTML = kv.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("");
  }
  function connectStream() {
    const es = new EventSource("/api/stream");
    es.onmessage = (e) => { try { render(JSON.parse(e.data)); } catch (err) { console.error(err); } };
    es.onerror = () => { const pc = $("#pill-conn"); pc.querySelector(".dot").className = "dot critical"; pc.lastElementChild.textContent = "Sunucuya ulaşılamıyor"; };
  }
  async function init() {
    S.session = await api("/api/session");
    await Promise.all([loadInfo(), loadConfig()]);
    const [h, mp] = await Promise.all([api("/api/history"), api("/api/map")]);
    h.fields.forEach((f, i) => (S.idx[f] = i)); S.hist = h.rows; S.map = mp;
    maps = [new MapChart($("#map1"), mp["1"], "--series-1"), new MapChart($("#map2"), mp["2"], "--series-2")];
    buildCharts(); renderSession();
    const v = location.hash.slice(1); if (["panel", "charts", "perf", "settings", "events"].includes(v)) showView(v);
    connectStream();
    if (!S.session.has_password && S.session.local) login();
    setInterval(() => loadInfo().catch(() => {}), 10 * 60 * 1000);
  }
  init().catch((e) => toast("Başlatılamadı: " + e.message, "err"));
})();
