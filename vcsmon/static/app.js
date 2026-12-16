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
  const REGION_TR = { 0: "harita içi", "-1": "sol", 1: "sağ", "-2": "düşük devir", "-3": "yüksek devir", 99: "geçersiz" };
  const QUALITY = {
    valid: ["good", "i-check", "Geçerli"], warning: ["warning", "i-alert", "Uyarı"], trend: ["serious", "i-trend", "Eğilim"],
    invalid: ["critical", "i-x", "Geçersiz"], offline: ["neutral", "i-plug", "Bağlantı yok"],
  };
  const ZONE = {
    safe: ["good", "i-check", "Güvenli bölge"], caution: ["warning", "i-alert", "Güvenli hat aşıldı"],
    check: ["serious", "i-alert", "Kontrol hattı aşıldı"], surge: ["critical", "i-wave", "Pompaj hattı aşıldı"],
  };
  const MODE_HELP = {
    ads: "Girdiler PLC'den okunur, sonuçlar PLC'ye yazılır (normal çalışma).",
    simads: "Girdiler simülasyondan gelir, sonuçlar ADS ile gerçek PLC'ye yazılır. Kompresör çalışmadan PLC tarafını denemek için.",
    sim: "PLC kullanılmaz; arayüzü denemek içindir.",
  };

  // st: ekranda gösterilen durum (canlı ya da oynatılan kayıt), live: sunucudan gelen son canlı durum
  const S = { cfg: null, meta: null, hist: [], idx: {}, map: null, st: null, live: null, info: null, win: 60, dirty: false };
  let RP = null;  // kayıt oynatma durumu (null = canlı)

  /* ------------------------------------------------------------------ ağ */
  async function api(path, body) {
    const opt = body === undefined ? {} : { method: "POST", headers: { "Content-Type": "application/json", "X-VCS": "1" }, body: JSON.stringify(body) };
    const r = await fetch(path, opt);
    let d = {};
    try { d = await r.json(); } catch (e) { /* boş */ }
    if (!r.ok || d.ok === false) throw new Error(d.error || `HTTP ${r.status}`);
    return d;
  }
  function toast(msg, kind = "") {
    const t = document.createElement("div"); t.className = "toast " + kind; t.textContent = msg;
    $("#toasts").appendChild(t); setTimeout(() => t.remove(), kind === "err" ? 6000 : 3500);
  }
  async function act(fn) { try { await fn(); } catch (e) { toast(e.message, "err"); } }

  /* ------------------------------------------------------------------ tema & sekmeler */
  function applyThemeIcon() { $("#theme use").setAttribute("href", document.documentElement.dataset.theme === "light" ? "#i-moon" : "#i-sun"); }
  $("#theme").onclick = () => {
    const t = document.documentElement.dataset.theme === "light" ? "dark" : "light";
    document.documentElement.dataset.theme = t; localStorage.setItem("vcs-theme", t); resetColors(); applyThemeIcon(); redrawAll(); if (RP) drawStrip();
  };
  applyThemeIcon();
  function showView(v) {
    $$(".tab").forEach((b) => b.classList.toggle("active", b.dataset.view === v));
    $$(".view").forEach((s) => s.classList.toggle("active", s.id === "view-" + v));
    history.replaceState(null, "", "#" + v);
    if (v === "recs") loadRecs();
    if (window.VCSFit) window.VCSFit.apply();
    requestAnimationFrame(redrawAll);
  }
  $$(".tab").forEach((b) => (b.onclick = () => showView(b.dataset.view)));

  /* ------------------------------------------------------------------ ASV & yazma */
  $("#asv").onclick = () => act(async () => {
    const r = await api("/api/asv", { asv: S.live && S.live.asv ? 0 : 1 });
    if (S.live) S.live.asv = r.asv; renderAsv(r.asv);
  });
  function renderAsv(v) {
    const sw = $("#asv"); sw.classList.toggle("on", !!v); sw.setAttribute("aria-checked", v ? "true" : "false");
    $("#asv-title").textContent = v ? "Açık / teyitsiz" : "Kapalı (teyitli)";
    $("#asv-desc").textContent = v ? "Yalnızca eğilim" : "Tam hesap yapılır";
  }
  $("#write-tgl").onclick = () => act(async () => {
    const en = !(S.live && S.live.write.enabled);
    if (en && !confirm("PLC'ye yazma açılsın mı?\n\nHesaplanan değerler, Ayarlar sayfasındaki çıktı değişkenlerine her çevrimde yazılacak.")) return;
    const r = await api("/api/write", { enabled: en }); if (S.live) S.live.write.enabled = r.enabled; renderWrite(S.live);
  });
  function renderWrite(st) {
    const w = st.write, on = w.enabled;
    $("#write-tgl").classList.toggle("on", on); $("#write-tgl").setAttribute("aria-checked", on ? "true" : "false");
    let title = on ? "Açık" : "Kapalı", desc = "Hesaplanan değerler PLC'ye yazılmıyor", dot = "";
    if (on) {
      if (st.conn.mode === "sim") { title = "Açık · simülasyon"; desc = "Simülasyon modunda PLC'ye yazılmaz"; dot = "warning"; }
      else if (w.error) { title = "Hata"; desc = w.error; dot = "critical"; }
      else if (st.asv && !w.when_asv) { title = "Açık · beklemede"; desc = "ASV açıkken yazma kapalı (Ayarlar)"; dot = "warning"; }
      else if (w.active) { title = "Açık · yazılıyor"; desc = `${st.stats.hz ? fmt(st.stats.hz, 0) + " Hz · " : ""}her çevrimde tek ADS isteği`; dot = "good pulse"; }
      else { desc = "Bağlantı bekleniyor"; dot = "warning"; }
    }
    $("#write-title").textContent = title; $("#write-desc").textContent = desc;
    const p = $("#pill-write"); p.querySelector(".dot").className = "dot " + dot; p.lastElementChild.textContent = on ? "Yazma açık" : "Yazma kapalı";
  }

  /* ------------------------------------------------------------------ canlı durum */
  function setVal(el, v) {
    const d = +el.dataset.d || 0, unit = el.querySelector("small");
    let txt;
    if (el.dataset.pct) txt = v == null ? "—" : fmt(v * 100, 1) + " %";
    else txt = (el.dataset.sign && v > 0 ? "+" : "") + fmt(v, d) + (el.dataset.u && v != null ? " " + el.dataset.u : "");
    if (unit) el.firstChild.nodeValue = txt; else el.textContent = txt;
  }
  // rozet önceliği alarm seviyesiyle aynı: pompaj > tıkanma aşıldı > kontrol > tıkanmaya yakın > diğer
  const chokeWarn = () => (S.cfg && S.cfg.alarm ? S.cfg.alarm.choke_warn_pct : 5);
  function zoneInfo(z) {
    if (!z) return null;
    const ck = z.choke_pct;
    if (z.zone === "surge") return ZONE.surge;
    if (ck != null && ck < 0) return ["critical", "i-wave", "Tıkanma hattı aşıldı"];
    if (z.zone === "check") return ZONE.check;
    if (ck != null && ck < chokeWarn()) return ["warning", "i-alert", "Tıkanmaya yakın"];
    return ZONE[z.zone] || ["neutral", "i-info", "Hat aralığı dışı"];
  }
  function zoneHtml(z) {
    const m = zoneInfo(z); if (!m) return "";
    const tip = m[2] === "Hat aralığı dışı" ? "Nokta, pompaj/kontrol/güvenli hatlarının tanımlı debi aralığı dışında" : m[2];
    return `<span class="zone ${m[0]}" title="${esc(tip)}"><svg><use href="#${m[1]}"/></svg><span>${m[2]}</span></span>`;
  }
  const EST_BASE = ["Mdot_Corr", "PR_TT", "Mdot_Real", "RPM_Corr", "Eta"];
  // hesap geçersizken kademe için tahmini değer var mı
  const hasEst = (r, i) => !!(r && !r.Current && r.Est_Mode && r["Est_Mdot_Corr_" + i] != null && r["Est_PR_TT_" + i] != null);
  // nedeni Türkçeleştir; "KOD: açıklama" biçiminde açıklamayı göster
  function reasonText(x) {
    const m = /^([A-Z_]+):\s*(.*)$/.exec(x);
    if (m) return m[2];
    return REASON_TR[x] || x;
  }
  // durum kodları tek satırda; sığmayanlar "+N" ile (üzerine gelince tamamı)
  let lastCodes = null;
  function renderCodes(list) {
    const key = list.join("|"); if (key === lastCodes) return; lastCodes = key;
    const box = $("#st-codes"); box.title = list.join("\n");
    box.innerHTML = list.map((t) => `<span class="code">${esc(t)}</span>`).join("");
    const items = Array.from(box.children); if (!items.length) return;
    const W = box.clientWidth; let hidden = 0;
    // ilk kod her zaman görünür (gerekirse "…" ile kısaltılır); sığmayan sonrakiler gizlenir
    for (let i = items.length - 1; i >= 1; i--) {
      const last = items[i];
      if (last.offsetLeft + last.offsetWidth <= W - (hidden ? 40 : 0)) break;
      last.style.display = "none"; hidden++;
    }
    if (hidden) {
      items[0].style.maxWidth = `calc(100% - ${hidden === items.length - 1 ? 46 : 0}px)`;
      box.insertAdjacentHTML("beforeend", `<span class="code more">+${hidden}</span>`);
    }
  }
  function render(st) {
    S.live = st;
    renderTop(st);
    if (!RP) renderData(st);
    scheduleDraw();
  }
  // her zaman canlı: bağlantı, ASV/yazma, kayıt düğmesi, olaylar, canlı geçmiş
  function renderTop(st) {
    $("#ver").textContent = "v" + st.version;
    const c = st.conn, pc = $("#pill-conn");
    let cdot = "critical", ctext = "Bağlantı yok";
    if (c.connected && c.plc_state === "RUN") {
      cdot = "good"; ctext = c.mode === "sim" ? "Simülasyon" : c.mode === "simads" ? "Simülasyon → PLC " + c.target : "PLC · " + c.target;
    } else if (c.connected) { cdot = "warning"; ctext = "PLC " + (c.plc_state || "?"); }
    pc.querySelector(".dot").className = "dot " + cdot; pc.title = c.error || c.target;
    if (pc.lastElementChild.textContent !== ctext) { pc.lastElementChild.textContent = ctext; requestAnimationFrame(fitTopbar); }
    renderAsv(st.asv); renderWrite(st); renderRec(st.rec); renderAlarm(st.alarm);
    if (st.hist && (!S.hist.length || st.hist[0] > S.hist[S.hist.length - 1][0])) {
      S.hist.push(st.hist);
      if (S.hist.length > 6000) S.hist.splice(0, S.hist.length - 6000);
    }
    renderEvents(st.events);
    if (!S.fitted && window.VCSFit) { S.fitted = true; requestAnimationFrame(() => window.VCSFit.apply()); }
  }
  // hesap durumu, değerler, girdiler (canlı ya da kayıttan)
  function renderData(st) {
    S.st = st;
    const c = st.conn;
    const q = QUALITY[st.quality] || QUALITY.offline, r = st.result;
    let label = q[2];
    if (st.quality === "offline") label = !c.connected ? "Bağlantı yok" : c.plc_state !== "RUN" ? "PLC çalışmıyor" : "Hesap bekleniyor";
    const b = $("#st-badge"); b.className = "badge " + q[0];
    b.innerHTML = `<svg><use href="#${q[1]}"/></svg><span>${esc(label)}</span>`;
    let reason = "";
    if (st.quality === "offline") reason = c.error || "";
    else if (r && r.Reason) reason = reasonText(r.Reason) + (r.Est_Note ? " — " + r.Est_Note : "");
    const re = $("#st-reason"); re.textContent = reason; re.title = reason;
    const MODE = { TRACK: "Takip", FULL: "Tam arama", ASV: "ASV açık" };
    $("#st-mode").textContent = st.replay ? `Kayıt · ${clock(st.t)} · ASV ${st.asv ? 1 : 0}` :
      (r ? `${MODE[r.Solve_Mode] || r.Solve_Mode} · ${fmt(r.Solve_ms, 1)} ms` : "") + (st.stats.hz ? ` · ${fmt(st.stats.hz, 0)} Hz` : "");
    renderCodes(r && r.Status ? r.Status.split("|").filter((x) => x && x !== "OK").map((k) => STATUS_TR[k] || k) : []);
    const ok = r && r.Current;
    $("#st-kv").innerHTML = [["Çözüm sayısı", r ? fmt(r.Root_Count, 0) : "—"], ["Yatak payı (bleed)", ok ? fmt(r.Bleed_pct, 2) + " %" : "—"],
      ["Emiş kızgınlığı", ok ? fmt(r.SH_suc_K, 1) + " K" : "—"],
      ["Son geçerli hesap", !r ? "—" : r.Current ? "şimdi" : r.Display_Age_ms > 0 ? `${fmt(r.Display_Age_ms / 1000, 1)} sn önce` : "yok"]]
      .map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("");
    // değerler
    const stale = !r || !r.Current;
    const estOn = { 1: hasEst(r, 1), 2: hasEst(r, 2) };
    $$("[data-k]").forEach((el) => {
      const k = el.dataset.k, m = /^(\w+)_([12])$/.exec(k);
      const useEst = m && estOn[m[2]] && EST_BASE.includes(m[1]);
      setVal(el, r ? r[useEst ? "Est_" + k : k] : null);
    });
    const al = st.alarm || {};
    for (const i of [1, 2]) {
      const card = $("#stage" + i);
      card.classList.toggle("stale", stale && !estOn[i]); card.classList.toggle("est", estOn[i]);
      $("#est" + i).classList.toggle("hidden", !estOn[i]);
      const g = r ? r["Region_" + i] : null;
      $("#reg" + i).textContent = g == null ? "—" : `${g} · ${REGION_TR[g] || ""}`;
      const z = st.surge && st.surge[i];
      const zh = zoneHtml(z); if ($("#zone" + i).dataset.h !== zh) { $("#zone" + i).innerHTML = zh; $("#zone" + i).dataset.h = zh; }
      $("#margin" + i).textContent = z ? `${z.margin_pct != null ? fmt(z.margin_pct, 0) : "—"} · ${z.choke_pct != null ? fmt(z.choke_pct, 0) : "—"} %` : "—";
      $("#margin" + i).title = z ? `Pompaja PR payı ${fmt(z.margin_pct, 1)} %\nTıkanmaya debi payı ${fmt(z.choke_pct, 1)} %` : "";
      const lv = Math.abs((al[i] || {}).level || 0);
      for (const el of [card, $("#mapcard" + i)]) { el.classList.toggle("alarm-w", lv === 1); el.classList.toggle("alarm-a", lv === 2); }
    }
    // girdiler
    const ins = st.inputs || {};
    if (S.meta) S.meta.inputs.forEach((m) => {
      const el = $("#in-" + m.key); if (!el) return;
      el.firstChild.nodeValue = fmt(ins[m.key], m.key === "RPM" ? 0 : m.unit === "°C" ? 2 : 4);
    });
    $("#frozen").textContent = st.replay ? "kayıttan" : st.frozen_s >= 3 ? `${fmt(st.frozen_s, 0)} sn'dir değişmiyor` : c.mode !== "ads" ? "simülasyon" : "";
  }

  /* ------------------------------------------------------------------ çizim */
  let maps = [], tcharts = [], perfChart = null, drawPending = false;
  function scheduleDraw() { if (!drawPending) { drawPending = true; requestAnimationFrame(() => { drawPending = false; redrawAll(); }); } }
  function sliceFrom(t0) { let lo = 0; while (lo < S.hist.length && S.hist[lo][0] < t0) lo++; return S.hist.slice(lo); }
  function redrawAll() {
    const view = ($(".view.active") || {}).id, now = RP ? RP.start + RP.cur * 1000 : Date.now(), I = RP ? RP.idx : S.idx;
    const slice = (t0) => (RP ? rpSlice(t0, now) : sliceFrom(t0));
    if (view === "view-panel") {
      const recent = slice(now - 60000);
      $$("canvas[data-spark]").forEach((cv) => spark(cv, recent.map((r) => r[I[cv.dataset.spark]]), cv.dataset.spark.endsWith("1") ? "--series-1" : "--series-2"));
      const r = S.st && S.st.result, valid = S.st && ["valid", "warning", "trend"].includes(S.st.quality);
      maps.forEach((m, k) => {
        const i = k + 1, mx = I["Mdot_Corr_" + i], pr = I["PR_TT_" + i];
        const ok = !!(valid && r && r.Current);
        // geçersiz sonuç (0 değerleri) ne nokta ne iz olarak haritaya girer
        if (ok) S.okAt = now; else if (!S.okAt) S.okAt = 0;
        const stale = !ok && now - S.okAt > 3000;  // kısa kesintilerde iz kalır, uzun geçersizlikte silinir
        const trail = stale ? [] : recent.filter((x) => x[mx] != null && x[mx] > 0 && x[pr] >= 1).map((x) => [x[mx], x[pr]]);
        // geçersizken: hesap mümkünse tahmini nokta (kesikli) + hata mesajı
        const est = !ok && hasEst(r, i), P = ok ? "" : est ? "Est_" : null;
        const pt = P !== null ? [r[P + "Mdot_Corr_" + i], r[P + "PR_TT_" + i]] : null;
        const why = ok ? "" : S.st && S.st.quality === "offline" ? (S.st.conn.error || "Bağlantı yok / PLC çalışmıyor") :
          (r && r.Reason ? "Geçersiz: " + reasonText(r.Reason) : "Geçersiz: ilk çözüm yok") + (est ? " · tahmini nokta" : "");
        const z = S.st && S.st.surge && S.st.surge[i];
        const info = pt ? `<div class="r">Harita debisi<b>${fmt(r[P + "Mdot_Corr_" + i], 4)} kg/s</b></div><div class="r">PR (TT)<b>${fmt(r[P + "PR_TT_" + i], 4)}</b></div>` +
          `<div class="r">Düz. devir<b>${fmt(r[P + "RPM_Corr_" + i], 0)} rpm</b></div><div class="r">Verim<b>${fmt(r[P + "Eta_" + i] * 100, 1)} %</b></div>` +
          (z && z.margin_pct != null ? `<div class="r">Pompaja PR payı<b>${fmt(z.margin_pct, 1)} %</b></div>` : "") +
          (z && z.choke_pct != null ? `<div class="r">Tıkanmaya debi payı<b>${fmt(z.choke_pct, 1)} %</b></div>` : "") +
          (est && r.Est_Note ? `<div class="r" style="max-width:280px;white-space:normal">${esc(r.Est_Note)}</div>` : "") : "";
        m.set(pt, trail, ok, info, why);
      });
    } else if (view === "view-charts") {
      if (RP && !S.win) { const t1 = RP.start + RP.dur * 1000; tcharts.forEach((c) => c.set(RP.ov, I, RP.start, t1)); return; }
      const t0 = now - (S.win || 60) * 1000, rows = slice(t0);
      tcharts.forEach((c) => c.set(rows, I, t0, now));
    } else if (view === "view-perf") {
      renderPerf();
      const ln = Date.now();
      if (perfChart) perfChart.set(sliceFrom(ln - 300000), S.idx, ln - 300000, ln);
    }
  }
  window.addEventListener("resize", () => { scheduleDraw(); if (RP) { drawStrip(); updateBar(); } });
  window.addEventListener("vcs-fit", () => { lastCodes = null; scheduleDraw(); });
  $("#zoom-out").onclick = () => window.VCSFit.step(-1);
  $("#zoom-in").onclick = () => window.VCSFit.step(1);
  $("#zoom-val").ondblclick = () => window.VCSFit.reset();
  /* ------------------------------------------------------------------ grafikler: düzenlenebilir düzen
     Düzen sunucuda (config.json → charts) saklanır: tüm bilgisayarlarda aynı görünür ve
     tarayıcı temizlense de kaybolmaz. */
  // anahtar: [etiket, birim, ondalık, grup, (taban ad, kademe), çarpan]
  const FIELDS = {
    RPM: ["Mil devri", "rpm", 0, "Girdiler"], P_suc_barA: ["Emiş basıncı", "barA", 4, "Girdiler"],
    T_suc_C: ["Emiş sıcaklığı", "°C", 2, "Girdiler"], P_cross_barA: ["Ara basınç", "barA", 4, "Girdiler"],
    P_dis_barA: ["Basma basıncı", "barA", 4, "Girdiler"], T_dis_C: ["Basma sıcaklığı", "°C", 2, "Girdiler"],
    Mdot_Bearing: ["Yatak debisi", "kg/s", 4, "Diğer"], T_dis_pred_C: ["Tahmini basma sıc.", "°C", 2, "Diğer"],
    Delta_T_dis_K: ["Basma sıc. hatası", "K", 2, "Diğer"], solve_ms: ["Çözüm süresi", "ms", 2, "Diğer"],
  };
  for (const i of [1, 2]) Object.assign(FIELDS, {
    ["Mdot_Corr_" + i]: ["Harita debisi", "kg/s", 4, "Kademe " + i, i], ["PR_TT_" + i]: ["Basınç oranı (TT)", "", 4, "Kademe " + i, i],
    ["Mdot_Real_" + i]: ["Gerçek debi", "kg/s", 4, "Kademe " + i, i], ["Eta_" + i]: ["Verim", "%", 1, "Kademe " + i, i, 100],
    ["RPM_Corr_" + i]: ["Düzeltilmiş devir", "rpm", 0, "Kademe " + i, i], ["Margin_" + i]: ["Pompaja PR payı", "%", 1, "Kademe " + i, i],
  });
  const GROUPS = ["Girdiler", "Kademe 1", "Kademe 2", "Diğer"];
  const DEFAULT_CHARTS = {
    cols: 2, window_s: 60, items: [
      ["Harita debisi", ["Mdot_Corr_1", "Mdot_Corr_2"]], ["Basınç oranı (TT)", ["PR_TT_1", "PR_TT_2"]],
      ["Gerçek debi", ["Mdot_Real_1", "Mdot_Real_2"]], ["Verim", ["Eta_1", "Eta_2"]], ["Mil devri", ["RPM"]],
      ["Basma sıcaklığı hatası", ["Delta_T_dis_K"]], ["Basınçlar", ["P_suc_barA", "P_cross_barA", "P_dis_barA"]],
      ["Sıcaklıklar", ["T_suc_C", "T_dis_C"]],
    ].map(([title, keys]) => ({ title, keys, y: "auto", span: 1, rows: 1 })),
  };
  const clone = (x) => JSON.parse(JSON.stringify(x));
  let CH = clone(DEFAULT_CHARTS), editing = false;
  const fullLabel = (k) => { const f = FIELDS[k]; return f[4] ? `${f[0]} · K${f[4]}` : f[0]; };
  // ortak taban ad varsa (ör. iki kademenin harita debisi) açıklamada "Kademe 1/2" yeter
  function chartMeta(it) {
    const fs = it.keys.map((k) => FIELDS[k]), sameBase = fs.every((f) => f[0] === fs[0][0]) && fs.length > 1;
    const units = [...new Set(fs.map((f) => f[1]))], unit = units.length === 1 ? units[0] : "";
    const title = it.title || (sameBase || fs.length === 1 ? fs[0][0] : it.keys.map(fullLabel).join(", "));
    const series = it.keys.map((k, n) => {
      const f = FIELDS[k];
      return { key: k, label: sameBase && f[4] ? "Kademe " + f[4] : fullLabel(k), color: `--series-${n + 1}`, unit: f[1], digits: f[2], mul: f[5] };
    });
    return { title, unit, mixed: units.length > 1, series, digits: Math.max(...fs.map((f) => f[2])) };
  }
  function buildCharts() {
    const box = $("#charts"); box.innerHTML = "";
    box.style.setProperty("--cols", CH.cols);
    $$("#cols button").forEach((b) => b.classList.toggle("active", +b.dataset.c === CH.cols));
    $$("#win button").forEach((b) => b.classList.toggle("active", +b.dataset.s === CH.window_s)); S.win = CH.window_s;
    tcharts = CH.items.map((it, i) => {
      const m = chartMeta(it), card = document.createElement("div"); card.className = "card";
      card.style.gridColumn = `span ${Math.min(it.span || 1, CH.cols)}`; card.style.gridRow = `span ${it.rows || 1}`;
      const legend = m.series.length > 1 ? `<span class="legend">${m.series.map((x) => `<span><i style="background:var(${x.color})"></i>${esc(x.label)}</span>`).join("")}</span>` : "";
      const tools = `<span class="ch-tools"><button data-act="left" title="Öne al"><svg><use href="#i-left"/></svg></button><button data-act="right" title="Arkaya al"><svg><use href="#i-right"/></svg></button>` +
        `<button data-act="edit" title="Düzenle"><svg><use href="#i-gear"/></svg></button><button data-act="del" class="del" title="Sil"><svg><use href="#i-x"/></svg></button></span>`;
      card.innerHTML = `<h3><span class="ttl">${esc(m.title)}${m.unit ? ` <span class="muted u">[${esc(m.unit)}]</span>` : ""}</span>${legend}${tools}</h3><div class="chart fill"></div>`;
      card.querySelectorAll(".ch-tools button").forEach((b) => (b.onclick = () => chartAction(b.dataset.act, i)));
      card.ondblclick = () => { if (editing) openEditor(i); };
      box.appendChild(card);
      return new TimeChart(card.querySelector(".chart"), {
        height: "fill", unit: m.unit, digits: m.digits, series: m.series, zero: it.y === "zero",
        ymin: it.y === "fixed" ? it.ymin : null, ymax: it.y === "fixed" ? it.ymax : null,
      });
    });
    if (!perfChart) perfChart = new TimeChart($("#perf-chart"), { unit: "ms", digits: 2, height: 200, zero: true, series: [{ key: "solve_ms", label: "Çözüm süresi", color: "--series-1" }] });
    if (window.VCSFit) requestAnimationFrame(() => window.VCSFit.apply());
    scheduleDraw();
  }
  let saveTimer = null;
  function saveCharts(reset) {
    clearTimeout(saveTimer);
    saveTimer = setTimeout(() => act(async () => {
      const r = await api("/api/charts", { charts: reset ? null : CH });
      if (S.cfg) S.cfg.charts = r.charts;
      toast(reset ? "Grafik düzeni varsayılana döndü" : "Grafik düzeni kaydedildi", "ok");
    }), reset ? 0 : 500);
  }
  function setCharts(c, save) { CH = c; buildCharts(); if (save) saveCharts(); }
  function chartAction(a, i) {
    const items = CH.items;
    if (a === "left" && i > 0) [items[i - 1], items[i]] = [items[i], items[i - 1]];
    else if (a === "right" && i < items.length - 1) [items[i + 1], items[i]] = [items[i], items[i + 1]];
    else if (a === "edit") return openEditor(i);
    else if (a === "del") {
      if (items.length <= 1) return toast("En az bir grafik kalmalı", "err");
      if (!confirm(`"${chartMeta(items[i]).title}" grafiği silinsin mi?`)) return;
      items.splice(i, 1);
    } else return;
    setCharts(CH, true);
  }
  $$("#win button").forEach((b) => (b.onclick = () => {
    if (+b.dataset.s === 0) { S.win = 0; $$("#win button").forEach((x) => x.classList.toggle("active", x === b)); return scheduleDraw(); }
    CH.window_s = +b.dataset.s; setCharts(CH, true);
  }));
  $$("#cols button").forEach((b) => (b.onclick = () => { CH.cols = +b.dataset.c; setCharts(CH, true); }));
  $("#ch-edit").onclick = () => {
    editing = !editing; $("#view-charts").classList.toggle("editing", editing);
    $("#ch-edit span").textContent = editing ? "Bitti" : "Düzenle"; $("#ch-edit").classList.toggle("primary", editing);
    $("#ch-hint").textContent = editing ? "Oklarla sırayı değiştirin, ⚙ ile serileri, ekseni ve boyutu ayarlayın. Değişiklikler hemen kaydedilir." :
      "Fareyle üzerine gelince değerler görünür. Boşluklar hesabın geçersiz olduğu anlardır.";
  };
  $("#ch-add").onclick = () => { if (CH.items.length >= 16) return toast("En fazla 16 grafik", "err"); openEditor(-1); };
  $("#ch-reset").onclick = () => { if (confirm("Grafik düzeni varsayılana dönsün mü?")) { CH = clone(DEFAULT_CHARTS); buildCharts(); saveCharts(true); } };

  // ---- grafik düzenleme penceresi
  let edIdx = -1, ed = null;
  function segPick(sel, v) { $$(sel + " button").forEach((b) => b.classList.toggle("active", b.dataset.v === String(v))); }
  function renderSeries() {
    const box = $("#chm-series");
    box.innerHTML = GROUPS.map((g) => `<div class="grp"><b>${g}</b>${Object.keys(FIELDS).filter((k) => FIELDS[k][3] === g).map((k) => {
      const n = ed.keys.indexOf(k), on = n >= 0, full = ed.keys.length >= 6 && !on;
      return `<label class="${full ? "off" : ""}"><input type="checkbox" data-k="${k}" ${on ? "checked" : ""} ${full ? "disabled" : ""}>` +
        `<span class="sw" style="${on ? `background:var(--series-${n + 1})` : ""}"></span><span class="nm" title="${esc(fullLabel(k))}">${esc(FIELDS[k][0])}</span><small class="muted">${FIELDS[k][1] ? " " + esc(FIELDS[k][1]) : ""}</small></label>`;
    }).join("")}</div>`).join("");
    box.querySelectorAll("input").forEach((i) => (i.onchange = () => {
      const k = i.dataset.k; if (i.checked) ed.keys.push(k); else ed.keys = ed.keys.filter((x) => x !== k);
      renderSeries();
    }));
    $("#chm-warn").classList.toggle("hidden", new Set(ed.keys.map((k) => FIELDS[k][1])).size < 2);
  }
  function openEditor(i) {
    edIdx = i; ed = i < 0 ? { title: "", keys: [], y: "auto", span: 1, rows: 1 } : clone(CH.items[i]);
    $("#chm-h").textContent = i < 0 ? "Yeni grafik" : "Grafiği düzenle";
    $("#chm-title").value = ed.title || ""; $("#chm-min").value = ed.ymin ?? ""; $("#chm-max").value = ed.ymax ?? "";
    segPick("#chm-y", ed.y); segPick("#chm-span", ed.span || 1); segPick("#chm-rows", ed.rows || 1);
    $$(".yfix").forEach((e) => e.classList.toggle("hidden", ed.y !== "fixed"));
    $("#chm-err").textContent = ""; renderSeries();
    $("#ch-modal").classList.remove("hidden"); $("#chm-title").focus();
  }
  $$("#chm-y button").forEach((b) => (b.onclick = () => { ed.y = b.dataset.v; segPick("#chm-y", ed.y); $$(".yfix").forEach((e) => e.classList.toggle("hidden", ed.y !== "fixed")); }));
  $$("#chm-span button").forEach((b) => (b.onclick = () => { ed.span = +b.dataset.v; segPick("#chm-span", ed.span); }));
  $$("#chm-rows button").forEach((b) => (b.onclick = () => { ed.rows = +b.dataset.v; segPick("#chm-rows", ed.rows); }));
  const closeEditor = () => $("#ch-modal").classList.add("hidden");
  $("#chm-cancel").onclick = closeEditor;
  $("#ch-modal").addEventListener("mousedown", (e) => { if (e.target.id === "ch-modal") closeEditor(); });
  document.addEventListener("keydown", (e) => { if (e.key === "Escape" && !$("#ch-modal").classList.contains("hidden")) closeEditor(); });
  $("#chm-ok").onclick = () => {
    const err = (m) => ($("#chm-err").textContent = m);
    if (!ed.keys.length) return err("En az bir seri seçin");
    ed.title = $("#chm-title").value.trim();
    if (ed.y === "fixed") {
      const lo = parseFloat($("#chm-min").value), hi = parseFloat($("#chm-max").value);
      if (!(isFinite(lo) && isFinite(hi) && lo < hi)) return err("Sabit eksen için alt sınır üst sınırdan küçük olmalı");
      ed.ymin = lo; ed.ymax = hi;
    } else { delete ed.ymin; delete ed.ymax; }
    if (edIdx < 0) CH.items.push(ed); else CH.items[edIdx] = ed;
    closeEditor(); setCharts(CH, true);
  };

  /* ------------------------------------------------------------------ harita görünümü (eksen sınırları)
     Sunucuda saklanır (config.json → maps): tüm bilgisayarlarda aynı. */
  let MAPV = { 1: { mode: "full" }, 2: { mode: "full" } }, mpIdx = 1, mpMode = "full";
  const MAP_DESC = {
    full: "Tüm harita görünür. Nokta harita dışına çıkarsa eksen onu da kapsayacak kadar genişler.",
    focus: "Eksenler çalışma noktası ve son izin çevresine yakınlaşır; nokta kenara gelince pencere kayar. Geçerli nokta yoksa tam harita gösterilir.",
    fixed: "Eksen sınırlarını siz belirlersiniz. Nokta bu aralığın dışına çıkarsa haritada uyarı görünür.",
  };
  function applyMapViews() {
    maps.forEach((m, k) => m.setView(MAPV[k + 1] || MAPV[String(k + 1)]));
    $$(".mapcfg").forEach((b) => { const v = MAPV[b.dataset.map]; b.classList.toggle("on", !!v && v.mode !== "full"); });
  }
  function setMapMode(v) {
    mpMode = v; $$("#mpm-mode button").forEach((b) => b.classList.toggle("active", b.dataset.v === v));
    $("#mpm-desc").textContent = MAP_DESC[v]; $("#mpm-fixed").classList.toggle("off", v !== "fixed");
  }
  $$(".mapcfg").forEach((b) => (b.onclick = () => {
    mpIdx = +b.dataset.map; const v = MAPV[mpIdx] || { mode: "full" }, m = maps[mpIdx - 1];
    $("#mpm-h").textContent = `Kademe ${mpIdx} haritası — görünüm`;
    // sabit sınırlar: kayıtlı değerler, yoksa şu anki görünüm
    const cur = m && m.last, r4 = (x) => +(+x).toFixed(4);
    const f = v.mode === "fixed" ? v : cur ? { xmin: cur.xt.lo, xmax: cur.xt.hi, ymin: cur.yt.lo, ymax: cur.yt.hi } : {};
    $("#mpm-x0").value = f.xmin != null ? r4(f.xmin) : ""; $("#mpm-x1").value = f.xmax != null ? r4(f.xmax) : "";
    $("#mpm-y0").value = f.ymin != null ? r4(f.ymin) : ""; $("#mpm-y1").value = f.ymax != null ? r4(f.ymax) : "";
    $("#mpm-both").checked = false; $("#mpm-err").textContent = "";
    setMapMode(v.mode || "full"); $("#map-modal").classList.remove("hidden");
  }));
  $$("#mpm-mode button").forEach((b) => (b.onclick = () => setMapMode(b.dataset.v)));
  const closeMap = () => $("#map-modal").classList.add("hidden");
  $("#mpm-cancel").onclick = closeMap;
  $("#map-modal").addEventListener("mousedown", (e) => { if (e.target.id === "map-modal") closeMap(); });
  document.addEventListener("keydown", (e) => { if (e.key === "Escape" && !$("#map-modal").classList.contains("hidden")) closeMap(); });
  $("#mpm-ok").onclick = () => act(async () => {
    const err = (t) => ($("#mpm-err").textContent = t);
    const v = { mode: mpMode };
    if (mpMode === "fixed") {
      const n = (id) => parseFloat($(id).value);
      Object.assign(v, { xmin: n("#mpm-x0"), xmax: n("#mpm-x1"), ymin: n("#mpm-y0"), ymax: n("#mpm-y1") });
      if (![v.xmin, v.xmax, v.ymin, v.ymax].every(isFinite)) return err("Dört sınırı da girin");
      if (!(v.xmin >= 0 && v.xmin < v.xmax)) return err("Debi: alt sınır 0 veya üstü ve üst sınırdan küçük olmalı");
      if (!(v.ymin >= 0 && v.ymin < v.ymax)) return err("PR: alt sınır 0 veya üstü ve üst sınırdan küçük olmalı");
    }
    const next = { 1: MAPV[1] || { mode: "full" }, 2: MAPV[2] || { mode: "full" } };
    next[mpIdx] = v;
    if ($("#mpm-both").checked) next[mpIdx === 1 ? 2 : 1] = { ...v };
    try {
      const r = await api("/api/maps", { maps: next });
      MAPV = r.maps || { 1: { mode: "full" }, 2: { mode: "full" } };
    } catch (e) { return err(e.message); }
    applyMapViews(); closeMap(); toast("Harita görünümü kaydedildi", "ok");
  });

  /* ------------------------------------------------------------------ performans */
  function renderPerf() {
    const st = S.live; if (!st) return; const s = st.stats;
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
    const kv = [["Toplam çevrim", fmt(s.cycles, 0)], ["Takip / tam arama", `${fmt(s.n_track, 0)} / ${fmt(s.n_full, 0)}`], ["PLC yazma", fmt(s.writes, 0)],
      ["Hata", fmt(s.errors, 0)], ["Yeniden bağlanma", fmt(s.reconnects, 0)], ["Çalışma süresi", dur(st.uptime_s)], ["İstatistik başlangıcı", new Date(s.since).toLocaleString("tr-TR")]];
    if (st.rec && st.rec.active) kv.push(["Kayıt: yazılan / atlanan satır", `${fmt(st.rec.rows, 0)} / <span style="color:${st.rec.dropped ? "var(--critical)" : "inherit"}">${fmt(st.rec.dropped, 0)}</span>`]);
    $("#pf-counts").innerHTML = kv.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("");
  }
  function dur(s) { const d = Math.floor(s / 86400), h = Math.floor((s % 86400) / 3600), m = Math.floor((s % 3600) / 60); return (d ? d + " g " : "") + h + " sa " + m + " dk"; }
  $("#pf-apply").onclick = () => act(async () => {
    const v = S.live && S.live.stats.recommended_interval_ms; if (!v) return;
    await api("/api/config", { cycle: { min_interval_ms: v } }); await loadConfig(); toast(`Minimum çevrim aralığı ${v} ms yapıldı`, "ok");
  });
  $("#pf-reset").onclick = () => act(async () => { await api("/api/stats/reset", {}); toast("İstatistikler sıfırlandı", "ok"); });

  /* ------------------------------------------------------------------ olaylar */
  let lastEv = -1;
  function renderEvents(evs) {
    if (!evs || !evs.length || evs[evs.length - 1].id === lastEv) return;
    lastEv = evs[evs.length - 1].id;
    const icon = { info: "i-info", warn: "i-alert", error: "i-x" };
    $("#events").innerHTML = evs.slice().reverse().map((e) => `<li class="${e.level}"><svg><use href="#${icon[e.level] || "i-info"}"/></svg><span class="muted num">${new Date(e.t).toLocaleString("tr-TR")}</span><span>${esc(e.text)}</span></li>`).join("");
  }

  /* ------------------------------------------------------------------ ayarlar */
  function setMode(v) {
    $$("#c-mode button").forEach((b) => b.classList.toggle("active", b.dataset.v === v));
    $("#c-mode-help").textContent = MODE_HELP[v] || "";
  }
  function fillSettings() {
    const c = S.cfg, m = S.meta;
    setMode(c.connection.mode);
    $("#c-net").value = c.connection.ams_net_id; $("#c-port").value = c.connection.ams_port; $("#c-ip").value = c.connection.ip || "";
    $("#in-table").innerHTML = m.inputs.map((x) => `<tr><td>${x.label}</td><td class="muted">${x.unit}</td><td><input type="text" class="mono" data-in="${x.key}" value="${esc(c.inputs[x.key])}"></td></tr>`).join("");
    let html = "", grp = "";
    for (const x of m.outputs) {
      if (x.group !== grp) { grp = x.group; html += `<tr class="grp"><td colspan="4">${grp === "main" ? "Ana çıktılar" : grp === "alarm" ? "Alarm çıktıları (−2 pompaj alarmı, −1 pompaj uyarısı, 0 normal, +1 tıkanma uyarısı, +2 tıkanma alarmı)" : "İkincil çıktılar"}</td></tr>`; }
      const o = c.outputs[x.key];
      html += `<tr><td><button class="tgl ${o.enabled ? "on" : ""}" data-oen="${x.key}" role="switch"></button></td><td>${x.label}</td><td class="muted">${x.unit === "DINT" ? "DINT" : x.unit + " · LREAL"}</td><td><input type="text" class="mono" data-out="${x.key}" value="${esc(o.name)}"></td></tr>`;
    }
    $("#out-table").innerHTML = html;
    $$("[data-oen]").forEach((b) => (b.onclick = () => { b.classList.toggle("on"); markDirty(); }));
    $("#s-wasv").classList.toggle("on", c.write_when_asv); $("#s-upd").classList.toggle("on", c.update_check);
    const cy = c.cycle;
    $("#s-min").value = cy.min_interval_ms; $("#s-budget").value = cy.budget_ms; $("#s-full").value = cy.full_search_ms;
    $("#s-filter").value = cy.filter; $("#s-frozen").value = cy.frozen_s; $("#s-push").value = c.ui.push_hz;
    const ac = c.alarm || { choke_warn_pct: 5, delay_s: 1 };
    $("#s-chokewarn").value = ac.choke_warn_pct; $("#s-alarmdelay").value = ac.delay_s; $("#s-sound").classList.toggle("on", soundOn());
    const rc = c.recording || { rate_hz: 10, dir: "" };
    setRate(rc.rate_hz); $("#s-recdir").value = rc.dir || "";
    // paneldeki girdi listesi
    $("#inputs").innerHTML = m.inputs.map((x) => `<dt title="${esc(c.inputs[x.key])}">${x.label}</dt><dd title="${esc(c.inputs[x.key])}"><span id="in-${x.key}">—<small>${x.unit}</small></span></dd>`).join("");
    S.dirty = false; renderDirty();
    if (window.VCSFit) requestAnimationFrame(() => window.VCSFit.apply());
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
      alarm: { choke_warn_pct: +$("#s-chokewarn").value, delay_s: +$("#s-alarmdelay").value },
      recording: { rate_hz: +($("#s-rate .active") || { dataset: { v: 10 } }).dataset.v, dir: $("#s-recdir").value.trim() },
      write_when_asv: $("#s-wasv").classList.contains("on"), update_check: $("#s-upd").classList.contains("on"),
    };
  }
  function markDirty() { S.dirty = true; renderDirty(); }
  function renderDirty() { $("#savebar").classList.toggle("hidden", !S.dirty); }
  $("#view-settings").addEventListener("input", (e) => { if (e.target.matches("input")) markDirty(); });
  $("#view-settings").addEventListener("change", (e) => { if (e.target.matches("select")) markDirty(); });
  $$("#c-mode button").forEach((b) => (b.onclick = () => { setMode(b.dataset.v); markDirty(); }));
  ["#s-wasv", "#s-upd"].forEach((id) => ($(id).onclick = () => { $(id).classList.toggle("on"); markDirty(); }));
  $("#revert").onclick = () => fillSettings();
  // kayıt boyutu tahmini: satır başına ~260 bayt (CSV, 34 sütun)
  function setRate(v) {
    $$("#s-rate button").forEach((b) => b.classList.toggle("active", +b.dataset.v === +v));
    const hz = +v || (S.live && S.live.stats.hz) || (S.cfg ? 1000 / S.cfg.cycle.min_interval_ms : 50);
    const mbh = (hz * 260 * 3600) / 1e6;
    $("#s-rate-help").textContent = `${+v ? "" : `şu an ~${fmt(hz, 0)} Hz · `}≈ ${fmt(mbh, mbh < 10 ? 1 : 0)} MB/saat · 12 saat ≈ ${size(mbh * 12e6)}. ` +
      "Hızlı değişimleri görmek için yüksek, uzun kayıtlar için düşük hız seçin. 100 MB'ı geçen kayıt parçalara bölünür.";
  }
  $$("#s-rate button").forEach((b) => (b.onclick = () => { setRate(b.dataset.v); markDirty(); }));
  $("#save").onclick = () => act(async () => {
    const d = await api("/api/config", collect()); S.cfg = d.config; fillSettings(); toast("Ayarlar kaydedildi ve uygulandı", "ok");
  });
  window.addEventListener("beforeunload", (e) => { if (S.dirty) { e.preventDefault(); e.returnValue = ""; } });
  $("#test-btn").onclick = () => act(async () => {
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



  /* ------------------------------------------------------------------ alarm göstergesi ve sesi (canlı) */
  const ALV = { "-2": "Pompaj alarmı", "-1": "Pompaj uyarısı", 1: "Tıkanma uyarısı", 2: "Tıkanma alarmı" };
  let alarmKey = "", muted = false, beepTimer = null, actx = null;
  const soundOn = () => localStorage.getItem("vcs-alarm-sound") !== "0";
  function beep() {
    try {
      actx = actx || new (window.AudioContext || window.webkitAudioContext)();
      if (actx.state === "suspended") actx.resume();
      const t = actx.currentTime;
      [0, 0.28].forEach((d) => {
        const o = actx.createOscillator(), g = actx.createGain();
        o.type = "square"; o.frequency.value = 880; g.gain.setValueAtTime(0.0001, t + d);
        g.gain.exponentialRampToValueAtTime(0.12, t + d + 0.02); g.gain.exponentialRampToValueAtTime(0.0001, t + d + 0.2);
        o.connect(g); g.connect(actx.destination); o.start(t + d); o.stop(t + d + 0.22);
      });
    } catch (e) { /* ses yok */ }
  }
  function renderAlarm(al) {
    al = al || {};
    const act = [1, 2].map((i) => ({ i, a: al[i] || {} })).filter((x) => x.a.level);
    const pill = $("#pill-alarm");
    const key = act.map((x) => x.i + ":" + x.a.level).join(",");
    if (key !== alarmKey) {
      // yeni ya da ağırlaşan alarmda ses yeniden açılır
      const worse = act.some((x) => Math.abs(x.a.level) === 2 && !alarmKey.includes(x.i + ":" + x.a.level));
      if (worse) muted = false;
      alarmKey = key;
      pill.classList.toggle("hidden", !act.length);
      if (act.length) {
        const top = act.reduce((p, c) => (Math.abs(c.a.level) > Math.abs(p.a.level) ? c : p));
        pill.classList.toggle("a", Math.abs(top.a.level) === 2); pill.classList.toggle("w", Math.abs(top.a.level) === 1);
        pill.lastElementChild.textContent = act.length > 1 ? act.map((x) => `K${x.i} ${ALV[x.a.level].toLowerCase()}`).join(" · ") : `K${top.i} ${ALV[top.a.level]}`;
      }
      requestAnimationFrame(fitTopbar);
    }
    const alarmOn = act.some((x) => Math.abs(x.a.level) === 2);
    pill.title = act.length ? act.map((x) => `Kademe ${x.i}: ${ALV[x.a.level]}${x.a.est ? " (tahmini nokta)" : ""}`).join("\n") + (alarmOn ? (muted ? "\nSes susturuldu" : "\nTıklayın: sesi sustur") : "") : "";
    pill.classList.toggle("muted", muted);
    if (alarmOn && !muted && soundOn()) { if (!beepTimer) { beep(); beepTimer = setInterval(beep, 3000); } }
    else if (beepTimer) { clearInterval(beepTimer); beepTimer = null; }
  }
  $("#pill-alarm").onclick = () => { muted = true; if (beepTimer) { clearInterval(beepTimer); beepTimer = null; } if (S.live) renderAlarm(S.live.alarm); toast("Alarm sesi susturuldu (yeni alarmda yeniden çalar)", "ok"); };
  $("#s-sound").onclick = () => { const on = !soundOn(); localStorage.setItem("vcs-alarm-sound", on ? "1" : "0"); $("#s-sound").classList.toggle("on", on); if (on) beep(); };

  /* ------------------------------------------------------------------ yardımcılar: süre / boyut */
  const pad = (n) => String(n).padStart(2, "0");
  function hms(s) { s = Math.max(0, Math.floor(s || 0)); return `${pad(Math.floor(s / 3600))}:${pad(Math.floor((s % 3600) / 60))}:${pad(s % 60)}`; }
  function size(b) { return b == null ? "—" : b < 1e6 ? `${fmt(b / 1e3, 0)} kB` : b < 1e9 ? `${fmt(b / 1e6, b < 1e7 ? 1 : 0)} MB` : `${fmt(b / 1e9, 2)} GB`; }
  function clock(t) { return new Date(t).toLocaleTimeString("tr-TR"); }
  function dateTime(t) { return new Date(t).toLocaleString("tr-TR", { day: "2-digit", month: "2-digit", year: "numeric", hour: "2-digit", minute: "2-digit" }); }

  /* ------------------------------------------------------------------ kayıt (üst çubuk) */
  let REC = { active: false };
  function renderRec(r) {
    const was = REC.active; REC = r || { active: false };
    const on = REC.active, btn = $("#rec-btn");
    btn.classList.toggle("on", on);
    $("#rec-lbl").textContent = on ? hms(REC.elapsed_s) : "Kayıt";
    btn.title = on ? `Kayıt: ${REC.name} · ${size(REC.bytes)} — ayrıntı, ad ve durdurmak için tıklayın` : "Kaydı başlat — değerler kayıt klasörüne yazılır";
    $("#notewrap").classList.toggle("hidden", !on);
    if (was !== on) fitTopbar();
    if (!on) $("#rec-pop").classList.add("hidden");
    else if (!$("#rec-pop").classList.contains("hidden")) fillRecPop();
    if (was !== on && $("#view-recs").classList.contains("active")) loadRecs();
    if (RP) RP.active = on && REC.id === RP.id;
  }
  function fillRecPop() {
    if (document.activeElement !== $("#rp-name")) $("#rp-name").value = REC.name;
    $("#rp-rate").textContent = REC.rate_hz ? `${REC.rate_hz} Hz` : "her çevrim";
    $("#rp-kv").innerHTML = [["Süre", hms(REC.elapsed_s)], ["Boyut", size(REC.bytes) + (REC.parts > 1 ? ` · ${REC.parts} parça` : "")],
      ["Satır", fmt(REC.rows, 0)], ["Not", fmt(REC.notes, 0)]].map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("");
    const d = $("#rp-drop"); d.classList.toggle("hidden", !REC.dropped);
    if (REC.dropped) d.lastElementChild.textContent = `${fmt(REC.dropped, 0)} satır yazılamadı (disk yavaş). Kayıt hızını düşürmeyi deneyin.`;
  }
  // üst çubuk sığmıyorsa önce sürüm etiketini, sonra uygulama adını gizle
  function fitTopbar() {
    const tb = $(".topbar"), root = document.documentElement;
    root.classList.remove("tb-tight1", "tb-tight2");
    if (!root.classList.contains("fitmode")) return;
    if (tb.scrollWidth > tb.clientWidth + 1) root.classList.add("tb-tight1");
    if (tb.scrollWidth > tb.clientWidth + 1) root.classList.add("tb-tight2");
  }
  window.addEventListener("vcs-fit", () => requestAnimationFrame(fitTopbar));
  $("#rec-btn").onclick = () => act(async () => {
    if (REC.active) { const p = $("#rec-pop"); p.classList.toggle("hidden"); if (!p.classList.contains("hidden")) fillRecPop(); return; }
    const r = await api("/api/rec/start", {});
    renderRec(r); toast(`Kayıt başladı: ${r.name}`, "ok");
  });
  document.addEventListener("mousedown", (e) => { if (!e.target.closest("#recbox")) $("#rec-pop").classList.add("hidden"); });
  async function renameRec(id, name) {
    name = (name || "").trim(); if (!name) return;
    await api("/api/rec/rename", { id, name });
    if (REC.active && REC.id === id) REC.name = name;
    if (RP && RP.id === id) { RP.name = name; $("#rb-name").textContent = name; }
    if ($("#view-recs").classList.contains("active")) loadRecs();
  }
  $("#rp-name").addEventListener("keydown", (e) => { if (e.key === "Enter") e.target.blur(); if (e.key === "Escape") { e.target.value = REC.name; e.target.blur(); } });
  $("#rp-name").addEventListener("change", (e) => act(async () => { await renameRec(REC.id, e.target.value); toast("Kayıt adı değişti", "ok"); }));
  $("#rp-list").onclick = () => { $("#rec-pop").classList.add("hidden"); showView("recs"); };
  $("#rp-stop").onclick = () => act(async () => {
    const r = await api("/api/rec/stop", {}); $("#rec-pop").classList.add("hidden");
    renderRec({ active: false });
    const e = r.stopped; if (e) toast(`Kayıt kaydedildi: ${e.name} · ${hms(e.duration_s)} · ${size(e.bytes)}`, "ok");
  });
  // not: zaman, yazmaya başlanan an (Enter'a basılan an değil)
  let noteStart = 0;
  $("#rec-note").addEventListener("input", (e) => { if (!e.target.value) noteStart = 0; else if (!noteStart) noteStart = Date.now(); });
  $("#rec-note").addEventListener("keydown", (e) => {
    const inp = e.target;
    if (e.key === "Escape") { inp.value = ""; noteStart = 0; inp.blur(); return; }
    if (e.key !== "Enter") return;
    const text = inp.value.trim(); if (!text || !REC.active) return;
    const ago = noteStart ? Date.now() - noteStart : 0, id = REC.id;
    inp.value = ""; noteStart = 0;
    act(async () => {
      const r = await api("/api/rec/note", { id, text, ago_ms: ago });
      const n = r.notes.reduce((a, b) => (b.no > a.no ? b : a), r.notes[0]);
      toast(`Not eklendi · ${hms(n.el)}`, "ok");
      if (RP && RP.id === id) { RP.notes = r.notes; drawMarks(); }
    });
  });

  /* ------------------------------------------------------------------ Kayıtlar sayfası */
  let RECS = { items: [] }, recsTimer = null;
  async function loadRecs() {
    try { RECS = await api("/api/rec"); } catch (e) { return toast(e.message, "err"); }
    renderRecs();
    clearTimeout(recsTimer);
    if (RECS.items.some((x) => x.active)) recsTimer = setTimeout(() => { if ($("#view-recs").classList.contains("active")) loadRecs(); }, 5000);
  }
  function renderRecs() {
    const d = RECS;
    $("#recs-sum").textContent = `· ${d.items.length} kayıt · ${size(d.total_bytes)} · diskte ${size(d.free_bytes)} boş`;
    $("#recs-dir").innerHTML = `Klasör: <span class="mono">${esc(d.dir)}</span> (Ayarlar → Kayıt)`;
    if (!d.items.length) {
      $("#recs-body").innerHTML = `<tr><td colspan="6" class="muted" style="padding:28px 10px;text-align:center">Henüz kayıt yok. Üst çubuktaki <b>● Kayıt</b> düğmesiyle başlatın.</td></tr>`;
      return;
    }
    $("#recs-body").innerHTML = d.items.map((x) => {
      const tag = x.active ? `<span class="tagrec"><span class="recdot on"></span>kaydediliyor</span>` : x.partial ? `<span class="tagrec warn" title="${esc(x.reason || "")}">yarım kaldı</span>` : "";
      const drop = x.dropped ? ` <span class="tagrec warn" title="Disk yetişemediği için yazılamayan satır">${fmt(x.dropped, 0)} satır atlandı</span>` : "";
      return `<tr data-id="${esc(x.id)}"><td><div class="rname"><b class="clip" title="${esc(x.name)}">${esc(x.name)}</b>${tag}${drop}</div>` +
        `<div class="muted tiny">${x.rate_hz ? x.rate_hz + " Hz" : "her çevrim"} · ${fmt(x.rows, 0)} satır</div></td>` +
        `<td class="num">${x.start_ms ? dateTime(x.start_ms) : "—"}</td><td class="r">${hms(x.duration_s)}</td><td class="r">${size(x.bytes)}</td>` +
        `<td class="r"><button class="linkbtn" data-a="notes" title="Notları göster / düzenle">${fmt(x.notes, 0)}</button></td>` +
        `<td class="r nowrap"><button class="btn sm primary" data-a="play"><svg><use href="#i-play"/></svg>İzle</button>` +
        `<button class="btn sm" data-a="rename" title="Adı değiştir"><svg><use href="#i-edit"/></svg></button>` +
        `<a class="btn sm" href="/api/rec/${encodeURIComponent(x.id)}/zip" title="Klasörün tamamı (veri, notlar, bilgi) ZIP olarak"><svg><use href="#i-down"/></svg>ZIP</a>` +
        `<a class="btn sm" href="/api/rec/${encodeURIComponent(x.id)}/excel.csv" title="Türkçe Excel için: noktalı virgül ayırıcı, virgül ondalık"><svg><use href="#i-down"/></svg>Excel</a>` +
        `<button class="btn sm danger" data-a="del" ${x.active ? "disabled title=\"Süren kayıt silinemez\"" : "title=\"Sil\""}><svg><use href="#i-trash"/></svg></button></td></tr>`;
    }).join("");
  }
  $("#recs-body").addEventListener("click", (e) => {
    const b = e.target.closest("button[data-a]"); if (!b) return;
    const id = b.closest("tr").dataset.id, x = RECS.items.find((i) => i.id === id); if (!x) return;
    const a = b.dataset.a;
    if (a === "play") act(() => enterReplay(id, 0));
    else if (a === "notes") act(() => openNotes(id));
    else if (a === "rename") { const n = prompt("Kayıt adı", x.name); if (n && n.trim() && n.trim() !== x.name) act(() => renameRec(id, n)); }
    else if (a === "del") {
      if (!confirm(`"${x.name}" kaydı silinsin mi?\n\nBaşlangıç: ${dateTime(x.start_ms)}\nSüre: ${hms(x.duration_s)}\nBoyut: ${size(x.bytes)}\nNot: ${x.notes}\n\nBu işlem geri alınamaz.`)) return;
      act(async () => { await api("/api/rec/delete", { ids: [id] }); if (RP && RP.id === id) exitReplay(); toast("Kayıt silindi", "ok"); loadRecs(); });
    }
  });
  // eski kayıtları toplu sil: önce listeyi göster, onayla
  function oldList() {
    const days = +$("#om-days").value, lim = Date.now() - days * 86400000;
    return days >= 1 ? RECS.items.filter((x) => !x.active && x.start_ms && x.start_ms < lim) : [];
  }
  function renderOld() {
    const L = oldList(), tot = L.reduce((a, x) => a + x.bytes, 0);
    $("#om-list").innerHTML = L.length ? L.map((x) => `<div class="orow"><span class="clip">${esc(x.name)}</span><span class="muted num">${dateTime(x.start_ms)}</span><span class="muted num r">${hms(x.duration_s)}</span><span class="num r">${size(x.bytes)}</span></div>`).join("")
      : `<div class="muted" style="padding:14px">Bu koşula uyan kayıt yok.</div>`;
    const ok = $("#om-ok"); ok.disabled = !L.length;
    ok.innerHTML = `<svg><use href="#i-trash"/></svg>${L.length ? `${L.length} kaydı sil (${size(tot)})` : "Sil"}`;
    $("#om-err").textContent = "";
  }
  $("#recs-old").onclick = () => { renderOld(); $("#old-modal").classList.remove("hidden"); };
  $("#om-days").addEventListener("input", renderOld);
  $("#om-cancel").onclick = () => $("#old-modal").classList.add("hidden");
  $("#om-ok").onclick = () => act(async () => {
    const L = oldList(); if (!L.length) return;
    try { await api("/api/rec/delete", { ids: L.map((x) => x.id) }); } catch (e) { $("#om-err").textContent = e.message; return; }
    if (RP && L.some((x) => x.id === RP.id)) exitReplay();
    $("#old-modal").classList.add("hidden"); toast(`${L.length} kayıt silindi`, "ok"); loadRecs();
  });

  // notlar penceresi
  let nmId = null;
  async function openNotes(id) {
    nmId = id; const x = RECS.items.find((i) => i.id === id);
    $("#nm-h").textContent = `Notlar — ${x ? x.name : id}`;
    const r = await api(`/api/rec/${encodeURIComponent(id)}/notes`); renderNotes(r.notes);
    $("#notes-modal").classList.remove("hidden");
  }
  function renderNotes(notes) {
    $("#nm-list").innerHTML = notes.length ? notes.map((n) => `<div class="nrow" data-no="${n.no}"><button class="ntime num" title="Kaydı bu andan oynat">${hms(n.el)}</button>` +
      `<input type="text" maxlength="500" value="${esc(n.text)}"><button class="iconbtn sm" data-del title="Notu sil"><svg><use href="#i-trash"/></svg></button></div>`).join("")
      : `<div class="muted" style="padding:10px 0">Bu kayıtta not yok. Kayıt sırasında üst çubuktaki kutuya ya da oynatırken <b>Not</b> düğmesiyle ekleyebilirsiniz.</div>`;
    $$("#nm-list .nrow").forEach((row) => {
      const no = +row.dataset.no, inp = row.querySelector("input"), el = notes.find((n) => n.no === no).el;
      inp.addEventListener("keydown", (e) => { if (e.key === "Enter") inp.blur(); });
      inp.addEventListener("change", () => act(async () => { const r = await api("/api/rec/note", { id: nmId, no, text: inp.value }); notesChanged(r.notes); toast("Not kaydedildi", "ok"); }));
      row.querySelector("[data-del]").onclick = () => {
        if (!confirm(`Not silinsin mi?\n\n${hms(el)} — ${inp.value}`)) return;
        act(async () => { const r = await api("/api/rec/note", { id: nmId, no, delete: true }); notesChanged(r.notes); renderNotes(r.notes); });
      };
      row.querySelector(".ntime").onclick = () => { $("#notes-modal").classList.add("hidden"); act(() => enterReplay(nmId, Math.max(0, el - 5))); };
    });
  }
  function notesChanged(notes) {
    if (RP && RP.id === nmId) { RP.notes = notes; drawMarks(); }
    const x = RECS.items.find((i) => i.id === nmId); if (x) { x.notes = notes.length; renderRecs(); }
  }
  $("#nm-close").onclick = () => $("#notes-modal").classList.add("hidden");
  ["#notes-modal", "#old-modal"].forEach((id) => $(id).addEventListener("mousedown", (e) => { if (e.target.id === id.slice(1)) $(id).classList.add("hidden"); }));

  /* ------------------------------------------------------------------ kayıt oynatma
     Genel bakış (tüm kayıt, seyreltilmiş) bir kez yüklenir; imlecin çevresindeki ayrıntı
     (grafik penceresi kadar) gerektikçe sunucudan istenir. Canlı kayıt arka planda sürer. */
  const QN = ["offline", "invalid", "warning", "trend", "valid"];
  const RES_K = ["Mdot_Corr_1", "Mdot_Corr_2", "PR_TT_1", "PR_TT_2", "Mdot_Real_1", "Mdot_Real_2", "Eta_1", "Eta_2", "RPM_Corr_1", "RPM_Corr_2",
    "Region_1", "Region_2", "Mdot_Bearing", "T_dis_pred_C", "Delta_T_dis_K"];
  const IN_K = ["RPM", "P_suc_barA", "T_suc_C", "P_cross_barA", "P_dis_barA", "T_dis_C"];
  let rpTimer = null, rpLast = 0;
  async function enterReplay(id, at) {
    if (!RECS.items.length) RECS = await api("/api/rec");
    const x = RECS.items.find((i) => i.id === id); if (!x) throw new Error("Kayıt bulunamadı");
    const [ov, nt] = await Promise.all([api(`/api/rec/${encodeURIComponent(id)}/data?n=3000`), api(`/api/rec/${encodeURIComponent(id)}/notes`)]);
    if (!ov.rows.length) throw new Error("Kayıtta henüz veri yok");
    const idx = {}; ov.fields.forEach((f, i) => (idx[f] = i));
    RP = { id, name: x.name, active: !!x.active, start: ov.start_ms, dur: ov.duration_s, ov: ov.rows, idx, notes: nt.notes,
      cur: Math.min(at || 0, ov.duration_s), playing: false, speed: RP ? RP.speed : 1, det: null, loading: false, fetchAt: 0, ovAt: performance.now() };
    document.documentElement.classList.add("replaying");
    $("#replaybar").classList.remove("hidden"); $("#rb-name").textContent = x.name; $("#rb-name").title = x.name;
    $$("#rb-speed button").forEach((b) => b.classList.toggle("active", +b.dataset.v === RP.speed));
    setPlaying(false); S.okAt = 0;
    if (!["panel", "charts"].includes(($(".view.active") || {}).id.slice(5))) showView("panel");
    if (window.VCSFit) window.VCSFit.apply();
    requestAnimationFrame(() => { drawStrip(); drawMarks(); rpUpdate(); });
    clearInterval(rpTimer); rpLast = performance.now(); rpTimer = setInterval(rpLoop, 100);
  }
  function exitReplay() {
    if (!RP) return;
    RP = null; clearInterval(rpTimer); rpTimer = null;
    document.documentElement.classList.remove("replaying"); $("#replaybar").classList.add("hidden");
    if (!S.win) { S.win = CH.window_s; $$("#win button").forEach((b) => b.classList.toggle("active", +b.dataset.s === S.win)); }
    S.okAt = 0;
    if (S.live) renderData(S.live);
    if (window.VCSFit) window.VCSFit.apply();
    scheduleDraw();
  }
  function setPlaying(p) {
    if (!RP) return;
    if (p && RP.cur >= RP.dur - 0.05 && !RP.active) RP.cur = 0;  // sondaysa baştan
    RP.playing = p; rpLast = performance.now();
    $("#rb-play use").setAttribute("href", p ? "#i-pause" : "#i-play");
  }
  function rpLoop() {
    if (!RP) return;
    const t = performance.now(), dt = (t - rpLast) / 1000; rpLast = t;
    if (RP.playing) {
      RP.cur = Math.min(RP.dur, RP.cur + dt * RP.speed);
      if (RP.cur >= RP.dur && !RP.active) setPlaying(false);
    }
    // süren kayıt: genel bakışı ara ara tazele (süre uzar)
    if (RP.active && t - RP.ovAt > 5000) {
      RP.ovAt = t; const id = RP.id;
      api(`/api/rec/${encodeURIComponent(id)}/data?n=3000`).then((d) => {
        if (!RP || RP.id !== id) return; RP.ov = d.rows; RP.dur = Math.max(RP.dur, d.duration_s); drawStrip(); drawMarks();
      }).catch(() => {});
    }
    rpUpdate();
  }
  function seek(el) { if (!RP) return; RP.cur = Math.min(Math.max(0, el), RP.dur); S.okAt = 0; rpUpdate(); }
  // el (saniye) sırasına göre ikili arama
  function lowerBound(rows, el) { const k = RP.idx.el; let lo = 0, hi = rows.length; while (lo < hi) { const m = (lo + hi) >> 1; if (rows[m][k] < el) lo = m + 1; else hi = m; } return lo; }
  function detCovers(a, b) { const d = RP.det; return d && d.t0 <= Math.max(a, 0) + 1e-3 && d.t1 >= Math.min(b, RP.dur) - 1e-3; }
  function rpSlice(t0, t1) {
    const a = (t0 - RP.start) / 1000, b = (t1 - RP.start) / 1000, rows = detCovers(a, b) ? RP.det.rows : RP.ov;
    return rows.slice(lowerBound(rows, a), lowerBound(rows, b + 1e-6));
  }
  function rpRowAt(el) {
    const rows = detCovers(el, el) ? RP.det.rows : RP.ov; if (!rows.length) return null;
    const i = lowerBound(rows, el + 1e-6) - 1; return rows[Math.max(0, i)];
  }
  function rpNeed() {
    const w = Math.max(S.win || 60, 60), a = RP.cur - w, b = RP.cur, now = performance.now();
    if (detCovers(a, b) || RP.loading || now - RP.fetchAt < 300) return;
    RP.loading = true; RP.fetchAt = now;
    const ahead = RP.playing ? Math.max(w * 0.5, RP.speed * 15) : w * 0.25, id = RP.id;
    const t0 = Math.max(0, a - w * 0.25), t1 = b + ahead;
    api(`/api/rec/${encodeURIComponent(id)}/data?t0=${t0.toFixed(3)}&t1=${t1.toFixed(3)}&n=8000`).then((d) => {
      if (!RP || RP.id !== id) return;
      RP.det = { t0: d.t0, t1: Math.min(d.t1, d.duration_s), rows: d.rows };
      if (d.duration_s > RP.dur) RP.dur = d.duration_s;
      rpUpdate();
    }).catch((e) => toast(e.message, "err")).finally(() => { if (RP) RP.loading = false; });
  }
  function rowState(row) {
    const I = RP.idx, g = (k) => row[I[k]], q = QN[g("q")] || "offline", cur = q === "valid" || q === "warning" || q === "trend";
    const result = { Current: cur, Calculation_Valid: q === "valid", Status: g("Status") || (cur ? "OK" : ""), Reason: g("Reason") || "",
      Solve_ms: g("solve_ms"), Solve_Mode: "", Root_Count: null, Bleed_pct: g("Bleed_pct"), SH_suc_K: g("SH_suc_K"), Display_Age_ms: cur ? 0 : -1 };
    RES_K.forEach((k) => (result[k] = g(k)));
    if (!cur && g("Est_Mode")) {
      result.Est_Mode = g("Est_Mode");
      for (const i of [1, 2]) { result["Est_Mdot_Corr_" + i] = g("Est_Mdot_Corr_" + i); result["Est_PR_TT_" + i] = g("Est_PR_TT_" + i); }
    }
    const inputs = {}; IN_K.forEach((k) => (inputs[k] = g(k)));
    const zone = (i) => { const z = g("Zone_" + i), m = g("Margin_" + i), ck = g("Choke_" + i); return z == null && m == null && ck == null ? null : { zone: z === "none" ? null : z, margin_pct: m, choke_pct: ck }; };
    const L = S.live || {};
    return { replay: true, t: g("t"), version: L.version, asv: g("asv"), write: L.write, stats: L.stats || {}, frozen_s: 0,
      conn: { mode: (L.conn || {}).mode, connected: q !== "offline", plc_state: q !== "offline" ? "RUN" : null, error: result.Reason, target: "" },
      inputs: IN_K.some((k) => inputs[k] != null) ? inputs : null, result: q === "offline" ? null : result, quality: q,
      surge: cur ? { 1: zone(1), 2: zone(2) } : null,
      alarm: { 1: { level: g("Alarm_1") || 0 }, 2: { level: g("Alarm_2") || 0 } } };
  }
  function rpUpdate() {
    if (!RP) return;
    rpNeed();
    const row = rpRowAt(RP.cur);
    if (row) renderData(rowState(row));
    updateBar(); scheduleDraw();
  }
  function updateBar() {
    if (!RP) return;
    $("#rb-time").textContent = `${hms(RP.cur)} / ${hms(RP.dur)} · ${clock(RP.start + RP.cur * 1000)}`;
    $("#rb-cursor").style.left = (RP.dur ? (RP.cur / RP.dur) * 100 : 0) + "%";
    // son not (oynatma hızına göre bir süre görünür kalır)
    let last = null; for (const n of RP.notes) if (n.el <= RP.cur + 0.05) last = n;
    const show = last && RP.cur - last.el <= Math.max(15, 15 * RP.speed);
    const el = $("#rb-note"); el.textContent = show ? `${hms(last.el)} · ${last.text}` : ""; el.title = show ? last.text : "";
  }
  function drawStrip() {
    if (!RP) return;
    const cv = $("#rb-strip"), w = cv.clientWidth, h = cv.clientHeight, k = 2;
    if (!w) return;
    cv.width = w * k; cv.height = h * k;
    const g = cv.getContext("2d"), css = getComputedStyle(document.documentElement);
    const col = ["--text-tertiary", "--critical", "--warning", "--serious", "--good"].map((v) => css.getPropertyValue(v).trim());
    const I = RP.idx, n = RP.ov.length;
    for (let i = 0; i < n; i++) {
      const a = RP.ov[i][I.el], b = i + 1 < n ? RP.ov[i + 1][I.el] : RP.dur;
      g.fillStyle = col[RP.ov[i][I.q]] || col[0];
      g.fillRect((a / RP.dur) * w * k, 0, Math.max(1, ((b - a) / RP.dur) * w * k + 0.5), h * k);
    }
  }
  function drawMarks() {
    if (!RP) return;
    $("#rb-marks").innerHTML = RP.notes.map((n) => `<i data-el="${n.el}" style="left:${(n.el / (RP.dur || 1)) * 100}%" title="${esc(hms(n.el) + " · " + n.text)}"></i>`).join("");
  }
  // zaman çizgisi: tıkla / sürükle; not işaretine tıklayınca o ana git
  (() => {
    const tr = $("#rb-track"); let drag = false;
    const at = (e) => { const r = tr.getBoundingClientRect(); return ((e.clientX - r.left) / r.width) * RP.dur; };
    tr.addEventListener("pointerdown", (e) => {
      if (!RP) return;
      const m = e.target.closest("#rb-marks i");
      if (m) { seek(+m.dataset.el); return; }
      drag = true; tr.setPointerCapture(e.pointerId); seek(at(e));
    });
    tr.addEventListener("pointermove", (e) => { if (drag && RP) seek(at(e)); });
    tr.addEventListener("pointerup", () => (drag = false));
  })();
  $("#rb-play").onclick = () => setPlaying(!(RP && RP.playing));
  $$("#rb-speed button").forEach((b) => (b.onclick = () => { if (!RP) return; RP.speed = +b.dataset.v; $$("#rb-speed button").forEach((x) => x.classList.toggle("active", x === b)); }));
  $("#rb-exit").onclick = exitReplay;
  $("#rb-addnote").onclick = () => {
    if (!RP) return;
    const at = RP.cur, text = prompt(`Kaydın ${hms(at)} anına not:`); if (!text || !text.trim()) return;
    const id = RP.id;
    act(async () => { const r = await api("/api/rec/note", { id, text, el: at }); if (RP && RP.id === id) { RP.notes = r.notes; drawMarks(); updateBar(); } toast("Not eklendi", "ok"); });
  };
  document.addEventListener("keydown", (e) => {
    if (!RP || e.target.closest("input, textarea, select") || $(".modal-bg:not(.hidden)")) return;
    if (e.key === " ") { e.preventDefault(); setPlaying(!RP.playing); }
    else if (e.key === "Escape") exitReplay();
    else if (e.key === "ArrowRight" || e.key === "ArrowLeft") { e.preventDefault(); seek(RP.cur + (e.key === "ArrowRight" ? 1 : -1) * (e.shiftKey ? 60 : 5)); }
  });
  window.addEventListener("vcs-fit", () => { if (RP) requestAnimationFrame(() => { drawStrip(); updateBar(); }); });

  /* ------------------------------------------------------------------ başlangıç */
  async function loadConfig() {
    const d = await api("/api/config"); S.cfg = d.config; S.meta = { inputs: d.inputs, outputs: d.outputs }; fillSettings();
    MAPV = d.config.maps || { 1: { mode: "full" }, 2: { mode: "full" } }; applyMapViews();
    const c = d.config.charts; CH = c && c.items && c.items.every((it) => it.keys.every((k) => FIELDS[k])) ? clone(c) : clone(DEFAULT_CHARTS);
  }
  async function loadInfo() {
    const i = await api("/api/info"); S.info = i;
    $("#ver").textContent = "v" + i.version; document.title = `VCS Monitor v${i.version}`;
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
    await Promise.all([loadInfo(), loadConfig()]);
    const [h, mp] = await Promise.all([api("/api/history"), api("/api/map")]);
    h.fields.forEach((f, i) => (S.idx[f] = i)); S.hist = h.rows; S.map = mp;
    $$(".maplegend").forEach((el, k) => (el.innerHTML = `<span><i class="l-safe"></i>Güvenli</span><span><i class="l-check"></i>Kontrol</span><span><i class="l-surge"></i>Pompaj</span><span><i class="l-choke"></i>Tıkanma</span>`));
    maps = [new MapChart($("#map1"), mp["1"], "--series-1", { height: "fill" }), new MapChart($("#map2"), mp["2"], "--series-2", { height: "fill" })];
    applyMapViews();
    buildCharts();
    const fromHash = () => { const v = location.hash.slice(1); if (["panel", "charts", "perf", "recs", "settings", "events"].includes(v)) showView(v); };
    window.addEventListener("hashchange", fromHash); fromHash();
    connectStream();
    setInterval(() => loadInfo().catch(() => {}), 10 * 60 * 1000);
  }
  init().catch((e) => toast("Başlatılamadı: " + e.message, "err"));
})();
