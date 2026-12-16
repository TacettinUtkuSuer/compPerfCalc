/* VCS Monitor — hafif canvas grafikleri (zaman serisi, kompresör haritası, mini çizgi). */
(function () {
  "use strict";
  // ekrana sığdırma ölçeği (fit.js): tuval keskin kalsın ve fare konumu doğru olsun
  const SC = () => (window.VCSFit && window.VCSFit.scale) || 1;
  const DPR = () => Math.max(1, window.devicePixelRatio || 1) * SC();
  let css = null;
  function colors() {
    if (css) return css;
    const s = getComputedStyle(document.documentElement);
    const g = (n) => s.getPropertyValue(n).trim();
    css = {
      surface: g("--surface-1"), text: g("--text-primary"), text2: g("--text-secondary"), text3: g("--text-tertiary"),
      grid: g("--grid"), axis: g("--axis"), border: g("--border-strong"),
      "--series-1": g("--series-1"), "--series-2": g("--series-2"), "--series-3": g("--series-3"),
      "--series-4": g("--series-4"), "--series-5": g("--series-5"), "--series-6": g("--series-6"),
      critical: g("--critical"), serious: g("--serious"), good: g("--good"), font: g("--font"),
    };
    return css;
  }
  function resetColors() { css = null; }

  const nf = {};
  function fmt(v, d) {
    if (v === null || v === undefined || !isFinite(v)) return "—";
    const k = d;
    if (!nf[k]) nf[k] = new Intl.NumberFormat("tr-TR", { minimumFractionDigits: d, maximumFractionDigits: d });
    return nf[k].format(v);
  }
  function niceTicks(lo, hi, n) {
    if (!(isFinite(lo) && isFinite(hi))) return { lo: 0, hi: 1, step: .25, ticks: [0, .25, .5, .75, 1] };
    if (hi - lo < 1e-12) { const p = Math.abs(lo) * 0.01 || 1; lo -= p; hi += p; }
    const raw = (hi - lo) / n, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= raw);
    const a = Math.floor(lo / step) * step, b = Math.ceil(hi / step) * step;
    const ticks = [];
    for (let v = a; v <= b + step * 1e-6; v += step) ticks.push(+v.toFixed(12));
    return { lo: a, hi: b, step, ticks };
  }
  function decimals(step) { return Math.max(0, Math.min(6, -Math.floor(Math.log10(step) + 1e-9))); }
  function hhmmss(t) { const d = new Date(t); return d.toLocaleTimeString("tr-TR", { hour12: false }); }

  function setupCanvas(el, height) {
    el.innerHTML = "";
    const c = document.createElement("canvas");
    if (height !== "fill") c.style.height = height + "px";
    const tip = document.createElement("div");
    tip.className = "tooltip";
    el.appendChild(c); el.appendChild(tip);
    return { c, tip };
  }
  function size(c, height) {
    if (height === "fill") height = c.parentElement.clientHeight || 200;
    const w = c.clientWidth || c.parentElement.clientWidth || 300, dpr = DPR();
    if (c.width !== Math.round(w * dpr) || c.height !== Math.round(height * dpr)) {
      c.width = Math.round(w * dpr); c.height = Math.round(height * dpr);
    }
    const ctx = c.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h: height };
  }

  /* ------------------------------------------------------------------ zaman serisi */
  class TimeChart {
    constructor(el, o) {
      this.el = el; this.o = Object.assign({ height: 210, digits: 3, unit: "" }, o);
      Object.assign(this, setupCanvas(el, this.o.height));
      this.rows = []; this.hover = null;
      this.c.addEventListener("mousemove", (e) => { const r = this.c.getBoundingClientRect(); this.hover = (e.clientX - r.left) / SC(); this.draw(); });
      this.c.addEventListener("mouseleave", () => { this.hover = null; this.tip.style.display = "none"; this.draw(); });
      new ResizeObserver(() => this.draw()).observe(el);
    }
    set(rows, idx, t0, t1) { this.rows = rows; this.idx = idx; this.t0 = t0; this.t1 = t1; this.draw(); }
    // seri değeri (isteğe bağlı çarpan: ör. verim 0-1 → %)
    v(r, s) { const x = r[this.idx[s.key]]; return x === null || x === undefined ? null : s.mul ? x * s.mul : x; }
    draw() {
      if (!this.el.offsetParent) return;
      const C = colors(), o = this.o;
      const { ctx, w, h } = size(this.c, o.height);
      if (h < 40) return;
      ctx.clearRect(0, 0, w, h);
      const rows = this.rows || [], t0 = this.t0, t1 = this.t1;
      const pad = { l: 58, r: 14, t: 10, b: 24 };
      const pw = w - pad.l - pad.r, ph = h - pad.t - pad.b;
      let lo = Infinity, hi = -Infinity;
      for (const s of o.series) {
        for (const r of rows) { const v = this.v(r, s); if (v !== null) { if (v < lo) lo = v; if (v > hi) hi = v; } }
      }
      if (o.zero) { lo = Math.min(lo, 0); hi = Math.max(hi, 0); }
      let nt;
      if (o.ymin != null && o.ymax != null) {
        const t = niceTicks(o.ymin, o.ymax, 4);
        nt = { lo: o.ymin, hi: o.ymax, step: t.step, ticks: t.ticks.filter((v) => v >= o.ymin - 1e-12 && v <= o.ymax + 1e-12) };
      } else nt = niceTicks(lo, hi, 4);
      const dg = o.tickDigits ?? decimals(nt.step);
      const X = (t) => pad.l + ((t - t0) / (t1 - t0)) * pw;
      const Y = (v) => pad.t + ph - ((v - nt.lo) / (nt.hi - nt.lo)) * ph;
      ctx.font = `11px ${C.font}`; ctx.textBaseline = "middle";
      // grid & y labels
      ctx.strokeStyle = C.grid; ctx.lineWidth = 1; ctx.fillStyle = C.text3; ctx.textAlign = "right";
      for (const v of nt.ticks) { const y = Math.round(Y(v)) + .5; ctx.beginPath(); ctx.moveTo(pad.l, y); ctx.lineTo(w - pad.r, y); ctx.stroke(); if (y < pad.t + ph - 6) ctx.fillText(fmt(v, dg), pad.l - 8, y); }
      // x labels
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      const span = (t1 - t0) / 1000, xs = span <= 60 ? 15 : span <= 300 ? 60 : 120;
      for (let t = Math.ceil(t0 / 1000 / xs) * xs * 1000; t <= t1; t += xs * 1000) { const x = X(t); if (x > pad.l + 24 && x < w - 24) ctx.fillText(hhmmss(t), x, h - pad.b + 7); }
      // series
      ctx.save(); ctx.beginPath(); ctx.rect(pad.l, pad.t - 2, pw, ph + 4); ctx.clip();
      for (const s of o.series) {
        ctx.strokeStyle = C[s.color] || s.color; ctx.lineWidth = 2; ctx.lineJoin = "round"; ctx.lineCap = "round";
        ctx.beginPath(); let pen = false, lastX = -1, bmin = 0, bmax = 0, n = 0;
        for (const r of rows) {
          const v = this.v(r, s);
          if (v === null) { pen = false; continue; }
          const x = X(r[0]), y = Y(v);
          if (!pen) { ctx.moveTo(x, y); pen = true; lastX = x; continue; }
          if (x - lastX < 0.6) { // aynı piksel sütunu: zarf
            if (n === 0) { bmin = bmax = y; } else { bmin = Math.min(bmin, y); bmax = Math.max(bmax, y); }
            n++; continue;
          }
          if (n) { ctx.lineTo(lastX, bmin); ctx.lineTo(lastX, bmax); n = 0; }
          ctx.lineTo(x, y); lastX = x;
        }
        ctx.stroke();
      }
      ctx.restore();
      // hover
      if (this.hover !== null && rows.length) {
        const t = t0 + ((this.hover - pad.l) / pw) * (t1 - t0);
        let best = null, bd = Infinity;
        for (let i = rows.length - 1; i >= 0; i--) { const d = Math.abs(rows[i][0] - t); if (d < bd) { bd = d; best = rows[i]; } if (rows[i][0] < t && d > bd) break; }
        if (best && bd < (t1 - t0) / 20) {
          const x = Math.round(X(best[0])) + .5;
          ctx.strokeStyle = C.axis; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(x, pad.t); ctx.lineTo(x, pad.t + ph); ctx.stroke();
          let html = `<div class="t">${hhmmss(best[0])}</div>`;
          for (const s of o.series) {
            const v = this.v(best, s), col = C[s.color] || s.color;
            if (v !== null && v >= nt.lo && v <= nt.hi) {
              ctx.beginPath(); ctx.arc(x, Y(v), 4.5, 0, 7); ctx.fillStyle = col; ctx.fill(); ctx.lineWidth = 2; ctx.strokeStyle = C.surface; ctx.stroke();
            }
            const u = s.unit ?? o.unit, d = s.digits ?? o.digits;
            html += `<div class="r"><i style="background:${col}"></i>${s.label}<b>${fmt(v, d)}${u ? " " + u : ""}</b></div>`;
          }
          this.tip.innerHTML = html; this.tip.style.display = "block";
          const tw = this.tip.offsetWidth;
          this.tip.style.left = (x + 12 + tw > w ? x - tw - 12 : x + 12) + "px"; this.tip.style.top = pad.t + 4 + "px";
        } else this.tip.style.display = "none";
      }
    }
  }

  /* ------------------------------------------------------------------ kompresör haritası */
  class MapChart {
    constructor(el, map, color, o) {
      this.el = el; this.map = map; this.color = color; this.o = Object.assign({ height: 330 }, o);
      Object.assign(this, setupCanvas(el, this.o.height));
      this.point = null; this.trail = []; this.hover = null; this.valid = true;
      let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
      for (const ln of map.lines) for (const [x, y] of ln.points) { xmin = Math.min(xmin, x); xmax = Math.max(xmax, x); ymin = Math.min(ymin, y); ymax = Math.max(ymax, y); }
      this.base = { xmin, xmax, ymin, ymax };
      this.c.addEventListener("mousemove", (e) => { const r = this.c.getBoundingClientRect(); this.hover = [(e.clientX - r.left) / SC(), (e.clientY - r.top) / SC()]; this.draw(); });
      this.c.addEventListener("mouseleave", () => { this.hover = null; this.tip.style.display = "none"; this.draw(); });
      new ResizeObserver(() => this.draw()).observe(el);
    }
    // trail yalnızca GEÇERLİ noktalardır. valid=false iken point, hesap geçersizken bulunan
    // TAHMİNİ noktadır (kesikli, içi boş çizilir); msg: geçersizlik açıklaması
    set(point, trail, valid, info, msg) { this.point = point; this.trail = trail; this.valid = valid; this.info = info; this.msg = msg || ""; this.draw(); }
    // görünüm: full (tam harita) | focus (çalışma noktasına odaklı) | fixed (kullanıcı sınırları)
    setView(v) { this.view = v && v.mode ? v : { mode: "full" }; this.draw(); }
    bounds() {
      const v = this.view || { mode: "full" };
      if (v.mode === "fixed" && v.xmax > v.xmin && v.ymax > v.ymin) {
        const tx = niceTicks(v.xmin, v.xmax, 6), ty = niceTicks(v.ymin, v.ymax, 5);
        const cut = (t, lo, hi) => ({ lo, hi, step: t.step, ticks: t.ticks.filter((x) => x >= lo - 1e-12 && x <= hi + 1e-12) });
        return (this.last = { xt: cut(tx, v.xmin, v.xmax), yt: cut(ty, v.ymin, v.ymax) });
      }
      let { xmin, xmax, ymin, ymax } = this.base;
      // geçerli noktalar (0 / geçersiz değerler ekseni etkilemez)
      const pts = this.trail.concat(this.point ? [this.point] : []).filter(([x, y]) => x > 0 && y >= 1 && isFinite(x) && isFinite(y));
      if (v.mode === "focus" && pts.length) {
        let a = Infinity, b = -Infinity, c = Infinity, d = -Infinity;
        for (const [x, y] of pts) { a = Math.min(a, x); b = Math.max(b, x); c = Math.min(c, y); d = Math.max(d, y); }
        const fx = xmax - xmin, fy = ymax - ymin;
        const sx = Math.max((b - a) * 3, fx * 0.3), sy = Math.max((d - c) * 3, fy * 0.3);
        const cx = (a + b) / 2, cy = (c + d) / 2;
        // pencere tam harita içinde kalsın; nokta harita dışındaysa onu da kapsasın
        const lo = (cn, sp, mn, mx) => Math.min(Math.max(cn - sp / 2, mn), Math.max(mx - sp, mn));
        let x0 = lo(cx, sx, xmin, xmax), y0 = lo(cy, sy, ymin, ymax);
        x0 = Math.min(x0, a - sx * .1); y0 = Math.min(y0, c - sy * .1);
        const x1 = Math.max(x0 + sx, b + sx * .1), y1 = Math.max(y0 + sy, d + sy * .1);
        return (this.last = { xt: niceTicks(Math.max(0, x0), x1, 6), yt: niceTicks(Math.max(1, y0), y1, 5) });
      }
      for (const [x, y] of pts) { xmin = Math.min(xmin, x); xmax = Math.max(xmax, x); ymin = Math.min(ymin, y); ymax = Math.max(ymax, y); }
      return (this.last = {
        xt: niceTicks(Math.max(0, xmin - (xmax - xmin) * .03), xmax + (xmax - xmin) * .03, 6),
        yt: niceTicks(Math.max(1, ymin - (ymax - ymin) * .05), ymax + (ymax - ymin) * .05, 5),
      });
    }
    draw() {
      if (!this.el.offsetParent) return;
      const C = colors(), col = C[this.color];
      const { ctx, w, h } = size(this.c, this.o.height);
      if (h < 60) return;
      ctx.clearRect(0, 0, w, h);
      const { xt, yt } = this.bounds();
      const pad = { l: 46, r: 46, t: 10, b: 38 };
      const pw = w - pad.l - pad.r, ph = h - pad.t - pad.b;
      const X = (v) => pad.l + ((v - xt.lo) / (xt.hi - xt.lo)) * pw;
      const Y = (v) => pad.t + ph - ((v - yt.lo) / (yt.hi - yt.lo)) * ph;
      const IX = (px) => xt.lo + ((px - pad.l) / pw) * (xt.hi - xt.lo);
      const IY = (py) => yt.lo + ((pad.t + ph - py) / ph) * (yt.hi - yt.lo);
      ctx.font = `11px ${C.font}`;
      ctx.strokeStyle = C.grid; ctx.lineWidth = 1; ctx.fillStyle = C.text3;
      ctx.textAlign = "right"; ctx.textBaseline = "middle";
      const yd = decimals(yt.step), xd = decimals(xt.step);
      for (const v of yt.ticks) { const y = Math.round(Y(v)) + .5; ctx.beginPath(); ctx.moveTo(pad.l, y); ctx.lineTo(w - pad.r, y); ctx.stroke(); if (y < pad.t + ph - 6) ctx.fillText(fmt(v, yd), pad.l - 7, y); }
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      for (const v of xt.ticks) { const x = Math.round(X(v)) + .5; ctx.beginPath(); ctx.moveTo(x, pad.t); ctx.lineTo(x, pad.t + ph); ctx.stroke(); ctx.fillText(fmt(v, xd), x, pad.t + ph + 6); }
      ctx.fillStyle = C.text2; ctx.fillText("Düzeltilmiş debi [kg/s]", pad.l + pw / 2, h - 15);
      ctx.save(); ctx.translate(11, pad.t + ph / 2); ctx.rotate(-Math.PI / 2); ctx.textBaseline = "middle"; ctx.fillText("PR (TT)", 0, 0); ctx.restore();
      // hız eğrileri
      ctx.save(); ctx.beginPath(); ctx.rect(pad.l, pad.t, pw, ph); ctx.clip();
      ctx.strokeStyle = C.axis; ctx.lineWidth = 1.25;
      for (const ln of this.map.lines) {
        ctx.beginPath(); ln.points.forEach(([x, y], i) => (i ? ctx.lineTo(X(x), Y(y)) : ctx.moveTo(X(x), Y(y)))); ctx.stroke();
      }
      // güvenli / kontrol / pompaj hatları (Stage1_and_2_Lines.txt)
      // (hat adları kart başlığındaki açıklamada)
      const CTRL = [["safe", C.good, [2, 3]], ["check", C.serious, [5, 4]], ["surge", C.critical, [8, 4]], ["choke", C["--series-5"], [9, 3, 2, 3]]];
      for (const [k, color, dash] of CTRL) {
        const pts = this.map[k]; if (!pts) continue;
        ctx.setLineDash(dash); ctx.strokeStyle = color; ctx.lineWidth = 1.75;
        ctx.beginPath(); pts.forEach(([x, y], i) => (i ? ctx.lineTo(X(x), Y(y)) : ctx.moveTo(X(x), Y(y)))); ctx.stroke();
      }
      ctx.setLineDash([]);
      // devir etiketleri (seçici: her ikinci eğri + son) — kırpma dışında çizilir
      ctx.restore(); ctx.save();
      ctx.fillStyle = C.text3; ctx.font = `10px ${C.font}`; ctx.textAlign = "left"; ctx.textBaseline = "middle";
      const L = this.map.lines;
      L.forEach((ln, i) => {
        if (!(i % 2 === 0 || i === L.length - 1)) return;
        const [x, y] = ln.points[ln.points.length - 1], px = X(x), py = Y(y);
        if (px >= pad.l && px <= pad.l + pw + 2 && py >= pad.t && py <= pad.t + ph) ctx.fillText(fmt(ln.rpm / 1000, 1) + "k", px + 4, py);
      });
      ctx.beginPath(); ctx.rect(pad.l, pad.t, pw, ph); ctx.clip();
      // iz
      const n = this.trail.length;
      this.trail.forEach(([x, y], i) => {
        ctx.globalAlpha = 0.08 + 0.4 * (i / Math.max(1, n));
        ctx.beginPath(); ctx.arc(X(x), Y(y), 2.5, 0, 7); ctx.fillStyle = col; ctx.fill();
      });
      ctx.globalAlpha = 1;
      // nokta
      if (this.point) {
        const [x, y] = this.point, px = X(x), py = Y(y);
        if (this.valid) {
          ctx.beginPath(); ctx.arc(px, py, 11, 0, 7); ctx.fillStyle = col; ctx.globalAlpha = .18; ctx.fill(); ctx.globalAlpha = 1;
          ctx.beginPath(); ctx.arc(px, py, 6, 0, 7); ctx.fillStyle = col; ctx.fill(); ctx.lineWidth = 2; ctx.strokeStyle = C.surface; ctx.stroke();
        } else {
          // tahmini nokta: içi boş, kesikli halka + merkez
          ctx.beginPath(); ctx.arc(px, py, 9, 0, 7); ctx.fillStyle = col; ctx.globalAlpha = .12; ctx.fill(); ctx.globalAlpha = 1;
          ctx.beginPath(); ctx.arc(px, py, 8, 0, 7); ctx.lineWidth = 2.25; ctx.strokeStyle = col; ctx.setLineDash([3.5, 3]); ctx.stroke(); ctx.setLineDash([]);
          ctx.beginPath(); ctx.arc(px, py, 2.2, 0, 7); ctx.fillStyle = col; ctx.fill();
        }
      }
      ctx.restore();
      // geçersizlik bildirimi: nokta çizilmez, harita tam ve temiz kalır
      let note = !this.valid && this.msg ? this.msg : "", noteCol = C.critical;
      if (note && this.point) {
        const [x, y] = this.point;
        if (x < xt.lo || x > xt.hi || y < yt.lo || y > yt.hi) note += " · tahmini nokta görünüm dışında";
      }
      if (!note && this.valid && this.point) {
        const [x, y] = this.point;
        if (x < xt.lo || x > xt.hi || y < yt.lo || y > yt.hi) { note = "Çalışma noktası görünüm dışında (⚙ ile sınırları değiştirin)"; noteCol = C.serious; }
      }
      if (note) {
        ctx.save(); ctx.font = `600 12.5px ${C.font}`; ctx.textAlign = "center"; ctx.textBaseline = "middle";
        let t = note; while (t.length > 8 && ctx.measureText(t).width + 26 > pw - 20) t = t.slice(0, -2).trimEnd() + "…";
        const tw = ctx.measureText(t).width + 26, bx = pad.l + pw - tw - 10, by = pad.t + ph - 38;
        ctx.globalAlpha = .92; ctx.fillStyle = C.surface; ctx.strokeStyle = noteCol; ctx.lineWidth = 1.25;
        ctx.beginPath(); ctx.roundRect(bx, by, tw, 28, 8); ctx.fill(); ctx.stroke(); ctx.globalAlpha = 1;
        ctx.fillStyle = noteCol; ctx.fillText(t, bx + tw / 2, by + 14.5); ctx.restore();
      }
      // ipucu
      if (this.hover) {
        const [hx, hy] = this.hover;
        if (hx < pad.l || hx > pad.l + pw || hy < pad.t || hy > pad.t + ph) { this.tip.style.display = "none"; return; }
        let html;
        if (this.point && Math.hypot(hx - X(this.point[0]), hy - Y(this.point[1])) < 16 && this.info) {
          html = `<div class="t">${this.valid ? "Çalışma noktası" : "Tahmini nokta (hesap geçersiz)"}</div>` + this.info;
        } else {
          const mx = IX(hx), my = IY(hy);
          let near = null, nd = Infinity;
          for (const ln of L) for (const [x, y] of ln.points) { const d = Math.hypot(X(x) - hx, Y(y) - hy); if (d < nd) { nd = d; near = ln; } }
          html = `<div class="r">Debi<b>${fmt(mx, 4)} kg/s</b></div><div class="r">PR<b>${fmt(my, 3)}</b></div>` +
            (near && nd < 40 ? `<div class="r">Yakın hız eğrisi<b>${fmt(near.rpm, 0)} rpm</b></div>` : "");
        }
        this.tip.innerHTML = html; this.tip.style.display = "block";
        const tw = this.tip.offsetWidth;
        this.tip.style.left = (hx + 14 + tw > w ? hx - tw - 14 : hx + 14) + "px"; this.tip.style.top = Math.max(0, hy - 10) + "px";
      }
    }
  }

  /* ------------------------------------------------------------------ mini çizgi */
  function spark(canvas, values, color) {
    if (!canvas.offsetParent) return;
    const h = 30; const { ctx, w } = size(canvas, h);
    ctx.clearRect(0, 0, w, h);
    const v = values.filter((x) => x !== null && x !== undefined);
    if (v.length < 2) return;
    let lo = Math.min(...v), hi = Math.max(...v); if (hi - lo < 1e-12) { lo -= 1; hi += 1; }
    ctx.strokeStyle = colors()[color]; ctx.lineWidth = 1.5; ctx.lineJoin = "round"; ctx.beginPath();
    let pen = false;
    values.forEach((x, i) => {
      if (x === null || x === undefined) { pen = false; return; }
      const px = (i / (values.length - 1)) * (w - 2) + 1, py = h - 3 - ((x - lo) / (hi - lo)) * (h - 6);
      pen ? ctx.lineTo(px, py) : ctx.moveTo(px, py); pen = true;
    });
    ctx.stroke();
  }

  window.VCSCharts = { TimeChart, MapChart, spark, fmt, resetColors };
})();
