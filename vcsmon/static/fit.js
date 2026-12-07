/* VCS Monitor — ekrana sığdırma (HMI düzeni).

Arayüz sabit bir mantıksal yüzeyde (taban 1440×810) yerleşir ve pencereye orantılı
ölçeklenir: tarayıcı yakınlaştırmasından bağımsız, kaydırma yok, kartlar kımıldamaz.
"Yazı boyutu" (A− / A+) bu ölçeği çarpar; seçim bu tarayıcıda saklanır ve yalnızca bu
siteyi (adres + port) etkiler. İçerik sığmayacaksa ölçek otomatik sınırlanır.
Dar / dikey ekranlarda (telefon, tablet dikey) normal kaydırmalı düzen kullanılır.
*/
(function () {
  "use strict";
  const BASE_W = 1440, BASE_H = 810, MIN_W = 1180;
  const STEPS = [0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.45];
  const KEY = "vcs-ui-scale";
  let user = +localStorage.getItem(KEY) || 1;
  if (!STEPS.includes(user)) user = 1;
  const F = { scale: 1, on: false, user, maxed: false, minned: false };
  window.VCSFit = F;

  // içerik sığmazsa gereken mantıksal yükseklik (panel görünümünde ölçülür)
  function neededH(logicalH) {
    let need = 0;
    for (const sel of [".view.fit.active .side", ".view.fit.active .mainarea", ".view.fit.active .charts"]) {
      const el = document.querySelector(sel);
      if (el && el.clientHeight) need = Math.max(need, logicalH - el.clientHeight + el.scrollHeight);
    }
    return need;
  }

  function apply() {
    const stage = document.getElementById("stage");
    if (!stage) return;
    const vw = window.innerWidth, vh = window.innerHeight;
    const on = vw >= 1000 && vh >= 520 && vw > vh;
    document.documentElement.classList.toggle("fitmode", on);
    F.on = on;
    if (!on) {
      stage.style.cssText = ""; F.scale = 1; F.maxed = F.minned = false;
      notify(); return;
    }
    const auto = Math.min(vw / BASE_W, vh / BASE_H);
    let s = Math.min(auto * F.user, vw / MIN_W);
    const set = (k) => { stage.style.width = vw / k + "px"; stage.style.height = vh / k + "px"; stage.style.transform = `scale(${k})`; };
    set(s);
    // sığma denetimi: içerik taşıyorsa ölçeği küçült (en fazla 3 tur; metin kaydırması genişliğe bağlı)
    for (let i = 0; i < 3; i++) {
      const lh = vh / s, need = neededH(lh);
      if (need <= lh + 0.5) break;
      s = vh / need; set(s);
    }
    F.scale = s;
    F.maxed = s < auto * F.user - 1e-6 || F.user === STEPS[STEPS.length - 1];
    F.minned = F.user === STEPS[0];
    notify();
  }

  function notify() {
    const minus = document.getElementById("zoom-out"), plus = document.getElementById("zoom-in"), lbl = document.getElementById("zoom-val");
    if (minus) minus.disabled = !F.on || F.minned;
    if (plus) plus.disabled = !F.on || F.maxed;
    if (lbl) lbl.textContent = Math.round(F.user * 100) + "%";
    window.dispatchEvent(new Event("vcs-fit"));
  }

  F.step = function (dir) {
    const i = STEPS.indexOf(F.user);
    const j = Math.max(0, Math.min(STEPS.length - 1, i + dir));
    if (dir > 0 && F.maxed) return;
    F.user = STEPS[j]; localStorage.setItem(KEY, String(F.user)); apply();
  };
  F.reset = function () { F.user = 1; localStorage.setItem(KEY, "1"); apply(); };
  F.apply = apply;

  let pending = false;
  const later = () => { if (!pending) { pending = true; requestAnimationFrame(() => { pending = false; apply(); }); } };
  window.addEventListener("resize", later);
  document.addEventListener("DOMContentLoaded", apply);
  if (document.readyState !== "loading") apply();
})();
