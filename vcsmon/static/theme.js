/* Tema, sayfa çizilmeden önce uygulanır (yanıp sönmeyi önler). */
(function () {
  var t = null;
  try { t = localStorage.getItem("vcs-theme"); } catch (e) { /* yok */ }
  document.documentElement.setAttribute("data-theme", t === "light" ? "light" : "dark");
})();
