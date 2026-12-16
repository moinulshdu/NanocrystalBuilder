// Offline support: every file of the app is kept on the device after the first visit.
const CACHE = "ncb-2.0.1";
const FILES = ["./", "index.html", "manifest.webmanifest", "css/app.css", "js/main.js", "js/core.js", "js/data.js", "js/help.js", "js/viewer.js",
  "js/worker.js", "js/scatter.js", "js/exports.js", "js/plot.js", "js/vendor/three.module.min.js", "icons/icon-192.png", "icons/icon-512.png", "icons/icon-maskable-512.png"];
self.addEventListener("install", (e) => { e.waitUntil(caches.open(CACHE).then((c) => c.addAll(FILES)).then(() => self.skipWaiting())); });
self.addEventListener("activate", (e) => { e.waitUntil(caches.keys().then((ks) => Promise.all(ks.filter((k) => k !== CACHE).map((k) => caches.delete(k)))).then(() => self.clients.claim())); });
self.addEventListener("fetch", (e) => {
  if (e.request.method !== "GET" || new URL(e.request.url).origin !== location.origin) return;
  e.respondWith(caches.match(e.request, { ignoreSearch: true }).then((hit) => hit || fetch(e.request).then((r) => {
    if (r.ok) { const copy = r.clone(); caches.open(CACHE).then((c) => c.put(e.request, copy)); }
    return r;
  })));
});
