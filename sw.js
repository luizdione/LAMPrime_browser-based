/* LAMPrime — service worker (network-first with offline cache fallback).
   Always serves fresh HTML/CSS/JS when online so UI updates appear immediately,
   falling back to cache when offline. */
const CACHE = 'lamprime-v2.1.0';
const CORE = [
  './', './index.html', './LAMPrime.html', './LAMPrime_en.html',
  './app.js', './styles.css', './styles.css?v=20261223v2', './app.js?v=20261223v2',
  './install_LAMPrime.html', './manifest.webmanifest',
  './icons/icon-192.png', './icons/icon-512.png',
  './icons/apple-touch-icon-180.png', './icons/favicon-32.png'
];

self.addEventListener('install', (e) => {
  self.skipWaiting();
  e.waitUntil(caches.open(CACHE).then((c) => c.addAll(CORE)).catch(() => {}));
});

self.addEventListener('activate', (e) => {
  e.waitUntil(
    caches.keys()
      .then((keys) => Promise.all(keys.filter((k) => k !== CACHE).map((k) => caches.delete(k))))
      .then(() => self.clients.claim())
  );
});

self.addEventListener('fetch', (e) => {
  const req = e.request;
  if (req.method !== 'GET') return;
  e.respondWith(
    fetch(req).then((res) => {
      if (res && res.ok) {
        const copy = res.clone();
        caches.open(CACHE).then((c) => { try { c.put(req, copy); } catch (_) {} });
      }
      return res;
    }).catch(() => caches.match(req).then((hit) => hit || caches.match('./LAMPrime_en.html')))
  );
});
