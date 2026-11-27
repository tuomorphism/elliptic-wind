#!/usr/bin/env node
// Smoke-test a built page without a browser: run its inline scripts against a
// stub DOM, then click every button, hover and wheel every canvas that has
// handlers, and redraw on resize. Exits non-zero on any exception.
//
//   node viz/check_page.js out/pages/helsinki-wind.html
//
// Catches script errors (load order, undefined data, bad handlers). It cannot
// catch visual problems: layout, sizes, colours or theme contrast.
"use strict";
const fs = require("fs");
const vm = require("vm");

const file = process.argv[2];
if (!file) { console.error("usage: node viz/check_page.js <page.html>"); process.exit(2); }
const html = fs.readFileSync(file, "utf8");
const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m => m[1]);

const ctx2d = new Proxy({}, {
  get: (t, k) => k === "createImageData" ? (w, h) => ({ data: new Uint8ClampedArray(w * h * 4) }) : (k in t ? t[k] : () => {}),
  set: (t, k, v) => (t[k] = v, true),
});
const els = {};
const listeners = [];
function el() {
  const e = {
    style: {}, dataset: {}, hidden: false, innerHTML: "", textContent: "", offsetWidth: 120, offsetHeight: 60, width: 0, height: 0,
    classList: { add() {}, remove() {} }, _l: {},
    getContext: () => ctx2d,
    getBoundingClientRect: () => ({ width: 800, height: 600, left: 0, top: 0 }),
    addEventListener(k, f) { this._l[k] = f; listeners.push(this); },
    setAttribute() {}, setPointerCapture() {},
    appendChild(c) { if (c.id) els[c.id] = c; },
  };
  return e;
}
const sandbox = {
  console, Math, JSON, Date, Number, String, Array, Object, Uint8ClampedArray, Infinity, NaN, isFinite, parseInt, parseFloat,
  document: { getElementById: id => els[id] || (els[id] = el()), createElement: () => el(), createElementNS: () => el(), querySelectorAll: () => [], documentElement: {} },
  getComputedStyle: () => ({ getPropertyValue: () => "#808080" }),
  matchMedia: () => ({ addEventListener() {} }),
  MutationObserver: class { observe() {} },
  localStorage: { getItem: () => null, setItem() {} },
  requestAnimationFrame: f => (f(), 0), cancelAnimationFrame() {},
};
sandbox.window = { devicePixelRatio: 1, addEventListener: (k, f) => { if (k === "resize") sandbox._resize = f; } };
vm.createContext(sandbox);

let steps = 0;
try {
  for (const s of scripts) vm.runInContext(s, sandbox, { filename: file });
  // Click everything clickable, twice (toggles on and off).
  for (let round = 0; round < 2; round++)
    for (const [id, e] of Object.entries(els)) if (typeof e.onclick === "function") { e.onclick(); steps++; if (!id) break; }
  // Hover, wheel and drag every element with pointer handlers.
  for (const e of new Set(listeners)) {
    for (const [x, y] of [[400, 300], [100, 80], [700, 520], [5, 5]]) {
      if (e._l.pointermove) { e._l.pointermove({ clientX: x, clientY: y }); steps++; }
      if (e._l.mousemove) { e._l.mousemove({ clientX: x, clientY: y }); steps++; }
    }
    if (e._l.wheel) { e._l.wheel({ preventDefault() {}, clientX: 300, clientY: 200, deltaY: -600 }); steps++; }
    if (e._l.pointerdown) { e._l.pointerdown({ clientX: 300, clientY: 200, pointerId: 1 }); e._l.pointermove({ clientX: 320, clientY: 210 }); e._l.pointerup({}); steps++; }
    if (e._l.click) { e._l.click({ clientX: 400, clientY: 300 }); steps++; }
  }
  if (sandbox._resize) { sandbox._resize(); steps++; }
} catch (err) {
  console.error(`FAIL after ${steps} interactions:`, err && err.stack || err);
  process.exit(1);
}
console.log(`OK: ${scripts.length} scripts ran, ${steps} interactions, ${Object.keys(els).length} elements touched`);
