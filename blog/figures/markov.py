#!/usr/bin/env python3
"""The third figure: what the global operator does.

Left — **one row of P**: a single interface panel, and the probabilities its
walks hand to the panels around it. Every target lies on the outline of the
two tiles sharing that interface, and the row sums to one. That is one step of
the absorbing chain, measured by Monte Carlo.

Right — **one column of N·R**: the same domain solved with unit Dirichlet data
on a single boundary panel and zero everywhere else. That is every step of the
chain composed at once, which is what the deterministic solve replaces
simulating. The scale is logarithmic because the response spans four decades.

Keys carry numbers; the words belong in the post.

Run the export first (a few seconds):

    target/release/wods operator --out out/operator.json

then

    python3 blog/figures/markov.py --format both
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svgkit import Fig, axes_box  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_JSON = os.path.join(ROOT, 'out')
DEFAULT_OUT = os.path.join(ROOT, 'blog', 'figures')

# Sequential ochre for the response, which is positive and spans four decades.
# Magnitude is drawn in this hue wherever it is filled, as in the speed
# figure, so blue is left to mean geometry and the Monte Carlo itself.
# The top two steps are the speed figure's v4 and v5 exactly, so the two
# figures share the hue rather than merely approximate it.
RESP_LIGHT = {'r0': '#fcf8f1', 'r1': '#f2e5cb', 'r2': '#e5cc9c',
              'r3': '#d2ad6b', 'r4': '#c08a3e', 'r5': '#9c5f12'}
RESP_DARK = {'r0': '#221c13', 'r1': '#302716', 'r2': '#48381c',
             'r3': '#6f5527', 'r4': '#b07f3d', 'r5': '#e0a95f'}
EDGES = [0.001, 0.003, 0.01, 0.03, 0.1]


def load(name):
    p = os.path.join(OUT_JSON, name)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def band(v):
    for i, e in enumerate(EDGES):
        if v < e:
            return i
    return len(EDGES)


def markov(theme):
    d = load('operator.json')
    if not d:
        return None
    (x0d, y0d), (x1d, y1d) = d['min'], d['max']
    pad, side, gap, key = 10, 430, 34, 42
    left, below = 30, 26
    W = pad * 2 + left + side * 2 + gap + 14
    H = pad * 2 + side + below + key
    f = Fig(W, H, 'One row of the interface transition matrix, beside the response of the '
                  'whole domain to unit boundary data on a single panel.', theme)
    f.add_palette(RESP_LIGHT, RESP_DARK)
    sc = side / (x1d - x0d)
    tx, ty = d['tiles']

    def px(p, x0):
        return x0 + (p[0] - x0d) * sc, pad + side - (p[1] - y0d) * sc

    def obstacle(x0):
        for o in d['obstacles']:
            f.poly([px(p, x0) for p in o], 'f-paper', closed=True)
            f.poly([px(p, x0) for p in o], 'bg-ink', closed=True)
            f.poly([px(p, x0) for p in o], 's-ink', 1.4, closed=True)

    # ---- left: one row of P ----------------------------------------------
    a = pad + left
    i0, i1, j0, j1 = d['row']['domain']
    lo = px((x0d + i0 * (x1d - x0d) / tx, y0d + j0 * (y1d - y0d) / ty), a)
    hi = px((x0d + i1 * (x1d - x0d) / tx, y0d + j1 * (y1d - y0d) / ty), a)
    f.rect(min(lo[0], hi[0]), min(lo[1], hi[1]), abs(hi[0] - lo[0]), abs(hi[1] - lo[1]), 'bg-mc')
    f.grid(a, pad, side, side, tx, ty, 's-rule', 0.8, opacity=0.8)
    for p in d['unknowns']:
        f.circle(*px(p, a), 0.9, 'f-muted', opacity=0.4)

    src = d['row']['at']
    targets = d['row']['targets']
    pmax = max(t[2] for t in targets)
    for x, y, w in sorted(targets, key=lambda t: t[2]):
        r = w / pmax
        f.line(*px(src, a), *px((x, y), a), 's-mc', 0.4 + 5.0 * r, opacity=0.2 + 0.6 * r)
    for x, y, w in targets:
        f.circle(*px((x, y), a), 1.0 + 3.2 * (w / pmax) ** 0.5, 'f-mc')
    obstacle(a)
    f.circle(*px(src, a), 6.0, 'f-paper')
    f.circle(*px(src, a), 4.0, 'f-det')
    f.rect(a, pad, side, side, 's-rule', 1.2)
    ticks = list(range(math.ceil(x0d), int(x1d) + 1))
    axes_box(f, a, pad, side, x0d, x1d, ticks)

    # ---- right: one column of N.R ----------------------------------------
    b = pad + left + side + gap
    n = d['n']
    vals = d['column']['values']
    cell = side / n
    for j in range(n):
        i = 0
        while i < n:
            v = vals[j * n + i]
            if v is None:
                i += 1
                continue
            k = band(v)
            run = i + 1
            while run < n:
                nxt = vals[j * n + run]
                if nxt is None or band(nxt) != k:
                    break
                run += 1
            f.rect(b + i * cell, pad + side - (j + 1) * cell,
                   (run - i) * cell + 0.4, cell + 0.4, f'r{k}')
            i = run
    obstacle(b)
    sx, sy = px(d['column']['source'], b)
    f.line(sx - 1, sy - 7, sx - 1, sy + 7, 's-det', 3.4)
    f.rect(b, pad, side, side, 's-rule', 1.2)
    axes_box(f, b, pad, side, x0d, x1d, ticks, y_axis=False)

    # ---- keys -------------------------------------------------------------
    y = pad + side + below + 20
    f.circle(a + 4, y - 4, 4.0, 'f-det')
    f.text(a + 14, y, f'row of P at one panel: {len(targets)} targets, sum '
                      f'{sum(t[2] for t in targets):.2f}, max {pmax:.3f}', 't-sm')

    seg, top = 48, pad + side + below + 10
    for i in range(len(EDGES) + 1):
        f.rect(b + i * seg, top, seg, 11, f'r{i}')
    f.rect(b, top, seg * (len(EDGES) + 1), 11, 's-rule', 0.8)
    for i, e in enumerate(EDGES):
        x = b + (i + 1) * seg
        f.line(x, top + 11, x, top + 15, 's-rule', 0.8)
        f.text(x, top + 27, f'{e:g}', 't-sm', anchor='middle')
    f.text(b + seg * (len(EDGES) + 1) + 12, top + 10,
           f'unit data, peak {d["column"]["peak"]:.2f}', 't-sm')
    return f


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT)
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'],
                    help='PDF has no media queries, so auto writes the light palette there')
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'png', 'both', 'all'])
    a = ap.parse_args()
    fig = markov(a.theme)
    if fig is None:
        sys.exit('no out/operator.json — run `wods operator` first')
    for p in fig.save(a.out, 'markov', a.format):
        print(p)


if __name__ == '__main__':
    main()
