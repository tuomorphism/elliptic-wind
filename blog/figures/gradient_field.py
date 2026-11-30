#!/usr/bin/env python3
"""The second figure: the raw gradient field past a circle and a square.

Speed from central differences on the tabulated collocation grid, banded about
the free stream so blue is sheltered and ochre accelerated. Where the flow net
shows the potential — smooth, because that is what the solver estimates — this
shows its gradient, speckle and all. The speckle is real: differencing a Monte
Carlo field amplifies its noise, and nothing here hides that.

Carries a colour bar ticked at the band edges, but no caption: the words
belong in the post, around the image.

Needs the same two scenes as the flow net (about 30 s each):

    target/release/wods wind --obstacle circle --tiles 16 --panels 8 \\
        --samples 8192 --out out/wind-circle.json
    target/release/wods wind --obstacle square --tiles 16 --panels 8 \\
        --samples 8192 --out out/wind-square.json

then

    python3 blog/figures/gradient_field.py --format both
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

# Diverging about the free stream |U| = 1: below it the street is sheltered,
# above it the flow is channelled. Same two hues as everything else.
SPEED_LIGHT = {'v0': '#1f54c8', 'v1': '#6f88c9', 'v2': '#aab3c2', 'v3': '#d8cdb8',
               'v4': '#c08a3e', 'v5': '#9c5f12'}
SPEED_DARK = {'v0': '#84a9ff', 'v1': '#6a84c0', 'v2': '#4a5466', 'v3': '#6b5632',
              'v4': '#b07f3d', 'v5': '#e0a95f'}
EDGES = [0.6, 0.9, 1.0, 1.15, 1.4]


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


def gradient_field(theme):
    scenes = [w for w in (load('wind-circle.json'), load('wind-square.json')) if w]
    if not scenes:
        return None
    pad, side, gap, key = 10, 430, 34, 42
    left, below = 30, 26
    W = pad * 2 + left + side * len(scenes) + gap * (len(scenes) - 1) + 14
    H = pad * 2 + side + below + key
    f = Fig(W, H, 'Speed of the solved flow past a circle and a square, from central '
                  'differences on the collocation grid, banded about the free stream.', theme)
    f.add_palette(SPEED_LIGHT, SPEED_DARK)

    for k, w in enumerate(scenes):
        n, mn, mx = w['n'], w['min'], w['max']
        cells = w['field']
        x0 = pad + left + k * (side + gap)
        sc = side / (mx[0] - mn[0])
        cell = side / n

        def px(p, x0=x0, mn=mn, sc=sc):
            return x0 + (p[0] - mn[0]) * sc, pad + side - (p[1] - mn[1]) * sc

        # One rect per run of same-band cells in a row, or the file triples.
        for j in range(n):
            i = 0
            while i < n:
                c = cells[j * n + i]
                if not c:
                    i += 1
                    continue
                b = band(math.hypot(c[1], c[2]))
                run = i + 1
                while run < n:
                    nxt = cells[j * n + run]
                    if not nxt or band(math.hypot(nxt[1], nxt[2])) != b:
                        break
                    run += 1
                f.rect(x0 + i * cell, pad + side - (j + 1) * cell,
                       (run - i) * cell + 0.4, cell + 0.4, f'v{b}')
                i = run

        for o in w['obstacles']:
            f.poly([px(p) for p in o], 'f-paper', closed=True)
            f.poly([px(p) for p in o], 'bg-ink', closed=True)
            f.poly([px(p) for p in o], 's-ink', 1.6, closed=True)
        f.rect(x0, pad, side, side, 's-rule', 1.2)
        ticks = list(range(math.ceil(mn[0]), int(mx[0]) + 1))
        axes_box(f, x0, pad, side, mn[0], mx[0], ticks, y_axis=(k == 0))

    # Colour bar: one segment per band, ticked at the band edges.
    seg, top = 54, pad + side + below + 14
    for i in range(len(EDGES) + 1):
        f.rect(pad + left + i * seg, top, seg, 11, f'v{i}')
    f.rect(pad + left, top, seg * (len(EDGES) + 1), 11, 's-rule', 0.8)
    for i, e in enumerate(EDGES):
        x = pad + left + (i + 1) * seg
        f.line(x, top + 11, x, top + 15, 's-rule', 0.8)
        f.text(x, top + 27, f'{e:g}', 't-sm', anchor='middle')
    f.text(pad + left + seg * (len(EDGES) + 1) + 12, top + 10, 'speed, free stream = 1', 't-sm')
    return f


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT)
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'],
                    help='PDF has no media queries, so auto writes the light palette there')
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'png', 'both', 'all'])
    a = ap.parse_args()
    fig = gradient_field(a.theme)
    if fig is None:
        sys.exit('no wind scenes in out/ — see the header of this file')
    for p in fig.save(a.out, 'gradient-field', a.format):
        print(p)


if __name__ == '__main__':
    main()
