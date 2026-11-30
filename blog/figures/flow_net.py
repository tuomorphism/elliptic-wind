#!/usr/bin/env python3
"""The figure for the blog post: a flow net past a circle and a square.

Equipotentials of the solved potential, with streamlines traced through it.
The two families cross at right angles, which is what a flow net is for.
Drawn from the potential rather than from its gradient: the gradient carries
the Monte Carlo noise, the potential does not.

Carries a key — the two line colours and the contour interval — but no
caption: the words belong in the post, around the image.

Run the two scenes first, from the repo root (about 30 s each):

    cargo build --release -p wods-cli
    target/release/wods wind --obstacle circle --tiles 16 --panels 8 \\
        --samples 8192 --out out/wind-circle.json
    target/release/wods wind --obstacle square --tiles 16 --panels 8 \\
        --samples 8192 --out out/wind-square.json

then

    python3 blog/figures/flow_net.py                 # SVG
    python3 blog/figures/flow_net.py --format pdf    # or PDF, or both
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

# Contour interval, in the same units as the potential (the free stream gives
# phi = x, so one step is 0.125 of a box width per unit length).
STEP = 0.125

# Marching-squares cases, corner bits bl=1, br=2, tr=4, tl=8; edges are
# 0 bottom, 1 right, 2 top, 3 left.
CASES = {
    1: [(0, 3)], 2: [(0, 1)], 3: [(1, 3)], 4: [(1, 2)], 5: [(0, 1), (2, 3)],
    6: [(0, 2)], 7: [(2, 3)], 8: [(2, 3)], 9: [(0, 2)], 10: [(0, 3), (1, 2)],
    11: [(1, 2)], 12: [(1, 3)], 13: [(0, 1)], 14: [(0, 3)],
}


def load(name):
    p = os.path.join(OUT_JSON, name)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def contours(phi, n, h, mn, levels):
    """Marching squares over a grid with holes; returns segments per level."""
    segs = []
    for j in range(n - 1):
        for i in range(n - 1):
            v = (phi[j * n + i], phi[j * n + i + 1], phi[(j + 1) * n + i + 1], phi[(j + 1) * n + i])
            if any(c is None for c in v):
                continue
            x, y = mn[0] + (i + 0.5) * h, mn[1] + (j + 0.5) * h
            corner = ((x, y), (x + h, y), (x + h, y + h), (x, y + h))
            for lev in levels:
                case = sum(1 << k for k, c in enumerate(v) if c > lev)
                for a, b in CASES.get(case, ()):
                    def point(e):
                        p, q = corner[e], corner[(e + 1) % 4]
                        va, vb = v[e], v[(e + 1) % 4]
                        t = 0.5 if va == vb else (lev - va) / (vb - va)
                        return (p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]))
                    segs.append((point(a), point(b)))
    return segs


def trace(cells, n, h, mn, start, step, max_len, min_weight=0.6):
    """RK2 streamline through the velocity grid, by bilinear sampling.

    `min_weight` is how much of the four-corner stencil has to be in the flow
    before a sample counts. The default stops a line well clear of a wall,
    which is what the open scenes want. A dense scene needs it lower, or
    every line ends at the first building it passes: see city_streamlines.py.
    """
    def sample(p):
        gx, gy = (p[0] - mn[0]) / h - 0.5, (p[1] - mn[1]) / h - 0.5
        i, j = int(math.floor(gx)), int(math.floor(gy))
        fx, fy = gx - i, gy - j
        acc, wsum = [0.0, 0.0], 0.0
        for di, dj, w in ((0, 0, (1 - fx) * (1 - fy)), (1, 0, fx * (1 - fy)),
                          (0, 1, (1 - fx) * fy), (1, 1, fx * fy)):
            a, b = i + di, j + dj
            if 0 <= a < n and 0 <= b < n and w > 0 and cells[b * n + a]:
                acc[0] += w * cells[b * n + a][1]
                acc[1] += w * cells[b * n + a][2]
                wsum += w
        return (acc[0] / wsum, acc[1] / wsum) if wsum > min_weight else None

    pts, p = [start], start
    for _ in range(max_len):
        v = sample(p)
        if v is None:
            break
        sp = math.hypot(*v) or 1.0
        mid = (p[0] + 0.5 * step * v[0] / sp, p[1] + 0.5 * step * v[1] / sp)
        w = sample(mid)
        if w is None:
            break
        sw = math.hypot(*w) or 1.0
        p = (p[0] + step * w[0] / sw, p[1] + step * w[1] / sw)
        if not (mn[0] <= p[0] <= mn[0] + n * h and mn[1] <= p[1] <= mn[1] + n * h):
            break
        pts.append(p)
    return pts


def flow_net(theme):
    scenes = [w for w in (load('wind-circle.json'), load('wind-square.json')) if w]
    if not scenes:
        return None
    pad, side, gap, key = 10, 430, 34, 34
    left, below = 30, 26
    W = pad * 2 + left + side * len(scenes) + gap * (len(scenes) - 1) + 14
    H = pad * 2 + side + below + key
    f = Fig(W, H, 'Flow nets of the solved potential flow past a circle and a square: '
                  'streamlines crossing equipotential lines at right angles.', theme)

    for k, w in enumerate(scenes):
        n, h, mn, mx = w['n'], w['h'], w['min'], w['max']
        cells = w['field']
        x0 = pad + left + k * (side + gap)
        sc = side / (mx[0] - mn[0])

        def px(p, x0=x0, mn=mn, sc=sc):
            return x0 + (p[0] - mn[0]) * sc, pad + side - (p[1] - mn[1]) * sc

        # Equipotentials every STEP, the same in both panels so they compare.
        phi = [c[0] if c else None for c in cells]
        vals = [v for v in phi if v is not None]
        lo, hi = min(vals), max(vals)
        levels = [m * STEP for m in range(math.ceil(lo / STEP), int(hi / STEP) + 1)]
        for a, b in contours(phi, n, h, mn, levels):
            f.line(*px(a), *px(b), 's-det', 0.75, opacity=0.55)

        # Streamlines, seeded up the inflow edge and inset so the difference
        # stencil at the seed is still central.
        span = (mx[1] - mn[1]) - 6 * h
        for m in range(30):
            y = mn[1] + 3 * h + (m + 0.5) * span / 30
            line = trace(cells, n, h, mn, (mn[0] + 1.5 * h, y), 0.6 * h, 2400)
            if len(line) > 3:
                f.poly([px(p) for p in line], 's-mc', 1.15, opacity=0.95)

        for o in w['obstacles']:
            f.poly([px(p) for p in o], 'f-paper', closed=True)
            f.poly([px(p) for p in o], 'bg-ink', closed=True)
            f.poly([px(p) for p in o], 's-ink', 1.6, closed=True)
        f.rect(x0, pad, side, side, 's-rule', 1.2)
        ticks = list(range(math.ceil(mn[0]), int(mx[0]) + 1))
        axes_box(f, x0, pad, side, mn[0], mx[0], ticks, y_axis=(k == 0))

    y = pad + side + below + 20
    f.line(pad + left, y - 4, pad + left + 26, y - 4, 's-mc', 1.6)
    f.text(pad + left + 32, y, 'streamlines', 't-sm')
    f.line(pad + left + 150, y - 4, pad + left + 176, y - 4, 's-det', 1.0)
    f.text(pad + left + 182, y, f'equipotentials, step {STEP:g}', 't-sm')
    return f


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT)
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'],
                    help='PDF has no media queries, so auto writes the light palette there')
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'png', 'both', 'all'])
    a = ap.parse_args()
    fig = flow_net(a.theme)
    if fig is None:
        sys.exit('no wind scenes in out/ — see the header of this file')
    for p in fig.save(a.out, 'flow-net', a.format):
        print(p)


if __name__ == '__main__':
    main()
