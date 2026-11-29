#!/usr/bin/env python3
"""The two figures for the blog post. Nothing diagnostic, just the pictures.

    python3 blog/figures/showcase.py                  # SVG
    python3 blog/figures/showcase.py --format pdf     # or PDF, or both

**flow-net** — equipotentials and streamlines of the solved flow past a circle
and a square. A classic flow net: the two families cross at right angles, and
the picture is drawn from the potential itself rather than its gradient, so it
shows what the solver actually computes.

**walks** — every Walk on Stars path the solver ran while tabulating the
cylinder scene, about a thousand of them, over the tiling they live in. Each
one starts at a collocation point on an interface and dies on a neighbouring
one, which is the whole method in one picture: the walks are short and local,
and the long-range coupling is left to the linear solve.

Inputs (from the repo root):

    target/release/wods viz-tiled                                    # walks
    target/release/wods wind --obstacle circle --tiles 16 --panels 8 \\
        --samples 8192 --out out/wind-circle.json                    # flow-net
    target/release/wods wind --obstacle square --tiles 16 --panels 8 \\
        --samples 8192 --out out/wind-square.json
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svgkit import Fig  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_JSON = os.path.join(ROOT, 'out')
DEFAULT_OUT = os.path.join(ROOT, 'blog', 'figures')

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


def trace(cells, n, h, mn, start, step, max_len):
    """RK2 streamline through the velocity grid, by bilinear sampling."""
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
        return (acc[0] / wsum, acc[1] / wsum) if wsum > 0.6 else None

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


# --------------------------------------------------------------------------
def flow_net(theme):
    """Equipotentials and streamlines: the classic flow net."""
    scenes = [w for w in (load('wind-circle.json'), load('wind-square.json')) if w]
    if not scenes:
        return None
    pad, side, gap = 44, 430, 38
    W = pad * 2 + side * len(scenes) + gap * (len(scenes) - 1)
    H = pad + side + 64
    f = Fig(W, H, 'Flow nets of the solved potential flow past a circle and a square: '
                  'streamlines crossing equipotential lines at right angles.', theme)

    for k, w in enumerate(scenes):
        n, h, mn, mx = w['n'], w['h'], w['min'], w['max']
        cells = w['field']
        x0 = pad + k * (side + gap)
        sc = side / (mx[0] - mn[0])

        def px(p, x0=x0, mn=mn, sc=sc):
            return x0 + (p[0] - mn[0]) * sc, pad + side - (p[1] - mn[1]) * sc

        # Equipotentials. phi runs about -2 to 2 across the box; 33 levels put
        # one roughly every eighth of a tile.
        phi = [c[0] if c else None for c in cells]
        vals = [v for v in phi if v is not None]
        lo, hi = min(vals), max(vals)
        levels = [lo + (hi - lo) * (m + 0.5) / 33 for m in range(33)]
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
        f.text(x0, pad - 14, w['obstacle'], 't')
        if k == 0:
            f.line(x0 - 28, pad + side / 2, x0 - 8, pad + side / 2, 's-ink', 1.6, arrow=True)

    f.text(pad, pad + side + 28, 'streamlines (blue) and equipotentials (ochre) of the solved '
                                 'potential; they meet at right angles', 't-sm')
    f.text(pad, pad + side + 46, 'because one is the gradient flow of the other', 't-sm')
    return f


# --------------------------------------------------------------------------
def walks(theme):
    """Every walk the solver ran, with one co-edge domain picked out of it."""
    t = load('tiled.json')
    if not t:
        return None
    s = next((x for x in t if x['id'] == 'cylinder'), t[0])
    (x0, y0), (x1, y1) = s['min'], s['max']
    pad, side = 44, 620
    W, H = pad * 2 + side, pad + side + 86
    sc = side / max(x1 - x0, y1 - y0)
    f = Fig(W, H, 'Every Walk on Stars path the solver ran on the cylinder scene, with the '
                  'walks of one co-edge domain picked out: each starts on that domain\'s '
                  'interface and is absorbed on one of the six around it.', theme)

    def px(p):
        return pad + (p[0] - x0) * sc, pad + side - (p[1] - y0) * sc

    panels = [p for p in s['panel'] if p['kind'] == 'unknown']
    # Feature the interface with the most walks whose domain also meets the
    # obstacle, so the picked-out walks show a wall as well as interfaces.
    by_edge = {}
    for p in panels:
        by_edge.setdefault(p['edge'], []).append(p)
    def touches_obstacle(ps):
        i0, i1, j0, j1 = ps[0]['domain']
        lo = (x0 + i0 * (x1 - x0) / s['tiles'][0], y0 + j0 * (y1 - y0) / s['tiles'][1])
        hi = (x0 + i1 * (x1 - x0) / s['tiles'][0], y0 + j1 * (y1 - y0) / s['tiles'][1])
        return any(lo[0] <= q[0] <= hi[0] and lo[1] <= q[1] <= hi[1] for o in s['obstacles'] for q in o)
    def wide(ps):
        i0, i1, j0, j1 = ps[0]['domain']
        return (i1 - i0) > (j1 - j0)
    feature = max(by_edge.values(), key=lambda ps: (wide(ps), touches_obstacle(ps), len(ps)))
    i0, i1, j0, j1 = feature[0]['domain']
    dlo = (x0 + i0 * (x1 - x0) / s['tiles'][0], y0 + j0 * (y1 - y0) / s['tiles'][1])
    dhi = (x0 + i1 * (x1 - x0) / s['tiles'][0], y0 + j1 * (y1 - y0) / s['tiles'][1])

    # The featured domain, tinted, under everything.
    a, b = px(dlo), px((dhi[0], dhi[1]))
    f.rect(min(a[0], b[0]), min(a[1], b[1]), abs(b[0] - a[0]), abs(b[1] - a[1]), 'bg-mc')
    f.rect(pad, pad, side, side, 's-rule', 1.2)
    f.grid(pad, pad, side, side, s['tiles'][0], s['tiles'][1], 's-rule', 1.0, opacity=0.8)

    featured = {id(p) for p in feature}
    for p in panels:
        if id(p) in featured:
            continue
        for wk in p['walks']:
            if len(wk) > 1:
                f.poly([px(q) for q in wk], 's-mc', 0.8, opacity=0.17)

    # The featured domain's own walks, at full strength.
    for p in feature:
        for wk in p['walks']:
            if len(wk) > 1:
                f.poly([px(q) for q in wk], 's-mc', 1.0, opacity=0.7)
    for p in feature:
        for wk in p['walks']:
            if len(wk) > 1:
                f.circle(*px(wk[-1]), 2.6, 'f-det')
    # Start points last, with a halo, or they vanish into their own walks.
    for p in feature:
        f.circle(*px((p['x'], p['y'])), 5.2, 'f-paper')
        f.circle(*px((p['x'], p['y'])), 3.4, 'f-mc')

    for o in s['obstacles']:
        f.poly([px(q) for q in o], 'f-paper', closed=True)
        f.poly([px(q) for q in o], 'bg-ink', closed=True)
        f.poly([px(q) for q in o], 's-ink', 1.6, closed=True)

    total = sum(len(p['walks']) for p in panels)
    f.text(pad, pad - 14, f'{total} walks on {s["tiles"][0]}x{s["tiles"][1]} tiles; '
                          f'{sum(len(p["walks"]) for p in feature)} of them picked out', 't')
    y = pad + side + 28
    f.circle(pad + 4, y - 4, 3.4, 'f-mc')
    f.text(pad + 14, y, 'start: a collocation point on the shared interface', 't-sm')
    f.circle(pad + 360, y - 4, 2.6, 'f-det')
    f.text(pad + 370, y, 'end: absorbed on a neighbour', 't-sm')
    f.text(pad, y + 20, 'the tinted pair of tiles is one co-edge domain. Its walks never leave '
                        'it, which is why they', 't-sm')
    f.text(pad, y + 38, 'stay short; the coupling between domains is left to the linear solve.', 't-sm')
    return f


FIGURES = {'flow-net': flow_net, 'walks': walks}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT)
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'])
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'both'])
    ap.add_argument('--only', action='append', choices=sorted(FIGURES))
    a = ap.parse_args()
    for name in (a.only or sorted(FIGURES)):
        fig = FIGURES[name](a.theme)
        if fig is None:
            print(f'skipped {name}: missing input in out/', file=sys.stderr)
            continue
        for p in fig.save(a.out, name, a.format):
            print(p)


if __name__ == '__main__':
    main()
