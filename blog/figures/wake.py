#!/usr/bin/env python3
"""A schematic: what the potential flow model leaves out.

Both panels are streamlines, drawn as level sets of a stream function, so
they are rendered identically and the only difference between them is the
physics.

Left is exact potential flow past a cylinder, psi = U y (1 - a^2/r^2). It is
fore-aft symmetric, which is the whole problem with it as a wind model: the
picture downstream of the cylinder is the mirror of the picture upstream.

Right is a **sketch**, not a simulation. It is the same stream function plus
a wake term, tuned until the flow separates and closes into a recirculation
bubble. Nothing here solves Navier-Stokes, and this repository contains no
Navier-Stokes solver; the panel is there to show the shape of what the model
drops, not to quantify it. The figure labels it as a sketch for that reason.

    python3 blog/figures/wake.py --format both
"""
from __future__ import annotations

import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svgkit import Fig, axes_box  # noqa: E402

DEFAULT_OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'figures')

A = 0.5                      # cylinder radius
L = 4.0                      # the drawn region is [0, L] x [0, L]
C = 2.0                      # cylinder centre, at the middle of it
N = 260                      # sampling grid for the contours

# Marching-squares cases, corner bits bl=1, br=2, tr=4, tl=8; edges 0 bottom,
# 1 right, 2 top, 3 left.
CASES = {
    1: [(0, 3)], 2: [(0, 1)], 3: [(1, 3)], 4: [(1, 2)], 5: [(0, 1), (2, 3)],
    6: [(0, 2)], 7: [(2, 3)], 8: [(2, 3)], 9: [(0, 2)], 10: [(0, 3), (1, 2)],
    11: [(1, 2)], 12: [(1, 3)], 13: [(0, 1)], 14: [(0, 3)],
}


def psi_potential(x, y):
    x, y = x - C, y - C
    r2 = x * x + y * y
    return y * (1.0 - A * A / r2)


def psi_wake(x, y):
    """Potential flow plus a wake term: a sketch, not a solution."""
    s = psi_potential(x, y)
    x, y = x - C, y - C
    # Only act downstream, and ramp in smoothly: gating on x > 0 leaves a
    # visible seam down the middle of the picture.
    ramp = 0.5 * (1.0 + math.tanh(x / 0.12))
    # Pulls the streamlines apart behind the cylinder and reverses the flow
    # close in, which is what makes the bubble close.
    bubble = -1.35 * y * math.exp(-(((x - 0.95) / 0.95) ** 2) - ((y / 0.62) ** 2))
    spread = 0.30 * y * math.exp(-(((x - 2.1) / 1.9) ** 2) - ((y / 1.15) ** 2))
    return s + ramp * (bubble + spread)


def grid(fn):
    h = L / N
    vals = []
    for j in range(N + 1):
        y = j * h
        row = []
        for i in range(N + 1):
            x = i * h
            inside = (x - C) ** 2 + (y - C) ** 2 < A * A
            row.append(None if inside else fn(x, y))
        vals.append(row)
    return vals, h


def contours(vals, h, levels):
    segs = []
    for j in range(N):
        for i in range(N):
            v = (vals[j][i], vals[j][i + 1], vals[j + 1][i + 1], vals[j + 1][i])
            if any(c is None for c in v):
                continue
            x, y = i * h, j * h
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


def reversed_on_axis(fn):
    """Is there reversed flow behind the cylinder? u_x = d(psi)/dy."""
    out = []
    for k in range(40):
        x = C + A + 0.02 + k * 0.05
        ux = (fn(x, C + 0.02) - fn(x, C - 0.02)) / 0.04
        out.append((x - C, ux))
    return out


def figure(theme):
    pad, side, gap, key = 10, 430, 34, 30
    left, below = 30, 26
    W = pad * 2 + left + side * 2 + gap + 14
    H = pad * 2 + side + below + key
    f = Fig(W, H, 'Potential flow past a cylinder, fore-aft symmetric, beside a sketch of the '
                  'separated flow it leaves out.', theme)
    sc = side / L
    levels = [(-2.0 + 4.0 * (m + 0.5) / 34) for m in range(34)]  # psi is centred on 0

    for k, fn in enumerate((psi_potential, psi_wake)):
        x0 = pad + left + k * (side + gap)

        def px(p, x0=x0):
            return x0 + p[0] * sc, pad + side - p[1] * sc

        vals, h = grid(fn)
        for a, b in contours(vals, h, levels):
            f.line(*px(a), *px(b), 's-mc', 1.0, opacity=0.9)

        circle = [(C + A * math.cos(t * math.tau / 96), C + A * math.sin(t * math.tau / 96)) for t in range(96)]
        f.poly([px(p) for p in circle], 'f-paper', closed=True)
        f.poly([px(p) for p in circle], 'bg-ink', closed=True)
        f.poly([px(p) for p in circle], 's-ink', 1.6, closed=True)
        f.rect(x0, pad, side, side, 's-rule', 1.2)
        axes_box(f, x0, pad, side, 0.0, L, [0, 1, 2, 3, 4], y_axis=(k == 0))

    y = pad + side + below + 19
    f.text(pad + left, y, 'potential flow, exact', 't-sm')
    f.text(pad + left + side + gap, y, 'separated flow, sketch only, not a simulation', 't-sm')
    return f


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT)
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'])
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'png', 'both', 'all'])
    ap.add_argument('--check', action='store_true', help='report the sketch\'s reversed-flow region')
    a = ap.parse_args()
    if a.check:
        rev = [(x, u) for x, u in reversed_on_axis(psi_wake) if u < 0]
        pot = [(x, u) for x, u in reversed_on_axis(psi_potential) if u < 0]
        print(f'potential flow, reversed-flow points on the axis: {len(pot)}')
        if rev:
            print(f'sketch, reversed flow from x = {rev[0][0]:.2f} to {rev[-1][0]:.2f} '
                  f'(cylinder radius {A}), min u_x = {min(u for _, u in rev):.2f}')
        else:
            print('sketch has no reversed flow; the bubble term needs strengthening')
        return
    for p in figure(a.theme).save(a.out, 'wake', a.format):
        print(p)


if __name__ == '__main__':
    main()
