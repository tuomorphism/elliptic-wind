#!/usr/bin/env python3
"""A schematic: counting walk exits into panels, inside a co-edge domain.

Two tiles sharing an interface. Walks start on that interface, which is why
the pair has to be taken together: on its own the interface is a boundary of
both tiles, and a walk starting on a boundary has already finished. The
surrounding outline is cut into panels, and the bars outside it are the tally
of where the walks ended. That tally is the row of the transition matrix.

The walks are real Walk on Spheres paths in the rectangle, only the geometry
is a cartoon. Eleven paths are drawn, while the bars count four hundred, so
the histogram is not as ragged as eleven samples would make it.

    python3 blog/figures/panels.py --format both
"""
from __future__ import annotations

import argparse
import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svgkit import Fig  # noqa: E402

DEFAULT_OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'figures')

# The co-edge domain, in figure coordinates: two tiles meeting at MID.
X0, X1, Y0, Y1 = 74.0, 474.0, 46.0, 306.0
MID = 0.5 * (X0 + X1)
START = (MID, 0.5 * (Y0 + Y1))
PER_SIDE = 5          # panels per half-edge, so 6 outline segments * 5
EPS = 2.0


def panels():
    """The outline cut into panels: (start, end, outward normal) each."""
    out = []
    for a, b in ((X0, MID), (MID, X1)):                      # bottom, then top
        for s in range(PER_SIDE):
            u, v = a + (b - a) * s / PER_SIDE, a + (b - a) * (s + 1) / PER_SIDE
            out.append(((u, Y0), (v, Y0), (0.0, -1.0)))
            out.append(((u, Y1), (v, Y1), (0.0, 1.0)))
    for s in range(PER_SIDE):                                 # left and right
        u, v = Y0 + (Y1 - Y0) * s / PER_SIDE, Y0 + (Y1 - Y0) * (s + 1) / PER_SIDE
        out.append(((X0, u), (X0, v), (-1.0, 0.0)))
        out.append(((X1, u), (X1, v), (1.0, 0.0)))
    return out


def walk(rng, record_steps):
    """One Walk on Spheres path in the rectangle; returns (points, exit)."""
    p = START
    pts, steps = [p], []
    for _ in range(200):
        r = min(p[0] - X0, X1 - p[0], p[1] - Y0, Y1 - p[1])
        if r < EPS:
            break
        if record_steps:
            steps.append((p, r))
        th = rng.random() * math.tau
        p = (p[0] + r * math.cos(th), p[1] + r * math.sin(th))
        pts.append(p)
    # snap to the nearest point of the outline
    d = [(p[0] - X0, (X0, p[1])), (X1 - p[0], (X1, p[1])),
         (p[1] - Y0, (p[0], Y0)), (Y1 - p[1], (p[0], Y1))]
    exit_pt = min(d, key=lambda t: t[0])[1]
    pts.append(exit_pt)
    return pts, exit_pt, steps


def which_panel(pt, cells):
    best, bi = 1e18, 0
    for i, (a, b, _) in enumerate(cells):
        mx, my = 0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])
        d = (pt[0] - mx) ** 2 + (pt[1] - my) ** 2
        if d < best:
            best, bi = d, i
    return bi


def figure(theme):
    f = Fig(548, 372, 'Walks starting on the interface shared by two tiles, with their exits '
                      'tallied into the panels of the surrounding outline.', theme)
    cells = panels()

    # The co-edge domain: two tiles, tinted, with the shared interface between.
    f.rect(X0, Y0, X1 - X0, Y1 - Y0, 'bg-mc')
    f.rect(X0, Y0, X1 - X0, Y1 - Y0, 's-rule', 1.2)

    # Tally a few hundred walks, draw a handful.
    rng = random.Random(7)
    counts = [0] * len(cells)
    for _ in range(400):
        _, exit_pt, _ = walk(rng, False)
        counts[which_panel(exit_pt, cells)] += 1
    top = max(counts)

    rng = random.Random(3)
    for _ in range(11):
        pts, exit_pt, _ = walk(rng, False)
        f.poly(pts, 's-mc', 1.0, opacity=0.7)
        f.circle(*exit_pt, 2.6, 'f-mc')

    # Panel divisions, and the tally standing outside each panel.
    for (a, b, n), c in zip(cells, counts):
        for e in (a, b):
            f.line(e[0], e[1], e[0] + 7 * n[0], e[1] + 7 * n[1], 's-rule', 1.0)
        h = 26.0 * c / top
        mx, my = 0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])
        wx, wy = abs(b[0] - a[0]), abs(b[1] - a[1])
        if n[1]:                                   # bottom or top panel
            y = my + (3 if n[1] > 0 else -3 - h)
            f.rect(mx - wx / 2 + 3, y, wx - 6, h, 'f-mc', opacity=0.8)
        else:
            x = mx + (3 if n[0] > 0 else -3 - h)
            f.rect(x, my - wy / 2 + 3, h, wy - 6, 'f-mc', opacity=0.8)

    # The shared interface, and the point the walks start from.
    f.line(MID, Y0, MID, Y1, 's-mc', 2.4)
    f.circle(*START, 6.0, 'f-paper')
    f.circle(*START, 4.0, 'f-det')
    return f


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT)
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'])
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'both'])
    a = ap.parse_args()
    for p in figure(a.theme).save(a.out, 'panels', a.format):
        print(p)


if __name__ == '__main__':
    main()
