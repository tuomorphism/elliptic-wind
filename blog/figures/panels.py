#!/usr/bin/env python3
"""A schematic: counting walk exits into panels, inside a co-edge domain.

Two tiles sharing an interface. Walks start on that interface, which is why
the pair has to be taken together: on its own the interface is a boundary of
both tiles, and a walk starting on a boundary has already finished. The
surrounding outline is cut into panels, and each panel is drawn at a width
set by how many walks ended on it, so the boundary thickens where they land.
That tally is the row of the transition matrix.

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
X0, X1, Y0, Y1 = 46.0, 476.0, 16.0, 231.0   # two 215 x 215 tiles
MID = 0.5 * (X0 + X1)
START = (MID, 0.5 * (Y0 + Y1))
PER_SIDE = 5          # panels per half-edge, all the same length
TALLY = 400           # walks counted into the outline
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
    f = Fig(524, 285, 'Walks starting on the interface shared by two tiles, with their exits '
                      'tallied into the panels of the surrounding outline.', theme)
    cells = panels()

    f.rect(X0, Y0, X1 - X0, Y1 - Y0, 'bg-mc', opacity=0.55)

    # Tally a few hundred walks, draw a handful.
    rng = random.Random(7)
    counts = [0] * len(cells)
    for _ in range(TALLY):
        _, exit_pt, _ = walk(rng, False)
        counts[which_panel(exit_pt, cells)] += 1
    top = max(counts)

    rng = random.Random(3)
    for _ in range(12):
        pts, exit_pt, _ = walk(rng, False)
        f.poly(pts, 's-mc', 0.8, opacity=0.4)
        f.circle(*exit_pt, 1.8, 'f-mc', opacity=0.85)

    # The outline carries the tally: each panel is drawn at a width set by how
    # many walks ended on it, so the boundary thickens where they land.
    for (a, b, n), c in zip(cells, counts):
        f.line(a[0], a[1], b[0], b[1], 's-rule', 1.0)
        if c:
            f.line(a[0], a[1], b[0], b[1], 's-mc', 0.8 + 5.0 * c / top, opacity=0.9)
        f.line(a[0], a[1], a[0] + 4 * n[0], a[1] + 4 * n[1], 's-rule', 1.0)

    # The shared interface, and the point the walks start from.
    f.line(MID, Y0, MID, Y1, 's-mc', 1.6, dash='4 3')
    f.circle(*START, 5.5, 'f-paper')
    f.circle(*START, 3.6, 'f-det')

    # Which tile is which, matching the names used in the text.
    f.text(0.5 * (X0 + MID), Y0 + 17, 'tile i', 't-sm', anchor='middle')
    f.text(0.5 * (MID + X1), Y0 + 17, 'tile j', 't-sm', anchor='middle')

    # Axes, in units of one tile.
    for x, lab in ((X0, '0'), (MID, '1'), (X1, '2')):
        f.line(x, Y1, x, Y1 + 4, 's-rule', 1.0)
        f.text(x, Y1 + 16, lab, 't-sm', anchor='middle')
    for y_, lab in ((Y1, '0'), (Y0, '1')):
        f.line(X0 - 4, y_, X0, y_, 's-rule', 1.0)
        f.text(X0 - 8, y_ + 3.5, lab, 't-sm', anchor='end')
    f.text(X1 + 8, Y1 + 4, 'tiles', 't-sm')   # both axes are the same unit

    y = Y1 + 42
    f.circle(X0 + 4, y - 4, 3.6, 'f-det')
    f.text(X0 + 12, y, 'start', 't-sm')
    f.line(X0 + 80, y - 4, X0 + 100, y - 4, 's-mc', 1.6, dash='4 3')
    f.text(X0 + 106, y, 'shared interface e', 't-sm')
    f.line(X0 + 250, y - 4, X0 + 260, y - 4, 's-mc', 1.0)
    f.line(X0 + 264, y - 4, X0 + 274, y - 4, 's-mc', 5.0)
    f.text(X0 + 282, y, f'width = share of {TALLY} walks', 't-sm')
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
