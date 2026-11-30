#!/usr/bin/env python3
"""The city again, as streamlines rather than bands.

Same solve as `city.py`, read a different way. The banded figure answers "how
fast, compared with the wind that would be here anyway"; this one answers
"where does the air actually go". Streamlines are seeded along the two inflow
edges, south and west, because the wind arrives from the south-west, and are
traced by RK2 through the same velocity grid the bands were drawn from.

A line stops where the bilinear stencil runs out of cells that are in the
flow, which is to say at a wall. Lines therefore end against buildings rather
than passing through them, and the gaps between them are where the air is
channelled.

The stencil threshold is much lower here than in the flow net. At 7 m cells
nearly every point between two buildings has a masked neighbour, and at the
flow net's threshold every line stopped at the edge of the built area instead
of entering it. The cost is that a line running close to a wall is steered by
velocities from a one-sided difference, which is the stencil the solver's own
statistics exclude, so read the lines in the streets as indicative rather
than quantitative.

Needs the same solve as the banded figure (about twenty minutes):

    target/release/wods city data/export_Building.shp --tiles 24 --panels 8 \\
        --samples 4096 --out out/city.json

then

    python3 blog/figures/city_streamlines.py --format both
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flow_net import contours, trace  # noqa: E402
from svgkit import Fig, axes_box  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_JSON = os.path.join(ROOT, 'out')
DEFAULT_OUT = os.path.join(ROOT, 'blog', 'figures')

# Seeds per inflow edge. Both edges feed, since the wind comes in diagonally.
SEEDS = 26
# Minimum spacing between drawn lines, in metres. Evenly-spaced placement
# (Jobard and Lefebvre's rule) rather than seeding only at the inflow: lines
# released at the edge deflect around the built area as a block and leave the
# streets empty, which is exactly where the interesting flow is.
D_SEP = 17.0
# Metres per axis tick.
TICK = 200
# Drop stubs: a line shorter than this fraction of the box says nothing and
# only adds clutter around the walls.
MIN_LEN = 0.06
# Metres between equipotentials. phi spans about 1250 across this box, so 40
# gives a little over thirty of them, which is about the density the
# streamlines sit at.
STEP = 40.0


def load(name):
    p = os.path.join(OUT_JSON, name)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def city_streamlines(theme):
    d = load('city.json')
    if not d:
        return None
    n, mn, mx = d['n'], d['min'], d['max']
    cells, h = d['field'], d['h']
    pad, side, key = 10, 560, 64
    left, below = 34, 26
    W = pad * 2 + left + side + 40
    H = pad * 2 + side + below + key
    f = Fig(W, H, 'Flow net of a veering wind through 217 Helsinki building footprints: '
                  'evenly spaced streamlines crossing equipotentials at right angles.', theme)
    x0 = pad + left
    sc = side / (mx[0] - mn[0])
    span = mx[0] - mn[0]

    def px(p):
        return x0 + (p[0] - mn[0]) * sc, pad + side - (p[1] - mn[1]) * sc

    # Equipotentials first, under everything: phi is what the solver actually
    # estimates, so these are the smooth family and the streamlines are the
    # differentiated one. They meet at right angles wherever both are defined.
    phi = [c[0] if c else None for c in cells]
    lo = min(v for v in phi if v is not None)
    hi = max(v for v in phi if v is not None)
    levels = [lo + STEP * (k + 1) for k in range(int((hi - lo) / STEP))]
    for a, b in contours(phi, n, h, mn, levels):
        f.line(*px(a), *px(b), 's-det', 0.7, opacity=0.5)

    # Buildings over them, filled, so the streets read as the gaps between.
    for o in d['obstacles']:
        f.poly([px(p) for p in o], 'f-paper', closed=True)
        f.poly([px(p) for p in o], 'bg-ink', closed=True)
        f.poly([px(p) for p in o], 's-ink', 0.5, closed=True)

    # Seeds are inset by 1.5 cells so the difference stencil at the seed is
    # still central, as in the flow net.
    inset = 1.5 * h
    seeds = []
    for k in range(SEEDS):
        t = (k + 0.5) / SEEDS
        seeds.append((mn[0] + inset, mn[1] + t * span))   # western edge
        seeds.append((mn[0] + t * span, mn[1] + inset))   # southern edge

    # Interior candidates on a fine grid, so the streets get seeded too. The
    # inflow edges come first, so the open flow reads as continuous lines and
    # the street detail fills in around them.
    stride = max(1, int(D_SEP / h / 2))
    for j in range(stride // 2, n, stride):
        for i in range(stride // 2, n, stride):
            if cells[j * n + i]:
                seeds.append((mn[0] + (i + 0.5) * h, mn[1] + (j + 0.5) * h))

    # Occupancy buckets of side D_SEP, so the proximity test is local.
    taken: dict[tuple[int, int], list[tuple[float, float]]] = {}

    def too_close(p):
        bx, by = int((p[0] - mn[0]) / D_SEP), int((p[1] - mn[1]) / D_SEP)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for q in taken.get((bx + dx, by + dy), ()):
                    if math.dist(p, q) < D_SEP:
                        return True
        return False

    def claim(p):
        b = (int((p[0] - mn[0]) / D_SEP), int((p[1] - mn[1]) / D_SEP))
        taken.setdefault(b, []).append(p)

    drawn = 0
    for s in seeds:
        if too_close(s):
            continue
        fwd = trace(cells, n, h, mn, s, 0.6 * h, 1600, min_weight=0.12)
        back = trace(cells, n, h, mn, s, -0.6 * h, 1600, min_weight=0.12)
        line = back[::-1] + fwd[1:]
        if len(line) < 2:
            continue
        length = sum(math.dist(a, b) for a, b in zip(line, line[1:]))
        if length < MIN_LEN * span:
            continue
        # Stop a line where it runs into one already drawn, so the field keeps
        # an even density instead of bundling along the fast channels.
        clipped = [line[0]]
        for q in line[1:]:
            if too_close(q) and math.dist(q, s) > D_SEP:
                break
            clipped.append(q)
        if sum(math.dist(a, b) for a, b in zip(clipped, clipped[1:])) < MIN_LEN * span:
            continue
        for q in clipped:
            claim(q)
        f.poly([px(p) for p in clipped], 's-mc', 1.0, opacity=0.85)
        drawn += 1

    f.rect(x0, pad, side, side, 's-rule', 1.2)
    t0 = int(math.ceil(mn[0] / TICK) * TICK)
    axes_box(f, x0, pad, side, mn[0], mx[0], list(range(t0, int(mx[0]) + 1, TICK)),
             xlabel='x (m)', ylabel='y (m)')

    ky = pad + side + below + 20
    f.line(x0 + 2, ky - 4, x0 + 30, ky - 4, 's-mc', 1.4)
    f.text(x0 + 38, ky, f'{drawn} streamlines, {D_SEP:.0f} m apart', 't-sm')
    xe = x0 + 250
    f.line(xe, ky - 4, xe + 28, ky - 4, 's-det', 1.0)
    f.text(xe + 36, ky, f'equipotentials, step {STEP:g} m', 't-sm')
    f.text(x0 + 2, ky + 18, f'inflow {d["inflow_deg"]:.0f}° from the south-west, '
                            f'veering {d["veer_deg"]:.0f}° east', 't-sm')
    return f


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT)
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'],
                    help='PDF has no media queries, so auto writes the light palette there')
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'png', 'both', 'all'])
    a = ap.parse_args()
    fig = city_streamlines(a.theme)
    if fig is None:
        sys.exit('no out/city.json — run `wods city` first; see the header of this file')
    for p in fig.save(a.out, 'city-streamlines', a.format):
        print(p)


if __name__ == '__main__':
    main()
