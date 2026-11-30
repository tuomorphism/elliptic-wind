#!/usr/bin/env python3
"""The city figure: a veering wind through 217 real building footprints.

The shading is speed *relative to the far-field wind at the same point*, not
absolute speed. The inflow is non-uniform — it arrives from the south-west and
turns toward the east — so absolute speed would mostly draw the boundary data
back at us. The ratio isolates what the buildings do: blue is sheltered, ochre
is channelled, and the palette is the one the speed figure uses.

The arrows are the solved wind direction on a coarse subgrid. They are what
shows the veer: along the south-west edge they run north-east, and by the east
edge they have swung toward the east.

Keys carry numbers; the words belong in the post.

Run the solve first (a few minutes):

    target/release/wods city data/export_Building.shp --tiles 24 --panels 8 \\
        --samples 512 --out out/city.json

then

    python3 blog/figures/city.py --format both
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gradient_field import EDGES, SPEED_DARK, SPEED_LIGHT, band  # noqa: E402
from svgkit import Fig, axes_box  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_JSON = os.path.join(ROOT, 'out')
DEFAULT_OUT = os.path.join(ROOT, 'blog', 'figures')

# Arrows on a coarse subgrid: dense enough to read the turn across the map,
# sparse enough not to become a texture.
ARROWS = 13
# Metres per axis tick.
TICK = 200


def load(name):
    p = os.path.join(OUT_JSON, name)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def city(theme):
    d = load('city.json')
    if not d:
        return None
    n, mn, mx = d['n'], d['min'], d['max']
    cells, far = d['field'], d['far_field']
    pad, side, key = 10, 560, 66
    left, below = 34, 26
    # Right margin clears the axis title, which sits at the end of the axis
    # rather than beyond the canvas.
    W = pad * 2 + left + side + 40
    H = pad * 2 + side + below + key
    f = Fig(W, H, 'Wind through 217 Helsinki building footprints, arriving from the '
                  'south-west and veering east, shaded by speed relative to that far-field wind.', theme)
    f.add_palette(SPEED_LIGHT, SPEED_DARK)
    x0 = pad + left
    sc = side / (mx[0] - mn[0])
    cell = side / n

    def px(p):
        return x0 + (p[0] - mn[0]) * sc, pad + side - (p[1] - mn[1]) * sc

    def ratio(k):
        """Solved speed over the far field's speed at the same point.

        `None` wherever the difference stencil is not fully central, which is
        the ring of cells against a wall and against the box. Those report
        speeds far above anything in the flow, and every statistic the solver
        prints already drops them, so shading them here would draw a bright
        halo round every building that is the differencing and not the wind.
        """
        c = cells[k]
        if not c:
            return None
        i, j = k % n, k // n
        if not (0 < i < n - 1 and 0 < j < n - 1):
            return None
        if not all(cells[b] for b in (k - 1, k + 1, k - n, k + n)):
            return None
        s = math.hypot(far[k][1], far[k][2])
        return math.hypot(c[1], c[2]) / s if s > 1e-12 else None

    # One rect per run of same-band cells in a row, as in the speed figure.
    for j in range(n):
        i = 0
        while i < n:
            r = ratio(j * n + i)
            if r is None:
                i += 1
                continue
            b = band(r)
            run = i + 1
            while run < n:
                nxt = ratio(j * n + run)
                if nxt is None or band(nxt) != b:
                    break
                run += 1
            f.rect(x0 + i * cell, pad + side - (j + 1) * cell,
                   (run - i) * cell + 0.4, cell + 0.4, f'v{b}')
            i = run

    # Buildings over the shading, outline only: 217 filled blocks at this
    # scale read as a smear, and the shading already says where they are.
    for o in d['obstacles']:
        f.poly([px(p) for p in o], 'f-paper', closed=True)
        f.poly([px(p) for p in o], 's-ink', 0.5, closed=True, opacity=0.75)

    # Direction arrows, one per subgrid box, taken from the cell nearest its
    # centre that is actually in the flow.
    step = n / ARROWS
    reach = max(1, int(step) // 2)
    for bj in range(ARROWS):
        for bi in range(ARROWS):
            ci, cj = int((bi + 0.5) * step), int((bj + 0.5) * step)
            pick = None
            for dj in range(-reach, reach + 1):
                for di in range(-reach, reach + 1):
                    i, j = ci + di, cj + dj
                    if 0 <= i < n and 0 <= j < n and cells[j * n + i]:
                        dist = di * di + dj * dj
                        if pick is None or dist < pick[0]:
                            pick = (dist, i, j)
            if pick is None:
                continue
            _, i, j = pick
            c = cells[j * n + i]
            v = (c[1], c[2])
            speed = math.hypot(*v)
            if speed < 1e-9:
                continue
            # Length carries speed, clamped so a fast cell cannot reach into
            # its neighbours; direction is what the arrow is here for.
            ln = min(0.42 * side / ARROWS * speed / 0.8, 0.46 * side / ARROWS)
            cx, cy = px((mn[0] + (i + 0.5) * d['h'], mn[1] + (j + 0.5) * d['h']))
            ux, uy = v[0] / speed, -v[1] / speed
            f.line(cx - 0.5 * ln * ux, cy - 0.5 * ln * uy,
                   cx + 0.5 * ln * ux, cy + 0.5 * ln * uy, 's-det', 1.3, arrow=True)

    f.rect(x0, pad, side, side, 's-rule', 1.2)
    t0 = int(math.ceil(mn[0] / TICK) * TICK)
    axes_box(f, x0, pad, side, mn[0], mx[0], list(range(t0, int(mx[0]) + 1, TICK)),
             xlabel='x (m)', ylabel='y (m)')

    # Colour bar, ticked at the band edges, plus what the arrows mean.
    seg, top = 54, pad + side + below + 14
    for i in range(len(EDGES) + 1):
        f.rect(x0 + i * seg, top, seg, 11, f'v{i}')
    f.rect(x0, top, seg * (len(EDGES) + 1), 11, 's-rule', 0.8)
    for i, e in enumerate(EDGES):
        x = x0 + (i + 1) * seg
        f.line(x, top + 11, x, top + 15, 's-rule', 0.8)
        f.text(x, top + 27, f'{e:g}', 't-sm', anchor='middle')
    f.text(x0 + seg * (len(EDGES) + 1) + 12, top + 10, 'speed / far-field speed', 't-sm')
    # Clear of the bar's tick labels, which sit at top + 27.
    ay = top + 46
    f.line(x0 + 2, ay, x0 + 26, ay, 's-det', 1.3, arrow=True)
    f.text(x0 + 34, ay + 4, f'wind direction: {d["inflow_deg"]:.0f}° from the south-west, '
                            f'veering {d["veer_deg"]:.0f}° east', 't-sm')
    return f


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT)
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'],
                    help='PDF has no media queries, so auto writes the light palette there')
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'png', 'both', 'all'])
    a = ap.parse_args()
    fig = city(a.theme)
    if fig is None:
        sys.exit('no out/city.json — run `wods city` first; see the header of this file')
    for p in fig.save(a.out, 'city', a.format):
        print(p)


if __name__ == '__main__':
    main()
