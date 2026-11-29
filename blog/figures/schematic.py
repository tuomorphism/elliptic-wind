#!/usr/bin/env python3
"""Schematic figures for the WoDS explainer: geometry and labels, no solver.

Every figure is self-contained and regenerates in milliseconds, so edit the
coordinates here rather than touching the SVGs.

    python3 blog/figures/schematic.py                 # all of them
    python3 blog/figures/schematic.py --only co-edge   # one
    python3 blog/figures/schematic.py --theme light    # fixed palette

Colour convention (see svgkit): blue = estimated by Monte Carlo, ochre =
solved deterministically, dashed = Neumann wall.
"""
from __future__ import annotations

import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svgkit import Fig, axes  # noqa: E402

DEFAULT_OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'figures')


# --------------------------------------------------------------------------
def fair_game(theme):
    """The martingale picture: a walk, and the values it stands on."""
    f = Fig(920, 300, 'A random walk from an interior point to the boundary, beside the '
                      'sequence of values it stands on, which drifts nowhere because every '
                      'step is an unbiased bet.', theme)
    box = (20.0, 30.0, 350.0, 270.0)          # x0, y0, x1, y1
    wall = (215.0, 110.0, 293.0, 156.0)
    f.rect(box[0], box[1], box[2] - box[0], box[3] - box[1], 's-ink', 1.6)
    f.wall([(wall[0], wall[1]), (wall[2], wall[1]), (wall[2], wall[3]), (wall[0], wall[3])])
    f.text((wall[0] + wall[2]) / 2, (wall[1] + wall[3]) / 2 + 4, 'wall', 't-sm', anchor='middle')

    def radius(p):
        """Distance to the nearest boundary: this is what sets the step size,
        so the drawn circles must actually fit inside the domain."""
        bx = min(p[0] - box[0], box[2] - p[0], p[1] - box[1], box[3] - p[1])
        dx = max(wall[0] - p[0], 0.0, p[0] - wall[2])
        dy = max(wall[1] - p[1], 0.0, p[1] - wall[3])
        return min(bx, math.hypot(dx, dy))

    # Each step lands on its own circle, so the walk is geometrically honest.
    p = (120.0, 190.0)
    steps = []
    for deg in (-62.0, -78.0, -95.0):
        r = radius(p)
        if r < 2.0:                           # inside the eps-shell: stop
            break
        steps.append((p, r))
        p = (p[0] + r * math.cos(math.radians(deg)), p[1] + r * math.sin(math.radians(deg)))
    for (c, r) in steps:
        f.circle(c[0], c[1], r, 's-rule', 1.0)
    walk = [c for c, _ in steps] + [p]
    f.poly(walk, 's-mc', 2.0)
    for i, (x, y) in enumerate(walk):
        f.circle(x, y, 4.5 if i in (0, len(walk) - 1) else 3, 'f-mc')
    f.text(walk[0][0] - 16, walk[0][1] + 17, 'x0', 't-mc')
    f.text(walk[-1][0] + 9, walk[-1][1] + 15, 'X_T', 't-mc')
    f.text(box[0], 290, 'the walk stops on the Dirichlet boundary, where u = g is known', 't-sm')

    # the value sequence
    axes(f, 430, 46, 880, 270)
    f.text(430, 290, 'k = 0', 't-muted')
    f.text(862, 290, 'T', 't-muted')
    f.text(404, 52, 'u', 't-muted', anchor='end')
    f.line(430, 170, 880, 170, 's-det', 1.3, dash='6 4')
    f.text(880, 163, 'u(x0) - the answer', 't-det', anchor='end')
    # Each step's reachable range, centred on the value it starts from: the
    # spread is real, the centre never moves. That is the martingale.
    seq = [(430, 170), (518, 140), (606, 123), (694, 96), (782, 112), (870, 112)]
    for k in range(1, 5):
        x, prev_y = seq[k][0], seq[k - 1][1]
        half = min(52.0, prev_y - 56.0, 262.0 - prev_y)
        f.line(x, prev_y - half, x, prev_y + half, 's-rule', 1.0)
        f.circle(x, prev_y, 2.4, 'f-mc', opacity=0.45)
    f.poly(seq, 's-mc', 2.0)
    f.circle(430, 170, 4, 'f-mc')
    f.circle(870, 112, 4.5, 'f-mc')
    f.text(856, 100, 'g(X_T)', 't-mc', anchor='end')
    f.text(470, 238, 'grey bars: where the next step could land, centred on', 't-muted')
    f.text(470, 254, 'the value it starts from - spread, but no drift', 't-muted')
    return f


# --------------------------------------------------------------------------
def sphere_vs_star(theme):
    """Why Neumann walls need Walk on Stars."""
    f = Fig(760, 312, 'Near a wall a sphere step must shrink to the wall distance, while a '
                      'star-shaped step may touch the wall and keep its full radius.', theme)
    f.text(30, 26, 'Walk on Spheres', 't')
    f.line(30, 200, 330, 200, 's-wall', 1.6)
    f.text(30, 222, 'Neumann wall', 't-sm')
    crawl = [(180, 160), (196, 177), (208, 188), (214, 194)]
    for (cx, cy), (nx, ny) in zip(crawl, crawl[1:]):
        f.circle(cx, cy, math.dist((cx, cy), (nx, ny)) * 1.7, 's-rule', 1.0)
    f.poly(crawl, 's-mc', 1.8)
    f.circle(180, 160, 4, 'f-mc')
    f.text(190, 152, 'x', 't-mc')
    f.line(180, 160, 180, 200, 's-det', 1.3, dash='4 3')
    f.lines(['radius <= distance to the wall,', 'so the steps shrink to nothing'], 30, 266)

    f.text(420, 26, 'Walk on Stars', 't')
    f.line(420, 200, 730, 200, 's-wall', 1.6)
    # the star region: the disc about x, clipped by the wall it can see
    cx, cy, r = 575, 160, 82
    # Top half of the disc, closed down onto the wall: the region x can see.
    f.shape([('m', cx - r, cy), ('a', cx, cy, r, 180, 360), ('l', cx + r, 200), ('l', cx - r, 200)],
            'bg-mc', opacity=0.55)
    f.circle(cx, cy, r, 's-mc', 1.5, dash='3 3')
    f.arc(cx, cy, r, 180, 360, 's-mc', 2.0)
    f.line(cx - r, 200, cx + r, 200, 's-mc', 2.0)
    f.line(cx - r, cy, cx - r, 200, 's-mc', 1.2)
    f.line(cx + r, cy, cx + r, 200, 's-mc', 1.2)
    for ex, ey in [(640, 110), (526, 94), (612, 200), (528, 200)]:
        f.line(cx, cy, ex, ey, 's-mc', 1.3, opacity=0.8)
    f.circle(cx, cy, 4, 'f-mc')
    f.text(585, 152, 'x', 't-mc')
    f.text(420, 222, 'Neumann wall', 't-sm')
    f.lines(['the region may touch the wall;', 'a ray stops on it, and reflects'], 420, 266)
    return f


# --------------------------------------------------------------------------
def decomposition(theme):
    """Domain -> tiles -> one tile, with its boundary classified."""
    f = Fig(920, 270, 'A domain with a Dirichlet frame and Neumann obstacles is cut into a '
                      'grid of tiles; each tile boundary is part physical, part artificial '
                      'interface.', theme)

    def scene(x0, y0):
        f.wall([(x0 + 38, y0 + 42), (x0 + 100, y0 + 42), (x0 + 100, y0 + 76), (x0 + 38, y0 + 76)])
        f.wall([(x0 + 130, y0 + 102), (x0 + 164, y0 + 102), (x0 + 164, y0 + 170), (x0 + 130, y0 + 170)])
        f.circle(x0 + 158, y0 + 54, 20, 'bg-ink')
        f.circle(x0 + 158, y0 + 54, 20, 's-wall', 1.3)

    f.text(20, 24, 'global domain', 't')
    f.rect(20, 38, 220, 200, 's-ink', 1.8)
    scene(20, 38)
    f.text(20, 256, 'frame = Dirichlet, obstacles = Neumann', 't-muted')
    f.arrow_between(258, 138, 310, 138, 'cut')

    f.text(330, 24, 'non-overlapping tiles', 't')
    f.rect(330, 38, 220, 200, 's-ink', 1.8)
    f.grid(330, 38, 220, 200, 4, 4, 's-mc', 1.2)
    scene(330, 38)
    f.text(330, 256, 'the cuts become interfaces', 't-mc')
    f.arrow_between(568, 138, 620, 138, 'one tile')

    f.text(640, 24, 'one tile', 't')
    f.rect(665, 58, 160, 160, 's-mc', 2.0)
    f.line(665, 218, 825, 218, 's-ink', 2.6)
    f.circle(800, 88, 26, 'bg-ink')
    f.arc(800, 88, 26, 270, 450, 's-wall', 1.6)
    f.circle(745, 150, 4, 'f-mc')
    f.poly([(745, 150), (710, 120), (690, 60)], 's-mc', 1.2, opacity=0.7)
    f.poly([(745, 150), (780, 130), (824, 150)], 's-mc', 1.2, opacity=0.7)
    f.text(840, 110, 'artificial', 't-mc')
    f.text(840, 126, 'Dirichlet', 't-mc')
    f.text(665, 240, 'solid = Dirichlet, dashed = wall', 't-muted')
    f.text(665, 256, 'walks stop on the interfaces', 't-mc')
    return f


# --------------------------------------------------------------------------
def panels_to_operator(theme):
    """Binning exit points builds the discrete solution operator."""
    f = Fig(920, 330, 'Walks launched from an interior point exit on boundary panels; binning '
                      'the exits builds a matrix whose rows are exit distributions and whose '
                      'columns are harmonic extensions.', theme)
    f.rect(30, 40, 300, 230, 's-ink', 1.5)
    for x in (80, 130, 180, 230, 280):
        f.line(x, 33, x, 47, 's-ink', 1.0)
    f.dots([(x, 40) for x in (55, 105, 155, 205, 255, 305)], 'f-mc', 2.6)
    for x, h in zip((44, 94, 144, 194, 244, 294), (14, 21, 28, 18, 8, 5)):
        f.rect(x, 34 - h, 22, h, 'bg-mc')
    f.text(30, 300, 'boundary split into panels, with collocation points', 't-muted')
    f.text(30, 316, 'bars = share of walks that exited there', 't-muted')
    f.circle(150, 200, 4.5, 'f-mc')
    f.text(158, 214, 'x_i', 't-mc')
    for p in ([(150, 200), (120, 150), (105, 42)], [(150, 200), (175, 146), (155, 42)],
              [(150, 200), (190, 160), (205, 42)], [(150, 200), (130, 140), (155, 42)]):
        f.poly(p, 's-mc', 1.4, opacity=0.75)

    # the matrix, with one row and one column picked out
    f.text(470, 30, 'H', 't')
    f.rect(470, 44, 330, 198, 's-rule', 1.0)
    f.grid(470, 44, 330, 198, 6, 6, 's-rule', 1.0)
    f.rect(470, 110, 330, 33, 'bg-mc')
    f.rect(635, 44, 55, 198, 'bg-det')
    f.rect(635, 110, 55, 33, 'f-mc', opacity=0.28)
    f.text(814, 131, 'row i', 't-mc')
    f.text(662, 262, 'col j', 't-det', anchor='middle')
    f.text(470, 286, 'row i: where walks from x_i exit - sums to 1', 't-mc')
    f.text(470, 302, 'col j: the field from unit data on panel j', 't-det')
    f.text(470, 318, 'one matrix, every possible boundary condition', 't-muted')
    return f


# --------------------------------------------------------------------------
def co_edge(theme):
    """Why the overlapping cover is needed."""
    f = Fig(840, 290, 'An interface edge is a boundary in the non-overlapping tiling, but lies '
                      'in the interior of the co-edge domain formed by the two tiles sharing '
                      'it.', theme)
    f.text(30, 26, 'in the tiling', 't')
    f.rect(30, 50, 110, 160, 's-rule', 1.4)
    f.rect(140, 50, 110, 160, 's-rule', 1.4)
    f.line(140, 50, 140, 210, 's-mc', 3.0)
    f.circle(140, 130, 4.5, 'f-mc')
    f.text(150, 124, 'e', 't-mc')
    f.text(62, 138, 'tile i', 't-muted')
    f.text(196, 138, 'tile j', 't-muted')
    f.lines(['e is on the boundary of both tiles:', 'a point there has already exited'], 30, 240)
    f.text(30, 276, 'no exit distribution', 't-det')

    f.arrow_between(290, 130, 345, 130, 'union')

    f.text(380, 26, 'co-edge domain = tile i + tile j', 't')
    f.rect(380, 50, 220, 160, 'bg-mc', opacity=0.5)
    f.rect(380, 50, 220, 160, 's-mc', 2.4)
    f.line(490, 50, 490, 210, 's-mc', 2.0, dash='4 3')
    f.dots([(435, 50), (545, 50), (435, 210), (545, 210), (380, 130), (600, 130)], 'f-mc', 3)
    f.circle(490, 130, 4.5, 'f-mc')
    f.text(498, 124, 'e', 't-mc')
    for p in ([(490, 130), (450, 100), (435, 52)], [(490, 130), (530, 160), (545, 208)],
              [(490, 130), (440, 140), (382, 130)]):
        f.poly(p, 's-mc', 1.3, opacity=0.75)
    f.lines(['6 bounding', 'segments'], 620, 124)
    f.lines(['e is interior now; walks from it are', 'absorbed on the neighbouring interfaces'], 380, 240)
    f.text(380, 276, 'transition probabilities', 't-mc')
    return f


# --------------------------------------------------------------------------
def chain_to_laplacian(theme):
    """The discrete chain, and why its Laplacian is a finite-difference stencil."""
    f = Fig(880, 250, 'The symmetric one-dimensional absorbing Markov chain and its random-walk '
                      'Laplacian, which is the three-point finite-difference Laplacian.', theme)
    f.text(20, 26, 'absorbing chain on a line', 't')
    states = [(60, 'a_L', True), (150, 't1', False), (240, 't2', False), (330, 't3', False),
              (420, 'a_R', True)]
    for x, name, absorbing in states:
        f.circle(x, 90, 16, 'bg-det' if absorbing else 'f-mc', opacity=0 if not absorbing else None)
        f.circle(x, 90, 16, 's-det' if absorbing else 's-mc', 1.6)
        f.text(x, 95, name, 't-det' if absorbing else 't-mc', anchor='middle')
    for x, _, _ in states[1:4]:
        f.quad(x - 14, 80, x - 44, 58, x - 74, 80, 's-rule', 1.2, arrow=True)
        f.quad(x + 14, 80, x + 44, 58, x + 74, 80, 's-rule', 1.2, arrow=True)
    f.text(240, 44, 'every arrow has probability 1/2', 't-muted', anchor='middle')
    f.text(20, 140, 'absorbing: value known', 't-det')
    f.text(20, 156, 'transient: value unknown', 't-mc')
    f.lines(['u(i) = 1/2 u(i-1) + 1/2 u(i+1): discrete harmonicity,',
             'the same fair-game rule as the continuous walk'], 20, 188)

    f.text(560, 26, 'L = I - P', 't')
    f.rect(560, 46, 240, 120, 's-rule', 1.0)
    f.grid(560, 46, 240, 120, 3, 3, 's-rule', 1.0)
    rows = [('1', '-1/2', '0'), ('-1/2', '1', '-1/2'), ('0', '-1/2', '1')]
    for j, row in enumerate(rows):
        for i, v in enumerate(row):
            cls = 't' if v == '1' else ('t-muted' if v == '0' else 't-mc')
            f.text(600 + 80 * i, 72 + 40 * j, v, cls, anchor='middle')
    f.lines(['the normalized three-point', 'finite-difference Laplacian'], 560, 192)
    return f


# --------------------------------------------------------------------------
def tile_panel_dial(theme):
    """One factorisation of the resolution, three methods."""
    f = Fig(920, 300, 'At fixed resolution, more tiles makes the method grid-like with a large '
                      'sparse system and cheap Monte Carlo, while fewer, larger tiles shift the '
                      'work into Monte Carlo operator estimation.', theme)
    f.text(20, 24, 'fixed effective resolution N = T x B = 8', 't')

    def cell(x, label, tiles, panels, note, solve_frac):
        f.text(x, 60, label, 't-mc')
        f.rect(x, 72, 160, 160, 's-mc', 2.2 if tiles == 1 else 1.6)
        if tiles > 1:
            f.grid(x, 72, 160, 160, tiles, tiles, 's-mc', 0.8 if tiles > 4 else 1.0,
                   opacity=0.65 if tiles > 4 else 0.8)
        if panels > 1:
            step = 160 / tiles / panels
            pts = []
            for ti in range(tiles):
                for tj in range(tiles):
                    for pi in range(panels):
                        for pj in range(panels):
                            pts.append((x + ti * 160 / tiles + step * (pi + 0.5),
                                        72 + tj * 160 / tiles + step * (pj + 0.5)))
            f.dots(pts, 'f-mc', 2.0, opacity=0.5)
        f.text(x, 254, note, 't-muted')
        f.rect(x, 266, 128, 9, 'bg-mc')
        f.rect(x, 266, 128 * solve_frac, 9, 'f-det', opacity=0.75)

    cell(30, 'T = 8, B = 1', 8, 1, 'grid-like, O(N^2) unknowns', 0.88)
    f.text(30, 292, 'mostly global solve', 't-sm')
    cell(250, 'T = 4, B = 2', 4, 2, 'balanced, O(N^2/B) unknowns', 0.5)
    f.text(250, 292, 'split between the stages', 't-sm')
    cell(470, 'T = 1, B = 8', 1, 8, 'operator-like, no system', 0.06)
    f.text(470, 292, 'mostly Monte Carlo', 't-sm')

    f.line(700, 120, 700, 230, 's-rule', 1.2, arrow=True)
    f.lines(['more tiles up,', 'larger local', 'operators down'], 714, 112)
    f.lines(['parallel MC', 'replaces', 'serial solve'], 714, 180, 't-det')
    return f


FIGURES = {
    'fair-game': fair_game,
    'sphere-vs-star': sphere_vs_star,
    'decomposition': decomposition,
    'panels-to-operator': panels_to_operator,
    'co-edge': co_edge,
    'chain-to-laplacian': chain_to_laplacian,
    'tile-panel-dial': tile_panel_dial,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT, help='output directory (default: blog/figures)')
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'],
                    help='auto follows the reader\'s prefers-color-scheme (default); PDF has no '
                         'media queries, so auto writes the light palette there')
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'both'],
                    help='svg for the web, pdf for LaTeX or viewing (default: svg)')
    ap.add_argument('--only', action='append', choices=sorted(FIGURES),
                    help='generate just this figure (repeatable)')
    a = ap.parse_args()
    for name in (a.only or sorted(FIGURES)):
        for p in FIGURES[name](a.theme).save(a.out, name, a.format):
            print(p)


if __name__ == '__main__':
    main()
