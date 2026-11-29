#!/usr/bin/env python3
"""Figures drawn from real solver output, for the WoDS explainer.

Inputs (generate them first, from the repo root):

    cargo build --release -p wods-cli
    target/release/wods viz                       -> out/viz.json
    target/release/wods viz-tiled                 -> out/tiled.json
    target/release/wods urban data/export_Building --window 570,250,710,370 \\
        --margin 40 --tile 20 --spacing 1 --samples 128 \\
        --out out/helsinki-block.json --grid 1 --pairs 512
    target/release/wods streamlines out/helsinki-block.json \\
        --out out/streamlines-block.json --seed-spacing 3 --lattice 15 --step 0.25

Then:

    python3 blog/figures/from_solver.py            # everything the inputs allow
    python3 blog/figures/from_solver.py --only convergence

Figures whose inputs are missing are skipped with a note, so the first two
exports alone already produce three of the four.

Caveat worth carrying into any caption: the urban scenes are affected by the
open wall-flux visibility finding (F1 in docs/status.md, walkthrough part 2),
so the Helsinki field carries an unmeasured bias near thin, elongated
buildings. The convergence, walk-length and interface figures come from the
cylinder and Poisson scenes, which have manufactured references.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from svgkit import Fig, axes  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_JSON = os.path.join(ROOT, 'out')
DEFAULT_OUT = os.path.join(ROOT, 'blog', 'figures')

# Speed bands for the urban figure, diverging about the free-stream |U| = 1 m/s:
# below it the street is sheltered, above it the flow is channelled.
SPEED_LIGHT = {'sp0': '#1f54c8', 'sp1': '#6f88c9', 'sp2': '#9aa2ab', 'sp3': '#c08a3e', 'sp4': '#9c5f12'}
SPEED_DARK = {'sp0': '#84a9ff', 'sp1': '#8fa3d6', 'sp2': '#98a2b3', 'sp3': '#d59b55', 'sp4': '#e0a95f'}
SPEED_RULES = '\n'.join(f'.sp{i}{{stroke:var(--sp{i});fill:none}}.fsp{i}{{fill:var(--sp{i});stroke:none}}'
                        for i in range(5))
SPEED_EDGES = [0.5, 0.85, 1.15, 1.6]  # m/s band boundaries


def load(name):
    p = os.path.join(OUT_JSON, name)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def band(speed):
    for i, e in enumerate(SPEED_EDGES):
        if speed < e:
            return i
    return len(SPEED_EDGES)


class LogScale:
    """Maps a positive value to a pixel coordinate on a log axis."""

    def __init__(self, lo, hi, p0, p1):
        self.a, self.b, self.p0, self.p1 = math.log10(lo), math.log10(hi), p0, p1

    def __call__(self, v):
        t = (math.log10(v) - self.a) / (self.b - self.a)
        return self.p0 + t * (self.p1 - self.p0)


# --------------------------------------------------------------------------
def convergence(theme):
    """Monte Carlo error against sample count, one line per scene."""
    v = load('viz.json')
    if not v:
        return None
    W, H = 760, 380
    L, R, T, B = 78, 580, 40, 300
    f = Fig(W, H, 'Absolute error of the point estimate against the number of walks, on three '
                  'scenes with known solutions, beside the one-over-root-N reference slope.', theme)

    series = []
    for scene in v['scenes']:
        sweeps = scene['convergence']['sweeps']
        counts = [p['samples'] for p in sweeps[0]]
        med = []
        for i in range(len(counts)):
            col = sorted(abs(s[i]['abs_error']) for s in sweeps)
            med.append(col[len(col) // 2])
        series.append((scene['id'], counts, med))

    xs = LogScale(min(series[0][1]), max(series[0][1]), L, R)
    lo = min(e for _, _, m in series for e in m if e > 0)
    hi = max(e for _, _, m in series for e in m)
    ys = LogScale(lo * 0.7, hi * 1.4, B, T)

    # decade gridlines and ticks
    d0, d1 = math.floor(math.log10(lo * 0.7)), math.ceil(math.log10(hi * 1.4))
    for d in range(d0, d1 + 1):
        y = ys(10.0 ** d)
        if T <= y <= B:
            f.line(L, y, R, y, 's-rule', 1.0, opacity=0.55)
            f.text(L - 10, y + 4, f'1e{d}', 't-sm', anchor='end')
    for c in series[0][1]:
        x = xs(c)
        lab = f'{c // 1024}k' if c >= 1024 else str(c)
        f.line(x, B, x, B + 5, 's-rule', 1.0)
        f.text(x, B + 20, lab, 't-sm', anchor='middle')
    axes(f, L, T, R, B)
    f.text(L, T - 16, 'absolute error', 't')
    f.text(R, B + 42, 'walks per estimate', 't-sm', anchor='end')

    # the 1/sqrt(N) reference, anchored on the first scene's first point
    c0, e0 = series[0][1][0], series[0][2][0]
    cN = series[0][1][-1]
    f.line(xs(c0), ys(e0), xs(cN), ys(e0 * math.sqrt(c0 / cN)), 's-rule', 1.6, dash='6 4')
    f.text(xs(cN) - 6, ys(e0 * math.sqrt(c0 / cN)) - 10, 'slope -1/2', 't-muted', anchor='end')

    cls = ['s-mc', 's-det', 's-ink']
    dot = ['f-mc', 'f-det', 'f-ink']
    for i, (name, counts, med) in enumerate(series):
        pts = [(xs(c), ys(e)) for c, e in zip(counts, med) if e > 0]
        f.poly(pts, cls[i % 3], 1.8)
        for x, y in pts:
            f.circle(x, y, 2.6, dot[i % 3])
        f.circle(R + 24, T + 10 + i * 20, 3.4, dot[i % 3])
        f.text(R + 34, T + 14 + i * 20, name, 't-sm')
    f.text(R + 24, T - 6, 'scene', 't-sm')
    f.lines([f'median of {len(v["scenes"][0]["convergence"]["sweeps"])} independent seeds;',
             'error against the manufactured solution'], L, B + 60, 't-muted')
    return f


# --------------------------------------------------------------------------
def walk_length(theme):
    """Walk lengths in the whole domain, against the tiled solve's."""
    v, t = load('viz.json'), load('tiled.json')
    if not v or not t:
        return None
    scene = next((s for s in v['scenes'] if s['id'] == 'cylinder'), v['scenes'][0])
    tiled = next((s for s in t if s['id'] == scene['id']), t[0])
    steps = sorted(m for m in scene['field']['mean_steps'] if m)
    if not steps:
        return None

    W, H = 760, 330
    L, R, T, B = 70, 700, 50, 250
    f = Fig(W, H, 'Walk length per point in the single-domain solve, as a histogram, with the '
                  'tiled solve mean marked: decomposition shortens the walks.', theme)
    nb = 26
    lo, hi = steps[0], steps[-1]
    counts = [0] * nb
    for s in steps:
        counts[min(nb - 1, int((s - lo) / (hi - lo) * nb))] += 1
    top = max(counts)
    bw = (R - L) / nb
    for i, c in enumerate(counts):
        h = (B - T) * c / top
        f.rect(L + i * bw + 1, B - h, bw - 2, h, 'bg-mc')
    axes(f, L, T, R, B)

    def xpix(s):
        return L + (s - lo) / (hi - lo) * (R - L)

    for s in range(int(lo // 5 * 5), int(hi) + 6, 5):
        if lo <= s <= hi:
            f.line(xpix(s), B, xpix(s), B + 5, 's-rule', 1.0)
            f.text(xpix(s), B + 20, str(s), 't-sm', anchor='middle')
    f.text(R, B + 42, 'mean steps per walk', 't-sm', anchor='end')
    f.text(L, T - 26, f'single-domain Walk on Stars, {scene["id"]} scene', 't')
    f.text(L, T - 10, f'{len(steps)} field points', 't-muted')

    med = steps[len(steps) // 2]
    f.line(xpix(med), T, xpix(med), B, 's-mc', 1.6, dash='5 4')
    f.text(xpix(med) + 7, T + 14, f'median {med:.1f}', 't-mc')
    tm = tiled['mean_steps']
    if lo <= tm <= hi:
        f.line(xpix(tm), T, xpix(tm), B, 's-det', 2.0)
        f.text(xpix(tm) + 7, T + 36, f'tiled solve {tm:.1f}', 't-det')
        f.text(xpix(tm) + 7, T + 52, f'{tiled["tiles"][0]}x{tiled["tiles"][1]} tiles', 't-det')
    f.lines(['walks inside a tile stop on its interfaces, so they end sooner;',
             'the global coupling moves into the interface solve instead'], L, B + 62, 't-muted')
    return f


# --------------------------------------------------------------------------
def interface_nodes(theme):
    """Where the unknowns live, and how certain each one is."""
    t = load('tiled.json')
    if not t:
        return None
    s = next((x for x in t if x['id'] == 'cylinder'), t[0])
    (x0, y0), (x1, y1) = s['min'], s['max']
    W, H = 620, 560
    pad, side = 50, 500
    sc = side / max(x1 - x0, y1 - y0)
    f = Fig(W, H, 'The tiled cylinder scene: tile interfaces carrying the unknown nodes, each '
                  'drawn at the size of its standard error.', theme)

    def px(p):
        return pad + (p[0] - x0) * sc, pad + side - (p[1] - y0) * sc

    f.rect(pad, pad, side, side, 's-ink', 1.6)
    nx, ny = s['tiles']
    f.grid(pad, pad, side, side, nx, ny, 's-rule', 1.0)
    for o in s['obstacles']:
        f.wall([px(p) for p in o])
    for a, b, c, d in s['spans']:
        (ax, ay), (bx, by) = px((a, b)), px((c, d))
        f.line(ax, ay, bx, by, 's-mc', 2.0, opacity=0.5)
    ses = [n['std_error'] for n in s['nodes']]
    smax = max(ses)
    for n in s['nodes']:
        x, y = px((n['x'], n['y']))
        r = 1.6 + 4.4 * (n['std_error'] / smax) ** 0.7
        f.circle(x, y, r, 'f-det' if n['vertex'] else 'f-mc', opacity=0.85)
    f.text(pad, 30, f'{len(s["nodes"])} interface nodes on {len(s["spans"])} spans, '
                    f'{nx}x{ny} tiles', 't')
    y = pad + side + 28
    f.circle(pad + 4, y - 4, 3.0, 'f-mc')
    f.text(pad + 14, y, 'node on a span', 't-sm')
    f.circle(pad + 150, y - 4, 3.0, 'f-det')
    f.text(pad + 160, y, 'grid vertex (own co-vertex domain)', 't-sm')
    f.text(pad, y + 20, f'dot size = standard error, {min(ses):.4f} to {smax:.4f} '
                        f'({s["replicates"]} replicates, {s["walks_per_node"]} walks per node)', 't-muted')
    f.text(pad, y + 38, f'solve {s["solve_seconds"]:.1f}s, field {s["field_seconds"]:.1f}s', 't-muted')
    return f


# --------------------------------------------------------------------------
def urban_streamlines(theme):
    """Buildings, and streamlines banded by speed about the free stream."""
    h, sl = load('helsinki-block.json'), load('streamlines-block.json')
    if not h or not sl:
        return None
    (x0, y0), (x1, y1) = h['min'], h['max']
    grid, gx, gy = h['grid'], h['gx'], h['gy']
    field = h['field']

    def speed_at(p):
        i = int((p[0] - x0) / grid)
        j = int((p[1] - y0) / grid)
        if not (0 <= i < gx and 0 <= j < gy):
            return None
        c = field[j * gx + i]
        return math.hypot(c[0], c[1]) if c else None

    W = 880
    pad = 44
    sc = (W - 2 * pad) / (x1 - x0)
    H = int(2 * pad + (y1 - y0) * sc) + 76
    f = Fig(W, H, 'Streamlines of the solved potential flow past three Helsinki building '
                  'footprints, banded by local speed relative to the free stream.', theme)
    f.add_css(SPEED_LIGHT, SPEED_DARK, SPEED_RULES)

    def px(p):
        return pad + (p[0] - x0) * sc, pad + (y1 - y0) * sc - (p[1] - y0) * sc

    f.rect(pad, pad, (x1 - x0) * sc, (y1 - y0) * sc, 's-rule', 1.2)
    # streamlines first, buildings over them
    for line in sl['lattice']:
        pts = line['points'][::4]
        if len(pts) < 2:
            continue
        run, run_band = [px(pts[0])], band(speed_at(pts[0]) or 1.0)
        for p in pts[1:]:
            b = band(speed_at(p) or 1.0)
            run.append(px(p))
            if b != run_band:
                f.poly(run, f'sp{run_band}', 1.25, opacity=0.9)
                run, run_band = [run[-1]], b
        if len(run) > 1:
            f.poly(run, f'sp{run_band}', 1.25, opacity=0.9)
    for o in h['obstacles']:
        f.wall([px(p) for p in o])

    # wind arrow and the band legend
    wx, wy = h['wind']
    f.line(pad, pad - 18, pad + 46, pad - 18, 's-ink', 1.6, arrow=True)
    f.text(pad + 54, pad - 14, f'wind {math.hypot(wx, wy):.0f} m/s', 't-sm')
    base = pad + (y1 - y0) * sc + 30
    labels = ['< 0.5', '0.5-0.85', '0.85-1.15', '1.15-1.6', '> 1.6']
    for i, lab in enumerate(labels):
        f.rect(pad + i * 120, base - 8, 26, 8, f'fsp{i}')
        f.text(pad + i * 120 + 32, base, lab, 't-sm')
    f.text(pad, base + 20, 'speed in m/s; the free stream is 1 m/s, so blue is sheltered '
                           'and ochre is channelled', 't-muted')
    f.text(pad, base + 38, f'{h["tiles"][0]}x{h["tiles"][1]} tiles of {h["tile"]:g} m, '
                           f'{h["walks_per_node"]} walks per node, {h["model"]} model; '
                           f'solve {h["report"]["solve_seconds"]:.1f}s', 't-muted')
    return f


FIGURES = {
    'convergence': convergence,
    'walk-length': walk_length,
    'interface-nodes': interface_nodes,
    'urban-streamlines': urban_streamlines,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT, help='output directory (default: blog/figures)')
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'])
    ap.add_argument('--only', action='append', choices=sorted(FIGURES))
    a = ap.parse_args()
    for name in (a.only or sorted(FIGURES)):
        fig = FIGURES[name](a.theme)
        if fig is None:
            print(f'skipped {name}: missing input in out/ (see the module docstring)',
                  file=sys.stderr)
            continue
        print(fig.save(a.out, name))


if __name__ == '__main__':
    main()
