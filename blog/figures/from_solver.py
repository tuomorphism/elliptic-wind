#!/usr/bin/env python3
"""Figures drawn from real solver output, for the WoDS explainer.

Inputs (generate them first, from the repo root; about 10 seconds in total):

    cargo build --release -p wods-cli
    target/release/wods viz          -> out/viz.json    (single-domain scenes)
    target/release/wods viz-tiled    -> out/tiled.json  (the decomposed solve)

Then:

    python3 blog/figures/from_solver.py            # everything the inputs allow
    python3 blog/figures/from_solver.py --only convergence

A figure whose input is missing is skipped with a note. Every number a figure
quotes is drawn into it from the run that produced it, so captions should
quote the figure rather than this file.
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

# Diverging ramp for signed error: blue below, ochre above, neutral at zero.
ERR_LIGHT = {'e0': '#1f54c8', 'e1': '#6f88c9', 'e2': '#bcc4d2', 'e3': '#e7ecf3',
             'e4': '#e2cba4', 'e5': '#c08a3e', 'e6': '#9c5f12'}
ERR_DARK = {'e0': '#84a9ff', 'e1': '#6a84c0', 'e2': '#3b4556', 'e3': '#222a36',
            'e4': '#5a4526', 'e5': '#b07f3d', 'e6': '#e0a95f'}

# Speed ramp, diverging about the free stream |U| = 1: blue sheltered, ochre
# accelerated. Same hues as the two-colour convention, so it reads consistently.
SPEED_LIGHT = {'v0': '#1f54c8', 'v1': '#6f88c9', 'v2': '#aab3c2', 'v3': '#d8cdb8',
               'v4': '#c08a3e', 'v5': '#9c5f12'}
SPEED_DARK = {'v0': '#84a9ff', 'v1': '#6a84c0', 'v2': '#4a5466', 'v3': '#6b5632',
              'v4': '#b07f3d', 'v5': '#e0a95f'}
SPEED_EDGES = [0.6, 0.9, 1.0, 1.15, 1.4]


def speed_band(v):
    for i, e in enumerate(SPEED_EDGES):
        if v < e:
            return i
    return len(SPEED_EDGES)


def load(name):
    p = os.path.join(OUT_JSON, name)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def scene(bundle, sid):
    """One scene by id, else the first."""
    scenes = bundle['scenes'] if isinstance(bundle, dict) else bundle
    return next((s for s in scenes if s['id'] == sid), scenes[0])


class LogScale:
    """Maps a positive value to a pixel coordinate on a log axis."""

    def __init__(self, lo, hi, p0, p1):
        self.a, self.b, self.p0, self.p1 = math.log10(lo), math.log10(hi), p0, p1

    def __call__(self, v):
        t = (math.log10(v) - self.a) / (self.b - self.a)
        return self.p0 + t * (self.p1 - self.p0)


# --------------------------------------------------------------------------
def convergence(theme):
    """Monte Carlo error against sample count, for the single-domain walk."""
    v = load('viz.json')
    if not v:
        return None
    W, H = 760, 380
    L, R, T, B = 78, 580, 40, 300
    f = Fig(W, H, 'Absolute error of the single-domain point estimate against the number of '
                  'walks, on scenes with known solutions, beside the one-over-root-N reference '
                  'slope.', theme)

    series = []
    for s in v['scenes']:
        sweeps = s['convergence']['sweeps']
        counts = [p['samples'] for p in sweeps[0]]
        med = []
        for i in range(len(counts)):
            col = sorted(abs(w[i]['abs_error']) for w in sweeps)
            med.append(col[len(col) // 2])
        series.append((s['id'], counts, med))

    xs = LogScale(min(series[0][1]), max(series[0][1]), L, R)
    lo = min(e for _, _, m in series for e in m if e > 0)
    hi = max(e for _, _, m in series for e in m)
    ys = LogScale(lo * 0.7, hi * 1.4, B, T)

    for d in range(math.floor(math.log10(lo * 0.7)), math.ceil(math.log10(hi * 1.4)) + 1):
        y = ys(10.0 ** d)
        if T <= y <= B:
            f.line(L, y, R, y, 's-rule', 1.0, opacity=0.55)
            f.text(L - 10, y + 4, f'1e{d}', 't-sm', anchor='end')
    for c in series[0][1]:
        x = xs(c)
        f.line(x, B, x, B + 5, 's-rule', 1.0)
        f.text(x, B + 20, f'{c // 1024}k' if c >= 1024 else str(c), 't-sm', anchor='middle')
    axes(f, L, T, R, B)
    f.text(L, T - 16, 'absolute error', 't')
    f.text(R, B + 42, 'walks per estimate', 't-sm', anchor='end')

    c0, e0, cN = series[0][1][0], series[0][2][0], series[0][1][-1]
    f.line(xs(c0), ys(e0), xs(cN), ys(e0 * math.sqrt(c0 / cN)), 's-rule', 1.6, dash='6 4')
    f.text(xs(cN) - 6, ys(e0 * math.sqrt(c0 / cN)) - 10, 'slope -1/2', 't-muted', anchor='end')

    cls, dot = ['s-mc', 's-det', 's-ink'], ['f-mc', 'f-det', 'f-ink']
    for i, (name, counts, med) in enumerate(series):
        pts = [(xs(c), ys(e)) for c, e in zip(counts, med) if e > 0]
        f.poly(pts, cls[i % 3], 1.8)
        for x, y in pts:
            f.circle(x, y, 2.6, dot[i % 3])
        f.circle(R + 24, T + 10 + i * 20, 3.4, dot[i % 3])
        f.text(R + 34, T + 14 + i * 20, name, 't-sm')
    f.text(R + 24, T - 6, 'scene', 't-sm')
    f.lines([f'median of {len(v["scenes"][0]["convergence"]["sweeps"])} independent seeds;',
             'this is the rate the global solve is built to escape'], L, B + 60, 't-muted')
    return f


# --------------------------------------------------------------------------
def walk_length(theme):
    """Walk lengths in the whole domain, against the decomposed solve's."""
    v, t = load('viz.json'), load('tiled.json')
    if not v or not t:
        return None
    s = scene(v, 'cylinder')
    tiled = scene(t, 'cylinder')
    steps = sorted(m for m in s['field']['mean_steps'] if m)
    if not steps:
        return None

    W, H = 760, 330
    L, R, T, B = 70, 700, 50, 250
    f = Fig(W, H, 'Walk length per point in the single-domain solve, as a histogram, with the '
                  'decomposed solve mean marked: decomposition shortens the walks.', theme)
    nb = 26
    lo, hi = steps[0], steps[-1]
    counts = [0] * nb
    for x in steps:
        counts[min(nb - 1, int((x - lo) / (hi - lo) * nb))] += 1
    top = max(counts)
    bw = (R - L) / nb
    for i, c in enumerate(counts):
        h = (B - T) * c / top
        f.rect(L + i * bw + 1, B - h, bw - 2, h, 'bg-mc')
    axes(f, L, T, R, B)

    def xpix(x):
        return L + (x - lo) / (hi - lo) * (R - L)

    for x in range(int(lo // 5 * 5), int(hi) + 6, 5):
        if lo <= x <= hi:
            f.line(xpix(x), B, xpix(x), B + 5, 's-rule', 1.0)
            f.text(xpix(x), B + 20, str(x), 't-sm', anchor='middle')
    f.text(R, B + 42, 'mean steps per walk', 't-sm', anchor='end')
    f.text(L, T - 26, f'single-domain Walk on Stars, {s["id"]} scene', 't')
    f.text(L, T - 10, f'{len(steps)} field points', 't-muted')

    med = steps[len(steps) // 2]
    f.line(xpix(med), T, xpix(med), B, 's-mc', 1.6, dash='5 4')
    f.text(xpix(med) + 7, T + 14, f'median {med:.1f}', 't-mc')
    tm = tiled['mean_steps']
    if lo <= tm <= hi:
        f.line(xpix(tm), T, xpix(tm), B, 's-det', 2.0)
        f.text(xpix(tm) + 7, T + 36, f'decomposed {tm:.1f}', 't-det')
        f.text(xpix(tm) + 7, T + 52,
               f'{tiled["tiles"][0]}x{tiled["tiles"][1]} tiles, B = {tiled["panels"]}', 't-det')
    f.lines(['walks inside a co-edge domain stop on the surrounding interfaces,',
             'so they end sooner; the long-range coupling moves into the solve'], L, B + 62, 't-muted')
    return f


# --------------------------------------------------------------------------
def interface_panels(theme):
    """Where the unknowns live, which panels are masked, and the error on each."""
    t = load('tiled.json')
    if not t:
        return None
    s = scene(t, 'cylinder')
    (x0, y0), (x1, y1) = s['min'], s['max']
    W, H = 620, 640
    pad, side = 50, 500
    sc = side / max(x1 - x0, y1 - y0)
    f = Fig(W, H, 'The decomposed cylinder scene: interface panels carrying the unknowns, the '
                  'panels masked by the obstacle, and the error on each solved panel.', theme)

    def px(p):
        return pad + (p[0] - x0) * sc, pad + side - (p[1] - y0) * sc

    f.rect(pad, pad, side, side, 's-ink', 1.6)
    nx, ny = s['tiles']
    f.grid(pad, pad, side, side, nx, ny, 's-rule', 1.0)
    for seg in s['interfaces']:
        (ax, ay), (bx, by) = px(seg[:2]), px(seg[2:])
        f.line(ax, ay, bx, by, 's-mc', 1.6, opacity=0.4)
    for o in s['obstacles']:
        f.wall([px(p) for p in o])

    unknown = [p for p in s['panel'] if p['kind'] == 'unknown']
    emax = max((abs(p['value'] - p['exact']) for p in unknown), default=1.0) or 1.0
    for p in s['panel']:
        x, y = px((p['x'], p['y']))
        if p['kind'] == 'masked':
            r = 2.2
            f.line(x - r, y - r, x + r, y + r, 's-det', 1.3)
            f.line(x - r, y + r, x + r, y - r, 's-det', 1.3)
        elif p['kind'] == 'known':
            f.circle(x, y, 1.6, 'f-muted', opacity=0.7)
        else:
            e = abs(p['value'] - p['exact'])
            f.circle(x, y, 1.6 + 4.2 * (e / emax) ** 0.7, 'f-mc', opacity=0.85)

    f.text(pad, 30, f'{s["unknowns"]} unknown panels on {nx}x{ny} tiles, B = {s["panels"]}', 't')
    y = pad + side + 28
    f.circle(pad + 4, y - 4, 3.2, 'f-mc')
    f.text(pad + 14, y, 'interface panel (unknown)', 't-sm')
    f.circle(pad + 190, y - 4, 1.6, 'f-muted')
    f.text(pad + 200, y, 'box panel (prescribed)', 't-sm')
    f.line(pad + 356, y - 6, pad + 362, y - 1, 's-det', 1.3)
    f.line(pad + 356, y - 1, pad + 362, y - 6, 's-det', 1.3)
    f.text(pad + 370, y, 'masked by the wall', 't-sm')
    f.text(pad, y + 20, f'dot size = |error| against the exact potential, up to {emax:.1e}; '
                        f'panel rmse {s["rmse"]:.1e}', 't-muted')
    f.text(pad, y + 38, f'{s["samples_per_panel"]} walks per panel, local epsilon '
                        f'{s["local_epsilon"]:.1e}, solve {s["solve_seconds"]:.2f}s', 't-muted')
    return f


# --------------------------------------------------------------------------
def field_error(theme):
    """The tabulated interior field's signed error on the N x N grid."""
    t = load('tiled.json')
    if not t:
        return None
    s = scene(t, 'cylinder')
    (x0, y0), (x1, y1) = s['min'], s['max']
    n = s['field']['n']
    est, exact = s['field']['estimate'], s['field']['exact']
    errs = [e - x for e, x in zip(est, exact) if e is not None and x is not None]
    if not errs:
        return None
    lim = max(abs(min(errs)), abs(max(errs)))

    W = 620
    pad, side = 50, 500
    H = pad + side + 120
    f = Fig(W, H, 'Signed error of the tabulated interior field against the exact potential, on '
                  'the N by N collocation grid.', theme)
    f.add_palette(ERR_LIGHT, ERR_DARK)
    cell = side / n
    for k, (e, x) in enumerate(zip(est, exact)):
        if e is None or x is None:
            continue
        i, j = k % n, k // n
        band = min(6, max(0, int((e - x + lim) / (2 * lim) * 7)))
        f.rect(pad + i * cell, pad + side - (j + 1) * cell, cell + 0.4, cell + 0.4, f'e{band}')
    f.rect(pad, pad, side, side, 's-ink', 1.4)
    sc = side / max(x1 - x0, y1 - y0)
    for o in s['obstacles']:
        f.wall([(pad + (p[0] - x0) * sc, pad + side - (p[1] - y0) * sc) for p in o], fill=False)
    f.grid(pad, pad, side, side, s['tiles'][0], s['tiles'][1], 's-rule', 1.0, opacity=0.5)

    f.text(pad, 30, f'N = T x B = {s["tiles"][0]} x {s["panels"]} = {n}, '
                    f'{len(errs)} unmasked points, rmse {s["rmse"]:.1e}', 't')
    y = pad + side + 30
    for i in range(7):
        f.rect(pad + i * 26, y - 9, 26, 9, f'e{i}')
    f.text(pad, y + 16, f'-{lim:.1e}', 't-sm')
    f.text(pad + 182, y + 16, f'+{lim:.1e}', 't-sm', anchor='end')
    f.text(pad + 196, y, 'signed error against the exact potential', 't-sm')
    f.lines(['faint grid = tile interfaces. The error is largest where the wall cuts the',
             "panels: masking there is the paper's own caveat (its Appendix E)."], pad, y + 44, 't-muted')
    return f


# --------------------------------------------------------------------------
def _trace(cells, n, h, mn, start, step, max_len):
    """RK2 streamline through the velocity grid, by bilinear sampling."""
    def sample(p):
        gx, gy = (p[0] - mn[0]) / h - 0.5, (p[1] - mn[1]) / h - 0.5
        i, j = int(math.floor(gx)), int(math.floor(gy))
        fx, fy = gx - i, gy - j
        acc, wsum = [0.0, 0.0], 0.0
        for (di, dj, w) in ((0, 0, (1 - fx) * (1 - fy)), (1, 0, fx * (1 - fy)),
                            (0, 1, (1 - fx) * fy), (1, 1, fx * fy)):
            a, b = i + di, j + dj
            if 0 <= a < n and 0 <= b < n and w > 0:
                c = cells[b * n + a]
                if c:
                    acc[0] += w * c[1]
                    acc[1] += w * c[2]
                    wsum += w
        # Need most of the stencil, else we are inside or against the wall.
        return (acc[0] / wsum, acc[1] / wsum) if wsum > 0.6 else None

    pts, p = [start], start
    for _ in range(max_len):
        v = sample(p)
        if v is None:
            break
        sp = math.hypot(*v)
        if sp < 1e-9:
            break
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


def wind_field(theme):
    """Speed and streamlines for every `wods wind` scene that has been run."""
    scenes = [w for w in (load('wind-circle.json'), load('wind-square.json')) if w]
    if not scenes:
        return None
    pad, side, gap = 46, 420, 34
    W = pad * 2 + side * len(scenes) + gap * (len(scenes) - 1)
    H = pad + side + 168
    f = Fig(W, H, 'Speed and streamlines of the solved potential flow past each obstacle, from '
                  'central differences on the tabulated collocation grid.', theme)
    f.add_palette(SPEED_LIGHT, SPEED_DARK)

    for k, w in enumerate(scenes):
        n, h = w['n'], w['h']
        mn, mx = w['min'], w['max']
        cells = w['field']
        x0 = pad + k * (side + gap)
        sc = side / (mx[0] - mn[0])
        cell = side / n

        def px(p, x0=x0, mn=mn, sc=sc):
            return x0 + (p[0] - mn[0]) * sc, pad + side - (p[1] - mn[1]) * sc

        # One rect per run of same-band cells in a row: at N = 128 that is the
        # difference between a 2 MB file and a readable one.
        for j in range(n):
            i = 0
            while i < n:
                c = cells[j * n + i]
                if not c:
                    i += 1
                    continue
                b = speed_band(math.hypot(c[1], c[2]))
                run = i + 1
                while run < n:
                    nxt = cells[j * n + run]
                    if not nxt or speed_band(math.hypot(nxt[1], nxt[2])) != b:
                        break
                    run += 1
                f.rect(x0 + i * cell, pad + side - (j + 1) * cell,
                       (run - i) * cell + 0.4, cell + 0.4, f'v{b}')
                i = run

        # Streamlines seeded up the inflow edge, inset from the box so the
        # difference stencil at the seed is still central.
        span = (mx[1] - mn[1]) - 6 * h
        for m in range(26):
            y = mn[1] + 3 * h + (m + 0.5) * span / 26
            line = _trace(cells, n, h, mn, (mn[0] + 1.5 * h, y), 0.6 * h, 2400)
            if len(line) > 3:
                f.poly([px(p) for p in line], 's-ink', 0.9, opacity=0.5)

        for o in w['obstacles']:
            f.wall([px(p) for p in o])
        f.rect(x0, pad, side, side, 's-ink', 1.4)
        f.grid(x0, pad, side, side, w['tiles'][0], w['tiles'][1], 's-rule', 0.7, opacity=0.4)
        # Peak over cells with a full central stencil. The wall-adjacent row
        # differences one-sidedly across the masked cells and reports speeds
        # far above anything in the flow.
        def central(i, j):
            return (cells[j * n + i] and
                    all(0 <= x < n and 0 <= y < n and cells[y * n + x]
                        for x, y in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1))))

        peak = max((math.hypot(cells[j * n + i][1], cells[j * n + i][2])
                    for j in range(n) for i in range(n) if central(i, j)), default=0.0)
        f.text(x0, pad - 26, f'{w["obstacle"]}, T x B = {w["tiles"][0]} x {w["panels"]} (N = {n}), '
                             f'{w["samples_per_panel"]} walks/panel', 't')
        f.text(x0, pad - 10, f'peak speed {peak:.2f} away from the wall', 't-sm')
        if k == 0:
            f.line(x0 - 30, pad + side / 2, x0 - 8, pad + side / 2, 's-ink', 1.6, arrow=True)

    y = pad + side + 32
    labels = ['< 0.6', '0.6-0.9', '0.9-1.0', '1.0-1.15', '1.15-1.4', '> 1.4']
    for i, lab in enumerate(labels):
        f.rect(pad + i * 95, y - 9, 22, 9, f'v{i}')
        f.text(pad + i * 95 + 27, y, lab, 't-sm')
    f.lines(['speed, free stream = 1; faint grid = tile interfaces; thin lines are streamlines',
             'of the differenced field. Potential flow has no wake, so both fields are symmetric',
             'front to back. The peak speeds differ because potential flow is singular at a convex',
             'corner: the square\'s maximum sits in the cells at its corners, the circle has none.'],
            pad, y + 22, 't-muted', 18)
    return f


FIGURES = {
    'convergence': convergence,
    'wind-field': wind_field,
    'walk-length': walk_length,
    'interface-panels': interface_panels,
    'field-error': field_error,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', default=DEFAULT_OUT, help='output directory (default: blog/figures)')
    ap.add_argument('--theme', default='auto', choices=['auto', 'light', 'dark'],
                    help='PDF has no media queries, so auto writes the light palette there')
    ap.add_argument('--format', default='svg', choices=['svg', 'pdf', 'both'],
                    help='svg for the web, pdf for LaTeX or viewing (default: svg)')
    ap.add_argument('--only', action='append', choices=sorted(FIGURES))
    a = ap.parse_args()
    for name in (a.only or sorted(FIGURES)):
        fig = FIGURES[name](a.theme)
        if fig is None:
            print(f'skipped {name}: missing input in out/ (see the module docstring)', file=sys.stderr)
            continue
        for p in fig.save(a.out, name, a.format):
            print(p)


if __name__ == '__main__':
    main()
