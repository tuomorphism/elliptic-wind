#!/usr/bin/env python3
"""Build the Helsinki Wind Field page from `wods urban --out` + `wods streamlines`.

Typical run (from the repo root), for the three-building scene:
    target/release/wods urban data/export_Building --window 570,250,710,370 --margin 40 \\
        --tile 20 --spacing 1 --samples 128 --out out/helsinki-block.json --grid 1 --pairs 512
    target/release/wods streamlines out/helsinki-block.json --out out/streamlines-block.json \\
        --seed-spacing 3 --lattice 15 --step 0.25
    python3 viz/build_helsinki.py --window 570,250,710,370

The comparison table also lists district runs when their files exist
(out/helsinki-direct.json + out/streamlines-direct.json from `urban --direct`,
out/helsinki-mirror.json + out/streamlines-mirror.json from the default model).
Output: out/pages/helsinki-wind.html. Streamlines are simplified (RDP, 0.25 m)
to keep the page well under the 16 MB artifact limit.
"""
import argparse, json, math, os, statistics as st
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'out')


def rdp(pts, tol):
    """Iterative Ramer-Douglas-Peucker; keeps endpoints, rounds to 0.1 m."""
    if len(pts) < 3:
        return pts
    keep = [False] * len(pts)
    keep[0] = keep[-1] = True
    stack = [(0, len(pts) - 1)]
    while stack:
        i, j = stack.pop()
        (ax, ay), (bx, by) = pts[i], pts[j]
        dx, dy = bx - ax, by - ay
        L = math.hypot(dx, dy) or 1e-12
        best, k = -1.0, -1
        for m in range(i + 1, j):
            d = abs((pts[m][0] - ax) * dy - (pts[m][1] - ay) * dx) / L
            if d > best:
                best, k = d, m
        if best > tol:
            keep[k] = True
            stack += [(i, k), (k, j)]
    return [[round(p[0], 1), round(p[1], 1)] for p, kp in zip(pts, keep) if kp]


def wall_dist_fn(obstacles):
    """Distance to the nearest wall; exact below 10 m, else >= 10."""
    B = 10.0
    grid = defaultdict(list)
    segs = [(o[k], o[(k + 1) % len(o)]) for o in obstacles for k in range(len(o))]
    for si, (a, b) in enumerate(segs):
        for gx in range(int(min(a[0], b[0]) // B) - 1, int(max(a[0], b[0]) // B) + 2):
            for gy in range(int(min(a[1], b[1]) // B) - 1, int(max(a[1], b[1]) // B) + 2):
                grid[(gx, gy)].append(si)

    def dist(p):
        best = 99.0
        for si in grid.get((int(p[0] // B), int(p[1] // B)), ()):
            (ax, ay), (bx, by) = segs[si]
            dx, dy = bx - ax, by - ay
            t = max(0.0, min(1.0, ((p[0] - ax) * dx + (p[1] - ay) * dy) / (dx * dx + dy * dy)))
            best = min(best, math.hypot(p[0] - ax - t * dx, p[1] - ay - t * dy))
        return best
    return dist


def stats(run, sl):
    """Velocity sigma far from / near walls plus the streamline checks."""
    dist = wall_dist_fn(run['obstacles'])
    g, gx, mn = run['grid'], run['gx'], run['min']
    far, band = [], []
    for i, c in enumerate(run['field']):
        if not c:
            continue
        d = dist((mn[0] + (i % gx + .5) * g, mn[1] + (i // gx + .5) * g))
        (far if d >= 5 else band if d >= 2 else []).append(c[2])
    ch = sl['checks']
    return {'se_far': st.median(far), 'se_band': st.median(band), 'n_band': len(band),
            'wall_normal': ch['wall_normal_solver_median'], 'free': ch['wall_normal_free_median'],
            'div': ch['div_median'], 'blocked': ch['upwind_stops']['blocked'], 'upwind': sum(ch['upwind_stops'].values()),
            'grid': g, 'cells': sum(1 for c in run['field'] if c)}


def wall_bins(run):
    """Wall-normal fraction by distance from mid-wall points (corners excluded)."""
    segs = [(o[k], o[(k + 1) % len(o)]) for o in run['obstacles'] for k in range(len(o))]

    def nearest(p):
        best = (1e9, None)
        for a, b in segs:
            dx, dy = b[0] - a[0], b[1] - a[1]
            t = max(0, min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy)))
            dd = math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)
            if dd < best[0]:
                best = (dd, (a, b, t))
        return best
    bins = {}
    g, gx, mn, w = run['grid'], run['gx'], run['min'], run['wind']
    for i, c in enumerate(run['field']):
        if not c:
            continue
        p = (mn[0] + (i % gx + .5) * g, mn[1] + (i // gx + .5) * g)
        dd, (a, b, t) = nearest(p)
        if dd >= 10 or not (0.05 < t < 0.95):
            continue
        L = math.dist(a, b)
        n = ((b[1] - a[1]) / L, -(b[0] - a[0]) / L)
        sp = math.hypot(c[0], c[1])
        k = 0 if dd < 2 else 1 if dd < 3 else 2 if dd < 5 else 3
        bins.setdefault(k, []).append((abs(c[0] * n[0] + c[1] * n[1]) / sp, c[2], abs(w[0] * n[0] + w[1] * n[1])))
    return [{'band': ['1–2 m', '2–3 m', '3–5 m', '5–10 m'][k], 'n': len(v), 'frac': st.median(x[0] for x in v),
             'free': st.median(x[2] for x in v), 'se': st.median(x[1] for x in v)} for k, v in sorted(bins.items())]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--field', default=os.path.join(OUT, 'helsinki-block.json'))
    ap.add_argument('--streamlines', default=os.path.join(OUT, 'streamlines-block.json'))
    ap.add_argument('--window', required=True, help='x0,y0,x1,y1 used for `wods urban --window` (shown in the footer)')
    ap.add_argument('--out', default=os.path.join(OUT, 'pages', 'helsinki-wind.html'))
    a = ap.parse_args()

    main_run = json.load(open(a.field))
    lines = json.load(open(a.streamlines))
    for group in ('upwind', 'lattice'):
        for l in lines[group]:
            l['points'] = rdp(l['points'], 0.25)

    cmp = []
    for label, f, s in [('District, direct φ', 'helsinki-direct.json', 'streamlines-direct.json'),
                        ('District, ψ + mirror balls', 'helsinki-mirror.json', 'streamlines-mirror.json')]:
        if os.path.exists(os.path.join(OUT, f)) and os.path.exists(os.path.join(OUT, s)):
            cmp.append(dict(label=label, **stats(json.load(open(os.path.join(OUT, f))), json.load(open(os.path.join(OUT, s))))))
    cmp.append(dict(label='This scene', **stats(main_run, json.load(open(a.streamlines)))))

    bundle = {k: v for k, v in main_run.items() if k not in ('field', 'report', 'nodes', 'walks_per_node', 'model')}
    bundle['models'] = {'disturbance': {k: main_run[k] for k in ('field', 'report', 'nodes', 'walks_per_node')}}
    bundle['streamlines'] = lines
    bundle['window'] = [float(v) for v in a.window.split(',')]
    bundle['comparison'] = cmp
    bundle['wall_bins'] = wall_bins(main_run)

    page = open(os.path.join(ROOT, 'viz', 'helsinki.template.html')).read()
    page = page.replace('/*__DATA__*/', 'const HELSINKI=' + json.dumps(bundle, separators=(',', ':')) + ';')
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    open(a.out, 'w').write(page)
    print('wrote', a.out, len(page) // 1024, 'KB')


if __name__ == '__main__':
    main()
