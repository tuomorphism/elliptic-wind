#!/usr/bin/env python3
"""Build the Walk Explorer page (estimator explorer + tiled solve section).

Inputs (from the repo root):
    cargo run --release -p wods-cli -- viz        -> out/viz.json
    cargo run --release -p wods-cli -- viz-tiled  -> out/tiled.json
Output: out/pages/walk-explorer.html (single self-contained file).
"""
import json, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'out')


def r(v, d=5):
    return None if v is None else float(f"{v:.{d}g}")


def compact_viz(b):
    for s in b['scenes']:
        f = s['field']
        for k in ['estimate', 'exact', 'std_error', 'mean_steps']:
            f[k] = [r(v) for v in f[k]]
        for t in s['traces']:
            t['steps'] = [[r(st['x'][0], 6), r(st['x'][1], 6), r(st['r'], 4), 1 if st['on_neumann'] else 0] for st in t['steps']]
            t['exit'] = [r(v, 6) for v in t['exit']]
            t['value'] = r(t['value'], 6)
        for sw in s['convergence']['sweeps']:
            for p in sw:
                p['abs_error'] = r(p['abs_error'], 4)
                p['std_error'] = r(p['std_error'], 4)
    return b


def compact_tiled(scenes):
    for s in scenes:
        f = s['field']
        for k in ['estimate', 'exact', 'std_error']:
            f[k] = [r(v) for v in f[k]]
        for n in s['nodes']:
            for k in ['x', 'y', 'value', 'std_error', 'exact']:
                n[k] = r(n[k], 7)
            n['walks'] = [[[round(p[0], 4), round(p[1], 4)] for p in w] for w in n['walks']]
    return scenes


def main():
    viz = compact_viz(json.load(open(os.path.join(OUT, 'viz.json'))))
    tiled = compact_tiled(json.load(open(os.path.join(OUT, 'tiled.json'))))
    page = open(os.path.join(ROOT, 'viz', 'explorer.template.html')).read()
    page = page.replace('/*__DATA__*/', 'const DATA=' + json.dumps(viz, separators=(',', ':')) + ';')
    page = page.replace('/*__TILED__*/', 'const TILED=' + json.dumps(tiled, separators=(',', ':')) + ';')
    os.makedirs(os.path.join(OUT, 'pages'), exist_ok=True)
    dest = sys.argv[1] if len(sys.argv) > 1 else os.path.join(OUT, 'pages', 'walk-explorer.html')
    open(dest, 'w').write(page)
    print('wrote', dest, len(page) // 1024, 'KB')


if __name__ == '__main__':
    main()
