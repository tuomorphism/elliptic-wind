#!/usr/bin/env python3
"""A small dependency-free SVG writer for the blog figures.

The figures are standalone `.svg` files embedded in markdown with `<img>`, so
`currentColor` never reaches them and the page's CSS cannot style them. Each
file therefore carries its own palette in a `<style>` block. With
`theme="auto"` (the default) that block also carries a `prefers-color-scheme`
override, so one file follows the reader's light/dark setting; `theme="light"`
or `"dark"` emits a single fixed palette for sites that pin one.

The palette has two semantic hues, used the same way in every figure:

    mc    anything estimated by Monte Carlo
    det   anything solved deterministically
    ink   geometry and structure; muted/rule for scaffolding

Classes: stroke `s-ink s-mc s-det s-rule s-wall`, fill `f-ink f-mc f-det
f-muted bg-mc bg-det bg-ink`, text `t t-sm t-mc t-det t-muted`. Fills default
to none and strokes to none, so a shape only paints what it is given.
"""
from __future__ import annotations

import html
import os


def _n(v) -> str:
    """Coordinates at 2 dp: plenty for a drawing, and much smaller on disk."""
    return f'{round(float(v), 2):g}'

# Light palette, then the dark overrides. Blue-biased neutrals; `mc` is an
# ultramarine and `det` an ochre, both legible on either ground.
LIGHT = {
    'paper': '#f8fafc', 'ink': '#11161f', 'muted': '#5c6779', 'rule': '#c9d1dd',
    'mc': '#1f54c8', 'mc-soft': '#dbe4fb', 'det': '#9c5f12', 'det-soft': '#f2e4cd',
}
DARK = {
    'paper': '#141a24', 'ink': '#e9edf5', 'muted': '#8b96a9', 'rule': '#2b3442',
    'mc': '#84a9ff', 'mc-soft': '#1b2744', 'det': '#e0a95f', 'det-soft': '#352917',
}

_RULES = """
svg{color-scheme:light dark;font-family:"IBM Plex Mono",ui-monospace,SFMono-Regular,Menlo,monospace}
.s-ink{stroke:var(--ink);fill:none}
.s-mc{stroke:var(--mc);fill:none}
.s-det{stroke:var(--det);fill:none}
.s-rule{stroke:var(--rule);fill:none}
.s-wall{stroke:var(--ink);fill:none;stroke-dasharray:5 4}
.f-ink{fill:var(--ink);stroke:none}
.f-mc{fill:var(--mc);stroke:none}
.f-det{fill:var(--det);stroke:none}
.f-muted{fill:var(--muted);stroke:none}
.bg-mc{fill:var(--mc-soft);stroke:none}
.bg-det{fill:var(--det-soft);stroke:none}
.bg-ink{fill:var(--ink);stroke:none;opacity:.1}
.t{fill:var(--ink);font-size:12px}
.t-sm{fill:var(--muted);font-size:10.5px}
.t-mc{fill:var(--mc);font-size:11.5px}
.t-det{fill:var(--det);font-size:11.5px}
.t-muted{fill:var(--muted);font-size:11px}
""".strip()


def _tokens(d: dict) -> str:
    return ';'.join(f'--{k}:{v}' for k, v in d.items())


class Fig:
    """An SVG canvas. Call the drawing helpers, then `save()`."""

    def __init__(self, width: int, height: int, label: str, theme: str = 'auto'):
        self.w, self.h, self.label, self.theme = width, height, label, theme
        self.body: list[str] = []
        self._needs_arrow = False
        self._light: dict[str, str] = {}
        self._dark: dict[str, str] = {}
        self._rules: list[str] = []

    def add_css(self, light: dict, dark: dict, rules: str):
        """Extra palette tokens (per theme) and the rules that use them.

        For data colours: a mark's hue carries a value, so it cannot come from
        the shared `mc`/`det` pair, but it still has to read on both grounds.
        """
        self._light.update(light)
        self._dark.update(dark)
        self._rules.append(rules.strip())
        return self

    # -- primitives ---------------------------------------------------------
    def line(self, x1, y1, x2, y2, cls='s-ink', w=1.4, dash=None, arrow=False, opacity=None):
        a = [f'class="{cls}"', f'x1="{_n(x1)}"', f'y1="{_n(y1)}"', f'x2="{_n(x2)}"', f'y2="{_n(y2)}"',
             f'stroke-width="{w:g}"']
        if dash:
            a.append(f'stroke-dasharray="{dash}"')
        if opacity is not None:
            a.append(f'opacity="{opacity:g}"')
        if arrow:
            self._needs_arrow = True
            a.append('marker-end="url(#arrow)"')
        self.body.append(f'<line {" ".join(a)}/>')
        return self

    def rect(self, x, y, w, h, cls='s-ink', sw=1.4, dash=None, rx=None, opacity=None):
        a = [f'class="{cls}"', f'x="{_n(x)}"', f'y="{_n(y)}"', f'width="{_n(w)}"', f'height="{_n(h)}"']
        if cls.startswith('s-') or cls == 's-wall':
            a.append(f'stroke-width="{sw:g}"')
        if dash:
            a.append(f'stroke-dasharray="{dash}"')
        if rx:
            a.append(f'rx="{rx:g}"')
        if opacity is not None:
            a.append(f'opacity="{opacity:g}"')
        self.body.append(f'<rect {" ".join(a)}/>')
        return self

    def circle(self, cx, cy, r, cls='f-ink', sw=1.4, dash=None, opacity=None):
        a = [f'class="{cls}"', f'cx="{_n(cx)}"', f'cy="{_n(cy)}"', f'r="{_n(r)}"']
        if cls.startswith('s-'):
            a.append(f'stroke-width="{sw:g}"')
        if dash:
            a.append(f'stroke-dasharray="{dash}"')
        if opacity is not None:
            a.append(f'opacity="{opacity:g}"')
        self.body.append(f'<circle {" ".join(a)}/>')
        return self

    def path(self, d, cls='s-ink', sw=1.4, dash=None, opacity=None, arrow=False):
        a = [f'class="{cls}"', f'd="{d}"']
        if cls.startswith('s-'):
            a.append(f'stroke-width="{sw:g}"')
        if dash:
            a.append(f'stroke-dasharray="{dash}"')
        if opacity is not None:
            a.append(f'opacity="{opacity:g}"')
        if arrow:
            self._needs_arrow = True
            a.append('marker-end="url(#arrow)"')
        self.body.append(f'<path {" ".join(a)}/>')
        return self

    def poly(self, pts, cls='s-mc', sw=1.6, dash=None, opacity=None, closed=False, arrow=False):
        d = ' '.join(f'{_n(x)},{_n(y)}' for x, y in pts)
        tag = 'polygon' if closed else 'polyline'
        a = [f'class="{cls}"', f'points="{d}"']
        if cls.startswith('s-'):
            a.append(f'stroke-width="{sw:g}"')
        if dash:
            a.append(f'stroke-dasharray="{dash}"')
        if opacity is not None:
            a.append(f'opacity="{opacity:g}"')
        if arrow:
            self._needs_arrow = True
            a.append('marker-end="url(#arrow)"')
        self.body.append(f'<{tag} {" ".join(a)}/>')
        return self

    def text(self, x, y, s, cls='t', anchor='start', size=None, opacity=None):
        a = [f'class="{cls}"', f'x="{_n(x)}"', f'y="{_n(y)}"']
        if anchor != 'start':
            a.append(f'text-anchor="{anchor}"')
        if size:
            a.append(f'font-size="{size:g}px"')
        if opacity is not None:
            a.append(f'opacity="{opacity:g}"')
        self.body.append(f'<text {" ".join(a)}>{html.escape(str(s))}</text>')
        return self

    # -- composites ---------------------------------------------------------
    def lines(self, label, x, y, cls='t-muted', dy=16):
        """A stack of short label lines, drawn downward from (x, y)."""
        for i, s in enumerate(label):
            self.text(x, y + i * dy, s, cls)
        return self

    def arrow_between(self, x1, y1, x2, y2, label=None, cls='s-rule', w=1.4):
        self.line(x1, y1, x2, y2, cls, w, arrow=True)
        if label:
            self.text((x1 + x2) / 2, min(y1, y2) - 9, label, 't-muted', anchor='middle')
        return self

    def wall(self, pts, closed=True, fill=True):
        """An obstacle: faint fill plus a dashed outline (the Neumann wall)."""
        if fill:
            self.poly(pts, 'bg-ink', closed=True)
        self.poly(pts, 's-wall', sw=1.4, closed=closed)
        return self

    def grid(self, x, y, w, h, nx, ny, cls='s-mc', sw=1.0, opacity=None):
        for i in range(1, nx):
            self.line(x + w * i / nx, y, x + w * i / nx, y + h, cls, sw, opacity=opacity)
        for j in range(1, ny):
            self.line(x, y + h * j / ny, x + w, y + h * j / ny, cls, sw, opacity=opacity)
        return self

    def dots(self, pts, cls='f-mc', r=2.0, opacity=None):
        for x, y in pts:
            self.circle(x, y, r, cls, opacity=opacity)
        return self

    # -- output -------------------------------------------------------------
    def svg(self) -> str:
        light = dict(LIGHT, **self._light)
        dark = dict(DARK, **self._dark)
        style = [_RULES] + self._rules
        if self.theme == 'dark':
            style.insert(0, 'svg{%s}' % _tokens(dark))
        else:
            style.insert(0, 'svg{%s}' % _tokens(light))
            if self.theme == 'auto':
                style.append('@media (prefers-color-scheme:dark){svg{%s}}' % _tokens(dark))
        defs = ''
        if self._needs_arrow:
            defs = ('<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" '
                    'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
                    '<path d="M 0 0 L 10 5 L 0 10 z" fill="var(--rule)"/></marker></defs>')
        return (
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {self.h}" '
            f'width="{self.w}" height="{self.h}" role="img" aria-label="{html.escape(self.label)}">\n'
            f'<title>{html.escape(self.label)}</title>\n'
            f'<style>\n{chr(10).join(style)}\n</style>\n'
            f'{defs}\n' + '\n'.join(self.body) + '\n</svg>\n'
        )

    def save(self, directory: str, name: str) -> str:
        os.makedirs(directory, exist_ok=True)
        p = os.path.join(directory, f'{name}.svg')
        with open(p, 'w') as f:
            f.write(self.svg())
        return p


def axes(fig: Fig, x0, y0, x1, y1, cls='s-ink', w=1.2):
    """A plain left/bottom axis pair with its corner at (x0, y1)."""
    fig.line(x0, y1, x1, y1, cls, w)
    fig.line(x0, y1, x0, y0, cls, w)
    return fig
