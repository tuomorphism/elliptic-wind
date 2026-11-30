#!/usr/bin/env python3
"""A small dependency-free vector-figure writer with SVG and PDF backends.

Figures are built once through [`Fig`] and written as either:

* **SVG**, for embedding in a web page. The file carries its own palette in a
  `<style>` block, because an `<img>`-embedded SVG gets no CSS from the page;
  with `theme="auto"` it also carries a `prefers-color-scheme` override, so one
  file follows the reader's light/dark setting.
* **PDF**, for LaTeX (`\\includegraphics`) or just for viewing. A PDF has no
  media queries, so it is single-theme: `theme="auto"` writes the light
  palette, and `theme="dark"` writes a dark one.

The PDF is written here rather than converted, so no rsvg/cairo/inkscape is
needed. Text uses the base-14 Courier face, whose 600/1000 advance width
matches the monospace stack the SVG asks for, so labels land identically in
both backends. Courier is encoded as WinAnsi: keep label text to ASCII (plus
`× ² · ±`), which `_pdf_text` enforces by transliterating anything else.

The palette has two semantic hues, used the same way in every figure:

    mc    anything estimated by Monte Carlo
    det   anything solved deterministically
    ink   geometry and structure; muted/rule for scaffolding
"""
from __future__ import annotations

import html
import math
import os
import zlib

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

# Single source of truth for both backends: class -> stroke/fill token, dash,
# opacity, font size. The SVG stylesheet is generated from this.
STYLES = {
    's-ink': {'stroke': 'ink'},
    's-mc': {'stroke': 'mc'},
    's-det': {'stroke': 'det'},
    's-rule': {'stroke': 'rule'},
    's-wall': {'stroke': 'ink', 'dash': (5, 4)},
    'f-paper': {'fill': 'paper'},
    'f-ink': {'fill': 'ink'},
    'f-mc': {'fill': 'mc'},
    'f-det': {'fill': 'det'},
    'f-muted': {'fill': 'muted'},
    'f-rule': {'fill': 'rule'},
    'bg-mc': {'fill': 'mc-soft'},
    'bg-det': {'fill': 'det-soft'},
    'bg-ink': {'fill': 'ink', 'opacity': 0.1},
    't': {'fill': 'ink', 'size': 12},
    't-sm': {'fill': 'muted', 'size': 10.5},
    't-mc': {'fill': 'mc', 'size': 11.5},
    't-det': {'fill': 'det', 'size': 11.5},
    't-muted': {'fill': 'muted', 'size': 11},
}

FONT_STACK = '"IBM Plex Mono",ui-monospace,SFMono-Regular,Menlo,monospace'
# Courier and IBM Plex Mono share this advance width, so anchoring agrees.
CHAR_W = 0.6
ARROW_LEN, ARROW_HALF = 7.0, 3.0

# Characters WinAnsi cannot carry, mapped to something readable.
TRANSLIT = {
    '→': '->', '←': '<-', '↑': '^', '↓': 'v',
    '≤': '<=', '≥': '>=', '≈': '~', '−': '-',
    'ε': 'eps', 'φ': 'phi', 'ψ': 'psi', 'Δ': 'D',
    'σ': 'sigma', 'θ': 'theta', 'Ω': 'Omega', 'Γ': 'Gamma',
    '…': '...', '–': '-', '—': '--', '‘': "'", '’': "'",
    '“': '"', '”': '"',
}


# Raster resolution. The figures are drawn at roughly 650 pt, so this lands
# near 1300 px wide, which is about 1.7x the column a post is read in: sharp
# on a dense display without paying for pixels nobody sees.
PNG_DPI = 144


def _n(v) -> str:
    """Coordinates at 2 dp: plenty for a drawing, and much smaller on disk."""
    return f'{round(float(v), 2):g}'


def _dash(d):
    """Dash patterns may be given as `'6 4'` or `(6, 4)`; normalise to numbers."""
    if d is None:
        return None
    if isinstance(d, str):
        return tuple(float(v) for v in d.split())
    return tuple(d)


def _rgb(hex_colour: str) -> tuple[float, float, float]:
    h = hex_colour.lstrip('#')
    return tuple(int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4))


def text_width(s: str, size: float) -> float:
    return CHAR_W * size * len(s)


def _arc_cubics(cx, cy, r, a0, a1):
    """Circular arc as cubic Bézier segments, angles in degrees (screen y-down).

    Returns the start point and a list of `(c1, c2, end)` control triples.
    """
    start = (cx + r * math.cos(math.radians(a0)), cy + r * math.sin(math.radians(a0)))
    sweep = a1 - a0
    steps = max(1, math.ceil(abs(sweep) / 90.0))
    out, a = [], a0
    for _ in range(steps):
        d = sweep / steps
        b = a + d
        ra, rb = math.radians(a), math.radians(b)
        k = 4.0 / 3.0 * math.tan(math.radians(d) / 4.0)
        p0 = (cx + r * math.cos(ra), cy + r * math.sin(ra))
        p1 = (cx + r * math.cos(rb), cy + r * math.sin(rb))
        c1 = (p0[0] - k * r * math.sin(ra), p0[1] + k * r * math.cos(ra))
        c2 = (p1[0] + k * r * math.sin(rb), p1[1] - k * r * math.cos(rb))
        out.append((c1, c2, p1))
        a = b
    return start, out


class Fig:
    """A figure. Call the drawing helpers, then `save()`."""

    def __init__(self, width: int, height: int, label: str, theme: str = 'auto'):
        self.w, self.h, self.label, self.theme = width, height, label, theme
        self.items: list[dict] = []
        self._light: dict[str, str] = {}
        self._dark: dict[str, str] = {}

    # -- palette ------------------------------------------------------------
    def add_palette(self, light: dict, dark: dict):
        """Extra fill classes for data colours, one per key, per theme.

        A mark whose hue carries a value cannot take it from the shared
        `mc`/`det` pair, but it still has to read on both grounds.
        """
        self._light.update(light)
        self._dark.update(dark)
        for k in light:
            STYLES.setdefault(k, {'fill': k})
        return self

    def _tokens(self, dark: bool) -> dict:
        base = dict(DARK if dark else LIGHT)
        base.update(self._dark if dark else self._light)
        return base

    def _style(self, cls: str) -> dict:
        return STYLES.get(cls, {'stroke': 'ink'})

    # -- primitives ---------------------------------------------------------
    def _add(self, **kw):
        if 'dash' in kw:
            kw['dash'] = _dash(kw['dash'])
        self.items.append(kw)
        return self

    def line(self, x1, y1, x2, y2, cls='s-ink', w=1.4, dash=None, arrow=False, opacity=None):
        self._add(op='line', p=(x1, y1, x2, y2), cls=cls, sw=w, dash=dash, opacity=opacity)
        if arrow:
            self._arrow_head(x1, y1, x2, y2, cls, opacity)
        return self

    def rect(self, x, y, w, h, cls='s-ink', sw=1.4, dash=None, rx=None, opacity=None):
        return self._add(op='rect', p=(x, y, w, h), cls=cls, sw=sw, dash=dash, rx=rx, opacity=opacity)

    def circle(self, cx, cy, r, cls='f-ink', sw=1.4, dash=None, opacity=None):
        return self._add(op='circle', p=(cx, cy, r), cls=cls, sw=sw, dash=dash, opacity=opacity)

    def poly(self, pts, cls='s-mc', sw=1.6, dash=None, opacity=None, closed=False, arrow=False):
        pts = [(float(x), float(y)) for x, y in pts]
        self._add(op='poly', pts=pts, cls=cls, sw=sw, dash=dash, opacity=opacity, closed=closed)
        if arrow and len(pts) >= 2:
            (x1, y1), (x2, y2) = pts[-2], pts[-1]
            self._arrow_head(x1, y1, x2, y2, cls, opacity)
        return self

    def arc(self, cx, cy, r, a0, a1, cls='s-ink', sw=1.4, dash=None, opacity=None):
        """Circular arc from `a0` to `a1` degrees, measured in screen space
        (y down, so angles run clockwise on screen)."""
        return self._add(op='arc', p=(cx, cy, r, a0, a1), cls=cls, sw=sw, dash=dash, opacity=opacity)

    def shape(self, parts, cls='s-ink', sw=1.4, dash=None, opacity=None, closed=True):
        """A path of straight and circular pieces.

        `parts` is a list of `('m'|'l', x, y)` or `('a', cx, cy, r, a0, a1)`.
        """
        return self._add(op='shape', parts=list(parts), cls=cls, sw=sw, dash=dash, opacity=opacity, closed=closed)

    def quad(self, x0, y0, cx, cy, x1, y1, cls='s-rule', sw=1.4, dash=None, opacity=None, arrow=False):
        """Quadratic Bézier, for curved connectors."""
        self._add(op='quad', p=(x0, y0, cx, cy, x1, y1), cls=cls, sw=sw, dash=dash, opacity=opacity)
        if arrow:
            self._arrow_head(cx, cy, x1, y1, cls, opacity)
        return self

    def text(self, x, y, s, cls='t', anchor='start', size=None, opacity=None):
        return self._add(op='text', p=(x, y), s=str(s), cls=cls, anchor=anchor, size=size, opacity=opacity)

    def _arrow_head(self, x1, y1, x2, y2, cls, opacity):
        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy)
        if L < 1e-9:
            return
        ux, uy = dx / L, dy / L
        bx, by = x2 - ARROW_LEN * ux, y2 - ARROW_LEN * uy
        fill = 'f-' + cls[2:] if cls.startswith('s-') and 'f-' + cls[2:] in STYLES else 'f-ink'
        self._add(
            op='poly',
            pts=[(x2, y2), (bx - ARROW_HALF * uy, by + ARROW_HALF * ux), (bx + ARROW_HALF * uy, by - ARROW_HALF * ux)],
            cls=fill, sw=0, dash=None, opacity=opacity, closed=True,
        )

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

    # -- SVG backend --------------------------------------------------------
    def _css(self) -> str:
        def decls(cls, st):
            out = []
            if 'stroke' in st:
                out.append(f'stroke:var(--{st["stroke"]})')
                out.append('fill:none')
            if 'fill' in st:
                out.append(f'fill:var(--{st["fill"]})')
                if 'stroke' not in st:
                    out.append('stroke:none')
            if 'dash' in st:
                out.append('stroke-dasharray:' + ' '.join(f'{v:g}' for v in _dash(st['dash'])))
            if 'opacity' in st:
                out.append(f'opacity:{st["opacity"]}')
            if 'size' in st:
                out.append(f'font-size:{st["size"]}px')
            return f'.{cls}{{' + ';'.join(out) + '}'

        used = {it['cls'] for it in self.items}
        rules = [f'svg{{color-scheme:light dark;font-family:{FONT_STACK}}}']
        rules += [decls(c, STYLES[c]) for c in STYLES if c in used]
        tok = lambda d: ';'.join(f'--{k}:{v}' for k, v in d.items())  # noqa: E731
        head = [f'svg{{{tok(self._tokens(self.theme == "dark"))}}}']
        if self.theme == 'auto':
            rules.append(f'@media (prefers-color-scheme:dark){{svg{{{tok(self._tokens(True))}}}}}')
        return '\n'.join(head + rules)

    def svg(self) -> str:
        body = []
        for it in self.items:
            cls, op = it['cls'], it['op']
            a = [f'class="{cls}"']
            st = self._style(cls)
            if 'stroke' in st and it.get('sw'):
                a.append(f'stroke-width="{it["sw"]:g}"')
            if it.get('dash'):
                a.append('stroke-dasharray="' + ' '.join(f'{v:g}' for v in it['dash']) + '"')
            if it.get('opacity') is not None:
                a.append(f'opacity="{it["opacity"]:g}"')
            if op == 'line':
                x1, y1, x2, y2 = it['p']
                a += [f'x1="{_n(x1)}"', f'y1="{_n(y1)}"', f'x2="{_n(x2)}"', f'y2="{_n(y2)}"']
                body.append(f'<line {" ".join(a)}/>')
            elif op == 'rect':
                x, y, w, h = it['p']
                a += [f'x="{_n(x)}"', f'y="{_n(y)}"', f'width="{_n(w)}"', f'height="{_n(h)}"']
                if it.get('rx'):
                    a.append(f'rx="{it["rx"]:g}"')
                body.append(f'<rect {" ".join(a)}/>')
            elif op == 'circle':
                cx, cy, r = it['p']
                a += [f'cx="{_n(cx)}"', f'cy="{_n(cy)}"', f'r="{_n(r)}"']
                body.append(f'<circle {" ".join(a)}/>')
            elif op == 'poly':
                pts = ' '.join(f'{_n(x)},{_n(y)}' for x, y in it['pts'])
                a.append(f'points="{pts}"')
                body.append(f'<{"polygon" if it["closed"] else "polyline"} {" ".join(a)}/>')
            elif op in ('arc', 'shape', 'quad'):
                a.append(f'd="{self._svg_path(it)}"')
                body.append(f'<path {" ".join(a)}/>')
            elif op == 'text':
                x, y = it['p']
                a += [f'x="{_n(x)}"', f'y="{_n(y)}"']
                if it['anchor'] != 'start':
                    a.append(f'text-anchor="{"middle" if it["anchor"] == "middle" else "end"}"')
                if it.get('size'):
                    a.append(f'font-size="{it["size"]:g}px"')
                body.append(f'<text {" ".join(a)}>{html.escape(it["s"])}</text>')
        return (
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {self.h}" '
            f'width="{self.w}" height="{self.h}" role="img" aria-label="{html.escape(self.label)}">\n'
            f'<title>{html.escape(self.label)}</title>\n'
            f'<style>\n{self._css()}\n</style>\n' + '\n'.join(body) + '\n</svg>\n'
        )

    def _svg_path(self, it) -> str:
        def cub(c1, c2, e):
            return f'C {_n(c1[0])} {_n(c1[1])} {_n(c2[0])} {_n(c2[1])} {_n(e[0])} {_n(e[1])}'

        if it['op'] == 'arc':
            cx, cy, r, a0, a1 = it['p']
            s, segs = _arc_cubics(cx, cy, r, a0, a1)
            return f'M {_n(s[0])} {_n(s[1])} ' + ' '.join(cub(*g) for g in segs)
        if it['op'] == 'quad':
            x0, y0, cx, cy, x1, y1 = it['p']
            return f'M {_n(x0)} {_n(y0)} Q {_n(cx)} {_n(cy)} {_n(x1)} {_n(y1)}'
        d = []
        for part in it['parts']:
            if part[0] in ('m', 'l'):
                d.append(('M' if part[0] == 'm' else 'L') + f' {_n(part[1])} {_n(part[2])}')
            else:
                _, cx, cy, r, a0, a1 = part
                s, segs = _arc_cubics(cx, cy, r, a0, a1)
                if not d:
                    d.append(f'M {_n(s[0])} {_n(s[1])}')
                else:
                    d.append(f'L {_n(s[0])} {_n(s[1])}')
                d += [cub(*g) for g in segs]
        if it['closed']:
            d.append('Z')
        return ' '.join(d)

    # -- PDF backend --------------------------------------------------------
    def pdf(self) -> bytes:
        tok = self._tokens(self.theme == 'dark')
        alphas = sorted({it['opacity'] for it in self.items if it.get('opacity') is not None} |
                        {STYLES[c].get('opacity') for c in STYLES if STYLES[c].get('opacity') is not None})
        gs_names = {a: f'GS{i}' for i, a in enumerate(alphas)}
        out = ['q', f'1 0 0 -1 0 {_n(self.h)} cm']

        for it in self.items:
            st = self._style(it['cls'])
            op = it['op']
            alpha = it['opacity'] if it.get('opacity') is not None else st.get('opacity')
            out.append('q')
            if alpha is not None and alpha in gs_names:
                out.append(f'/{gs_names[alpha]} gs')
            if 'stroke' in st:
                r, g, b = _rgb(tok[st['stroke']])
                out.append(f'{r:.3f} {g:.3f} {b:.3f} RG')
                out.append(f'{it.get("sw", 1.0) or 1.0:g} w')
            if 'fill' in st:
                r, g, b = _rgb(tok[st['fill']])
                out.append(f'{r:.3f} {g:.3f} {b:.3f} rg')
            dash = _dash(it.get('dash') or st.get('dash'))
            if dash and 'stroke' in st:
                out.append('[' + ' '.join(f'{v:g}' for v in dash) + '] 0 d')
            paint = 'f' if 'fill' in st and 'stroke' not in st else 'S'

            if op == 'text':
                x, y = it['p']
                size = it.get('size') or st.get('size', 12)
                s = it['s']
                if it['anchor'] == 'middle':
                    x -= text_width(s, size) / 2
                elif it['anchor'] == 'end':
                    x -= text_width(s, size)
                # The page CTM is flipped, so flip the text matrix back.
                out.append(f'BT /F1 {size:g} Tf 1 0 0 -1 {_n(x)} {_n(y)} Tm ({_pdf_text(s)}) Tj ET')
            elif op == 'line':
                x1, y1, x2, y2 = it['p']
                out.append(f'{_n(x1)} {_n(y1)} m {_n(x2)} {_n(y2)} l S')
            elif op == 'rect':
                x, y, w, h = it['p']
                out.append(f'{_n(x)} {_n(y)} {_n(w)} {_n(h)} re {paint}')
            elif op == 'circle':
                cx, cy, r = it['p']
                s, segs = _arc_cubics(cx, cy, r, 0, 360)
                out.append(f'{_n(s[0])} {_n(s[1])} m')
                out += [_pdf_cub(*g) for g in segs]
                out.append(f'h {paint}')
            elif op == 'poly':
                pts = it['pts']
                out.append(f'{_n(pts[0][0])} {_n(pts[0][1])} m')
                out += [f'{_n(x)} {_n(y)} l' for x, y in pts[1:]]
                out.append(('h ' if it['closed'] else '') + paint)
            elif op == 'arc':
                cx, cy, r, a0, a1 = it['p']
                s, segs = _arc_cubics(cx, cy, r, a0, a1)
                out.append(f'{_n(s[0])} {_n(s[1])} m')
                out += [_pdf_cub(*g) for g in segs]
                out.append(paint)
            elif op == 'quad':
                x0, y0, cx, cy, x1, y1 = it['p']
                # Quadratic to cubic: controls at 1/3 and 2/3 toward the apex.
                c1 = (x0 + 2 / 3 * (cx - x0), y0 + 2 / 3 * (cy - y0))
                c2 = (x1 + 2 / 3 * (cx - x1), y1 + 2 / 3 * (cy - y1))
                out.append(f'{_n(x0)} {_n(y0)} m')
                out.append(_pdf_cub(c1, c2, (x1, y1)))
                out.append(paint)
            elif op == 'shape':
                started = False
                for part in it['parts']:
                    if part[0] in ('m', 'l'):
                        out.append(f'{_n(part[1])} {_n(part[2])} {"m" if not started else "l"}')
                        started = True
                    else:
                        _, cx, cy, r, a0, a1 = part
                        s, segs = _arc_cubics(cx, cy, r, a0, a1)
                        out.append(f'{_n(s[0])} {_n(s[1])} {"m" if not started else "l"}')
                        started = True
                        out += [_pdf_cub(*g) for g in segs]
                out.append(('h ' if it['closed'] else '') + paint)
            out.append('Q')
        out.append('Q')

        stream = zlib.compress('\n'.join(out).encode('latin-1'))
        objs = [
            b'<</Type/Catalog/Pages 2 0 R>>',
            b'<</Type/Pages/Kids[3 0 R]/Count 1>>',
            None,  # page, needs the resource dict below
            None,  # contents
            b'<</Type/Font/Subtype/Type1/BaseFont/Courier/Encoding/WinAnsiEncoding>>',
        ]
        gs_objs = {name: 6 + i for i, (a, name) in enumerate(gs_names.items())}
        for a, name in gs_names.items():
            objs.append(f'<</Type/ExtGState/ca {a:g}/CA {a:g}>>'.encode('latin-1'))
        ext = ''.join(f'/{n} {gs_objs[n]} 0 R' for n in gs_names.values())
        objs[2] = (
            f'<</Type/Page/Parent 2 0 R/MediaBox[0 0 {self.w} {self.h}]'
            f'/Resources<</Font<</F1 5 0 R>>/ExtGState<<{ext}>>>>/Contents 4 0 R>>'
        ).encode('latin-1')
        objs[3] = b'<</Length %d/Filter/FlateDecode>>stream\n' % len(stream) + stream + b'\nendstream'

        buf = bytearray(b'%PDF-1.4\n%\xe2\xe3\xcf\xd3\n')
        offsets = []
        for i, o in enumerate(objs, start=1):
            offsets.append(len(buf))
            buf += b'%d 0 obj\n' % i + o + b'\nendobj\n'
        xref = len(buf)
        buf += b'xref\n0 %d\n' % (len(objs) + 1) + b'0000000000 65535 f \n'
        for off in offsets:
            buf += b'%010d 00000 n \n' % off
        buf += b'trailer\n<</Size %d/Root 1 0 R>>\nstartxref\n%d\n%%%%EOF\n' % (len(objs) + 1, xref)
        return bytes(buf)

    # -- output -------------------------------------------------------------
    def png(self, dpi: int = PNG_DPI) -> bytes:
        """Rasterise through the PDF with ghostscript.

        These drawings are tens of thousands of little rectangles and
        segments, so the vector forms run to megabytes and a browser has to
        parse every one of them. A raster is an order of magnitude smaller
        and draws instantly. It is single-theme by nature, which is why the
        light palette is forced here regardless of `theme`.
        """
        import shutil
        import subprocess
        import tempfile

        gs = shutil.which('gs') or shutil.which('gswin64c')
        if gs is None:
            raise RuntimeError('png output needs ghostscript (gs) on PATH')
        was, self.theme = self.theme, 'light'
        try:
            pdf = self.pdf()
        finally:
            self.theme = was
        with tempfile.TemporaryDirectory() as d:
            src, dst = os.path.join(d, 'f.pdf'), os.path.join(d, 'f.png')
            with open(src, 'wb') as fh:
                fh.write(pdf)
            subprocess.run(
                [gs, '-q', '-dNOPAUSE', '-dBATCH', '-dSAFER', '-sDEVICE=png16m',
                 '-dTextAlphaBits=4', '-dGraphicsAlphaBits=4', f'-r{dpi}',
                 f'-sOutputFile={dst}', src],
                check=True, capture_output=True,
            )
            with open(dst, 'rb') as fh:
                return fh.read()

    def save(self, directory: str, name: str, fmt: str = 'svg') -> list[str]:
        os.makedirs(directory, exist_ok=True)
        formats = {'both': ['svg', 'pdf'], 'all': ['svg', 'pdf', 'png']}.get(fmt, [fmt])
        written = []
        for f in formats:
            p = os.path.join(directory, f'{name}.{f}')
            if f == 'svg':
                with open(p, 'w') as fh:
                    fh.write(self.svg())
            else:
                with open(p, 'wb') as fh:
                    fh.write(self.png() if f == 'png' else self.pdf())
            written.append(p)
        return written


def _pdf_cub(c1, c2, e) -> str:
    return f'{_n(c1[0])} {_n(c1[1])} {_n(c2[0])} {_n(c2[1])} {_n(e[0])} {_n(e[1])} c'


def _pdf_text(s: str) -> str:
    """Escape for a PDF literal string, transliterating what WinAnsi lacks."""
    s = ''.join(TRANSLIT.get(ch, ch) for ch in s)
    s = s.encode('cp1252', errors='replace').decode('cp1252')
    return s.replace('\\', r'\\').replace('(', r'\(').replace(')', r'\)')


def axes_box(fig: Fig, x0, y0, side, lo, hi, ticks, xlabel='x', ylabel='y', y_axis=True):
    """Ticks and titles outside a square panel mapping `[lo, hi]` to `side`.

    The y axis is inverted, as everywhere else here. Titles sit at the end of
    each axis rather than rotated alongside it, since the PDF backend writes
    text on an unrotated matrix only.
    """
    for t in ticks:
        x = x0 + (t - lo) / (hi - lo) * side
        fig.line(x, y0 + side, x, y0 + side + 4, 's-rule', 1.0)
        fig.text(x, y0 + side + 16, f'{t:g}', 't-sm', anchor='middle')
        if y_axis:
            y = y0 + side - (t - lo) / (hi - lo) * side
            fig.line(x0 - 4, y, x0, y, 's-rule', 1.0)
            fig.text(x0 - 8, y + 3.5, f'{t:g}', 't-sm', anchor='end')
    fig.text(x0 + side + 8, y0 + side + 4, xlabel, 't-sm')
    if y_axis:
        fig.text(x0 - 26, y0 + side + 16, ylabel, 't-sm')
    return fig


def axes(fig: Fig, x0, y0, x1, y1, cls='s-ink', w=1.2):
    """A plain left/bottom axis pair with its corner at (x0, y1)."""
    fig.line(x0, y1, x1, y1, cls, w)
    fig.line(x0, y1, x0, y0, cls, w)
    return fig
