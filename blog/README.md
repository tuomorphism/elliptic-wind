# Blog figures

Two figures for the explainer, both past a circle and a square. Each carries
its own key — line colours and contour interval, or a ticked colour bar — but
no caption: the words belong in the post, around the image.

* **flow net** (`flow_net.py`) — equipotentials of the solved potential with
  streamlines traced through it, crossing at right angles. Drawn from the
  potential, which is what the solver estimates, so it comes out smooth.
* **gradient field** (`gradient_field.py`) — speed by central differences on
  the same grid, banded about the free stream. Differencing amplifies the
  Monte Carlo noise, so this one is speckled; that is the honest picture of
  what a gradient taken this way costs.

```sh
# the two scenes, about 30 s each
cargo build --release -p wods-cli
target/release/wods wind --obstacle circle --tiles 16 --panels 8 --samples 8192 \
    --out out/wind-circle.json
target/release/wods wind --obstacle square --tiles 16 --panels 8 --samples 8192 \
    --out out/wind-square.json

python3 blog/figures/flow_net.py --format both
python3 blog/figures/gradient_field.py --format both
```

Output lands in `blog/figures/` (git-ignored). `--format svg|pdf|both`, `--out
DIR`, `--theme auto|light|dark`. SVG follows the reader's light/dark setting
and is the one a browser will inline in an `<img>`; PDF is single-theme, much
smaller, and what LaTeX wants. Both come from the same drawing code in
`svgkit.py`, which needs nothing outside the standard library.

The prose lives in `wods-explainer.md`.
