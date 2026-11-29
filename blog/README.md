# Blog figure

One figure for the explainer: a **flow net** past a circle and a square —
equipotentials of the solved potential, with streamlines traced through it,
crossing at right angles.

It is drawn from the potential rather than from its gradient, because the
gradient carries the Monte Carlo noise and the potential does not. It carries
no titles or captions: the words belong in the post, around the image.

```sh
# the two scenes, about 30 s each
cargo build --release -p wods-cli
target/release/wods wind --obstacle circle --tiles 16 --panels 8 --samples 8192 \
    --out out/wind-circle.json
target/release/wods wind --obstacle square --tiles 16 --panels 8 --samples 8192 \
    --out out/wind-square.json

python3 blog/figures/flow_net.py --format both
```

Output lands in `blog/figures/` (git-ignored). `--format svg|pdf|both`, `--out
DIR`, `--theme auto|light|dark`. SVG follows the reader's light/dark setting
and is the one a browser will inline in an `<img>`; PDF is single-theme, much
smaller, and what LaTeX wants. Both come from the same drawing code in
`svgkit.py`, which needs nothing outside the standard library.

The prose lives in `wods-explainer.md`.
