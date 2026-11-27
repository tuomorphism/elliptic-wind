# Pages

Self-contained HTML pages built from solver exports. Templates hold the page
code with a `/*__DATA__*/` (and `/*__TILED__*/`) placeholder; the build
scripts compact the JSON exports and inline them. Output goes to
`out/pages/` (ignored by git). Run everything from the repo root.

## Helsinki Wind Field

```sh
cargo build --release -p wods-cli
target/release/wods urban data/export_Building --window 570,250,710,370 --margin 40 \
    --tile 20 --spacing 1 --samples 128 --out out/helsinki-block.json --grid 1 --pairs 512
target/release/wods streamlines out/helsinki-block.json --out out/streamlines-block.json \
    --seed-spacing 3 --lattice 15 --step 0.25
python3 viz/build_helsinki.py --window 570,250,710,370
node viz/check_page.js out/pages/helsinki-wind.html
```

About 75 s of compute on 8 cores. The "district" columns of the comparison
table appear when the full-district runs exist:

```sh
target/release/wods urban data/export_Building --samples 64 --grid 10 --pairs 128 --direct \
    --out out/helsinki-direct.json      # ~7 min
target/release/wods streamlines out/helsinki-direct.json --out out/streamlines-direct.json
target/release/wods urban data/export_Building --samples 64 --grid 5 --pairs 128 \
    --out out/helsinki-mirror.json      # ~20 min
target/release/wods streamlines out/helsinki-mirror.json --out out/streamlines-mirror.json \
    --seed-spacing 8 --lattice 40 --step 0.5
```

Other building clusters: change `--window` (local metres; `wods footprints
data/export_Building` prints the local origin and extent).

## Walk Explorer

```sh
target/release/wods viz          # out/viz.json, ~30 s
target/release/wods viz-tiled    # out/tiled.json, ~10 s
python3 viz/build_explorer.py
node viz/check_page.js out/pages/walk-explorer.html
```

## Checking a page

`check_page.js` runs the page's scripts against a stub DOM and exercises every
button, hover, wheel and drag handler. It catches script errors (load order,
missing data, bad handlers), not visual ones. Open the page in a browser for
layout, sizes and theme contrast.

The tiled section's interpolation-bias chart uses figures measured during
development (16 seeds, 3 × 3 Poisson; see the commit introducing cubic
interpolation); they are constants in `explorer.template.html`.
