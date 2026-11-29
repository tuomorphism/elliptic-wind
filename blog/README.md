# Blog figures

Figure generators for a written explainer of the WoDS paper. The prose lives in
`wods-explainer.md`, which is a scaffold: headings, figure embeds, and a comment
block per section carrying the facts and numbers that section needs.

Nothing here needs third-party packages — Python 3 standard library only.

## Generating

```sh
python3 blog/figures/schematic.py      # 7 conceptual diagrams, no inputs needed
python3 blog/figures/from_solver.py    # 4 figures from solver output, see below
```

Both write `blog/figures/*.svg` (git-ignored) so the relative paths in
`wods-explainer.md` resolve as they stand. Options:

| Flag | Meaning |
|---|---|
| `--out DIR` | write somewhere else, e.g. straight into a site's asset tree |
| `--theme auto\|light\|dark` | `auto` (default) carries both palettes and follows `prefers-color-scheme`; the others pin one |
| `--only NAME` | one figure; repeatable. `--help` lists the names |

The figures that read solver output need these exports first (from the repo
root; about 2 minutes in total):

```sh
cargo build --release -p wods-cli
target/release/wods viz          # -> out/viz.json    (convergence, walk-length)
target/release/wods viz-tiled    # -> out/tiled.json  (walk-length, interface-nodes)
target/release/wods urban data/export_Building --window 570,250,710,370 --margin 40 \
    --tile 20 --spacing 1 --samples 128 --out out/helsinki-block.json --grid 1 --pairs 512
target/release/wods streamlines out/helsinki-block.json --out out/streamlines-block.json \
    --seed-spacing 3 --lattice 15 --step 0.25
```

A figure whose input is missing is skipped with a note, so the first two
exports alone already produce three of the four.

## The figures

**Schematic** (`schematic.py`) — geometry and labels, regenerating in
milliseconds. Edit the coordinates in the script, never the SVG.

| Name | Shows |
|---|---|
| `fair-game` | the martingale: a walk, and the values it stands on, with each step's spread centred on the current value |
| `sphere-vs-star` | why Neumann walls need Walk on Stars: the sphere shrinks to the wall, the star does not |
| `panels-to-operator` | binning exits into panels builds `H`; rows are exit distributions, columns are harmonic extensions |
| `decomposition` | domain → tiles → one tile with its physical and artificial boundary |
| `co-edge` | an interface is a boundary in the tiling, but interior to its co-edge domain |
| `chain-to-laplacian` | the 1D absorbing chain, and `L = I − P` as the three-point finite-difference Laplacian |
| `tile-panel-dial` | `N = T × B` at three factorizations, and where the work sits in each |

**From solver output** (`from_solver.py`) — measured on this repo's scenes, with
the parameters and figures printed into each SVG so captions stay in sync.

| Name | Input | Shows |
|---|---|---|
| `convergence` | `out/viz.json` | absolute error against walks per estimate, three scenes, with the slope −1/2 reference |
| `walk-length` | `out/viz.json`, `out/tiled.json` | single-domain walk lengths as a histogram, with the tiled solve's mean marked |
| `interface-nodes` | `out/tiled.json` | tile interfaces, spans and nodes, each sized by its standard error |
| `urban-streamlines` | `out/helsinki-block.json`, `out/streamlines-block.json` | streamlines past three Helsinki footprints, banded by speed about the free stream |

## Conventions

* **Colour carries meaning, in every figure.** Blue is anything estimated by
  Monte Carlo, ochre anything solved deterministically, dashed is a Neumann
  wall. The urban figure adds a five-band speed ramp, diverging about the
  free-stream 1 m/s. State the convention once in the post and the figures stop
  needing legends.
* **Each file carries its own palette.** An `<img>`-embedded SVG gets no CSS
  from the page, so `svgkit` writes a `<style>` block with both palettes and a
  `prefers-color-scheme` override. That is why these files have a style block
  when inline diagrams normally should not.
* **Captions should quote the figure, not the paper.** Numbers drawn into the
  solver figures come from the run that produced them; re-running changes them.

## Caveat for the urban figure

The Helsinki field is affected by open finding F1 — wall-flux samples are not
visibility-tested — so it carries an unmeasured bias near thin, elongated
buildings. Potential flow also has no wakes. `wods-explainer.md` has the full
caveat list in the figure's comment block; carry it into any caption.
See `../docs/paper-map.md` and `../docs/status.md`.
