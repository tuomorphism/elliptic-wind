# Blog figures

Figure generators for a written explainer of the WoDS paper. The prose lives in
`wods-explainer.md`; these scripts own the pictures.

Python 3 standard library only — no third-party packages.

## Generating

```sh
python3 blog/figures/schematic.py      # 7 conceptual diagrams, no inputs needed
python3 blog/figures/from_solver.py    # 4 figures from solver output, see below
```

Both write `blog/figures/*.svg` (git-ignored), so relative paths like
`figures/co-edge.svg` resolve from the markdown as it stands. Options:

| Flag | Meaning |
|---|---|
| `--out DIR` | write somewhere else, e.g. straight into a site's asset tree |
| `--theme auto\|light\|dark` | `auto` (default) carries both palettes and follows `prefers-color-scheme`; the others pin one |
| `--only NAME` | one figure; repeatable. `--help` lists the names |

The figures that read solver output need two exports first, about ten seconds
together from the repo root:

```sh
cargo build --release -p wods-cli
target/release/wods viz          # -> out/viz.json    (convergence, walk-length)
target/release/wods viz-tiled    # -> out/tiled.json  (walk-length, panels, field)
target/release/wods wind --out out/wind-circle.json   # -> wind-field
```

A figure whose input is missing is skipped with a note.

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
the parameters and results printed into each SVG so captions stay in sync.

| Name | Input | Shows |
|---|---|---|
| `convergence` | `out/viz.json` | single-domain error against walks per estimate, with the slope −1/2 reference: the rate the global solve exists to escape |
| `walk-length` | both | single-domain walk lengths as a histogram, with the decomposed solve's mean marked |
| `interface-panels` | `out/tiled.json` | the unknowns: interface panels, prescribed box panels, panels masked by the wall, each solved panel sized by its error |
| `field-error` | `out/tiled.json` | signed error of the tabulated interior field on the `N × N` collocation grid |
| `wind-field` | `out/wind-circle.json` | the wind test: speed banded about the free stream, with streamlines traced through the differenced field |

## Conventions

* **Colour carries meaning, in every figure.** Blue is anything estimated by
  Monte Carlo, ochre anything solved deterministically, dashed is a Neumann
  wall. `field-error` adds a seven-band diverging ramp for signed error, and
  `wind-field` a six-band ramp diverging about the free-stream speed, so blue
  is sheltered and ochre accelerated. State
  the convention once in the post and the figures stop needing legends.
* **Each file carries its own palette.** An `<img>`-embedded SVG gets no CSS
  from the page, so `svgkit` writes a `<style>` block with both palettes and a
  `prefers-color-scheme` override. That is why these files have a style block
  when inline diagrams normally should not.
* **Captions should quote the figure, not the paper.** Numbers drawn into the
  solver figures come from the run that produced them; re-running changes them.

## What the figures do not claim

`field-error` and `interface-panels` show error against closed-form solutions on
two small scenes. There are no baselines here — no FEM, FDM or WoSt comparison
at matched resolution — so no figure in this set supports a claim that WoDS is
faster or more accurate than anything else. The paper's own comparisons do that;
quote them as the paper's, with its parameters. See `../docs/paper-map.md`.
