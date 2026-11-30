# Status

Where this project stands, for picking it up on another machine.
Last updated 2026-11-29.

## What this branch is

`main` implements the WoDS paper and nothing else: `Δu = 0` on a box minus
obstacles, prescribed values on the box, zero flux on the walls. Everything
that went beyond the paper was moved to the **`extensions`** branch on
2026-11-29 (see the end of this file).

## What exists

- **Solver crates:**
  - `wods-geom`: geometry, BVH, closest-point / ray / silhouette queries, shapefile loader.
  - `wods-mc`: Walk on Stars, and the panel-binning tabulation of a local operator.
  - `wods-solver`: tiles, panels, co-edge operators, the sparse interface solve, the cache.
  - `wods-cli`: the `wods` binary (`viz`, `viz-tiled`, `footprints`).
- **Blog figures:** `blog/figures/` draws the three the explainer uses — a
  flow net, the gradient field, and what the global operator does
  (`docs/figures.md`).
- **Paper map:** `docs/paper-map.md` — section-by-section correspondence, the
  four remaining deviations, what is verified, and the open gaps. Read this first.
- **Math walkthrough:** six PDFs in `docs/walkthrough/pdf/`. Parts 2, 4, 5 and 6
  derive estimators that now live only on the `extensions` branch; see
  `docs/walkthrough/README.md`.
- **Literature review:** `docs/research/novelty-review.md`, with its source
  notes in `docs/research/notes/`. It assesses the *extension* work, so it reads
  as history on this branch.
- **The paper:** `wods.pdf` in the repo root (git-ignored; download separately).

## Current scenes

Two closed-form scenes, both exported by `wods viz-tiled`:

```sh
target/release/wods viz-tiled
# cylinder: T=4 B=8 N=32, 176 unknown panels, RMSE 2.35e-2
# laplace:  T=3 B=8 N=24,  96 unknown panels, RMSE 1.07e-2
```

And the wind test, `wods wind` — a uniform stream past a circle or a square,
the paper's Fig. 4 setup on one obstacle. The figure settings are `T = 16`,
`B = 8` (so `N = 128`), 8192 walks per panel, box `[0, 4]^2`, obstacle half-size
0.5 at its centre;
about 30 s per scene:

```sh
target/release/wods wind --obstacle circle --tiles 16 --panels 8 --samples 8192 \
    --out out/wind-circle.json
target/release/wods wind --obstacle square --tiles 16 --panels 8 --samples 8192 \
    --out out/wind-square.json
```

```
circle   potential vs the exact exterior solution: rmse 6.1e-2 with uniform-stream data,
                                                   rmse 5.6e-3 with the exact data
         velocity, central differences:            median |dv| 5.3e-2 of the free stream
         flow through the wall, 3 cells out:       0.111, against 0.115 for the exact field
         speed (clean stencil):                    median 0.97, peak 1.76
square   speed (clean stencil):                    median 0.97, peak 2.53, at the corners
```

Four things these runs surfaced, all measured rather than reasoned.

- **The truncated box dominates, and more samples widen the gap.** Raising the
  budget shrinks the discretisation error but not the truncation: the box costs
  2.4x the discretisation error at 512 walks per panel and 11x at 8192.
  Accuracy against the true exterior problem is bounded by the box, not the
  budget.
- **Box size and resolution trade off.** At fixed `N = 64`, enlarging the box
  halves the truncation error once (rmse 6.1e-2 at `L = 4` -> 3.0e-2 at
  `L = 8`, matching the `1/r` decay) and then loses again (4.4e-2 at `L = 16`),
  because the cells grow and the discretisation error with them (1.1e-2 ->
  2.7e-2 with exact data). Grow the box and `N` together. Those runs predate
  the move to a first-quadrant box, which is a change of origin only.
- **Reach a resolution with tiles, not panels.** At `N = 128` and 512 walks per
  panel, `T = 16, B = 8` gives median velocity error 1.0e-1 against 1.6e-1 for
  `T = 8, B = 16`, with the same potential accuracy (1.8e-2 either way); at
  4096 walks, 5.6e-2 against 7.1e-2. Not free: the first tabulates 3664
  interface unknowns against 1728. Why the two differ is not established —
  interior points in one tile share the same outline panels, so their errors
  may be correlated enough for differencing to cancel, but that is a reading,
  not a measurement.
- **Two metrics that mislead if read alone.** `|v.n|/|v|` in a band near the
  wall is not expected to vanish — the condition holds *on* the wall — so it
  means something only against a reference field's value at the same points
  (0.125 computed against 0.115 exact). And the wall-adjacent row differences
  one-sidedly across masked cells, reporting speeds far above the flow: 4.2 on
  the square against 2.5 one cell out. Every statistic the command prints now
  excludes that row.

## Open items, in order

1. **Isolate the discretisation bias.** At practical budgets the error is Monte
   Carlo noise, not panel bias: on a linear solution the panel RMSE stays near
   `4e-3` from `B = 2` to `B = 16` at 16k walks per panel, which is the noise
   floor. To see the bias, either push the sample count far higher on a small
   scene or average many seeds. Until then nothing can be said about how the
   error scales in `B`, which is the paper's central accuracy claim (Fig. 13).
2. **G1: the minimum star radius.** `WalkConfig::min_star_radius` (`1e-4 ×`
   diagonal) can admit a silhouette point into the star, which is the biased
   configuration the silhouette rule exists to prevent. Never measured in
   isolation.
3. **Benchmarks.** No FEM/FDM/WoSt comparison at matched resolution, and no
   sweep of the `N = T × B` trade-off (§6.3). Nothing here supports a relative
   performance claim.
4. **Appendix E masking.** The paper offers an alternative that keeps panels
   only partially inside the domain; the simple masking of §6.2 is what runs
   here, and the error concentrates exactly where the wall cuts the panels.

## Conventions

- **Signs and data:** `Δu = 0`; walls carry zero flux, `n` points out of the
  domain and into the obstacle; obstacle rings are counter-clockwise.
- **Validation:** check every estimator change against a closed-form or
  manufactured solution, not only internal consistency.
- **Determinism:** stream keys come from `(domain signature, start position,
  sample index, run seed)` — never from global ids or iteration order.

## History

- **2026-11-29 — stripped to the paper.** Removed from `main`: source term `f`,
  wall flux `h`, affine local operators, the disturbance split `φ = U·x + ψ`,
  the gradient estimator and mirror balls, replicate error bars, cubic interface
  interpolation, co-vertex domains, the `wods-wind` crate (RK4 streamlines), the
  `urban` and `streamlines` CLI commands, and the `viz/` interactive pages.
  `wods-solver` was rewritten around piecewise-constant panels with exit
  binning, masking and the per-tile `ε/T`, as in §4.2 and §6.1–6.2.
  All of that is preserved on the `extensions` branch, at commit `b925450`.
- **2026-11-30 — stratified start sampling (open item 1, closed).** Interface
  panel starts are drawn by jittered stratification across the panel, with
  rejection of starts that fall in an obstacle or inside the ε-shell, as in
  §6.2. A row is now the panel's average rather than its midpoint's value,
  which is what makes the piecewise-constant unknown the panel's `L²`
  projection. Interior collocation points stay single points: they are
  evaluation points rather than unknowns, and the velocity differences between
  neighbours, which needs point values and not cell averages.
  The stream key still comes from the panel centre, so caching and
  reproducibility are untouched, and the jitter is drawn from each sample's own
  stream, so rows stay bitwise independent of thread count.
  **It did not measurably improve accuracy**, and the first single-run
  comparison said it got 15% worse, which was the seed and not the scheme: the
  jitter consumes draws ahead of the walk, so every walk changes. Over eight
  seeds, cylinder `2.26e-2` against `2.16e-2`, laplace `1.39e-2` against
  `1.43e-2`, standard error of the mean about `1.3e-3`. The change is in
  because it is what the paper does, not because it paid off here.
- **F2 (closed):** the replicate error-bar doc comment was corrected before the
  strip; the error bars themselves are now branch-only.
