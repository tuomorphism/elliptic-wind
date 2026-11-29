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
- **Blog figures:** `blog/figures/` generates eleven SVGs for a written
  explainer — seven schematic, four from real solver output (`blog/README.md`).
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

## Open items, in order

1. **Stratified start sampling.** The paper draws walk start points by
   stratified sampling *within* each panel (§6.2); this code starts every walk
   at the panel centre. That makes the collocation bias first-order in the panel
   width instead of averaged over it. It is the largest remaining gap between
   this implementation and the paper, and it is a contained change to
   `TiledSolver::solve` / `tabulate`: draw `samples_per_panel` start points
   inside the panel instead of reusing its centre, keeping the stream key tied
   to the panel so determinism survives.
2. **Isolate the discretisation bias.** At practical budgets the error is Monte
   Carlo noise, not panel bias: on a linear solution the panel RMSE stays near
   `4e-3` from `B = 2` to `B = 16` at 16k walks per panel, which is the noise
   floor. To see the bias, either push the sample count far higher on a small
   scene or average many seeds. Until then nothing can be said about how the
   error scales in `B`, which is the paper's central accuracy claim (Fig. 13).
3. **G1: the minimum star radius.** `WalkConfig::min_star_radius` (`1e-4 ×`
   diagonal) can admit a silhouette point into the star, which is the biased
   configuration the silhouette rule exists to prevent. Never measured in
   isolation.
4. **Benchmarks.** No FEM/FDM/WoSt comparison at matched resolution, and no
   sweep of the `N = T × B` trade-off (§6.3). Nothing here supports a relative
   performance claim.
5. **Appendix E masking.** The paper offers an alternative that keeps panels
   only partially inside the domain; the simple masking of §6.2 is what runs
   here, and the field-error figure shows the error concentrating exactly where
   the wall cuts the panels.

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
- **F2 (closed):** the replicate error-bar doc comment was corrected before the
  strip; the error bars themselves are now branch-only.
