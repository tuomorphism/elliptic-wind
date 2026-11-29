# elliptic-wind

A Rust implementation of **Walk on Decomposed Subdomains** (WoDS) for 2D
elliptic boundary value problems.

WoDS is a hybrid solver. Monte Carlo walks estimate *local* solution operators
on small subdomains by binning where they exit; a deterministic sparse solve
then couples those operators across the whole domain. The walks stay short, and
the long-range coupling that makes pure Monte Carlo noisy becomes linear
algebra instead — at the price of a fixed, resolution-dependent discretisation
bias.

```
  Δu = 0       in Ω          Ω = a box minus obstacles
   u = g       on ∂Ω_D       the outer box (absorbing)
∂u/∂n = 0      on ∂Ω_N       obstacle walls (reflecting)
```

**The paper:** Jambon, Nabizadeh and Konaković Luković, *Walk on Decomposed
Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs*, ACM
TOG 45(4) Art. 132, July 2026 ([doi](https://doi.org/10.1145/3811340),
[project page](https://clementjambon.github.io/wods)).

This repository implements that method and only that method: the homogeneous
case the paper treats, with no source term and zero Neumann data.
**`docs/paper-map.md`** maps every section of the paper to the code, lists the
four places the implementation still differs, and states what is verified and
what is not.

## Layout

| Path | What |
|---|---|
| `crates/wods-geom` | 2D primitives, BVH, closest-point / ray / silhouette queries, shapefile loader |
| `crates/wods-mc` | Walk on Stars, and the panel-binning tabulation of a local operator |
| `crates/wods-solver` | Tiles, panels, the co-edge operators, the sparse interface solve, the operator cache |
| `crates/wods-cli` | The `wods` binary |
| `docs/paper-map.md` | Paper ↔ code, remaining deviations, open gaps |
| `docs/walkthrough/` | Six PDFs deriving the estimators; see its README for which parts describe branch-only work |
| `docs/research/` | Prior-art review and its source notes |
| `docs/status.md` | Where the work stands and what is next |
| `blog/` | The explainer's figure, and the prose draft |
| `SPEC.md` | The original build contract (wider in scope than this branch) |

## Quick start

```sh
cargo test --workspace          # 47 tests: analytic, structural, cache
cargo build --release -p wods-cli
```

Two exports, about ten seconds together:

```sh
target/release/wods viz         # out/viz.json   — single-domain fields, convergence, traces
target/release/wods viz-tiled   # out/tiled.json — the decomposed solve: panels, walks, field
```

`viz-tiled` prints what it solved, for example:

```
cylinder: T=4 B=8 N=32, 176 unknown panels, RMSE 2.35e-2, solve 0.1s, field 0.2s
laplace:  T=3 B=8 N=24,  96 unknown panels, RMSE 1.07e-2, solve 0.0s, field 0.0s
```

A wind test — uniform stream left to right past one obstacle, which is the
paper's own city setup (§7: Dirichlet values interpolated along the horizontal
axis) on a single obstacle:

```sh
target/release/wods wind --obstacle circle --out out/wind-circle.json
target/release/wods wind --obstacle square --tiles 16 --panels 8 --samples 8192
```

For the circle the exact exterior potential is known, so the run prices the
finite box separately from the discretisation: imposing `φ = U·x` on the box
clamps a disturbance that really decays like `1/r`. That truncation does not
shrink with the budget, so it dominates as the budget grows — it costs 2.4× the
discretisation error at the defaults and 11× at `T = 16` with 8192 walks per
panel. Enlarge the box and `N` together if you want the exterior answer.

Velocity comes from central differences on the collocation grid, the same way
the paper traces its streamlines. Two consequences worth knowing:

* **Reach a given resolution with tiles, not panels.** At `N = T × B = 128` and
  512 walks per panel, `T = 16, B = 8` gives median velocity error `1.0e-1`
  against `1.6e-1` for `T = 8, B = 16`, for the same potential accuracy. It is
  not free: the first has twice as many interface unknowns to tabulate.
* **Ignore the wall-adjacent row.** Its stencil goes one-sided across the
  masked cells and reports speeds far above anything in the flow — 4.2 on the
  square against 2.5 one cell further out. Every statistic the command prints
  excludes it.

`wods footprints <shapefile>` loads building footprints, merges shared walls and
reports the result; it is a geometry utility, not part of the solve. Full list:
`wods --help`.

## Using the solver

```rust
use wods_geom::{Polygon, Vec2};
use wods_mc::WalkConfig;
use wods_solver::{LayoutConfig, Scene, SolverConfig, TiledSolver};

let obstacles = [Polygon::regular(Vec2::ZERO, 0.5, 128)?];
let g = |p: Vec2| p.x;                       // boundary values on the box
let scene = Scene {
    min: Vec2::splat(-2.0),
    max: Vec2::splat(2.0),
    obstacles: &obstacles,
    dirichlet: &g,
    data_version: 0,                         // bump whenever `g` changes
};
let config = SolverConfig {
    layout: LayoutConfig { nx: 4, ny: 4, panels: 8 },   // T = 4, B = 8
    walk: WalkConfig::for_scale((scene.max - scene.min).length()),
    samples_per_panel: 512,
    run_seed: 42,
};
let solver = TiledSolver::solve(scene, config)?;
let field = solver.interior_field()?;        // per-tile B × B values
```

`TiledSolver::solve_cached` takes an `OperatorCache`, so editing the geometry
re-tabulates only the domains the edit touches.

## What is verified, and what is not

Every estimator is checked against a closed-form solution, not only against
itself: Laplace on the unit square, flow past a cylinder, and the decomposed
solve of each, plus a check that the decomposed answer agrees with untiled Walk
on Stars on the same geometry. The structural property the paper's §5.1 argument
needs — every tabulated row is a probability distribution — is asserted
directly. The cache tests assert that editing geometry recomputes exactly the
affected rows, bit for bit.

Not established here: any performance or accuracy claim *relative* to other
methods. There are no FEM/FDM baselines, no convergence study across `T` and
`B`, and the panel discretisation bias has not been separated from Monte Carlo
noise (it is below the noise floor on the scenes tested). See the open gaps in
`docs/paper-map.md`.

## Conventions

* Signs: `Δu = 0`; walls carry zero flux, with `n` pointing out of the domain,
  into the obstacle. Obstacle rings are counter-clockwise.
* Determinism: every stochastic routine takes a stream key derived from
  `(domain signature, start position, sample index, run seed)`, so results are
  reproducible and independent of thread count.
* Validation: check every estimator change against a closed-form or
  manufactured solution, not only internal consistency.

Generated output (`out/`, `target/`, built figures, the paper PDF) is
git-ignored.

## Branches

`main` is the paper, implemented. The `extensions` branch carries earlier work
that went further — non-zero source and Neumann data, affine local operators,
the disturbance split, gradients with mirror balls, replicate error bars, cubic
interface interpolation, streamlines, and the Helsinki urban pipeline with its
interactive pages.
