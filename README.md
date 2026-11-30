# elliptic-wind

Wind around buildings, solved by random walks that never have to cross the city.

![Wind speed past a circle and a square, banded about the free stream](blog/figures/gradient-field.svg)

This is a Rust implementation of **Walk on Decomposed Subdomains** (WoDS), a
2026 method for elliptic boundary value problems. If you came here from the
explainer, **[`blog/wods-explainer.md`](blog/wods-explainer.md)** is that post
and this file is the code underneath it. Start at [Quick
start](#quick-start) to get a picture out, or
[`docs/paper-map.md`](docs/paper-map.md) to see which part of the paper a given
function implements.

## What it solves, and the one idea

```
  Δφ = 0       in Ω          Ω = a box minus obstacles
   φ = g       on ∂Ω_D       the outer box (values prescribed)
∂φ/∂n = 0      on ∂Ω_N       obstacle walls (no flow through them)
```

`φ` is a wind potential; the wind itself is `∇φ`. Solve it and you get a flow
that is divergence-free and irrotational — no wakes, no turbulence, but the
right answer for how a uniform stream is deflected by geometry.

Plain Monte Carlo can solve this pointwise: walk randomly from a point until
you hit the boundary, average the value you land on. It needs no mesh, which is
why it is attractive on messy geometry like a city. But every walk has to travel
the whole way to the boundary, and the variance that comes with that makes it
slow and noisy.

WoDS splits the difference. Cut the domain into tiles. On each small tile, use
Monte Carlo to tabulate a *local solution operator* — a matrix saying how values
on that tile's rim determine values inside it. Then couple the tiles with a
sparse deterministic solve. The walks stay inside one or two tiles, so they are
short; the long-range coupling that made plain Monte Carlo noisy becomes linear
algebra.

The price is a fixed discretisation: tile rims are cut into panels, each
carrying one constant value. That bias does not shrink with more samples, only
with more panels.

**The paper:** Jambon, Nabizadeh and Konaković Luković, *Walk on Decomposed
Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs*, ACM
TOG 45(4) Art. 132, July 2026 ([doi](https://doi.org/10.1145/3811340),
[project page](https://clementjambon.github.io/wods)).

This repository implements that method and only that method: the homogeneous
case the paper treats, with no source term and zero Neumann data. Earlier work
that went further lives on the [`extensions`](#branches) branch.

## Quick start

```sh
cargo test --workspace          # 51 tests: analytic, structural, cache
cargo build --release -p wods-cli
```

**Wind past one obstacle**, which is the paper's §7 setup on a single body.
About 30 s:

```sh
target/release/wods wind --obstacle circle --tiles 16 --panels 8 --samples 8192 \
    --out out/wind-circle.json
python3 blog/figures/flow_net.py --format both     # writes blog/figures/flow-net.{svg,pdf}
```

**Wind through a real city**, 217 merged building footprints from Helsinki, with
a wind that arrives from the south-west and turns toward the east across the
map. A few minutes:

```sh
target/release/wods city data/export_Building.shp --tiles 24 --panels 8 \
    --samples 512 --out out/city.json
python3 blog/figures/city.py --format both
```

`wods --help` lists the rest. [`docs/figures.md`](docs/figures.md) has the full
recipe for every figure in the post.

## What the numbers mean

The commands print diagnostics rather than a single error, because there is more
than one source of error and they do not behave alike.

* **Monte Carlo noise** falls like `1/√S` in the walks per panel. It is what
  dominates at every budget tested here.
* **Panel discretisation** does not fall with `S` at all, only with more panels.
  On these scenes it sits *below* the noise floor, so it has not been measured —
  see open item 1 in [`docs/status.md`](docs/status.md).
* **Box truncation.** Imposing a uniform stream on a *finite* box clamps a
  disturbance that really decays like `1/r`. This does not shrink with the
  budget, so it grows in relative terms as the budget rises: 2.4× the
  discretisation error at the defaults, 11× at `T = 16` with 8192 walks per
  panel. Grow the box and the resolution together.

Velocity comes from central differences on the collocation grid, the same way
the paper traces its streamlines. Two consequences worth knowing:

* **Reach a given resolution with tiles, not panels.** At `N = T × B = 128` and
  512 walks per panel, `T = 16, B = 8` gives median velocity error `1.0e-1`
  against `1.6e-1` for `T = 8, B = 16`, for the same potential accuracy. It is
  not free: the first has twice as many interface unknowns to tabulate.
* **Ignore the wall-adjacent row.** Its stencil goes one-sided across the masked
  cells and reports speeds far above anything in the flow — 4.2 on the square
  against 2.5 one cell further out. Every statistic the commands print excludes
  it.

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

`g` is an arbitrary function, so the boundary data need not be a uniform stream;
`wods city` imposes a veering wind through the same interface.
`TiledSolver::solve_cached` takes an `OperatorCache`, so editing the geometry
re-tabulates only the domains the edit touches.

## Layout

| Path | What |
|---|---|
| `crates/wods-geom` | 2D primitives, BVH, closest-point / ray / silhouette queries, shapefile loader |
| `crates/wods-mc` | Walk on Stars, and the panel-binning tabulation of a local operator |
| `crates/wods-solver` | Tiles, panels, the co-edge operators, the sparse interface solve, the operator cache |
| `crates/wods-cli` | The `wods` binary |
| `blog/` | The explainer and the scripts that draw its figures |
| `data/` | Helsinki building footprints (shapefile) |
| `docs/paper-map.md` | Paper ↔ code, remaining deviations, open gaps |
| `docs/status.md` | Where the work stands and what is next |
| `docs/walkthrough/` | Six PDFs deriving the estimators; see its README for which parts describe branch-only work |
| `docs/research/` | Prior-art review and its source notes |
| `SPEC.md` | The original build contract (wider in scope than this branch) |

## What is verified, and what is not

Every estimator is checked against a closed-form solution, not only against
itself: Laplace on the unit square, flow past a cylinder, the veering inflow,
and the decomposed solve of each, plus a check that the decomposed answer agrees
with untiled Walk on Stars on the same geometry. The structural property the
paper's §5.1 argument needs — every tabulated row is a probability distribution
— is asserted directly. The cache tests assert that editing geometry recomputes
exactly the affected rows, bit for bit.

Not established here: any performance or accuracy claim *relative* to other
methods. There are no FEM/FDM baselines, no convergence study across `T` and
`B`, and the panel discretisation bias has not been separated from Monte Carlo
noise. See the open gaps in [`docs/paper-map.md`](docs/paper-map.md).

## Conventions

* Signs: `Δφ = 0`; walls carry zero flux, with `n` pointing out of the domain,
  into the obstacle. Obstacle rings are counter-clockwise.
* Determinism: every stochastic routine takes a stream key derived from
  `(domain signature, panel position, sample index, run seed)`, so results are
  reproducible and independent of thread count.
* Validation: check every estimator change against a closed-form or
  manufactured solution, not only internal consistency — and over several
  seeds, since at these budgets a single run measures its seed as much as its
  scheme.

Generated output (`out/`, `target/`, built figures, the paper PDF) is
git-ignored, so the figures above need the commands above to appear.

## Branches

`main` is the paper, implemented. The `extensions` branch carries earlier work
that went further — non-zero source and Neumann data, affine local operators,
the disturbance split, gradients with mirror balls, replicate error bars, cubic
interface interpolation, streamlines, and the Helsinki urban pipeline with its
interactive pages.
