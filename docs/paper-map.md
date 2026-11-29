# The paper, mapped to this code

**The paper.** Clément Jambon, Mohammad Sina Nabizadeh, Mina Konaković Luković,
*Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for
Elliptic PDEs*, ACM Transactions on Graphics 45(4), Article 132, July 2026.
[doi:10.1145/3811340](https://doi.org/10.1145/3811340) ·
[project page](https://clementjambon.github.io/wods). Open access under CC BY 4.0.
The PDF is expected at `wods.pdf` in the repo root and is git-ignored; download
it separately.

This file answers two questions: where each part of the paper lives in this
workspace, and where this workspace deliberately does something else. For the
derivations behind both, see `docs/walkthrough/` (six PDFs); for the prior-art
survey behind the extensions, `docs/research/novelty-review.md`.

## Glossary

The code was written with its own names for some of the paper's objects. Nothing
is renamed in code — the mapping is here instead.

| The paper | This code | Note |
|---|---|---|
| subdomain Ω\_i | **tile** | `Layout`, always a square from a regular grid |
| interface (artificial Dirichlet boundary) | **interface edge**, `GridEdge` | absorbing for walks inside a tile |
| co-edge subdomain Ω̃\_e | **co-edge domain**, `DomainKind::CoEdge` | the two tiles sharing an edge |
| — (not needed; see below) | **co-vertex domain**, `DomainKind::CoVertex` | the 2×2 tiles around a grid vertex |
| panel Γ\_j (piecewise constant) | **span** + **nodes** | a span is the part of an interface inside Ω; nodes carry the unknowns |
| collocation point z\_j | **node**, `Node`, `NodeRef` | node values are interpolated, not binned |
| local solution operator H\_i | the tile walk in `TiledSolver::evaluate` | not tabulated; see departure 3 |
| co-edge operator H̃\_k | a **row** of `P`, from `estimate_transition` | one row per node |
| transition matrix `P`, blocks `Q`, `R` | `P` and `b` in `(I − P) u = b` | `b` folds in `R·g` and the affine offset |
| B (panels per axis) | `LayoutConfig::node_spacing` | a length, not a count |
| T (tiles per axis) | `Layout::nx`, `Layout::ny` | |
| S\_pp (samples per point) | `samples_per_replicate × replicates` | |

## Section by section

| Paper | What it says | Here |
|---|---|---|
| §3, Fig. 5 | Mixed Dirichlet–Neumann BVP; non-overlapping decomposition; tile boundaries split into physical and artificial parts | `Scene`, `Layout`, `EdgeKind` (`crates/wods-solver/src/layout.rs`) |
| §4.1, Eq. 2–4 | The boundary integral equation; WoS from a disc, WoSt from a star | `crates/wods-mc/src/walk.rs`: `sample_direction`, `first_passage`, `walk`; walkthrough part 1 |
| §4.1 | Star radius capped by the nearest silhouette point | `Boundary::silhouette_distance`, `Boundary::ray_neumann` (`crates/wods-geom/src/boundary.rs`) |
| §4.2, Fig. 8 | A walk's exit point samples the Poisson kernel; bin exits into panels to tabulate the operator | `estimate_transition` (`crates/wods-mc/src/transition.rs`) + `DomainExitMap` (`layout.rs`) — interpolated, not binned |
| §4.2, Fig. 7 | Neumann boundaries make the Poisson kernel rough, which bounds how well panels can represent it | observed, not measured here; gap G2 |
| §5.1, Fig. 9 | Absorbing Markov chain; `(I − Q) u_T = R g`; fundamental matrix; `L = I − P` is the finite-difference Laplacian in 1D | `solve_system` (`crates/wods-solver/src/lib.rs`, sparse LU with a residual check) |
| §5.2 | Co-edge cover: each interface lies in the interior of one co-edge domain | `DomainKind::CoEdge`, plus `CoVertex` (departure 5) |
| §6.1, Fig. 10 | T×T tiles, B panels per axis, N = T·B; invalid panels masked | `LayoutConfig`, `build_spans` (departure 2) |
| §6.2 | ε-shell rescaled per tile (ε/T) | **not done**: one ε per `Boundary`, scaled by that boundary's diagonal (`WalkConfig::for_scale`). Harmless at 20 m tiles in a 270 m box; wrong for very fine tilings. Walkthrough part 1 |
| §6.3, Fig. 11 | The N = T×B trade-off between a large sparse system and large local operators | exposed as `--tile` and `--spacing` on `wods urban`; not benchmarked across the range |
| §7 | Tabulation reuse under local geometry edits | `cache` module; `crates/wods-solver/tests/cache.rs` |
| App. A | WoS/WoSt trajectories sample the Poisson kernel (martingale + optional stopping) | relied on, not re-proved; walkthrough part 1 |
| App. E | Alternative to panel masking, keeping partially covered panels | the span construction is our version of this (departure 2) |

## Where this code departs from the paper

Five departures, each with its cost. The first two are accuracy trades, the
third a cost trade, the last two fill gaps the paper's discretisation avoids.

1. **Cubic interface interpolation instead of piecewise-constant panels.**
   `DomainExitMap::interpolate` uses Lagrange weights over the four nearest
   nodes, so the local interpolation error is `O(s⁴)` instead of `O(s²)`.
   *Cost:* the weights go negative between nodes, so rows of `P` are no longer
   probability distributions. That forfeits the paper's Markov-chain reading,
   the invertibility argument for `I − P`, and the error bound
   `|e_i| ≤ (N·1)_i · max|τ|` — all of which need `P ≥ 0`. Measured: linear
   interpolation showed a one-sided bias that cubic removed. Open as gap G2.
   Walkthrough part 3; tests `exit_maps_reproduce_cubics`,
   `exit_maps_reproduce_linear_functions`.
2. **Spans instead of masked panels.** Where a wall crosses an interface, the
   span ends at a node nudged `wall_offset` (1e-6 × diagonal) into the domain;
   every piece of an interface longer than `2·wall_offset` is kept. The paper
   masks panels whose collocation point falls inside an obstacle and remaps
   hits to the nearest valid panel, which its App. E notes can drop panels near
   fine features. Walkthrough part 3; test `spans_split_at_obstacle_walls`.
3. **Per-query tile walks instead of a tabulated interior operator.** The paper
   stores a `B²×4B` matrix per tile and evaluates by matrix–vector product.
   Here, `TiledSolver::evaluate` runs walks in the query point's tile with the
   solved node values interpolated on its outline. Cheaper, and needs no
   interior grid; dearer for dense output on a fixed grid.
4. **Co-vertex domains.** A grid vertex lies *on* the outline of every co-edge
   domain touching it, so the first-exit identity cannot be applied to it from
   there. Each interior vertex therefore gets the 2×2 tiles around it as its own
   domain. The paper never needs this: its collocation points are panel centres,
   which never land on a corner.
5. **Replicate error bars.** Rows are split into `R` disjoint-stream
   replicates and the spread of the single-replicate solutions becomes a
   standard error. The paper reports RMSE against references instead. This is
   classical sectioning, with its known caveat — see the crate docs on
   `wods-solver` for what the bars do and do not cover.

## Extensions beyond the paper

The paper restricts itself to `f = 0` and `h = 0` and names the general case as
future work. These are ours, and the novelty review assesses each one against
prior art.

| Extension | Where | Status |
|---|---|---|
| **Source term `f`** (`-Δu = f`), sampled from the disc's Green's function with `ρ = r√(U₁U₂)` and weight `r²/4` | `walk.rs` `first_passage`; `estimate_point` | derived and tested (`wos_poisson_unit_square`, `poisson_matches_exact`); walkthrough part 2 |
| **Wall flux `h`** (`∂u/∂n = h`), the `∫ G_B h` term on visible walls | `walk.rs`; `FluxField` | derived; tested (`channel_with_wall_flux`); **finding F1 open** — the visibility test is missing, see below |
| **Affine local operators**, i.e. the offset that `f` and `h` add to each interface row | `b` in `estimate_transition` / `solve_system` | the research contribution the planned short paper is built on |
| **Disturbance split** `φ = U·x + ψ`, needing `h = -U·n` | `crates/wods-cli/src/urban.rs` (default; `--direct` solves `φ`) | σ lower by 2.2–4× on measured scenes; walkthrough part 6; test `tiled_disturbance_cylinder` |
| **Gradient estimator** `∇u`, from differentiating the disc representation, with antithetic pairs | `crates/wods-mc/src/gradient.rs` `estimate_gradient` | derived and tested (`harmonic_gradient_on_square`, `cylinder_velocity`); walkthrough part 5 |
| **Mirror balls**: Schwarz reflection in a straight wall, to keep the gradient ball large near walls | `gradient.rs` `mirror_ball_at` | 4–14× in a channel, ~1.6× on real footprints; test `mirror_ball_near_a_straight_wall` |
| **Streamlines and flow diagnostics** (RK4, divergence, vorticity) | `crates/wods-wind` | entirely ours |

## Known gaps

Carried here so the mapping is honest; `docs/status.md` tracks them as work items.

* **F1 — wall-flux visibility.** A flux sample `z` must be visible from `x`; it
  currently is not checked, so hidden back faces contribute with the wrong sign.
  Affects every scene with `h ≠ 0` and thin geometry, which includes the
  published Helsinki fields. `crates/wods-mc/src/walk.rs`; evidence in
  `crates/wods-mc/examples/flux_visibility.rs`.
* **G1 — minimum star radius.** The `r_min` clamp (1e-4 × diagonal) can admit a
  silhouette point, which is exactly the biased case. Measured once on a thin
  slab and found within noise; never measured on the Helsinki footprints, whose
  edges are short (median 4 m).
* **G2 — no invertibility proof for cubic `P`** (departure 1). Every system so
  far has solved with residual below 1e-9.
* **G3 — no independent reference for the urban scenes.** All current checks are
  internal (divergence, vorticity, wall-normal fraction, direct-vs-disturbance
  agreement). A panel/BEM or FEM solve of the three-building scene would give a
  real error figure.
