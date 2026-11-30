# The paper, mapped to this code

**The paper.** Clément Jambon, Mohammad Sina Nabizadeh, Mina Konaković Luković,
*Walk on Decomposed Subdomains: A Hybrid Monte Carlo–Deterministic Solver for
Elliptic PDEs*, ACM Transactions on Graphics 45(4), Article 132, July 2026.
[doi:10.1145/3811340](https://doi.org/10.1145/3811340) ·
[project page](https://clementjambon.github.io/wods). Open access under CC BY 4.0.
The PDF is expected at `wods.pdf` in the repo root and is git-ignored; download
it separately.

This workspace implements the method the paper describes, in the homogeneous
case it treats (`Δu = 0`, prescribed values on the outer boundary, zero-flux
walls), and nothing beyond it. This file says where each part of the paper
lives, and lists the places where the implementation still differs.

## Glossary

The code keeps its own names for two of the paper's objects.

| The paper | This code | Note |
|---|---|---|
| subdomain Ω\_i | **tile** | always a rectangle from a regular grid |
| interface (artificial Dirichlet boundary) | **interface edge**, `GridEdge` with `EdgeKind::Interface` | absorbing for walks inside a tile |
| co-edge subdomain Ω̃\_e | **co-edge domain**, `DomainKind::CoEdge(e)` | the two tiles sharing edge `e` |
| panel Γ\_j | **panel**, `Panel` | piecewise constant, `B` per edge |
| collocation point z\_j | the panel's `centre` | |
| local solution operator H\_i | `TiledSolver::interior_operator` | `B²` rows over `4B` outline panels |
| co-edge operator H̃\_k | the rows tabulated in `TiledSolver::solve` | one row per panel on the shared edge |
| transition matrix `P`, blocks `Q`, `R` | `P` and `b` in `(I − P) u = b` | `b` is `R·g`: the mass that landed on prescribed panels, times their values |
| `B` (panels per axis) | `LayoutConfig::panels` | |
| `T` (tiles per axis) | `LayoutConfig::nx`, `::ny` | |
| `S_pp` (samples per point) | `SolverConfig::samples_per_panel` | |
| `N = T × B` (effective resolution) | `tiles * panels` | the grid `interior_field` reports on |

## Section by section

| Paper | What it says | Here |
|---|---|---|
| §3, Fig. 5 | Mixed Dirichlet–Neumann BVP; non-overlapping decomposition; tile boundaries split into physical and artificial parts | `Scene`, `Layout`, `EdgeKind` (`crates/wods-solver/src/layout.rs`) |
| §4.1, Eq. 2–4 | The boundary integral equation; WoS from a disc, WoSt from a star; the kernel is the solid angle, so sampling is weight-free | `crates/wods-mc/src/walk.rs`: `sample_direction`, `first_passage` |
| §4.1 | Star radius capped below the nearest silhouette point | `Boundary::silhouette_distance`, `Boundary::ray_neumann` (`crates/wods-geom/src/boundary.rs`) |
| §4.2, Fig. 8 | A walk's exit point samples the Poisson kernel; **bin exits into panels** to tabulate the operator; rows are first-exit distributions | `estimate_transition` (`crates/wods-mc/src/transition.rs`) with `DomainExitMap` (`layout.rs`) |
| §4.2, Fig. 7 | Neumann boundaries make the Poisson kernel rough, bounding how well piecewise-constant panels represent it | the bias this causes is real here too, and is the method's accuracy floor |
| §5.1, Fig. 9 | Absorbing Markov chain; `(I − Q) u_T = R g`; fundamental matrix; `L = I − P` is the finite-difference Laplacian in 1D | `solve_system` (`crates/wods-solver/src/lib.rs`), sparse LU with a residual check |
| §5.2 | Co-edge cover: each interface lies in the interior of one co-edge domain, so its panels have a well-defined exit distribution | `DomainKind::CoEdge`, `Layout::co_edge_domain`; test `unknown_panels_are_interior_to_their_co_edge_domain` |
| §6.1, Fig. 10 | `T × T` tiles, `B` panels per axis, `4B` boundary and `B × B` interior collocation points, `N = T · B` | `LayoutConfig`, `Layout::interior_points` |
| §6.2 | Invalid panels masked, stray hits remapped to the nearest valid panel, rows stochastic | `Layout::is_valid`, `DomainExitMap::map`; test `collocation_points_in_obstacles_are_masked` |
| §6.2 | `ε` rescaled per tile (`ε/T`), without which small tiles absorb walks immediately | `SolverConfig::local_walk` |
| §6.3, Fig. 11 | The `N = T × B` trade-off between a large sparse system and large local operators | exposed as `nx`/`ny` and `panels`; **not benchmarked across the range** |
| §7, Fig. 3 | Local geometry edits re-tabulate only the affected operators | `cache` module; `crates/wods-solver/tests/cache.rs` |
| §7, Fig. 4 | Potential flow with Dirichlet values interpolated along the horizontal axis, streamlines traced on the computed field | `wods wind` (`crates/wods-cli/src/wind.rs`), one obstacle rather than a city; test `uniform_stream_past_a_cylinder` |
| App. A | WoS/WoSt trajectories sample the Poisson kernel (martingale + optional stopping); hit counting is unbiased for panel mass | relied on, not re-proved |
| §6.2 | Walk starts drawn by stratified sampling across each interface panel, with rejection of starts outside the subdomain | `StartRegion::Segment`, `Layout::unknown_region`, `tabulate` |
| App. E | Alternative masking that keeps partially covered panels | **not implemented**; the simple masking of §6.2 is what runs |

## Where this still differs from the paper

Three deviations, all recorded rather than hidden.

1. **Rows are checked, not renormalised.** The paper renormalises each row of
   `P` to sum to one, to absorb floating-point drift. Because exits are counted
   and every walk lands in exactly one panel, rows here sum to one by
   construction; `tabulated_rows_are_probability_distributions` asserts it to
   `1e-12` instead.
2. **Rectangular tilings are allowed.** The paper uses `T × T`; `nx × ny` works
   here, and `ε` is divided by `max(nx, ny)`.
3. **No benchmark suite.** The paper's convergence study across `T` and `B`
   (Fig. 11, 13) and its comparisons against WoSt, FEM and FDM at matched
   resolution are not reproduced. What exists is correctness testing against
   closed-form solutions, not a performance claim.

## What is verified

All in `crates/*/tests/`, run with `cargo test --workspace`.

| Property | Test |
|---|---|
| WoS on the unit square, WoSt past a cylinder, against closed forms | `wos_laplace_unit_square`, `wost_flow_past_cylinder` |
| Monte Carlo error falls like `1/√S` | `error_shrinks_like_one_over_sqrt_n` |
| Bitwise reproducibility across thread counts | `bitwise_deterministic_across_thread_counts` |
| Silhouette rules: convex corners, ambiguous sides, walls at any distance | `crates/wods-geom/src/boundary.rs` unit tests |
| Every tabulated row is a probability distribution (`P ≥ 0`, sums to 1) | `tabulated_rows_are_probability_distributions` |
| Decomposed solve against the exact solution, square and cylinder | `laplace_matches_exact`, `cylinder_matches_exact_and_untiled` |
| Decomposed solve against untiled Walk on Stars on the same geometry | `cylinder_matches_exact_and_untiled` |
| Panels inside or near obstacles are masked; valid ones are not | `collocation_points_in_obstacles_are_masked` |
| Exits bin to the containing panel, and remap off masked ones | `exit_map_bins_to_the_containing_panel` |
| Error falls with the sample count | `error_shrinks_with_samples` |
| The wind solve is symmetric in `y` and antisymmetric in `x`, as its data is | `uniform_stream_past_a_cylinder` |
| Edits recompute exactly the affected domains, bit-identically | `crates/wods-solver/tests/cache.rs` (7 tests) |

Measured, at 512 walks per panel: panel RMSE `1.1e-2` on the unit square
(`T = 3`, `B = 8`) and `2.4e-2` on the cylinder (`T = 4`, `B = 8`), against
potentials of order 1 and 2.5 respectively.

## Open gaps

* **Stratified sampling is in, but its benefit is unmeasured.** Interface
  panel starts are now stratified across the panel as in §6.2, which is what
  the paper does. Averaged over eight seeds it changes nothing that can be
  resolved: cylinder RMSE `2.26e-2` against `2.16e-2` for centre starts,
  laplace `1.39e-2` against `1.43e-2`, with a standard error of the mean near
  `1.3e-3` either way. That is the same noise floor that hides the
  discretisation bias below, so a single run comparing the two schemes is
  measuring its seed, not its scheme.
* **The discretisation bias has not been isolated.** At practical sample counts
  the error is Monte Carlo noise, not panel bias: on a linear solution the
  panel RMSE stays near `4e-3` from `B = 2` to `B = 16` at 16k walks per
  panel, which is exactly the noise floor `σ/√S`. So the panel bias is *below*
  `4e-3` there, but its size and its scaling in `B` remain unmeasured.
  `error_shrinks_with_samples` records what is actually known.
* **The minimum star radius** (`WalkConfig::min_star_radius`, `1e-4 ×` the
  domain diagonal) can admit a silhouette point into the star, which is a
  biased configuration. It exists so walks do not stall at concave corners.
  Its bias has never been measured in isolation.
* **No independent reference beyond closed forms.** There is no FEM, FDM or
  boundary-element comparison, so nothing here supports a claim about relative
  accuracy or speed.
* **Velocity is differenced, not estimated.** `wods wind` takes `∇φ` by central
  differences on the collocation grid, as the paper does for its streamlines,
  so it amplifies the field's Monte Carlo error. Measured on the circle, that
  error tracks the sample count and is insensitive to how the resolution is
  reached — but the two routes to a given `N` are not equal. At `N = 128` and
  512 walks per panel, `T = 16, B = 8` gives median `|Δv| = 1.0e-1` against
  `1.6e-1` for `T = 8, B = 16`, at the same potential accuracy (`1.8e-2` both
  ways); at 4096 walks it is `5.6e-2` against `7.1e-2`. Prefer tiles over
  panels, at the cost of a larger interface system. (A Monte Carlo gradient
  estimator is not in the paper; one is on the `extensions` branch.)
* **2D only**, as in the paper's experiments.

## Not in this repo

The `extensions` branch carries earlier work that went beyond the paper: source
terms `f ≠ 0`, non-zero Neumann flux `h`, affine local operators, the
disturbance split `φ = U·x + ψ`, a gradient estimator with mirror balls,
replicate error bars, cubic interface interpolation, RK4 streamlines, and the
Helsinki urban pipeline with its interactive pages. `docs/walkthrough/` derives
several of those; see its README for which parts describe code that is only on
that branch.
