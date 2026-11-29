# SPEC.md — WoDS Elliptic & Urban Wind Solver (Rust)

> **Scope note (2026-11-29).** This is the original build contract, and it is
> wider than what `main` now implements. `main` implements the WoDS paper only:
> `Δu = 0` with zero-flux walls, no gradients, no streamlines, no urban wind
> pipeline. The urban application described below, and the `wods-wind` crate it
> calls for, live on the `extensions` branch. See `docs/paper-map.md` for what
> `main` does and `docs/status.md` for why.

## 1. Objective & Scope
Build a high-performance, reproducible Rust solver implementing **Walk on Decomposed Subdomains (WoDS)** for 2D/2.5D elliptic boundary value problems (Laplace, Poisson, and mixed Dirichlet/Neumann problems), with an application pipeline for steady potential/pressure wind fields and streamlines around 2D/2.5D building footprints (such as Helsinki city blocks).

### Non-Goals for v1
* Do not build a full 3D turbulent RANS/LES Navier–Stokes engine in v1. Keep the PDE core strictly focused on elliptic subproblems (potential flow $\nabla^2 \phi = 0$ and/or pressure-projection Poisson solves $\nabla^2 p = f$ with zero-normal-flux Neumann obstacles and prescribed Dirichlet inflow/outflow/outer boundaries).
* Do not over-engineer generic graph, ECS, or trait abstractions before numerical correctness and convergence tests pass.

---

## 2. Mathematical & Algorithmic Contract
1. **Domain & Tiling:**
   * Partition the bounding domain $\Omega$ into regular non-overlapping subdomains (tiles) $\{\Omega_i\}$ separated by interfaces.
   * Treat physical Dirichlet boundaries as absorbing exits, interior obstacles/walls as Neumann (zero-normal-flux) boundaries, and tile interfaces as local exit boundaries during intra-tile local operator estimation.
2. **Local Walk Estimators (WoS / WoSt):**
   * **Dirichlet / absorbing steps (Walk on Spheres):** At interior point $x$, compute distance $r$ to the nearest absorbing boundary (physical Dirichlet boundary or tile interface). Sample uniformly on $\partial B_r(x)$ until within an $\varepsilon$-shell of an absorbing boundary (or a Neumann boundary when using WoSt).
   * **Neumann boundaries (Walk on Stars):** Near Neumann obstacle segments/walls, use star-shaped neighborhoods / reflection rules consistent with zero normal derivative ($\partial_n u = 0$), while stopping when hitting absorbing tile interfaces or global Dirichlet boundaries.
   * **Source term (Poisson):** Support interior source/divergence evaluation along walk steps when $f \neq 0$.
3. **Co-Edge Subdomains & Global Interface System:**
   * Define overlapping **co-edge subdomains** straddling shared tile interfaces.
   * Place collocation nodes along interfaces and estimate transition probabilities/weights from collocation points across co-edge domains to neighboring interfaces or Dirichlet boundaries, forming an absorbing Markov chain / sparse linear system.
   * Solve the sparse linear system globally for interface values, then evaluate interior query points in parallel using local first-passage / Poisson kernel estimates.
4. **Caching & Local Edits:**
   * Key cached local tile and co-edge operators by local geometry + boundary condition hash so moving, adding, or removing a building or obstacle only invalidates and recomputes affected tiles/co-edges.

---

## 3. Workspace Structure & Stack
Organize as a Cargo workspace with clear separation of concerns:

* `wods-geom`: 2D/2.5D primitives (`Vec2`, segments, polygons, spatial acceleration/BVH or grid), signed/unsigned distance-to-boundary queries, ray/segment intersection, and GeoJSON/WKT/OBJ/CSV loaders for building footprints (e.g., Helsinki ETRS-GK25 / local meter coordinates).
* `wods-mc`: Reproducible RNG (`rand_xoshiro` `Xoshiro256PlusPlus`), WoS and WoSt walkers, intra-tile local solution operators, and co-edge interface transition estimators parallelized with `rayon`.
* `wods-solver`: Collocation point layout, sparse matrix assembly (`sprs` or `faer`), linear solver wrapper, and cached operator store.
* `wods-wind`: Gradient/velocity field evaluation ($\mathbf{u} = \nabla \phi$ or $-\nabla p$), RK4 streamline integration, and vorticity/divergence diagnostics.
* `wods-cli`: CLI binary (`clap`) running benchmark scenes, emitting PNG/PPM heatmaps, streamline SVG/JSON exports, and JSON timing/error/variance reports.

### Preferred Crates
* `glam` (2D/3D math)
* `rayon` (data parallelism)
* `rand` + `rand_xoshiro` (deterministic parallel RNG)
* `faer` or `sprs` (sparse linear algebra)
* `serde` + `serde_json`
* `clap`
* `image`

Avoid heavy external C/Fortran dependencies unless strictly needed.

---

## 4. Coding Rules for the Assistant
* **Math & conventions first:** Before writing implementation code for a module, write a concise doc-comment specifying coordinates, signs, boundary tolerances ($\varepsilon$), normal conventions, and discrete indexing.
* **Determinism & no global mutable state:** Every stochastic routine must accept an explicit RNG stream or deterministic seed derived from `(tile_id, sample_index, run_seed)` so multi-threaded runs are bitwise/statistically reproducible.
* **Explicit invariants & error handling:** Use `Result` with `thiserror` or `anyhow` for I/O, degenerate geometry, and solver failures; never silently swallow NaNs, non-finite values, or singular/divergent linear solves.
* **Incremental vertical slices:** Implement and test one stage at a time—do not wire unverified modules into end-to-end pipelines before unit and convergence tests pass.
* **Performance hygiene:** Avoid per-walk heap allocations inside hot Monte Carlo loops; preallocate buffers, reuse scratch state, and benchmark before optimizing.

---

## 5. Verification & Acceptance Criteria
Every milestone must include tests before moving on:

1. **Analytic / Reference Convergence Tests:** On a square/disk with known harmonic or Poisson solutions (and known Neumann obstacle cases), verify error decreases as samples/collocation points increase and matches a fine grid or plain WoS reference within Monte Carlo standard error.
2. **Partition / Interface Consistency Tests:** Verify that tiled WoDS (with co-edge coupling) agrees with untiled WoS on identical boundary conditions within statistical tolerance.
3. **Incremental Edit Tests:** Modify a single building/obstacle polygon and verify that only intersecting tiles/co-edges recompute while untouched tile caches remain valid and produce the same result as a full rebuild.
4. **Urban Wind Smoke Test:** Run on a small sample of building footprints (e.g., 5–20 blocks) with uniform inflow/outflow and no-flux building walls, confirming zero penetration inside building interiors, finite velocities outside, and smooth streamlines.
