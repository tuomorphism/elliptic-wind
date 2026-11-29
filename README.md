# elliptic-wind

A Rust implementation of **Walk on Decomposed Subdomains** (WoDS) for 2D
elliptic boundary value problems, extended to non-zero source and Neumann flux
data, with an urban potential-flow pipeline on real building footprints.

WoDS is a hybrid solver: Monte Carlo walks estimate *local* solution operators
on small subdomains, and a deterministic sparse solve couples them across the
whole domain. The walks stay short, and the long-range coupling that makes pure
Monte Carlo noisy becomes linear algebra instead.

```
  -Δu = f      in Ω          Ω = a box minus building footprints
     u = g     on ∂Ω_D       the outer box (absorbing)
 ∂u/∂n = h     on ∂Ω_N       walls (reflecting; n points out of Ω, into the building)
```

**The paper:** Jambon, Nabizadeh and Konaković Luković, *Walk on Decomposed
Subdomains: A Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs*, ACM
TOG 45(4) Art. 132, July 2026 ([doi](https://doi.org/10.1145/3811340),
[project page](https://clementjambon.github.io/wods)). It treats `f = 0`,
`h = 0` and names the general case as future work. **`docs/paper-map.md` maps
every section of the paper to the code, and marks every place this
implementation departs from it or goes beyond it.**

## Layout

| Path | What |
|---|---|
| `crates/wods-geom` | 2D primitives, BVH, boundary and silhouette queries, shapefile loader |
| `crates/wods-mc` | Walk on Stars with source and flux terms, gradients, mirror balls |
| `crates/wods-solver` | Tiles, interface spans and nodes, the sparse interface solve, operator cache |
| `crates/wods-wind` | RK4 streamlines and flow diagnostics on a sampled velocity field |
| `crates/wods-cli` | The `wods` binary |
| `docs/paper-map.md` | Paper ↔ code, departures, extensions, open gaps |
| `docs/walkthrough/` | Six PDFs deriving the solver, each marking what is proven, cited, assumed or only tested |
| `docs/research/` | Prior-art review behind the extensions, and its source notes |
| `docs/status.md` | Where the work stands and what is next |
| `viz/` | Builds the interactive Helsinki Wind Field and Walk Explorer pages |
| `blog/` | Figure generators for a written explainer |
| `SPEC.md` | The original build contract |

## Quick start

```sh
cargo test --workspace                     # unit, analytic and cache tests
cargo build --release -p wods-cli
```

A three-building scene in Helsinki, solved and traced (about 75 s on 8 cores):

```sh
target/release/wods urban data/export_Building --window 570,250,710,370 --margin 40 \
    --tile 20 --spacing 1 --samples 128 --out out/helsinki-block.json --grid 1 --pairs 512
target/release/wods streamlines out/helsinki-block.json --out out/streamlines-block.json \
    --seed-spacing 3 --lattice 15 --step 0.25
```

Other scenes: change `--window` (local metres; `wods footprints data/export_Building`
prints the local origin and extent). `wods urban --direct` solves the potential
`φ` itself instead of the disturbance `ψ`. Full subcommand list: `wods --help`.

Reference scenes with manufactured solutions, used by the pages and the figures:

```sh
target/release/wods viz          # out/viz.json  — single-domain fields, convergence, traces
target/release/wods viz-tiled    # out/tiled.json — a tiled solve: layout, nodes, local walks
```

## What is verified, and what is not

Every estimator is checked against a manufactured or closed-form solution, not
only against itself: Laplace and Poisson on the unit square, flow past a
cylinder, a channel with wall flux, and the tiled solves of each. The cache
tests assert that editing geometry recomputes exactly the affected rows.

The urban scenes are the weak point, and deliberately so:

* **Potential flow has no wakes.** It is symmetric front-to-back around every
  building, and all circulations are zero. Treat the fields as a fast
  geometric screen of blockage and channelling, not as pedestrian wind comfort.
* **Finding F1 is open.** Wall-flux samples are not visibility-tested, so the
  published Helsinki fields carry an unmeasured bias near thin, elongated
  buildings. See `docs/paper-map.md` and `docs/status.md`.
* **No independent reference solution** exists for the urban scenes yet (G3).

## Conventions

* Signs: `-Δu = f`; `∂u/∂n = h` with `n` pointing out of the domain, into the
  building. Obstacle rings are counter-clockwise.
* Determinism: every stochastic routine takes a stream key derived from
  `(domain signature, start position, sample index, run seed)`, so results are
  reproducible and independent of thread count
  (`bitwise_deterministic_across_thread_counts`).
* Validation: check every estimator change against a manufactured solution, not
  only internal consistency.
* Pages: run `node viz/check_page.js <page>` before publishing one.

Generated output (`out/`, `target/`, built figures, the paper PDF) is
git-ignored.
