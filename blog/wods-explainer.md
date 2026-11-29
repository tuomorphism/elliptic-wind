---
title: "Walk on Decomposed Subdomains"
description: ""
date: 2026-11-29
draft: true
---

<!--
SCAFFOLD ONLY — the prose is yours to write.

Headings below are a suggested order, not a commitment; the figures exist and
are regenerable (see blog/README.md). Each section carries a comment block with
the facts, numbers and sources that section needs, so the writing does not
require re-reading the paper. Everything in those blocks is checked against the
paper PDF or against this repo's own output; the source is named either way.

Figure paths assume the markdown and `figures/` ship together. If the site
wants a different asset root, pass `--out` to the generators.
-->

## Why elliptic problems are hard to solve on messy geometry

<!--
Facts:
- Elliptic BVPs model heat conduction, electrostatics, path planning, steady
  potential flow. Paper §1.
- Two families, two failure modes: FEM/FDM need meshing and show substantial
  bias at coarse resolution; grid-free Monte Carlo (WoS/WoSt) needs no mesh but
  pays in variance, worst when Neumann boundaries dominate. Paper §1, Fig. 2.
- The paper's framing: slow convergence is inherent to point-wise, iterative,
  uncorrelated estimators, not to the global structure of the problem. §1.
-->

## The headline result

<!--
Warehouse teaser (paper Fig. 1), equal Monte Carlo sample budget:
  Walk on Stars   10,997 s   RMSE 0.036   avg 635 steps per walk
  WoDS                9.7 s  RMSE 0.008   avg  16 steps per walk
  (paper's own summary: >3 hours vs 9.7 s, 4.5x lower error)
  Parameters: T = 128, B = 8, 1000 samples per panel, S_pp = 109.

Matched-resolution benchmark (paper Fig. 2):
  WoSt  N=96,  S_pp=592            RMSE 0.0123   DoFs n/a
  WoDS  T=12, B=8, S_pp=592        RMSE 0.0066   DoFs 1669
  FEM                              RMSE 0.0121   DoFs 1695

Microstructure (paper Fig. 18; rows are homogenization / WoSt / ours / FEM):
  homogenization  RMSE 0.1147  0.92 s  DoFs 9
  WoSt            RMSE 0.0151   665 s
  WoDS            RMSE 0.0030  ~3.0 s  DoFs 3584
  Also quoted in §7: 43x fewer walk steps, 3x error reduction (Fig. 15).

City figure (paper Fig. 4): T = 96, B = 8, 2500 samples per panel, 23.2 s.
Dirichlet data there is 0 on the left, 1 on the right, interpolated along x.
-->

## A walk is a fair game

![A random walk reaching the boundary, beside the sequence of values it stands on](figures/fair-game.svg)

<!--
Caption TODO.

The chain of reasoning, all from paper App. A:
1. Mean value property: u(x) is the average of u over any circle inside the
   domain. So for Y uniform on that circle, E[u(Y)] = u(x) — one step is an
   unbiased bet.
2. Iterating makes M_k = u(X_k) a martingale w.r.t. the walk's filtration
   (App. A, step 3, Eq. 19).
3. The walk stops on the Dirichlet boundary where u = g is known. Optional
   stopping gives u(x0) = E[u(X_T)] = E[g(X_T)] (Eq. 20).
4. Requirements: u bounded, T integrable. In practice an eps-shell is needed
   for almost-sure termination, which introduces an O(eps·|grad u|) bias;
   E[T] = O(log 1/eps) for WoS in 2D (Binder & Braverman 2012, cited).

What it costs: variance, falling as 1/sqrt(S). Neumann walls make walks long
because a reflecting step makes no progress toward absorption — hence 635
steps per walk in the warehouse.

What the figure shows: left, the walk and the spheres it used; right, the value
sequence, with grey bars for the range each step could land in, centred on the
current value (no drift), ending at g(X_T).
-->

## One identity, two walks

![A sphere step shrinking near a wall, beside a star-shaped step that keeps its radius](figures/sphere-vs-star.svg)

<!--
Caption TODO.

Paper §4.1: the BIE holds for arbitrary A inside the domain and arbitrary C
whose Green's function is known —
  alpha(x) u(x) = integral over dA of P^C(x,z) u(z) dz,
  alpha = 1 inside A, 1/2 on its boundary.
- A = C = B(x,R): the kernel is constant, this is the mean value property, and
  sampling it is Walk on Spheres (Eq. 3).
- A = St(x,R), C = B(x,R): Walk on Stars (Eq. 4). Because x is the centre of
  the disc, P^B(x,z)dz is the solid-angle measure seen from x, so sampling is
  weight-free: uniform direction, ray to the first exit.
- The star radius is capped below the nearest silhouette point, which is what
  keeps shadow edges out of the region. Walkthrough part 1 has the derivation
  and the three bugs this rule fixed.
-->

## The reframing: an exit point is a sample of the operator

![Walks binned into boundary panels, and the matrix that results](figures/panels-to-operator.svg)

<!--
Caption TODO. This is the hinge of the paper — worth the most words.

Paper §4.2 and App. A:
- Setting g = 1 in u(x) = integral of P(x,z) g(z) dz shows the Poisson kernel
  integrates to 1; it is also non-negative. So P(x,·) is a probability density
  on the Dirichlet boundary: the first-passage density.
- Theorem A.1: the exit point X_T of a WoS/WoSt walk is distributed according
  to exactly that density.
- Therefore every walk yields two things: a number g(X_T), unbiased for THIS
  boundary data; and a location X_T, an unbiased sample of the operator, good
  for any boundary data. Plain WoS averages the first and discards the second.
- Discretise: panels Gamma_j with collocation points z_j, launch S walks from
  each interior point x_i, bin the exits. H_ij approximates the panel mass of
  the kernel (corollary to Theorem A.1: the empirical hit frequency is
  unbiased). Then u = H g is one matrix-vector product.
- Dual reading (Fig. 8, right): rows are first-exit distributions summing to 1;
  columns are harmonic extensions of unit data on one panel.
- Where the bias enters: panels are piecewise constant, and Fig. 7 shows
  Neumann boundaries make the kernel genuinely rough. More samples reduce noise
  in H; they do not refine the panels.
-->

## Cutting the domain into tiles

![A domain cut into tiles, and one tile's boundary classified](figures/decomposition.svg)

<!--
Caption TODO.

Paper §3 and §6.1:
- Non-overlapping decomposition, in practice a T x T grid of square tiles.
- Each tile inherits the physical boundary passing through it; the cuts become
  "artificial" Dirichlet interfaces, absorbing for walks inside the tile.
- Per tile: B panels per axis, so 4B boundary and B x B interior collocation
  points. H_inside : R^(4B) -> R^(B x B), stored as B^2 x 4B. Co-edge operator
  H_coedge : R^(6B) -> R^B, stored as B x 6B.
- Effective resolution N = T x B. All comparisons in the paper are at matched N.
- Tabulation is embarrassingly parallel. Tiles with purely Dirichlet boundaries
  are precomputed and reused; tiles inside holes are skipped; in practice only
  tiles meeting a Neumann boundary need their own operator, so the cost tracks
  boundary complexity rather than area (Fig. 16).
- eps is rescaled per tile (eps/T) so sub-tile detail survives (§6.2). NOTE:
  this repo does NOT do that — see docs/paper-map.md.
-->

## The unknowns live on the interfaces

![An interface edge, first as a tile boundary and then inside its co-edge domain](figures/co-edge.svg)

<!--
Caption TODO.

Paper §3 and §5.2:
- Tile operators need boundary values, but interface values are part of the
  global solution.
- The coupling between interfaces is itself a first-exit problem: instead of
  walking on spheres within the domain, walk from interface to interface.
- The obstruction: an interface is a boundary of both tiles sharing it, so a
  point on it has no exit distribution. Fix: a second, OVERLAPPING cover. The
  co-edge domain for edge e is the union of the two tiles sharing e, so e is
  interior and its exits land on the six surrounding interface segments.
- Design principles for the cover (§5.2): sparse P, and local transitions (no
  artificial long-range jumps). The cover construction is what guarantees the
  transition probabilities are non-negative and sum to one.
-->

## The second walk is discrete, so solve it instead of simulating it

![The one-dimensional absorbing chain and its random-walk Laplacian](figures/chain-to-laplacian.svg)

<!--
Caption TODO.

Paper §5.1:
- States: interface collocation points (transient) plus known boundary panels
  (absorbing). Block form P = [[Q, R], [0, I]] (Eq. 8).
- Value function u(i) = E[g(X_T) | X_0 = i]; conditioning on the first step
  gives the Markov averaging property u = P u on transient states (Eq. 9, 10)
  — the discrete analogue of the martingale.
- Hence (I - Q) u_T = R g (Eq. 11), and where absorption is certain,
  u_T = N R g with N = (I - Q)^-1 the fundamental matrix (Eq. 12). N's (i,j)
  entry is the expected number of visits to transient state j before
  absorption.
- The point: the global solve EXACTLY replaces simulating the discrete walks.
  Deterministic, no added variance. Simulating them would add noise for
  nothing.
- The coda worth making something of: L = I - P, the random-walk Laplacian.
  For the symmetric 1D chain it is the normalized three-point finite-difference
  Laplacian (Fig. 9). So the global system has the structure of a
  finite-difference matrix whose entries were MEASURED on the true geometry
  rather than derived from a Taylor expansion. Note L is generally
  non-symmetric and non-reversible (§8).
- The trade in one line: variance that shrinks like 1/sqrt(S), swapped for a
  fixed resolution-dependent discretization bias that more samples never
  remove.
-->

## The dial: N = T x B

![Three factorizations of the same resolution, from grid-like to operator-like](figures/tile-panel-dial.svg)

<!--
Caption TODO.

Paper §6.3, Fig. 11:
- B = 1, T = N: grid-like. O(N^2) DoFs, minimal Monte Carlo, same asymptotic
  convergence rate as finite differences — but the stencil entries come from
  walks on the true geometry, so it stays geometry-aware and subgrid-accurate.
- T = 1, B = N: pure Monte Carlo, akin to Walk on Stars. No global system, a
  dense storage-heavy operator, O(S_pp^-1/2) convergence per point.
- In between: raising B shifts DoFs from the interior to the interfaces, so the
  system shrinks from O(N^2) to O(N^2/B), at the price of more Monte Carlo
  effort per operator. Same spatial order while B stays small (Fig. 13).
- Trades serial work (the global solve) for parallel work (tabulation).
- Pushing B too far brings back pure-MC variance in Neumann-dominated
  problems, so there is a problem-dependent sweet spot. The paper's scenes use
  B = 8.
-->

## What the operators buy afterwards

<!--
Paper §7 and Fig. 3, 17, 18:
- New boundary data is free: the operators are untouched, only R g changes.
- Local geometry edits stay local: only the affected tiles and their co-edges
  are re-tabulated. Fig. 3 moves warehouse obstacles and re-solves. This is
  what a pure Monte Carlo method cannot do, since every walk may have visited
  the edited region.
- Repeated structure is tabulated once: for a periodic microstructure, one
  interior operator plus one representative two-cell co-edge patch covers an
  arbitrarily large lattice.
- Framing the paper itself offers: an operator-based analogue of
  homogenization. Homogenization collapses a cell to an effective diffusion
  tensor and loses the within-cell field; WoDS keeps it, which is what
  streamline tracing needs (Fig. 19).
-->

## What it does not claim

<!--
From §3, §6.2, §8 and App. E:
- Homogeneous only: f = 0, h = 0. Source terms, non-zero Neumann or Robin, and
  broader elliptic operators are explicitly named as future work (§1, §3).
- The discretization bias is fixed and resolution-dependent; samples do not
  remove it.
- Panel masking can filter panels near fine features at high tiling
  resolution and introduce bias that propagates through the global solve;
  App. E gives an alternative that keeps partially covered panels (used for
  Fig. 4).
- The random-walk Laplacian is non-symmetric, so the symmetric-solver toolkit
  does not simply apply (§8).
- The global solve is the serial stage; everything else is parallel.
- Experiments are 2D. The construction is dimension-agnostic, but a 3D version
  inherits grid-solver scaling.
- Operator representation is point-wise collocation on piecewise-constant
  panels; a smooth functional basis is named as a promising direction, made
  hard by the sharp variation in Poisson kernels under mixed BCs (§8).
-->

## Figures from a working implementation

<!--
These four come from this repo, not from the paper, so they need their own
framing: they show the same mechanisms measured on our scenes. Numbers in the
captions are printed into each SVG by the generator, so they stay in sync.
Regenerate with: python3 blog/figures/from_solver.py
-->

![Absolute error against the number of walks, on three scenes with known solutions](figures/convergence.svg)

<!--
Caption TODO. Source: out/viz.json, from `wods viz`.
Single-domain WoSt point estimates, median over 8 independent seeds, against
manufactured solutions on three scenes (cylinder, laplace, poisson). The dashed
reference has slope -1/2. Reading to make: this is the rate the global solve is
designed to escape.
-->

![Walk lengths in the single-domain solve, with the tiled solve's mean marked](figures/walk-length.svg)

<!--
Caption TODO. Sources: out/viz.json and out/tiled.json.
Histogram of mean steps per walk over the cylinder scene's field points
(single-domain WoSt), with the 4x4 tiled solve's mean marked. This is our
version of the paper's "16 steps versus 635" claim; the numbers are printed
into the figure, so quote them from there rather than from memory.
-->

![Interface nodes of the tiled cylinder scene, sized by standard error](figures/interface-nodes.svg)

<!--
Caption TODO. Source: out/tiled.json, from `wods viz-tiled`.
Where the unknowns actually live: spans on tile interfaces, nodes sized by
their standard error, with grid vertices distinguished (they get their own
co-vertex domain — a departure from the paper, see docs/paper-map.md).
Worth stating what the error bars do and do not cover: Monte Carlo noise in
the solve, to first order; not the interpolation or eps-shell bias.
-->

![Streamlines past three Helsinki building footprints, banded by speed](figures/urban-streamlines.svg)

<!--
Caption TODO. Sources: out/helsinki-block.json, out/streamlines-block.json.

CARRY THESE CAVEATS — do not present this as wind prediction:
- 2D potential flow has no wakes and is symmetric front-to-back around every
  building; all circulations are zero. It is a geometric screen of blockage and
  channelling.
- Finding F1 is open: wall-flux samples are not visibility-tested, so this
  field carries an unmeasured bias near thin, elongated buildings.
- No independent reference solution exists for this scene yet (G3).
- The speed bands diverge about the free stream (1 m/s): blue is sheltered,
  ochre channelled.
-->

## Where to read more

<!--
- The paper: Jambon, Nabizadeh, Konakovic Lukovic, ACM TOG 45(4) Art. 132,
  July 2026, doi:10.1145/3811340. Open access, CC BY 4.0.
  Project page: https://clementjambon.github.io/wods
- Background: Muller 1956 (Walk on Spheres); Sawhney & Crane 2020 (Monte Carlo
  Geometry Processing); Sawhney et al. 2023 (Walk on Stars, the Neumann
  treatment); Miller et al. 2024 (Robin); Doyle & Snell 1984 (Random Walks and
  Electric Networks, the Markov-chain/potential-theory correspondence).
- This implementation: docs/paper-map.md, and docs/walkthrough/ for derivations.
-->
