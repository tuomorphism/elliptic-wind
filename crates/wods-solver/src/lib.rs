//! `wods-solver`: Walk on Decomposed Subdomains.
//!
//! Pipeline (SPEC §2.3):
//! 1. [`Layout`]: tile grid, interface spans and collocation nodes.
//! 2. For every unknown node, estimate its transition row `u_i = Σ_j P_ij u_j + b_i`
//!    by walks in its co-edge / co-vertex domain ([`wods_mc::estimate_transition`]).
//! 3. Solve `(I − P) u = b` (sparse LU, residual-checked).
//! 4. Evaluate query points by walks in their tile, absorbed on the tile edges
//!    where the solved node values are interpolated.
//!
//! # Error estimate
//! Walks for each row are split into `R` replicates with disjoint streams. The
//! reported node values solve the pooled system; their standard error is the
//! spread of the `R` single-replicate solutions divided by `√R`. Because
//! `u = (I − P)⁻¹ b` is a nonlinear function of the estimated `P` and `b`,
//! this is a *first-order* (linearised) estimate of the variance of the solved
//! values: it propagates the noise in both `P` and `b` through the solve,
//! which a per-row variance would miss. Query points add the walk variance of
//! the final tile walk.
//!
//! What it does **not** cover:
//! * the `O(1/n)` bias of inverting a noisy matrix (`E[Ĝ⁻¹] ≠ G⁻¹`), i.e. the
//!   second-order term the linearisation drops. Plain replicate spread — the
//!   classical *sectioning* estimator — therefore under-covers slightly; the
//!   sectioned jackknife is the standard fix and is not implemented here;
//! * the interpolation bias from representing interface values by a finite set
//!   of nodes, which is deterministic and does not shrink with more walks;
//! * the ε-shell bias of the underlying walks.
//!
//! So the bars describe Monte Carlo noise in the solve, not total error
//! against the true solution. See `docs/walkthrough/part4-error-bars.pdf`.
//!
//! # Determinism and caching
//! Every walk stream is keyed by its domain's signature (a stable hash of the
//! local geometry, boundary data version and settings) and its start position,
//! never by global node ids or query order. Rows are cached per domain in an
//! [`OperatorCache`]; see [`cache`] for what invalidates an entry.
//!
//! # Relation to the paper
//! Jambon et al., *Walk on Decomposed Subdomains*, ACM TOG 45(4) Art. 132
//! (2026). `docs/paper-map.md` holds the full section-by-section mapping and
//! the term glossary; in brief, this crate follows the paper's §3
//! decomposition and its §5 absorbing-chain formulation, and departs from it
//! in four places:
//! * **cubic interface interpolation** instead of piecewise-constant panels.
//!   Local error `O(s⁴)` rather than `O(s²)`, at the cost of the paper's
//!   Markov-chain reading: Lagrange weights go negative, so rows of `P` are no
//!   longer probability distributions and `I − P` has no invertibility proof
//!   (gap G2). Walkthrough part 3;
//! * **spans with wall-offset end nodes** instead of masking panels that fall
//!   inside an obstacle, which the paper's App. E notes can drop panels near
//!   fine features;
//! * **per-query tile walks** instead of a tabulated `B²×4B` interior operator
//!   per tile. Cheaper with no interior grid, dearer for dense output;
//! * **an affine offset** in `b`, carrying the source and wall-flux terms the
//!   paper sets to zero, plus **replicate error bars**. Both are extensions.

pub mod cache;
mod layout;

pub use cache::{DomainOperator, OperatorCache, StableHasher};

pub use layout::{
    Domain, DomainExitMap, DomainKind, EdgeKind, GridEdge, Layout, LayoutConfig, Node, NodeOwner, NodeRef, Span,
};

use faer::linalg::solvers::Solve;
use faer::sparse::{SparseColMat, Triplet};
use std::{collections::HashMap, sync::Arc, time::Instant};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use wods_geom::{GeomError, Polygon, Vec2};
use wods_mc::{estimate_gradient_row, estimate_transition, FluxField, McError, ScalarField, StreamKey, WalkConfig, WalkData};

#[derive(Debug, thiserror::Error)]
pub enum SolverError {
    #[error("invalid layout: {0}")]
    InvalidLayout(&'static str),
    #[error("invalid solver configuration: {0}")]
    InvalidConfig(&'static str),
    #[error(transparent)]
    Geometry(#[from] GeomError),
    #[error(transparent)]
    MonteCarlo(#[from] McError),
    #[error("interface system is singular (is some region cut off from every Dirichlet boundary?): {0}")]
    Singular(String),
    #[error("interface solve inaccurate: residual {residual:.3e} exceeds {tolerance:.3e}")]
    Residual { residual: f64, tolerance: f64 },
    #[error("{count} walks hit max_steps while estimating {what}")]
    Truncated { count: u64, what: &'static str },
    #[error("query point {0:?} is outside the domain")]
    OutsideDomain(Vec2),
}

/// Physical problem: `-Δu = f` in the box minus obstacles, `u = g` on the box,
/// `∂u/∂n = h` on obstacle walls (`h = 0` by default).
#[derive(Clone, Copy)]
pub struct Scene<'a> {
    pub min: Vec2,
    pub max: Vec2,
    pub obstacles: &'a [Polygon],
    pub dirichlet: ScalarField<'a>,
    pub source: Option<ScalarField<'a>>,
    /// Wall flux `∂u/∂n` (outward normal of the domain); `None` = zero flux.
    pub flux: Option<FluxField<'a>>,
    /// Identifies the functions `g`, `f` and `h`, which cannot be hashed. Change
    /// it whenever any of them changes, or cached operators become stale.
    pub data_version: u64,
}

impl Scene<'_> {
    fn walk_data(&self) -> WalkData<'_> {
        WalkData { source: self.source, flux: self.flux }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolverConfig {
    pub layout: LayoutConfig,
    pub walk: WalkConfig,
    /// Walks per replicate per node row.
    pub samples_per_replicate: u64,
    /// Independent replicates (≥ 2) for the error estimate.
    pub replicates: u32,
    pub run_seed: u64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct InterfaceSolution {
    pub positions: Vec<[f64; 2]>,
    /// Pooled-system solution.
    pub values: Vec<f64>,
    pub std_error: Vec<f64>,
    /// `values` from each single-replicate solve.
    pub replicate_values: Vec<Vec<f64>>,
    pub mean_steps: f64,
}

/// Tiled gradient estimate (velocity `u = ∇φ` for potential flow).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct GradientPoint {
    pub mean: Vec2,
    /// Componentwise `sqrt(walk² + interface²)`.
    pub std_error: Vec2,
    pub walk_std_error: Vec2,
    pub interface_std_error: Vec2,
    /// Ball radius at the point (variance grows like `1/radius²`).
    pub radius: f64,
    pub mirrored: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct PointEstimate {
    pub mean: f64,
    /// `sqrt(walk² + interface²)`.
    pub std_error: f64,
    pub walk_std_error: f64,
    pub interface_std_error: f64,
}

/// What a solve recomputed and what it took from the cache.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct SolveReport {
    pub domains: usize,
    /// Domains whose rows were computed in this solve, in node order.
    #[serde(skip)]
    pub computed: Vec<DomainKind>,
    pub reused: usize,
    pub rows_computed: usize,
    pub rows_reused: usize,
    pub walk_seconds: f64,
    pub solve_seconds: f64,
}

pub struct TiledSolver<'a> {
    pub scene: Scene<'a>,
    pub config: SolverConfig,
    pub layout: Layout,
    pub solution: InterfaceSolution,
    pub report: SolveReport,
    settings: u64,
}

/// Hash of every setting that changes rows without changing geometry.
fn settings_hash(scene: &Scene<'_>, c: &SolverConfig) -> u64 {
    let mut h = StableHasher::default();
    let w = &c.walk;
    h.f64(w.epsilon).f64(w.min_star_radius).u64(u64::from(w.max_steps)).f64(w.silhouette_tol);
    h.u64(c.samples_per_replicate).u64(u64::from(c.replicates)).u64(c.run_seed);
    h.f64(c.layout.node_spacing).f64(c.layout.wall_offset).u64(c.layout.nx as u64).u64(c.layout.ny as u64);
    h.u64(scene.data_version).u64(u64::from(scene.source.is_some())).u64(u64::from(scene.flux.is_some()));
    h.finish()
}

fn combine(settings: u64, signature: u64) -> u64 {
    StableHasher::default().u64(settings).u64(signature).finish()
}

fn position_key(p: Vec2) -> u64 {
    StableHasher::default().vec2(p).finish()
}

impl<'a> TiledSolver<'a> {
    /// Build the layout, estimate every transition row and solve the interface
    /// system, with a fresh cache.
    pub fn solve(scene: Scene<'a>, config: SolverConfig) -> Result<Self, SolverError> {
        Self::solve_cached(scene, config, &mut OperatorCache::new())
    }

    /// As [`TiledSolver::solve`], reusing every local operator in `cache` whose
    /// signature is unchanged and inserting the ones it computes.
    pub fn solve_cached(scene: Scene<'a>, config: SolverConfig, cache: &mut OperatorCache) -> Result<Self, SolverError> {
        config.walk.validate()?;
        if config.replicates < 2 {
            return Err(SolverError::InvalidConfig("need at least 2 replicates for an error estimate"));
        }
        let t0 = Instant::now();
        let layout = Layout::new(scene.min, scene.max, scene.obstacles, scene.dirichlet, &config.layout)?;
        let settings = settings_hash(&scene, &config);
        let n = layout.nodes.len();

        // Nodes grouped by the domain that gives their equations (consecutive by construction).
        let mut groups: Vec<(DomainKind, Vec<u32>)> = Vec::new();
        for id in 0..n as u32 {
            let kind = layout.domain_kind_of(id);
            match groups.last_mut() {
                Some((k, ids)) if *k == kind => ids.push(id),
                _ => groups.push((kind, vec![id])),
            }
        }
        let signatures: Vec<u64> =
            groups.iter().map(|(k, ids)| combine(settings, layout.domain_signature(*k, ids))).collect();

        cache.begin_solve();
        let cached: Vec<Option<Arc<DomainOperator>>> = signatures.iter().map(|&s| cache.get(s)).collect();
        let fresh: Vec<Option<Arc<DomainOperator>>> = groups
            .par_iter()
            .zip(&signatures)
            .zip(&cached)
            .map(|(((kind, ids), &sig), hit)| -> Result<_, SolverError> {
                if hit.is_some() {
                    return Ok(None);
                }
                let domain = layout.domain(*kind)?;
                let map = DomainExitMap { layout: &layout, domain: &domain, dirichlet: scene.dirichlet };
                let rows = ids
                    .par_iter()
                    .map(|&id| {
                        let pos = layout.nodes[id as usize].pos;
                        let key = StreamKey { run_seed: config.run_seed, tile_id: sig, query_id: position_key(pos) };
                        estimate_transition(
                            &domain.boundary,
                            scene.walk_data(),
                            &config.walk,
                            pos,
                            config.samples_per_replicate,
                            config.replicates,
                            key,
                            &map,
                            None,
                        )
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                Ok(Some(Arc::new(DomainOperator { rows })))
            })
            .collect::<Result<_, _>>()?;

        let mut report = SolveReport { domains: groups.len(), ..Default::default() };
        let mut ops = Vec::with_capacity(groups.len());
        for (((kind, ids), &sig), (hit, new)) in groups.iter().zip(&signatures).zip(cached.into_iter().zip(fresh)) {
            let op = match (hit, new) {
                (Some(op), _) => {
                    report.reused += 1;
                    report.rows_reused += ids.len();
                    op
                }
                (None, Some(op)) => {
                    report.computed.push(*kind);
                    report.rows_computed += ids.len();
                    cache.insert(sig, op.clone());
                    op
                }
                (None, None) => unreachable!("every domain is either cached or computed"),
            };
            if op.rows.len() != ids.len() {
                return Err(SolverError::InvalidConfig("cached operator does not match its domain (hash collision?)"));
            }
            ops.push(op);
        }
        report.walk_seconds = t0.elapsed().as_secs_f64();

        // Flatten to (global row, local→global map, replicate rows).
        let t1 = Instant::now();
        let locals: Vec<Vec<u32>> = groups
            .iter()
            .map(|(k, _)| layout.block_unknowns(&layout.block_edges(layout.block_of(*k))))
            .collect();
        let rows: Vec<(u32, &[u32], &[wods_mc::TransitionRow])> = groups
            .iter()
            .zip(&ops)
            .zip(&locals)
            .flat_map(|(((_, ids), op), loc)| ids.iter().zip(&op.rows).map(move |(&id, reps)| (id, loc.as_slice(), reps.as_slice())))
            .collect();
        for (_, loc, reps) in &rows {
            if reps.iter().any(|r| r.weights.len() != loc.len()) {
                return Err(SolverError::InvalidConfig("cached row width does not match its domain (hash collision?)"));
            }
        }
        let truncated: u64 = rows.iter().flat_map(|(_, _, r)| r.iter()).map(|r| r.truncated).sum();
        if truncated > 0 {
            return Err(SolverError::Truncated { count: truncated, what: "interface rows" });
        }
        let mean_steps = rows.iter().flat_map(|(_, _, r)| r.iter()).map(|r| r.mean_steps).sum::<f64>()
            / (rows.len() * config.replicates as usize).max(1) as f64;

        let r = config.replicates as usize;
        let replicate_values: Vec<Vec<f64>> = (0..r)
            .into_par_iter()
            .map(|k| solve_system(n, rows.iter().map(|&(i, u, reps)| (i, u, &reps[k].weights[..], reps[k].constant))))
            .collect::<Result<_, _>>()?;
        let pooled: Vec<(Vec<f64>, f64)> = rows
            .iter()
            .map(|(_, _, reps)| {
                let w = (0..reps[0].weights.len()).map(|l| reps.iter().map(|x| x.weights[l]).sum::<f64>() / r as f64).collect();
                (w, reps.iter().map(|x| x.constant).sum::<f64>() / r as f64)
            })
            .collect();
        let values = solve_system(n, rows.iter().zip(&pooled).map(|(&(i, u, _), (w, c))| (i, u, &w[..], *c)))?;
        let std_error = (0..n)
            .map(|i| {
                let m = replicate_values.iter().map(|v| v[i]).sum::<f64>() / r as f64;
                let var = replicate_values.iter().map(|v| (v[i] - m).powi(2)).sum::<f64>() / (r - 1) as f64;
                (var / r as f64).sqrt()
            })
            .collect();
        report.solve_seconds = t1.elapsed().as_secs_f64();
        let solution = InterfaceSolution {
            positions: layout.nodes.iter().map(|nd| [nd.pos.x, nd.pos.y]).collect(),
            values,
            std_error,
            replicate_values,
            mean_steps,
        };
        Ok(Self { scene, config, layout, solution, report, settings })
    }

    /// Estimate `u` at each query point with `samples` walks in its tile.
    /// Each point's stream is keyed by its tile's signature and its position,
    /// so results do not depend on query order or batching.
    pub fn evaluate(&self, points: &[Vec2], samples: u64) -> Result<Vec<PointEstimate>, SolverError> {
        let mut by_tile: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for (q, &p) in points.iter().enumerate() {
            let t = self.layout.tile_of(p).ok_or(SolverError::OutsideDomain(p))?;
            if self.layout.in_obstacle(p) {
                return Err(SolverError::OutsideDomain(p));
            }
            by_tile.entry(t).or_default().push(q);
        }
        let mut tiles: Vec<_> = by_tile.into_iter().collect();
        tiles.sort_unstable_by_key(|(t, _)| *t);
        let mut out = vec![None; points.len()];
        let results: Vec<Vec<(usize, PointEstimate)>> = tiles
            .par_iter()
            .map(|((i, j), qs)| -> Result<_, SolverError> {
                let (i, j) = (*i, *j);
                let kind = DomainKind::Tile(i, j);
                let domain = self.layout.domain(kind)?;
                let sig = combine(self.settings, self.layout.domain_signature(kind, &[]));
                let map = DomainExitMap { layout: &self.layout, domain: &domain, dirichlet: self.scene.dirichlet };
                let local: Vec<f64> = domain.unknowns.iter().map(|&g| self.solution.values[g as usize]).collect();
                qs.par_iter().map(|&q| Ok((q, self.evaluate_one(&domain, &map, &local, sig, points[q], samples)?))).collect()
            })
            .collect::<Result<_, _>>()?;
        for (q, e) in results.into_iter().flatten() {
            out[q] = Some(e);
        }
        Ok(out.into_iter().map(|e| e.expect("every query belongs to one tile")).collect())
    }

    /// Estimate `∇u` at each query point with `samples` antithetic pairs, in
    /// the 3 × 3 tile block around the point's tile. Points whose ball is
    /// smaller than `min_ball_radius` are rejected ([`McError::TooCloseToBoundary`]).
    ///
    /// `mirror = Some(c)` enables mirror balls across straight walls; the caller
    /// asserts that `u + c·y` has zero normal derivative on every wall (`c = 0`
    /// for zero flux, `c = U` for the disturbance `ψ = φ − U·x`).
    pub fn gradient(
        &self,
        points: &[Vec2],
        samples: u64,
        min_ball_radius: f64,
        mirror: Option<Vec2>,
    ) -> Result<Vec<GradientPoint>, SolverError> {
        let mut by_tile: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for (q, &p) in points.iter().enumerate() {
            let t = self.layout.tile_of(p).ok_or(SolverError::OutsideDomain(p))?;
            if self.layout.in_obstacle(p) {
                return Err(SolverError::OutsideDomain(p));
            }
            by_tile.entry(t).or_default().push(q);
        }
        let mut tiles: Vec<_> = by_tile.into_iter().collect();
        tiles.sort_unstable_by_key(|(t, _)| *t);
        let (nx, ny) = (self.layout.nx, self.layout.ny);
        let r = self.solution.replicate_values.len();
        let results: Vec<Vec<(usize, GradientPoint)>> = tiles
            .par_iter()
            .map(|((i, j), qs)| -> Result<_, SolverError> {
                let (i, j) = (*i, *j);
                let kind = DomainKind::Block([i.saturating_sub(1), (i + 2).min(nx), j.saturating_sub(1), (j + 2).min(ny)]);
                let domain = self.layout.domain(kind)?;
                let sig = combine(self.settings, self.layout.domain_signature(kind, &[]));
                let map = DomainExitMap { layout: &self.layout, domain: &domain, dirichlet: self.scene.dirichlet };
                let local: Vec<f64> = domain.unknowns.iter().map(|&g| self.solution.values[g as usize]).collect();
                qs.par_iter()
                    .map(|&q| {
                        let p = points[q];
                        let key = StreamKey { run_seed: self.config.run_seed, tile_id: sig ^ 0x6AD1, query_id: position_key(p) };
                        let row = estimate_gradient_row(
                            &domain.boundary,
                            self.scene.walk_data(),
                            &self.config.walk,
                            p,
                            samples,
                            min_ball_radius,
                            key,
                            &map,
                            Some(&local),
                            mirror,
                        )?;
                        if row.truncated > 0 {
                            return Err(SolverError::Truncated { count: row.truncated, what: "gradient points" });
                        }
                        let (mean, cov) = row.value_stats.expect("values were supplied");
                        let proj = |w: &[f64]| -> Vec<f64> {
                            self.solution
                                .replicate_values
                                .iter()
                                .map(|v| domain.unknowns.iter().zip(w).map(|(&g, w)| w * v[g as usize]).sum())
                                .collect()
                        };
                        let spread = |xs: Vec<f64>| {
                            let m = xs.iter().sum::<f64>() / r as f64;
                            (xs.iter().map(|x| (x - m).powi(2)).sum::<f64>() / ((r - 1) * r) as f64).sqrt()
                        };
                        let iface = Vec2::new(spread(proj(&row.weights_x)), spread(proj(&row.weights_y)));
                        let n = samples as f64;
                        let walk = Vec2::new((cov[0][0] / n).sqrt(), (cov[1][1] / n).sqrt());
                        Ok((
                            q,
                            GradientPoint {
                                mean,
                                std_error: Vec2::new(walk.x.hypot(iface.x), walk.y.hypot(iface.y)),
                                walk_std_error: walk,
                                interface_std_error: iface,
                                radius: row.radius,
                                mirrored: row.mirrored,
                            },
                        ))
                    })
                    .collect()
            })
            .collect::<Result<_, _>>()?;
        let mut out = vec![None; points.len()];
        for (q, g) in results.into_iter().flatten() {
            out[q] = Some(g);
        }
        Ok(out.into_iter().map(|g| g.expect("every query belongs to one tile")).collect())
    }

    fn evaluate_one(
        &self,
        domain: &Domain,
        map: &DomainExitMap<'_>,
        local: &[f64],
        sig: u64,
        p: Vec2,
        samples: u64,
    ) -> Result<PointEstimate, SolverError> {
        let r = self.solution.replicate_values.len();
        let key = StreamKey { run_seed: self.config.run_seed, tile_id: sig ^ 0xE7A1, query_id: position_key(p) };
        let row = estimate_transition(&domain.boundary, self.scene.walk_data(), &self.config.walk, p, samples, 1, key, map, Some(local))?
            .pop()
            .expect("one replicate requested");
        if row.truncated > 0 {
            return Err(SolverError::Truncated { count: row.truncated, what: "query points" });
        }
        let (mean, var) = row.value_stats.expect("values were supplied");
        // Interface uncertainty: replicate spread of Σ_l P_l u_l.
        let proj: Vec<f64> = self
            .solution
            .replicate_values
            .iter()
            .map(|v| domain.unknowns.iter().zip(&row.weights).map(|(&g, w)| w * v[g as usize]).sum())
            .collect();
        let m = proj.iter().sum::<f64>() / r as f64;
        let iface_var = proj.iter().map(|x| (x - m).powi(2)).sum::<f64>() / ((r - 1) * r) as f64;
        let walk_se = (var / samples as f64).sqrt();
        let iface_se = iface_var.sqrt();
        Ok(PointEstimate { mean, std_error: walk_se.hypot(iface_se), walk_std_error: walk_se, interface_std_error: iface_se })
    }
}

/// Solve `u_i − Σ_l w_l u_{g(l)} = c_i` with a residual check.
fn solve_system<'r>(
    n: usize,
    rows: impl Iterator<Item = (u32, &'r [u32], &'r [f64], f64)>,
) -> Result<Vec<f64>, SolverError> {
    let mut triplets = Vec::new();
    let mut rhs = vec![f64::NAN; n];
    for (i, locals, weights, c) in rows {
        let i = i as usize;
        let mut diag = 1.0;
        for (&g, &w) in locals.iter().zip(weights) {
            if w == 0.0 {
                continue;
            }
            if g as usize == i {
                diag -= w;
            } else {
                triplets.push(Triplet::new(i, g as usize, -w));
            }
        }
        triplets.push(Triplet::new(i, i, diag));
        rhs[i] = c;
    }
    if rhs.iter().any(|v| !v.is_finite()) {
        return Err(SolverError::Singular("some unknown has no equation".into()));
    }
    let a = SparseColMat::<usize, f64>::try_new_from_triplets(n, n, &triplets)
        .map_err(|e| SolverError::Singular(format!("{e:?}")))?;
    let lu = a.sp_lu().map_err(|e| SolverError::Singular(format!("{e:?}")))?;
    let b = faer::Mat::<f64>::from_fn(n, 1, |i, _| rhs[i]);
    let x = lu.solve(&b);
    let u: Vec<f64> = (0..n).map(|i| x[(i, 0)]).collect();
    if u.iter().any(|v| !v.is_finite()) {
        return Err(SolverError::Singular("non-finite solution".into()));
    }
    // ‖A u − b‖∞, computed from the triplets.
    let mut res = rhs.iter().map(|v| -v).collect::<Vec<_>>();
    for t in &triplets {
        res[t.row] += t.val * u[t.col];
    }
    let residual = res.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let scale = rhs.iter().chain(&u).fold(1.0f64, |m, v| m.max(v.abs()));
    let tolerance = 1e-9 * scale;
    if residual > tolerance {
        return Err(SolverError::Residual { residual, tolerance });
    }
    Ok(u)
}
