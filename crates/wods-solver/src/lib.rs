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
//! spread of the `R` single-replicate solutions divided by `√R`. This captures
//! the nonlinear effect of noise in `P` on the solve, which a per-row variance
//! would miss. Query points add the walk variance of the final tile walk.
//!
//! # Determinism
//! Row `i` uses `StreamKey { run_seed, tile_id: ROW_STREAM, query_id: i }`;
//! query `q` uses `tile_id: EVAL_STREAM`. (Geometry-derived keys arrive with
//! operator caching.)

mod layout;

pub use layout::{
    Domain, DomainExitMap, DomainKind, EdgeKind, GridEdge, Layout, LayoutConfig, Node, NodeOwner, NodeRef, Span,
};

use faer::linalg::solvers::Solve;
use faer::sparse::{SparseColMat, Triplet};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use wods_geom::{GeomError, Polygon, Vec2};
use wods_mc::{estimate_transition, McError, ScalarField, StreamKey, TransitionRow, WalkConfig};

const ROW_STREAM: u64 = 0x5EED_0001;
const EVAL_STREAM: u64 = 0x5EED_0002;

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
/// `∂u/∂n = 0` on obstacle walls.
#[derive(Clone, Copy)]
pub struct Scene<'a> {
    pub min: Vec2,
    pub max: Vec2,
    pub obstacles: &'a [Polygon],
    pub dirichlet: ScalarField<'a>,
    pub source: Option<ScalarField<'a>>,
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

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct PointEstimate {
    pub mean: f64,
    /// `sqrt(walk² + interface²)`.
    pub std_error: f64,
    pub walk_std_error: f64,
    pub interface_std_error: f64,
}

pub struct TiledSolver<'a> {
    pub scene: Scene<'a>,
    pub config: SolverConfig,
    pub layout: Layout,
    pub solution: InterfaceSolution,
}

impl<'a> TiledSolver<'a> {
    /// Build the layout, estimate every transition row and solve the interface system.
    pub fn solve(scene: Scene<'a>, config: SolverConfig) -> Result<Self, SolverError> {
        config.walk.validate()?;
        if config.replicates < 2 {
            return Err(SolverError::InvalidConfig("need at least 2 replicates for an error estimate"));
        }
        let layout = Layout::new(scene.min, scene.max, scene.obstacles, scene.dirichlet, &config.layout)?;
        let n = layout.nodes.len();

        // Rows grouped by domain: each co-edge domain serves all nodes of its edge.
        let mut by_domain: Vec<(DomainKind, Vec<u32>)> = Vec::new();
        for (id, node) in layout.nodes.iter().enumerate() {
            let kind = match node.owner {
                NodeOwner::Edge(e) => DomainKind::CoEdge(e),
                NodeOwner::Vertex(i, j) => DomainKind::CoVertex(i, j),
            };
            match by_domain.last_mut() {
                Some((k, ids)) if *k == kind => ids.push(id as u32),
                _ => by_domain.push((kind, vec![id as u32])),
            }
        }
        let rows: Vec<(u32, Vec<u32>, Vec<TransitionRow>)> = by_domain
            .par_iter()
            .map(|(_, ids)| -> Result<Vec<_>, SolverError> {
                let domain = layout.node_domain(ids[0])?;
                let map = DomainExitMap { layout: &layout, domain: &domain, dirichlet: scene.dirichlet };
                ids.par_iter()
                    .map(|&id| {
                        let key = StreamKey { run_seed: config.run_seed, tile_id: ROW_STREAM, query_id: u64::from(id) };
                        let reps = estimate_transition(
                            &domain.boundary,
                            scene.source,
                            &config.walk,
                            layout.nodes[id as usize].pos,
                            config.samples_per_replicate,
                            config.replicates,
                            key,
                            &map,
                            None,
                        )?;
                        Ok((id, domain.unknowns.clone(), reps))
                    })
                    .collect()
            })
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .flatten()
            .collect();

        let truncated: u64 = rows.iter().flat_map(|(_, _, r)| r).map(|r| r.truncated).sum();
        if truncated > 0 {
            return Err(SolverError::Truncated { count: truncated, what: "interface rows" });
        }
        let mean_steps = rows.iter().flat_map(|(_, _, r)| r).map(|r| r.mean_steps).sum::<f64>()
            / (rows.len() * config.replicates as usize).max(1) as f64;

        let r = config.replicates as usize;
        let replicate_values: Vec<Vec<f64>> = (0..r)
            .into_par_iter()
            .map(|k| solve_system(n, rows.iter().map(|(i, u, reps)| (*i, u.as_slice(), &reps[k].weights[..], reps[k].constant))))
            .collect::<Result<_, _>>()?;
        let pooled: Vec<(Vec<f64>, f64)> = rows
            .iter()
            .map(|(_, _, reps)| {
                let w = (0..reps[0].weights.len()).map(|l| reps.iter().map(|x| x.weights[l]).sum::<f64>() / r as f64).collect();
                (w, reps.iter().map(|x| x.constant).sum::<f64>() / r as f64)
            })
            .collect();
        let values = solve_system(n, rows.iter().zip(&pooled).map(|((i, u, _), (w, c))| (*i, u.as_slice(), &w[..], *c)))?;
        let std_error = (0..n)
            .map(|i| {
                let m = replicate_values.iter().map(|v| v[i]).sum::<f64>() / r as f64;
                let var = replicate_values.iter().map(|v| (v[i] - m).powi(2)).sum::<f64>() / (r - 1) as f64;
                (var / r as f64).sqrt()
            })
            .collect();
        let solution = InterfaceSolution {
            positions: layout.nodes.iter().map(|nd| [nd.pos.x, nd.pos.y]).collect(),
            values,
            std_error,
            replicate_values,
            mean_steps,
        };
        Ok(Self { scene, config, layout, solution })
    }

    /// Estimate `u` at each query point with `samples` walks in its tile.
    pub fn evaluate(&self, points: &[Vec2], samples: u64) -> Result<Vec<PointEstimate>, SolverError> {
        let r = self.solution.replicate_values.len();
        points
            .par_iter()
            .enumerate()
            .map(|(q, &p)| {
                let (i, j) = self.layout.tile_of(p).ok_or(SolverError::OutsideDomain(p))?;
                if self.layout.in_obstacle(p) {
                    return Err(SolverError::OutsideDomain(p));
                }
                let domain = self.layout.tile_domain(i, j)?;
                let map = DomainExitMap { layout: &self.layout, domain: &domain, dirichlet: self.scene.dirichlet };
                let local: Vec<f64> = domain.unknowns.iter().map(|&g| self.solution.values[g as usize]).collect();
                let key = StreamKey { run_seed: self.config.run_seed, tile_id: EVAL_STREAM, query_id: q as u64 };
                let row = estimate_transition(
                    &domain.boundary,
                    self.scene.source,
                    &self.config.walk,
                    p,
                    samples,
                    1,
                    key,
                    &map,
                    Some(&local),
                )?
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
                Ok(PointEstimate {
                    mean,
                    std_error: walk_se.hypot(iface_se),
                    walk_std_error: walk_se,
                    interface_std_error: iface_se,
                })
            })
            .collect()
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
