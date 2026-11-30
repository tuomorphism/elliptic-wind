//! `wods-solver`: Walk on Decomposed Subdomains.
//!
//! Jambon, Nabizadeh and Konaković Luković, *Walk on Decomposed Subdomains: A
//! Hybrid Monte Carlo–Deterministic Solver for Elliptic PDEs*, ACM TOG 45(4)
//! Art. 132, July 2026. This crate implements the homogeneous case the paper
//! treats — `Δu = 0` with prescribed values on the outer box and zero-flux
//! walls — and nothing beyond it. `docs/paper-map.md` maps each step here to
//! its section.
//!
//! # Pipeline (the paper's Algorithm 1)
//! 1. **Discretise** ([`Layout`]): an `nx × ny` tiling, each grid edge cut into
//!    `B` panels with a collocation point at each centre, and `B × B` interior
//!    collocation points per tile (§6.1).
//! 2. **Tabulate co-edge operators** (§5.2): for every panel on an interface
//!    edge, walks in the co-edge domain — the two tiles sharing that edge — are
//!    binned into the panels of the surrounding outline. Each row is a
//!    probability distribution over those panels.
//! 3. **Assemble and solve** (§5.1): the rows form the transition matrix of an
//!    absorbing Markov chain, `u = P u` on the interface panels with the box
//!    panels absorbing. Solving `(I − Q) u = R g` by sparse LU *exactly*
//!    replaces simulating those discrete walks, so this stage is deterministic
//!    and adds no variance.
//! 4. **Tabulate interior operators** and apply them (§4.2, §6.1): per tile, a
//!    `B² × 4B` matrix mapping its outline panels to its interior collocation
//!    points. Evaluating it is one matrix–vector product.
//!
//! # What the trade is
//! Monte Carlo variance is confined to short walks inside one or two tiles. In
//! exchange, the panels are piecewise constant, so the global system carries a
//! fixed, resolution-dependent discretisation bias that more samples do not
//! reduce. Effective resolution is `N = T × B` (§6.3).
//!
//! # Determinism and caching
//! Every walk stream is keyed by its domain's signature (a stable hash of the
//! local geometry, boundary data version and settings) and its start position,
//! never by global panel ids or query order. Rows are cached per domain in an
//! [`OperatorCache`]; see [`cache`] for what invalidates an entry.

pub mod cache;
mod layout;

pub use cache::{DomainOperator, OperatorCache, StableHasher};

pub use layout::{Domain, DomainExitMap, DomainKind, EdgeKind, GridEdge, Layout, LayoutConfig, Panel, PanelKind};

use faer::linalg::solvers::Solve;
use faer::sparse::{SparseColMat, Triplet};
use std::{sync::Arc, time::Instant};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use wods_geom::{GeomError, Polygon, Vec2};
use wods_mc::{McError, ScalarField, StartRegion, StreamKey, WalkConfig, estimate_transition};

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
}

/// Physical problem: `Δu = 0` in the box minus obstacles, `u = g` on the box,
/// `∂u/∂n = 0` on obstacle walls.
#[derive(Clone, Copy)]
pub struct Scene<'a> {
    pub min: Vec2,
    pub max: Vec2,
    pub obstacles: &'a [Polygon],
    pub dirichlet: ScalarField<'a>,
    /// Identifies `g`, which cannot be hashed. Change it whenever `g` changes,
    /// or cached operators become stale.
    pub data_version: u64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolverConfig {
    pub layout: LayoutConfig,
    /// Walk tolerances at the scale of the *whole* domain; `ε` is rescaled per
    /// tile, see [`SolverConfig::local_walk`].
    pub walk: WalkConfig,
    /// Walks per collocation point (the paper's `S_pp`).
    pub samples_per_panel: u64,
    pub run_seed: u64,
}

impl SolverConfig {
    /// Walk settings inside a local domain. The paper rescales the `ε`-shell by
    /// the tiling, `ε := ε / T` (§6.2), without which tiles smaller than the
    /// shell would absorb walks immediately and sub-tile detail would be lost.
    pub fn local_walk(&self) -> WalkConfig {
        let t = self.layout.nx.max(self.layout.ny) as f64;
        WalkConfig { epsilon: self.walk.epsilon / t, ..self.walk }
    }

    /// Masking tolerance for collocation points: the local `ε` (§6.2).
    pub fn masking_epsilon(&self) -> f64 {
        self.local_walk().epsilon
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct InterfaceSolution {
    /// Collocation point of each unknown panel.
    pub positions: Vec<[f64; 2]>,
    pub values: Vec<f64>,
    pub mean_steps: f64,
}

/// A tile's tabulated interior values, row-major from its bottom row.
/// `None` marks a masked collocation point (inside or too near an obstacle).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TileField {
    pub tile: [usize; 2],
    pub points: Vec<Option<[f64; 2]>>,
    pub values: Vec<Option<f64>>,
}

/// What a solve recomputed and what it took from the cache.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct SolveReport {
    pub domains: usize,
    /// Domains whose rows were computed in this solve, in row order.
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
    let w = c.local_walk();
    h.f64(w.epsilon).f64(w.min_star_radius).u64(u64::from(w.max_steps)).f64(w.silhouette_tol);
    h.u64(c.samples_per_panel).u64(c.run_seed);
    h.u64(c.layout.panels as u64).u64(c.layout.nx as u64).u64(c.layout.ny as u64);
    h.u64(scene.data_version);
    h.finish()
}

fn combine(settings: u64, signature: u64) -> u64 {
    StableHasher::default().u64(settings).u64(signature).finish()
}

fn position_key(p: Vec2) -> u64 {
    StableHasher::default().vec2(p).finish()
}

/// Tabulate one domain's rows: `starts.len()` rows over its outline panels.
fn tabulate(
    layout: &Layout,
    kind: DomainKind,
    starts: &[StartRegion],
    sig: u64,
    cfg: &SolverConfig,
) -> Result<DomainOperator, SolverError> {
    let domain = layout.domain(kind)?;
    let map = DomainExitMap { layout, domain: &domain };
    let walk = cfg.local_walk();
    // The starts are stratified across each panel (§6.2), and a start that
    // falls in an obstacle or inside the ε-shell is rejected. The stream key
    // stays tied to the panel's centre, so it does not move with the samples
    // and a cached row is still identified by its geometry.
    let valid = |p: Vec2| layout.is_valid(p);
    let rows = starts
        .par_iter()
        .map(|&start| {
            let key = StreamKey { run_seed: cfg.run_seed, tile_id: sig, query_id: position_key(start.centre()) };
            estimate_transition(&domain.boundary, &walk, start, &valid, cfg.samples_per_panel, key, &map)
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(DomainOperator { rows })
}

impl<'a> TiledSolver<'a> {
    /// Build the layout, tabulate every co-edge operator and solve the
    /// interface system, with a fresh cache.
    pub fn solve(scene: Scene<'a>, config: SolverConfig) -> Result<Self, SolverError> {
        Self::solve_cached(scene, config, &mut OperatorCache::new())
    }

    /// As [`TiledSolver::solve`], reusing every local operator in `cache` whose
    /// signature is unchanged and inserting the ones it computes.
    pub fn solve_cached(scene: Scene<'a>, config: SolverConfig, cache: &mut OperatorCache) -> Result<Self, SolverError> {
        config.local_walk().validate()?;
        if config.samples_per_panel < 2 {
            return Err(SolverError::InvalidConfig("need at least 2 walks per panel"));
        }
        let t0 = Instant::now();
        let layout = Layout::new(scene.min, scene.max, scene.obstacles, scene.dirichlet, &config.layout, config.masking_epsilon())?;
        let settings = settings_hash(&scene, &config);
        let n = layout.unknown_count();

        // Unknown panels grouped by the interface edge whose co-edge domain
        // gives their equations. Panels are built edge by edge, so the groups
        // are consecutive.
        let mut groups: Vec<(usize, Vec<u32>)> = Vec::new();
        for id in 0..n as u32 {
            let e = layout.unknown_edge(id);
            match groups.last_mut() {
                Some((k, ids)) if *k == e => ids.push(id),
                _ => groups.push((e, vec![id])),
            }
        }
        let starts: Vec<Vec<StartRegion>> =
            groups.iter().map(|(_, ids)| ids.iter().map(|&id| layout.unknown_region(id)).collect()).collect();
        let signatures: Vec<u64> = groups
            .iter()
            .zip(&starts)
            .map(|((e, _), s)| {
                let centres: Vec<Vec2> = s.iter().map(|r| r.centre()).collect();
                combine(settings, layout.domain_signature(DomainKind::CoEdge(*e), &centres))
            })
            .collect();

        cache.begin_solve();
        let cached: Vec<Option<Arc<DomainOperator>>> = signatures.iter().map(|&s| cache.get(s)).collect();
        let fresh: Vec<Option<Arc<DomainOperator>>> = groups
            .par_iter()
            .zip(&starts)
            .zip(&signatures)
            .zip(&cached)
            .map(|((((e, _), start), &sig), hit)| -> Result<_, SolverError> {
                if hit.is_some() {
                    return Ok(None);
                }
                Ok(Some(Arc::new(tabulate(&layout, DomainKind::CoEdge(*e), start, sig, &config)?)))
            })
            .collect::<Result<_, _>>()?;

        let mut report = SolveReport { domains: groups.len(), ..Default::default() };
        let mut ops = Vec::with_capacity(groups.len());
        for (((e, ids), &sig), (hit, new)) in groups.iter().zip(&signatures).zip(cached.into_iter().zip(fresh)) {
            let op = match (hit, new) {
                (Some(op), _) => {
                    report.reused += 1;
                    report.rows_reused += ids.len();
                    op
                }
                (None, Some(op)) => {
                    report.computed.push(DomainKind::CoEdge(*e));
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

        let t1 = Instant::now();
        let locals: Vec<Vec<u32>> = groups
            .iter()
            .map(|(e, _)| layout.block_unknowns(&layout.block_edges(layout.block_of(DomainKind::CoEdge(*e)))))
            .collect();
        let rows: Vec<(u32, &[u32], &wods_mc::TransitionRow)> = groups
            .iter()
            .zip(&ops)
            .zip(&locals)
            .flat_map(|(((_, ids), op), loc)| ids.iter().zip(&op.rows).map(move |(&id, row)| (id, loc.as_slice(), row)))
            .collect();
        for (_, loc, row) in &rows {
            if row.weights.len() != loc.len() {
                return Err(SolverError::InvalidConfig("cached row width does not match its domain (hash collision?)"));
            }
        }
        let truncated: u64 = rows.iter().map(|(_, _, r)| r.truncated).sum();
        if truncated > 0 {
            return Err(SolverError::Truncated { count: truncated, what: "interface rows" });
        }
        let mean_steps = rows.iter().map(|(_, _, r)| r.mean_steps).sum::<f64>() / rows.len().max(1) as f64;

        let values = solve_system(n, rows.iter().map(|&(i, u, r)| (i, u, &r.weights[..], r.constant)))?;
        report.solve_seconds = t1.elapsed().as_secs_f64();
        let solution = InterfaceSolution {
            positions: (0..n as u32).map(|id| layout.unknown_position(id)).map(|p| [p.x, p.y]).collect(),
            values,
            mean_steps,
        };
        Ok(Self { scene, config, layout, solution, report, settings })
    }

    /// Tabulate the interior operator of tile `(i, j)`: one row per interior
    /// collocation point over the tile's outline panels (the paper's `B² × 4B`
    /// matrix). Masked points have no row.
    pub fn interior_operator(
        &self,
        i: usize,
        j: usize,
        cache: &mut OperatorCache,
    ) -> Result<(Arc<DomainOperator>, Vec<Option<Vec2>>), SolverError> {
        let kind = DomainKind::Tile(i, j);
        let points = self.layout.interior_points(i, j);
        let centres: Vec<Vec2> = points.iter().flatten().copied().collect();
        let starts: Vec<StartRegion> = centres.iter().map(|&p| StartRegion::Point(p)).collect();
        let sig = combine(self.settings, self.layout.domain_signature(kind, &centres));
        let op = match cache.get(sig) {
            Some(op) => op,
            None => {
                let op = Arc::new(tabulate(&self.layout, kind, &starts, sig, &self.config)?);
                cache.insert(sig, op.clone());
                op
            }
        };
        Ok((op, points))
    }

    /// Apply every tile's interior operator to the solved interface values
    /// (Algorithm 1, step 6). This is the solver's output field.
    pub fn interior_field(&self) -> Result<Vec<TileField>, SolverError> {
        let tiles: Vec<(usize, usize)> = (0..self.layout.ny).flat_map(|j| (0..self.layout.nx).map(move |i| (i, j))).collect();
        let ops: Vec<(Arc<DomainOperator>, Vec<Option<Vec2>>)> =
            tiles.par_iter().map(|&(i, j)| self.interior_operator(i, j, &mut OperatorCache::new())).collect::<Result<_, _>>()?;
        tiles
            .iter()
            .zip(ops)
            .map(|(&(i, j), (op, points))| {
                let domain = self.layout.domain(DomainKind::Tile(i, j))?;
                let local: Vec<f64> = domain.unknowns.iter().map(|&g| self.solution.values[g as usize]).collect();
                let truncated: u64 = op.rows.iter().map(|r| r.truncated).sum();
                if truncated > 0 {
                    return Err(SolverError::Truncated { count: truncated, what: "interior collocation points" });
                }
                let mut rows = op.rows.iter();
                let values =
                    points.iter().map(|p| p.map(|_| rows.next().expect("one row per unmasked point").apply(&local))).collect();
                Ok(TileField { tile: [i, j], points: points.iter().map(|p| p.map(|p| [p.x, p.y])).collect(), values })
            })
            .collect()
    }
}

/// Solve `u_i − Σ_l w_l u_{g(l)} = c_i` with a residual check.
fn solve_system<'r>(n: usize, rows: impl Iterator<Item = (u32, &'r [u32], &'r [f64], f64)>) -> Result<Vec<f64>, SolverError> {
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
    let a =
        SparseColMat::<usize, f64>::try_new_from_triplets(n, n, &triplets).map_err(|e| SolverError::Singular(format!("{e:?}")))?;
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
