//! Transition-row estimator for interface (co-edge / co-vertex) domains.
//!
//! For a start point `x` in a local domain `D` whose absorbing boundary carries
//! values that are either known or linear combinations of unknown node values
//! `u_l` (local indices `0..L`), the first-passage representation gives
//!
//! ```text
//!   u(x) = Σ_l P_l u_l + c,   P_l = E[w_l(X_τ)],   c = E[g(X_τ) + source]
//! ```
//!
//! where `w_l` are the interpolation weights at the exit point `X_τ`
//! ([`ExitMap`]). One call estimates `(P, c)` for `replicates` independent
//! batches of walks, so callers can propagate Monte Carlo error through a
//! nonlinear solve by replication. Replicate `r` uses sample indices
//! `r·n .. (r+1)·n` of the given [`StreamKey`].
//!
//! With `values = Some(u_local)` it also returns the per-walk mean and variance
//! of `Σ w_l u_l + c` (used when evaluating query points after the solve).

use rand_xoshiro::Xoshiro256PlusPlus;
use wods_geom::{Boundary, Vec2};

use crate::{first_passage, walk_rng, McError, ScalarField, StreamKey, WalkConfig};

/// Most unknowns a single exit can touch (a cubic interpolation stencil).
pub const MAX_STENCIL: usize = 4;

/// How one exit point contributes: up to [`MAX_STENCIL`] weighted unknowns plus
/// a constant. Unused slots have weight `0.0`. Weights may be negative
/// (higher-order interpolation); they need not form a probability vector.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExitContribution {
    pub nodes: [(u32, f64); MAX_STENCIL],
    pub constant: f64,
}

impl ExitContribution {
    pub fn constant(c: f64) -> Self {
        Self { nodes: [(0, 0.0); MAX_STENCIL], constant: c }
    }
}

/// Maps an exit on absorbing segment `segment` at `point` to its contribution.
pub trait ExitMap: Sync {
    /// Number of local unknowns `L`.
    fn local_count(&self) -> usize;
    fn map(&self, segment: usize, point: Vec2) -> ExitContribution;
}

#[derive(Clone, Debug, PartialEq)]
pub struct TransitionRow {
    /// `P_l`, dense over local unknowns.
    pub weights: Vec<f64>,
    /// `c`.
    pub constant: f64,
    pub samples: u64,
    pub truncated: u64,
    pub mean_steps: f64,
    /// `(mean, unbiased variance)` of `Σ w_l u_l + c` per walk, if values were given.
    pub value_stats: Option<(f64, f64)>,
}

#[allow(clippy::too_many_arguments)]
pub fn estimate_transition<M: ExitMap + ?Sized>(
    boundary: &Boundary,
    source: Option<ScalarField<'_>>,
    cfg: &WalkConfig,
    x: Vec2,
    samples_per_replicate: u64,
    replicates: u32,
    key: StreamKey,
    map: &M,
    values: Option<&[f64]>,
) -> Result<Vec<TransitionRow>, McError> {
    cfg.validate()?;
    if !boundary.has_dirichlet() {
        return Err(McError::NoDirichlet);
    }
    if samples_per_replicate < 2 || replicates == 0 {
        return Err(McError::InvalidConfig("need ≥ 2 samples per replicate and ≥ 1 replicate"));
    }
    let l = map.local_count();
    if values.is_some_and(|v| v.len() != l) {
        return Err(McError::InvalidConfig("values length must equal local_count"));
    }
    let n = samples_per_replicate;
    (0..u64::from(replicates))
        .map(|r| {
            let mut weights = vec![0.0; l];
            let (mut constant, mut steps, mut truncated) = (0.0, 0u64, 0u64);
            let (mut vmean, mut vm2) = (0.0, 0.0);
            for k in 0..n {
                let i = r * n + k;
                let mut rng: Xoshiro256PlusPlus = walk_rng(key, i);
                let e = first_passage(boundary, source, cfg, x, &mut rng, |_| {});
                let c = map.map(e.segment, e.point);
                let c0 = c.constant + e.source;
                if !c0.is_finite() || c.nodes.iter().any(|&(_, w)| !w.is_finite()) {
                    return Err(McError::NonFinite { x, sample: i });
                }
                constant += c0;
                for &(j, w) in &c.nodes {
                    if w != 0.0 {
                        weights[j as usize] += w;
                    }
                }
                if let Some(v) = values {
                    let y = c0 + c.nodes.iter().map(|&(j, w)| if w != 0.0 { w * v[j as usize] } else { 0.0 }).sum::<f64>();
                    let d = y - vmean;
                    vmean += d / (k + 1) as f64;
                    vm2 += d * (y - vmean);
                }
                steps += u64::from(e.steps);
                truncated += u64::from(!e.terminated);
            }
            let inv = 1.0 / n as f64;
            weights.iter_mut().for_each(|w| *w *= inv);
            Ok(TransitionRow {
                weights,
                constant: constant * inv,
                samples: n,
                truncated,
                mean_steps: steps as f64 * inv,
                value_stats: values.map(|_| (vmean, vm2 / (n - 1) as f64)),
            })
        })
        .collect()
}
