//! Transition-row estimator for local (co-edge) domains: the Monte Carlo
//! tabulation of a discrete solution operator, following §4.2 of the paper.
//!
//! For a start point `x` in a local domain `D` whose absorbing boundary is cut
//! into panels, the first-passage representation gives
//!
//! ```text
//!   u(x) = Σ_l P_l u_l + c,   P_l = P[X_τ ∈ Γ_l],   c = Σ_known P[X_τ ∈ Γ_k] g(z_k)
//! ```
//!
//! where `Γ_l` runs over the panels carrying unknown values and `Γ_k` over the
//! panels whose value is prescribed. Because each walk lands in exactly one
//! panel, `P_l` is estimated by *counting hits* — the corollary to the paper's
//! Theorem A.1 — so every row is a probability distribution: `P_l ≥ 0` and
//! `Σ_l P_l + (mass on known panels) = 1`. That is what makes the assembled
//! system an absorbing Markov chain (§5.1).
//!
//! A row depends only on the geometry, not on the boundary data, so it is the
//! reusable asset: with the row in hand, any `u_l` can be substituted by one
//! dot product (the paper's §3 "evaluating H reduces to a matrix-vector
//! product").

use rand_xoshiro::Xoshiro256PlusPlus;
use wods_geom::{Boundary, Vec2};

use crate::{McError, StreamKey, WalkConfig, first_passage, walk_rng};

/// How one exit point contributes: the panel it landed in, either an unknown
/// (local index) or a known value.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ExitContribution {
    /// Landed on the panel of local unknown `l`, with weight 1.
    Unknown(u32),
    /// Landed on a panel whose value is prescribed.
    Known(f64),
}

/// Maps an exit on absorbing segment `segment` at `point` to the panel it
/// belongs to. Implementors own the panel discretisation, including masking
/// invalid panels and remapping hits that land on one (paper §6.2).
pub trait ExitMap: Sync {
    /// Number of local unknowns `L`.
    fn local_count(&self) -> usize;
    fn map(&self, segment: usize, point: Vec2) -> ExitContribution;
}

#[derive(Clone, Debug, PartialEq)]
pub struct TransitionRow {
    /// `P_l`, dense over local unknowns. Non-negative; sums to at most 1.
    pub weights: Vec<f64>,
    /// `c`: the mass that landed on prescribed panels, times their values.
    pub constant: f64,
    /// Mass that landed on prescribed panels, i.e. `Σ_k P[X_τ ∈ Γ_k]`.
    /// `weights.sum() + absorbed == 1` up to rounding.
    pub absorbed: f64,
    pub samples: u64,
    pub truncated: u64,
    pub mean_steps: f64,
}

impl TransitionRow {
    /// `Σ_l P_l u_l + c`: the row applied to local unknown values.
    pub fn apply(&self, values: &[f64]) -> f64 {
        self.constant + self.weights.iter().zip(values).map(|(w, u)| w * u).sum::<f64>()
    }
}

/// Estimate one row by `samples` walks from `x`, binning the exits.
pub fn estimate_transition<M: ExitMap + ?Sized>(
    boundary: &Boundary,
    cfg: &WalkConfig,
    x: Vec2,
    samples: u64,
    key: StreamKey,
    map: &M,
) -> Result<TransitionRow, McError> {
    cfg.validate()?;
    if !boundary.has_dirichlet() {
        return Err(McError::NoDirichlet);
    }
    if samples < 2 {
        return Err(McError::InvalidConfig("need at least 2 samples per row"));
    }
    let mut weights = vec![0.0; map.local_count()];
    let (mut constant, mut absorbed, mut steps, mut truncated) = (0.0, 0u64, 0u64, 0u64);
    for i in 0..samples {
        let mut rng: Xoshiro256PlusPlus = walk_rng(key, i);
        let e = first_passage(boundary, cfg, x, &mut rng, |_| {});
        match map.map(e.segment, e.point) {
            ExitContribution::Unknown(j) => weights[j as usize] += 1.0,
            ExitContribution::Known(g) => {
                if !g.is_finite() {
                    return Err(McError::NonFinite { x, sample: i });
                }
                constant += g;
                absorbed += 1;
            }
        }
        steps += u64::from(e.steps);
        truncated += u64::from(!e.terminated);
    }
    let inv = 1.0 / samples as f64;
    weights.iter_mut().for_each(|w| *w *= inv);
    Ok(TransitionRow {
        weights,
        constant: constant * inv,
        absorbed: absorbed as f64 * inv,
        samples,
        truncated,
        mean_steps: steps as f64 * inv,
    })
}
