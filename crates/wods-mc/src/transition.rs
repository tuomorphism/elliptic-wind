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
//!
//! # Where the walks start
//! The paper draws the start points by stratified sampling *across* the panel
//! rather than all from its centre (§6.2), which makes a row the panel's
//! average rather than its midpoint value, and so removes a bias that is
//! first order in the panel width. [`StartRegion`] carries the panel and does
//! the stratification; `valid` rejects samples that fall outside the
//! subdomain, as the paper's rejection step does.

use rand::Rng;
use rand_xoshiro::Xoshiro256PlusPlus;
use wods_geom::{Boundary, Vec2};

use crate::{McError, StreamKey, WalkConfig, first_passage, walk_rng};

/// Tries to find a valid start inside a stratum before giving up on it.
const MAX_REJECT: u32 = 16;

/// The panel a row's walks start from.
///
/// Sampling is jittered stratification: sample `i` of `n` gets its own
/// stratum, so the set covers the panel evenly, and the jitter inside the
/// stratum keeps the plain average of the samples unbiased.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum StartRegion {
    /// Every walk from one point. The old behaviour, kept for query points
    /// and for tests that want a fixed start.
    Point(Vec2),
    /// A boundary panel: `n` strata along the segment, one sample each.
    Segment { a: Vec2, b: Vec2 },
}

impl StartRegion {
    pub fn centre(&self) -> Vec2 {
        match *self {
            StartRegion::Point(p) => p,
            StartRegion::Segment { a, b } => 0.5 * (a + b),
        }
    }

    /// Jittered stratified sample `i` of `n`.
    pub fn sample<R: Rng + ?Sized>(&self, i: u64, n: u64, rng: &mut R) -> Vec2 {
        match *self {
            StartRegion::Point(p) => p,
            StartRegion::Segment { a, b } => {
                let t = (i as f64 + rng.random::<f64>()) / n as f64;
                a + t * (b - a)
            }
        }
    }
}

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
    /// Samples whose stratum held no valid start, which fell back to the
    /// panel centre. Non-zero means the panel is mostly outside the domain.
    pub fallbacks: u64,
}

impl TransitionRow {
    /// `Σ_l P_l u_l + c`: the row applied to local unknown values.
    pub fn apply(&self, values: &[f64]) -> f64 {
        self.constant + self.weights.iter().zip(values).map(|(w, u)| w * u).sum::<f64>()
    }
}

/// Estimate one row by `samples` walks started across `start`, binning the
/// exits. `valid` says whether a candidate start lies in the subdomain.
pub fn estimate_transition<M: ExitMap + ?Sized>(
    boundary: &Boundary,
    cfg: &WalkConfig,
    start: StartRegion,
    valid: &(dyn Fn(Vec2) -> bool + Sync),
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
    let mut fallbacks = 0u64;
    for i in 0..samples {
        // The jitter comes off the same stream as the walk, so a row stays
        // bitwise reproducible and independent of thread count.
        let mut rng: Xoshiro256PlusPlus = walk_rng(key, i);
        let mut x = start.sample(i, samples, &mut rng);
        let mut tries = 0;
        while !valid(x) && tries < MAX_REJECT {
            x = start.sample(i, samples, &mut rng);
            tries += 1;
        }
        if !valid(x) {
            x = start.centre();
            fallbacks += 1;
        }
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
        fallbacks,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::walk_rng;

    /// Each of `n` samples falls in its own stratum, in order, and stays on
    /// the segment. That is what makes the set cover the panel evenly.
    #[test]
    fn stratified_starts_cover_the_panel_once_each() {
        let (a, b) = (Vec2::new(1.0, 2.0), Vec2::new(5.0, 2.0));
        let seg = StartRegion::Segment { a, b };
        let n = 64;
        let key = StreamKey { run_seed: 7, tile_id: 3, query_id: 11 };
        let mut seen = vec![false; n as usize];
        for i in 0..n {
            let mut rng = walk_rng(key, i);
            let p = seg.sample(i, n, &mut rng);
            assert!((p.y - 2.0).abs() < 1e-12, "left the segment: {p:?}");
            let t = (p.x - a.x) / (b.x - a.x);
            let stratum = (t * n as f64).floor() as usize;
            assert_eq!(stratum, i as usize, "sample {i} landed in stratum {stratum}");
            assert!(!seen[stratum]);
            seen[stratum] = true;
        }
        assert!(seen.into_iter().all(|s| s));
        // The midpoint is the limit of the stratified mean, so a row built
        // this way is the panel's average rather than its centre's value.
        assert_eq!(seg.centre(), Vec2::new(3.0, 2.0));
    }

    /// A point region ignores the stratification entirely, so interior
    /// evaluation points keep their exact old streams.
    #[test]
    fn point_starts_do_not_move() {
        let p = Vec2::new(0.25, -1.5);
        let key = StreamKey { run_seed: 1, tile_id: 1, query_id: 1 };
        for i in 0..8 {
            let mut rng = walk_rng(key, i);
            assert_eq!(StartRegion::Point(p).sample(i, 8, &mut rng), p);
        }
    }
}
