//! `wods-mc`: deterministic Walk on Spheres / Walk on Stars estimators.
//!
//! # Problem solved
//! ```text
//!   Δu = 0        in Ω
//!    u = g        on Γ_D   (absorbing)
//! ∂u/∂n = 0       on Γ_N   (reflecting)
//! ```
//! `n` is the outward normal of the domain (into the obstacle). `Γ_D` must be
//! non-empty: with walls only, `u` is fixed only up to a constant and walks
//! never terminate.
//!
//! # Estimator (Sawhney et al. 2023, Walk on Stars, zero Neumann data)
//! At `x`, with `d_D` the distance to `Γ_D` and `d_S` the distance to the
//! nearest silhouette point of `Γ_N`, take the star radius
//! `r = min(d_D, max(d_S, r_min))`. Sample a direction `v` uniformly on the circle
//! (interior `x`) or on the hemisphere around the inward normal (`x ∈ Γ_N`), and
//! move to the first `Γ_N` hit along `x + t v`, `t ≤ r`, else to `x + r v`.
//! With these pdfs and zero Neumann data the boundary term has weight exactly 1
//! (interior: `α = 1`, pdf `1/2π`; on `Γ_N`: `α = 1/2`, pdf `1/π`).
//! The walk stops once `d_D < ε` and returns `g` at the closest point of `Γ_D`.
//!
//! # Bias sources (all controlled by [`WalkConfig`])
//! * `ε`-shell termination: O(ε · |∇u|).
//! * `r_min` clamp near concave silhouettes: O(r_min).
//! * `max_steps` truncation: counted and reported, never silent.
//!
//! # Determinism
//! Every walk draws from its own `Xoshiro256PlusPlus` stream keyed by
//! `(run_seed, tile_id, query_id, sample_index)`; chunk partials are combined
//! in a fixed order, so results are bitwise reproducible across thread counts.
//!
//! # Relation to the paper
//! This is the estimator the paper uses, and nothing more: Walk on Stars
//! (Sawhney et al. 2023) as reviewed in §4.1 of Jambon et al., *Walk on
//! Decomposed Subdomains* (ACM TOG 45(4) Art. 132, 2026), used to sample the
//! Poisson kernel. The homogeneous case only: `f = 0` and `h = 0`.
//! [`estimate_transition`] is the tabulation of §4.2 — exits binned into
//! panels by counting hits. See `docs/paper-map.md`.
mod estimate;
mod rng;
mod transition;
mod walk;

pub use estimate::{Estimate, estimate_point, estimate_points};
pub use rng::{StreamKey, walk_rng};
pub use transition::{ExitContribution, ExitMap, StartRegion, TransitionRow, estimate_transition};
pub use walk::{Exit, Problem, ScalarField, StepInfo, WalkConfig, WalkSample, first_passage, walk, walk_observed};

use wods_geom::Vec2;

#[derive(Debug, thiserror::Error)]
pub enum McError {
    #[error("invalid walk configuration: {0}")]
    InvalidConfig(&'static str),
    #[error("problem has no absorbing (Dirichlet) boundary; pure-Neumann problems are ill-posed")]
    NoDirichlet,
    #[error("non-finite walk value at query {x:?}, sample {sample}")]
    NonFinite { x: Vec2, sample: u64 },
}
