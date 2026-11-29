//! `wods-mc`: deterministic Walk on Spheres / Walk on Stars estimators.
//!
//! # Problem solved
//! ```text
//!   -Δu = f        in Ω
//!     u = g        on Γ_D   (absorbing)
//!  ∂u/∂n = h       on Γ_N   (reflecting; h = 0 unless flux data is given)
//! ```
//! `n` is the outward normal of the domain (into the obstacle).
//! Note the sign: `f` is a *positive source* (`-Δu = f`). `Γ_D` must be non-empty.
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
//! Wall flux (Green's identity, `n` outward): `α u(x) = ∮ P u + ∫_{Γ_N∩St} G_B h
//! + ∫_St G_B f`. Each step samples one point `z` uniformly by length on the
//! walls inside the star (all of which a valid star sees) and adds
//! `(1/α) L G_B(x, z) h(z)`, where `L` is that wall length.
//! With `Γ_N = ∅` this is exactly Walk on Spheres.
//!
//! Source term: one sample per step, `y = x + ρ w` with an independent direction
//! `w` (same pdf as `v`) and `ρ = r √(U₁U₂)`, i.e. `y` drawn from the ball Green's
//! function `G_r(x,y) = ln(r/|y-x|) / 2π`, which has mass `r²/4`. The
//! contribution is `(r²/4) f(y)` if `y` is visible from `x` (inside the star),
//! else 0. The same weight holds on `Γ_N` (hemisphere pdf × 1/α cancel).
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

//! # Relation to the paper
//! The value estimator is Walk on Stars (Sawhney et al. 2023) as reviewed in
//! §4.1 of Jambon et al., *Walk on Decomposed Subdomains* (ACM TOG 45(4) Art.
//! 132, 2026), which uses it to sample the Poisson kernel. Three things here
//! go beyond that paper, which treats only `f = 0`, `h = 0`:
//! * the **source term** `f` and the **wall-flux term** `h`, sampled from the
//!   disc's Green's function and the visible wall respectively (walkthrough
//!   part 2);
//! * the **gradient estimator** and its **mirror balls** — the paper computes
//!   values only (walkthrough part 5);
//! * the **visibility requirement** on flux samples. Standard in Walk on
//!   Stars, but see finding F1 in `docs/status.md`: it is not yet enforced
//!   here, and the urban fields carry an unmeasured bias until it is.
//!
//! See `docs/paper-map.md` for the section-by-section mapping.
mod estimate;
mod gradient;
mod rng;
mod transition;
mod walk;

pub use estimate::{estimate_point, estimate_points, Estimate};
pub use gradient::{estimate_gradient, estimate_gradient_row, mirror_ball_at, GradientEstimate, GradientRow};
pub use rng::{walk_rng, StreamKey};
pub use transition::{estimate_transition, ExitContribution, ExitMap, TransitionRow, MAX_STENCIL};
pub use walk::{
    first_passage, walk, walk_observed, Exit, FluxField, Problem, ScalarField, StepInfo, WalkConfig, WalkData, WalkSample,
};

use wods_geom::Vec2;

#[derive(Debug, thiserror::Error)]
pub enum McError {
    #[error("invalid walk configuration: {0}")]
    InvalidConfig(&'static str),
    #[error("problem has no absorbing (Dirichlet) boundary; pure-Neumann problems are ill-posed")]
    NoDirichlet,
    #[error("point {x:?} is only {radius:.3e} from a boundary; too close for a gradient estimate")]
    TooCloseToBoundary { x: Vec2, radius: f64 },
    #[error("non-finite walk value at query {x:?}, sample {sample}")]
    NonFinite { x: Vec2, sample: u64 },
}
