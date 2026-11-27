//! Gradient estimator `∇u(x)` (velocity for potential flow, `u = ∇φ`).
//!
//! # Formula
//! Let `R = min(d_D(x), d_N(x))`: the ball `B(x, R)` contains no absorbing and
//! no reflecting boundary. Differentiating the ball representation
//! `u(x) = ∮ P u + ∫ G f` with respect to the centre gives, in 2D,
//!
//! ```text
//!   ∇u(x) = (2/R) E_ν[ u(x + Rν) ν ]  +  ∫_B ∇ₓG_B(x, z) f(z) dz,
//!   ∇ₓG_B(x, z) = (z − x)/(2π) · (1/|z−x|² − 1/R²),
//! ```
//!
//! with `ν` uniform on the unit circle. `u(x ± Rν)` is estimated by continuing
//! a Walk on Stars from each sphere point.
//!
//! # Variance reduction
//! *Antithetic pairs*: every sample uses `ν` and `−ν`, giving
//! `(u(x+Rν) − u(x−Rν)) ν / R`. The constant part of `u` cancels exactly and a
//! linear `u` is recovered from the sphere values alone.
//!
//! Source term in polar coordinates around `x`: `z = x + r e`, the integrand
//! times `r` is `e (1 − r²/R²) f(z) / 2π` (bounded), so with `θ` uniform and
//! `r ~ U[0, R]` one sample is `R (1 − r²/R²) f(z) e`; it is paired with `−e`.
//!
//! # Limits
//! Variance grows like `1/R²`: gradients right next to walls (or the absorbing
//! boundary of the local domain) are noisy. Points closer than
//! `min_ball_radius` to any boundary are rejected rather than estimated badly.

use rand::Rng;
use rand_xoshiro::Xoshiro256PlusPlus;
use serde::{Deserialize, Serialize};
use wods_geom::{Boundary, Vec2};

use crate::{first_passage, walk_rng, ExitMap, McError, ScalarField, StreamKey, WalkConfig};

/// Raw gradient-sampling result, linear in the local unknowns.
#[derive(Clone, Debug, PartialEq)]
pub struct GradientRow {
    /// `E[∂Y/∂u_l]` per component: `∇u = Σ_l (wx_l, wy_l) u_l + constant`.
    pub weights_x: Vec<f64>,
    pub weights_y: Vec<f64>,
    pub constant: Vec2,
    pub samples: u64,
    pub truncated: u64,
    /// Ball radius used at `x`.
    pub radius: f64,
    /// Per-sample mean and covariance `[[xx, xy], [xy, yy]]` of the gradient,
    /// if node values were given.
    pub value_stats: Option<(Vec2, [[f64; 2]; 2])>,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct GradientEstimate {
    pub mean: Vec2,
    /// Componentwise standard error.
    pub std_error: Vec2,
    pub samples: u64,
    pub radius: f64,
}

/// Map one exit: adds `scale · w_l` into `acc`, returns `(constant part, value)`
/// where `value` also includes `Σ w_l v_l` when node values are given.
#[inline]
fn eval<M: ExitMap + ?Sized>(map: &M, e: &crate::Exit, values: Option<&[f64]>, acc: &mut [f64], scale: f64) -> (f64, f64) {
    let c = map.map(e.segment, e.point);
    let c0 = c.constant + e.source;
    let mut y = c0;
    for &(j, w) in &c.nodes {
        if w != 0.0 {
            acc[j as usize] += scale * w;
            if let Some(v) = values {
                y += w * v[j as usize];
            }
        }
    }
    (c0, y)
}

/// Sample `∇u(x)` in a local domain whose exits are mapped by `map`
/// (see [`crate::estimate_transition`] for the exit-map contract).
#[allow(clippy::too_many_arguments)]
pub fn estimate_gradient_row<M: ExitMap + ?Sized>(
    boundary: &Boundary,
    source: Option<ScalarField<'_>>,
    cfg: &WalkConfig,
    x: Vec2,
    samples: u64,
    min_ball_radius: f64,
    key: StreamKey,
    map: &M,
    values: Option<&[f64]>,
) -> Result<GradientRow, McError> {
    cfg.validate()?;
    if samples < 2 {
        return Err(McError::InvalidConfig("need at least 2 samples"));
    }
    let l = map.local_count();
    if values.is_some_and(|v| v.len() != l) {
        return Err(McError::InvalidConfig("values length must equal local_count"));
    }
    let d_d = boundary.closest_dirichlet(x).ok_or(McError::NoDirichlet)?.distance;
    let d_n = boundary.closest_neumann(x).map_or(f64::INFINITY, |c| c.distance);
    // Stay a hair inside the ball so sphere points are strictly interior.
    let radius = d_d.min(d_n) * (1.0 - 1e-9);
    if radius < min_ball_radius.max(cfg.epsilon) {
        return Err(McError::TooCloseToBoundary { x, radius });
    }
    let inv_r = 1.0 / radius;
    let (mut wx, mut wy) = (vec![0.0; l], vec![0.0; l]);
    let mut constant = Vec2::ZERO;
    let (mut truncated, mut n_done) = (0u64, 0u64);
    let mut mean = Vec2::ZERO;
    let mut m2 = [[0.0f64; 2]; 2];
    let mut scratch = vec![0.0; l];
    for i in 0..samples {
        let mut rng: Xoshiro256PlusPlus = walk_rng(key, i);
        let nu = Vec2::from_angle(std::f64::consts::TAU * rng.random::<f64>());
        let ep = first_passage(boundary, source, cfg, x + radius * nu, &mut rng, |_| {});
        let em = first_passage(boundary, source, cfg, x - radius * nu, &mut rng, |_| {});
        truncated += u64::from(!ep.terminated) + u64::from(!em.terminated);

        // d(sample)/du_l = (w_l(+) − w_l(−)) ν / R; constants likewise.
        scratch.iter_mut().for_each(|s| *s = 0.0);
        let (cp, yp) = eval(map, &ep, values, &mut scratch, 1.0);
        let (cm, ym) = eval(map, &em, values, &mut scratch, -1.0);
        let mut src = Vec2::ZERO;
        if let Some(f) = source {
            let e = Vec2::from_angle(std::f64::consts::TAU * rng.random::<f64>());
            let r = radius * rng.random::<f64>();
            let w = radius * (1.0 - (r * inv_r).powi(2));
            src = w * (f(x + r * e) - f(x - r * e)) * 0.5 * e;
        }
        let c = (cp - cm) * inv_r * nu + src;
        if !c.is_finite() || (values.is_some() && !(yp.is_finite() && ym.is_finite())) {
            return Err(McError::NonFinite { x, sample: i });
        }
        constant += c;
        for (k, s) in scratch.iter().enumerate() {
            if *s != 0.0 {
                wx[k] += s * inv_r * nu.x;
                wy[k] += s * inv_r * nu.y;
            }
        }
        if values.is_some() {
            let g = (yp - ym) * inv_r * nu + src;
            n_done += 1;
            let d = g - mean;
            mean += d / n_done as f64;
            let d2 = g - mean;
            m2[0][0] += d.x * d2.x;
            m2[0][1] += d.x * d2.y;
            m2[1][1] += d.y * d2.y;
        }
    }
    let inv = 1.0 / samples as f64;
    wx.iter_mut().chain(wy.iter_mut()).for_each(|w| *w *= inv);
    let value_stats = values.map(|_| {
        let k = 1.0 / (samples - 1) as f64;
        (mean, [[m2[0][0] * k, m2[0][1] * k], [m2[0][1] * k, m2[1][1] * k]])
    });
    Ok(GradientRow { weights_x: wx, weights_y: wy, constant: constant * inv, samples, truncated, radius, value_stats })
}

/// Exit map for a plain [`crate::Problem`]: every exit is Dirichlet data.
struct DirichletMap<'a>(ScalarField<'a>);

impl ExitMap for DirichletMap<'_> {
    fn local_count(&self) -> usize {
        0
    }
    fn map(&self, _segment: usize, point: Vec2) -> crate::ExitContribution {
        crate::ExitContribution::constant((self.0)(point))
    }
}

/// `∇u(x)` for an untiled problem with `samples` antithetic pairs.
pub fn estimate_gradient(
    problem: &crate::Problem<'_>,
    cfg: &WalkConfig,
    x: Vec2,
    samples: u64,
    min_ball_radius: f64,
    key: StreamKey,
) -> Result<GradientEstimate, McError> {
    let map = DirichletMap(problem.dirichlet());
    let row = estimate_gradient_row(problem.boundary(), problem.source(), cfg, x, samples, min_ball_radius, key, &map, Some(&[]))?;
    if row.truncated > 0 {
        return Err(McError::InvalidConfig("walks hit max_steps while estimating a gradient"));
    }
    let (mean, cov) = row.value_stats.expect("values were supplied");
    let n = samples as f64;
    Ok(GradientEstimate {
        mean,
        std_error: Vec2::new((cov[0][0] / n).sqrt(), (cov[1][1] / n).sqrt()),
        samples,
        radius: row.radius,
    })
}
