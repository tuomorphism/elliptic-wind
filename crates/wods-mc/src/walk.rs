use rand::Rng;
use wods_geom::{Boundary, Vec2};

use crate::McError;

/// Tolerances and limits, all absolute lengths. See crate docs for the bias each controls.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WalkConfig {
    /// Absorbing shell width `ε`.
    pub epsilon: f64,
    /// Lower clamp on the silhouette distance, avoids stalling at concave corners.
    pub min_star_radius: f64,
    /// Walks still running after this many steps are truncated (and reported).
    pub max_steps: u32,
    /// Rays from a walker sitting on a wall ignore hits with `t ≤ ray_offset`
    /// (self-intersection guard). Rays from interior points use `t > 0`.
    pub ray_offset: f64,
    /// Points closer than this to an edge line count as on it (silhouette test).
    pub silhouette_tol: f64,
}

impl WalkConfig {
    /// Defaults scaled to a characteristic domain length (e.g. [`Boundary::scale`]).
    pub fn for_scale(scale: f64) -> Self {
        Self {
            epsilon: 1e-4 * scale,
            min_star_radius: 1e-4 * scale,
            max_steps: 10_000,
            ray_offset: 1e-9 * scale,
            silhouette_tol: 1e-9 * scale,
        }
    }

    pub fn validate(&self) -> Result<(), McError> {
        let pos = |v: f64| v > 0.0 && v.is_finite();
        if !pos(self.epsilon) {
            return Err(McError::InvalidConfig("epsilon must be positive and finite"));
        }
        if !pos(self.min_star_radius) {
            return Err(McError::InvalidConfig("min_star_radius must be positive and finite"));
        }
        if !pos(self.ray_offset) || !pos(self.silhouette_tol) {
            return Err(McError::InvalidConfig("ray_offset and silhouette_tol must be positive"));
        }
        if self.ray_offset >= self.epsilon {
            return Err(McError::InvalidConfig("ray_offset must be much smaller than epsilon"));
        }
        if self.max_steps == 0 {
            return Err(McError::InvalidConfig("max_steps must be at least 1"));
        }
        Ok(())
    }
}

pub type ScalarField<'a> = &'a (dyn Fn(Vec2) -> f64 + Sync);

/// Boundary geometry plus data: `g` on `Γ_D`, optional source `f` (`-Δu = f`).
#[derive(Clone, Copy)]
pub struct Problem<'a> {
    boundary: &'a Boundary,
    dirichlet: ScalarField<'a>,
    source: Option<ScalarField<'a>>,
}

impl<'a> Problem<'a> {
    pub fn new(boundary: &'a Boundary, dirichlet: ScalarField<'a>) -> Result<Self, McError> {
        if !boundary.has_dirichlet() {
            return Err(McError::NoDirichlet);
        }
        Ok(Self { boundary, dirichlet, source: None })
    }

    pub fn with_source(mut self, source: ScalarField<'a>) -> Self {
        self.source = Some(source);
        self
    }

    pub fn boundary(&self) -> &'a Boundary {
        self.boundary
    }

    pub fn dirichlet(&self) -> ScalarField<'a> {
        self.dirichlet
    }

    pub fn source(&self) -> Option<ScalarField<'a>> {
        self.source
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WalkSample {
    pub value: f64,
    pub steps: u32,
    /// `false` if the walk hit `max_steps`; `value` then uses the closest `Γ_D` point.
    pub terminated: bool,
}

/// Uniform direction on the circle, or on the half-circle around `normal`.
#[inline]
fn sample_direction<R: Rng + ?Sized>(rng: &mut R, normal: Option<Vec2>) -> Vec2 {
    match normal {
        None => Vec2::from_angle(std::f64::consts::TAU * rng.random::<f64>()),
        Some(n) => {
            let th = std::f64::consts::PI * (rng.random::<f64>() - 0.5);
            let (s, c) = th.sin_cos();
            c * n + s * n.perp()
        }
    }
}

/// One step of a walk, as reported to a step observer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepInfo {
    /// Position at the start of the step.
    pub x: Vec2,
    /// Star radius used for this step.
    pub radius: f64,
    /// Whether `x` was on the reflecting boundary.
    pub on_neumann: bool,
}

/// Where and how a walk left the domain.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Exit {
    /// Closest point on the absorbing boundary to the final walker position.
    pub point: Vec2,
    /// Absorbing segment index of `point` (see [`wods_geom::ClosestPoint::segment`]).
    pub segment: usize,
    /// Final walker position (within `ε` of `point` unless truncated).
    pub position: Vec2,
    /// Accumulated source contribution `Σ (r²/4) f(y)`.
    pub source: f64,
    pub steps: u32,
    /// `false` if the walk hit `max_steps`.
    pub terminated: bool,
}

/// Core Walk on Stars first-passage sampler: runs one walk from `x0` until it
/// is within `ε` of the absorbing boundary and reports the exit. Callers attach
/// boundary data to the exit (`g`, or interpolation onto interface nodes).
///
/// Panics if `boundary` has no absorbing segments: every constructor of a
/// walkable domain ([`Problem::new`], the tile layout) validates this first.
/// Precondition (unchecked): `x0` lies in the domain, not inside an obstacle.
pub fn first_passage<R: Rng + ?Sized>(
    boundary: &Boundary,
    source: Option<ScalarField<'_>>,
    cfg: &WalkConfig,
    x0: Vec2,
    rng: &mut R,
    mut on_step: impl FnMut(StepInfo),
) -> Exit {
    let b = boundary;
    let mut x = x0;
    // Inward normal if the walker currently sits on Γ_N.
    let mut on_neumann: Option<Vec2> = None;
    let mut source_acc = 0.0;
    let closest = |x| b.closest_dirichlet(x).expect("walkable domain must have an absorbing boundary");
    let exit = |x, steps, terminated, source| {
        let cd = closest(x);
        Exit { point: cd.point, segment: cd.segment, position: x, source, steps, terminated }
    };

    for step in 0..cfg.max_steps {
        let cd = closest(x);
        if cd.distance < cfg.epsilon {
            return Exit { point: cd.point, segment: cd.segment, position: x, source: source_acc, steps: step, terminated: true };
        }
        let r = if b.neumann_segments().is_empty() {
            cd.distance
        } else {
            let ds = b.silhouette_distance(x, cfg.silhouette_tol, on_neumann);
            cd.distance.min(ds.max(cfg.min_star_radius))
        };
        on_step(StepInfo { x, radius: r, on_neumann: on_neumann.is_some() });
        // The self-intersection guard only applies on a wall; from an interior
        // point, however close to a wall, every hit counts (else it would leak).
        let t_min = if on_neumann.is_some() { cfg.ray_offset } else { 0.0 };

        if let Some(f) = source {
            let w = sample_direction(rng, on_neumann);
            let rho = r * (rng.random::<f64>() * rng.random::<f64>()).sqrt();
            if b.ray_neumann(x, w, t_min, rho).is_none() {
                source_acc += 0.25 * r * r * f(x + rho * w);
            }
        }

        let v = sample_direction(rng, on_neumann);
        match b.ray_neumann(x, v, t_min, r) {
            Some(hit) => {
                x = hit.point;
                on_neumann = Some(hit.normal);
            }
            None => {
                x += r * v;
                on_neumann = None;
            }
        }
    }
    exit(x, cfg.max_steps, false, source_acc)
}

/// One Walk on Stars sample of `u(x0)`. Precondition: `x0` lies in `Ω`
/// (not inside an obstacle); this is not checked.
#[inline]
pub fn walk<R: Rng + ?Sized>(problem: &Problem<'_>, cfg: &WalkConfig, x0: Vec2, rng: &mut R) -> WalkSample {
    walk_observed(problem, cfg, x0, rng, |_| {}, |_| {})
}

/// [`walk`] with observers for each step and for the final position (for
/// tracing/visualisation; the no-op closures in [`walk`] compile away).
pub fn walk_observed<R: Rng + ?Sized>(
    problem: &Problem<'_>,
    cfg: &WalkConfig,
    x0: Vec2,
    rng: &mut R,
    on_step: impl FnMut(StepInfo),
    mut on_exit: impl FnMut(Vec2),
) -> WalkSample {
    let e = first_passage(problem.boundary, problem.source, cfg, x0, rng, on_step);
    on_exit(e.position);
    WalkSample { value: e.source + (problem.dirichlet)(e.point), steps: e.steps, terminated: e.terminated }
}
