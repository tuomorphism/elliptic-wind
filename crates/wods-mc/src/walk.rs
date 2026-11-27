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
        if !pos(self.silhouette_tol) {
            return Err(McError::InvalidConfig("silhouette_tol must be positive"));
        }
        if self.max_steps == 0 {
            return Err(McError::InvalidConfig("max_steps must be at least 1"));
        }
        Ok(())
    }
}

pub type ScalarField<'a> = &'a (dyn Fn(Vec2) -> f64 + Sync);

/// Wall flux `h(z, n) = ∂u/∂n` at wall point `z`, given the outward normal `n`
/// of the flow domain there (pointing into the obstacle).
pub type FluxField<'a> = &'a (dyn Fn(Vec2, Vec2) -> f64 + Sync);

/// Interior data of a walk: source `f` (`-Δu = f`) and wall flux `h`.
#[derive(Clone, Copy, Default)]
pub struct WalkData<'a> {
    pub source: Option<ScalarField<'a>>,
    pub flux: Option<FluxField<'a>>,
}

/// Boundary geometry plus data: `g` on `Γ_D`, optional source `f` (`-Δu = f`)
/// and optional wall flux `h = ∂u/∂n` on `Γ_N` (zero if absent).
///
/// Flux orientation: `n` is the left normal of each reflecting segment, which
/// must therefore point out of the flow domain (domain on the right of every
/// wall, i.e. counter-clockwise obstacle polygons).
#[derive(Clone, Copy)]
pub struct Problem<'a> {
    boundary: &'a Boundary,
    dirichlet: ScalarField<'a>,
    source: Option<ScalarField<'a>>,
    flux: Option<FluxField<'a>>,
}

impl<'a> Problem<'a> {
    pub fn new(boundary: &'a Boundary, dirichlet: ScalarField<'a>) -> Result<Self, McError> {
        if !boundary.has_dirichlet() {
            return Err(McError::NoDirichlet);
        }
        Ok(Self { boundary, dirichlet, source: None, flux: None })
    }

    pub fn with_source(mut self, source: ScalarField<'a>) -> Self {
        self.source = Some(source);
        self
    }

    pub fn with_flux(mut self, flux: FluxField<'a>) -> Self {
        self.flux = Some(flux);
        self
    }

    pub fn data(&self) -> WalkData<'a> {
        WalkData { source: self.source, flux: self.flux }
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

    pub fn flux(&self) -> Option<FluxField<'a>> {
        self.flux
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
    /// Accumulated interior contributions: source `Σ (r²/4) f(y)` and wall
    /// flux `Σ (1/α) L G_B h`.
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
    data: WalkData<'_>,
    cfg: &WalkConfig,
    x0: Vec2,
    rng: &mut R,
    mut on_step: impl FnMut(StepInfo),
) -> Exit {
    let b = boundary;
    let mut x = x0;
    // (inward normal, segment) if the walker currently sits on Γ_N.
    let mut wall: Option<(Vec2, usize)> = None;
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
            let ds = b.silhouette_distance(x, cfg.silhouette_tol, wall.map(|w| w.0));
            cd.distance.min(ds.max(cfg.min_star_radius))
        };
        on_step(StepInfo { x, radius: r, on_neumann: wall.is_some() });
        // Rays skip only the wall the walker stands on; every other hit
        // counts however close (see `Boundary::ray_neumann`).
        let (normal, skip) = (wall.map(|w| w.0), wall.map(|w| w.1));

        if let Some(f) = data.source {
            let w = sample_direction(rng, normal);
            let rho = r * (rng.random::<f64>() * rng.random::<f64>()).sqrt();
            if b.ray_neumann(x, w, rho, skip).is_none() {
                source_acc += 0.25 * r * r * f(x + rho * w);
            }
        }

        // Wall flux: one length-uniform point z on the walls inside the star,
        // weight (1/α) L G_B(x, z) h(z) with α = 1/2 on a wall, 1 inside.
        if let Some(h) = data.flux
            && let Some(z) = b.sample_neumann_in_disc(x, r, rng.random::<f64>())
        {
            let d = (z.point - x).length();
            if d > 0.0 {
                let green = (r / d).ln() / std::f64::consts::TAU;
                let inv_alpha = if wall.is_some() { 2.0 } else { 1.0 };
                source_acc += inv_alpha * z.total_length * green * h(z.point, z.normal);
            }
        }

        let v = sample_direction(rng, normal);
        match b.ray_neumann(x, v, r, skip) {
            Some(hit) => {
                x = hit.point;
                wall = Some((hit.normal, hit.segment));
            }
            None => {
                x += r * v;
                wall = None;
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
    let e = first_passage(problem.boundary, problem.data(), cfg, x0, rng, on_step);
    on_exit(e.position);
    WalkSample { value: e.source + (problem.dirichlet)(e.point), steps: e.steps, terminated: e.terminated }
}
