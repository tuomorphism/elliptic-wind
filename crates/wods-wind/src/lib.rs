//! `wods-wind`: streamlines and diagnostics on a sampled velocity field.
//!
//! Monte Carlo velocity estimates cost hundreds of walks each, so streamlines
//! are not integrated against the solver directly. Instead the solver fills a
//! [`VelocityGrid`] of cell-centred estimates, and streamlines are traced
//! through its bilinear interpolant.
//!//!
//! # Relation to the paper
//! Entirely ours. Jambon et al. compute potential values and trace their
//! streamlines with a midpoint integrator on the resulting field; velocities
//! come from the gradient estimator in `wods-mc`, which is itself an extension
//! (see `docs/paper-map.md`).
//! # Conventions
//! * Cell `(i, j)` has centre `min + ((i + ½), (j + ½))·cell`, row-major from
//!   the bottom row. Cells may be empty (`None`): inside buildings, or too
//!   close to a wall to estimate.
//! * Interpolation uses the four surrounding centres; empty corners are
//!   dropped and the remaining weights renormalised, provided they carry at
//!   least [`MIN_WEIGHT`] of the bilinear weight. Otherwise there is no data.
//! * Streamlines are integrated in arc length with classical RK4 on the unit
//!   direction `u/|u|`, so points are evenly spaced by `step` metres
//!   regardless of speed. Each stage stops on empty data or stagnation.

use serde::{Deserialize, Serialize};
use wods_geom::Vec2;

/// Minimum total bilinear weight of non-empty corners for a sample to count.
pub const MIN_WEIGHT: f64 = 0.25;

#[derive(Clone, Debug)]
pub struct VelocityGrid {
    pub min: Vec2,
    pub cell: f64,
    pub nx: usize,
    pub ny: usize,
    data: Vec<Option<Vec2>>,
}

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum WindError {
    #[error("invalid velocity grid: {0}")]
    InvalidGrid(&'static str),
}

impl VelocityGrid {
    pub fn new(min: Vec2, cell: f64, nx: usize, ny: usize, data: Vec<Option<Vec2>>) -> Result<Self, WindError> {
        if !(cell > 0.0 && cell.is_finite()) || nx < 2 || ny < 2 {
            return Err(WindError::InvalidGrid("need a positive cell size and at least 2 × 2 cells"));
        }
        if data.len() != nx * ny {
            return Err(WindError::InvalidGrid("data length must be nx · ny"));
        }
        if data.iter().flatten().any(|v| !v.is_finite()) {
            return Err(WindError::InvalidGrid("non-finite velocity"));
        }
        Ok(Self { min, cell, nx, ny, data })
    }

    /// Fill from a function evaluated at cell centres.
    pub fn from_fn(min: Vec2, cell: f64, nx: usize, ny: usize, f: impl Fn(Vec2) -> Option<Vec2>) -> Result<Self, WindError> {
        let data = (0..nx * ny).map(|k| f(min + Vec2::new((k % nx) as f64 + 0.5, (k / nx) as f64 + 0.5) * cell)).collect();
        Self::new(min, cell, nx, ny, data)
    }

    pub fn get(&self, i: usize, j: usize) -> Option<Vec2> {
        (i < self.nx && j < self.ny).then(|| self.data[j * self.nx + i]).flatten()
    }

    pub fn max(&self) -> Vec2 {
        self.min + Vec2::new(self.nx as f64, self.ny as f64) * self.cell
    }

    /// Bilinear velocity at `p` (see module docs), `None` outside the grid or without data.
    pub fn sample(&self, p: Vec2) -> Option<Vec2> {
        let q = (p - self.min) / self.cell - Vec2::splat(0.5);
        if !(q.x >= -0.5 && q.y >= -0.5 && q.x <= self.nx as f64 - 0.5 && q.y <= self.ny as f64 - 0.5) {
            return None;
        }
        let (i0, j0) = (q.x.floor().clamp(0.0, (self.nx - 2) as f64), q.y.floor().clamp(0.0, (self.ny - 2) as f64));
        let (fx, fy) = ((q.x - i0).clamp(0.0, 1.0), (q.y - j0).clamp(0.0, 1.0));
        let (i0, j0) = (i0 as usize, j0 as usize);
        let mut acc = Vec2::ZERO;
        let mut wsum = 0.0;
        for (di, dj, w) in [(0, 0, (1.0 - fx) * (1.0 - fy)), (1, 0, fx * (1.0 - fy)), (0, 1, (1.0 - fx) * fy), (1, 1, fx * fy)] {
            if let Some(v) = self.get(i0 + di, j0 + dj) {
                acc += w * v;
                wsum += w;
            }
        }
        (wsum >= MIN_WEIGHT).then(|| acc / wsum)
    }

    /// Central-difference divergence and vorticity `∂v/∂x − ∂u/∂y` per cell,
    /// where all four neighbours are present.
    pub fn diagnostics(&self) -> (Vec<Option<f64>>, Vec<Option<f64>>) {
        let h2 = 2.0 * self.cell;
        let mut div = vec![None; self.nx * self.ny];
        let mut vort = vec![None; self.nx * self.ny];
        for j in 1..self.ny - 1 {
            for i in 1..self.nx - 1 {
                if let (Some(e), Some(w), Some(n), Some(s)) =
                    (self.get(i + 1, j), self.get(i - 1, j), self.get(i, j + 1), self.get(i, j - 1))
                {
                    div[j * self.nx + i] = Some((e.x - w.x) / h2 + (n.y - s.y) / h2);
                    vort[j * self.nx + i] = Some((e.y - w.y) / h2 - (n.x - s.x) / h2);
                }
            }
        }
        (div, vort)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StreamlineConfig {
    /// Arc-length step (m).
    pub step: f64,
    pub max_length: f64,
    /// Stop where the interpolated speed falls below this (m/s).
    pub min_speed: f64,
    /// Trace against the flow (for joining a line through a seed).
    pub backward: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Stop {
    /// Left the grid.
    LeftDomain,
    /// Next point would be inside an obstacle (an interpolation artefact for
    /// potential flow, which has zero wall penetration).
    Blocked,
    /// No interpolable data (near walls, where cells are empty).
    NoData,
    Stagnation,
    MaxLength,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Streamline {
    pub points: Vec<[f64; 2]>,
    pub stop: Stop,
    pub length: f64,
    /// Mean |turning angle| per metre (rad/m); a smoothness measure.
    pub mean_curvature: f64,
}

enum Stage {
    Dir(Vec2),
    Stop(Stop),
}

fn direction(grid: &VelocityGrid, p: Vec2, min_speed: f64, sign: f64) -> Stage {
    match grid.sample(p) {
        None => {
            let (lo, hi) = (grid.min, grid.max());
            if p.x < lo.x || p.y < lo.y || p.x > hi.x || p.y > hi.y { Stage::Stop(Stop::LeftDomain) } else { Stage::Stop(Stop::NoData) }
        }
        Some(v) if v.length() < min_speed => Stage::Stop(Stop::Stagnation),
        Some(v) => Stage::Dir(sign * v.normalize()),
    }
}

/// Trace a streamline from `seed` along the flow. `blocked(p)` reports
/// points inside obstacles.
pub fn trace(grid: &VelocityGrid, seed: Vec2, cfg: &StreamlineConfig, blocked: impl Fn(Vec2) -> bool) -> Streamline {
    let h = cfg.step;
    let mut p = seed;
    let mut pts = vec![p];
    let mut turning = 0.0;
    let mut last_dir: Option<Vec2> = None;
    let max_steps = (cfg.max_length / h).ceil() as usize;
    let stop = 'walk: {
        if blocked(p) {
            break 'walk Stop::Blocked;
        }
        for _ in 0..max_steps {
            let mut k = [Vec2::ZERO; 4];
            for (s, off) in [0.0, 0.5, 0.5, 1.0].into_iter().enumerate() {
                let q = if s == 0 { p } else { p + off * h * k[s - 1] };
                match direction(grid, q, cfg.min_speed, if cfg.backward { -1.0 } else { 1.0 }) {
                    Stage::Dir(d) => k[s] = d,
                    Stage::Stop(why) => break 'walk why,
                }
            }
            let d = (k[0] + 2.0 * k[1] + 2.0 * k[2] + k[3]) / 6.0;
            let next = p + h * d;
            if blocked(next) {
                break 'walk Stop::Blocked;
            }
            if let Some(l) = last_dir {
                turning += l.angle_to(d).abs();
            }
            last_dir = Some(d);
            p = next;
            pts.push(p);
        }
        Stop::MaxLength
    };
    let steps = pts.len() - 1;
    let length = steps as f64 * h;
    // n steps give n − 1 turning angles, spaced one step apart.
    let mean_curvature = if steps >= 2 { turning / ((steps - 1) as f64 * h) } else { 0.0 };
    Streamline { points: pts.iter().map(|q| [q.x, q.y]).collect(), stop, length, mean_curvature }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cfg(step: f64) -> StreamlineConfig {
        StreamlineConfig { step, max_length: 1e4, min_speed: 1e-6, backward: false }
    }

    #[test]
    fn uniform_flow_gives_straight_lines() {
        let g = VelocityGrid::from_fn(Vec2::ZERO, 1.0, 20, 10, |_| Some(Vec2::new(2.0, 1.0))).unwrap();
        let s = trace(&g, Vec2::new(1.0, 1.0), &cfg(0.5), |_| false);
        assert_eq!(s.stop, Stop::LeftDomain);
        let dir = Vec2::new(2.0, 1.0).normalize();
        for p in &s.points {
            let r = Vec2::new(p[0], p[1]) - Vec2::new(1.0, 1.0);
            assert!(r.perp_dot(dir).abs() < 1e-12);
        }
        assert!(s.mean_curvature < 1e-12);
    }

    #[test]
    fn rk4_closes_a_circle() {
        // Rigid rotation: bilinear interpolation of a linear field is exact.
        let g = VelocityGrid::from_fn(Vec2::splat(-2.0), 0.1, 40, 40, |p| Some(Vec2::new(-p.y, p.x))).unwrap();
        let mut c = cfg(0.01);
        c.max_length = std::f64::consts::TAU; // one revolution of radius 1
        let s = trace(&g, Vec2::new(1.0, 0.0), &c, |_| false);
        assert_eq!(s.stop, Stop::MaxLength);
        // Steps round up, so compare with the analytic point at the traced length.
        let end = s.points.last().unwrap();
        let want = Vec2::from_angle(s.length);
        assert!((Vec2::new(end[0], end[1]) - want).length() < 1e-8, "{end:?} vs {want}");
        assert!((s.mean_curvature - 1.0).abs() < 1e-3); // curvature of the unit circle
    }

    /// Cylinder flow on a grid: the traced line keeps the analytic stream
    /// function y (1 − a²/r²) nearly constant and stops cleanly.
    #[test]
    fn cylinder_streamline_follows_the_stream_function() {
        const A: f64 = 0.5;
        let vel = |p: Vec2| {
            if p.length() < A {
                return None;
            }
            let r4 = p.length_squared().powi(2);
            Some(Vec2::new(1.0 + A * A * (p.y * p.y - p.x * p.x) / r4, -2.0 * A * A * p.x * p.y / r4))
        };
        let g = VelocityGrid::from_fn(Vec2::splat(-2.0), 0.02, 200, 200, vel).unwrap();
        let stream = |p: Vec2| p.y * (1.0 - A * A / p.length_squared());
        let seed = Vec2::new(-1.9, 0.3);
        let s = trace(&g, seed, &cfg(0.005), |p| p.length() < A);
        assert_eq!(s.stop, Stop::LeftDomain);
        let s0 = stream(seed);
        let drift = s.points.iter().map(|p| (stream(Vec2::new(p[0], p[1])) - s0).abs()).fold(0.0, f64::max);
        assert!(drift < 2e-3, "stream function drift {drift}");
        assert!(s.points.last().unwrap()[0] > 1.9);
    }

    #[test]
    fn backward_retraces_forward() {
        let g = VelocityGrid::from_fn(Vec2::splat(-2.0), 0.1, 40, 40, |p| Some(Vec2::new(-p.y, p.x))).unwrap();
        let mut c = cfg(0.01);
        c.max_length = 1.0;
        let f = trace(&g, Vec2::X, &c, |_| false);
        let end = f.points.last().unwrap();
        c.backward = true;
        let b = trace(&g, Vec2::new(end[0], end[1]), &c, |_| false);
        let back = b.points.last().unwrap();
        assert!((Vec2::new(back[0], back[1]) - Vec2::X).length() < 1e-8);
    }

    #[test]
    fn stops_at_walls_and_missing_data() {
        let g = VelocityGrid::from_fn(Vec2::ZERO, 1.0, 10, 3, |p| (p.x < 6.0).then_some(Vec2::X)).unwrap();
        let s = trace(&g, Vec2::new(0.5, 1.5), &cfg(0.25), |_| false);
        assert_eq!(s.stop, Stop::NoData);
        let s = trace(&g, Vec2::new(0.5, 1.5), &cfg(0.25), |p| p.x > 3.0);
        assert_eq!(s.stop, Stop::Blocked);
        assert!(s.points.iter().all(|p| p[0] <= 3.0));
    }

    #[test]
    fn diagnostics_of_linear_fields() {
        // u = (x, −y): divergence 0, vorticity 0. u = (−y, x): divergence 0, vorticity 2.
        let g = VelocityGrid::from_fn(Vec2::ZERO, 0.5, 8, 8, |p| Some(Vec2::new(p.x, -p.y))).unwrap();
        let (d, w) = g.diagnostics();
        assert!(d.iter().flatten().all(|v| v.abs() < 1e-12) && w.iter().flatten().all(|v| v.abs() < 1e-12));
        let g = VelocityGrid::from_fn(Vec2::ZERO, 0.5, 8, 8, |p| Some(Vec2::new(-p.y, p.x))).unwrap();
        let (_, w) = g.diagnostics();
        assert!(w.iter().flatten().all(|v| (v - 2.0).abs() < 1e-12));
        assert!(d.iter().filter(|v| v.is_some()).count() == 36);
    }
}
