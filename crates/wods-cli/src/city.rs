//! `wods city`: the paper's §7 urban case on real building footprints, with a
//! non-uniform inflow.
//!
//! ```text
//!   Δφ = 0        in the box minus the buildings
//!    φ = φ_far    on the box          (a wind that arrives from the south-west
//! ∂φ/∂n = 0       on every wall        and turns toward the east)
//! ```
//!
//! §7 imposes Dirichlet values interpolated along the horizontal axis, which is
//! a uniform stream. The method never needed the data to be uniform, so this
//! command imposes a wind that veers instead, and nothing about the solve
//! changes: only the function `g` that labels the known panels.
//!
//! # The inflow
//! The data is the trace of [`Veer`], a potential that is harmonic in closed
//! form, so a run with the buildings removed must reproduce it exactly — that
//! is `veering_inflow_matches_its_closed_form` in `wods-solver`. With the
//! buildings in, the same trace is the far-field wind they sit in, and the
//! solve reports how far the flow departs from it.
//!
//! The box is square and the buildings sit inside it with a margin, so no
//! footprint touches the Dirichlet boundary where the data is prescribed.

use std::{fs, path::Path};

use anyhow::{Context, Result};
use wods_geom::{Polygon, Vec2};

use crate::wind::{solve, wall_slip};

/// A wind that arrives from one compass direction and turns across the domain.
///
/// Writing `z = q_x + i q_y` for the offset from the box's south-west corner,
/// the complex velocity `w = ∂φ/∂x - i ∂φ/∂y` is taken to be affine,
/// `w(z) = U e^{-iα} + i (Uκ/L) z`, which is analytic, so
///
/// ```text
///   φ(q) = U [ q_x cos α + q_y sin α - κ q_x q_y / L ]
/// ```
///
/// is harmonic exactly — the cross term `q_x q_y` has zero Laplacian, so the
/// veer costs nothing in consistency. The wind is
///
/// ```text
///   ∇φ(q) = U ( cos α - κ q_y / L,  sin α - κ q_x / L )
/// ```
///
/// which is `U` at angle `α` at the south-west corner and turns clockwise —
/// toward the east — as `q_x` grows. `κ = 0` is the uniform stream of §7
/// rotated to `α`.
#[derive(Clone, Copy, Debug)]
pub struct Veer {
    /// Free-stream speed at the south-west corner.
    pub u: f64,
    /// Inflow direction there, in radians counter-clockwise from east. A wind
    /// *from* the south-west blows toward the north-east, so `α = π/4`.
    pub alpha: f64,
    /// Strength of the turn. Dimensionless; `0` is a uniform stream.
    pub kappa: f64,
    /// The length the turn is measured over: the box side.
    pub scale: f64,
    /// The box's south-west corner, which `q` is measured from.
    pub origin: Vec2,
}

impl Veer {
    pub fn phi(&self, p: Vec2) -> f64 {
        let q = p - self.origin;
        self.u * (q.x * self.alpha.cos() + q.y * self.alpha.sin() - self.kappa * q.x * q.y / self.scale)
    }

    pub fn velocity(&self, p: Vec2) -> Vec2 {
        let q = p - self.origin;
        self.u * Vec2::new(self.alpha.cos() - self.kappa * q.y / self.scale, self.alpha.sin() - self.kappa * q.x / self.scale)
    }

    /// Flow direction at `p`, in radians.
    fn direction(&self, p: Vec2) -> f64 {
        let v = self.velocity(p);
        v.y.atan2(v.x)
    }

    /// Choose `kappa` so the direction at the middle of the east edge is
    /// `veer` radians clockwise of the inflow direction. Monotone in `kappa`
    /// over the usable range, so bisection is enough.
    ///
    /// The turn cannot be pushed arbitrarily far: `∇φ` vanishes at the
    /// north-east corner when `κ = cos α = sin α`, so the search is capped
    /// below that and the caller is told the slowest corner it produced.
    fn with_veer(mut self, veer: f64) -> Result<Self> {
        let east = self.origin + Vec2::new(self.scale, 0.5 * self.scale);
        let cap = 0.9 * self.alpha.cos().min(self.alpha.sin());
        let turn = |k: f64| {
            let mut t = self;
            t.kappa = k;
            self.alpha - t.direction(east)
        };
        anyhow::ensure!(
            veer >= 0.0 && veer < turn(cap),
            "a veer of {:.1}° is out of range for a {:.1}° inflow; the most this field can turn is {:.1}°",
            veer.to_degrees(),
            self.alpha.to_degrees(),
            turn(cap).to_degrees()
        );
        let (mut lo, mut hi) = (0.0, cap);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if turn(mid) < veer { lo = mid } else { hi = mid }
        }
        self.kappa = 0.5 * (lo + hi);
        Ok(self)
    }

    /// The slowest point of the far-field wind inside the box, which is its
    /// north-east corner. Worth printing: a strong veer makes that corner
    /// sluggish, and the flow there says more about the data than the city.
    fn slowest(&self) -> f64 {
        self.velocity(self.origin + Vec2::splat(self.scale)).length() / self.u
    }
}

#[allow(clippy::too_many_arguments)]
pub fn run(
    path: &Path,
    merge_gap: f64,
    simplify: f64,
    margin: f64,
    inflow_deg: f64,
    veer_deg: f64,
    tiles: usize,
    panels: usize,
    samples: u64,
    seed: u64,
    out: Option<&Path>,
) -> Result<()> {
    use wods_geom::io::{footprints, shapefile};

    let data = shapefile::read_shapefile(path)?;
    if let Some(prj) = &data.projection {
        eprintln!("projection: {}", prj.split('"').nth(1).unwrap_or("?"));
    }
    let cfg = footprints::PrepareConfig { merge_gap, simplify, ..Default::default() };
    let prepared = footprints::prepare_obstacles(&data.footprints, &cfg)?;
    let obstacles: Vec<Polygon> = prepared.obstacles;
    anyhow::ensure!(!obstacles.is_empty(), "no usable footprints in {}", path.display());

    // A square box around the data, with a margin, so no wall touches the
    // Dirichlet boundary. Square keeps the collocation grid square, which is
    // what the difference stencil and the figures assume; it costs resolution
    // on the shorter axis.
    let (mut lo, mut hi) = obstacles[0].bounds();
    for o in &obstacles {
        let (a, b) = o.bounds();
        lo = lo.min(a);
        hi = hi.max(b);
    }
    let extent = hi - lo;
    let side = extent.x.max(extent.y) * (1.0 + 2.0 * margin);
    let centre = 0.5 * (lo + hi);
    let min = centre - Vec2::splat(0.5 * side);
    let max = min + Vec2::splat(side);

    let far =
        Veer { u: 1.0, alpha: inflow_deg.to_radians(), kappa: 0.0, scale: side, origin: min }.with_veer(veer_deg.to_radians())?;
    let g = |p: Vec2| far.phi(p);

    let n = tiles * panels;
    eprintln!(
        "{} footprints -> {} obstacles, {} vertices; box {:.0} m square, cells {:.1} m",
        prepared.input_footprints,
        obstacles.len(),
        obstacles.iter().map(|o| o.vertices().len()).sum::<usize>(),
        side,
        side / n as f64
    );
    eprintln!(
        "inflow {:.0}° from the south-west, turning {:.0}° clockwise to {:.0}° by the east edge (κ = {:.3}); \
         the far field's slowest corner is {:.2} of the inflow speed",
        inflow_deg,
        veer_deg,
        inflow_deg - veer_deg,
        far.kappa,
        far.slowest()
    );

    let (grid, solve_s, field_s, unknowns) = solve(&obstacles, &g, min, max, tiles, panels, samples, seed, 0)?;
    eprintln!(
        "T={tiles} B={panels} N={n}, {unknowns} unknown panels, {samples} walks/panel; \
         solve {solve_s:.1}s, interior operators {field_s:.1}s"
    );
    let live = grid.phi.iter().filter(|v| v.is_some()).count();
    eprintln!("  {live} of {} collocation points are outside the buildings ({:.0}%)", n * n, 100.0 * live as f64 / (n * n) as f64);

    // How far the city pushes the wind off the far field it sits in. This is
    // the quantity of interest, not an error: the departure *is* the answer.
    let mut dev: Vec<f64> = Vec::new();
    let mut speeds: Vec<f64> = Vec::new();
    for k in 0..n * n {
        let (i, j) = (k % n, k / n);
        if let Some((v, true)) = grid.velocity_with_quality(i, j) {
            speeds.push(v.length());
            dev.push((v - far.velocity(grid.point(i, j))).length());
        }
    }
    speeds.sort_by(f64::total_cmp);
    dev.sort_by(f64::total_cmp);
    if !speeds.is_empty() {
        let q = |v: &[f64], f: f64| v[((v.len() - 1) as f64 * f) as usize];
        eprintln!(
            "  speed over {} clean-stencil points: median {:.2}, p90 {:.2}, max {:.2} (inflow is 1)",
            speeds.len(),
            q(&speeds, 0.5),
            q(&speeds, 0.9),
            q(&speeds, 1.0)
        );
        eprintln!(
            "  departure from the far-field wind: median {:.2}, p90 {:.2}, max {:.2}",
            q(&dev, 0.5),
            q(&dev, 0.9),
            q(&dev, 1.0)
        );
    }

    let band = 3.0 * grid.h;
    let (slip_max, slip_med, near) = wall_slip(&grid, &obstacles, band);
    eprintln!(
        "  flow through the walls, {near} points within {band:.1} m: |v·n|/|v| median {slip_med:.3}, max {slip_max:.3} \
         — the band reaches into the flow, so this is not expected to vanish"
    );

    if let Some(out) = out {
        let cells: Vec<Option<[f64; 3]>> = (0..n * n)
            .map(|k| {
                let (i, j) = (k % n, k / n);
                let v = grid.velocity(i, j)?;
                Some([grid.at(i, j)?, v.x, v.y])
            })
            .collect();
        let json = serde_json::json!({
            "source": path.display().to_string(),
            "origin": [prepared.origin.x, prepared.origin.y],
            "min": [min.x, min.y], "max": [max.x, max.y],
            "tiles": [tiles, tiles], "panels": panels, "n": n, "h": grid.h,
            "samples_per_panel": samples, "unknowns": unknowns,
            "inflow_deg": inflow_deg, "veer_deg": veer_deg,
            "kappa": far.kappa, "slowest_corner": far.slowest(),
            "solve_seconds": solve_s, "field_seconds": field_s,
            // [φ, vx, vy] per collocation point, row-major from the bottom row.
            "field": cells,
            // The far-field wind at the same points, to difference against.
            "far_field": (0..n * n).map(|k| {
                let p = grid.point(k % n, k / n);
                let v = far.velocity(p);
                [far.phi(p), v.x, v.y]
            }).collect::<Vec<_>>(),
            "obstacles": obstacles.iter().map(|o| o.vertices().iter().map(|v| [v.x, v.y]).collect::<Vec<_>>()).collect::<Vec<_>>(),
            "slip": { "median": slip_med, "max": slip_max, "points": near },
        });
        if let Some(dir) = out.parent() {
            fs::create_dir_all(dir)?;
        }
        fs::write(out, serde_json::to_string(&json)?).with_context(|| format!("writing {}", out.display()))?;
        eprintln!("wrote {}", out.display());
    }
    Ok(())
}
