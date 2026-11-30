//! `wods wind`: 2D potential flow past one obstacle in a box.
//!
//! Solves `Δφ = 0` with a uniform stream imposed on the outer box and a
//! zero-flux wall on the obstacle:
//!
//! ```text
//!   Δφ = 0        in the box minus the obstacle
//!    φ = U·x      on the box          (uniform stream from left to right)
//! ∂φ/∂n = 0       on the obstacle     (no flow through the wall)
//! ```
//!
//! This is the setup of the paper's own city figure (§7: Dirichlet values
//! interpolated along the horizontal axis), on one obstacle instead of a city.
//!
//! Velocity comes from central differences on the tabulated `N × N`
//! collocation grid, which is also how the paper traces its streamlines — the
//! Monte Carlo gradient estimator is not part of the paper and is not in this
//! crate.
//!
//! # What the numbers mean
//! Imposing `φ = U·x` on a *finite* box is not the infinite-domain problem: the
//! disturbance a cylinder creates decays like `1/r`, so clamping it to zero at
//! the box is a truncation error that no amount of sampling removes. For the
//! circle the exact exterior potential is known, so the run reports both
//!
//! * the error against it with the uniform-stream data (discretisation **and**
//!   truncation), and
//! * the error with the exact potential imposed on the box instead
//!   (discretisation alone).
//!
//! The gap between the two is the price of the finite box.

use std::{fs, path::Path, time::Instant};

use anyhow::{Context, Result};
use wods_geom::{Polygon, Vec2};
use wods_mc::WalkConfig;
use wods_solver::{LayoutConfig, Scene, SolverConfig, TiledSolver};

#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum Obstacle {
    /// A disc, discretised as a 128-gon.
    Circle,
    /// An axis-aligned square: four flat walls and four convex corners.
    Square,
}

/// Field sampled on the `N × N` collocation grid, row-major from the bottom.
pub(crate) struct Grid {
    pub(crate) n: usize,
    pub(crate) h: f64,
    pub(crate) min: Vec2,
    pub(crate) phi: Vec<Option<f64>>,
}

impl Grid {
    pub(crate) fn at(&self, i: usize, j: usize) -> Option<f64> {
        self.phi[j * self.n + i]
    }

    pub(crate) fn point(&self, i: usize, j: usize) -> Vec2 {
        self.min + Vec2::new(i as f64 + 0.5, j as f64 + 0.5) * self.h
    }

    /// `∇φ` by central differences, one-sided where a neighbour is masked.
    /// `None` where neither side is available. The flag is `true` only when
    /// both directions used a full central difference; next to a wall the
    /// stencil degrades to one-sided and the result is much less trustworthy.
    pub(crate) fn velocity_with_quality(&self, i: usize, j: usize) -> Option<(Vec2, bool)> {
        let d = |lo: Option<f64>, me: f64, hi: Option<f64>| match (lo, hi) {
            (Some(a), Some(b)) => Some((b - a) / (2.0 * self.h)),
            (Some(a), None) => Some((me - a) / self.h),
            (None, Some(b)) => Some((b - me) / self.h),
            (None, None) => None,
        };
        let me = self.at(i, j)?;
        let (xl, xr) = (i.checked_sub(1).and_then(|k| self.at(k, j)), (i + 1 < self.n).then(|| self.at(i + 1, j)).flatten());
        let (yl, yr) = (j.checked_sub(1).and_then(|k| self.at(i, k)), (j + 1 < self.n).then(|| self.at(i, j + 1)).flatten());
        let central = xl.is_some() && xr.is_some() && yl.is_some() && yr.is_some();
        Some((Vec2::new(d(xl, me, xr)?, d(yl, me, yr)?), central))
    }

    pub(crate) fn velocity(&self, i: usize, j: usize) -> Option<Vec2> {
        self.velocity_with_quality(i, j).map(|(v, _)| v)
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn solve(
    obstacles: &[Polygon],
    g: &(dyn Fn(Vec2) -> f64 + Sync),
    min: Vec2,
    max: Vec2,
    tiles: usize,
    panels: usize,
    samples: u64,
    seed: u64,
    version: u64,
) -> Result<(Grid, f64, f64, usize)> {
    let scene = Scene { min, max, obstacles, dirichlet: g, data_version: version };
    let cfg = SolverConfig {
        layout: LayoutConfig { nx: tiles, ny: tiles, panels },
        walk: WalkConfig::for_scale((max - min).length()),
        samples_per_panel: samples,
        run_seed: seed,
    };
    let t0 = Instant::now();
    let solver = TiledSolver::solve(scene, cfg)?;
    let solve_s = t0.elapsed().as_secs_f64();
    let t1 = Instant::now();
    let tiles_out = solver.interior_field()?;
    let field_s = t1.elapsed().as_secs_f64();

    let n = tiles * panels;
    let mut phi = vec![None; n * n];
    for t in &tiles_out {
        let [ti, tj] = t.tile;
        for (k, v) in t.values.iter().enumerate() {
            let (a, b) = (k % panels, k / panels);
            phi[(tj * panels + b) * n + ti * panels + a] = *v;
        }
    }
    let h = (max.x - min.x) / n as f64;
    Ok((Grid { n, h, min, phi }, solve_s, field_s, solver.layout.unknown_count()))
}

fn rmse(grid: &Grid, exact: impl Fn(Vec2) -> f64) -> (f64, f64) {
    let errs: Vec<f64> = (0..grid.n * grid.n)
        .filter_map(|k| {
            let (i, j) = (k % grid.n, k / grid.n);
            Some(grid.at(i, j)? - exact(grid.point(i, j)))
        })
        .collect();
    let r = (errs.iter().map(|e| e * e).sum::<f64>() / errs.len().max(1) as f64).sqrt();
    (r, errs.iter().fold(0.0f64, |m, e| m.max(e.abs())))
}

/// `|v·n| / |v|` at grid points within `band` of a wall, where `n` is the
/// nearest wall's normal. This is **not** expected to vanish: the condition is
/// zero normal flow *on* the wall, and a band three cells wide reaches into
/// the flow, where the exact field has a normal component too. Useful only
/// against the same statistic from a reference field — see the circle case.
///
/// Only points whose velocity came from a full central difference in both
/// directions are counted; adjacent to a wall the stencil goes one-sided and
/// measures the differencing rather than the solve.
pub(crate) fn wall_slip(grid: &Grid, obstacles: &[Polygon], band: f64) -> (f64, f64, usize) {
    let segs: Vec<_> = obstacles.iter().flat_map(|o| o.segments().collect::<Vec<_>>()).collect();
    let mut fracs = Vec::new();
    for k in 0..grid.n * grid.n {
        let (i, j) = (k % grid.n, k / grid.n);
        let p = grid.point(i, j);
        let Some((v, central)) = grid.velocity_with_quality(i, j) else { continue };
        if !central {
            continue;
        }
        let speed = v.length();
        if speed < 1e-12 {
            continue;
        }
        let Some((d, n)) =
            segs.iter().map(|s| ((p - s.closest_point(p)).length(), s.left_normal())).min_by(|a, b| a.0.total_cmp(&b.0))
        else {
            continue;
        };
        if d <= band {
            fracs.push((v.dot(n) / speed).abs());
        }
    }
    fracs.sort_by(f64::total_cmp);
    let med = fracs.get(fracs.len() / 2).copied().unwrap_or(f64::NAN);
    (fracs.last().copied().unwrap_or(f64::NAN), med, fracs.len())
}

#[allow(clippy::too_many_arguments)]
pub fn run(
    obstacle: Obstacle,
    size: f64,
    box_size: f64,
    tiles: usize,
    panels: usize,
    samples: u64,
    seed: u64,
    out: Option<&Path>,
) -> Result<()> {
    anyhow::ensure!(size > 0.0 && box_size > 2.0 * size, "the obstacle must fit strictly inside the box");
    // The box is the first quadrant, [0, L] x [0, L], with the obstacle at its centre.
    let (min, max) = (Vec2::ZERO, Vec2::splat(box_size));
    let centre = Vec2::splat(0.5 * box_size);
    let obstacles = match obstacle {
        Obstacle::Circle => vec![Polygon::regular(centre, size, 128)?],
        Obstacle::Square => vec![Polygon::rectangle(centre - Vec2::splat(size), centre + Vec2::splat(size))?],
    };
    // Uniform stream from left to right: U = (1, 0), so φ = U·x = x.
    let stream = |p: Vec2| p.x;

    let (grid, solve_s, field_s, unknowns) = solve(&obstacles, &stream, min, max, tiles, panels, samples, seed, 0)?;
    let n = grid.n;
    eprintln!(
        "{:?} obstacle, half-size {size}, box [0, {box_size}]^2: T={tiles} B={panels} N={n}, \
         {unknowns} unknown panels, {samples} walks/panel",
        obstacle
    );
    eprintln!("  solve {solve_s:.2}s, interior operators {field_s:.2}s");

    // Speed statistics over points whose difference stencil is fully central.
    // The wall-adjacent row, where the stencil goes one-sided, reports speeds
    // far above anything in the flow: on the square it peaks at 4.2 against
    // 2.5 one cell further out. That is the differencing, not the field.
    let mut speeds: Vec<f64> = (0..n * n)
        .filter_map(|k| match grid.velocity_with_quality(k % n, k / n) {
            Some((v, true)) => Some(v.length()),
            _ => None,
        })
        .collect();
    speeds.sort_by(f64::total_cmp);
    if !speeds.is_empty() {
        eprintln!(
            "  speed over {} clean-stencil points: median {:.3}, p90 {:.3}, max {:.3} (free stream is 1)",
            speeds.len(),
            speeds[speeds.len() / 2],
            speeds[speeds.len() * 9 / 10],
            speeds[speeds.len() - 1]
        );
    }

    let band = 3.0 * grid.h;
    let (slip_max, slip_med, near) = wall_slip(&grid, &obstacles, band);

    // For the circle the exterior solution is known, so the finite box can be priced.
    let mut exact_grid = None;
    if obstacle == Obstacle::Circle {
        // Exterior potential of a cylinder centred at `centre`, normalised so
        // that it tends to the free stream phi = x far from the body.
        let a2 = size * size;
        let exact = move |p: Vec2| {
            let q = p - centre;
            q.x * (1.0 + a2 / q.length_squared()) + centre.x
        };
        let exact_v = move |p: Vec2| {
            let q = p - centre;
            let r4 = q.length_squared().powi(2);
            Vec2::new(1.0 + a2 * (q.y * q.y - q.x * q.x) / r4, -2.0 * a2 * q.x * q.y / r4)
        };
        let (r_stream, m_stream) = rmse(&grid, exact);
        let (eg, _, _, _) = solve(&obstacles, &exact, min, max, tiles, panels, samples, seed, 1)?;
        let (r_exact, m_exact) = rmse(&eg, exact);
        eprintln!("  vs the exact exterior potential x(1 + a²/r²):");
        eprintln!(
            "    potential, uniform-stream data: rmse {r_stream:.3e}, max {m_stream:.3e}  (discretisation + far-field truncation)"
        );
        eprintln!("    potential, exact data on the box: rmse {r_exact:.3e}, max {m_exact:.3e}  (discretisation alone)");
        eprintln!("    the finite box therefore costs about {:.1}x the potential error", r_stream / r_exact.max(1e-300));

        // Velocity, on points whose difference stencil is fully central.
        let mut dv: Vec<f64> = Vec::new();
        for k in 0..n * n {
            let (i, j) = (k % n, k / n);
            if let Some((v, true)) = grid.velocity_with_quality(i, j) {
                dv.push((v - exact_v(grid.point(i, j))).length());
            }
        }
        dv.sort_by(f64::total_cmp);
        if !dv.is_empty() {
            eprintln!(
                "    velocity at {} clean-stencil points: |Δv| median {:.3e}, p90 {:.3e}, max {:.3e}",
                dv.len(),
                dv[dv.len() / 2],
                dv[dv.len() * 9 / 10],
                dv[dv.len() - 1]
            );
        }

        // Flow through the wall, against the exact field's own value in the
        // same band: the band reaches into the flow, so neither is zero.
        let reference =
            Grid { n, h: grid.h, min, phi: (0..n * n).map(|k| grid.phi[k].map(|_| exact(grid.point(k % n, k / n)))).collect() };
        let (ex_max, ex_med, _) = wall_slip(&reference, &obstacles, band);
        eprintln!(
            "    flow through the wall, {near} points within {band:.3}: |v·n|/|v| median {slip_med:.3} \
             (exact field: {ex_med:.3}), max {slip_max:.3} (exact: {ex_max:.3})"
        );
        exact_grid = Some(eg);
    } else {
        eprintln!(
            "  flow through the wall, {near} points within {band:.3}: |v·n|/|v| median {slip_med:.3}, \
             max {slip_max:.3} — no closed form here to compare against, and the band reaches into \
             the flow, so this is not expected to vanish"
        );
    }

    if let Some(out) = out {
        let cells: Vec<Option<[f64; 3]>> = (0..n * n)
            .map(|k| {
                let (i, j) = (k % n, k / n);
                let phi = grid.at(i, j)?;
                let v = grid.velocity(i, j)?;
                Some([phi, v.x, v.y])
            })
            .collect();
        let json = serde_json::json!({
            "obstacle": format!("{obstacle:?}").to_lowercase(),
            "size": size,
            "min": [min.x, min.y], "max": [max.x, max.y],
            "tiles": [tiles, tiles], "panels": panels, "n": n, "h": grid.h,
            "samples_per_panel": samples,
            "wind": [1.0, 0.0],
            "unknowns": unknowns,
            "solve_seconds": solve_s, "field_seconds": field_s,
            // [φ, vx, vy] per collocation point, row-major from the bottom row.
            "field": cells,
            "obstacles": obstacles.iter().map(|o| o.vertices().iter().map(|v| [v.x, v.y]).collect::<Vec<_>>()).collect::<Vec<_>>(),
            "slip": { "median": slip_med, "max": slip_max, "points": near },
            "exact_data_field": exact_grid.as_ref().map(|g| {
                (0..n * n).map(|k| g.at(k % n, k / n)).collect::<Vec<_>>()
            }),
        });
        if let Some(dir) = out.parent() {
            fs::create_dir_all(dir)?;
        }
        fs::write(out, serde_json::to_string(&json)?).with_context(|| format!("writing {}", out.display()))?;
        eprintln!("wrote {}", out.display());
    }
    Ok(())
}
