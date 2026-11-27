//! `wods urban`: tiled potential-flow solve around real footprints.
//!
//! Wind of 1 m/s towards `heading` (clockwise from north): `φ = U · x` on the
//! outer box (Dirichlet), zero flux on every wall. The box is the footprint
//! bounds grown by `margin` and rounded up to whole tiles.

use std::{path::Path, time::Instant};

use anyhow::{ensure, Result};
use wods_geom::io::{footprints, shapefile};
use wods_geom::Vec2;
use wods_mc::WalkConfig;
use wods_solver::{LayoutConfig, Scene, SolverConfig, TiledSolver};

pub fn run(path: &Path, tile: f64, spacing: f64, margin: f64, samples: u64, heading: f64, seed: u64) -> Result<()> {
    ensure!(tile > 0.0 && spacing > 0.0 && margin > 0.0, "tile, spacing and margin must be positive");
    let t0 = Instant::now();
    let data = shapefile::read_shapefile(path)?;
    let prep = footprints::prepare_obstacles(&data.footprints, &footprints::PrepareConfig::default())?;
    let (mut lo, mut hi) = prep.obstacles[0].bounds();
    for o in &prep.obstacles {
        let (a, b) = o.bounds();
        lo = lo.min(a);
        hi = hi.max(b);
    }
    let min = lo - Vec2::splat(margin);
    let tiles = ((hi + Vec2::splat(margin) - min) / tile).ceil();
    let max = min + tiles * tile;
    let (nx, ny) = (tiles.x as usize, tiles.y as usize);
    let h = heading.to_radians();
    let wind = Vec2::new(h.sin(), h.cos());
    let phi = move |p: Vec2| wind.dot(p);
    eprintln!(
        "{} obstacles, box {:.0} × {:.0} m, {nx} × {ny} tiles of {tile} m, loaded in {:.2}s",
        prep.obstacles.len(),
        max.x - min.x,
        max.y - min.y,
        t0.elapsed().as_secs_f64()
    );

    let scale = (max - min).length();
    let scene = Scene { min, max, obstacles: &prep.obstacles, dirichlet: &phi, source: None, data_version: 0 };
    let cfg = SolverConfig {
        layout: LayoutConfig { nx, ny, node_spacing: spacing, wall_offset: 1e-6 * scale },
        walk: WalkConfig::for_scale(scale),
        samples_per_replicate: samples,
        replicates: 8,
        run_seed: seed,
    };
    let s = TiledSolver::solve(scene, cfg)?;
    let r = &s.report;
    let se = &s.solution.std_error;
    let mut sorted = se.clone();
    sorted.sort_by(f64::total_cmp);
    eprintln!(
        "{} nodes in {} domains; walks {:.1}s, solve {:.2}s, {:.1} steps/walk; node σ median {:.3} max {:.3} (φ spans {:.0})",
        s.layout.nodes.len(),
        r.domains,
        r.walk_seconds,
        r.solve_seconds,
        s.solution.mean_steps,
        sorted[sorted.len() / 2],
        sorted[sorted.len() - 1],
        (max - min).dot(wind.abs())
    );

    // Velocity at street points on a coarse lattice (≥ 2 m from walls).
    let t1 = Instant::now();
    let pts: Vec<Vec2> = (0..40 * 30)
        .map(|i| min + (max - min) * Vec2::new((i % 40) as f64 + 0.5, (i / 40) as f64 + 0.5) / Vec2::new(40.0, 30.0))
        .filter(|&p| !s.layout.in_obstacle(p) && prep.obstacles.iter().all(|o| o.segments().all(|e| e.distance(p) > 2.0)))
        .collect();
    let v = s.gradient(&pts, 256, 2.0)?;
    let mut sw: Vec<f64> = v.iter().map(|g| g.walk_std_error.length()).collect();
    let mut si: Vec<f64> = v.iter().map(|g| g.interface_std_error.length()).collect();
    let mut speed: Vec<f64> = v.iter().map(|g| g.mean.length()).collect();
    for x in [&mut sw, &mut si, &mut speed] {
        x.sort_by(f64::total_cmp);
    }
    let med = |x: &[f64]| x[x.len() / 2];
    eprintln!(
        "velocity at {} street points (256 pairs) in {:.1}s: |u| median {:.2} m/s; σ walk median {:.2}, interface median {:.2} (p90 {:.2})",
        v.len(),
        t1.elapsed().as_secs_f64(),
        med(&speed),
        med(&sw),
        med(&si),
        si[si.len() * 9 / 10]
    );
    Ok(())
}
