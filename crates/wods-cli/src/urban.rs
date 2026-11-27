//! `wods urban`: tiled potential-flow solve around real footprints.
//!
//! Wind of 1 m/s towards `heading` (clockwise from north): `φ = U · x` on the
//! outer box (Dirichlet), zero flux on every wall. The box is the footprint
//! bounds grown by `margin` and rounded up to whole tiles.
//!
//! By default the solver works on the disturbance `ψ = φ − U·x`: `ψ = 0` on
//! the box and `∂ψ/∂n = −U·n` on walls, so walk values vary on the scale of a
//! building rather than the whole domain. Velocity is `U + ∇ψ`, potential
//! `U·x + ψ`. `--direct` solves `φ` itself.

use std::{fs, path::Path, time::Instant};

use anyhow::{ensure, Context, Result};
use rayon::prelude::*;
use wods_geom::io::{footprints, shapefile};
use wods_geom::Vec2;
use wods_mc::WalkConfig;
use wods_solver::{LayoutConfig, Scene, SolverConfig, TiledSolver};

#[allow(clippy::too_many_arguments)]
pub fn run(
    path: &Path,
    tile: f64,
    spacing: f64,
    margin: f64,
    samples: u64,
    heading: f64,
    seed: u64,
    disturbance: bool,
    export: Option<(&Path, f64, u64)>,
) -> Result<()> {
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
    let zero = |_: Vec2| 0.0;
    let flux = move |_: Vec2, n: Vec2| -wind.dot(n);
    let model = Model { disturbance, wind };
    eprintln!(
        "{} obstacles, box {:.0} × {:.0} m, {nx} × {ny} tiles of {tile} m, loaded in {:.2}s",
        prep.obstacles.len(),
        max.x - min.x,
        max.y - min.y,
        t0.elapsed().as_secs_f64()
    );

    let scale = (max - min).length();
    let scene = if disturbance {
        Scene { min, max, obstacles: &prep.obstacles, dirichlet: &zero, source: None, flux: Some(&flux), data_version: 1 }
    } else {
        Scene { min, max, obstacles: &prep.obstacles, dirichlet: &phi, source: None, flux: None, data_version: 0 }
    };
    eprintln!("model: {}", if disturbance { "disturbance ψ = φ − U·x" } else { "direct φ" });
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
        "{} nodes in {} domains; walks {:.1}s, solve {:.2}s, {:.1} steps/walk; node σ median {:.3} max {:.3} (U·x spans {:.0})",
        s.layout.nodes.len(),
        r.domains,
        r.walk_seconds,
        r.solve_seconds,
        s.solution.mean_steps,
        sorted[sorted.len() / 2],
        sorted[sorted.len() - 1],
        (max - min).dot(wind.abs())
    );

    if let Some((out, grid, pairs)) = export {
        return export_bundle(&data, &prep, &s, out, grid, pairs, model, tile);
    }

    // Velocity at street points on a coarse lattice (≥ 2 m from walls).
    let t1 = Instant::now();
    let pts: Vec<Vec2> = (0..40 * 30)
        .map(|i| min + (max - min) * Vec2::new((i % 40) as f64 + 0.5, (i / 40) as f64 + 0.5) / Vec2::new(40.0, 30.0))
        .filter(|&p| !s.layout.in_obstacle(p) && prep.obstacles.iter().all(|o| o.segments().all(|e| e.distance(p) > 2.0)))
        .collect();
    let v = model.velocity(s.gradient(&pts, 256, 2.0)?);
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

#[derive(Clone, Copy)]
struct Model {
    disturbance: bool,
    wind: Vec2,
}

impl Model {
    /// Turn solver gradients into velocities (add `U` for the disturbance).
    fn velocity(&self, mut g: Vec<wods_solver::GradientPoint>) -> Vec<wods_solver::GradientPoint> {
        if self.disturbance {
            g.iter_mut().for_each(|p| p.mean += self.wind);
        }
        g
    }

    fn potential(&self, p: Vec2, value: f64) -> f64 {
        if self.disturbance { value + self.wind.dot(p) } else { value }
    }
}

/// Distance from `p` to the nearest wall (∞ if none within the search box).
fn wall_distance(obstacles: &[wods_geom::Polygon], p: Vec2) -> f64 {
    obstacles
        .iter()
        .filter(|o| {
            let (a, b) = o.bounds();
            p.x > a.x - 5.0 && p.y > a.y - 5.0 && p.x < b.x + 5.0 && p.y < b.y + 5.0
        })
        .flat_map(|o| o.segments().map(move |e| e.distance(p)))
        .fold(f64::INFINITY, f64::min)
}

#[allow(clippy::too_many_arguments)]
fn export_bundle(
    data: &shapefile::ShapefileData,
    prep: &footprints::Prepared,
    s: &TiledSolver,
    out: &Path,
    grid: f64,
    pairs: u64,
    model: Model,
    tile: f64,
) -> Result<()> {
    let wind = model.wind;
    let (min, max) = (s.scene.min, s.scene.max);
    let (gx, gy) = (((max.x - min.x) / grid).round() as usize, ((max.y - min.y) / grid).round() as usize);
    let cells: Vec<Vec2> =
        (0..gx * gy).map(|i| min + Vec2::new((i % gx) as f64 + 0.5, (i / gx) as f64 + 0.5) * grid).collect();
    // Street points at least 2 m from any wall; others stay empty.
    let keep: Vec<bool> = cells
        .par_iter()
        .map(|&p| !s.layout.in_obstacle(p) && wall_distance(&prep.obstacles, p) > 2.0)
        .collect();
    let pts: Vec<Vec2> = cells.iter().zip(&keep).filter(|(_, k)| **k).map(|(p, _)| *p).collect();
    let t0 = Instant::now();
    let v = model.velocity(s.gradient(&pts, pairs, 2.0)?);
    let phi = s.evaluate(&pts, pairs)?;
    eprintln!("velocity + potential at {} of {} cells in {:.1}s", pts.len(), cells.len(), t0.elapsed().as_secs_f64());
    let mut it = v.iter().zip(phi.iter().zip(&pts));
    let r = |x: f64, d: i32| (x * 10f64.powi(d)).round() / 10f64.powi(d);
    let field: Vec<Option<[f64; 6]>> = keep
        .iter()
        .map(|&k| {
            k.then(|| {
                let (g, (p, x)) = it.next().expect("one estimate per kept cell");
                let se = g.std_error;
                [r(g.mean.x, 4), r(g.mean.y, 4), r(se.x.hypot(se.y), 4), r(g.interface_std_error.length(), 4), r(model.potential(*x, p.mean), 2), r(g.radius, 2)]
            })
        })
        .collect();
    let o = prep.origin;
    let raw: Vec<serde_json::Value> = data
        .footprints
        .iter()
        .map(|f| {
            let ring: Vec<[f64; 2]> = f.rings[0].iter().map(|p| [r(p.x - o.x, 2), r(p.y - o.y, 2)]).collect();
            let num = |k: &str| f.attribute(k).and_then(|v| v.parse::<f64>().ok());
            serde_json::json!({
                "ring": ring,
                "height": num("Height{0}"),
                "storeys": num("storeysAbo"),
                "class": f.attribute("class"),
                "usage": f.attribute("usage"),
                "built": f.attribute("dateOfCons").map(|d| &d[..4.min(d.len())]),
            })
        })
        .collect();
    let obstacles: Vec<Vec<[f64; 2]>> =
        prep.obstacles.iter().map(|p| p.vertices().iter().map(|v| [r(v.x, 2), r(v.y, 2)]).collect()).collect();
    let nodes: Vec<[f64; 3]> = s
        .layout
        .nodes
        .iter()
        .zip(&s.solution.std_error)
        .map(|(n, se)| [r(n.pos.x, 2), r(n.pos.y, 2), r(*se, 3)])
        .collect();
    let json = serde_json::json!({
        "origin": [o.x, o.y],
        "projection": data.projection.as_deref().and_then(|p| p.split('"').nth(1)),
        "min": [min.x, min.y], "max": [max.x, max.y],
        "tiles": [s.layout.nx, s.layout.ny], "tile": tile,
        "wind": [wind.x, wind.y],
        "model": if model.disturbance { "disturbance" } else { "direct" },
        "node_spacing": s.config.layout.node_spacing,
        "walks_per_node": s.config.samples_per_replicate * u64::from(s.config.replicates),
        "report": &s.report,
        "grid": grid, "gx": gx, "gy": gy, "pairs": pairs,
        "field": field,
        "raw": raw,
        "obstacles": obstacles,
        "nodes": nodes,
        "merge": { "input": prep.input_footprints, "obstacles": prep.obstacles.len(), "input_area": prep.input_area,
                   "dropped": prep.dropped_small },
    });
    if let Some(dir) = out.parent() {
        fs::create_dir_all(dir)?;
    }
    fs::write(out, serde_json::to_string(&json)?).with_context(|| format!("writing {}", out.display()))?;
    eprintln!("wrote {}", out.display());
    Ok(())
}
