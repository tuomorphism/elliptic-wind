//! `wods` CLI.
//!
//! `wods viz` runs the verified slice (WoS / WoSt point estimators) on the
//! analytic reference scenes and writes a JSON bundle for visual inspection:
//! estimate vs exact fields, per-point standard errors, convergence sweeps and
//! traced walks. No unverified stages (tiling, gradients) are involved.

mod streamlines;
mod tiled;
mod urban;

use std::{f64::consts::PI, fs, path::PathBuf, time::Instant};

use anyhow::{Context, Result};
use clap::{Parser, Subcommand};
use rayon::prelude::*;
use serde::Serialize;
use wods_geom::{Boundary, Polygon, Vec2};
use wods_mc::{estimate_point, walk_observed, walk_rng, Problem, ScalarField, StreamKey, WalkConfig};

#[derive(Parser)]
#[command(name = "wods", about = "Walk on Decomposed Subdomains solver")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Export reference-scene fields, convergence and walk traces as JSON.
    Viz {
        #[arg(long, default_value = "out/viz.json")]
        out: PathBuf,
        /// Grid cells per side for field maps.
        #[arg(long, default_value_t = 81)]
        grid: usize,
        /// Walks per grid point.
        #[arg(long, default_value_t = 256)]
        samples: u64,
        #[arg(long, default_value_t = 1)]
        seed: u64,
    },
    /// Load building footprints, merge shared walls, report and export obstacles.
    Footprints {
        /// Shapefile path (`.shp`, `.dbf` or stem).
        path: PathBuf,
        #[arg(long, default_value_t = 0.5)]
        merge_gap: f64,
        #[arg(long, default_value_t = 0.05)]
        simplify: f64,
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Tiled potential-flow solve around building footprints (uniform wind).
    Urban {
        path: PathBuf,
        /// Tile edge length (m).
        #[arg(long, default_value_t = 100.0)]
        tile: f64,
        /// Interface node spacing (m).
        #[arg(long, default_value_t = 5.0)]
        spacing: f64,
        /// Margin around the footprints (m).
        #[arg(long, default_value_t = 60.0)]
        margin: f64,
        /// Walks per replicate per node (8 replicates).
        #[arg(long, default_value_t = 32)]
        samples: u64,
        /// Wind direction, degrees clockwise from north it blows *towards* (90 = eastward).
        #[arg(long, default_value_t = 90.0)]
        heading: f64,
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// Write a JSON bundle (footprints, layout, velocity grid) here.
        #[arg(long)]
        out: Option<PathBuf>,
        /// Velocity grid spacing for `--out` (m).
        #[arg(long, default_value_t = 10.0)]
        grid: f64,
        /// Antithetic pairs per velocity point for `--out`.
        #[arg(long, default_value_t = 128)]
        pairs: u64,
        /// Solve the full potential φ instead of the disturbance ψ = φ − U·x.
        #[arg(long)]
        direct: bool,
        /// Keep only buildings entirely inside this window, local metres
        /// `x0,y0,x1,y1` (see `wods footprints` for the local origin).
        #[arg(long, value_delimiter = ',')]
        window: Option<Vec<f64>>,
    },
    /// RK4 streamlines and flow checks on a field exported by `urban --out`.
    Streamlines {
        input: PathBuf,
        #[arg(long, default_value = "out/streamlines.json")]
        out: PathBuf,
        /// Spacing of upwind-edge seeds (m).
        #[arg(long, default_value_t = 12.0)]
        seed_spacing: f64,
        /// Spacing of the street seed lattice (m).
        #[arg(long, default_value_t = 60.0)]
        lattice: f64,
        /// RK4 arc-length step (m).
        #[arg(long, default_value_t = 1.0)]
        step: f64,
    },
    /// Export a tiled WoDS solve: layout, interface nodes, local walks, tiled field.
    VizTiled {
        #[arg(long, default_value = "out/tiled.json")]
        out: PathBuf,
        #[arg(long, default_value_t = 61)]
        grid: usize,
        /// Walks per field point (in its tile).
        #[arg(long, default_value_t = 512)]
        samples: u64,
        #[arg(long, default_value_t = 1)]
        seed: u64,
    },
}

#[derive(Serialize)]
struct Field {
    nx: usize,
    ny: usize,
    min: [f64; 2],
    max: [f64; 2],
    /// Row-major from `min.y` upward; `None` = outside the domain.
    estimate: Vec<Option<f64>>,
    exact: Vec<Option<f64>>,
    std_error: Vec<Option<f64>>,
    mean_steps: Vec<Option<f64>>,
}

#[derive(Serialize)]
struct ConvergencePoint {
    samples: u64,
    abs_error: f64,
    std_error: f64,
}

#[derive(Serialize)]
struct Convergence {
    point: [f64; 2],
    exact: f64,
    /// One sweep per independent seed.
    sweeps: Vec<Vec<ConvergencePoint>>,
}

#[derive(Serialize)]
struct Step {
    x: [f64; 2],
    r: f64,
    on_neumann: bool,
}

#[derive(Serialize)]
struct Trace {
    steps: Vec<Step>,
    exit: [f64; 2],
    value: f64,
}

#[derive(Serialize)]
struct Scene {
    id: &'static str,
    title: &'static str,
    equation: &'static str,
    dirichlet: Vec<Vec<[f64; 2]>>,
    neumann: Vec<Vec<[f64; 2]>>,
    samples_per_point: u64,
    seconds: f64,
    field: Field,
    convergence: Convergence,
    traces: Vec<Trace>,
    trace_start: [f64; 2],
}

#[derive(Serialize)]
struct Bundle {
    seed: u64,
    epsilon_rel: f64,
    scenes: Vec<Scene>,
}

fn arr(v: Vec2) -> [f64; 2] {
    [v.x, v.y]
}

struct SceneDef<'a> {
    id: &'static str,
    title: &'static str,
    equation: &'static str,
    dirichlet: Vec<Polygon>,
    neumann: Vec<Polygon>,
    exact: ScalarField<'a>,
    source: Option<ScalarField<'a>>,
    conv_point: Vec2,
    trace_start: Vec2,
}

fn run_scene(def: SceneDef<'_>, grid: usize, samples: u64, seed: u64, tile_id: u64) -> Result<Scene> {
    let t0 = Instant::now();
    let dl: Vec<_> = def.dirichlet.iter().map(|p| p.as_polyline().clone()).collect();
    let nl: Vec<_> = def.neumann.iter().map(|p| p.as_polyline().clone()).collect();
    let boundary = Boundary::new(&dl, &nl)?;
    let mut problem = Problem::new(&boundary, def.exact)?;
    if let Some(f) = def.source {
        problem = problem.with_source(f);
    }
    let cfg = WalkConfig::for_scale(boundary.scale());
    let (lo, hi) = boundary.bounds();
    let cell = (hi - lo) / grid as f64;

    let results: Vec<_> = (0..grid * grid)
        .into_par_iter()
        .map(|i| {
            let p = lo + cell * Vec2::new((i % grid) as f64 + 0.5, (i / grid) as f64 + 0.5);
            if def.neumann.iter().any(|poly| poly.contains(p)) {
                return Ok(None);
            }
            let key = StreamKey { run_seed: seed, tile_id, query_id: i as u64 };
            estimate_point(&problem, &cfg, p, samples, key).map(|e| Some((e, (def.exact)(p))))
        })
        .collect::<Result<_, _>>()?;
    let field = Field {
        nx: grid,
        ny: grid,
        min: arr(lo),
        max: arr(hi),
        estimate: results.iter().map(|r| r.map(|(e, _)| e.mean)).collect(),
        exact: results.iter().map(|r| r.map(|(_, x)| x)).collect(),
        std_error: results.iter().map(|r| r.map(|(e, _)| e.std_error)).collect(),
        mean_steps: results.iter().map(|r| r.map(|(e, _)| e.mean_steps)).collect(),
    };
    let truncated: u64 = results.iter().flatten().map(|(e, _)| e.truncated).sum();
    anyhow::ensure!(truncated == 0, "{}: {truncated} truncated walks", def.id);

    let exact_c = (def.exact)(def.conv_point);
    let sweeps = (0..8u64)
        .map(|s| {
            (6..=16)
                .map(|k| {
                    let n = 1u64 << k;
                    let key = StreamKey { run_seed: seed.wrapping_add(1000 + s), tile_id, query_id: u64::MAX };
                    let e = estimate_point(&problem, &cfg, def.conv_point, n, key)?;
                    Ok(ConvergencePoint { samples: n, abs_error: (e.mean - exact_c).abs(), std_error: e.std_error })
                })
                .collect::<Result<Vec<_>>>()
        })
        .collect::<Result<_>>()?;

    let traces = (0..12u64)
        .map(|i| {
            let mut steps = Vec::new();
            let mut exit = def.trace_start;
            let key = StreamKey { run_seed: seed, tile_id, query_id: u64::MAX - 1 };
            let s = walk_observed(
                &problem,
                &cfg,
                def.trace_start,
                &mut walk_rng(key, i),
                |st| steps.push(Step { x: arr(st.x), r: st.radius, on_neumann: st.on_neumann }),
                |x| exit = x,
            );
            Trace { steps, exit: arr(exit), value: s.value }
        })
        .collect();

    let pts = |ps: &[Polygon]| ps.iter().map(|p| p.vertices().iter().copied().map(arr).collect()).collect();
    Ok(Scene {
        id: def.id,
        title: def.title,
        equation: def.equation,
        dirichlet: pts(&def.dirichlet),
        neumann: pts(&def.neumann),
        samples_per_point: samples,
        seconds: t0.elapsed().as_secs_f64(),
        field,
        convergence: Convergence { point: arr(def.conv_point), exact: exact_c, sweeps },
        traces,
        trace_start: arr(def.trace_start),
    })
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::Viz { out, grid, samples, seed } => {
            const A: f64 = 0.5;
            let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
            let harm = |p: Vec2| p.x * p.x - p.y * p.y + 0.5 * p.x * p.y + (-PI * p.x).exp() * (PI * p.y).cos();
            let bump = |p: Vec2| (PI * p.x).sin() * (PI * p.y).sin();
            let bump_f = move |p: Vec2| 2.0 * PI * PI * bump(p);
            let unit = || Polygon::rectangle(Vec2::ZERO, Vec2::ONE);

            let defs = vec![
                SceneDef {
                    id: "cylinder",
                    title: "Potential flow past a cylinder (WoSt)",
                    equation: "Δφ = 0, φ = x(1 + a²/r²) on the box, ∂φ/∂n = 0 on the cylinder",
                    dirichlet: vec![Polygon::rectangle(Vec2::splat(-2.0), Vec2::splat(2.0))?],
                    neumann: vec![Polygon::regular(Vec2::ZERO, A, 128)?],
                    exact: &phi,
                    source: None,
                    conv_point: Vec2::new(-0.6, 0.2),
                    trace_start: Vec2::new(-0.75, 0.35),
                },
                SceneDef {
                    id: "laplace",
                    title: "Laplace on the unit square (WoS)",
                    equation: "Δu = 0, u = x² − y² + xy/2 + e^(−πx) cos(πy) on the boundary",
                    dirichlet: vec![unit()?],
                    neumann: vec![],
                    exact: &harm,
                    source: None,
                    conv_point: Vec2::new(0.3, 0.6),
                    trace_start: Vec2::new(0.35, 0.55),
                },
                SceneDef {
                    id: "poisson",
                    title: "Poisson on the unit square (WoS + source)",
                    equation: "−Δu = 2π² sin(πx) sin(πy), u = 0 on the boundary",
                    dirichlet: vec![unit()?],
                    neumann: vec![],
                    exact: &bump,
                    source: Some(&bump_f),
                    conv_point: Vec2::new(0.3, 0.6),
                    trace_start: Vec2::new(0.35, 0.55),
                },
            ];
            let scenes = defs
                .into_iter()
                .enumerate()
                .map(|(i, d)| {
                    let id = d.id;
                    let s = run_scene(d, grid, samples, seed, i as u64).with_context(|| format!("scene {id}"))?;
                    eprintln!("{id}: {:.1}s", s.seconds);
                    Ok(s)
                })
                .collect::<Result<_>>()?;
            if let Some(dir) = out.parent() {
                fs::create_dir_all(dir)?;
            }
            let bundle = Bundle { seed, epsilon_rel: 1e-4, scenes };
            fs::write(&out, serde_json::to_string(&bundle)?).with_context(|| format!("writing {}", out.display()))?;
            eprintln!("wrote {}", out.display());
        }
        Cmd::Footprints { path, merge_gap, simplify, out } => {
            use wods_geom::io::{footprints, shapefile};
            let data = shapefile::read_shapefile(&path)?;
            if let Some(prj) = &data.projection {
                eprintln!("projection: {}", prj.split('"').nth(1).unwrap_or("?"));
            }
            let cfg = footprints::PrepareConfig { merge_gap, simplify, ..Default::default() };
            let p = footprints::prepare_obstacles(&data.footprints, &cfg)?;
            let verts: usize = p.obstacles.iter().map(|o| o.vertices().len()).sum();
            let (mut lo, mut hi) = p.obstacles[0].bounds();
            for o in &p.obstacles {
                let (a, b) = o.bounds();
                lo = lo.min(a);
                hi = hi.max(b);
            }
            let min_edge = p.obstacles.iter().flat_map(|o| o.segments().map(|s| s.length()).collect::<Vec<_>>()).fold(f64::INFINITY, f64::min);
            let area: f64 = p.obstacles.iter().map(|o| o.signed_area()).sum();
            eprintln!(
                "{} footprints ({} holes) -> {} obstacles, {} vertices, {} courtyards filled, {} pieces < {} m² dropped ({:.3} m² total)",
                p.input_footprints, p.input_holes, p.obstacles.len(), verts, p.holes_filled, p.dropped_small, cfg.min_area, p.dropped_area
            );
            eprintln!("footprint area {:.0} m² (union of inputs {:.0} m², {:+.1} m² closed)", area, p.input_area, area - p.input_area);
            eprintln!("origin ({:.3}, {:.3}); local extent ({:.1}, {:.1})..({:.1}, {:.1}) m; shortest edge {:.3} m", p.origin.x, p.origin.y, lo.x, lo.y, hi.x, hi.y, min_edge);
            if let Some(out) = out {
                let polys: Vec<Vec<[f64; 2]>> = p.obstacles.iter().map(|o| o.vertices().iter().map(|v| [v.x, v.y]).collect()).collect();
                let raw: Vec<Vec<[f64; 2]>> = data
                    .footprints
                    .iter()
                    .flat_map(|f| f.rings.iter().map(|r| r.iter().map(|v| [v.x - p.origin.x, v.y - p.origin.y]).collect()))
                    .collect();
                let json = serde_json::json!({ "origin": [p.origin.x, p.origin.y], "obstacles": polys, "raw": raw });
                fs::write(&out, serde_json::to_string(&json)?)?;
                eprintln!("wrote {}", out.display());
            }
        }
        Cmd::Urban { path, tile, spacing, margin, samples, heading, seed, out, grid, pairs, direct, window } => {
            anyhow::ensure!(window.as_ref().is_none_or(|w| w.len() == 4), "--window takes x0,y0,x1,y1");
            let window = window.map(|w| (Vec2::new(w[0], w[1]), Vec2::new(w[2], w[3])));
            urban::run(&path, tile, spacing, margin, samples, heading, seed, !direct, window, out.as_deref().map(|o| (o, grid, pairs)))?;
        }
        Cmd::Streamlines { input, out, seed_spacing, lattice, step } => {
            streamlines::run(&input, &out, seed_spacing, lattice, step)?;
        }
        Cmd::VizTiled { out, grid, samples, seed } => {
            let scenes = tiled::export(grid, samples, seed)?;
            if let Some(dir) = out.parent() {
                fs::create_dir_all(dir)?;
            }
            fs::write(&out, serde_json::to_string(&scenes)?).with_context(|| format!("writing {}", out.display()))?;
            eprintln!("wrote {}", out.display());
        }
    }
    Ok(())
}
