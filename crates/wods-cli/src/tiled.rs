//! `wods viz-tiled`: export a decomposed solve — panels, local domains with
//! traced walks, and the tabulated interior field — for visual inspection.

use std::{f64::consts::PI, time::Instant};

use anyhow::Result;
use rayon::prelude::*;
use serde::Serialize;
use wods_geom::{Polygon, Vec2};
use wods_mc::{ScalarField, StreamKey, WalkConfig, first_passage, walk_rng};
use wods_solver::{EdgeKind, LayoutConfig, PanelKind, Scene, SolverConfig, TiledSolver};

#[derive(Serialize)]
struct PanelOut {
    x: f64,
    y: f64,
    /// Solved value, or the prescribed one for a box panel.
    value: Option<f64>,
    exact: f64,
    /// `"unknown"`, `"known"` or `"masked"`.
    kind: &'static str,
    /// Grid edge, and panel index along it.
    edge: usize,
    index: usize,
    /// Co-edge walk domain `[i0, i1, j0, j1]` in tiles, for unknown panels.
    domain: Option<[usize; 4]>,
    /// Traced walks from this panel's collocation point: positions, then the exit.
    walks: Vec<Vec<[f32; 2]>>,
}

/// The tabulated field on the `N × N` collocation grid, `N = T · B`,
/// row-major from the bottom row. `None` = masked.
#[derive(Serialize)]
struct TiledField {
    n: usize,
    estimate: Vec<Option<f64>>,
    exact: Vec<Option<f64>>,
}

#[derive(Serialize)]
pub struct TiledScene {
    id: &'static str,
    title: &'static str,
    min: [f64; 2],
    max: [f64; 2],
    tiles: [usize; 2],
    /// The paper's `B`.
    panels: usize,
    samples_per_panel: u64,
    /// `ε` actually used inside a local domain (the global one over `T`).
    local_epsilon: f64,
    obstacles: Vec<Vec<[f64; 2]>>,
    /// Interface edges as segments.
    interfaces: Vec<[f64; 4]>,
    panel: Vec<PanelOut>,
    unknowns: usize,
    field: TiledField,
    rmse: f64,
    solve_seconds: f64,
    field_seconds: f64,
    mean_steps: f64,
}

struct Def<'a> {
    id: &'static str,
    title: &'static str,
    min: Vec2,
    max: Vec2,
    tiles: usize,
    panels: usize,
    obstacles: Vec<Polygon>,
    exact: ScalarField<'a>,
}

fn run(def: Def<'_>, samples: u64, seed: u64) -> Result<TiledScene> {
    let scale = (def.max - def.min).length();
    let scene = Scene { min: def.min, max: def.max, obstacles: &def.obstacles, dirichlet: def.exact, data_version: 0 };
    let cfg = SolverConfig {
        layout: LayoutConfig { nx: def.tiles, ny: def.tiles, panels: def.panels },
        walk: WalkConfig::for_scale(scale),
        samples_per_panel: samples,
        run_seed: seed,
    };
    let t0 = Instant::now();
    let solver = TiledSolver::solve(scene, cfg)?;
    let solve_seconds = t0.elapsed().as_secs_f64();
    let layout = &solver.layout;
    let walk_cfg = cfg.local_walk();

    let interfaces = layout.edges.iter().filter(|e| e.kind == EdgeKind::Interface).map(|e| [e.a.x, e.a.y, e.b.x, e.b.y]).collect();

    let panel = layout
        .panel
        .par_iter()
        .enumerate()
        .map(|(pid, p)| {
            let (kind, value, domain, walks) = match p.kind {
                PanelKind::Known(v) => ("known", Some(v), None, Vec::new()),
                PanelKind::Invalid => ("masked", None, None, Vec::new()),
                PanelKind::Unknown(id) => {
                    let domain = layout.co_edge_domain(p.edge)?;
                    let key = StreamKey { run_seed: seed ^ 0xA11CE, tile_id: 0, query_id: pid as u64 };
                    let walks = (0..6)
                        .map(|k| {
                            let mut pts = Vec::new();
                            let e = first_passage(&domain.boundary, &walk_cfg, p.centre, &mut walk_rng(key, k), |s| {
                                pts.push([s.x.x as f32, s.x.y as f32])
                            });
                            pts.push([e.point.x as f32, e.point.y as f32]);
                            pts
                        })
                        .collect();
                    ("unknown", Some(solver.solution.values[id as usize]), Some(domain.tiles), walks)
                }
            };
            Ok(PanelOut {
                x: p.centre.x,
                y: p.centre.y,
                value,
                exact: (def.exact)(p.centre),
                kind,
                edge: p.edge,
                index: p.index,
                domain,
                walks,
            })
        })
        .collect::<Result<Vec<_>>>()?;

    // Tabulated interior operators, applied to the solved interface values.
    let t1 = Instant::now();
    let tiles = solver.interior_field()?;
    let field_seconds = t1.elapsed().as_secs_f64();
    let n = def.tiles * def.panels;
    let mut estimate = vec![None; n * n];
    let mut exact = vec![None; n * n];
    for t in &tiles {
        let [i, j] = t.tile;
        for (k, (p, v)) in t.points.iter().zip(&t.values).enumerate() {
            let (a, b) = (k % def.panels, k / def.panels);
            let cell = (j * def.panels + b) * n + i * def.panels + a;
            if let (Some(p), Some(v)) = (p, v) {
                estimate[cell] = Some(*v);
                exact[cell] = Some((def.exact)(Vec2::new(p[0], p[1])));
            }
        }
    }
    let errs: Vec<f64> = estimate.iter().zip(&exact).filter_map(|(e, x)| Some(e.as_ref()? - x.as_ref()?)).collect();
    let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / errs.len().max(1) as f64).sqrt();
    eprintln!(
        "{}: T={} B={} N={n}, {} unknown panels, RMSE {rmse:.2e}, solve {solve_seconds:.1}s, field {field_seconds:.1}s",
        def.id,
        def.tiles,
        def.panels,
        layout.unknown_count()
    );

    Ok(TiledScene {
        id: def.id,
        title: def.title,
        min: [def.min.x, def.min.y],
        max: [def.max.x, def.max.y],
        tiles: [def.tiles, def.tiles],
        panels: def.panels,
        samples_per_panel: samples,
        local_epsilon: walk_cfg.epsilon,
        obstacles: def.obstacles.iter().map(|o| o.vertices().iter().map(|v| [v.x, v.y]).collect()).collect(),
        interfaces,
        panel,
        unknowns: layout.unknown_count(),
        field: TiledField { n, estimate, exact },
        rmse,
        solve_seconds,
        field_seconds,
        mean_steps: solver.solution.mean_steps,
    })
}

pub fn export(samples: u64, seed: u64) -> Result<Vec<TiledScene>> {
    const A: f64 = 0.5;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let harm = |p: Vec2| p.x * p.x - p.y * p.y + 0.5 * p.x * p.y + (-PI * p.x).exp() * (PI * p.y).cos();
    let defs = vec![
        Def {
            id: "cylinder",
            title: "Flow past a cylinder, 4 × 4 tiles, B = 8",
            min: Vec2::splat(-2.0),
            max: Vec2::splat(2.0),
            tiles: 4,
            panels: 8,
            obstacles: vec![Polygon::regular(Vec2::ZERO, A, 128)?],
            exact: &phi,
        },
        Def {
            id: "laplace",
            title: "Laplace on the unit square, 3 × 3 tiles, B = 8",
            min: Vec2::ZERO,
            max: Vec2::ONE,
            tiles: 3,
            panels: 8,
            obstacles: vec![],
            exact: &harm,
        },
    ];
    defs.into_iter().map(|d| run(d, samples, seed)).collect()
}
