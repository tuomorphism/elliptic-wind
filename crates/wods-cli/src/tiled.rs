//! `wods viz-tiled`: export a tiled WoDS solve (layout, interface nodes, local
//! domains with traced walks, tiled field) for visual inspection.

use std::{f64::consts::PI, time::Instant};

use anyhow::Result;
use rayon::prelude::*;
use serde::Serialize;
use wods_geom::{Polygon, Vec2};
use wods_mc::{first_passage, walk_rng, ScalarField, StreamKey, WalkConfig, WalkData};
use wods_solver::{EdgeKind, LayoutConfig, NodeOwner, Scene, SolverConfig, TiledSolver};

#[derive(Serialize)]
struct NodeOut {
    x: f64,
    y: f64,
    value: f64,
    std_error: f64,
    exact: f64,
    vertex: bool,
    /// Walk domain `[i0, i1, j0, j1]` in tiles.
    domain: [usize; 4],
    /// Traced walks: polyline of positions, ending at the exit point.
    walks: Vec<Vec<[f32; 2]>>,
}

#[derive(Serialize)]
struct TiledField {
    nx: usize,
    ny: usize,
    estimate: Vec<Option<f64>>,
    exact: Vec<Option<f64>>,
    std_error: Vec<Option<f64>>,
}

#[derive(Serialize)]
pub struct TiledScene {
    id: &'static str,
    title: &'static str,
    min: [f64; 2],
    max: [f64; 2],
    tiles: [usize; 2],
    node_spacing: f64,
    walks_per_node: u64,
    replicates: u32,
    obstacles: Vec<Vec<[f64; 2]>>,
    /// Interface spans as segments from first to last node.
    spans: Vec<[f64; 4]>,
    nodes: Vec<NodeOut>,
    field: TiledField,
    field_samples: u64,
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
    spacing: f64,
    obstacles: Vec<Polygon>,
    exact: ScalarField<'a>,
    dirichlet: ScalarField<'a>,
    source: Option<ScalarField<'a>>,
}

fn run(def: Def<'_>, grid: usize, field_samples: u64, seed: u64) -> Result<TiledScene> {
    let scale = (def.max - def.min).length();
    let scene = Scene { min: def.min, max: def.max, obstacles: &def.obstacles, dirichlet: def.dirichlet, source: def.source, flux: None, data_version: 0 };
    let cfg = SolverConfig {
        layout: LayoutConfig { nx: def.tiles, ny: def.tiles, node_spacing: def.spacing, wall_offset: 1e-6 * scale },
        walk: WalkConfig::for_scale(scale),
        samples_per_replicate: 256,
        replicates: 8,
        run_seed: seed,
    };
    let t0 = Instant::now();
    let solver = TiledSolver::solve(scene, cfg)?;
    let solve_seconds = t0.elapsed().as_secs_f64();
    let layout = &solver.layout;

    let mut spans = Vec::new();
    for e in &layout.edges {
        if let EdgeKind::Interface(ss) = &e.kind {
            for s in ss {
                let (t0, t1) = (s.nodes[0].0, s.nodes[s.nodes.len() - 1].0);
                let (p, q) = (e.a + t0 * (e.b - e.a), e.a + t1 * (e.b - e.a));
                spans.push([p.x, p.y, q.x, q.y]);
            }
        }
    }

    let nodes = (0..layout.nodes.len())
        .into_par_iter()
        .map(|id| {
            let n = layout.nodes[id];
            let domain = layout.node_domain(id as u32)?;
            let key = StreamKey { run_seed: seed ^ 0xA11CE, tile_id: 0, query_id: id as u64 };
            let walks = (0..6)
                .map(|k| {
                    let mut pts = Vec::new();
                    let e = first_passage(&domain.boundary, WalkData::default(), &cfg.walk, n.pos, &mut walk_rng(key, k), |s| {
                        pts.push([s.x.x as f32, s.x.y as f32])
                    });
                    pts.push([e.point.x as f32, e.point.y as f32]);
                    pts
                })
                .collect();
            Ok(NodeOut {
                x: n.pos.x,
                y: n.pos.y,
                value: solver.solution.values[id],
                std_error: solver.solution.std_error[id],
                exact: (def.exact)(n.pos),
                vertex: matches!(n.owner, NodeOwner::Vertex(..)),
                domain: domain.tiles,
                walks,
            })
        })
        .collect::<Result<Vec<_>>>()?;

    let t1 = Instant::now();
    let cell = (def.max - def.min) / grid as f64;
    let pts: Vec<Vec2> = (0..grid * grid)
        .map(|i| def.min + cell * Vec2::new((i % grid) as f64 + 0.5, (i / grid) as f64 + 0.5))
        .collect();
    let inside: Vec<Vec2> = pts.iter().copied().filter(|p| !layout.in_obstacle(*p)).collect();
    let est = solver.evaluate(&inside, field_samples)?;
    let mut it = est.iter();
    let mut field = TiledField { nx: grid, ny: grid, estimate: vec![], exact: vec![], std_error: vec![] };
    for p in &pts {
        if layout.in_obstacle(*p) {
            field.estimate.push(None);
            field.exact.push(None);
            field.std_error.push(None);
        } else {
            let e = it.next().expect("one estimate per domain point");
            field.estimate.push(Some(e.mean));
            field.exact.push(Some((def.exact)(*p)));
            field.std_error.push(Some(e.std_error));
        }
    }
    let field_seconds = t1.elapsed().as_secs_f64();
    eprintln!("{}: {} nodes, solve {solve_seconds:.1}s, field {field_seconds:.1}s", def.id, nodes.len());

    Ok(TiledScene {
        id: def.id,
        title: def.title,
        min: [def.min.x, def.min.y],
        max: [def.max.x, def.max.y],
        tiles: [def.tiles, def.tiles],
        node_spacing: def.spacing,
        walks_per_node: cfg.samples_per_replicate * u64::from(cfg.replicates),
        replicates: cfg.replicates,
        obstacles: def.obstacles.iter().map(|o| o.vertices().iter().map(|v| [v.x, v.y]).collect()).collect(),
        spans,
        nodes,
        field,
        field_samples,
        solve_seconds,
        field_seconds,
        mean_steps: solver.solution.mean_steps,
    })
}

pub fn export(grid: usize, field_samples: u64, seed: u64) -> Result<Vec<TiledScene>> {
    const A: f64 = 0.5;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let bump = |p: Vec2| (PI * p.x).sin() * (PI * p.y).sin();
    let bump_f = move |p: Vec2| 2.0 * PI * PI * bump(p);
    let zero = |_: Vec2| 0.0;
    let defs = vec![
        Def {
            id: "cylinder",
            title: "Flow past a cylinder, 4 × 4 tiles",
            min: Vec2::splat(-2.0),
            max: Vec2::splat(2.0),
            tiles: 4,
            spacing: 1.0 / 16.0,
            obstacles: vec![Polygon::regular(Vec2::ZERO, A, 128)?],
            exact: &phi,
            dirichlet: &phi,
            source: None,
        },
        Def {
            id: "poisson",
            title: "Poisson on the unit square, 3 × 3 tiles",
            min: Vec2::ZERO,
            max: Vec2::ONE,
            tiles: 3,
            spacing: 1.0 / 24.0,
            obstacles: vec![],
            exact: &bump,
            dirichlet: &zero,
            source: Some(&bump_f),
        },
    ];
    defs.into_iter().map(|d| run(d, grid, field_samples, seed)).collect()
}
