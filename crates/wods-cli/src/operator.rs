//! `wods operator`: export what the global operator does, for the figure.
//!
//! Two things, which together are the paper's §5.1 argument:
//!
//! * **one row of `P`** — the transition probabilities of a single interface
//!   panel, measured by walks in its co-edge domain. This is one step of the
//!   discrete chain, and it is local: every target is a panel on the outline
//!   of the two tiles sharing that interface.
//! * **one column of `N·R`** — the whole domain solved with unit Dirichlet
//!   data on a single boundary panel and zero on every other. That composes
//!   every step of the chain at once, and it is what the deterministic solve
//!   replaces simulating.
//!
//! Nothing here is new machinery: the row comes from [`estimate_transition`]
//! on the co-edge domain the layout already builds, and the column is an
//! ordinary solve with an unusual `g`.

use std::{fs, path::Path};

use anyhow::{Context, Result};
use wods_geom::{Polygon, Vec2};
use wods_mc::{StreamKey, WalkConfig, estimate_transition};
use wods_solver::{DomainExitMap, LayoutConfig, PanelKind, Scene, SolverConfig, TiledSolver};

/// The unknown panel nearest `target`, and the box panel nearest `source`.
fn pick(layout: &wods_solver::Layout, target: Vec2, source: Vec2) -> (u32, Vec2) {
    let unknown = (0..layout.unknown_count() as u32)
        .min_by(|&a, &b| {
            (layout.unknown_position(a) - target)
                .length_squared()
                .total_cmp(&(layout.unknown_position(b) - target).length_squared())
        })
        .expect("the layout has at least one unknown panel");
    let box_panel = layout
        .panel
        .iter()
        .filter(|p| matches!(p.kind, PanelKind::Known(_)))
        .min_by(|a, b| (a.centre - source).length_squared().total_cmp(&(b.centre - source).length_squared()))
        .expect("the outer box carries prescribed panels")
        .centre;
    (unknown, box_panel)
}

pub fn run(tiles: usize, panels: usize, samples: u64, seed: u64, out: &Path) -> Result<()> {
    // The same first-quadrant box as `wods wind`, obstacle at its centre.
    let (min, max) = (Vec2::ZERO, Vec2::splat(4.0));
    let centre = Vec2::splat(2.0);
    let obstacles = vec![Polygon::regular(centre, 0.5, 128)?];
    let cfg = SolverConfig {
        layout: LayoutConfig { nx: tiles, ny: tiles, panels },
        walk: WalkConfig::for_scale((max - min).length()),
        samples_per_panel: samples,
        run_seed: seed,
    };

    // A first layout, with placeholder data, just to choose the two panels.
    let zero = |_: Vec2| 0.0;
    let layout = wods_solver::Layout::new(min, max, &obstacles, &zero, &cfg.layout, cfg.masking_epsilon())?;
    // Row: a panel in the middle of its interface, out in the open left of the
    // obstacle — at an edge end the row collapses onto its two neighbours and
    // says nothing. Column source: the middle of the inflow edge, so the
    // response is not clipped by a corner.
    let (row_panel, source) = pick(&layout, centre - Vec2::new(0.75, 0.0), Vec2::new(0.0, centre.y));
    let row_at = layout.unknown_position(row_panel);

    // --- one row of P -----------------------------------------------------
    let edge = layout.unknown_edge(row_panel);
    let domain = layout.co_edge_domain(edge)?;
    let map = DomainExitMap { layout: &layout, domain: &domain };
    let key = StreamKey { run_seed: seed, tile_id: 0, query_id: 1 };
    let start = layout.unknown_region(row_panel);
    let valid = |p: Vec2| layout.is_valid(p);
    let row = estimate_transition(&domain.boundary, &cfg.local_walk(), start, &valid, samples * 8, key, &map)?;
    let targets: Vec<[f64; 3]> = row
        .weights
        .iter()
        .enumerate()
        .filter(|(_, w)| **w > 0.0)
        .map(|(l, &w)| {
            let p = layout.unknown_position(domain.unknowns[l]);
            [p.x, p.y, w]
        })
        .collect();
    eprintln!(
        "row at ({:.3}, {:.3}): {} interface targets, {:.3} of the mass absorbed on the box",
        row_at.x,
        row_at.y,
        targets.len(),
        row.absorbed
    );

    // --- one column of N·R ------------------------------------------------
    // Unit data on a single box panel: g is 1 within half a panel of its
    // centre and 0 elsewhere, so exactly that panel samples 1.
    let half = 0.5 * (max.x - min.x) / (tiles * panels) as f64;
    let spike = move |p: Vec2| f64::from((p - source).length() < half);
    let scene = Scene { min, max, obstacles: &obstacles, dirichlet: &spike, data_version: 1 };
    let solver = TiledSolver::solve(scene, cfg)?;
    let n = tiles * panels;
    let mut response = vec![None; n * n];
    for t in solver.interior_field()? {
        let [i, j] = t.tile;
        for (k, v) in t.values.iter().enumerate() {
            response[(j * panels + k / panels) * n + i * panels + k % panels] = *v;
        }
    }
    let peak = response.iter().flatten().fold(0.0f64, |m, &v| m.max(v));
    eprintln!("response to unit data at ({:.3}, {:.3}): peak {peak:.4}", source.x, source.y);

    let json = serde_json::json!({
        "min": [min.x, min.y], "max": [max.x, max.y],
        "tiles": [tiles, tiles], "panels": panels, "n": n,
        "samples_per_panel": samples,
        "obstacles": obstacles.iter().map(|o| o.vertices().iter().map(|v| [v.x, v.y]).collect::<Vec<_>>()).collect::<Vec<_>>(),
        // every unknown panel, for context
        "unknowns": (0..layout.unknown_count() as u32)
            .map(|i| { let p = layout.unknown_position(i); [p.x, p.y] }).collect::<Vec<_>>(),
        // one row of P
        "row": { "at": [row_at.x, row_at.y], "targets": targets, "absorbed": row.absorbed,
                 "samples": row.samples, "domain": domain.tiles },
        // one column of N·R
        "column": { "source": [source.x, source.y], "peak": peak, "values": response },
    });
    if let Some(dir) = out.parent() {
        fs::create_dir_all(dir)?;
    }
    fs::write(out, serde_json::to_string(&json)?).with_context(|| format!("writing {}", out.display()))?;
    eprintln!("wrote {}", out.display());
    Ok(())
}
