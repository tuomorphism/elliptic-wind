//! `wods streamlines <field.json>`: RK4 streamlines and spec §5.4 checks on a
//! velocity grid exported by `wods urban --out`.
//!
//! Seeds: evenly spaced on the upwind edge(s) of the box (traced forward), plus
//! a coarse lattice of street points traced both ways and joined, so sheltered
//! streets that upwind lines never reach still get lines.
//!
//! Checks:
//! * divergence and vorticity of the grid (zero for potential flow, so they
//!   measure noise), normalised by speed / cell;
//! * wall-normal velocity fraction `|u·n| / |u|` in cells 2–5 m from a wall,
//!   against the same fraction for the undisturbed free stream. Potential
//!   flow runs along walls, so the solver's fraction should be much smaller.

use std::{fs, path::Path};

use anyhow::{Context, Result};
use rayon::prelude::*;
use serde::Deserialize;
use wods_geom::{Boundary, Polygon, Vec2};
use wods_wind::{trace, Stop, Streamline, StreamlineConfig, VelocityGrid};

#[derive(Deserialize)]
struct Export {
    min: [f64; 2],
    grid: f64,
    gx: usize,
    gy: usize,
    wind: [f64; 2],
    field: Vec<Option<Vec<f64>>>,
    obstacles: Vec<Vec<[f64; 2]>>,
}

fn quantile(mut v: Vec<f64>, p: f64) -> f64 {
    v.sort_by(f64::total_cmp);
    v[((v.len() as f64 * p) as usize).min(v.len() - 1)]
}

pub fn run(input: &Path, out: &Path, seed_spacing: f64, lattice: f64, step: f64) -> Result<()> {
    let ex: Export = serde_json::from_str(&fs::read_to_string(input).with_context(|| format!("reading {}", input.display()))?)?;
    let min = Vec2::new(ex.min[0], ex.min[1]);
    let data: Vec<Option<Vec2>> = ex.field.iter().map(|c| c.as_ref().map(|c| Vec2::new(c[0], c[1]))).collect();
    let grid = VelocityGrid::new(min, ex.grid, ex.gx, ex.gy, data)?;
    let max = grid.max();
    let obstacles: Vec<Polygon> =
        ex.obstacles.iter().map(|o| Polygon::new(o.iter().map(|p| Vec2::new(p[0], p[1])).collect())).collect::<Result<_, _>>()?;
    let walls = Boundary::new(&[], &obstacles.iter().map(|o| o.as_polyline().clone()).collect::<Vec<_>>())?;
    let boxes: Vec<(Vec2, Vec2)> = obstacles.iter().map(Polygon::bounds).collect();
    let blocked = |p: Vec2| {
        obstacles.iter().zip(&boxes).any(|(o, (a, b))| p.x >= a.x && p.y >= a.y && p.x <= b.x && p.y <= b.y && o.contains(p))
    };
    let wind = Vec2::new(ex.wind[0], ex.wind[1]);
    let cfg = StreamlineConfig { step, max_length: 4.0 * (max - min).length(), min_speed: 1e-3, backward: false };

    // Upwind-edge seeds, one cell inside the box.
    let inset = 0.75 * ex.grid;
    let mut seeds = Vec::new();
    let edges = [
        (Vec2::X, Vec2::new(min.x + inset, min.y), Vec2::new(min.x + inset, max.y)),
        (-Vec2::X, Vec2::new(max.x - inset, min.y), Vec2::new(max.x - inset, max.y)),
        (Vec2::Y, Vec2::new(min.x, min.y + inset), Vec2::new(max.x, min.y + inset)),
        (-Vec2::Y, Vec2::new(min.x, max.y - inset), Vec2::new(max.x, max.y - inset)),
    ];
    for (inward, a, b) in edges {
        if inward.dot(wind) > 0.1 {
            let n = ((b - a).length() / seed_spacing).floor() as usize;
            seeds.extend((0..n).map(|k| a + (b - a) * ((k as f64 + 0.5) / n as f64)));
        }
    }
    // Cells within the gradient estimator's minimum ball of the box are left
    // empty, so a line running out of data in that strip has left the box.
    let edge_strip = 2.0 * ex.grid.max(1.0);
    let classify = |mut l: Streamline| {
        if let (Stop::NoData, Some(&[x, y])) = (l.stop, l.points.last()) {
            let p = Vec2::new(x, y);
            if (p - min).min(max - p).min_element() < edge_strip {
                l.stop = Stop::LeftDomain;
            }
        }
        l
    };
    let upwind: Vec<Streamline> = seeds.par_iter().map(|&s| classify(trace(&grid, s, &cfg, blocked))).collect();

    // Lattice seeds through streets, traced both ways and joined.
    let (lx, ly) = (((max.x - min.x) / lattice) as usize, ((max.y - min.y) / lattice) as usize);
    let lattice_seeds: Vec<Vec2> = (0..lx * ly)
        .map(|k| min + Vec2::new((k % lx) as f64 + 0.5, (k / lx) as f64 + 0.5) * lattice)
        .filter(|&p| grid.sample(p).is_some() && !blocked(p))
        .collect();
    let joined: Vec<Streamline> = lattice_seeds
        .par_iter()
        .map(|&s| {
            let f = trace(&grid, s, &cfg, blocked);
            let b = trace(&grid, s, &StreamlineConfig { backward: true, ..cfg }, blocked);
            let mut points: Vec<[f64; 2]> = b.points.iter().rev().copied().collect();
            points.extend_from_slice(&f.points[1..]);
            let length = f.length + b.length;
            let mean_curvature =
                if length > 0.0 { (f.mean_curvature * f.length + b.mean_curvature * b.length) / length } else { 0.0 };
            Streamline { points, stop: f.stop, length, mean_curvature }
        })
        .collect();

    // Diagnostics.
    let (div, vort) = grid.diagnostics();
    let speed = quantile(grid_speeds(&grid), 0.5);
    let norm = speed / ex.grid;
    let div_med = quantile(div.iter().flatten().map(|v| v.abs()).collect(), 0.5) / norm;
    let vort_med = quantile(vort.iter().flatten().map(|v| v.abs()).collect(), 0.5) / norm;
    let mut solver_frac = Vec::new();
    let mut free_frac = Vec::new();
    for j in 0..ex.gy {
        for i in 0..ex.gx {
            let Some(u) = grid.get(i, j) else { continue };
            let p = min + Vec2::new(i as f64 + 0.5, j as f64 + 0.5) * ex.grid;
            if let Some(c) = walls.closest_neumann(p)
                && (2.0..5.0).contains(&c.distance)
            {
                let n = walls.neumann_segments()[c.segment].left_normal();
                solver_frac.push(u.dot(n).abs() / u.length());
                free_frac.push(wind.dot(n).abs() / wind.length());
            }
        }
    }
    let all: Vec<&Streamline> = upwind.iter().chain(&joined).collect();
    let count = |s: Stop| upwind.iter().filter(|l| l.stop == s).count();
    eprintln!(
        "{} upwind lines (stops: {} left box, {} at walls, {} no data, {} stagnation), {} lattice lines; mean curvature median {:.4} rad/m",
        upwind.len(),
        count(Stop::LeftDomain),
        count(Stop::Blocked),
        count(Stop::NoData),
        count(Stop::Stagnation),
        joined.len(),
        quantile(all.iter().map(|l| l.mean_curvature).collect(), 0.5)
    );
    eprintln!("|div| median {div_med:.3}, |vorticity| median {vort_med:.3} (× median speed / cell)");
    eprintln!(
        "wall-normal fraction |u·n|/|u| in {} cells 2–5 m from walls: solver median {:.3}, free stream median {:.3}",
        solver_frac.len(),
        quantile(solver_frac.clone(), 0.5),
        quantile(free_frac.clone(), 0.5)
    );
    let r = |x: f64| (x * 100.0).round() / 100.0;
    let simplify = |l: &Streamline| -> Vec<[f64; 2]> { l.points.iter().step_by(2).map(|p| [r(p[0]), r(p[1])]).collect() };
    let json = serde_json::json!({
        "step": step,
        "upwind": upwind.iter().map(|l| serde_json::json!({ "points": simplify(l), "stop": l.stop, "length": r(l.length), "curvature": l.mean_curvature })).collect::<Vec<_>>(),
        "lattice": joined.iter().map(|l| serde_json::json!({ "points": simplify(l), "length": r(l.length), "curvature": l.mean_curvature })).collect::<Vec<_>>(),
        "checks": {
            "div_median": div_med, "vort_median": vort_med,
            "div_p90": quantile(div.iter().flatten().map(|v| v.abs()).collect(), 0.9) / norm,
            "wall_normal_solver_median": quantile(solver_frac.clone(), 0.5),
            "wall_normal_solver_p90": quantile(solver_frac.clone(), 0.9),
            "wall_normal_free_median": quantile(free_frac.clone(), 0.5),
            "wall_cells": solver_frac.len(),
            "curvature_median": quantile(all.iter().map(|l| l.mean_curvature).collect(), 0.5),
            "upwind_stops": {
                "left_domain": count(Stop::LeftDomain), "blocked": count(Stop::Blocked),
                "no_data": count(Stop::NoData), "stagnation": count(Stop::Stagnation), "max_length": count(Stop::MaxLength),
            },
        },
    });
    fs::write(out, serde_json::to_string(&json)?)?;
    eprintln!("wrote {}", out.display());
    Ok(())
}

fn grid_speeds(g: &VelocityGrid) -> Vec<f64> {
    (0..g.ny).flat_map(|j| (0..g.nx).filter_map(move |i| g.get(i, j).map(|v| v.length()))).collect()
}
