//! Regenerate the walkthrough's mirror-ball sample from an existing export
//! (same selection rule as `urban::process_data`), without recomputing the field.
use wods_geom::io::{footprints, shapefile};
use wods_geom::Vec2;
use wods_mc::{first_passage, mirror_ball_at, walk_rng, StreamKey, WalkConfig, WalkData};
use wods_solver::{DomainKind, Layout, LayoutConfig};
fn main() {
    let ex: serde_json::Value = serde_json::from_str(&std::fs::read_to_string("out/helsinki-mirror.json").unwrap()).unwrap();
    let data = shapefile::read_shapefile("data/export_Building").unwrap();
    let prep = footprints::prepare_obstacles(&data.footprints, &Default::default()).unwrap();
    let f = |k: &str, i: usize| ex[k][i].as_f64().unwrap();
    let (min, max) = (Vec2::new(f("min", 0), f("min", 1)), Vec2::new(f("max", 0), f("max", 1)));
    let wind = Vec2::new(f("wind", 0), f("wind", 1));
    let zero = |_: Vec2| 0.0;
    let flux = move |_: Vec2, n: Vec2| -wind.dot(n);
    let scale = (max - min).length();
    let l = Layout::new(min, max, &prep.obstacles, &zero, &LayoutConfig { nx: 13, ny: 10, node_spacing: 5.0, wall_offset: 1e-6 * scale }).unwrap();
    let wall = |p: Vec2| prep.obstacles.iter().flat_map(|o| o.segments().map(move |e| e.distance(p))).fold(f64::INFINITY, f64::min);
    let (g, gx) = (ex["grid"].as_f64().unwrap(), ex["gx"].as_u64().unwrap() as usize);
    let centre = 0.5 * (min + max);
    let mut best: Option<(f64, Vec2, Vec<f64>)> = None;
    for (i, c) in ex["field"].as_array().unwrap().iter().enumerate() {
        let Some(c) = c.as_array() else { continue };
        let c: Vec<f64> = c.iter().map(|v| v.as_f64().unwrap()).collect();
        let x = min + Vec2::new((i % gx) as f64 + 0.5, (i / gx) as f64 + 0.5) * g;
        if c[6] < 0.5 || (x - centre).length() > 300.0 { continue; }
        let w = wall(x);
        if w >= 6.0 { continue; }
        let gain = c[5] / w;
        if best.as_ref().is_none_or(|b| gain > b.0) { best = Some((gain, x, c)); }
    }
    let (_, x, c) = best.unwrap();
    let (i, j) = l.tile_of(x).unwrap();
    let d = l.domain(DomainKind::Block([i.saturating_sub(1), (i + 2).min(l.nx), j.saturating_sub(1), (j + 2).min(l.ny)])).unwrap();
    let (radius, a, nrm) = mirror_ball_at(&d.boundary, x).unwrap();
    let cfg = WalkConfig::for_scale(scale);
    let r = |v: f64| (v * 100.0).round() / 100.0;
    let wd = WalkData { source: None, flux: Some(&flux) };
    let samples: Vec<_> = (0..6).map(|k| {
        let nu = Vec2::from_angle(std::f64::consts::TAU * (k as f64 + 0.3) / 6.0);
        let y = x + radius * nu;
        let sd = (y - a).dot(nrm);
        let img = if sd < 0.0 { y - 2.0 * sd * nrm } else { y };
        let mut pts = Vec::new();
        let e = first_passage(&d.boundary, wd, &cfg, img, &mut walk_rng(StreamKey { run_seed: 77, tile_id: 0, query_id: 0 }, 100 + k), |s| pts.push([r(s.x.x), r(s.x.y)]));
        pts.push([r(e.point.x), r(e.point.y)]);
        serde_json::json!({ "sphere": [r(y.x), r(y.y)], "image": [r(img.x), r(img.y)], "walk": pts })
    }).collect();
    let plain = d.boundary.closest_neumann(x).unwrap().distance;
    let out = serde_json::json!({ "x": [r(x.x), r(x.y)], "radius": r(radius), "plain_radius": r(plain), "line_point": [r(a.x), r(a.y)],
        "normal": [nrm.x, nrm.y], "velocity": [c[0], c[1]], "std_error": c[2], "samples": samples });
    eprintln!("cell ({:.1}, {:.1}): wall {:.2} m, mirror R {:.2} m (gain {:.1}x), σ {:.3}, speed {:.2}", x.x, x.y, plain, radius, radius / plain, c[2], (c[0] * c[0] + c[1] * c[1]).sqrt());
    println!("{out}");
}
