//! Manufactured-solution check of the wall-flux term (walkthrough part 2, F1).
//!
//! u = x² − y² in [-2, 2]², Dirichlet data u on the box, exact flux ∇u·n on the
//! walls. A thin slab exposes hidden back faces inside the star disc; the
//! cylinder is the control (its back side is never inside the disc).
use wods_geom::{Boundary, Polygon, Vec2};
use wods_mc::*;
fn main() {
    let u = |p: Vec2| p.x * p.x - p.y * p.y;
    let grad = |p: Vec2| Vec2::new(2.0 * p.x, -2.0 * p.y);
    let flux = move |z: Vec2, n: Vec2| grad(z).dot(n);
    let outer = Polygon::rectangle(Vec2::splat(-2.0), Vec2::splat(2.0)).unwrap().into_polyline();
    let cases: [(&str, Polygon, [(f64, f64); 4]); 2] = [
        ("thin slab 3 x 0.2", Polygon::rectangle(Vec2::new(-1.5, -0.1), Vec2::new(1.5, 0.1)).unwrap(), [(0.0, 0.3), (0.0, -0.6), (1.0, 0.4), (-0.4, 1.2)]),
        ("cylinder r=0.5", Polygon::regular(Vec2::ZERO, 0.5, 256).unwrap(), [(0.0, 0.7), (0.0, -0.9), (1.0, 0.4), (-0.4, 1.2)]),
    ];
    for (name, obs, pts) in cases {
        let b = Boundary::new(&[outer.clone()], &[obs.into_polyline()]).unwrap();
        let prob = Problem::new(&b, &u).unwrap().with_flux(&flux);
        let cfg = WalkConfig::for_scale(b.scale());
        for (i, p) in pts.into_iter().enumerate() {
            let x = Vec2::new(p.0, p.1);
            let e = estimate_point(&prob, &cfg, x, 40_000, StreamKey { run_seed: 3, tile_id: 0, query_id: i as u64 }).unwrap();
            println!("{name:18} {x}: est {:+.4} exact {:+.4} err {:+.4} = {:+.1} σ", e.mean, u(x), e.mean - u(x), (e.mean - u(x)) / e.std_error);
        }
    }
}
