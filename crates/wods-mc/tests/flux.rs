//! Walk on Stars with non-zero wall flux, and the disturbance formulation
//! φ = U·x + ψ it enables.

use wods_geom::{Boundary, Polygon, Polyline, Vec2};
use wods_mc::{estimate_gradient, estimate_point, Problem, StreamKey, WalkConfig};

fn key(q: u64) -> StreamKey {
    StreamKey { run_seed: 0xF1A5, tile_id: 0, query_id: q }
}

/// u = x·y on the unit square: Dirichlet on x = 0, 1; walls y = 0, 1 carry
/// flux ∂u/∂n = ∇u·n (−x at the bottom, +x at the top).
#[test]
fn channel_with_wall_flux() {
    let u = |p: Vec2| p.x * p.y;
    let grad = |p: Vec2| Vec2::new(p.y, p.x);
    let flux = move |z: Vec2, n: Vec2| grad(z).dot(n);
    let left = Polyline::new(vec![Vec2::new(0.0, 0.0), Vec2::new(0.0, 1.0)], false).unwrap();
    let right = Polyline::new(vec![Vec2::new(1.0, 0.0), Vec2::new(1.0, 1.0)], false).unwrap();
    // Domain on the right of each wall: bottom runs right-to-left, top left-to-right.
    let bottom = Polyline::new(vec![Vec2::new(1.1, 0.0), Vec2::new(-0.1, 0.0)], false).unwrap();
    let top = Polyline::new(vec![Vec2::new(-0.1, 1.0), Vec2::new(1.1, 1.0)], false).unwrap();
    let b = Boundary::new(&[left, right], &[bottom, top]).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    let with = Problem::new(&b, &u).unwrap().with_flux(&flux);
    let without = Problem::new(&b, &u).unwrap();
    // Off the midline y = 0.5, where the zero-flux solution coincides with x·y by symmetry.
    for (i, p) in [(0.3, 0.3), (0.7, 0.1), (0.5, 0.85)].into_iter().enumerate() {
        let x = Vec2::new(p.0, p.1);
        let e = estimate_point(&with, &cfg, x, 40_000, key(i as u64)).unwrap();
        eprintln!("channel {x}: est {:.4} exact {:.4} σ {:.1e}", e.mean, u(x), e.std_error);
        assert!((e.mean - u(x)).abs() < 4.0 * e.std_error + 2e-3, "with flux at {x}");
        // Zero-flux walls give a different, wrong answer here.
        let z = estimate_point(&without, &cfg, x, 40_000, key(i as u64)).unwrap();
        assert!((z.mean - u(x)).abs() > 6.0 * z.std_error.max(e.std_error), "flux had no effect at {x}");
    }
}

/// Cylinder in a stream: ψ = a² x / r² with ψ = ψ_exact on the box and wall
/// flux −U·n. Values, velocity U + ∇ψ, and the variance gain over solving φ.
#[test]
fn cylinder_disturbance() {
    const A: f64 = 0.5;
    let u_inf = Vec2::X;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let psi = |p: Vec2| A * A * p.x / p.length_squared();
    let vel = |p: Vec2| {
        let r4 = p.length_squared().powi(2);
        Vec2::new(1.0 + A * A * (p.y * p.y - p.x * p.x) / r4, -2.0 * A * A * p.x * p.y / r4)
    };
    let flux = move |_: Vec2, n: Vec2| -u_inf.dot(n);
    let outer = Polygon::rectangle(Vec2::splat(-2.0), Vec2::splat(2.0)).unwrap().into_polyline();
    let disk = Polygon::regular(Vec2::ZERO, A, 512).unwrap().into_polyline(); // CCW
    let b = Boundary::new(&[outer], &[disk]).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    let dist = Problem::new(&b, &psi).unwrap().with_flux(&flux);
    let full = Problem::new(&b, &phi).unwrap();
    for (i, p) in [(-0.9, 0.3), (0.0, 0.8), (1.2, -0.6), (-0.6, 0.05)].into_iter().enumerate() {
        let x = Vec2::new(p.0, p.1);
        let d = estimate_point(&dist, &cfg, x, 20_000, key(i as u64)).unwrap();
        let f = estimate_point(&full, &cfg, x, 20_000, key(i as u64)).unwrap();
        eprintln!("ψ at {x}: err {:+.1e} σ {:.1e} | φ σ {:.1e}", d.mean - psi(x), d.std_error, f.std_error);
        assert!((d.mean - psi(x)).abs() < 4.0 * d.std_error + 3e-3, "ψ at {x}");

        let gd = estimate_gradient(&dist, &cfg, x, 10_000, 1e-3, key(i as u64), None).unwrap();
        let gf = estimate_gradient(&full, &cfg, x, 10_000, 1e-3, key(i as u64), None).unwrap();
        let v = u_inf + gd.mean;
        let err = v - vel(x);
        eprintln!(
            "  velocity err ({:+.1e}, {:+.1e}) σ ({:.1e}, {:.1e}) | φ-gradient σ ({:.1e}, {:.1e})",
            err.x, err.y, gd.std_error.x, gd.std_error.y, gf.std_error.x, gf.std_error.y
        );
        assert!(err.x.abs() < 4.0 * gd.std_error.x + 1e-2 && err.y.abs() < 4.0 * gd.std_error.y + 1e-2, "velocity at {x}");
    }
}
