//! Gradient estimator against analytic gradients (SPEC §5.1 for `∇u`).

use std::f64::consts::PI;
use wods_geom::{Boundary, Polygon, Vec2};
use wods_mc::{estimate_gradient, GradientEstimate, Problem, StreamKey, WalkConfig};

fn key(q: u64) -> StreamKey {
    StreamKey { run_seed: 0xD1FF, tile_id: 0, query_id: q }
}

fn unit_square() -> Boundary {
    let sq = Polygon::rectangle(Vec2::ZERO, Vec2::ONE).unwrap().into_polyline();
    Boundary::new(&[sq], &[]).unwrap()
}

fn check(e: &GradientEstimate, exact: Vec2, delta: f64, what: &str) {
    let err = e.mean - exact;
    eprintln!("{what}: err ({:+.2e}, {:+.2e}) se ({:.2e}, {:.2e}) R {:.3}", err.x, err.y, e.std_error.x, e.std_error.y, e.radius);
    assert!(err.x.abs() < 4.0 * e.std_error.x + delta, "{what}: x {:.5} vs {:.5}", e.mean.x, exact.x);
    assert!(err.y.abs() < 4.0 * e.std_error.y + delta, "{what}: y {:.5} vs {:.5}", e.mean.y, exact.y);
}

#[test]
fn harmonic_gradient_on_square() {
    let u = |p: Vec2| p.x * p.x - p.y * p.y + 0.5 * p.x * p.y + (-PI * p.x).exp() * (PI * p.y).cos();
    let du = |p: Vec2| {
        let e = (-PI * p.x).exp();
        Vec2::new(2.0 * p.x + 0.5 * p.y - PI * e * (PI * p.y).cos(), -2.0 * p.y + 0.5 * p.x - PI * e * (PI * p.y).sin())
    };
    let b = unit_square();
    let prob = Problem::new(&b, &u).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    for (i, p) in [(0.3, 0.4), (0.5, 0.5), (0.8, 0.2), (0.1, 0.85)].into_iter().enumerate() {
        let x = Vec2::new(p.0, p.1);
        let e = estimate_gradient(&prob, &cfg, x, 20_000, 1e-3, key(i as u64), None).unwrap();
        check(&e, du(x), 5e-3, &format!("harmonic {x}"));
    }
}

#[test]
fn poisson_gradient_uses_the_source_term() {
    let u = |p: Vec2| (PI * p.x).sin() * (PI * p.y).sin();
    let du = |p: Vec2| PI * Vec2::new((PI * p.x).cos() * (PI * p.y).sin(), (PI * p.x).sin() * (PI * p.y).cos());
    let f = move |p: Vec2| 2.0 * PI * PI * u(p);
    let g = |_: Vec2| 0.0;
    let b = unit_square();
    let cfg = WalkConfig::for_scale(b.scale());
    let with = Problem::new(&b, &g).unwrap().with_source(&f);
    let x = Vec2::new(0.3, 0.6);
    let e = estimate_gradient(&with, &cfg, x, 20_000, 1e-3, key(0), None).unwrap();
    check(&e, du(x), 5e-3, "poisson");
    // Without the source the answer is the zero function's gradient: the source term carries everything.
    let without = Problem::new(&b, &g).unwrap();
    let z = estimate_gradient(&without, &cfg, x, 1_000, 1e-3, key(0), None).unwrap();
    assert_eq!(z.mean, Vec2::ZERO);
}

/// Velocity of potential flow past a cylinder, including points whose ball
/// is limited by the wall rather than the outer box.
#[test]
fn cylinder_velocity() {
    const A: f64 = 0.5;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let vel = |p: Vec2| {
        let r4 = p.length_squared().powi(2);
        Vec2::new(1.0 + A * A * (p.y * p.y - p.x * p.x) / r4, -2.0 * A * A * p.x * p.y / r4)
    };
    let outer = Polygon::rectangle(Vec2::splat(-2.0), Vec2::splat(2.0)).unwrap().into_polyline();
    let disk = Polygon::regular(Vec2::ZERO, A, 512).unwrap().into_polyline();
    let b = Boundary::new(&[outer], &[disk]).unwrap();
    let prob = Problem::new(&b, &phi).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    for (i, p) in [(-0.9, 0.3), (0.0, 0.8), (1.2, -0.6), (0.0, 0.6), (-0.65, 0.0)].into_iter().enumerate() {
        let x = Vec2::new(p.0, p.1);
        let e = estimate_gradient(&prob, &cfg, x, 20_000, 1e-3, key(i as u64), None).unwrap();
        check(&e, vel(x), 1e-2, &format!("cylinder {x}"));
    }
}

#[test]
fn rejects_points_on_boundaries() {
    let u = |p: Vec2| p.x;
    let b = unit_square();
    let prob = Problem::new(&b, &u).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    assert!(estimate_gradient(&prob, &cfg, Vec2::new(0.5, 1e-6), 100, 1e-3, key(0), None).is_err());
}

/// Mirror balls across straight walls: φ = cosh(πx) cos(πy) has ∂φ/∂y = 0 on
/// y = 0 and y = 1, so a channel with those walls and Dirichlet ends has it as
/// exact solution. Near a wall the mirror ball is far larger than the plain
/// ball, so σ drops, and the estimate stays unbiased. Also checks the offset
/// form used for the disturbance (u = φ − c·x, mirroring u + c·x).
#[test]
fn mirror_ball_near_a_straight_wall() {
    use std::f64::consts::PI;
    use wods_geom::Polyline;
    let phi = |p: Vec2| (PI * p.x).cosh() * (PI * p.y).cos();
    let grad = |p: Vec2| PI * Vec2::new((PI * p.x).sinh() * (PI * p.y).cos(), -(PI * p.x).cosh() * (PI * p.y).sin());
    let left = Polyline::new(vec![Vec2::new(0.0, 0.0), Vec2::new(0.0, 1.0)], false).unwrap();
    let right = Polyline::new(vec![Vec2::new(1.0, 0.0), Vec2::new(1.0, 1.0)], false).unwrap();
    let bottom = Polyline::new(vec![Vec2::new(1.5, 0.0), Vec2::new(-0.5, 0.0)], false).unwrap();
    let top = Polyline::new(vec![Vec2::new(-0.5, 1.0), Vec2::new(1.5, 1.0)], false).unwrap();
    let b = Boundary::new(&[left, right], &[bottom, top]).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    let prob = Problem::new(&b, &phi).unwrap();
    for (i, p) in [(0.5, 0.04), (0.3, 0.95), (0.6, 0.1)].into_iter().enumerate() {
        let x = Vec2::new(p.0, p.1);
        let plain = estimate_gradient(&prob, &cfg, x, 20_000, 1e-3, key(i as u64), None).unwrap();
        let mirror = estimate_gradient(&prob, &cfg, x, 20_000, 1e-3, key(i as u64), Some(Vec2::ZERO)).unwrap();
        eprintln!("{x}: plain R {:.3} σ ({:.1e},{:.1e}) | mirror R {:.3} σ ({:.1e},{:.1e}) err ({:+.1e},{:+.1e})",
            plain.radius, plain.std_error.x, plain.std_error.y, mirror.radius, mirror.std_error.x, mirror.std_error.y,
            mirror.mean.x - grad(x).x, mirror.mean.y - grad(x).y);
        assert!(mirror.mirrored && mirror.radius > 3.0 * plain.radius);
        let e = mirror.mean - grad(x);
        assert!(e.x.abs() < 4.0 * mirror.std_error.x + 5e-3 && e.y.abs() < 4.0 * mirror.std_error.y + 5e-3, "mirror biased at {x}");
        assert!(mirror.std_error.length() < 0.5 * plain.std_error.length());
    }
    // Offset form: u = φ − c·x with walls carrying flux −c·n, mirror T = u + c·x.
    let c = Vec2::new(0.7, 0.4);
    let u = move |p: Vec2| phi(p) - c.dot(p);
    let flux = move |_: Vec2, n: Vec2| -c.dot(n);
    let prob = Problem::new(&b, &u).unwrap().with_flux(&flux);
    let x = Vec2::new(0.5, 0.06);
    let m = estimate_gradient(&prob, &cfg, x, 20_000, 1e-3, key(9), Some(c)).unwrap();
    let e = m.mean - (grad(x) - c);
    eprintln!("offset: R {:.3} err ({:+.1e},{:+.1e}) σ ({:.1e},{:.1e})", m.radius, e.x, e.y, m.std_error.x, m.std_error.y);
    assert!(m.mirrored && e.x.abs() < 4.0 * m.std_error.x + 5e-3 && e.y.abs() < 4.0 * m.std_error.y + 5e-3);
}
