//! SPEC §5.1 analytic reference tests for WoS (Dirichlet) and WoSt (Neumann).
//!
//! Pass criterion: |estimate − exact| < 4σ + δ, where σ is the reported standard
//! error and δ a small deterministic-bias allowance (ε-shell, polygonal circle).
//! Seeds are fixed, so these are deterministic, not flaky.

use std::f64::consts::PI;
use wods_geom::{Boundary, Polygon, Vec2};
use wods_mc::{estimate_point, Estimate, Problem, StreamKey, WalkConfig};

fn unit_square() -> Boundary {
    let sq = Polygon::rectangle(Vec2::ZERO, Vec2::ONE).unwrap().into_polyline();
    Boundary::new(&[sq], &[]).unwrap()
}

fn key(q: u64) -> StreamKey {
    StreamKey { run_seed: 0xC0FFEE, tile_id: 0, query_id: q }
}

fn assert_close(est: &Estimate, exact: f64, delta: f64, what: &str) {
    let err = (est.mean - exact).abs();
    assert_eq!(est.truncated, 0, "{what}: truncated walks");
    assert!(
        err < 4.0 * est.std_error + delta,
        "{what}: est {:.6} exact {exact:.6} err {err:.2e} σ {:.2e}",
        est.mean,
        est.std_error
    );
}

const SQUARE_PTS: [(f64, f64); 4] = [(0.3, 0.4), (0.5, 0.5), (0.8, 0.2), (0.05, 0.9)];

#[test]
fn wos_laplace_unit_square() {
    let u = |p: Vec2| p.x * p.x - p.y * p.y + 0.5 * p.x * p.y + (PI * p.x).exp().recip() * (PI * p.y).cos();
    let b = unit_square();
    let prob = Problem::new(&b, &u).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    for (i, &(x, y)) in SQUARE_PTS.iter().enumerate() {
        let x = Vec2::new(x, y);
        let est = estimate_point(&prob, &cfg, x, 20_000, key(i as u64)).unwrap();
        assert_close(&est, u(x), 1e-3, &format!("laplace at {x}"));
    }
}

#[test]
fn wos_poisson_unit_square() {
    // u = sin(πx) sin(πy), -Δu = 2π² u, u = 0 on the boundary.
    let u = |p: Vec2| (PI * p.x).sin() * (PI * p.y).sin();
    let f = move |p: Vec2| 2.0 * PI * PI * u(p);
    let g = |_: Vec2| 0.0;
    let b = unit_square();
    let prob = Problem::new(&b, &g).unwrap().with_source(&f);
    let cfg = WalkConfig::for_scale(b.scale());
    for (i, &(x, y)) in SQUARE_PTS.iter().enumerate() {
        let x = Vec2::new(x, y);
        let est = estimate_point(&prob, &cfg, x, 20_000, key(i as u64)).unwrap();
        assert_close(&est, u(x), 2e-3, &format!("poisson at {x}"));
    }
}

#[test]
fn error_shrinks_like_one_over_sqrt_n() {
    let u = |p: Vec2| p.x * p.x - p.y * p.y;
    let b = unit_square();
    let prob = Problem::new(&b, &u).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    let x = Vec2::new(0.3, 0.6);
    let coarse = estimate_point(&prob, &cfg, x, 2_000, key(0)).unwrap();
    let fine = estimate_point(&prob, &cfg, x, 32_000, key(0)).unwrap();
    let ratio = coarse.std_error / fine.std_error;
    assert!((3.2..4.8).contains(&ratio), "σ ratio for 16× samples: {ratio}");
    assert_close(&coarse, u(x), 1e-3, "coarse");
    assert_close(&fine, u(x), 1e-3, "fine");
}

#[test]
fn bitwise_deterministic_across_thread_counts() {
    let u = |p: Vec2| p.x + 2.0 * p.y;
    let b = unit_square();
    let prob = Problem::new(&b, &u).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    let x = Vec2::new(0.4, 0.7);
    let run = |threads| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| estimate_point(&prob, &cfg, x, 5_000, key(3)).unwrap())
    };
    let a = run(1);
    assert_eq!(a.mean.to_bits(), run(4).mean.to_bits());
    assert_eq!(a.variance.to_bits(), run(7).variance.to_bits());
    let other = estimate_point(&prob, &cfg, x, 5_000, StreamKey { run_seed: 1, ..key(3) }).unwrap();
    assert_ne!(a.mean, other.mean);
}

#[test]
fn rejects_pure_neumann_and_bad_config() {
    let circle = Polygon::regular(Vec2::ZERO, 1.0, 16).unwrap().into_polyline();
    let b = Boundary::new(&[], &[circle]).unwrap();
    assert!(Problem::new(&b, &|_| 0.0).is_err());
    let b = unit_square();
    let prob = Problem::new(&b, &|_| 0.0).unwrap();
    let mut cfg = WalkConfig::for_scale(1.0);
    cfg.epsilon = -1.0;
    assert!(estimate_point(&prob, &cfg, Vec2::splat(0.5), 100, key(0)).is_err());
}

/// Potential flow past a cylinder of radius `a` in uniform stream U = 1:
/// φ = x (1 + a²/r²), which satisfies ∂φ/∂n = 0 on r = a.
/// Domain: square [-2, 2]² (Dirichlet φ) minus the disk (Neumann, 512-gon).
#[test]
fn wost_flow_past_cylinder() {
    const A: f64 = 0.5;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let outer = Polygon::rectangle(Vec2::splat(-2.0), Vec2::splat(2.0)).unwrap().into_polyline();
    let disk = Polygon::regular(Vec2::ZERO, A, 512).unwrap().into_polyline();
    let b = Boundary::new(&[outer], &[disk]).unwrap();
    let prob = Problem::new(&b, &phi).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    let pts = [(0.0, 0.8), (-0.9, 0.3), (1.2, -0.6), (0.55, 0.05), (-0.36, 0.38)];
    for (i, &(x, y)) in pts.iter().enumerate() {
        let x = Vec2::new(x, y);
        let est = estimate_point(&prob, &cfg, x, 20_000, key(i as u64)).unwrap();
        assert_close(&est, phi(x), 3e-3, &format!("cylinder at {x}"));
    }
}

/// The Neumann wall must actually matter: with the disk ignored, the estimate
/// at a point near the wall converges to the *harmonic extension* of the same
/// boundary data, which differs measurably from φ.
#[test]
fn neumann_wall_changes_the_answer() {
    const A: f64 = 0.5;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let outer = Polygon::rectangle(Vec2::splat(-2.0), Vec2::splat(2.0)).unwrap().into_polyline();
    let b = Boundary::new(&[outer], &[]).unwrap();
    let prob = Problem::new(&b, &phi).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    let x = Vec2::new(0.55, 0.05);
    let est = estimate_point(&prob, &cfg, x, 20_000, key(0)).unwrap();
    assert!((est.mean - phi(x)).abs() > 10.0 * est.std_error, "{est:?} vs {}", phi(x));
}

/// Regression: a walk starting closer to a wall than `ray_offset` (but not on
/// it) must still reflect, not slip through and get trapped inside the obstacle.
#[test]
fn start_just_off_a_wall_does_not_leak() {
    const A: f64 = 0.5;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let outer = Polygon::rectangle(Vec2::splat(-2.0), Vec2::splat(2.0)).unwrap().into_polyline();
    let poly = Polygon::regular(Vec2::ZERO, A, 64).unwrap();
    let edge = poly.segments().nth(8).unwrap();
    let mid = 0.5 * (edge.a + edge.b);
    let outward = -edge.left_normal(); // CCW polygon: left normal points inward
    let b = Boundary::new(&[outer], &[poly.into_polyline()]).unwrap();
    let prob = Problem::new(&b, &phi).unwrap();
    let cfg = WalkConfig::for_scale(b.scale());
    assert!(1e-10 < cfg.ray_offset);
    let x = mid + 1e-10 * outward;
    let est = estimate_point(&prob, &cfg, x, 4_000, key(0)).unwrap();
    assert_eq!(est.truncated, 0);
    assert_close(&est, phi(x), 1e-2, "just off the wall");
}
