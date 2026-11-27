//! SPEC §5.2: tiled WoDS agrees with exact solutions and with untiled WoS.

use std::f64::consts::PI;
use wods_geom::{Boundary, Polygon, Vec2};
use wods_mc::{estimate_point, Problem, ScalarField, StreamKey, WalkConfig};
use wods_solver::{LayoutConfig, Scene, SolverConfig, TiledSolver};

fn config(tiles: usize, spacing: f64, scale: f64, spr: u64) -> SolverConfig {
    SolverConfig {
        layout: LayoutConfig { nx: tiles, ny: tiles, node_spacing: spacing, wall_offset: 1e-6 * scale },
        walk: WalkConfig::for_scale(scale),
        samples_per_replicate: spr,
        replicates: 8,
        run_seed: 42,
    }
}

/// Interface node z-scores against the exact solution. `delta` absorbs the
/// deterministic interpolation / ε-shell bias.
fn check_nodes(s: &TiledSolver, exact: ScalarField, delta: f64, what: &str) {
    let sol = &s.solution;
    let mut zs = Vec::new();
    for ((p, v), se) in sol.positions.iter().zip(&sol.values).zip(&sol.std_error) {
        let e = exact(Vec2::new(p[0], p[1]));
        let err = v - e;
        let z = err / se;
        zs.push(z);
        assert!(err.abs() < 5.0 * se + delta, "{what}: node {p:?} value {v:.5} exact {e:.5} se {se:.2e}");
    }
    let mean = zs.iter().sum::<f64>() / zs.len() as f64;
    let within = zs.iter().filter(|z| z.abs() < 3.0).count() as f64 / zs.len() as f64;
    eprintln!("{what}: {} nodes, mean z {mean:+.3}, |z|<3 {:.3}, steps {:.1}", zs.len(), within, sol.mean_steps);
    // σ comes from 8 replicates (z ~ Student t, 7 dof: 98% within 3) and node
    // errors are correlated through the solve, so whole runs shift together.
    // Unbiased runs measured over 48 seeds range 0.935–1.0.
    assert!(within > 0.90, "{what}: only {within:.3} of node z-scores within 3");
}

fn check_points(s: &TiledSolver, pts: &[Vec2], exact: ScalarField, delta: f64, what: &str) {
    let est = s.evaluate(pts, 20_000).unwrap();
    for (p, e) in pts.iter().zip(&est) {
        let err = e.mean - exact(*p);
        eprintln!("{what}: {p} err {err:+.2e} se {:.2e} (walk {:.1e}, iface {:.1e})", e.std_error, e.walk_std_error, e.interface_std_error);
        assert!(err.abs() < 4.0 * e.std_error + delta, "{what}: at {p} est {:.5} exact {:.5}", e.mean, exact(*p));
    }
}

#[test]
fn linear_solution_is_reproduced() {
    // Linear u: interpolation is exact, so only Monte Carlo error remains.
    let u = |p: Vec2| 1.0 + 2.0 * p.x - 3.0 * p.y;
    let scene = Scene { min: Vec2::ZERO, max: Vec2::ONE, obstacles: &[], dirichlet: &u, source: None, flux: None, data_version: 0 };
    let s = TiledSolver::solve(scene, config(3, 0.05, 2f64.sqrt(), 256)).unwrap();
    check_nodes(&s, &u, 1e-3, "linear");
    check_points(&s, &[Vec2::new(0.2, 0.7), Vec2::new(0.5, 0.5), Vec2::new(0.9, 0.1)], &u, 1e-3, "linear");
}

#[test]
fn laplace_matches_exact() {
    let u = |p: Vec2| p.x * p.x - p.y * p.y + 0.5 * p.x * p.y + (-PI * p.x).exp() * (PI * p.y).cos();
    let scene = Scene { min: Vec2::ZERO, max: Vec2::ONE, obstacles: &[], dirichlet: &u, source: None, flux: None, data_version: 0 };
    let s = TiledSolver::solve(scene, config(4, 0.25 / 8.0, 2f64.sqrt(), 256)).unwrap();
    check_nodes(&s, &u, 2e-3, "laplace");
    check_points(&s, &[Vec2::new(0.3, 0.4), Vec2::new(0.5, 0.5), Vec2::new(0.05, 0.9)], &u, 2e-3, "laplace");
}

#[test]
fn poisson_matches_exact() {
    let u = |p: Vec2| (PI * p.x).sin() * (PI * p.y).sin();
    let f = move |p: Vec2| 2.0 * PI * PI * u(p);
    let g = |_: Vec2| 0.0;
    let scene = Scene { min: Vec2::ZERO, max: Vec2::ONE, obstacles: &[], dirichlet: &g, source: Some(&f), flux: None, data_version: 0 };
    let s = TiledSolver::solve(scene, config(3, 1.0 / 24.0, 2f64.sqrt(), 256)).unwrap();
    check_nodes(&s, &u, 3e-3, "poisson");
    check_points(&s, &[Vec2::new(0.3, 0.6), Vec2::new(0.5, 0.5), Vec2::new(0.8, 0.15)], &u, 3e-3, "poisson");
}

/// Cylinder in a uniform stream, 4 × 4 tiles: interfaces cross the wall, the
/// centre vertex is inside the obstacle. Compared against the exact potential
/// and against untiled Walk on Stars on the same geometry.
#[test]
fn cylinder_tiled_matches_exact_and_untiled() {
    const A: f64 = 0.5;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let disk = Polygon::regular(Vec2::ZERO, A, 128).unwrap();
    let obstacles = [disk.clone()];
    let scene = Scene { min: Vec2::splat(-2.0), max: Vec2::splat(2.0), obstacles: &obstacles, dirichlet: &phi, source: None, flux: None, data_version: 0 };
    let scale = 32f64.sqrt();
    let s = TiledSolver::solve(scene, config(4, 1.0 / 16.0, scale, 256)).unwrap();
    check_nodes(&s, &phi, 5e-3, "cylinder");
    let pts = [Vec2::new(-0.9, 0.3), Vec2::new(0.55, 0.05), Vec2::new(1.2, -0.6), Vec2::new(0.0, 0.8)];
    check_points(&s, &pts, &phi, 5e-3, "cylinder");

    let outer = Polygon::rectangle(Vec2::splat(-2.0), Vec2::splat(2.0)).unwrap().into_polyline();
    let b = Boundary::new(&[outer], &[disk.into_polyline()]).unwrap();
    let prob = Problem::new(&b, &phi).unwrap();
    let tiled = s.evaluate(&pts, 20_000).unwrap();
    for (q, (p, t)) in pts.iter().zip(&tiled).enumerate() {
        let key = StreamKey { run_seed: 7, tile_id: 0, query_id: q as u64 };
        let u = estimate_point(&prob, &WalkConfig::for_scale(scale), *p, 20_000, key).unwrap();
        let tol = 4.0 * t.std_error.hypot(u.std_error) + 5e-3;
        assert!((t.mean - u.mean).abs() < tol, "tiled {:.5} vs untiled {:.5} at {p}", t.mean, u.mean);
    }
}

/// Tiled velocity for the cylinder against the analytic `∇φ`, plus a check
/// that a linear potential gives its exact constant gradient.
#[test]
fn tiled_gradients() {
    const A: f64 = 0.5;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let vel = |p: Vec2| {
        let r4 = p.length_squared().powi(2);
        Vec2::new(1.0 + A * A * (p.y * p.y - p.x * p.x) / r4, -2.0 * A * A * p.x * p.y / r4)
    };
    let disk = Polygon::regular(Vec2::ZERO, A, 128).unwrap();
    let obstacles = [disk];
    let scene = Scene { min: Vec2::splat(-2.0), max: Vec2::splat(2.0), obstacles: &obstacles, dirichlet: &phi, source: None, flux: None, data_version: 0 };
    let scale = 32f64.sqrt();
    let s = TiledSolver::solve(scene, config(4, 1.0 / 16.0, scale, 256)).unwrap();
    let pts = [Vec2::new(-0.9, 0.3), Vec2::new(0.0, 0.8), Vec2::new(1.2, -0.6), Vec2::new(-1.5, -1.5), Vec2::new(0.7, 0.7)];
    let g = s.gradient(&pts, 20_000, 1e-3, None).unwrap();
    for (p, e) in pts.iter().zip(&g) {
        let err = e.mean - vel(*p);
        eprintln!("grad {p}: err ({:+.2e}, {:+.2e}) se ({:.2e}, {:.2e}) iface ({:.1e}, {:.1e}) R {:.2}",
            err.x, err.y, e.std_error.x, e.std_error.y, e.interface_std_error.x, e.interface_std_error.y, e.radius);
        assert!(err.x.abs() < 4.0 * e.std_error.x + 1e-2 && err.y.abs() < 4.0 * e.std_error.y + 1e-2, "at {p}: {:?} vs {:?}", e.mean, vel(*p));
    }

    let lin = |p: Vec2| 0.3 + 2.0 * p.x - 0.5 * p.y;
    let scene = Scene { min: Vec2::ZERO, max: Vec2::ONE, obstacles: &[], dirichlet: &lin, source: None, flux: None, data_version: 0 };
    let s = TiledSolver::solve(scene, config(3, 0.05, 2f64.sqrt(), 256)).unwrap();
    let g = s.gradient(&[Vec2::new(0.5, 0.5), Vec2::new(0.2, 0.8)], 20_000, 1e-3, None).unwrap();
    for e in &g {
        let err = e.mean - Vec2::new(2.0, -0.5);
        assert!(err.x.abs() < 4.0 * e.std_error.x + 1e-3 && err.y.abs() < 4.0 * e.std_error.y + 1e-3, "{e:?}");
    }
}

/// Disturbance formulation on tiles: solve ψ = φ − U·x (wall flux −U·n),
/// recover velocity U + ∇ψ, and check it is both correct and less noisy than
/// differentiating φ directly.
#[test]
fn tiled_disturbance_cylinder() {
    const A: f64 = 0.5;
    let u_inf = Vec2::X;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let psi = |p: Vec2| A * A * p.x / p.length_squared();
    let vel = |p: Vec2| {
        let r4 = p.length_squared().powi(2);
        Vec2::new(1.0 + A * A * (p.y * p.y - p.x * p.x) / r4, -2.0 * A * A * p.x * p.y / r4)
    };
    let flux = move |_: Vec2, n: Vec2| -u_inf.dot(n);
    // Clockwise on purpose: the layout must reorient it for the flux sign.
    let disk = Polygon::new(Polygon::regular(Vec2::ZERO, A, 128).unwrap().vertices().iter().rev().copied().collect()).unwrap();
    let obstacles = [disk];
    let scale = 32f64.sqrt();
    let dist = Scene { min: Vec2::splat(-2.0), max: Vec2::splat(2.0), obstacles: &obstacles, dirichlet: &psi, source: None, flux: Some(&flux), data_version: 1 };
    let full = Scene { min: Vec2::splat(-2.0), max: Vec2::splat(2.0), obstacles: &obstacles, dirichlet: &phi, source: None, flux: None, data_version: 0 };
    let sd = TiledSolver::solve(dist, config(4, 1.0 / 16.0, scale, 256)).unwrap();
    let sf = TiledSolver::solve(full, config(4, 1.0 / 16.0, scale, 256)).unwrap();
    check_nodes(&sd, &psi, 3e-3, "disturbance");
    let pts = [Vec2::new(-0.9, 0.3), Vec2::new(0.0, 0.8), Vec2::new(1.2, -0.6), Vec2::new(0.7, 0.7)];
    let gd = sd.gradient(&pts, 4_000, 1e-3, None).unwrap();
    let gf = sf.gradient(&pts, 4_000, 1e-3, None).unwrap();
    let mut ratio = Vec::new();
    for ((p, d), f) in pts.iter().zip(&gd).zip(&gf) {
        let err = u_inf + d.mean - vel(*p);
        eprintln!("ψ-velocity {p}: err ({:+.1e}, {:+.1e}) σ ({:.1e}, {:.1e}) | φ σ ({:.1e}, {:.1e})",
            err.x, err.y, d.std_error.x, d.std_error.y, f.std_error.x, f.std_error.y);
        assert!(err.x.abs() < 4.0 * d.std_error.x + 1e-2 && err.y.abs() < 4.0 * d.std_error.y + 1e-2, "at {p}");
        ratio.push(f.std_error.length() / d.std_error.length());
    }
    let mean_ratio = ratio.iter().sum::<f64>() / ratio.len() as f64;
    eprintln!("σ(φ-gradient) / σ(ψ-gradient): mean {mean_ratio:.2}");
    assert!(mean_ratio > 2.0, "disturbance formulation should cut velocity noise");
}
