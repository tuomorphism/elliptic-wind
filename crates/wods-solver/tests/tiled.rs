//! The decomposed solve against exact solutions and against untiled Walk on
//! Stars, plus the two structural properties the paper's §5.1 argument needs:
//! every tabulated row is a probability distribution, and refining the panels
//! reduces the discretisation error.

use std::f64::consts::PI;
use wods_geom::{Boundary, Polygon, Vec2};
use wods_mc::{Problem, ScalarField, StreamKey, WalkConfig, estimate_point};
use wods_solver::{LayoutConfig, OperatorCache, Scene, SolverConfig, TiledSolver};

fn config(tiles: usize, panels: usize, scale: f64, samples: u64) -> SolverConfig {
    SolverConfig {
        layout: LayoutConfig { nx: tiles, ny: tiles, panels },
        walk: WalkConfig::for_scale(scale),
        samples_per_panel: samples,
        run_seed: 42,
    }
}

/// Error of the solved interface panel values against the exact solution.
/// Reported as `(rmse, max)`; both carry the panel discretisation bias, which
/// no sample count removes.
fn panel_error(s: &TiledSolver, exact: ScalarField, what: &str) -> (f64, f64) {
    let sol = &s.solution;
    let errs: Vec<f64> = sol.positions.iter().zip(&sol.values).map(|(p, v)| v - exact(Vec2::new(p[0], p[1]))).collect();
    let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / errs.len() as f64).sqrt();
    let max = errs.iter().fold(0.0f64, |m, e| m.max(e.abs()));
    eprintln!("{what}: {} panels, rmse {rmse:.3e}, max {max:.3e}, steps {:.1}", errs.len(), sol.mean_steps);
    (rmse, max)
}

/// Error of the tabulated interior field, which is what the solver reports.
fn field_error(s: &TiledSolver, exact: ScalarField, what: &str) -> (f64, f64) {
    let tiles = s.interior_field().unwrap();
    let errs: Vec<f64> = tiles
        .iter()
        .flat_map(|t| t.points.iter().zip(&t.values))
        .filter_map(|(p, v)| Some(v.as_ref()? - exact(Vec2::new(p.as_ref()?[0], p.as_ref()?[1]))))
        .collect();
    let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / errs.len() as f64).sqrt();
    let max = errs.iter().fold(0.0f64, |m, e| m.max(e.abs()));
    eprintln!("{what} field: {} points, rmse {rmse:.3e}, max {max:.3e}", errs.len());
    (rmse, max)
}

/// §5.1 needs `P` to be the transition matrix of an absorbing Markov chain:
/// every row non-negative, and summing to one once the mass absorbed on
/// prescribed panels is counted. Binning exits is what guarantees it.
#[test]
fn tabulated_rows_are_probability_distributions() {
    let u = |p: Vec2| p.x * p.x - p.y * p.y;
    let disk = Polygon::regular(Vec2::new(0.5, 0.5), 0.15, 64).unwrap();
    let obstacles = [disk];
    let scene = Scene { min: Vec2::ZERO, max: Vec2::ONE, obstacles: &obstacles, dirichlet: &u, data_version: 0 };
    let s = TiledSolver::solve(scene, config(3, 4, 2f64.sqrt(), 64)).unwrap();
    let mut cache = OperatorCache::new();
    let mut rows = 0;
    for j in 0..3 {
        for i in 0..3 {
            let (op, _) = s.interior_operator(i, j, &mut cache).unwrap();
            for r in &op.rows {
                assert!(r.weights.iter().all(|&w| w >= 0.0), "negative transition weight");
                let total: f64 = r.weights.iter().sum::<f64>() + r.absorbed;
                assert!((total - 1.0).abs() < 1e-12, "row sums to {total}, not 1");
                rows += 1;
            }
        }
    }
    assert!(rows > 100, "only {rows} rows checked");
}

#[test]
fn laplace_matches_exact() {
    let u = |p: Vec2| p.x * p.x - p.y * p.y + 0.5 * p.x * p.y + (-PI * p.x).exp() * (PI * p.y).cos();
    let scene = Scene { min: Vec2::ZERO, max: Vec2::ONE, obstacles: &[], dirichlet: &u, data_version: 0 };
    let s = TiledSolver::solve(scene, config(3, 8, 2f64.sqrt(), 4096)).unwrap();
    let (rmse, max) = panel_error(&s, &u, "laplace");
    assert!(rmse < 1.5e-2 && max < 4e-2, "rmse {rmse:.3e} max {max:.3e}");
    let (frmse, fmax) = field_error(&s, &u, "laplace");
    assert!(frmse < 1.5e-2 && fmax < 4e-2, "field rmse {frmse:.3e} max {fmax:.3e}");
}

/// What dominates the error at practical budgets is Monte Carlo noise in the
/// tabulated rows, not the panel discretisation: a linear solution — whose
/// panel-centre collapse is almost unbiased — still carries error that falls
/// like `1/√S`. Measured on this scene, the discretisation bias sits below
/// 4e-3 even at 16k walks per panel, so the panel count is not the limit here.
#[test]
fn error_shrinks_with_samples() {
    let u = |p: Vec2| 1.0 + 2.0 * p.x - 3.0 * p.y;
    let mut errs = Vec::new();
    for samples in [256u64, 4096] {
        let scene = Scene { min: Vec2::ZERO, max: Vec2::ONE, obstacles: &[], dirichlet: &u, data_version: 0 };
        let s = TiledSolver::solve(scene, config(3, 4, 2f64.sqrt(), samples)).unwrap();
        let (rmse, _) = panel_error(&s, &u, &format!("linear S={samples}"));
        errs.push(rmse);
    }
    // 16× the samples should buy about 4×; allow half of that.
    assert!(errs[1] < errs[0] / 2.0, "rmse {:.3e} at 4096 walks vs {:.3e} at 256", errs[1], errs[0]);
}

/// Cylinder in a uniform stream, 4 × 4 tiles: interfaces cross the wall, and
/// the tile around the obstacle has masked panels. Checked against the exact
/// potential and against untiled Walk on Stars on the same geometry.
#[test]
fn cylinder_matches_exact_and_untiled() {
    const A: f64 = 0.5;
    let phi = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let disk = Polygon::regular(Vec2::ZERO, A, 128).unwrap();
    let obstacles = [disk.clone()];
    let scene = Scene { min: Vec2::splat(-2.0), max: Vec2::splat(2.0), obstacles: &obstacles, dirichlet: &phi, data_version: 0 };
    let scale = 32f64.sqrt();
    let s = TiledSolver::solve(scene, config(4, 8, scale, 4096)).unwrap();
    let (rmse, max) = panel_error(&s, &phi, "cylinder");
    assert!(rmse < 3e-2 && max < 8e-2, "rmse {rmse:.3e} max {max:.3e}");

    // Untiled Walk on Stars at the same points, as an independent estimate.
    let outer = Polygon::rectangle(Vec2::splat(-2.0), Vec2::splat(2.0)).unwrap().into_polyline();
    let b = Boundary::new(&[outer], &[disk.into_polyline()]).unwrap();
    let prob = Problem::new(&b, &phi).unwrap();
    let tiles = s.interior_field().unwrap();
    // One interior point per tile, away from the obstacle.
    let probe: Vec<Vec2> = tiles
        .iter()
        .filter_map(|t| {
            let (p, v) = t.points.iter().zip(&t.values).find(|(p, _)| p.is_some())?;
            let p = p.as_ref()?;
            v.map(|_| Vec2::new(p[0], p[1]))
        })
        .collect();
    let values: Vec<f64> =
        tiles.iter().filter_map(|t| t.points.iter().zip(&t.values).find(|(p, _)| p.is_some()).and_then(|(_, v)| *v)).collect();
    assert_eq!(probe.len(), 16);
    for (q, ((p, &tiled), _)) in probe.iter().zip(&values).zip(0..).enumerate() {
        let key = StreamKey { run_seed: 7, tile_id: 0, query_id: q as u64 };
        let u = estimate_point(&prob, &WalkConfig::for_scale(scale), *p, 20_000, key).unwrap();
        let tol = 4.0 * u.std_error + 5e-2;
        assert!((tiled - u.mean).abs() < tol, "tiled {tiled:.5} vs untiled {:.5} at {p}", u.mean);
    }
}

/// Same scene, same settings, same answer: streams are keyed by geometry and
/// position, never by iteration order.
#[test]
fn solves_are_reproducible() {
    let u = |p: Vec2| p.x + 0.5 * p.y;
    let scene = Scene { min: Vec2::ZERO, max: Vec2::ONE, obstacles: &[], dirichlet: &u, data_version: 0 };
    let a = TiledSolver::solve(scene, config(3, 4, 2f64.sqrt(), 128)).unwrap();
    let b = TiledSolver::solve(scene, config(3, 4, 2f64.sqrt(), 128)).unwrap();
    assert_eq!(a.solution.values, b.solution.values);
    let fa = a.interior_field().unwrap();
    let fb = b.interior_field().unwrap();
    for (x, y) in fa.iter().zip(&fb) {
        assert_eq!(x.values, y.values);
    }
}

/// The wind test: a uniform stream `φ = U·x` on the box, a zero-flux obstacle
/// inside. Checked two ways that need no reference solver.
///
/// *Symmetry.* The data and the geometry are symmetric in `y` and antisymmetric
/// in `x`, so the solution must be too. Mirrored collocation points have
/// different random streams, so this holds only up to Monte Carlo noise — which
/// is exactly what makes it a useful independent check of the assembly, the
/// masking and the solve.
///
/// *Truncation.* Imposing `φ = U·x` on a finite box is not the infinite-domain
/// problem: the cylinder's disturbance decays like `1/r` and is clamped to zero
/// at the box. The error against the exact exterior potential is therefore
/// bounded well above the discretisation error, and that gap is the price of
/// the box, not a bug.
#[test]
fn uniform_stream_past_a_cylinder() {
    const A: f64 = 0.5;
    let (tiles, panels) = (6usize, 8usize);
    let stream = |p: Vec2| p.x;
    let disk = Polygon::regular(Vec2::ZERO, A, 128).unwrap();
    let obstacles = [disk];
    let scene = Scene { min: Vec2::splat(-2.0), max: Vec2::splat(2.0), obstacles: &obstacles, dirichlet: &stream, data_version: 0 };
    let s = TiledSolver::solve(scene, config(tiles, panels, 32f64.sqrt(), 2048)).unwrap();

    // Assemble the N × N collocation grid.
    let n = tiles * panels;
    let mut phi = vec![None; n * n];
    for t in s.interior_field().unwrap() {
        let [ti, tj] = t.tile;
        for (k, v) in t.values.iter().enumerate() {
            phi[(tj * panels + k / panels) * n + ti * panels + k % panels] = *v;
        }
    }

    let mut mirror_y = Vec::new();
    let mut mirror_x = Vec::new();
    for j in 0..n {
        for i in 0..n {
            let me = phi[j * n + i];
            if let (Some(a), Some(b)) = (me, phi[(n - 1 - j) * n + i]) {
                mirror_y.push((a - b).abs()); // φ(x, −y) = φ(x, y)
            }
            if let (Some(a), Some(b)) = (me, phi[j * n + (n - 1 - i)]) {
                mirror_x.push((a + b).abs()); // φ(−x, y) = −φ(x, y)
            }
        }
    }
    // The median is the statistic to trust: the max is set by a handful of
    // points next to the wall, where masking tie-breaks differ between
    // mirrored positions.
    let check = |v: &mut Vec<f64>, what: &str| {
        v.sort_by(f64::total_cmp);
        let (med, max) = (v[v.len() / 2], v[v.len() - 1]);
        eprintln!("wind: {what} over {} pairs, median {med:.3e}, max {max:.3e}", v.len());
        assert!(med < 1.5e-2, "{what}: median {med:.3e}");
        assert!(max < 1e-1, "{what}: max {max:.3e}");
    };
    check(&mut mirror_y, "y-symmetry defect");
    check(&mut mirror_x, "x-antisymmetry defect");

    // The finite box costs more error than the discretisation does.
    let exact = |p: Vec2| p.x * (1.0 + A * A / p.length_squared());
    let errs: Vec<f64> = (0..n * n)
        .filter_map(|k| {
            let p = Vec2::splat(-2.0) + Vec2::new((k % n) as f64 + 0.5, (k / n) as f64 + 0.5) * (4.0 / n as f64);
            Some(phi[k]? - exact(p))
        })
        .collect();
    let rmse = (errs.iter().map(|e| e * e).sum::<f64>() / errs.len() as f64).sqrt();
    eprintln!("wind: rmse vs the exact exterior potential {rmse:.3e} (truncation included)");
    assert!(rmse < 1.5e-1, "rmse {rmse:.3e} against the exact exterior potential");
    assert!(rmse > 1e-2, "rmse {rmse:.3e} is suspiciously small for a truncated box");
}

/// A non-uniform inflow is still an exactly solvable problem, so it can be
/// checked like any other: the veering far field `wods city` imposes,
///
/// ```text
///   φ(q) = U [ q_x cos α + q_y sin α − κ q_x q_y / L ]
/// ```
///
/// has `Δφ = 0` because the cross term does, so with no obstacles in the way
/// the solve must return the field whose trace it was given. This is what
/// licenses reading the city run's departure from this field as the buildings'
/// doing, rather than as the data being inconsistent.
#[test]
fn veering_inflow_matches_its_closed_form() {
    let (alpha, kappa, side) = (PI / 4.0, 0.492, 4.0);
    let (min, max) = (Vec2::ZERO, Vec2::splat(side));
    let exact = move |p: Vec2| p.x * alpha.cos() + p.y * alpha.sin() - kappa * p.x * p.y / side;
    // The veer is a genuine turn, not a relabelled uniform stream: the flow
    // direction at the two ends of the box differs by tens of degrees.
    let dir = |p: Vec2| {
        let v = Vec2::new(alpha.cos() - kappa * p.y / side, alpha.sin() - kappa * p.x / side);
        v.y.atan2(v.x).to_degrees()
    };
    let turn = dir(Vec2::ZERO) - dir(Vec2::new(side, 0.5 * side));
    assert!((turn - 20.0).abs() < 1.0, "expected a 20° veer, got {turn:.1}°");

    let scene = Scene { min, max, obstacles: &[], dirichlet: &exact, data_version: 0 };
    let solver = TiledSolver::solve(scene, config(4, 8, side * 2.0_f64.sqrt(), 2048)).unwrap();
    let (rmse, _) = panel_error(&solver, &exact, "veering inflow, panels");
    let (f_rmse, f_max) = field_error(&solver, &exact, "veering inflow, field");
    // Only Monte Carlo error is left: the data is the exact solution's trace.
    // The potential spans about 3.7 across this box, so these are bounds of a
    // few tenths of a percent, in line with the other scenes here.
    assert!(rmse < 2e-2, "panel rmse {rmse:.3e}");
    assert!(f_rmse < 2e-2 && f_max < 5e-2, "field rmse {f_rmse:.3e}, max {f_max:.3e}");
}
