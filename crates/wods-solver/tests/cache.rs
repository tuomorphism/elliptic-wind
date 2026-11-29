//! SPEC §5.3: incremental edits recompute only the affected local operators,
//! and the result is bit-identical to a full rebuild.

use std::collections::HashSet;

use wods_geom::{Polygon, Vec2};
use wods_mc::WalkConfig;
use wods_solver::{DomainKind, LayoutConfig, OperatorCache, Scene, SolverConfig, TiledSolver};

const MIN: Vec2 = Vec2::new(0.0, 0.0);
const MAX: Vec2 = Vec2::new(8.0, 8.0);

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
    Polygon::rectangle(Vec2::new(x0, y0), Vec2::new(x1, y1)).unwrap()
}

/// Five footprints on 4 × 4 tiles of 2 m: one inside a tile, others crossing
/// interfaces and one straddling a grid corner.
fn blocks() -> Vec<Polygon> {
    vec![
        rect(1.2, 1.0, 2.6, 1.8),
        rect(4.5, 4.5, 5.5, 5.2),
        rect(5.4, 1.3, 6.6, 2.6),
        rect(1.0, 5.0, 1.8, 6.8),
        rect(3.0, 6.6, 3.6, 7.4),
    ]
}

fn config() -> SolverConfig {
    let scale = (MAX - MIN).length();
    SolverConfig {
        layout: LayoutConfig { nx: 4, ny: 4, panels: 8 },
        walk: WalkConfig::for_scale(scale),
        samples_per_panel: 64,
        run_seed: 11,
    }
}

fn scene<'a>(obstacles: &'a [Polygon], g: &'a (dyn Fn(Vec2) -> f64 + Sync), version: u64) -> Scene<'a> {
    Scene { min: MIN, max: MAX, obstacles, dirichlet: g, data_version: version }
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

fn assert_same(a: &TiledSolver, b: &TiledSolver) {
    assert_eq!(a.layout.unknown_count(), b.layout.unknown_count());
    assert_eq!(bits(&a.solution.values), bits(&b.solution.values), "values differ from full rebuild");
}

/// Domains whose tile block (closed) touches any of the given boxes.
fn expected_recompute(s: &TiledSolver, boxes: &[(Vec2, Vec2)]) -> HashSet<DomainKind> {
    let l = &s.layout;
    (0..l.unknown_count() as u32)
        .map(|id| DomainKind::CoEdge(l.unknown_edge(id)))
        .filter(|&k| {
            let [i0, i1, j0, j1] = l.block_of(k);
            let (lo, hi) = (l.vertex(i0, j0), l.vertex(i1, j1));
            boxes.iter().any(|(blo, bhi)| blo.x <= hi.x && blo.y <= hi.y && bhi.x >= lo.x && bhi.y >= lo.y)
        })
        .collect()
}

fn edit_and_check(before: &[Polygon], after: &[Polygon], changed: &[&Polygon]) {
    let g = |p: Vec2| p.x;
    let mut cache = OperatorCache::new();
    let first = TiledSolver::solve_cached(scene(before, &g, 0), config(), &mut cache).unwrap();
    assert_eq!(first.report.reused, 0);

    let edited = TiledSolver::solve_cached(scene(after, &g, 0), config(), &mut cache).unwrap();
    let rebuilt = TiledSolver::solve(scene(after, &g, 0), config()).unwrap();
    assert_same(&edited, &rebuilt);

    let boxes: Vec<_> = changed.iter().map(|p| p.bounds()).collect();
    let expected = expected_recompute(&edited, &boxes);
    let computed: HashSet<_> = edited.report.computed.iter().copied().collect();
    assert_eq!(computed, expected, "recomputed domains differ from those the edit touches");
    assert!(!computed.is_empty() && edited.report.reused > 0);
    eprintln!(
        "{} of {} domains recomputed ({} of {} rows)",
        edited.report.computed.len(),
        edited.report.domains,
        edited.report.rows_computed,
        edited.report.rows_computed + edited.report.rows_reused
    );
}

#[test]
fn identical_resolve_reuses_everything() {
    let g = |p: Vec2| p.x;
    let b = blocks();
    let mut cache = OperatorCache::new();
    let a = TiledSolver::solve_cached(scene(&b, &g, 0), config(), &mut cache).unwrap();
    let again = TiledSolver::solve_cached(scene(&b, &g, 0), config(), &mut cache).unwrap();
    assert!(again.report.computed.is_empty());
    assert_eq!(again.report.reused, a.report.domains);
    assert_same(&a, &again);
}

#[test]
fn moving_a_building_within_its_tile() {
    let before = blocks();
    let mut after = blocks();
    after[1] = rect(4.7, 4.4, 5.7, 5.1);
    edit_and_check(&before, &after, &[&before[1], &after[1]]);
}

/// Moving across an interface changes which panels of that edge are masked and
/// renumbers unknowns globally; untouched domains must still be reused bit for
/// bit, because streams are keyed by position, not by unknown id.
#[test]
fn moving_a_building_across_an_interface() {
    let before = blocks();
    let mut after = blocks();
    after[1] = rect(5.6, 4.5, 6.6, 5.2);
    edit_and_check(&before, &after, &[&before[1], &after[1]]);
}

#[test]
fn adding_and_removing_buildings() {
    let before = blocks();
    let mut added = blocks();
    added.push(rect(6.6, 6.4, 7.4, 7.2));
    edit_and_check(&before, &added, &[&added[5]]);
    let mut removed = blocks();
    let gone = removed.remove(4);
    edit_and_check(&before, &removed, &[&gone]);
}

#[test]
fn obstacle_order_does_not_matter() {
    let g = |p: Vec2| p.x;
    let b = blocks();
    let mut rev = blocks();
    rev.reverse();
    let mut cache = OperatorCache::new();
    let a = TiledSolver::solve_cached(scene(&b, &g, 0), config(), &mut cache).unwrap();
    let r = TiledSolver::solve_cached(scene(&rev, &g, 0), config(), &mut cache).unwrap();
    assert!(r.report.computed.is_empty());
    assert_same(&a, &r);
}

#[test]
fn new_boundary_data_invalidates_everything() {
    let g = |p: Vec2| p.x;
    let h = |p: Vec2| 2.0 * p.x;
    let b = blocks();
    let mut cache = OperatorCache::new();
    TiledSolver::solve_cached(scene(&b, &g, 0), config(), &mut cache).unwrap();
    let s = TiledSolver::solve_cached(scene(&b, &h, 1), config(), &mut cache).unwrap();
    assert_eq!(s.report.reused, 0);
    assert_eq!(cache.len(), 2 * s.report.domains);
    cache.prune_to_last_solve();
    assert_eq!(cache.len(), s.report.domains);
}

/// The tabulated interior field does not depend on how the tiles were visited
/// or on what the cache happened to hold.
#[test]
fn interior_field_is_independent_of_the_cache() {
    let g = |p: Vec2| p.x;
    let b = blocks();
    let fresh = TiledSolver::solve(scene(&b, &g, 0), config()).unwrap();
    let mut cache = OperatorCache::new();
    TiledSolver::solve_cached(scene(&b, &g, 0), config(), &mut cache).unwrap();
    let warm = TiledSolver::solve_cached(scene(&b, &g, 0), config(), &mut cache).unwrap();
    assert!(warm.report.computed.is_empty());
    let a = fresh.interior_field().unwrap();
    let c = warm.interior_field().unwrap();
    assert_eq!(a.len(), c.len());
    for (x, y) in a.iter().zip(&c) {
        assert_eq!(x.tile, y.tile);
        assert_eq!(
            x.values.iter().map(|v| v.map(f64::to_bits)).collect::<Vec<_>>(),
            y.values.iter().map(|v| v.map(f64::to_bits)).collect::<Vec<_>>(),
            "tile {:?} field differs",
            x.tile
        );
    }
}
