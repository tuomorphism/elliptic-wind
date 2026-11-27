//! Deterministic layout and interpolation checks (no Monte Carlo).

use rand::{Rng, SeedableRng};
use rand_xoshiro::Xoshiro256PlusPlus;
use wods_geom::{Polygon, Vec2};
use wods_mc::ExitMap;
use wods_solver::{DomainExitMap, EdgeKind, Layout, LayoutConfig, NodeOwner, NodeRef};

fn cfg(n: usize, spacing: f64) -> LayoutConfig {
    LayoutConfig { nx: n, ny: n, node_spacing: spacing, wall_offset: 1e-6 }
}

#[test]
fn node_counts_without_obstacles() {
    let g = |_: Vec2| 0.0;
    let l = Layout::new(Vec2::ZERO, Vec2::ONE, &[], &g, &cfg(3, 0.1)).unwrap();
    // 12 interface edges × 3 interior nodes + 4 interior vertices.
    assert_eq!(l.nodes.len(), 40);
    assert_eq!(l.nodes.iter().filter(|n| matches!(n.owner, NodeOwner::Vertex(..))).count(), 4);
    let outer = l.edges.iter().filter(|e| matches!(e.kind, EdgeKind::Outer)).count();
    assert_eq!(outer, 12);
}

#[test]
fn rejects_bad_layouts() {
    let g = |_: Vec2| 0.0;
    let touching = Polygon::regular(Vec2::new(0.95, 0.5), 0.1, 16).unwrap();
    assert!(Layout::new(Vec2::ZERO, Vec2::ONE, &[touching], &g, &cfg(2, 0.1)).is_err());
    assert!(Layout::new(Vec2::ONE, Vec2::ZERO, &[], &g, &cfg(2, 0.1)).is_err());
    assert!(Layout::new(Vec2::ZERO, Vec2::ONE, &[], &g, &cfg(0, 0.1)).is_err());
}

#[test]
fn spans_split_at_obstacle_walls() {
    let g = |_: Vec2| 0.0;
    let disk = Polygon::regular(Vec2::ZERO, 0.5, 128).unwrap();
    let l = Layout::new(Vec2::splat(-2.0), Vec2::splat(2.0), &[disk], &g, &cfg(4, 0.1)).unwrap();
    // Centre vertex (0, 0) is inside the disk: no node.
    assert!(!l.nodes.iter().any(|n| n.owner == NodeOwner::Vertex(2, 2)));
    // Vertical edge x = 0, y ∈ [-1, 0]: one span ending just below the wall at y ≈ -0.5.
    let e = l.v_edge(2, 1);
    let EdgeKind::Interface(spans) = &l.edges[e].kind else { panic!("expected interface") };
    assert_eq!(spans.len(), 1);
    let (t_end, r_end) = *spans[0].nodes.last().unwrap();
    let y_end = l.edges[e].a.y + t_end * (l.edges[e].b.y - l.edges[e].a.y);
    assert!(y_end < -0.5 && y_end > -0.5 - 1e-3, "{y_end}");
    assert!(matches!(r_end, NodeRef::Unknown(_)));
    // No node lies inside the obstacle.
    assert!(l.nodes.iter().all(|n| !l.in_obstacle(n.pos)));
}

/// With nodal values taken from a linear function, interpolation is exact, so
/// every domain's exit map must reproduce the function on its whole boundary
/// (up to the constant hold within `wall_offset` of walls).
#[test]
fn exit_maps_reproduce_linear_functions() {
    let f = |p: Vec2| 0.7 + 2.0 * p.x - 1.3 * p.y;
    let disk = Polygon::regular(Vec2::new(0.1, -0.2), 0.6, 64).unwrap();
    let l = Layout::new(Vec2::splat(-2.0), Vec2::splat(2.0), &[disk], &f, &cfg(4, 0.15)).unwrap();
    let values: Vec<f64> = l.nodes.iter().map(|n| f(n.pos)).collect();
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(3);
    let mut domains = Vec::new();
    for j in 0..4 {
        for i in 0..4 {
            domains.push(l.tile_domain(i, j).unwrap());
        }
    }
    for id in 0..l.nodes.len() as u32 {
        domains.push(l.node_domain(id).unwrap());
    }
    let mut checked = 0;
    for d in &domains {
        let map = DomainExitMap { layout: &l, domain: d, dirichlet: &f };
        for (seg, &e) in d.edges.iter().enumerate() {
            let (a, b) = (l.edges[e].a, l.edges[e].b);
            for _ in 0..50 {
                let p = a + rng.random::<f64>() * (b - a);
                if l.in_obstacle(p) {
                    continue;
                }
                let c = map.map(seg, p);
                let u = c.constant + c.nodes.iter().map(|&(k, w)| w * values[d.unknowns[k as usize] as usize]).sum::<f64>();
                assert!((u - f(p)).abs() < 1e-5, "domain {:?} edge {e} at {p}: {u} vs {}", d.kind, f(p));
                checked += 1;
            }
        }
    }
    assert!(checked > 10_000);
}

/// Cubic stencils reproduce cubic polynomials exactly on obstacle-free layouts.
#[test]
fn exit_maps_reproduce_cubics() {
    let f = |p: Vec2| p.x * p.x * p.x - 3.0 * p.x * p.y * p.y + 0.5 * p.y * p.y - p.x;
    let l = Layout::new(Vec2::ZERO, Vec2::ONE, &[], &f, &cfg(3, 0.05)).unwrap();
    let values: Vec<f64> = l.nodes.iter().map(|n| f(n.pos)).collect();
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(5);
    for j in 0..3 {
        for i in 0..3 {
            let d = l.tile_domain(i, j).unwrap();
            let map = DomainExitMap { layout: &l, domain: &d, dirichlet: &f };
            for (seg, &e) in d.edges.iter().enumerate() {
                let (a, b) = (l.edges[e].a, l.edges[e].b);
                for _ in 0..200 {
                    let p = a + rng.random::<f64>() * (b - a);
                    let c = map.map(seg, p);
                    let u = c.constant + c.nodes.iter().map(|&(k, w)| w * values[d.unknowns[k as usize] as usize]).sum::<f64>();
                    assert!((u - f(p)).abs() < 1e-12, "{u} vs {}", f(p));
                }
            }
        }
    }
}
