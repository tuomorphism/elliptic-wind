//! Deterministic layout and panel checks (no Monte Carlo).

use rand::{Rng, SeedableRng};
use rand_xoshiro::Xoshiro256PlusPlus;
use wods_geom::{Polygon, Vec2};
use wods_mc::{ExitContribution, ExitMap};
use wods_solver::{DomainExitMap, EdgeKind, Layout, LayoutConfig, PanelKind};

fn cfg(n: usize, b: usize) -> LayoutConfig {
    LayoutConfig { nx: n, ny: n, panels: b }
}

#[test]
fn panel_counts_without_obstacles() {
    let g = |_: Vec2| 0.0;
    let l = Layout::new(Vec2::ZERO, Vec2::ONE, &[], &g, &cfg(3, 4), 1e-6).unwrap();
    // 3×4 horizontal + 4×3 vertical = 24 edges, 12 of them on the box.
    assert_eq!(l.edges.len(), 24);
    assert_eq!(l.edges.iter().filter(|e| e.kind == EdgeKind::Outer).count(), 12);
    assert_eq!(l.panel.len(), 24 * 4);
    // Every interface panel is an unknown; every box panel is prescribed.
    assert_eq!(l.unknown_count(), 12 * 4);
    assert_eq!(l.panel.iter().filter(|p| matches!(p.kind, PanelKind::Known(_))).count(), 12 * 4);
    // B × B interior collocation points per tile.
    assert_eq!(l.interior_points(1, 1).len(), 16);
    assert!(l.interior_points(1, 1).iter().all(Option::is_some));
    // Panel centres are the midpoints, in order along the edge.
    let e = l.v_edge(1, 1);
    let centres: Vec<f64> = l.edge_panels(e).map(|p| l.panel[p].centre.y).collect();
    assert!(centres.windows(2).all(|w| w[0] < w[1]));
}

#[test]
fn rejects_bad_layouts() {
    let g = |_: Vec2| 0.0;
    let touching = Polygon::regular(Vec2::new(0.95, 0.5), 0.1, 16).unwrap();
    assert!(Layout::new(Vec2::ZERO, Vec2::ONE, &[touching], &g, &cfg(2, 4), 1e-6).is_err());
    assert!(Layout::new(Vec2::ONE, Vec2::ZERO, &[], &g, &cfg(2, 4), 1e-6).is_err());
    assert!(Layout::new(Vec2::ZERO, Vec2::ONE, &[], &g, &cfg(0, 4), 1e-6).is_err());
    assert!(Layout::new(Vec2::ZERO, Vec2::ONE, &[], &g, &cfg(2, 0), 1e-6).is_err());
    assert!(Layout::new(Vec2::ZERO, Vec2::ONE, &[], &g, &cfg(2, 4), 0.0).is_err());
}

/// Masking (paper §6.2): a collocation point inside an obstacle, or within `ε`
/// of a wall, carries no unknown and starts no walk.
#[test]
fn collocation_points_in_obstacles_are_masked() {
    let g = |_: Vec2| 0.0;
    let eps = 1e-3;
    let disk = Polygon::regular(Vec2::ZERO, 0.5, 128).unwrap();
    let l = Layout::new(Vec2::splat(-2.0), Vec2::splat(2.0), &[disk], &g, &cfg(4, 8), eps).unwrap();

    let masked = l.panel.iter().filter(|p| p.kind == PanelKind::Invalid).count();
    assert!(masked > 0, "the disk crosses interfaces, so some panels must be masked");
    // Nothing valid sits inside the obstacle or inside the ε-shell around it.
    for p in &l.panel {
        if p.kind != PanelKind::Invalid {
            assert!(!l.in_obstacle(p.centre), "valid panel inside the obstacle at {}", p.centre);
            assert!(l.wall_distance(p.centre) >= eps, "valid panel {} within ε of a wall", p.centre);
        }
    }
    // The vertical interface x = 0 runs through the disk: its middle panels go.
    let e = l.v_edge(2, 1);
    assert!(l.edge_panels(e).any(|p| l.panel[p].kind == PanelKind::Invalid));
    // Interior points inside the disk are masked too.
    let pts = l.interior_points(2, 2);
    assert!(pts.iter().any(Option::is_none));
    assert!(pts.iter().flatten().all(|&p| !l.in_obstacle(p)));
}

/// The exit map is piecewise constant: a hit anywhere in a panel reports that
/// panel, and a hit on a masked panel is remapped to the nearest valid one.
#[test]
fn exit_map_bins_to_the_containing_panel() {
    let f = |p: Vec2| 0.7 + 2.0 * p.x - 1.3 * p.y;
    let disk = Polygon::regular(Vec2::new(0.1, -0.2), 0.6, 64).unwrap();
    let l = Layout::new(Vec2::splat(-2.0), Vec2::splat(2.0), &[disk], &f, &cfg(4, 8), 1e-3).unwrap();
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(3);

    let mut domains: Vec<_> = (0..4).flat_map(|j| (0..4).map(move |i| (i, j))).map(|(i, j)| l.tile_domain(i, j).unwrap()).collect();
    for e in 0..l.edges.len() {
        if l.edges[e].kind == EdgeKind::Interface {
            domains.push(l.co_edge_domain(e).unwrap());
        }
    }

    let mut checked = 0;
    for d in &domains {
        let map = DomainExitMap { layout: &l, domain: d };
        for (seg, &e) in d.edges.iter().enumerate() {
            let (a, b) = (l.edges[e].a, l.edges[e].b);
            for _ in 0..50 {
                let t = rng.random::<f64>();
                let p = a + t * (b - a);
                let panel = &l.panel[l.panel_at(e, t)];
                match map.map(seg, p) {
                    ExitContribution::Known(v) => match panel.kind {
                        // Hit a prescribed panel: its centre value, not `f(p)`.
                        PanelKind::Known(w) => assert_eq!(v, w),
                        // Remapped off a masked panel onto a prescribed one.
                        PanelKind::Invalid => {
                            assert!(l.panel.iter().any(|q| q.kind == PanelKind::Known(v)))
                        }
                        PanelKind::Unknown(_) => panic!("unknown panel reported a known value"),
                    },
                    ExitContribution::Unknown(local) => {
                        let global = d.unknowns[local as usize];
                        match panel.kind {
                            PanelKind::Unknown(id) => {
                                assert_eq!(id, global, "wrong panel for t = {t}")
                            }
                            // Remapped: the chosen panel must be the nearest valid one.
                            PanelKind::Invalid => {
                                let got = l.unknown_position(global);
                                let best = l
                                    .panel
                                    .iter()
                                    .filter(|q| q.kind != PanelKind::Invalid && d.edges.contains(&q.edge))
                                    .map(|q| (q.centre - p).length())
                                    .fold(f64::INFINITY, f64::min);
                                assert!((got - p).length() <= best + 1e-12);
                            }
                            PanelKind::Known(_) => panic!("prescribed panel reported an unknown"),
                        }
                    }
                }
                checked += 1;
            }
        }
    }
    assert!(checked > 10_000, "only {checked} exits checked");
}

/// Every unknown panel is served by exactly one co-edge domain, and lies in
/// that domain's interior rather than on its outline (paper §5.2).
#[test]
fn unknown_panels_are_interior_to_their_co_edge_domain() {
    let g = |p: Vec2| p.x;
    let l = Layout::new(Vec2::ZERO, Vec2::ONE, &[], &g, &cfg(4, 4), 1e-6).unwrap();
    for id in 0..l.unknown_count() as u32 {
        let e = l.unknown_edge(id);
        let d = l.co_edge_domain(e).unwrap();
        assert!(!d.edges.contains(&e), "the shared edge must not be part of its own outline");
        // The panel's own unknown is therefore not one of the outline unknowns.
        assert!(d.local_of(id).is_none());
        let p = l.unknown_position(id);
        let (lo, hi) = (l.vertex(d.tiles[0], d.tiles[2]), l.vertex(d.tiles[1], d.tiles[3]));
        assert!(p.x > lo.x && p.x < hi.x && p.y > lo.y && p.y < hi.y, "{p} not strictly inside {lo}..{hi}");
    }
}
