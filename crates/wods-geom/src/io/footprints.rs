//! Footprints → solver obstacles.
//!
//! Real building data has shared walls: adjacent buildings touch, or leave
//! slivers a few centimetres wide, and blocks enclose courtyards. Neither can
//! go to the solver as-is: a sliver traps walks and puts interface nodes in
//! pockets, and an enclosed courtyard has no Dirichlet boundary, which makes
//! the interface system singular. [`prepare_obstacles`] therefore
//!
//! 1. shifts to local coordinates (`x − origin`, metres);
//! 2. applies a morphological closing with gap `g`: mitre-buffer every outer
//!    ring by `+g/2` (overlaps union), then buffer the union by `−g/2`. Gaps
//!    narrower than `g` close; straight walls and convex corners return to
//!    their original position;
//!    Mitre joins matter: round joins shave convex corners on the way back.
//! 3. keeps exterior rings only, filling holes (enclosed courtyards carry no
//!    potential flow in 2D);
//! 4. simplifies each ring (Ramer–Douglas–Peucker, tolerance `simplify`) and
//!    drops polygons smaller than `min_area`.
//!
//! Outer rings are recognised by orientation (clockwise in ESRI files);
//! input holes are discarded, which is the same as filling them. Overlapping
//! footprints (common in registry data) are unioned. With `merge_gap = 0` the
//! footprints are still unioned, just not closed.

use geo::algorithm::buffer::{BufferStyle, LineJoin};
use geo::{Area, Buffer, Simplify};

use super::shapefile::Footprint;
use crate::{GeomError, Polygon, Vec2};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PrepareConfig {
    /// Local origin subtracted from all coordinates; `None` = footprint bbox minimum.
    pub origin: Option<Vec2>,
    /// Gaps narrower than this (m) are closed. `0` disables merging.
    pub merge_gap: f64,
    /// Ring simplification tolerance (m). `0` disables.
    pub simplify: f64,
    /// Polygons with smaller area (m²) after preparation are dropped.
    pub min_area: f64,
}

impl Default for PrepareConfig {
    fn default() -> Self {
        Self { origin: None, merge_gap: 0.5, simplify: 0.05, min_area: 1.0 }
    }
}

#[derive(Clone, Debug)]
pub struct Prepared {
    /// Counter-clockwise obstacle polygons in local coordinates.
    pub obstacles: Vec<Polygon>,
    pub origin: Vec2,
    pub input_footprints: usize,
    pub input_holes: usize,
    pub holes_filled: usize,
    /// Pieces below `min_area` (typically zero-area buffer artefacts).
    pub dropped_small: usize,
    pub dropped_area: f64,
    /// Area of the union of the input footprints (overlaps counted once).
    pub input_area: f64,
}

fn ring_area(r: &[Vec2]) -> f64 {
    0.5 * (0..r.len()).map(|i| r[i].perp_dot(r[(i + 1) % r.len()])).sum::<f64>()
}

fn to_geo(ring: &[Vec2], origin: Vec2) -> geo::Polygon<f64> {
    // geo wants CCW exteriors; reverse clockwise rings.
    let mut pts: Vec<(f64, f64)> = ring.iter().map(|&p| ((p - origin).x, (p - origin).y)).collect();
    if ring_area(ring) < 0.0 {
        pts.reverse();
    }
    geo::Polygon::new(geo::LineString::from(pts), vec![])
}

pub fn prepare_obstacles(footprints: &[Footprint], cfg: &PrepareConfig) -> Result<Prepared, GeomError> {
    if !(cfg.merge_gap >= 0.0 && cfg.simplify >= 0.0 && cfg.min_area >= 0.0) {
        return Err(GeomError::InvalidParameter("merge_gap, simplify and min_area must be non-negative"));
    }
    let all: Vec<Vec2> = footprints.iter().flat_map(|f| f.rings.iter().flatten().copied()).collect();
    let Some(&first) = all.first() else {
        return Err(GeomError::EmptyBoundary);
    };
    let origin = cfg.origin.unwrap_or_else(|| all.iter().fold(first, |m, &p| m.min(p)));

    let mut input_holes = 0;
    let mut outers = Vec::new();
    for f in footprints {
        // Single-ring records are outer rings whatever their orientation;
        // in multi-ring records, ESRI holes are counter-clockwise.
        for ring in &f.rings {
            if ring.len() < 3 {
                continue;
            }
            if f.rings.len() > 1 && ring_area(ring) > 0.0 {
                input_holes += 1;
                continue;
            }
            outers.push(to_geo(ring, origin));
        }
    }
    let multi = geo::MultiPolygon::new(outers);
    let merged = if cfg.merge_gap > 0.0 {
        let style = |d: f64| BufferStyle::new(d).line_join(LineJoin::Miter(1.0));
        multi.buffer_with_style(style(0.5 * cfg.merge_gap)).buffer_with_style(style(-0.5 * cfg.merge_gap))
    } else {
        geo::unary_union(outers_ref(&multi))
    };

    let input_area = geo::unary_union(outers_ref(&multi)).unsigned_area();
    let mut obstacles = Vec::new();
    let (mut holes_filled, mut dropped_small, mut dropped_area) = (0, 0, 0.0);
    for poly in merged.0 {
        holes_filled += poly.interiors().len();
        let exterior = geo::Polygon::new(poly.exterior().clone(), vec![]);
        let exterior = if cfg.simplify > 0.0 { exterior.simplify(cfg.simplify) } else { exterior };
        if exterior.unsigned_area() < cfg.min_area.max(f64::MIN_POSITIVE) {
            dropped_small += 1;
            dropped_area += exterior.unsigned_area();
            continue;
        }
        let mut v: Vec<Vec2> = exterior.exterior().points().map(|p| Vec2::new(p.x(), p.y())).collect();
        if v.len() > 1 && v.first() == v.last() {
            v.pop();
        }
        v.dedup();
        if ring_area(&v) < 0.0 {
            v.reverse();
        }
        obstacles.push(Polygon::new(v)?);
    }
    Ok(Prepared {
        obstacles,
        origin,
        input_footprints: footprints.len(),
        input_holes,
        holes_filled,
        dropped_small,
        dropped_area,
        input_area,
    })
}

fn outers_ref(m: &geo::MultiPolygon<f64>) -> impl Iterator<Item = &geo::Polygon<f64>> {
    m.0.iter()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fp(record: usize, ring: &[(f64, f64)]) -> Footprint {
        // Clockwise, as in ESRI files.
        let mut r: Vec<Vec2> = ring.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
        if ring_area(&r) > 0.0 {
            r.reverse();
        }
        Footprint { record, rings: vec![r], attributes: vec![] }
    }

    fn rect(rec: usize, x0: f64, y0: f64, x1: f64, y1: f64) -> Footprint {
        fp(rec, &[(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
    }

    #[test]
    fn touching_and_near_buildings_merge_far_ones_do_not() {
        let input = vec![
            rect(0, 0.0, 0.0, 10.0, 10.0),
            rect(1, 10.0, 0.0, 20.0, 10.0),  // shared wall
            rect(2, 20.2, 0.0, 30.0, 10.0),  // 20 cm sliver
            rect(3, 40.0, 0.0, 50.0, 10.0),  // 10 m away
        ];
        let p = prepare_obstacles(&input, &PrepareConfig { origin: Some(Vec2::ZERO), ..Default::default() }).unwrap();
        assert_eq!(p.obstacles.len(), 2);
        let mut areas: Vec<f64> = p.obstacles.iter().map(|o| o.signed_area()).collect();
        areas.sort_by(f64::total_cmp);
        assert!((areas[0] - 100.0).abs() < 1e-6, "{areas:?}");
        assert!((areas[1] - (300.0 - 2.0)).abs() < 2.1, "{areas:?}"); // sliver filled, minus 0.2 m gap
        // Merged block keeps its outline: still a rectangle after simplification.
        assert!(p.obstacles.iter().all(|o| o.vertices().len() == 4), "{:?}", p.obstacles);
    }

    #[test]
    fn enclosed_courtyards_are_filled() {
        // Four buildings ringing a 10 × 10 courtyard.
        let input = vec![
            rect(0, 0.0, 0.0, 30.0, 10.0),
            rect(1, 0.0, 20.0, 30.0, 30.0),
            rect(2, 0.0, 10.0, 10.0, 20.0),
            rect(3, 20.0, 10.0, 30.0, 20.0),
        ];
        let p = prepare_obstacles(&input, &PrepareConfig { origin: Some(Vec2::ZERO), ..Default::default() }).unwrap();
        assert_eq!(p.obstacles.len(), 1);
        assert_eq!(p.holes_filled, 1);
        assert!((p.obstacles[0].signed_area() - 900.0).abs() < 1e-6);
    }

    #[test]
    fn origin_shift_and_ccw_output() {
        let input = vec![rect(0, 25_492_800.0, 6_671_400.0, 25_492_810.0, 6_671_405.0)];
        let p = prepare_obstacles(&input, &PrepareConfig::default()).unwrap();
        assert_eq!(p.origin, Vec2::new(25_492_800.0, 6_671_400.0));
        let o = &p.obstacles[0];
        assert!(o.signed_area() > 0.0);
        let (lo, hi) = o.bounds();
        assert!(lo.length() < 1e-6 && (hi - Vec2::new(10.0, 5.0)).length() < 1e-6, "{lo} {hi}");
    }
}
