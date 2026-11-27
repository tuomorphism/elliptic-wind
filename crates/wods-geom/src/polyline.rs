use crate::{cross, GeomError, Segment, Vec2};

/// Open or closed chain of vertices with no zero-length edges.
/// A closed polyline has an implicit edge `v[n-1] → v[0]`.
#[derive(Clone, Debug, PartialEq)]
pub struct Polyline {
    vertices: Vec<Vec2>,
    closed: bool,
}

impl Polyline {
    pub fn new(vertices: Vec<Vec2>, closed: bool) -> Result<Self, GeomError> {
        let min = if closed { 3 } else { 2 };
        if vertices.len() < min {
            return Err(GeomError::TooFewVertices { got: vertices.len(), min });
        }
        if let Some(index) = vertices.iter().position(|v| !v.is_finite()) {
            return Err(GeomError::NonFinite { index });
        }
        let pl = Self { vertices, closed };
        let n = pl.vertices.len();
        for i in 0..pl.edge_count() {
            if pl.vertices[i] == pl.vertices[(i + 1) % n] {
                return Err(GeomError::DegenerateEdge { index: i });
            }
        }
        Ok(pl)
    }

    pub fn vertices(&self) -> &[Vec2] {
        &self.vertices
    }

    pub fn is_closed(&self) -> bool {
        self.closed
    }

    pub fn edge_count(&self) -> usize {
        if self.closed { self.vertices.len() } else { self.vertices.len() - 1 }
    }

    pub fn segments(&self) -> impl Iterator<Item = Segment> + '_ {
        let n = self.vertices.len();
        (0..self.edge_count()).map(move |i| Segment { a: self.vertices[i], b: self.vertices[(i + 1) % n] })
    }
}

/// Simple closed polygon (simplicity is assumed, not checked).
/// Orientation is preserved as given; see [`Polygon::signed_area`].
#[derive(Clone, Debug, PartialEq)]
pub struct Polygon(Polyline);

impl Polygon {
    pub fn new(vertices: Vec<Vec2>) -> Result<Self, GeomError> {
        let p = Self(Polyline::new(vertices, true)?);
        let a = p.signed_area();
        let (lo, hi) = p.bounds();
        let extent = (hi - lo).max_element();
        if a.abs() <= 1e-14 * extent * extent {
            return Err(GeomError::ZeroArea);
        }
        Ok(p)
    }

    /// Regular `n`-gon inscribed in the circle, counter-clockwise, vertex 0 at angle 0.
    pub fn regular(center: Vec2, radius: f64, n: usize) -> Result<Self, GeomError> {
        if !(radius > 0.0 && radius.is_finite()) {
            return Err(GeomError::InvalidParameter("radius must be positive and finite"));
        }
        let verts = (0..n)
            .map(|i| {
                let th = std::f64::consts::TAU * i as f64 / n as f64;
                center + radius * Vec2::new(th.cos(), th.sin())
            })
            .collect();
        Self::new(verts)
    }

    /// Axis-aligned rectangle, counter-clockwise from `min`.
    pub fn rectangle(min: Vec2, max: Vec2) -> Result<Self, GeomError> {
        Self::new(vec![min, Vec2::new(max.x, min.y), max, Vec2::new(min.x, max.y)])
    }

    pub fn as_polyline(&self) -> &Polyline {
        &self.0
    }

    pub fn into_polyline(self) -> Polyline {
        self.0
    }

    pub fn vertices(&self) -> &[Vec2] {
        self.0.vertices()
    }

    pub fn segments(&self) -> impl Iterator<Item = Segment> + '_ {
        self.0.segments()
    }

    /// Shoelace area; positive for counter-clockwise vertex order.
    pub fn signed_area(&self) -> f64 {
        0.5 * self.segments().map(|s| cross(s.a, s.b)).sum::<f64>()
    }

    /// Even–odd point-in-polygon test. Points exactly on an edge are unspecified.
    pub fn contains(&self, x: Vec2) -> bool {
        let mut inside = false;
        for s in self.segments() {
            if (s.a.y > x.y) != (s.b.y > x.y) {
                let xi = s.a.x + (x.y - s.a.y) * (s.b.x - s.a.x) / (s.b.y - s.a.y);
                if x.x < xi {
                    inside = !inside;
                }
            }
        }
        inside
    }

    pub fn bounds(&self) -> (Vec2, Vec2) {
        let v = self.vertices();
        v.iter().fold((v[0], v[0]), |(lo, hi), &p| (lo.min(p), hi.max(p)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn validation() {
        assert!(Polyline::new(vec![Vec2::ZERO], false).is_err());
        assert!(Polyline::new(vec![Vec2::ZERO, Vec2::X], true).is_err());
        assert!(Polyline::new(vec![Vec2::ZERO, Vec2::ZERO, Vec2::X], false).is_err());
        assert!(Polygon::new(vec![Vec2::ZERO, Vec2::X, 2.0 * Vec2::X]).is_err()); // collinear
        assert!(Polyline::new(vec![Vec2::ZERO, Vec2::X, Vec2::ZERO], true).is_err()); // closing edge 0 -> 0 is degenerate
    }

    #[test]
    fn edges_open_and_closed() {
        let v = vec![Vec2::ZERO, Vec2::X, Vec2::ONE];
        assert_eq!(Polyline::new(v.clone(), false).unwrap().segments().count(), 2);
        assert_eq!(Polyline::new(v, true).unwrap().segments().count(), 3);
    }

    #[test]
    fn rectangle_area_and_contains() {
        let r = Polygon::rectangle(Vec2::ZERO, Vec2::new(2.0, 1.0)).unwrap();
        assert!((r.signed_area() - 2.0).abs() < 1e-15);
        assert!(r.contains(Vec2::new(1.0, 0.5)));
        assert!(!r.contains(Vec2::new(2.5, 0.5)));
        assert!(!r.contains(Vec2::new(1.0, -0.1)));
    }

    #[test]
    fn regular_polygon_area_converges_to_circle() {
        let p = Polygon::regular(Vec2::new(3.0, -1.0), 0.5, 1024).unwrap();
        let exact = std::f64::consts::PI * 0.25;
        assert!((p.signed_area() - exact).abs() / exact < 1e-4);
        assert!(p.contains(Vec2::new(3.0, -1.0)));
    }
}
