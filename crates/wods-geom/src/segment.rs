use crate::{GeomError, Vec2};

/// 2D scalar cross product `u.x * v.y - u.y * v.x`.
#[inline]
pub fn cross(u: Vec2, v: Vec2) -> f64 {
    u.perp_dot(v)
}

/// Closed line segment from `a` to `b` (`a != b`), parametrised `a + s (b - a)`, `s ∈ [0, 1]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Segment {
    pub a: Vec2,
    pub b: Vec2,
}

/// Slack on the segment parameter `s` for ray hits, so rays through a shared
/// vertex hit at least one of the two edges instead of slipping between them.
const S_SLACK: f64 = 1e-12;

impl Segment {
    pub fn new(a: Vec2, b: Vec2) -> Result<Self, GeomError> {
        if !a.is_finite() {
            return Err(GeomError::NonFinite { index: 0 });
        }
        if !b.is_finite() {
            return Err(GeomError::NonFinite { index: 1 });
        }
        if a == b {
            return Err(GeomError::DegenerateEdge { index: 0 });
        }
        Ok(Self { a, b })
    }

    #[inline]
    pub fn direction(&self) -> Vec2 {
        self.b - self.a
    }

    #[inline]
    pub fn length(&self) -> f64 {
        self.direction().length()
    }

    /// Unit left normal `perp(b - a) / |b - a|`.
    #[inline]
    pub fn left_normal(&self) -> Vec2 {
        self.direction().perp().normalize()
    }

    /// Closest point on the segment to `x`.
    #[inline]
    pub fn closest_point(&self, x: Vec2) -> Vec2 {
        let e = self.direction();
        let s = ((x - self.a).dot(e) / e.length_squared()).clamp(0.0, 1.0);
        self.a + s * e
    }

    #[inline]
    pub fn distance(&self, x: Vec2) -> f64 {
        (x - self.closest_point(x)).length()
    }

    /// Ray `o + t d` hit parameter with `t ∈ (t_min, t_max]`, or `None`.
    /// Parallel rays (including collinear ones) never hit: a grazing ray does
    /// not enter the obstacle, which is the correct reflecting behaviour.
    #[inline]
    pub fn ray_intersect(&self, o: Vec2, d: Vec2, t_min: f64, t_max: f64) -> Option<f64> {
        let e = self.direction();
        let denom = cross(d, e);
        if denom.abs() <= f64::EPSILON * d.length() * e.length() {
            return None;
        }
        let ao = self.a - o;
        let t = cross(ao, e) / denom;
        let s = cross(ao, d) / denom;
        (t > t_min && t <= t_max && (-S_SLACK..=1.0 + S_SLACK).contains(&s)).then_some(t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seg(ax: f64, ay: f64, bx: f64, by: f64) -> Segment {
        Segment::new(Vec2::new(ax, ay), Vec2::new(bx, by)).unwrap()
    }

    #[test]
    fn rejects_degenerate_and_nan() {
        assert!(Segment::new(Vec2::ONE, Vec2::ONE).is_err());
        assert!(Segment::new(Vec2::new(f64::NAN, 0.0), Vec2::ONE).is_err());
    }

    #[test]
    fn closest_point_interior_and_endpoints() {
        let s = seg(0.0, 0.0, 2.0, 0.0);
        assert_eq!(s.closest_point(Vec2::new(1.0, 3.0)), Vec2::new(1.0, 0.0));
        assert_eq!(s.closest_point(Vec2::new(-1.0, 1.0)), Vec2::new(0.0, 0.0));
        assert_eq!(s.closest_point(Vec2::new(5.0, -1.0)), Vec2::new(2.0, 0.0));
        assert!((s.distance(Vec2::new(1.0, -0.5)) - 0.5).abs() < 1e-15);
    }

    #[test]
    fn left_normal_convention() {
        assert_eq!(seg(0.0, 0.0, 1.0, 0.0).left_normal(), Vec2::new(0.0, 1.0));
    }

    #[test]
    fn ray_hits_and_misses() {
        let s = seg(1.0, -1.0, 1.0, 1.0);
        let t = s.ray_intersect(Vec2::ZERO, Vec2::X, 0.0, 10.0).unwrap();
        assert!((t - 1.0).abs() < 1e-15);
        assert!(s.ray_intersect(Vec2::ZERO, Vec2::X, 0.0, 0.5).is_none()); // too short
        assert!(s.ray_intersect(Vec2::ZERO, -Vec2::X, 0.0, 10.0).is_none()); // behind
        assert!(s.ray_intersect(Vec2::ZERO, Vec2::Y, 0.0, 10.0).is_none()); // parallel
        assert!(s.ray_intersect(Vec2::new(0.0, 2.0), Vec2::X, 0.0, 10.0).is_none()); // past end
    }
}
