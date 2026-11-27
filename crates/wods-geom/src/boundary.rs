//! Boundary set queried by the walkers.
//!
//! Two kinds of boundary:
//! * **Absorbing** (`dirichlet`): physical Dirichlet boundaries, and later tile
//!   interfaces. Walks stop within `ε` of these.
//! * **Reflecting** (`neumann`): zero-flux walls (building footprints). Walk on
//!   Stars needs (a) the distance to the nearest *silhouette point* and (b) the
//!   first hit of a ray.
//!
//! # Silhouette points (polygonal boundary)
//! A vertex `v` with incident edges `p → v → q` is a silhouette point as seen
//! from `x` when `x` lies strictly on opposite sides of the two edge lines,
//! i.e. one edge is front-facing and the other back-facing. Open polyline
//! endpoints are always silhouette points.
//!
//! When `x` lies within `tol` of an edge line (typically: the walker sits *on*
//! a wall after a reflection) its side of that edge is ambiguous. The caller
//! then passes the inward normal (`inward`, pointing into the domain), and `x`
//! is classified as lying on that side of the edge. Consequence: from a point
//! on edge `e`, the endpoint of `e` at a **convex** corner is a silhouette (the
//! wall bends away and the tangent line beyond it is a shadow boundary), while
//! at a **concave** corner it is not. Without a hint the side is unknown and
//! the vertex counts as a silhouette: a smaller star is always valid, a larger
//! one would be biased (a walker 1e-10 off a wall must not see past its corner).
//!
//! Polylines that share an endpoint are not stitched; the shared vertex counts
//! as two open ends (conservative: smaller stars, still correct).

use crate::bvh::Bvh;
use crate::{GeomError, Polyline, Segment, Vec2};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClosestPoint {
    pub point: Vec2,
    pub distance: f64,
    /// Index of the segment the point lies on, in flattening order: polylines
    /// in the order given, each contributing its edges in vertex order.
    pub segment: usize,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RayHit {
    /// Ray parameter; equals distance for a unit direction.
    pub t: f64,
    pub point: Vec2,
    /// Unit segment normal oriented against the ray (`normal · d < 0`), i.e.
    /// pointing back into the region the ray came from.
    pub normal: Vec2,
    /// Index into [`Boundary::neumann_segments`].
    pub segment: usize,
}

#[derive(Clone, Copy, Debug)]
struct SilhouetteCandidate {
    p: Vec2,
    /// Incident neighbours; `None` for an open end.
    prev: Option<Vec2>,
    next: Option<Vec2>,
}

#[derive(Clone, Debug)]
pub struct Boundary {
    dirichlet: Vec<Segment>,
    neumann: Vec<Segment>,
    candidates: Vec<SilhouetteCandidate>,
    bounds: (Vec2, Vec2),
    /// Over `neumann` segments: nearest point, first ray hit, disc overlap.
    neumann_bvh: Bvh,
    /// Over silhouette candidate vertices.
    candidate_bvh: Bvh,
}

impl Boundary {
    pub fn new(dirichlet: &[Polyline], neumann: &[Polyline]) -> Result<Self, GeomError> {
        let d: Vec<Segment> = dirichlet.iter().flat_map(Polyline::segments).collect();
        let n: Vec<Segment> = neumann.iter().flat_map(Polyline::segments).collect();
        if d.is_empty() && n.is_empty() {
            return Err(GeomError::EmptyBoundary);
        }
        let mut candidates = Vec::new();
        for pl in neumann {
            let v = pl.vertices();
            let len = v.len();
            for i in 0..len {
                let (prev, next) = if pl.is_closed() {
                    (Some(v[(i + len - 1) % len]), Some(v[(i + 1) % len]))
                } else {
                    ((i > 0).then(|| v[i - 1]), (i + 1 < len).then(|| v[i + 1]))
                };
                candidates.push(SilhouetteCandidate { p: v[i], prev, next });
            }
        }
        let first = d.first().or(n.first()).unwrap().a;
        let bounds = d.iter().chain(&n).fold((first, first), |(lo, hi), s| {
            (lo.min(s.a).min(s.b), hi.max(s.a).max(s.b))
        });
        let seg_boxes: Vec<_> = n.iter().map(|s| (s.a.min(s.b), s.a.max(s.b))).collect();
        let pt_boxes: Vec<_> = candidates.iter().map(|c| (c.p, c.p)).collect();
        let neumann_bvh = Bvh::new(&seg_boxes);
        let candidate_bvh = Bvh::new(&pt_boxes);
        Ok(Self { dirichlet: d, neumann: n, candidates, bounds, neumann_bvh, candidate_bvh })
    }

    pub fn has_dirichlet(&self) -> bool {
        !self.dirichlet.is_empty()
    }

    pub fn dirichlet_segments(&self) -> &[Segment] {
        &self.dirichlet
    }

    pub fn neumann_segments(&self) -> &[Segment] {
        &self.neumann
    }

    /// Axis-aligned bounds of all boundary geometry.
    pub fn bounds(&self) -> (Vec2, Vec2) {
        self.bounds
    }

    /// Bounding-box diagonal; the natural length for scaling tolerances.
    pub fn scale(&self) -> f64 {
        (self.bounds.1 - self.bounds.0).length()
    }

    /// Nearest point on the absorbing boundary, or `None` if there is none.
    pub fn closest_dirichlet(&self, x: Vec2) -> Option<ClosestPoint> {
        closest(&self.dirichlet, x)
    }

    /// Nearest point on the reflecting boundary, or `None` if there is none.
    pub fn closest_neumann(&self, x: Vec2) -> Option<ClosestPoint> {
        let (dsq, i) = self.neumann_bvh.nearest(x, |i| (x - self.neumann[i as usize].closest_point(x)).length_squared())?;
        Some(ClosestPoint { point: self.neumann[i as usize].closest_point(x), distance: dsq.sqrt(), segment: i as usize })
    }

    /// Distance from `x` to the nearest silhouette point of the reflecting
    /// boundary (`f64::INFINITY` if none). See module docs for `tol` and `inward`.
    pub fn silhouette_distance(&self, x: Vec2, tol: f64, inward: Option<Vec2>) -> f64 {
        self.candidate_bvh
            .nearest(x, |i| {
                let c = &self.candidates[i as usize];
                if is_silhouette(x, c, tol, inward) { (x - c.p).length_squared() } else { f64::INFINITY }
            })
            .map_or(f64::INFINITY, |(dsq, _)| dsq.sqrt())
    }

    /// First reflecting-boundary hit of `o + t d` with `t ∈ (0, t_max]`,
    /// ignoring segment `skip` (the wall a walker is standing on). `d` should
    /// be unit length so that `t` is a distance.
    ///
    /// There is deliberately no minimum hit distance: near a concave corner
    /// the adjacent wall can be arbitrarily close, and ignoring a near hit
    /// lets the walker pass through it into the obstacle.
    pub fn ray_neumann(&self, o: Vec2, d: Vec2, t_max: f64, skip: Option<usize>) -> Option<RayHit> {
        let best = self.neumann_bvh.ray(o, d, t_max, |i, limit| {
            if skip == Some(i as usize) { None } else { self.neumann[i as usize].ray_intersect(o, d, 0.0, limit) }
        });
        best.map(|(t, i)| {
            let i = i as usize;
            let n = self.neumann[i].left_normal();
            RayHit { t, point: o + t * d, normal: if n.dot(d) > 0.0 { -n } else { n }, segment: i }
        })
    }
}

/// Parameter interval `[s0, s1] ⊂ [0, 1]` of `seg` inside the closed disc
/// `B(x, r)`, if non-empty.
#[inline]
fn clip_to_disc(seg: &Segment, x: Vec2, r: f64) -> Option<(f64, f64)> {
    let d = seg.direction();
    let f = seg.a - x;
    let a = d.length_squared();
    let b = f.dot(d);
    let c = f.length_squared() - r * r;
    let disc = b * b - a * c;
    if disc <= 0.0 {
        return None;
    }
    let sq = disc.sqrt();
    let (s0, s1) = (((-b - sq) / a).max(0.0), ((-b + sq) / a).min(1.0));
    (s1 > s0).then_some((s0, s1))
}

impl Boundary {
    /// Total length of reflecting boundary inside the disc `B(x, r)`.
    pub fn neumann_length_in_disc(&self, x: Vec2, r: f64) -> f64 {
        let mut total = 0.0;
        self.neumann_bvh.for_each_in_disc(x, r, |i| {
            let s = &self.neumann[i as usize];
            if let Some((a, b)) = clip_to_disc(s, x, r) {
                total += (b - a) * s.length();
            }
        });
        total
    }

    /// Sample a point uniformly by arc length on the reflecting boundary inside
    /// `B(x, r)`, driven by `u ∈ [0, 1)`. Returns the point, the segment's left
    /// normal and the total length `L` (the sample's inverse density).
    /// Two passes over the segments, no allocation.
    pub fn sample_neumann_in_disc(&self, x: Vec2, r: f64, u: f64) -> Option<NeumannSample> {
        let total = self.neumann_length_in_disc(x, r);
        if total <= 0.0 {
            return None;
        }
        // Second pass in the same (deterministic) order as the first.
        let mut target = u * total;
        let mut found: Option<(usize, f64)> = None;
        let mut last = None;
        self.neumann_bvh.for_each_in_disc(x, r, |i| {
            if found.is_some() {
                return;
            }
            let s = &self.neumann[i as usize];
            if let Some((a, b)) = clip_to_disc(s, x, r) {
                let len = (b - a) * s.length();
                last = Some((i as usize, b));
                if target < len {
                    found = Some((i as usize, a + (b - a) * (target / len)));
                } else {
                    target -= len;
                }
            }
        });
        // Round-off can push `target` past the end: use the last piece's end.
        found.or(last).map(|(i, t)| {
            let s = &self.neumann[i];
            NeumannSample { point: s.a + t * s.direction(), normal: s.left_normal(), total_length: total }
        })
    }
}

impl Boundary {
    /// Distance from `x` to the reflecting boundary, ignoring segment `skip`
    /// and every part of the others outside the closed half-plane
    /// `{p : (p − a)·n ≥ 0}` (`n` unit). Used for mirror balls: only walls on
    /// the street side of the mirror wall's line constrain the ball.
    pub fn neumann_distance_in_halfplane(&self, x: Vec2, skip: usize, a: Vec2, n: Vec2) -> f64 {
        self.neumann_bvh
            .nearest(x, |i| {
                if i as usize == skip {
                    return f64::INFINITY;
                }
                let s = &self.neumann[i as usize];
                let (da, db) = ((s.a - a).dot(n), (s.b - a).dot(n));
                // Clip the segment to the half-plane.
                let (p, q) = match (da >= 0.0, db >= 0.0) {
                    (true, true) => (s.a, s.b),
                    (false, false) => return f64::INFINITY,
                    (true, false) => (s.a, s.a + (da / (da - db)) * (s.b - s.a)),
                    (false, true) => (s.a + (da / (da - db)) * (s.b - s.a), s.b),
                };
                match Segment::new(p, q) {
                    Ok(c) => (x - c.closest_point(x)).length_squared(),
                    Err(_) => (x - p).length_squared(), // clipped to a single point
                }
            })
            .map_or(f64::INFINITY, |(dsq, _)| dsq.sqrt())
    }
}

/// A point on the reflecting boundary drawn by [`Boundary::sample_neumann_in_disc`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NeumannSample {
    pub point: Vec2,
    /// Left normal of its segment. For counter-clockwise obstacle polygons
    /// (domain on the right of every wall) this is the outward normal of the
    /// flow domain, pointing into the obstacle.
    pub normal: Vec2,
    pub total_length: f64,
}

fn closest(segs: &[Segment], x: Vec2) -> Option<ClosestPoint> {
    let mut best: Option<(f64, Vec2, usize)> = None;
    for (i, s) in segs.iter().enumerate() {
        let p = s.closest_point(x);
        let dsq = (x - p).length_squared();
        if best.is_none_or(|(b, _, _)| dsq < b) {
            best = Some((dsq, p, i));
        }
    }
    best.map(|(dsq, point, segment)| ClosestPoint { point, distance: dsq.sqrt(), segment })
}

/// Side of the line through `a` with direction `e` that `x` is on:
/// `Some(true)` = left. Within `tol` of the line, the side the inward normal
/// points to, or `None` without a hint.
#[inline]
fn side(x: Vec2, a: Vec2, e: Vec2, tol: f64, inward: Option<Vec2>) -> Option<bool> {
    let s = e.perp_dot(x - a) / e.length();
    if s.abs() > tol {
        Some(s > 0.0)
    } else {
        inward.map(|n| e.perp_dot(n) > 0.0)
    }
}

#[inline]
fn is_silhouette(x: Vec2, c: &SilhouetteCandidate, tol: f64, inward: Option<Vec2>) -> bool {
    let (Some(p), Some(q)) = (c.prev, c.next) else {
        return true;
    };
    match (side(x, p, c.p - p, tol, inward), side(x, c.p, q - c.p, tol, inward)) {
        (Some(l0), Some(l1)) => l0 != l1,
        _ => true, // ambiguous side: conservative
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Polygon;

    fn unit_square_obstacle() -> Boundary {
        let sq = Polygon::rectangle(Vec2::ZERO, Vec2::ONE).unwrap().into_polyline();
        Boundary::new(&[], &[sq]).unwrap()
    }

    #[test]
    fn empty_boundary_rejected() {
        assert_eq!(Boundary::new(&[], &[]).unwrap_err(), GeomError::EmptyBoundary);
    }

    #[test]
    fn silhouette_from_outside_square() {
        let b = unit_square_obstacle();
        // From (2, 0.5) only the right edge is front-facing: silhouettes are (1,0) and (1,1).
        let d = b.silhouette_distance(Vec2::new(2.0, 0.5), 1e-12, None);
        assert!((d - 1.25f64.sqrt()).abs() < 1e-14);
        // From a diagonal point, the silhouettes are (1,0) and (0,1); nearest at distance sqrt(5).
        let d = b.silhouette_distance(Vec2::new(2.0, 2.0), 1e-12, None);
        assert!((d - 5f64.sqrt()).abs() < 1e-14);
    }

    #[test]
    fn point_on_convex_edge_sees_its_corners() {
        let b = unit_square_obstacle();
        // On the right wall, domain outside (inward normal +x): both convex corners
        // are silhouettes; nearest is (1, 0).
        let d = b.silhouette_distance(Vec2::new(1.0, 0.3), 1e-12, Some(Vec2::X));
        assert!((d - 0.3).abs() < 1e-14);
        // Same as approaching from just outside.
        let d = b.silhouette_distance(Vec2::new(1.0 + 1e-6, 0.3), 1e-12, None);
        assert!((d - 0.3).abs() < 1e-5);
    }

    #[test]
    fn point_on_concave_edge_sees_no_corner() {
        // Domain *inside* the square: corners are concave, nothing is a silhouette.
        let b = unit_square_obstacle();
        assert_eq!(b.silhouette_distance(Vec2::new(1.0, 0.3), 1e-12, Some(-Vec2::X)), f64::INFINITY);
        assert_eq!(b.silhouette_distance(Vec2::new(0.4, 0.3), 1e-12, None), f64::INFINITY);
    }

    #[test]
    fn ambiguous_side_counts_as_silhouette() {
        // 1e-13 off the right wall, inside the tolerance, no hint: corners are silhouettes.
        let b = unit_square_obstacle();
        let d = b.silhouette_distance(Vec2::new(1.0 + 1e-13, 0.3), 1e-12, None);
        assert!((d - 0.3).abs() < 1e-12);
    }

    #[test]
    fn open_polyline_ends_are_silhouettes() {
        let wall = Polyline::new(vec![Vec2::ZERO, Vec2::X], false).unwrap();
        let b = Boundary::new(&[], &[wall]).unwrap();
        assert!((b.silhouette_distance(Vec2::new(0.2, 0.0), 1e-12, None) - 0.2).abs() < 1e-15);
    }

    #[test]
    fn ray_hit_normal_faces_the_ray() {
        let b = unit_square_obstacle();
        let h = b.ray_neumann(Vec2::new(3.0, 0.5), -Vec2::X, 10.0, None).unwrap();
        assert!((h.t - 2.0).abs() < 1e-14);
        assert_eq!(h.point, Vec2::new(1.0, 0.5));
        assert_eq!(h.normal, Vec2::X);
        // From inside, the same edge hit gets the opposite normal.
        let h = b.ray_neumann(Vec2::new(0.5, 0.5), Vec2::X, 10.0, None).unwrap();
        assert_eq!(h.normal, -Vec2::X);
        assert!(b.ray_neumann(Vec2::new(3.0, 0.5), Vec2::X, 10.0, None).is_none());
    }

    #[test]
    fn ray_from_a_wall_sees_an_adjacent_wall_at_any_distance() {
        // Concave corner of an L-shaped room seen from inside: walker on the
        // bottom wall 1e-9 from the corner, heading up-left into the corner.
        let room = Polyline::new(vec![Vec2::ZERO, Vec2::new(2.0, 0.0), Vec2::new(2.0, 2.0), Vec2::new(0.0, 2.0)], true).unwrap();
        let b = Boundary::new(&[], &[room]).unwrap();
        let x = Vec2::new(1e-9, 0.0);
        let d = Vec2::new(-1.0, 1.0).normalize();
        let h = b.ray_neumann(x, d, 1.0, Some(0)).expect("left wall hit");
        assert_eq!(h.segment, 3);
        assert!(h.t < 2e-9);
        // The wall it stands on is skipped even for grazing directions.
        assert!(b.ray_neumann(x, Vec2::X, 3.0, Some(0)).is_some_and(|h| h.segment == 1));
    }

    #[test]
    fn ray_through_vertex_does_not_leak() {
        let b = unit_square_obstacle();
        let d = Vec2::new(-1.0, -1.0).normalize();
        assert!(b.ray_neumann(Vec2::new(2.0, 2.0), d, 10.0, None).is_some());
    }

    #[test]
    fn disc_clipping_and_sampling() {
        let b = unit_square_obstacle();
        // Disc of radius 0.5 around (1, 0.5) holds the whole right wall (length 1)
        // and only touches the two corners of the others.
        let len = b.neumann_length_in_disc(Vec2::new(1.0, 0.5), 0.5);
        assert!((len - 1.0).abs() < 1e-12, "{len}");
        // Disc around the corner (1, 1) of radius 0.3 covers 0.3 of two walls.
        assert!((b.neumann_length_in_disc(Vec2::ONE, 0.3) - 0.6).abs() < 1e-12);
        assert!(b.sample_neumann_in_disc(Vec2::splat(5.0), 1.0, 0.5).is_none());
        // Uniform by length: u sweeps the 0.6 total.
        for (u, want) in [(0.0, Vec2::new(1.0, 0.7)), (0.25, Vec2::new(1.0, 0.85))] {
            let s = b.sample_neumann_in_disc(Vec2::ONE, 0.3, u).unwrap();
            assert!((s.point - want).length() < 1e-12, "{u}: {:?}", s.point);
            assert_eq!(s.normal, -Vec2::X); // CCW square: left normal of the right wall points inward
            assert!((s.total_length - 0.6).abs() < 1e-12);
        }
    }

    /// The BVH-backed queries agree with linear scans on a cluttered scene.
    #[test]
    fn bvh_queries_match_linear_scans() {
        use crate::Polygon;
        let mut polys = Vec::new();
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for k in 0..60 {
            let c = Vec2::new(10.0 * rnd(), 10.0 * rnd());
            let p = if k % 3 == 0 {
                Polygon::regular(c, 0.1 + 0.3 * rnd(), 5 + (k % 7)).unwrap()
            } else {
                Polygon::rectangle(c, c + Vec2::new(0.1 + 0.5 * rnd(), 0.1 + 0.5 * rnd())).unwrap()
            };
            polys.push(p.into_polyline());
        }
        let b = Boundary::new(&[], &polys).unwrap();
        for _ in 0..2000 {
            let x = Vec2::new(-1.0 + 12.0 * rnd(), -1.0 + 12.0 * rnd());
            // Nearest wall.
            let brute = closest(&b.neumann, x).unwrap();
            assert_eq!(b.closest_neumann(x).unwrap().distance, brute.distance);
            // Silhouette distance.
            let mut sil = f64::INFINITY;
            for c in &b.candidates {
                if is_silhouette(x, c, 1e-12, None) {
                    sil = sil.min((x - c.p).length());
                }
            }
            assert_eq!(b.silhouette_distance(x, 1e-12, None), sil);
            // First ray hit (every 8th ray axis-parallel, the NaN-prone case).
            let d = if rnd() < 0.125 { [Vec2::X, Vec2::Y, -Vec2::X, -Vec2::Y][(4.0 * rnd()) as usize] } else { Vec2::from_angle(std::f64::consts::TAU * rnd()) };
            let t_max = 5.0 * rnd();
            let brute_t = b.neumann.iter().filter_map(|s| s.ray_intersect(x, d, 0.0, t_max)).fold(f64::INFINITY, f64::min);
            let got = b.ray_neumann(x, d, t_max, None).map_or(f64::INFINITY, |h| h.t);
            assert_eq!(got, brute_t);
            // Wall length inside a disc.
            let r = 2.0 * rnd();
            let brute_l: f64 = b.neumann.iter().filter_map(|s| clip_to_disc(s, x, r).map(|(a, c)| (c - a) * s.length())).sum();
            assert!((b.neumann_length_in_disc(x, r) - brute_l).abs() <= 1e-12 * (1.0 + brute_l));
        }
    }

    #[test]
    fn halfplane_distance_ignores_the_far_side() {
        // Square obstacle; mirror wall = right wall (segment 1), street side x ≥ 1.
        let b = unit_square_obstacle();
        let x = Vec2::new(1.5, 0.5);
        // Without the half-plane, top/bottom walls are 0.5 + away; clipped to x ≥ 1
        // only their right endpoints remain, at distance sqrt(0.25 + 0.25).
        let d = b.neumann_distance_in_halfplane(x, 1, Vec2::new(1.0, 0.0), Vec2::X);
        assert!((d - 0.5f64.sqrt()).abs() < 1e-12, "{d}");
        // A second obstacle on the street side counts.
        let other = Polygon::rectangle(Vec2::new(2.0, 0.0), Vec2::new(3.0, 1.0)).unwrap().into_polyline();
        let sq = Polygon::rectangle(Vec2::ZERO, Vec2::ONE).unwrap().into_polyline();
        let b2 = Boundary::new(&[], &[sq, other]).unwrap();
        let d2 = b2.neumann_distance_in_halfplane(Vec2::new(1.8, 0.5), 1, Vec2::new(1.0, 0.0), Vec2::X);
        assert!((d2 - 0.2).abs() < 1e-12, "{d2}");
    }

    #[test]
    fn closest_queries() {
        let outer = Polygon::rectangle(-Vec2::ONE, Vec2::ONE).unwrap().into_polyline();
        let b = Boundary::new(&[outer], &[]).unwrap();
        let c = b.closest_dirichlet(Vec2::new(0.5, 0.1)).unwrap();
        assert!((c.point - Vec2::new(1.0, 0.1)).length() < 1e-15);
        assert!((c.distance - 0.5).abs() < 1e-15);
        assert_eq!(c.segment, 1); // CCW rectangle: bottom, right, top, left
        assert!(b.closest_neumann(Vec2::ZERO).is_none());
        assert!((b.scale() - 8f64.sqrt()).abs() < 1e-15);
    }
}
