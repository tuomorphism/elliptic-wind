//! `wods-geom`: 2D primitives and the boundary queries the walkers need.
//!
//! # Conventions
//! * Coordinates are `f64` metres in a local Cartesian frame (`Vec2 = glam::DVec2`).
//!   Geographic inputs (e.g. ETRS-GK25) must be shifted to a local origin by
//!   loaders before reaching this crate, to keep coordinates small and precise.
//! * 2D cross product: `cross(u, v) = u.x * v.y - u.y * v.x` (`DVec2::perp_dot`).
//! * The *left normal* of a segment `a → b` is `perp(b - a) / |b - a|`, with
//!   `perp(x, y) = (-y, x)`. For a counter-clockwise polygon it points inward.
//!   Walk code never relies on stored orientation: ray hits return the normal
//!   facing the incoming ray, i.e. into the side the walker came from.
//! * Tolerances are absolute lengths supplied by the caller; [`Boundary::scale`]
//!   gives a size to scale them by.
//!
//! Reflecting-boundary queries (nearest wall, silhouettes, rays, wall length
//! in a disc) go through a static BVH built with each [`Boundary`]; absorbing
//! queries scan linearly, since local domains have only a handful of edges.

mod boundary;
mod bvh;
mod error;
pub mod io;
mod polyline;
mod segment;

pub use boundary::{Boundary, ClosestPoint, NeumannSample, RayHit};
pub use error::GeomError;
pub use polyline::{Polygon, Polyline};
pub use segment::{cross, Segment};

/// 2D vector type used throughout WoDS.
pub use glam::DVec2 as Vec2;
