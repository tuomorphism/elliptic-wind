//! Cached local operators (SPEC §2.4).
//!
//! A [`DomainOperator`] holds one tabulated transition row per collocation
//! point of a local domain, in that domain's *local* panel indexing. It is
//! stored under the domain's **signature**, a stable 64-bit hash of everything
//! the rows depend on:
//!
//! * domain kind, tile block and its coordinates, and the panel count `B`;
//! * the obstacles whose bounding box touches the block (in canonical order,
//!   by polygon hash, so scene order does not matter);
//! * every panel on the block's outline edges (kind, and value if prescribed);
//! * the start points of the rows;
//! * solver settings: walk config, walks per panel, run seed, layout
//!   parameters, and the caller's `data_version` for `g`.
//!
//! Random streams are keyed by the signature and the start position rather
//! than by global panel ids, so a domain whose signature is unchanged
//! reproduces its rows bit for bit however the rest of the scene changed.
//! Editing one obstacle therefore recomputes exactly the domains whose block
//! its old or new bounding box touches.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use wods_geom::{Polygon, Vec2};
use wods_mc::TransitionRow;

/// Deterministic, platform-independent 64-bit hasher (splitmix64 chaining).
/// Not `std::hash::Hasher`: its output must never change between builds.
#[derive(Clone, Copy, Debug)]
pub struct StableHasher(u64);

impl Default for StableHasher {
    fn default() -> Self {
        Self(0x243F_6A88_85A3_08D3)
    }
}

#[inline]
fn splitmix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

impl StableHasher {
    pub fn u64(&mut self, x: u64) -> &mut Self {
        self.0 = splitmix64(self.0 ^ x);
        self
    }

    /// Hashes the bit pattern, with `-0.0` folded into `0.0`.
    pub fn f64(&mut self, x: f64) -> &mut Self {
        self.u64(if x == 0.0 { 0 } else { x.to_bits() })
    }

    pub fn vec2(&mut self, v: Vec2) -> &mut Self {
        self.f64(v.x).f64(v.y)
    }

    pub fn finish(&self) -> u64 {
        splitmix64(self.0)
    }
}

pub fn polygon_hash(p: &Polygon) -> u64 {
    let mut h = StableHasher::default();
    h.u64(p.vertices().len() as u64);
    for &v in p.vertices() {
        h.vec2(v);
    }
    h.finish()
}

/// Tabulated rows of one local domain: its discrete solution operator.
#[derive(Clone, Debug)]
pub struct DomainOperator {
    /// One row per start collocation point, in the domain's start order.
    pub rows: Vec<TransitionRow>,
}

/// Store of local operators keyed by domain signature.
#[derive(Debug, Default)]
pub struct OperatorCache {
    entries: HashMap<u64, Arc<DomainOperator>>,
    used: HashSet<u64>,
}

impl OperatorCache {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn contains(&self, signature: u64) -> bool {
        self.entries.contains_key(&signature)
    }

    pub(crate) fn begin_solve(&mut self) {
        self.used.clear();
    }

    pub(crate) fn get(&mut self, signature: u64) -> Option<Arc<DomainOperator>> {
        let op = self.entries.get(&signature).cloned();
        if op.is_some() {
            self.used.insert(signature);
        }
        op
    }

    pub(crate) fn insert(&mut self, signature: u64, op: Arc<DomainOperator>) {
        self.used.insert(signature);
        self.entries.insert(signature, op);
    }

    /// Drop every entry the most recent solve did not use. Keeping them is
    /// useful when edits are undone; pruning bounds memory.
    pub fn prune_to_last_solve(&mut self) {
        let used = &self.used;
        self.entries.retain(|k, _| used.contains(k));
    }
}
