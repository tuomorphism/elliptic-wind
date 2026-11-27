//! Static bounding-volume hierarchy over 2D items (segments or points).
//!
//! Built once per [`crate::Boundary`]: median split along the longer axis of
//! the item-centroid bounds, leaves of at most [`LEAF`] items. Queries use a
//! fixed-size stack and never allocate. Traversal order is a pure function of
//! the tree and the query, so results are deterministic (though ties between
//! equidistant items may resolve differently from a linear scan).

use crate::Vec2;

const LEAF: usize = 4;
/// Enough for any tree built from < 2^32 items with median splits.
const STACK: usize = 64;

#[derive(Clone, Copy, Debug)]
struct Node {
    lo: Vec2,
    hi: Vec2,
    /// Leaf: first index into `items`; inner: index of the left child (right = left + 1).
    start: u32,
    /// Leaf: item count (> 0); inner: 0.
    count: u32,
}

#[derive(Clone, Debug, Default)]
pub struct Bvh {
    nodes: Vec<Node>,
    items: Vec<u32>,
}

#[inline]
fn box_dist_sq(lo: Vec2, hi: Vec2, p: Vec2) -> f64 {
    let d = (lo - p).max(p - hi).max(Vec2::ZERO);
    d.length_squared()
}

impl Bvh {
    /// Build from per-item bounding boxes.
    pub fn new(bounds: &[(Vec2, Vec2)]) -> Self {
        if bounds.is_empty() {
            return Self::default();
        }
        let mut items: Vec<u32> = (0..bounds.len() as u32).collect();
        let mut nodes = vec![Node { lo: Vec2::ZERO, hi: Vec2::ZERO, start: 0, count: 0 }];
        Self::build(&mut nodes, 0, &mut items, 0, bounds);
        Self { nodes, items }
    }

    fn build(nodes: &mut Vec<Node>, at: usize, items: &mut [u32], offset: usize, bounds: &[(Vec2, Vec2)]) {
        let (mut lo, mut hi) = (Vec2::splat(f64::INFINITY), Vec2::splat(f64::NEG_INFINITY));
        let (mut clo, mut chi) = (lo, hi);
        for &i in items.iter() {
            let (a, b) = bounds[i as usize];
            lo = lo.min(a);
            hi = hi.max(b);
            let c = 0.5 * (a + b);
            clo = clo.min(c);
            chi = chi.max(c);
        }
        if items.len() <= LEAF {
            nodes[at] = Node { lo, hi, start: offset as u32, count: items.len() as u32 };
            return;
        }
        let ext = chi - clo;
        let axis = usize::from(ext.y > ext.x);
        let key = |i: &u32| {
            let (a, b) = bounds[*i as usize];
            0.5 * (a[axis] + b[axis])
        };
        let mid = items.len() / 2;
        items.select_nth_unstable_by(mid, |p, q| key(p).total_cmp(&key(q)).then(p.cmp(q)));
        let left = nodes.len();
        nodes.push(Node { lo, hi, start: 0, count: 0 });
        nodes.push(Node { lo, hi, start: 0, count: 0 });
        nodes[at] = Node { lo, hi, start: left as u32, count: 0 };
        let (l, r) = items.split_at_mut(mid);
        Self::build(nodes, left, l, offset, bounds);
        Self::build(nodes, left + 1, r, offset + mid, bounds);
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// Minimum of `dist_sq(item)` over items, for items whose `dist_sq` is
    /// finite. `dist_sq` must be at least the squared distance from `p` to the
    /// item's bounding box (so pruning is exact). Returns `(best, item)`.
    #[inline]
    pub fn nearest(&self, p: Vec2, mut dist_sq: impl FnMut(u32) -> f64) -> Option<(f64, u32)> {
        if self.is_empty() {
            return None;
        }
        let mut best = (f64::INFINITY, u32::MAX);
        let mut stack = [0u32; STACK];
        let mut sp = 1;
        while sp > 0 {
            sp -= 1;
            let n = self.nodes[stack[sp] as usize];
            if box_dist_sq(n.lo, n.hi, p) >= best.0 {
                continue;
            }
            if n.count > 0 {
                for &i in &self.items[n.start as usize..(n.start + n.count) as usize] {
                    let d = dist_sq(i);
                    if d < best.0 || (d == best.0 && i < best.1) {
                        best = (d, i);
                    }
                }
            } else {
                let (a, b) = (n.start, n.start + 1);
                let (da, db) = (self.box_dist(a, p), self.box_dist(b, p));
                // Push the farther child first so the nearer one is popped next.
                let (near, far) = if da <= db { (a, b) } else { (b, a) };
                stack[sp] = far;
                stack[sp + 1] = near;
                sp += 2;
            }
        }
        best.0.is_finite().then_some(best)
    }

    #[inline]
    fn box_dist(&self, node: u32, p: Vec2) -> f64 {
        let n = &self.nodes[node as usize];
        box_dist_sq(n.lo, n.hi, p)
    }

    /// Smallest `hit(item)` over items whose box the ray `o + t d`,
    /// `t ∈ [0, t_max]`, enters. `hit` returns the item's own hit parameter.
    #[inline]
    pub fn ray(&self, o: Vec2, d: Vec2, t_max: f64, mut hit: impl FnMut(u32, f64) -> Option<f64>) -> Option<(f64, u32)> {
        if self.is_empty() {
            return None;
        }
        // Slab test per axis. A zero direction component means the ray is
        // parallel to that slab: inside it for all t if o lies within the box
        // extent (faces included), otherwise never. Handled explicitly, since
        // 0 · ∞ = NaN would otherwise poison the interval.
        let slab = |lo: f64, hi: f64, o: f64, d: f64| -> (f64, f64) {
            if d == 0.0 {
                if o >= lo && o <= hi { (f64::NEG_INFINITY, f64::INFINITY) } else { (f64::INFINITY, f64::NEG_INFINITY) }
            } else {
                let (a, b) = ((lo - o) / d, (hi - o) / d);
                if a <= b { (a, b) } else { (b, a) }
            }
        };
        let enter = |n: &Node, limit: f64| -> Option<f64> {
            let (x0, x1) = slab(n.lo.x, n.hi.x, o.x, d.x);
            let (y0, y1) = slab(n.lo.y, n.hi.y, o.y, d.y);
            let near = x0.max(y0).max(0.0);
            let far = x1.min(y1).min(limit);
            (near <= far).then_some(near)
        };
        let mut best: Option<(f64, u32)> = None;
        let mut stack = [0u32; STACK];
        let mut sp = 1;
        while sp > 0 {
            sp -= 1;
            let n = self.nodes[stack[sp] as usize];
            let limit = best.map_or(t_max, |b| b.0);
            if enter(&n, limit).is_none() {
                continue;
            }
            if n.count > 0 {
                for &i in &self.items[n.start as usize..(n.start + n.count) as usize] {
                    let limit = best.map_or(t_max, |b| b.0);
                    if let Some(t) = hit(i, limit)
                        && best.is_none_or(|b| t < b.0 || (t == b.0 && i < b.1))
                    {
                        best = Some((t, i));
                    }
                }
            } else {
                let (a, b) = (n.start, n.start + 1);
                let ea = enter(&self.nodes[a as usize], limit).unwrap_or(f64::INFINITY);
                let eb = enter(&self.nodes[b as usize], limit).unwrap_or(f64::INFINITY);
                let (near, far) = if ea <= eb { (a, b) } else { (b, a) };
                stack[sp] = far;
                stack[sp + 1] = near;
                sp += 2;
            }
        }
        best
    }

    /// Call `f` for every item whose box meets the closed disc `B(p, r)`, in a
    /// fixed order (depth-first, left before right).
    #[inline]
    pub fn for_each_in_disc(&self, p: Vec2, r: f64, mut f: impl FnMut(u32)) {
        if self.is_empty() {
            return;
        }
        let r2 = r * r;
        let mut stack = [0u32; STACK];
        let mut sp = 1;
        while sp > 0 {
            sp -= 1;
            let n = self.nodes[stack[sp] as usize];
            if box_dist_sq(n.lo, n.hi, p) > r2 {
                continue;
            }
            if n.count > 0 {
                for &i in &self.items[n.start as usize..(n.start + n.count) as usize] {
                    f(i);
                }
            } else {
                stack[sp] = n.start + 1;
                stack[sp + 1] = n.start;
                sp += 2;
            }
        }
    }
}
