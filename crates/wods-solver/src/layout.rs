//! Tile grid, interface collocation nodes and local walk domains.
//!
//! # Grid and indexing
//! The outer box `[min, max]` is split into `nx × ny` equal tiles; tile
//! `(i, j)` covers `[min + (i, j)·h, min + (i+1, j+1)·h]`. Grid vertices are
//! `(i, j)` with `0 ≤ i ≤ nx`, `0 ≤ j ≤ ny`. Grid edges:
//! * horizontal `(i, j)`, `i < nx`, `j ≤ ny`: vertex `(i, j) → (i+1, j)`, id `j·nx + i`;
//! * vertical `(i, j)`, `i ≤ nx`, `j < ny`: vertex `(i, j) → (i, j+1)`,
//!   id `H + j·(nx+1) + i` with `H = nx·(ny+1)`.
//!
//! Edges on the outer box are physical Dirichlet boundary; the rest are interfaces.
//!
//! # Collocation nodes
//! An interface edge is cut by obstacle walls into *spans*, the parameter
//! intervals `t ∈ [t0, t1] ⊂ [0, 1]` that lie in the domain. Each span carries
//! nodes at both ends plus evenly spaced interior nodes (spacing ≤ the
//! requested `node_spacing`). A span end is either
//! * a grid vertex: an unknown *vertex node* if interior, or a known Dirichlet
//!   value if on the outer box, or
//! * a wall crossing: an unknown *edge node* nudged `wall_offset` into the span
//!   (it must start walks strictly inside the domain).
//!
//! Values between nodes are cubic (4-point Lagrange) in `t`; between a
//! wall-nudged node and the wall they are held constant.
//!
//! # Local domains
//! * **Co-edge** domain of an interface edge: the two tiles sharing it. Walks
//!   from that edge's interior nodes are absorbed on the other edges of the pair.
//! * **Co-vertex** domain of an interior vertex: the 2 × 2 tiles around it. A
//!   vertex lies on the boundary of every co-edge domain that touches it, so it
//!   needs its own equation.
//! * **Tile** domain: one tile, used to evaluate query points after the solve.
//! * **Block** domain: a 3 × 3 patch of tiles around a query tile (clamped to
//!   the grid), used for gradients so interfaces stay at least a tile away.
//!
//! Each domain's absorbing boundary is its block outline, one segment per grid
//! edge; its reflecting boundary is every obstacle whose bounding box touches
//! the block (whole polygons, so silhouettes stay correct).

use std::collections::HashMap;

use wods_geom::{Boundary, Polygon, Vec2};
use wods_mc::{ExitContribution, ExitMap, ScalarField, MAX_STENCIL};

use crate::cache::{polygon_hash, StableHasher};
use crate::SolverError;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NodeRef {
    Unknown(u32),
    Known(f64),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NodeOwner {
    /// Interior node of interface edge `edge`.
    Edge(usize),
    /// Interior grid vertex `(i, j)`.
    Vertex(usize, usize),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Node {
    pub pos: Vec2,
    pub owner: NodeOwner,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Span {
    /// `(t, node)` sorted by `t`, at least two entries.
    pub nodes: Vec<(f64, NodeRef)>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum EdgeKind {
    Outer,
    /// Spans in increasing `t`; empty if the edge lies entirely inside obstacles.
    Interface(Vec<Span>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct GridEdge {
    pub a: Vec2,
    pub b: Vec2,
    pub kind: EdgeKind,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DomainKind {
    CoEdge(usize),
    CoVertex(usize, usize),
    Tile(usize, usize),
    /// Any block `[i0, i1, j0, j1]` of tiles (gradient evaluation patches).
    Block([usize; 4]),
}

/// Local walk domain: a rectangular block of tiles `[i0, i1) × [j0, j1)`.
#[derive(Clone, Debug)]
pub struct Domain {
    pub kind: DomainKind,
    pub tiles: [usize; 4],
    pub boundary: Boundary,
    /// Absorbing segment index → grid edge id.
    pub edges: Vec<usize>,
    /// Local unknown index → global unknown id.
    pub unknowns: Vec<u32>,
    global_to_local: HashMap<u32, u32>,
}

impl Domain {
    pub fn local_of(&self, global: u32) -> Option<u32> {
        self.global_to_local.get(&global).copied()
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LayoutConfig {
    pub nx: usize,
    pub ny: usize,
    /// Target maximum distance between nodes along an interface.
    pub node_spacing: f64,
    /// How far wall-crossing nodes sit from the wall, and the shortest span kept.
    pub wall_offset: f64,
}

#[derive(Clone, Debug)]
pub struct Layout {
    pub min: Vec2,
    pub max: Vec2,
    pub nx: usize,
    pub ny: usize,
    pub tile: Vec2,
    pub edges: Vec<GridEdge>,
    pub nodes: Vec<Node>,
    obstacles: Vec<Polygon>,
    obstacle_hashes: Vec<u64>,
    vertex_node: HashMap<(usize, usize), u32>,
}

impl Layout {
    pub fn new(
        min: Vec2,
        max: Vec2,
        obstacles: &[Polygon],
        dirichlet: ScalarField<'_>,
        cfg: &LayoutConfig,
    ) -> Result<Self, SolverError> {
        if !(min.is_finite() && max.is_finite() && min.x < max.x && min.y < max.y) {
            return Err(SolverError::InvalidLayout("box must have min < max"));
        }
        if cfg.nx == 0 || cfg.ny == 0 {
            return Err(SolverError::InvalidLayout("need at least one tile per direction"));
        }
        if !(cfg.node_spacing > 0.0 && cfg.wall_offset > 0.0) {
            return Err(SolverError::InvalidLayout("node_spacing and wall_offset must be positive"));
        }
        for o in obstacles {
            let (lo, hi) = o.bounds();
            if !(lo.x > min.x && lo.y > min.y && hi.x < max.x && hi.y < max.y) {
                return Err(SolverError::InvalidLayout("obstacles must lie strictly inside the box"));
            }
        }
        // Counter-clockwise obstacles put the domain on the right of every wall,
        // so left normals point out of the domain (the flux convention).
        let obstacles: Vec<Polygon> = obstacles
            .iter()
            .map(|o| if o.signed_area() > 0.0 { Ok(o.clone()) } else { Polygon::new(o.vertices().iter().rev().copied().collect()) })
            .collect::<Result<_, _>>()?;
        let obstacles = &obstacles[..];
        let tile = (max - min) / Vec2::new(cfg.nx as f64, cfg.ny as f64);
        let mut layout = Self {
            min,
            max,
            nx: cfg.nx,
            ny: cfg.ny,
            tile,
            edges: Vec::new(),
            nodes: Vec::new(),
            obstacles: obstacles.to_vec(),
            obstacle_hashes: obstacles.iter().map(polygon_hash).collect(),
            vertex_node: HashMap::new(),
        };
        // Vertex nodes first, row-major, so their ids are stable and small.
        for j in 1..cfg.ny {
            for i in 1..cfg.nx {
                let p = layout.vertex(i, j);
                if !layout.in_obstacle(p) {
                    let id = layout.push_node(Node { pos: p, owner: NodeOwner::Vertex(i, j) });
                    layout.vertex_node.insert((i, j), id);
                }
            }
        }
        let h_count = cfg.nx * (cfg.ny + 1);
        let v_count = (cfg.nx + 1) * cfg.ny;
        for id in 0..h_count + v_count {
            let ((i0, j0), (i1, j1)) = layout.edge_vertices(id);
            let (a, b) = (layout.vertex(i0, j0), layout.vertex(i1, j1));
            let outer = if id < h_count { j0 == 0 || j0 == cfg.ny } else { i0 == 0 || i0 == cfg.nx };
            let kind = if outer {
                EdgeKind::Outer
            } else {
                EdgeKind::Interface(layout.build_spans(id, a, b, (i0, j0), (i1, j1), dirichlet, cfg))
            };
            layout.edges.push(GridEdge { a, b, kind });
        }
        Ok(layout)
    }

    fn push_node(&mut self, n: Node) -> u32 {
        self.nodes.push(n);
        (self.nodes.len() - 1) as u32
    }

    pub fn vertex(&self, i: usize, j: usize) -> Vec2 {
        // Exact on the outer box, to avoid round-off gaps at the far edges.
        let x = if i == self.nx { self.max.x } else { self.min.x + i as f64 * self.tile.x };
        let y = if j == self.ny { self.max.y } else { self.min.y + j as f64 * self.tile.y };
        Vec2::new(x, y)
    }

    pub fn in_obstacle(&self, p: Vec2) -> bool {
        self.obstacles.iter().any(|o| o.contains(p))
    }

    fn h_count(&self) -> usize {
        self.nx * (self.ny + 1)
    }

    pub fn h_edge(&self, i: usize, j: usize) -> usize {
        j * self.nx + i
    }

    pub fn v_edge(&self, i: usize, j: usize) -> usize {
        self.h_count() + j * (self.nx + 1) + i
    }

    /// Endpoint vertices `(start, end)` of grid edge `id`.
    pub fn edge_vertices(&self, id: usize) -> ((usize, usize), (usize, usize)) {
        let h = self.h_count();
        if id < h {
            let (i, j) = (id % self.nx, id / self.nx);
            ((i, j), (i + 1, j))
        } else {
            let k = id - h;
            let (i, j) = (k % (self.nx + 1), k / (self.nx + 1));
            ((i, j), (i, j + 1))
        }
    }

    fn vertex_ref(&self, v: (usize, usize), p: Vec2, g: ScalarField<'_>) -> Option<NodeRef> {
        let on_outer = v.0 == 0 || v.1 == 0 || v.0 == self.nx || v.1 == self.ny;
        if on_outer {
            Some(NodeRef::Known(g(p)))
        } else {
            self.vertex_node.get(&v).map(|&id| NodeRef::Unknown(id))
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn build_spans(
        &mut self,
        edge_id: usize,
        a: Vec2,
        b: Vec2,
        va: (usize, usize),
        vb: (usize, usize),
        g: ScalarField<'_>,
        cfg: &LayoutConfig,
    ) -> Vec<Span> {
        let d = b - a;
        let len = d.length();
        // Wall crossings along the edge, as parameters in (0, 1).
        let mut cuts: Vec<f64> = self
            .obstacles
            .iter()
            .flat_map(|o| o.segments().filter_map(|s| s.ray_intersect(a, d, 0.0, 1.0)).collect::<Vec<_>>())
            .filter(|&t| t < 1.0)
            .collect();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup_by(|x, y| (*x - *y).abs() * len < cfg.wall_offset);
        let breaks: Vec<f64> = std::iter::once(0.0).chain(cuts).chain(std::iter::once(1.0)).collect();
        let dt_wall = cfg.wall_offset / len;

        let mut spans = Vec::new();
        for w in breaks.windows(2) {
            let (t0, t1) = (w[0], w[1]);
            if (t1 - t0) * len < 2.0 * cfg.wall_offset || self.in_obstacle(a + 0.5 * (t0 + t1) * d) {
                continue;
            }
            let mut end = |t: f64, at_vertex: Option<(usize, usize)>, inward: f64| -> Option<(f64, NodeRef)> {
                match at_vertex {
                    Some(v) => self.vertex_ref(v, a + t * d, g).map(|r| (t, r)),
                    None => {
                        let t = t + inward * dt_wall;
                        let id = self.push_node(Node { pos: a + t * d, owner: NodeOwner::Edge(edge_id) });
                        Some((t, NodeRef::Unknown(id)))
                    }
                }
            };
            let Some(first) = end(t0, (t0 == 0.0).then_some(va), 1.0) else { continue };
            let Some(last) = end(t1, (t1 == 1.0).then_some(vb), -1.0) else { continue };
            let mut nodes = vec![first];
            let gap = (last.0 - first.0) * len;
            let k = (gap / cfg.node_spacing).ceil().max(1.0) as usize;
            for m in 1..k {
                let t = first.0 + (last.0 - first.0) * m as f64 / k as f64;
                let id = self.push_node(Node { pos: a + t * d, owner: NodeOwner::Edge(edge_id) });
                nodes.push((t, NodeRef::Unknown(id)));
            }
            nodes.push(last);
            spans.push(Span { nodes });
        }
        spans
    }

    /// Tile block `[i0, i1, j0, j1]` of a domain.
    pub fn block_of(&self, kind: DomainKind) -> [usize; 4] {
        match kind {
            DomainKind::CoEdge(e) => {
                let ((i, j), _) = self.edge_vertices(e);
                if e < self.h_count() { [i, i + 1, j - 1, j + 1] } else { [i - 1, i + 1, j, j + 1] }
            }
            DomainKind::CoVertex(i, j) => [i - 1, i + 1, j - 1, j + 1],
            DomainKind::Tile(i, j) => [i, i + 1, j, j + 1],
            DomainKind::Block(b) => b,
        }
    }

    /// Domain whose walks give the equation for unknown `node`.
    pub fn domain_kind_of(&self, node: u32) -> DomainKind {
        match self.nodes[node as usize].owner {
            NodeOwner::Edge(e) => DomainKind::CoEdge(e),
            NodeOwner::Vertex(i, j) => DomainKind::CoVertex(i, j),
        }
    }

    /// Outline edges of a block, counter-clockwise from its lower-left corner.
    pub fn block_edges(&self, [i0, i1, j0, j1]: [usize; 4]) -> Vec<usize> {
        let mut edges = Vec::new();
        edges.extend((i0..i1).map(|i| self.h_edge(i, j0)));
        edges.extend((j0..j1).map(|j| self.v_edge(i1, j)));
        edges.extend((i0..i1).rev().map(|i| self.h_edge(i, j1)));
        edges.extend((j0..j1).rev().map(|j| self.v_edge(i0, j)));
        edges
    }

    /// Obstacles whose bounding box touches the block (closed test), in
    /// canonical order by polygon hash.
    pub fn block_obstacles(&self, [i0, i1, j0, j1]: [usize; 4]) -> Vec<(u64, &Polygon)> {
        let (lo, hi) = (self.vertex(i0, j0), self.vertex(i1, j1));
        let mut v: Vec<_> = self
            .obstacles
            .iter()
            .zip(&self.obstacle_hashes)
            .filter(|(o, _)| {
                let (olo, ohi) = o.bounds();
                olo.x <= hi.x && olo.y <= hi.y && ohi.x >= lo.x && ohi.y >= lo.y
            })
            .map(|(o, &h)| (h, o))
            .collect();
        v.sort_by_key(|&(h, _)| h);
        v
    }

    /// Local unknowns of a block in their canonical order: edges in outline
    /// order, spans and nodes in increasing `t`, first occurrence wins.
    pub fn block_unknowns(&self, edges: &[usize]) -> Vec<u32> {
        let mut seen = std::collections::HashSet::new();
        let mut unknowns = Vec::new();
        for &e in edges {
            if let EdgeKind::Interface(spans) = &self.edges[e].kind {
                for &(_, r) in spans.iter().flat_map(|s| &s.nodes) {
                    if let NodeRef::Unknown(id) = r
                        && seen.insert(id)
                    {
                        unknowns.push(id);
                    }
                }
            }
        }
        unknowns
    }

    /// Stable hash of everything a domain's walks and exit map depend on,
    /// apart from solver settings (see [`crate::cache`]). Independent of
    /// global node numbering and of obstacle order in the scene.
    pub fn domain_signature(&self, kind: DomainKind, starts: &[u32]) -> u64 {
        let block = self.block_of(kind);
        let mut h = StableHasher::default();
        h.u64(match kind {
            DomainKind::CoEdge(_) => 1,
            DomainKind::CoVertex(..) => 2,
            DomainKind::Tile(..) => 3,
            DomainKind::Block(_) => 4,
        });
        for b in block {
            h.u64(b as u64);
        }
        h.vec2(self.vertex(block[0], block[2])).vec2(self.vertex(block[1], block[3]));
        let obstacles = self.block_obstacles(block);
        h.u64(obstacles.len() as u64);
        for (oh, _) in obstacles {
            h.u64(oh);
        }
        for e in self.block_edges(block) {
            h.u64(0xED6E);
            if let EdgeKind::Interface(spans) = &self.edges[e].kind {
                for s in spans {
                    h.u64(0x5BA9);
                    for &(t, r) in &s.nodes {
                        h.f64(t);
                        match r {
                            NodeRef::Unknown(id) => h.u64(1).vec2(self.nodes[id as usize].pos),
                            NodeRef::Known(v) => h.u64(2).f64(v),
                        };
                    }
                }
            }
        }
        h.u64(starts.len() as u64);
        for &id in starts {
            h.vec2(self.nodes[id as usize].pos);
        }
        h.finish()
    }

    /// Build the walkable domain (absorbing outline + reflecting obstacles).
    pub fn domain(&self, kind: DomainKind) -> Result<Domain, SolverError> {
        let block = self.block_of(kind);
        let edges = self.block_edges(block);
        let dirichlet: Vec<_> = edges
            .iter()
            .map(|&e| wods_geom::Polyline::new(vec![self.edges[e].a, self.edges[e].b], false))
            .collect::<Result<_, _>>()?;
        let neumann: Vec<_> = self.block_obstacles(block).into_iter().map(|(_, o)| o.as_polyline().clone()).collect();
        let boundary = Boundary::new(&dirichlet, &neumann)?;
        let unknowns = self.block_unknowns(&edges);
        let global_to_local = unknowns.iter().enumerate().map(|(l, &g)| (g, l as u32)).collect();
        Ok(Domain { kind, tiles: block, boundary, edges, unknowns, global_to_local })
    }

    /// Domain whose walks give the equation for unknown `node`.
    pub fn node_domain(&self, node: u32) -> Result<Domain, SolverError> {
        self.domain(self.domain_kind_of(node))
    }

    pub fn co_edge_domain(&self, e: usize) -> Result<Domain, SolverError> {
        self.domain(DomainKind::CoEdge(e))
    }

    pub fn tile_domain(&self, i: usize, j: usize) -> Result<Domain, SolverError> {
        self.domain(DomainKind::Tile(i, j))
    }

    /// Tile containing `p` (points on shared edges go to the higher index).
    pub fn tile_of(&self, p: Vec2) -> Option<(usize, usize)> {
        if !(p.x >= self.min.x && p.y >= self.min.y && p.x <= self.max.x && p.y <= self.max.y) {
            return None;
        }
        let q = (p - self.min) / self.tile;
        Some(((q.x as usize).min(self.nx - 1), (q.y as usize).min(self.ny - 1)))
    }

    /// Interpolation weights on interface edge `e` at parameter `t`: Lagrange
    /// through the (up to) four nearest nodes of the span containing `t`, so
    /// cubic in `t` (local error O(s⁴) for node spacing `s`). Spans with fewer
    /// nodes drop to the highest degree they support. Exits that fall outside
    /// every span (within `ε` of a wall junction) hold the nearest end value.
    pub fn interpolate(&self, e: usize, t: f64) -> [(NodeRef, f64); MAX_STENCIL] {
        let EdgeKind::Interface(spans) = &self.edges[e].kind else {
            unreachable!("interpolate called on an outer edge");
        };
        let lo = |s: &Span| s.nodes[0].0;
        let hi = |s: &Span| s.nodes[s.nodes.len() - 1].0;
        let span = spans
            .iter()
            .min_by(|a, b| span_dist(t, lo(a), hi(a)).total_cmp(&span_dist(t, lo(b), hi(b))))
            .expect("an absorbed walk cannot exit on an edge with no spans");
        let n = &span.nodes;
        let mut out = [(n[0].1, 0.0); MAX_STENCIL];
        if t <= lo(span) || t >= hi(span) {
            out[0] = (if t <= lo(span) { n[0].1 } else { n[n.len() - 1].1 }, 1.0);
            return out;
        }
        let k = n.partition_point(|&(tn, _)| tn <= t); // n[k-1].t ≤ t < n[k].t
        let m = n.len().min(MAX_STENCIL);
        // Window of m nodes around the bracketing pair, shifted to stay inside the span.
        let start = k.saturating_sub(m / 2).min(n.len() - m);
        let win = &n[start..start + m];
        for (a, &(ta, ra)) in win.iter().enumerate() {
            let w = win
                .iter()
                .enumerate()
                .filter(|&(b, _)| b != a)
                .map(|(_, &(tb, _))| (t - tb) / (ta - tb))
                .product::<f64>();
            out[a] = (ra, w);
        }
        out
    }
}

fn span_dist(t: f64, lo: f64, hi: f64) -> f64 {
    if t < lo { lo - t } else if t > hi { t - hi } else { 0.0 }
}

/// [`ExitMap`] for a domain: outer edges give `g(point)`, interface edges
/// interpolate onto the domain's local unknowns.
pub struct DomainExitMap<'a> {
    pub layout: &'a Layout,
    pub domain: &'a Domain,
    pub dirichlet: ScalarField<'a>,
}

impl ExitMap for DomainExitMap<'_> {
    fn local_count(&self) -> usize {
        self.domain.unknowns.len()
    }

    fn map(&self, segment: usize, point: Vec2) -> ExitContribution {
        let e = self.domain.edges[segment];
        let edge = &self.layout.edges[e];
        if matches!(edge.kind, EdgeKind::Outer) {
            return ExitContribution::constant((self.dirichlet)(point));
        }
        let d = edge.b - edge.a;
        let t = ((point - edge.a).dot(d) / d.length_squared()).clamp(0.0, 1.0);
        let mut out = ExitContribution::constant(0.0);
        for (slot, (r, w)) in self.layout.interpolate(e, t).into_iter().enumerate() {
            match r {
                NodeRef::Known(v) => out.constant += w * v,
                NodeRef::Unknown(id) => {
                    let l = self.domain.local_of(id).expect("edge nodes of a domain's boundary are local unknowns");
                    out.nodes[slot] = (l, w);
                }
            }
        }
        out
    }
}
