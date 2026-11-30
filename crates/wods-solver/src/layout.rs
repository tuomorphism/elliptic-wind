//! Tile grid, boundary panels, collocation points and local walk domains.
//!
//! This is the discretisation of §6.1 of the paper (its Figure 10).
//!
//! # Grid and indexing
//! The outer box `[min, max]` is split into `nx × ny` equal tiles; tile
//! `(i, j)` covers `[min + (i, j)·h, min + (i+1, j+1)·h]`. Grid vertices are
//! `(i, j)` with `0 ≤ i ≤ nx`, `0 ≤ j ≤ ny`. Grid edges:
//! * horizontal `(i, j)`, `i < nx`, `j ≤ ny`: vertex `(i, j) → (i+1, j)`, id `j·nx + i`;
//! * vertical `(i, j)`, `i ≤ nx`, `j < ny`: vertex `(i, j) → (i, j+1)`,
//!   id `H + j·(nx+1) + i` with `H = nx·(ny+1)`.
//!
//! Edges on the outer box are physical Dirichlet boundary; the rest are
//! *interfaces*.
//!
//! # Panels
//! Every grid edge is cut into `B` equal **panels**, each with a collocation
//! point at its centre; panel `p` of edge `e` has global id `e·B + p`. Panels
//! are piecewise constant: a walk that exits anywhere inside a panel takes
//! that panel's value. A panel on an outer edge carries the prescribed `g` at
//! its centre; a panel on an interface carries an unknown.
//!
//! Each tile also carries `B × B` interior collocation points at the centres
//! of its `B × B` subcells, which is where the tabulated interior operator
//! reports values (paper §6.1, Algorithm 1 step 6).
//!
//! # Masking
//! A collocation point whose centre lies inside an obstacle, or closer than
//! `epsilon` to a reflecting wall, is **invalid**: no walks start there, and a
//! walk that exits on an invalid panel is remapped to the nearest valid panel
//! of the same local domain. This keeps every tabulated row a probability
//! distribution. The paper does the same (§6.2) and notes in its Appendix E
//! that masking can drop panels near fine geometric features and introduce
//! bias in the global solve; that caveat applies here unchanged.
//!
//! # Local domains
//! * **Co-edge** domain of an interface edge: the two tiles sharing it. Walks
//!   from that edge's panel centres are absorbed on the other six edges of the
//!   pair, which is what makes the edge interior to the domain and gives its
//!   panels a well-defined exit distribution (paper §5.2).
//! * **Tile** domain: one tile, whose walks tabulate the interior operator.
//!
//! Each domain's absorbing boundary is its block outline, one segment per grid
//! edge; its reflecting boundary is every obstacle whose bounding box touches
//! the block (whole polygons, so silhouettes stay correct).

use std::collections::HashMap;

use wods_geom::{Boundary, Polygon, Vec2};
use wods_mc::{ExitContribution, ExitMap, ScalarField, StartRegion};

use crate::SolverError;
use crate::cache::{StableHasher, polygon_hash};

/// What a panel contributes to a row.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PanelKind {
    /// On the outer box: the prescribed value at the panel's centre.
    Known(f64),
    /// On an interface: global unknown id.
    Unknown(u32),
    /// Masked: inside an obstacle, or within `epsilon` of a wall.
    Invalid,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Panel {
    /// Grid edge this panel belongs to.
    pub edge: usize,
    /// Index along the edge, `0..B`.
    pub index: usize,
    /// Collocation point: the panel's midpoint.
    pub centre: Vec2,
    pub kind: PanelKind,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeKind {
    Outer,
    Interface,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GridEdge {
    pub a: Vec2,
    pub b: Vec2,
    pub kind: EdgeKind,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DomainKind {
    /// The two tiles sharing interface edge `e`.
    CoEdge(usize),
    /// One tile, for the interior operator.
    Tile(usize, usize),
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
    /// Valid outline panels and what they contribute, for remapping invalid hits.
    valid: Vec<(Vec2, ExitContribution)>,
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
    /// Panels per axis, the paper's `B`: `4B` boundary panels and `B × B`
    /// interior collocation points per tile.
    pub panels: usize,
}

#[derive(Clone, Debug)]
pub struct Layout {
    pub min: Vec2,
    pub max: Vec2,
    pub nx: usize,
    pub ny: usize,
    /// Panels per axis (`B`).
    pub panels: usize,
    pub tile: Vec2,
    pub edges: Vec<GridEdge>,
    /// All panels, `edges.len() · B` of them, indexed by `edge·B + index`.
    pub panel: Vec<Panel>,
    /// Global unknown id → panel id.
    pub unknown_panel: Vec<usize>,
    epsilon: f64,
    obstacles: Vec<Polygon>,
    obstacle_hashes: Vec<u64>,
}

impl Layout {
    pub fn new(
        min: Vec2,
        max: Vec2,
        obstacles: &[Polygon],
        dirichlet: ScalarField<'_>,
        cfg: &LayoutConfig,
        epsilon: f64,
    ) -> Result<Self, SolverError> {
        if !(min.is_finite() && max.is_finite() && min.x < max.x && min.y < max.y) {
            return Err(SolverError::InvalidLayout("box must have min < max"));
        }
        if cfg.nx == 0 || cfg.ny == 0 {
            return Err(SolverError::InvalidLayout("need at least one tile per direction"));
        }
        if cfg.panels == 0 {
            return Err(SolverError::InvalidLayout("need at least one panel per axis"));
        }
        if !(epsilon > 0.0 && epsilon.is_finite()) {
            return Err(SolverError::InvalidLayout("epsilon must be positive and finite"));
        }
        for o in obstacles {
            let (lo, hi) = o.bounds();
            if !(lo.x > min.x && lo.y > min.y && hi.x < max.x && hi.y < max.y) {
                return Err(SolverError::InvalidLayout("obstacles must lie strictly inside the box"));
            }
        }
        // Counter-clockwise obstacles put the domain on the right of every wall,
        // so left normals point out of the domain.
        let obstacles: Vec<Polygon> = obstacles
            .iter()
            .map(|o| if o.signed_area() > 0.0 { Ok(o.clone()) } else { Polygon::new(o.vertices().iter().rev().copied().collect()) })
            .collect::<Result<_, _>>()?;
        let tile = (max - min) / Vec2::new(cfg.nx as f64, cfg.ny as f64);
        let mut layout = Self {
            min,
            max,
            nx: cfg.nx,
            ny: cfg.ny,
            panels: cfg.panels,
            tile,
            edges: Vec::new(),
            panel: Vec::new(),
            unknown_panel: Vec::new(),
            epsilon,
            obstacle_hashes: obstacles.iter().map(polygon_hash).collect(),
            obstacles,
        };

        let h_count = cfg.nx * (cfg.ny + 1);
        let v_count = (cfg.nx + 1) * cfg.ny;
        for id in 0..h_count + v_count {
            let ((i0, j0), (i1, j1)) = layout.edge_vertices(id);
            let (a, b) = (layout.vertex(i0, j0), layout.vertex(i1, j1));
            let outer = if id < h_count { j0 == 0 || j0 == cfg.ny } else { i0 == 0 || i0 == cfg.nx };
            layout.edges.push(GridEdge { a, b, kind: if outer { EdgeKind::Outer } else { EdgeKind::Interface } });
        }
        // Panels in edge order, so unknown ids are stable and contiguous per edge.
        for e in 0..layout.edges.len() {
            let edge = layout.edges[e];
            for p in 0..cfg.panels {
                let centre = edge.a + ((p as f64 + 0.5) / cfg.panels as f64) * (edge.b - edge.a);
                let kind = if !layout.is_valid(centre) {
                    PanelKind::Invalid
                } else if edge.kind == EdgeKind::Outer {
                    PanelKind::Known(dirichlet(centre))
                } else {
                    let id = layout.unknown_panel.len() as u32;
                    layout.unknown_panel.push(layout.panel.len());
                    PanelKind::Unknown(id)
                };
                layout.panel.push(Panel { edge: e, index: p, centre, kind });
            }
        }
        if layout.unknown_panel.is_empty() {
            return Err(SolverError::InvalidLayout("no valid interface panels; coarsen the tiling or the masking"));
        }
        Ok(layout)
    }

    /// A collocation point is usable if it is outside every obstacle and at
    /// least `epsilon` from every wall (paper §6.2). Also the rejection test
    /// for stratified walk starts, which may land anywhere in a panel.
    pub fn is_valid(&self, p: Vec2) -> bool {
        !self.in_obstacle(p) && self.wall_distance(p) >= self.epsilon
    }

    /// Distance from `p` to the nearest reflecting wall (`∞` with no obstacles).
    pub fn wall_distance(&self, p: Vec2) -> f64 {
        self.obstacles.iter().flat_map(|o| o.segments()).map(|s| (p - s.closest_point(p)).length()).fold(f64::INFINITY, f64::min)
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

    /// Panel ids of grid edge `e`, in order along it.
    pub fn edge_panels(&self, e: usize) -> std::ops::Range<usize> {
        e * self.panels..(e + 1) * self.panels
    }

    /// Which panel of edge `e` the parameter `t ∈ [0, 1]` falls in.
    pub fn panel_at(&self, e: usize, t: f64) -> usize {
        let p = (t * self.panels as f64).floor().max(0.0) as usize;
        e * self.panels + p.min(self.panels - 1)
    }

    pub fn unknown_count(&self) -> usize {
        self.unknown_panel.len()
    }

    /// Collocation point of global unknown `id`.
    pub fn unknown_position(&self, id: u32) -> Vec2 {
        self.panel[self.unknown_panel[id as usize]].centre
    }

    /// The panel of global unknown `id`, as the segment its walks start
    /// across. The paper stratifies the starts over the panel rather than
    /// taking its midpoint (§6.2).
    pub fn unknown_region(&self, id: u32) -> StartRegion {
        let panel = &self.panel[self.unknown_panel[id as usize]];
        let ((i0, j0), (i1, j1)) = self.edge_vertices(panel.edge);
        let (a, b) = (self.vertex(i0, j0), self.vertex(i1, j1));
        let (t0, t1) = (panel.index as f64 / self.panels as f64, (panel.index + 1) as f64 / self.panels as f64);
        StartRegion::Segment { a: a + t0 * (b - a), b: a + t1 * (b - a) }
    }

    /// The interface edge whose co-edge domain gives unknown `id` its equation.
    pub fn unknown_edge(&self, id: u32) -> usize {
        self.panel[self.unknown_panel[id as usize]].edge
    }

    /// Interior collocation points of tile `(i, j)`: the centres of its
    /// `B × B` subcells, with `None` for masked ones. Row-major from the
    /// bottom row, matching the tabulated operator's row order.
    /// These stay single points, not panels. An interior point is a place the
    /// solution is *evaluated*, not an unknown of the discretisation, and the
    /// velocity is central differences between neighbours, which needs point
    /// values rather than cell averages. Only the interface panels, which do
    /// carry unknowns, get the stratified treatment of §6.2.
    pub fn interior_points(&self, i: usize, j: usize) -> Vec<Option<Vec2>> {
        let lo = self.vertex(i, j);
        let cell = self.tile / self.panels as f64;
        (0..self.panels * self.panels)
            .map(|k| {
                let (a, b) = (k % self.panels, k / self.panels);
                let p = lo + Vec2::new(a as f64 + 0.5, b as f64 + 0.5) * cell;
                self.is_valid(p).then_some(p)
            })
            .collect()
    }

    /// Tile block `[i0, i1, j0, j1]` of a domain.
    pub fn block_of(&self, kind: DomainKind) -> [usize; 4] {
        match kind {
            DomainKind::CoEdge(e) => {
                let ((i, j), _) = self.edge_vertices(e);
                if e < self.h_count() { [i, i + 1, j - 1, j + 1] } else { [i - 1, i + 1, j, j + 1] }
            }
            DomainKind::Tile(i, j) => [i, i + 1, j, j + 1],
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

    /// Local unknowns of a block's outline, in canonical order: edges in
    /// outline order, panels in order along each edge.
    pub fn block_unknowns(&self, edges: &[usize]) -> Vec<u32> {
        let mut unknowns = Vec::new();
        for &e in edges {
            for p in self.edge_panels(e) {
                if let PanelKind::Unknown(id) = self.panel[p].kind {
                    unknowns.push(id);
                }
            }
        }
        unknowns
    }

    /// Stable hash of everything a domain's walks and exit map depend on,
    /// apart from solver settings (see [`crate::cache`]). Independent of
    /// global unknown numbering and of obstacle order in the scene.
    pub fn domain_signature(&self, kind: DomainKind, starts: &[Vec2]) -> u64 {
        let block = self.block_of(kind);
        let mut h = StableHasher::default();
        h.u64(match kind {
            DomainKind::CoEdge(_) => 1,
            DomainKind::Tile(..) => 3,
        });
        for b in block {
            h.u64(b as u64);
        }
        h.vec2(self.vertex(block[0], block[2])).vec2(self.vertex(block[1], block[3]));
        h.u64(self.panels as u64);
        let obstacles = self.block_obstacles(block);
        h.u64(obstacles.len() as u64);
        for (oh, _) in obstacles {
            h.u64(oh);
        }
        for e in self.block_edges(block) {
            h.u64(0xED6E);
            for p in self.edge_panels(e) {
                match self.panel[p].kind {
                    PanelKind::Known(v) => h.u64(1).f64(v),
                    PanelKind::Unknown(_) => h.u64(2),
                    PanelKind::Invalid => h.u64(3),
                };
            }
        }
        h.u64(starts.len() as u64);
        for &p in starts {
            h.vec2(p);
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
        let global_to_local: HashMap<u32, u32> = unknowns.iter().enumerate().map(|(l, &g)| (g, l as u32)).collect();
        // Valid outline panels, for remapping hits that land on a masked one.
        let valid = edges
            .iter()
            .flat_map(|&e| self.edge_panels(e))
            .filter_map(|p| match self.panel[p].kind {
                PanelKind::Unknown(id) => Some((self.panel[p].centre, ExitContribution::Unknown(global_to_local[&id]))),
                PanelKind::Known(v) => Some((self.panel[p].centre, ExitContribution::Known(v))),
                PanelKind::Invalid => None,
            })
            .collect();
        Ok(Domain { kind, tiles: block, boundary, edges, unknowns, valid, global_to_local })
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
}

/// [`ExitMap`] for a domain: bins an exit into the panel containing it. Hits
/// on a masked panel are remapped to the nearest valid panel of the same
/// outline, so the row stays a probability distribution (paper §6.2).
pub struct DomainExitMap<'a> {
    pub layout: &'a Layout,
    pub domain: &'a Domain,
}

impl ExitMap for DomainExitMap<'_> {
    fn local_count(&self) -> usize {
        self.domain.unknowns.len()
    }

    fn map(&self, segment: usize, point: Vec2) -> ExitContribution {
        let e = self.domain.edges[segment];
        let edge = &self.layout.edges[e];
        let d = edge.b - edge.a;
        let t = ((point - edge.a).dot(d) / d.length_squared()).clamp(0.0, 1.0);
        let panel = &self.layout.panel[self.layout.panel_at(e, t)];
        match panel.kind {
            PanelKind::Known(v) => ExitContribution::Known(v),
            PanelKind::Unknown(id) => {
                ExitContribution::Unknown(self.domain.local_of(id).expect("outline panels of a domain are its local unknowns"))
            }
            // Masked: take the nearest valid panel of this outline instead.
            PanelKind::Invalid => {
                self.domain
                    .valid
                    .iter()
                    .min_by(|a, b| (a.0 - point).length_squared().total_cmp(&(b.0 - point).length_squared()))
                    .expect("every domain outline keeps at least one valid panel")
                    .1
            }
        }
    }
}
