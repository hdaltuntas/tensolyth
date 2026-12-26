//! The active ground as triangles for drawing contours, and its edges.

use crate::contact_audit::chains;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use tensolyth_core::ElemType;
use tensolyth_model::Mesh;

/// Triangles and edges of the active elements.
///
/// Vertices are the nodes of the mesh followed by the centers of its quadrilaterals.
pub struct Surface {
    pub regions: Vec<i32>,
    /// Corners and region of each triangle.
    pub triangles: Vec<([usize; 3], i32)>,
    centers: Vec<Vec<usize>>,
    /// Nodes along each edge.
    pub edges: Vec<Vec<usize>>,
}

impl Surface {
    /// Regions of the mesh that are active, for telling whether faces still fit.
    pub fn active(mesh: &Mesh, active: impl Fn(i32) -> bool) -> Vec<i32> {
        let regions = mesh.continuum_blocks().filter_map(|(_, b)| b.region);
        let set: BTreeSet<i32> = regions.filter(|&r| active(r)).collect();
        set.into_iter().collect()
    }

    pub fn new(mesh: &Mesh, regions: Vec<i32>) -> Self {
        let mut triangles = Vec::new();
        let mut centers = Vec::new();
        let mut edges = BTreeSet::new();
        for (_, b) in mesh.continuum_blocks() {
            let Some(region) = b.region.filter(|r| regions.contains(r)) else { continue };
            let nc = corner_count(b.etype);
            for e in 0..b.ne() {
                let el = b.elem(e);
                // Nodes around the element, with those on its edges in between.
                let ring: Vec<usize> = if b.etype.is_quadratic() {
                    (0..nc).flat_map(|i| [el[i], el[nc + i]]).collect()
                } else {
                    el[..nc].to_vec()
                };
                let next = |i: usize| ring[(i + 1) % ring.len()];
                match b.etype {
                    ElemType::T6 => {
                        let [a, ab, b, bc, c, ca] = ring[..] else { continue };
                        let parts = [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]];
                        triangles.extend(parts.map(|t| (t, region)));
                    }
                    ElemType::Q4 | ElemType::Q8 => {
                        let center = mesh.nn() + centers.len();
                        centers.push(el.to_vec());
                        let fan = (0..ring.len()).map(|i| ([center, ring[i], next(i)], region));
                        triangles.extend(fan);
                    }
                    _ => triangles.push(([ring[0], ring[1], ring[2]], region)),
                }
                let step = ring.len() / nc;
                edges.extend((0..nc).map(|i| {
                    let mut edge: Vec<usize> =
                        (0..=step).map(|k| ring[(i * step + k) % ring.len()]).collect();
                    // Elements on both sides give the same edge.
                    if edge[0] > edge[step] {
                        edge.reverse();
                    }
                    edge
                }));
            }
        }
        Self { regions, triangles, centers, edges: edges.into_iter().collect() }
    }

    /// Append what the shape functions give at the centers of the quadrilaterals.
    pub fn with_centers<T: Copy>(&self, nodal: &[T], sum: impl Fn(&[(T, f64)]) -> T) -> Vec<T> {
        let mut all = nodal.to_vec();
        all.extend(self.centers.iter().map(|el| {
            let weight = |i: usize| match (el.len(), i) {
                (4, _) => 0.25,
                (_, 0..=3) => -0.25,
                _ => 0.5,
            };
            let terms: Vec<_> =
                el.iter().enumerate().map(|(i, &n)| (nodal[n], weight(i))).collect();
            sum(&terms)
        }));
        all
    }

    pub fn nodes(&self) -> impl Iterator<Item = usize> + '_ {
        self.edges.iter().flatten().copied()
    }

    /// Values at all vertices, with the centers of quadrilaterals.
    pub fn values(&self, nodal: &[f64]) -> Vec<f64> {
        self.with_centers(nodal, |terms| terms.iter().map(|(v, w)| v * w).sum())
    }

    /// Positions of all vertices, with the centers of quadrilaterals.
    pub fn positions(&self, nodes: &[[f64; 2]]) -> Vec<[f64; 2]> {
        self.with_centers(nodes, |terms| [0, 1].map(|k| terms.iter().map(|(p, w)| p[k] * w).sum()))
    }
}

/// A place on the side of a triangle: from one corner to another, and how far.
pub type OnSide = (usize, usize, f64);

/// Where a triangle with these values at its corners passes a level.
pub fn crossing(v: [f64; 3], level: f64) -> Option<[OnSide; 2]> {
    let mut ends = Vec::with_capacity(2);
    for (i, j) in [(0, 1), (1, 2), (2, 0)] {
        if (v[i] >= level) != (v[j] >= level) {
            ends.push((i, j, (level - v[i]) / (v[j] - v[i])));
        }
    }
    ends.try_into().ok()
}

/// All passages of a triangle through the given levels; none if it lacks a value.
pub fn level_crossings(v: [f64; 3], levels: &[f64]) -> Vec<(usize, [OnSide; 2])> {
    if v.iter().any(|v| !v.is_finite()) {
        return Vec::new();
    }
    let passed = |(k, &level): (usize, &f64)| Some((k, crossing(v, level)?));
    levels.iter().enumerate().filter_map(passed).collect()
}

pub type Range = (f64, f64);

/// Put a range in order and give the range of a uniform field some width.
pub fn widen((a, b): Range) -> Range {
    let (lo, hi) = (a.min(b), a.max(b));
    let size = lo.abs().max(hi.abs());
    if size == 0.0 {
        (0.0, 1.0)
    } else if hi - lo > 1e-9 * size {
        (lo, hi)
    } else {
        (lo - 0.5 * size, hi + 0.5 * size)
    }
}

/// A value of the scale with the digits that its range calls for.
pub fn scale_number(value: f64, (lo, hi): Range) -> String {
    let size = lo.abs().max(hi.abs());
    if !(0.1..1e5).contains(&size) {
        return format!("{value:.2e}");
    }
    let decimals = (3.0 - (hi - lo).log10().floor()).clamp(0.0, 6.0) as usize;
    let text = format!("{value:.decimals$}");
    // Rounding must not leave a "-0.00".
    match text.strip_prefix('-') {
        Some(rest) if rest.chars().all(|c| c == '0' || c == '.') => rest.into(),
        _ => text,
    }
}

/// Lowest and highest of the values that exist.
pub fn value_range(values: impl IntoIterator<Item = f64>) -> Option<Range> {
    let known = values.into_iter().filter(|v| v.is_finite());
    known
        .fold(None, |r: Option<Range>, v| Some(r.map_or((v, v), |(lo, hi)| (lo.min(v), hi.max(v)))))
}

fn corner_count(etype: ElemType) -> usize {
    if matches!(etype, ElemType::Q4 | ElemType::Q8) {
        4
    } else {
        3
    }
}

/// An edge of the active ground.
pub struct BorderEdge {
    /// Nodes from end to end, with the ground on the left.
    pub nodes: Vec<usize>,
    /// Whether the ground on the other side is active too, but of another region.
    pub inner: bool,
    /// Whether the ground on the other side has been excavated or is a void.
    pub excavated: bool,
}

/// Edges of the active ground and between its regions. Sides of an interface touch each other,
/// so they are no edge of the ground.
pub fn borders(mesh: &Mesh, active: &BTreeSet<i32>) -> Vec<BorderEdge> {
    #[derive(Default)]
    struct Sides {
        active: Vec<(Vec<usize>, i32)>,
        inactive: bool,
    }
    let mut points: HashMap<[i64; 2], usize> = HashMap::new();
    let mut point = |n: usize| {
        let key = mesh.coords[n].map(|v| (v * 1e6).round() as i64);
        let next = points.len();
        *points.entry(key).or_insert(next)
    };
    let mut edges: BTreeMap<[usize; 2], Sides> = BTreeMap::new();
    for (_, b) in mesh.continuum_blocks() {
        let Some(region) = b.region else { continue };
        let nc = corner_count(b.etype);
        for el in b.conn.chunks(b.nen()) {
            for i in 0..nc {
                let (p, q) = (el[i], el[(i + 1) % nc]);
                let mut key = [point(p), point(q)];
                key.sort_unstable();
                let sides = edges.entry(key).or_default();
                if active.contains(&region) {
                    let mut nodes = vec![p, q];
                    if b.etype.is_quadratic() {
                        nodes.insert(1, el[nc + i]);
                    }
                    sides.active.push((nodes, region));
                } else {
                    sides.inactive = true;
                }
            }
        }
    }
    let mut out = Vec::new();
    for s in edges.into_values() {
        let inner = match s.active[..] {
            [_] => false,
            [(_, a), (_, b)] if a != b => true,
            _ => continue,
        };
        let nodes = s.active.into_iter().next().map(|(n, _)| n).unwrap_or_default();
        out.push(BorderEdge { nodes, inner, excavated: s.inactive && !inner });
    }
    // Holes run clockwise, as the ground is on the left.
    let outer: Vec<usize> = (0..out.len()).filter(|&i| !out[i].inner).collect();
    let ends: Vec<[usize; 2]> = outer.iter().map(|&i| edge_ends(&out[i], &mut point)).collect();
    for chain in chains(&ends) {
        let closed = ends[chain[0]][0] == ends[chain[chain.len() - 1]][1];
        let origin = mesh.coords[out[outer[chain[0]]].nodes[0]];
        let twice_area = |i: &usize| {
            let e = &out[outer[*i]].nodes;
            let p = mesh.coords[e[0]];
            let q = mesh.coords[e[e.len() - 1]];
            (p[0] - origin[0]) * (q[1] - origin[1]) - (q[0] - origin[0]) * (p[1] - origin[1])
        };
        if closed && chain.iter().map(twice_area).sum::<f64>() < 0.0 {
            chain.iter().for_each(|&i| out[outer[i]].excavated = true);
        }
    }
    out
}

fn edge_ends(e: &BorderEdge, mut point: impl FnMut(usize) -> usize) -> [usize; 2] {
    [point(e.nodes[0]), point(e.nodes[e.nodes.len() - 1])]
}

/// Outlines of the excavations and voids in the active ground, each from end to end. Closed ones
/// end where they begin.
pub fn excavation_outlines(mesh: &Mesh, active: &BTreeSet<i32>) -> Vec<Vec<[f64; 2]>> {
    let edges: Vec<BorderEdge> =
        borders(mesh, active).into_iter().filter(|e| e.excavated).collect();
    let mut points: HashMap<[i64; 2], usize> = HashMap::new();
    let mut point = |n: usize| {
        let key = mesh.coords[n].map(|v| (v * 1e6).round() as i64);
        let next = points.len();
        *points.entry(key).or_insert(next)
    };
    let ends: Vec<[usize; 2]> = edges.iter().map(|e| edge_ends(e, &mut point)).collect();
    let outline = |chain: Vec<usize>| {
        let mut line: Vec<[f64; 2]> = vec![mesh.coords[edges[chain[0]].nodes[0]]];
        for i in chain {
            line.extend(edges[i].nodes[1..].iter().map(|&n| mesh.coords[n]));
        }
        line
    };
    chains(&ends).into_iter().map(outline).collect()
}
