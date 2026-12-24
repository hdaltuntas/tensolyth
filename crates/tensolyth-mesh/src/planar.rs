//! Planar arrangement (PSLG + half-edge face extraction) of arbitrary boundary segments.
//!
//! Input segments may cross, touch in T-junctions, or overlap collinearly. They are split into a
//! conforming planar graph whose minimal closed faces are the regions a mesh can be assigned to.

use crate::mesher::{point_in_polygon, polygon_signed_area};
use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{Result, TensoLythError};

/// Splitting normally settles in two or three passes; more means the input is degenerate at `tol`.
const MAX_SPLIT_PASSES: usize = 32;

/// Minimal closed face of a `PlanarArrangement`.
#[derive(Debug, Clone, PartialEq)]
pub struct PlanarFace {
    /// Outer boundary, counter-clockwise.
    pub outline: Vec<[f64; 2]>,
    /// Boundaries of disconnected geometry inside the face, clockwise.
    pub holes: Vec<Vec<[f64; 2]>>,
    /// Net area (outline minus holes).
    pub area: f64,
    /// Point well inside the face, usable as a region seed.
    pub seed: [f64; 2],
}

impl PlanarFace {
    pub fn contains(&self, pt: [f64; 2]) -> bool {
        point_in_polygon(pt, &self.outline) && !self.holes.iter().any(|h| point_in_polygon(pt, h))
    }

    /// Triangles covering the face exactly, for drawing it filled.
    pub fn triangulate(&self) -> Result<Vec<[[f64; 2]; 3]>> {
        let mut cdt = ConstrainedDelaunayTriangulation::<Point2<f64>>::new();
        for lp in std::iter::once(&self.outline).chain(&self.holes) {
            let handles = lp
                .iter()
                .map(|p| {
                    cdt.insert(Point2::new(p[0], p[1])).map_err(|e| {
                        TensoLythError::Mesh(format!("face triangulation failed: {e}"))
                    })
                })
                .collect::<Result<Vec<_>>>()?;
            for (i, &a) in handles.iter().enumerate() {
                cdt.add_constraint_and_split(a, handles[(i + 1) % handles.len()], |p| p);
            }
        }
        Ok(cdt
            .inner_faces()
            .map(|f| f.positions().map(|p| [p.x, p.y]))
            .filter(|t| {
                self.contains([
                    (t[0][0] + t[1][0] + t[2][0]) / 3.0,
                    (t[0][1] + t[1][1] + t[2][1]) / 3.0,
                ])
            })
            .collect())
    }
}

/// Conforming planar subdivision of a set of segments.
#[derive(Debug, Clone, Default)]
pub struct PlanarArrangement {
    pub nodes: Vec<[f64; 2]>,
    /// Unique undirected edges `(min, max)`; they only meet at shared nodes.
    pub edges: Vec<(usize, usize)>,
    /// For each input segment, boundaries before embedded ones, its node path from start to end
    /// (one node if degenerate).
    pub chains: Vec<Vec<usize>>,
    pub faces: Vec<PlanarFace>,
}

impl PlanarArrangement {
    /// Build the arrangement of `boundaries`, `embedded` segments, and isolated `points`. Embedded
    /// segments are part of the graph but do not bound faces. Vertices closer than `tol` are merged,
    /// and vertices closer than `tol` to a segment split it.
    pub fn build(
        boundaries: &[([f64; 2], [f64; 2])],
        embedded: &[([f64; 2], [f64; 2])],
        points: &[[f64; 2]],
        tol: f64,
    ) -> Result<Self> {
        if !tol.is_finite() || tol <= 0.0 {
            return Err(TensoLythError::Mesh(
                "planar arrangement tolerance must be finite and positive".into(),
            ));
        }
        let segments = || boundaries.iter().chain(embedded);
        let all_pts = segments().flat_map(|(a, b)| [a, b]).chain(points);
        if all_pts.into_iter().flatten().any(|v| !v.is_finite()) {
            return Err(TensoLythError::Mesh(
                "domain geometry contains non-finite coordinates".into(),
            ));
        }

        let mut nodes = Vec::new();
        let mut chains: Vec<Vec<usize>> = segments()
            .map(|&(a, b)| {
                let (na, nb) = (node_at(&mut nodes, a, tol), node_at(&mut nodes, b, tol));
                if na == nb {
                    vec![na]
                } else {
                    vec![na, nb]
                }
            })
            .collect();
        for &p in points {
            node_at(&mut nodes, p, tol);
        }

        let mut settled = false;
        for _ in 0..MAX_SPLIT_PASSES {
            let links = unique_links(&chains);
            insert_crossings(&mut nodes, &links, tol);
            let splits = nodes_on_links(&nodes, &links, tol);
            if splits.is_empty() {
                settled = true;
                break;
            }
            for chain in &mut chains {
                *chain = split_chain(chain, &splits);
            }
        }
        if !settled {
            return Err(TensoLythError::Mesh(
                "boundary lines could not be resolved into a planar graph; \
                 check for near-coincident geometry"
                    .into(),
            ));
        }

        let edges = unique_links(&chains);
        let faces = extract_faces(&nodes, &unique_links(&chains[..boundaries.len()]), tol);
        Ok(Self {
            nodes,
            edges,
            chains,
            faces,
        })
    }

    /// Index of the face containing `pt`, or `None` outside every closed boundary.
    pub fn locate(&self, pt: [f64; 2]) -> Option<usize> {
        self.faces.iter().position(|f| f.contains(pt))
    }
}

fn dist(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn ordered(i: usize, j: usize) -> (usize, usize) {
    (i.min(j), i.max(j))
}

/// Nearest existing node within `tol` of `p`, or a new node at `p`.
fn node_at(nodes: &mut Vec<[f64; 2]>, p: [f64; 2], tol: f64) -> usize {
    let nearest = nodes
        .iter()
        .enumerate()
        .map(|(i, &q)| (i, dist(p, q)))
        .filter(|&(_, d)| d <= tol)
        .min_by(|a, b| a.1.total_cmp(&b.1));
    match nearest {
        Some((i, _)) => i,
        None => {
            nodes.push(p);
            nodes.len() - 1
        }
    }
}

fn unique_links(chains: &[Vec<usize>]) -> Vec<(usize, usize)> {
    let set: BTreeSet<(usize, usize)> = chains
        .iter()
        .flat_map(|c| c.windows(2).map(|w| ordered(w[0], w[1])))
        .collect();
    set.into_iter().collect()
}

/// Add a node at every crossing of two links. Touching and collinear links need no crossing node:
/// one of their end nodes lies on the other link and splits it in `nodes_on_links`.
fn insert_crossings(nodes: &mut Vec<[f64; 2]>, links: &[(usize, usize)], tol: f64) {
    let boxes: Vec<[f64; 4]> = links
        .iter()
        .map(|&(i, j)| {
            let (a, b) = (nodes[i], nodes[j]);
            [
                a[0].min(b[0]),
                a[1].min(b[1]),
                a[0].max(b[0]),
                a[1].max(b[1]),
            ]
        })
        .collect();
    for (m, &(i, j)) in links.iter().enumerate() {
        for (n, &(k, l)) in links.iter().enumerate().skip(m + 1) {
            let (p, q) = (&boxes[m], &boxes[n]);
            if p[0] > q[2] || q[0] > p[2] || p[1] > q[3] || q[1] > p[3] {
                continue;
            }
            if i == k || i == l || j == k || j == l {
                continue;
            }
            if let Some(x) = crossing(nodes[i], nodes[j], nodes[k], nodes[l]) {
                node_at(nodes, x, tol);
            }
        }
    }
}

fn crossing(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> Option<[f64; 2]> {
    let r = [b[0] - a[0], b[1] - a[1]];
    let s = [d[0] - c[0], d[1] - c[1]];
    let ac = [c[0] - a[0], c[1] - a[1]];
    let det = r[0] * s[1] - r[1] * s[0];
    if det.abs() <= 1e-12 * r[0].hypot(r[1]) * s[0].hypot(s[1]) {
        return None;
    }
    let t = (ac[0] * s[1] - ac[1] * s[0]) / det;
    let u = (ac[0] * r[1] - ac[1] * r[0]) / det;
    ((0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u))
        .then(|| [a[0] + t * r[0], a[1] + t * r[1]])
}

/// Nodes lying on the interior of each link, ordered from the link's first to second node.
fn nodes_on_links(
    nodes: &[[f64; 2]],
    links: &[(usize, usize)],
    tol: f64,
) -> BTreeMap<(usize, usize), Vec<usize>> {
    let mut out = BTreeMap::new();
    for &(i, j) in links {
        let (a, b) = (nodes[i], nodes[j]);
        let len = dist(a, b);
        let dir = [(b[0] - a[0]) / len, (b[1] - a[1]) / len];
        let mut hits: Vec<(f64, usize)> = Vec::new();
        for (k, p) in nodes.iter().enumerate() {
            if k == i || k == j {
                continue;
            }
            let ap = [p[0] - a[0], p[1] - a[1]];
            let along = ap[0] * dir[0] + ap[1] * dir[1];
            let across = ap[0] * dir[1] - ap[1] * dir[0];
            if along > 0.0 && along < len && across.abs() <= tol {
                hits.push((along, k));
            }
        }
        if !hits.is_empty() {
            hits.sort_by(|x, y| x.0.total_cmp(&y.0));
            out.insert((i, j), hits.into_iter().map(|(_, k)| k).collect());
        }
    }
    out
}

fn split_chain(chain: &[usize], splits: &BTreeMap<(usize, usize), Vec<usize>>) -> Vec<usize> {
    let mut out = vec![chain[0]];
    for w in chain.windows(2) {
        if let Some(mid) = splits.get(&ordered(w[0], w[1])) {
            if w[0] < w[1] {
                out.extend(mid.iter());
            } else {
                out.extend(mid.iter().rev());
            }
        }
        out.push(w[1]);
    }
    out
}

/// Trace half-edge loops and nest them into faces.
fn extract_faces(nodes: &[[f64; 2]], edges: &[(usize, usize)], tol: f64) -> Vec<PlanarFace> {
    let edges = prune_dangling(nodes.len(), edges);

    // Half-edge `2e` runs along edge `e`, `2e + 1` against it, so `h ^ 1` is the twin of `h`.
    let origin = |h: usize| if h % 2 == 0 { edges[h / 2].0 } else { edges[h / 2].1 };
    let angle = |h: usize| {
        let (a, b) = (nodes[origin(h)], nodes[origin(h ^ 1)]);
        (b[1] - a[1]).atan2(b[0] - a[0])
    };
    let mut outgoing: Vec<Vec<usize>> = vec![Vec::new(); nodes.len()];
    for h in 0..2 * edges.len() {
        outgoing[origin(h)].push(h);
    }
    for around in &mut outgoing {
        around.sort_by(|&g, &h| angle(g).total_cmp(&angle(h)));
    }
    // Turning clockwise from the twin keeps the traversed face on the left.
    let mut next = vec![0usize; 2 * edges.len()];
    for around in &outgoing {
        for (pos, &h) in around.iter().enumerate() {
            next[h ^ 1] = around[(pos + around.len() - 1) % around.len()];
        }
    }

    let mut visited = vec![false; next.len()];
    let mut outer: Vec<(Vec<usize>, Vec<[f64; 2]>, f64)> = Vec::new();
    let mut inner: Vec<(Vec<usize>, Vec<[f64; 2]>, f64)> = Vec::new();
    for start in 0..next.len() {
        if visited[start] {
            continue;
        }
        let mut ids = Vec::new();
        let mut h = start;
        while !visited[h] {
            visited[h] = true;
            ids.push(origin(h));
            h = next[h];
        }
        let pts: Vec<[f64; 2]> = ids.iter().map(|&n| nodes[n]).collect();
        let area = polygon_signed_area(&pts);
        if area > tol * tol {
            outer.push((ids, pts, area));
        } else {
            inner.push((ids, pts, area));
        }
    }

    let mut holes: Vec<Vec<Vec<[f64; 2]>>> = vec![Vec::new(); outer.len()];
    let mut net: Vec<f64> = outer.iter().map(|l| l.2).collect();
    for (ids, pts, area) in inner {
        // The lowest-left node is on the outside of its connected component, so no loop of the
        // same component encloses it.
        let Some(&probe) = ids.iter().min_by(|&&a, &&b| {
            let (p, q) = (nodes[a], nodes[b]);
            p[0].total_cmp(&q[0]).then(p[1].total_cmp(&q[1]))
        }) else {
            continue;
        };
        let parent = outer
            .iter()
            .enumerate()
            .filter(|(_, l)| !l.0.contains(&probe) && point_in_polygon(nodes[probe], &l.1))
            .min_by(|(_, a), (_, b)| a.2.total_cmp(&b.2));
        if let Some((f, _)) = parent {
            net[f] += area;
            holes[f].push(pts);
        }
    }

    outer
        .into_iter()
        .zip(holes)
        .zip(net)
        .map(|(((_, outline, _), holes), area)| {
            let seed = interior_point(&outline, &holes);
            PlanarFace {
                outline,
                holes,
                area,
                seed,
            }
        })
        .collect()
}

/// Drop edges that lead to a dead end; they cannot bound a face.
fn prune_dangling(nn: usize, edges: &[(usize, usize)]) -> Vec<(usize, usize)> {
    let mut kept = edges.to_vec();
    loop {
        let mut degree = vec![0usize; nn];
        for &(i, j) in &kept {
            degree[i] += 1;
            degree[j] += 1;
        }
        let before = kept.len();
        kept.retain(|&(i, j)| degree[i] > 1 && degree[j] > 1);
        if kept.len() == before {
            return kept;
        }
    }
}

/// Centre of the roomiest horizontal span between consecutive vertex levels.
fn interior_point(outline: &[[f64; 2]], holes: &[Vec<[f64; 2]>]) -> [f64; 2] {
    let loops = || std::iter::once(outline).chain(holes.iter().map(Vec::as_slice));
    let mut levels: Vec<f64> = loops().flatten().map(|p| p[1]).collect();
    levels.sort_by(f64::total_cmp);
    levels.dedup();

    let mut best = (0.0, outline[0]);
    for band in levels.windows(2) {
        let y = 0.5 * (band[0] + band[1]);
        let mut xs: Vec<f64> = Vec::new();
        for lp in loops() {
            for (i, a) in lp.iter().enumerate() {
                let b = lp[(i + 1) % lp.len()];
                if (a[1] > y) != (b[1] > y) {
                    xs.push(a[0] + (y - a[1]) / (b[1] - a[1]) * (b[0] - a[0]));
                }
            }
        }
        xs.sort_by(f64::total_cmp);
        for span in xs.chunks_exact(2) {
            let room = (span[1] - span[0]).min(band[1] - band[0]);
            if room > best.0 {
                best = (room, [0.5 * (span[0] + span[1]), y]);
            }
        }
    }
    best.1
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOL: f64 = 1e-6;

    fn closed(pts: &[[f64; 2]]) -> Vec<([f64; 2], [f64; 2])> {
        (0..pts.len())
            .map(|i| (pts[i], pts[(i + 1) % pts.len()]))
            .collect()
    }

    fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<([f64; 2], [f64; 2])> {
        closed(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
    }

    fn sorted_areas(arr: &PlanarArrangement) -> Vec<f64> {
        let mut a: Vec<f64> = arr.faces.iter().map(|f| f.area).collect();
        a.sort_by(f64::total_cmp);
        a
    }

    fn assert_areas(arr: &PlanarArrangement, expected: &[f64]) {
        let got = sorted_areas(arr);
        assert_eq!(got.len(), expected.len(), "areas {got:?} != {expected:?}");
        for (g, e) in got.iter().zip(expected) {
            assert!((g - e).abs() < 1e-4, "areas {got:?} != {expected:?}");
        }
        for (i, f) in arr.faces.iter().enumerate() {
            assert_eq!(arr.locate(f.seed), Some(i), "seed of face {i} is not inside it");
        }
    }

    #[test]
    fn crossing_lines_split_a_rectangle_into_four_faces() {
        let mut segs = rect(0.0, 0.0, 10.0, 6.0);
        // Lines overshoot the rectangle; the overhang must not create faces.
        segs.push(([-1.0, 2.0], [11.0, 2.0]));
        segs.push(([4.0, 7.0], [4.0, -1.0]));
        let arr = PlanarArrangement::build(&segs, &[], &[], TOL).unwrap();
        assert_areas(&arr, &[8.0, 12.0, 16.0, 24.0]);
        assert_eq!(arr.locate([-0.5, 2.0]), None);
    }

    #[test]
    fn t_junction_within_tolerance_closes_the_face() {
        // The line stops just short of a sloping edge that has no representable midpoint.
        let mut segs = closed(&[[0.0, 0.0], [9.0, 0.0], [7.0, 3.0], [0.0, 3.0]]);
        let on_edge = [9.0 - 2.0 / 3.0, 1.0];
        segs.push(([0.0, 1.0], [on_edge[0] - 0.5 * TOL, on_edge[1]]));
        let arr = PlanarArrangement::build(&segs, &[], &[], TOL).unwrap();
        assert_eq!(arr.faces.len(), 2);
        assert_eq!(arr.chains[1].len(), 3, "sloping edge should be split once");
    }

    #[test]
    fn dead_end_line_does_not_split_a_face() {
        let mut segs = rect(0.0, 0.0, 10.0, 10.0);
        segs.push(([5.0, 10.0], [5.0, 4.0]));
        let arr = PlanarArrangement::build(&segs, &[], &[], TOL).unwrap();
        assert_areas(&arr, &[100.0]);
        assert_eq!(arr.edges.len(), 6);
    }

    #[test]
    fn embedded_line_is_in_the_graph_but_does_not_split_a_face() {
        let segs = rect(0.0, 0.0, 10.0, 10.0);
        let across = [([0.0, 5.0], [10.0, 5.0])];
        let arr = PlanarArrangement::build(&segs, &across, &[], TOL).unwrap();
        assert_areas(&arr, &[100.0]);
        assert_eq!(arr.edges.len(), 7);
        assert_eq!(arr.chains[1].len(), 3, "the boundary has a node where the line meets it");
    }

    #[test]
    fn overlapping_and_nested_boundaries() {
        // Partial overlap: two rectangles sharing a 2 x 2 corner.
        let mut segs = rect(0.0, 0.0, 4.0, 4.0);
        segs.extend(rect(2.0, 2.0, 7.0, 6.0));
        let arr = PlanarArrangement::build(&segs, &[], &[], TOL).unwrap();
        assert_areas(&arr, &[4.0, 12.0, 16.0]);

        // Collinear overlap of different length: the shared edge appears once.
        let mut segs = rect(0.0, 0.0, 4.0, 4.0);
        segs.extend(rect(4.0, 1.0, 6.0, 3.0));
        let arr = PlanarArrangement::build(&segs, &[], &[], TOL).unwrap();
        assert_areas(&arr, &[4.0, 16.0]);
        assert_eq!(arr.edges.len(), 9);

        // Nesting two deep: each ring excludes only what is directly inside it.
        let mut segs = rect(0.0, 0.0, 10.0, 10.0);
        segs.extend(rect(2.0, 2.0, 8.0, 8.0));
        segs.extend(rect(4.0, 4.0, 6.0, 6.0));
        let arr = PlanarArrangement::build(&segs, &[], &[], TOL).unwrap();
        assert_areas(&arr, &[4.0, 32.0, 64.0]);
    }

    #[test]
    fn triangulation_covers_concave_faces_and_skips_holes() {
        let mut segs = closed(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 8.0],
            [6.0, 8.0],
            [6.0, 5.0],
            [0.0, 5.0],
        ]);
        segs.extend(rect(1.0, 1.0, 3.0, 3.0));
        let arr = PlanarArrangement::build(&segs, &[], &[], TOL).unwrap();
        assert_areas(&arr, &[4.0, 58.0]);
        for face in &arr.faces {
            let covered: f64 = face
                .triangulate()
                .unwrap()
                .iter()
                .map(|t| polygon_signed_area(t).abs())
                .sum();
            assert!((covered - face.area).abs() < 1e-9);
        }
    }

    #[test]
    fn survey_coordinates_keep_the_same_topology() {
        let (e, n) = (4_512_345.25, 687_654.5);
        let mut segs = rect(e, n, e + 10.0, n + 6.0);
        segs.push(([e, n + 2.0], [e + 10.0, n + 3.0]));
        segs.push(([e + 3.0, n + 6.0], [e + 7.0, n]));
        let arr = PlanarArrangement::build(&segs, &[], &[], TOL).unwrap();
        assert_eq!(arr.faces.len(), 4);
        assert!((sorted_areas(&arr).iter().sum::<f64>() - 60.0).abs() < 1e-4);
    }

    #[test]
    fn isolated_point_near_an_edge_becomes_a_node_of_it() {
        let segs = rect(0.0, 0.0, 4.0, 4.0);
        let arr = PlanarArrangement::build(&segs, &[], &[[2.0, 0.5 * TOL], [1.0, 1.0]], TOL).unwrap();
        assert_eq!(arr.chains[0].len(), 3);
        assert_eq!(arr.nodes.len(), 6);
    }

    #[test]
    fn rejects_non_finite_geometry() {
        let segs = [([0.0, 0.0], [f64::NAN, 1.0])];
        assert!(PlanarArrangement::build(&segs, &[], &[], TOL).is_err());
    }
}
