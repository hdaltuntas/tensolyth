//! Mesh data structures and geometric validation (L1).

use crate::shapes::{elem_quadrature, shape_functions};
use crate::stages::GaussOrder;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use tensolyth_core::{ElemType, Result, TensoLythError};

/// A homogeneous group of elements sharing an element type and region or structure tag.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ElementBlock {
    pub etype: ElemType,
    /// Flat row-major connectivity: `ne * etype.nen()`.
    pub conn: Vec<usize>,
    /// Continuum region ID (`>= 1`) or `None` for structural blocks.
    pub region: Option<i32>,
    /// Structural/interface tag or `None` for continuum blocks.
    pub tag: Option<String>,
}

impl ElementBlock {
    pub fn new(
        etype: ElemType,
        conn: Vec<usize>,
        region: Option<i32>,
        tag: Option<String>,
    ) -> Result<Self> {
        let nen = etype.nen();
        if !conn.len().is_multiple_of(nen) {
            return Err(TensoLythError::Mesh(format!(
                "connectivity length {} is not a multiple of nen={}",
                conn.len(),
                nen
            )));
        }
        Ok(Self { etype, conn, region, tag })
    }

    pub fn ne(&self) -> usize {
        self.conn.len() / self.etype.nen()
    }

    pub fn nen(&self) -> usize {
        self.etype.nen()
    }

    pub fn elem(&self, e: usize) -> &[usize] {
        let nen = self.etype.nen();
        &self.conn[e * nen..(e + 1) * nen]
    }

    pub fn is_continuum(&self) -> bool {
        self.etype.is_continuum() && self.region.is_some()
    }

    pub fn is_interface(&self) -> bool {
        self.etype.is_interface()
    }
}

/// Node of a bolt that moves with the inside or the edge of a ground element instead of being one
/// of its nodes.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HangingNode {
    pub node: usize,
    /// Nodes it follows, with their shares.
    pub hosts: Vec<(usize, f64)>,
}

/// Derivatives of the shape functions at the Gauss points of every integration order.
type Slopes = Vec<(Vec<f64>, Vec<f64>)>;

fn slopes(etype: ElemType) -> Slopes {
    [GaussOrder::Reduced, GaussOrder::Default, GaussOrder::High]
        .into_iter()
        .flat_map(|order| elem_quadrature(etype, order))
        .map(|q| {
            let (_, dxi, deta) = shape_functions(etype, q.xi, q.eta);
            (dxi, deta)
        })
        .collect()
}

fn range_of(slopes: &Slopes, pts: &[[f64; 2]]) -> (f64, f64) {
    // Relative to the first node, so survey coordinates lose no digits.
    let sum =
        |d: &[f64], k: usize| d.iter().zip(pts).map(|(v, p)| v * (p[k] - pts[0][k])).sum::<f64>();
    slopes.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (dxi, deta)| {
        let det = sum(dxi, 0) * sum(deta, 1) - sum(dxi, 1) * sum(deta, 0);
        (lo.min(det), hi.max(det))
    })
}

/// Smallest and largest Jacobian determinant of a continuum element with nodes at `pts` over the
/// Gauss points of every integration order.
pub fn jacobian_range(etype: ElemType, pts: &[[f64; 2]]) -> (f64, f64) {
    range_of(&slopes(etype), pts)
}

/// Complete 2D finite element mesh.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Mesh {
    /// Nodal coordinates `[x, y]` for each node.
    pub coords: Vec<[f64; 2]>,
    pub blocks: Vec<ElementBlock>,
    /// Named node sets (sorted unique node indices).
    pub node_sets: BTreeMap<String, Vec<usize>>,
    /// Named edge sets: each edge is 2 (linear) or 3 (quadratic) node indices.
    pub edge_sets: BTreeMap<String, Vec<Vec<usize>>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub hanging: Vec<HangingNode>,
}

impl Mesh {
    pub fn new(
        coords: Vec<[f64; 2]>,
        blocks: Vec<ElementBlock>,
        node_sets: BTreeMap<String, Vec<usize>>,
        edge_sets: BTreeMap<String, Vec<Vec<usize>>>,
    ) -> Self {
        Self { coords, blocks, node_sets, edge_sets, hanging: Vec::new() }
    }

    pub fn nn(&self) -> usize {
        self.coords.len()
    }

    pub fn continuum_blocks(&self) -> impl Iterator<Item = (usize, &ElementBlock)> {
        self.blocks.iter().enumerate().filter(|(_, b)| b.is_continuum())
    }

    pub fn structural_blocks(&self) -> impl Iterator<Item = (usize, &ElementBlock)> {
        self.blocks.iter().enumerate().filter(|(_, b)| !b.is_continuum())
    }

    pub fn regions(&self) -> Vec<i32> {
        let mut r: Vec<i32> = self
            .blocks
            .iter()
            .filter_map(|b| if b.is_continuum() { b.region } else { None })
            .collect();
        r.sort_unstable();
        r.dedup();
        r
    }

    /// `jacobian_range` of every element of a continuum block.
    pub fn jacobian_ranges(&self, block: &ElementBlock) -> Vec<(f64, f64)> {
        let slopes = slopes(block.etype);
        let elements = block.conn.chunks(block.nen());
        elements
            .map(|el| {
                let pts: Vec<[f64; 2]> = el.iter().map(|&n| self.coords[n]).collect();
                range_of(&slopes, &pts)
            })
            .collect()
    }

    /// Nodes belonging exclusively to scalar-slip DOFs of `BOND4` / `TENDON3` elements.
    pub fn scalar_slip_nodes(&self) -> Vec<bool> {
        let mut mask = vec![false; self.nn()];
        for b in &self.blocks {
            match b.etype {
                ElemType::Bond4 => {
                    for e in 0..b.ne() {
                        let el = b.elem(e);
                        mask[el[2]] = true;
                        mask[el[3]] = true;
                    }
                }
                ElemType::Tendon3 => {
                    for e in 0..b.ne() {
                        let el = b.elem(e);
                        mask[el[2]] = true;
                    }
                }
                _ => {}
            }
        }
        mask
    }

    /// Validate topology, coordinate finiteness, and positive element orientation.
    ///
    /// Fixes the audit finding on untranslated shoelace area & concave/bow-tie quads
    /// by translating coordinates relative to corner 0 and checking every corner Jacobian. The
    /// Jacobian must also be positive at the Gauss points, which misplaced midside nodes can spoil.
    pub fn validate(&self) -> Result<()> {
        if self.coords.is_empty() {
            return Err(TensoLythError::Mesh("mesh has no nodes".into()));
        }
        for (i, c) in self.coords.iter().enumerate() {
            if !c[0].is_finite() || !c[1].is_finite() {
                return Err(TensoLythError::Mesh(format!("node {i} has non-finite coordinates")));
            }
        }
        let nn = self.nn();
        for (bi, b) in self.blocks.iter().enumerate() {
            if b.conn.len() % b.nen() != 0 {
                return Err(TensoLythError::Mesh(format!(
                    "block {bi} connectivity length {} not divisible by nen={}",
                    b.conn.len(),
                    b.nen()
                )));
            }
            for &nid in &b.conn {
                if nid >= nn {
                    return Err(TensoLythError::Mesh(format!(
                        "block {bi} references out-of-range node {nid} (nn={nn})"
                    )));
                }
            }
            match b.etype {
                ElemType::T3 | ElemType::T6 => {
                    for e in 0..b.ne() {
                        let el = b.elem(e);
                        let p0 = self.coords[el[0]];
                        let p1 = self.coords[el[1]];
                        let p2 = self.coords[el[2]];
                        let area2 =
                            (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1]);
                        if area2 <= 0.0 {
                            return Err(TensoLythError::Mesh(format!(
                                "block {bi} triangle {e} has non-positive signed area ({area2:.3e})"
                            )));
                        }
                    }
                }
                ElemType::Q4 | ElemType::Q8 => {
                    for e in 0..b.ne() {
                        let el = b.elem(e);
                        let p0 = self.coords[el[0]];
                        // Translate by p0 to prevent catastrophic cancellation on UTM/survey coords.
                        let q = [
                            [0.0, 0.0],
                            [self.coords[el[1]][0] - p0[0], self.coords[el[1]][1] - p0[1]],
                            [self.coords[el[2]][0] - p0[0], self.coords[el[2]][1] - p0[1]],
                            [self.coords[el[3]][0] - p0[0], self.coords[el[3]][1] - p0[1]],
                        ];
                        // Check all 4 corner cross products > 0 (strictly convex CCW quad; rejects bow-tie & concave).
                        for i in 0..4 {
                            let prev = q[(i + 3) % 4];
                            let curr = q[i];
                            let next = q[(i + 1) % 4];
                            let e1 = [curr[0] - prev[0], curr[1] - prev[1]];
                            let e2 = [next[0] - curr[0], next[1] - curr[1]];
                            let cross = e1[0] * e2[1] - e1[1] * e2[0];
                            if cross <= 0.0 {
                                return Err(TensoLythError::Mesh(format!(
                                    "block {bi} quad {e} corner {i} is concave, degenerate, or inverted (cross={cross:.3e})"
                                )));
                            }
                        }
                    }
                }
                ElemType::Beam2
                | ElemType::Bar2
                | ElemType::Bond4
                | ElemType::Tendon3
                | ElemType::Iface4
                | ElemType::Iface6 => {
                    for e in 0..b.ne() {
                        let el = b.elem(e);
                        let (p0, p1) = (self.coords[el[0]], self.coords[el[1]]);
                        if (p1[0] - p0[0]).hypot(p1[1] - p0[1]) <= 1e-12 {
                            return Err(TensoLythError::Mesh(format!(
                                "block {bi} ({:?}) element {e} has zero length",
                                b.etype
                            )));
                        }
                    }
                }
            }
            if b.etype.is_continuum() {
                let ranges = self.jacobian_ranges(b);
                if let Some(e) = ranges.iter().position(|&(least, _)| !(least > 0.0)) {
                    return Err(TensoLythError::Mesh(format!(
                        "block {bi} element {e} is turned inside out at a Gauss point \
                         (Jacobian {:.3e})",
                        ranges[e].0
                    )));
                }
            }
        }
        let hanging: std::collections::BTreeSet<usize> =
            self.hanging.iter().map(|h| h.node).collect();
        let sound = |h: &HangingNode| {
            h.node < nn
                && h.hosts.iter().all(|(n, w)| *n < nn && w.is_finite() && !hanging.contains(n))
                && (h.hosts.iter().map(|(_, w)| w).sum::<f64>() - 1.0).abs() < 1e-6
        };
        if hanging.len() != self.hanging.len() || !self.hanging.iter().all(sound) {
            return Err(TensoLythError::Mesh("hanging nodes with invalid hosts".into()));
        }
        let scalar = self.scalar_slip_nodes();
        if scalar.iter().any(|&s| s) {
            for (bi, b) in self.blocks.iter().enumerate() {
                let vector_nodes = match b.etype {
                    ElemType::Bond4 | ElemType::Tendon3 => 2,
                    _ => b.nen(),
                };
                for el in b.conn.chunks(b.nen()) {
                    if let Some(&nid) = el[..vector_nodes].iter().find(|&&n| scalar[n]) {
                        return Err(TensoLythError::Mesh(format!(
                            "block {bi} shares scalar slip node {nid} with a vector DOF"
                        )));
                    }
                }
            }
            for h in &self.hanging {
                if scalar[h.node] || h.hosts.iter().any(|&(n, _)| scalar[n]) {
                    return Err(TensoLythError::Mesh(
                        "hanging node cannot share a scalar slip node".into(),
                    ));
                }
            }
        }
        for (name, nodes) in &self.node_sets {
            for &nid in nodes {
                if nid >= nn {
                    return Err(TensoLythError::Mesh(format!(
                        "node_set '{name}' contains out-of-range node {nid}"
                    )));
                }
            }
        }
        for (name, edges) in &self.edge_sets {
            for edge in edges {
                if edge.len() != 2 && edge.len() != 3 {
                    return Err(TensoLythError::Mesh(format!(
                        "edge_set '{name}' contains edge with {} nodes (expected 2 or 3)",
                        edge.len()
                    )));
                }
                for &nid in edge {
                    if nid >= nn {
                        return Err(TensoLythError::Mesh(format!(
                            "edge_set '{name}' contains out-of-range node {nid}"
                        )));
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn one(etype: ElemType, coords: Vec<[f64; 2]>) -> Mesh {
        let conn = (0..coords.len()).collect();
        let block = ElementBlock::new(etype, conn, Some(1), None).unwrap();
        Mesh::new(coords, vec![block], BTreeMap::new(), BTreeMap::new())
    }

    fn triangle(mid: [f64; 2]) -> Mesh {
        let corners = [[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]];
        one(ElemType::T6, [&corners[..], &[mid, [1.0, 1.0], [0.0, 1.0]]].concat())
    }

    #[test]
    fn misplaced_midside_nodes_are_found() {
        triangle([1.0, 0.0]).validate().unwrap();
        triangle([1.0, -0.2]).validate().unwrap();
        let error = triangle([1.0, 1.2]).validate().unwrap_err().to_string();
        assert!(error.contains("Gauss point"), "{error}");
        let flat = triangle([1.0, 0.0]);
        let (least, most) = flat.jacobian_ranges(&flat.blocks[0])[0];
        assert!((least - 4.0).abs() < 1e-12 && (most - 4.0).abs() < 1e-12);
    }

    #[test]
    fn bad_elements_and_references_are_rejected() {
        let square = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        // Far from the origin, as survey coordinates are.
        let far = square.iter().map(|p| [p[0] + 5e5, p[1] + 4e6]).collect();
        one(ElemType::Q4, far).validate().unwrap();
        let mut crossed = square.clone();
        crossed.swap(2, 3);
        assert!(one(ElemType::Q4, crossed).validate().is_err());
        assert!(one(ElemType::T3, vec![[0.0, 0.0], [0.0, 1.0], [1.0, 0.0]]).validate().is_err());
        let mut mesh = one(ElemType::Q4, square);
        mesh.node_sets.insert("base".into(), vec![0, 9]);
        assert!(mesh.validate().is_err());
        mesh.node_sets.clear();
        mesh.hanging.push(HangingNode { node: 0, hosts: vec![(1, 0.5), (2, 0.4)] });
        assert!(mesh.validate().is_err());
    }

    #[test]
    fn slip_nodes_and_regions_are_listed() {
        assert!(ElementBlock::new(ElemType::T3, vec![0, 1], Some(1), None).is_err());
        let mut mesh = one(ElemType::Q4, vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
        mesh.coords.extend([[0.0, 0.0], [1.0, 0.0]]);
        let bond = ElementBlock::new(ElemType::Bond4, vec![0, 1, 4, 5], None, Some("b".into()));
        mesh.blocks.push(bond.unwrap());
        assert_eq!(mesh.scalar_slip_nodes(), [false, false, false, false, true, true]);
        assert_eq!(mesh.regions(), [1]);
        assert_eq!((mesh.continuum_blocks().count(), mesh.structural_blocks().count()), (1, 1));
    }
}
