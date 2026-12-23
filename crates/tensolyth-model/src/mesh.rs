//! Mesh data structures and geometric validation (L1).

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
        if conn.len() % nen != 0 {
            return Err(TensoLythError::Mesh(format!(
                "connectivity length {} is not a multiple of nen={}",
                conn.len(),
                nen
            )));
        }
        Ok(Self {
            etype,
            conn,
            region,
            tag,
        })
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
}

impl Mesh {
    pub fn new(
        coords: Vec<[f64; 2]>,
        blocks: Vec<ElementBlock>,
        node_sets: BTreeMap<String, Vec<usize>>,
        edge_sets: BTreeMap<String, Vec<Vec<usize>>>,
    ) -> Self {
        Self {
            coords,
            blocks,
            node_sets,
            edge_sets,
        }
    }

    pub fn nn(&self) -> usize {
        self.coords.len()
    }

    pub fn continuum_blocks(&self) -> impl Iterator<Item = (usize, &ElementBlock)> {
        self.blocks
            .iter()
            .enumerate()
            .filter(|(_, b)| b.is_continuum())
    }

    pub fn structural_blocks(&self) -> impl Iterator<Item = (usize, &ElementBlock)> {
        self.blocks
            .iter()
            .enumerate()
            .filter(|(_, b)| !b.is_continuum())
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
    /// by translating coordinates relative to corner 0 and checking every corner Jacobian.
    pub fn validate(&self) -> Result<()> {
        if self.coords.is_empty() {
            return Err(TensoLythError::Mesh("mesh has no nodes".into()));
        }
        for (i, c) in self.coords.iter().enumerate() {
            if !c[0].is_finite() || !c[1].is_finite() {
                return Err(TensoLythError::Mesh(format!(
                    "node {i} has non-finite coordinates"
                )));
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
                        let area2 = (p1[0] - p0[0]) * (p2[1] - p0[1])
                            - (p2[0] - p0[0]) * (p1[1] - p0[1]);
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
                _ => {}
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
