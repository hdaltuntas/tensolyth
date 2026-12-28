//! Unknowns that are not free along the axes: supports in oblique directions, and bolt nodes that
//! follow the ground element they lie in.
//!
//! The nonlinear solver works on `x`, from which the displacements follow as `u = T x`. Both have
//! the same length. At an oblique support the two unknowns of the node run along and across the
//! held direction, and the unknowns of hanging nodes are idle.

use crate::assembly::{edge_key, DofMap};
use crate::linsolve::{CscMatrix, SparseBuilder};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_model::{Fixity, Mesh, Roller};

type Vec2 = [f64; 2];

/// Directions that a node is held in, and how far it is moved along them in the stage.
#[derive(Default)]
pub(crate) struct Holds {
    by_node: BTreeMap<usize, ([usize; 2], Vec<(Vec2, f64)>)>,
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

impl Holds {
    /// Hold the unknowns `dofs` of a node along a unit vector. Replaces what held it along the same
    /// line before.
    pub fn add(&mut self, dofs: [usize; 2], along: Vec2, moved: f64) {
        if dofs[0] == usize::MAX {
            return;
        }
        let held = &mut self.by_node.entry(dofs[0]).or_insert((dofs, Vec::new())).1;
        if let Some(same) = held.iter_mut().find(|(d, _)| cross(*d, along).abs() < 1e-6) {
            *same = (along, moved);
        } else if held.len() < 2 {
            held.push((along, moved));
        }
    }

    pub fn add_support(
        &mut self,
        mesh: &Mesh,
        dm: &DofMap,
        active: &BTreeSet<i32>,
        support: &Fixity,
    ) -> Result<()> {
        let Some(nodes) = mesh.node_sets.get(&support.node_set) else { return Ok(()) };
        for &n in nodes {
            if support.ux {
                self.add(dm.u_dof[n], [1.0, 0.0], 0.0);
            }
            if support.uy {
                self.add(dm.u_dof[n], [0.0, 1.0], 0.0);
            }
            if let Some(Roller::Along(angle)) = support.roller {
                let (sin, cos) = angle.to_radians().sin_cos();
                self.add(dm.u_dof[n], [cos, sin], 0.0);
            }
        }
        if support.roller == Some(Roller::Normal) {
            let normals = surface_normals(mesh, dm, active, nodes);
            if normals.is_empty() && nodes.iter().any(|&n| dm.u_dof[n][0] != usize::MAX) {
                return Err(TensoLythError::Model(format!(
                    "support '{}': its nodes do not lie along a surface to slide on",
                    support.node_set
                )));
            }
            for (dofs, directions) in normals {
                for d in directions {
                    self.add(dofs, d, 0.0);
                }
            }
        }
        Ok(())
    }
}

/// Directions across the outer edges between the given nodes. A node in a corner has two.
fn surface_normals(
    mesh: &Mesh,
    dm: &DofMap,
    active: &BTreeSet<i32>,
    nodes: &[usize],
) -> Vec<([usize; 2], Vec<Vec2>)> {
    let wanted: BTreeSet<usize> = nodes.iter().copied().collect();
    let mut edges: HashMap<(usize, usize), (usize, Vec<usize>)> = HashMap::new();
    for (_, b) in mesh.continuum_blocks() {
        if !b.region.is_some_and(|r| active.contains(&r)) {
            continue;
        }
        let nc = if matches!(b.etype, ElemType::Q4 | ElemType::Q8) { 4 } else { 3 };
        for el in b.conn.chunks(b.nen()) {
            for i in 0..nc {
                let mut edge = vec![el[i], el[(i + 1) % nc]];
                edge.extend(el.get(nc + i));
                edges.entry(edge_key(edge[0], edge[1])).or_insert((0, edge)).0 += 1;
            }
        }
    }
    let outer = edges
        .into_values()
        .filter(|(count, e)| *count == 1 && e.iter().all(|n| wanted.contains(n)));
    let mut outer: Vec<Vec<usize>> = outer.map(|(_, e)| e).collect();
    outer.sort_unstable();
    // Sums weighted by length, one for each face that meets at the shared DOF.
    let mut sums: BTreeMap<usize, ([usize; 2], Vec<Vec2>)> = BTreeMap::new();
    for edge in outer {
        let (a, b) = (mesh.coords[edge[0]], mesh.coords[edge[1]]);
        let across = [b[1] - a[1], a[0] - b[0]];
        for n in edge {
            let dofs = dm.u_dof[n];
            if dofs[0] == usize::MAX {
                continue;
            }
            let faces = &mut sums.entry(dofs[0]).or_insert_with(|| (dofs, Vec::new())).1;
            let size = |v: Vec2| v[0].hypot(v[1]);
            let same = |s: &&mut Vec2| {
                s[0] * across[0] + s[1] * across[1] > 0.866 * size(**s) * size(across)
            };
            match faces.iter_mut().find(same) {
                Some(s) => *s = [s[0] + across[0], s[1] + across[1]],
                None => faces.push(across),
            }
        }
    }
    let unit = |v: Vec2| v.map(|c| c / v[0].hypot(v[1]));
    sums.into_values().map(|(dofs, faces)| (dofs, faces.into_iter().map(unit).collect())).collect()
}

#[derive(Default)]
pub(crate) struct Ties {
    /// Unknowns at oblique supports with the unit vector of the first one.
    turned: Vec<([usize; 2], Vec2)>,
    /// Displacements of hanging nodes as sums over `x`.
    led: BTreeMap<usize, Vec<(usize, f64)>>,
}

impl Ties {
    /// The ties of a stage, and the unknowns in `x` with a given change.
    pub fn new(mesh: &Mesh, dm: &DofMap, holds: Holds) -> (Self, BTreeMap<usize, f64>) {
        let mut ties = Self::default();
        let mut fixed = BTreeMap::new();
        for (dofs, held) in holds.by_node.into_values() {
            match held[..] {
                [(d, moved)] if d[1].abs() < 1e-9 => {
                    fixed.insert(dofs[0], moved * d[0].signum());
                }
                [(d, moved)] if d[0].abs() < 1e-9 => {
                    fixed.insert(dofs[1], moved * d[1].signum());
                }
                [(d, moved)] => {
                    ties.turned.push((dofs, d));
                    fixed.insert(dofs[0], moved);
                }
                [(a, along_a), (b, along_b)] => {
                    let det = cross(a, b);
                    fixed.insert(dofs[0], (along_a * b[1] - along_b * a[1]) / det);
                    fixed.insert(dofs[1], (along_b * a[0] - along_a * b[0]) / det);
                }
                _ => {}
            }
        }
        let turned: HashMap<usize, ([usize; 2], Vec2)> =
            ties.turned.iter().map(|t| (t.0[0], *t)).collect();
        for h in &mesh.hanging {
            let own = dm.u_dof[h.node];
            if own[0] == usize::MAX {
                continue;
            }
            fixed.insert(own[0], 0.0);
            fixed.insert(own[1], 0.0);
            if !dm.grounded[h.node] {
                continue;
            }
            let mut rows = [Vec::new(), Vec::new()];
            for &(n, w) in &h.hosts {
                let host = dm.u_dof[n];
                match turned.get(&host[0]) {
                    Some(&(d, [c, s])) => {
                        rows[0].extend([(d[0], w * c), (d[1], -w * s)]);
                        rows[1].extend([(d[0], w * s), (d[1], w * c)]);
                    }
                    None => (0..2).for_each(|k| rows[k].push((host[k], w))),
                }
            }
            let [x, y] = rows;
            ties.led.insert(own[0], x);
            ties.led.insert(own[1], y);
        }
        fixed.extend(dm.idle_slip.iter().map(|&d| (d, 0.0)));
        (ties, fixed)
    }

    pub fn is_empty(&self) -> bool {
        self.turned.is_empty() && self.led.is_empty()
    }

    /// `T x`
    pub fn expand(&self, x: &[f64]) -> Vec<f64> {
        let mut u = x.to_vec();
        for &(d, [c, s]) in &self.turned {
            u[d[0]] = c * x[d[0]] - s * x[d[1]];
            u[d[1]] = s * x[d[0]] + c * x[d[1]];
        }
        for (&d, row) in &self.led {
            u[d] = row.iter().map(|&(k, w)| w * x[k]).sum();
        }
        u
    }

    /// The `x` that gives the displacements `u`, if hanging nodes follow their hosts in them.
    pub fn reduce(&self, u: &[f64]) -> Vec<f64> {
        let mut x = self.turn_back(u);
        for &d in self.led.keys() {
            x[d] = 0.0;
        }
        x
    }

    fn turn_back(&self, u: &[f64]) -> Vec<f64> {
        let mut x = u.to_vec();
        for &(d, [c, s]) in &self.turned {
            x[d[0]] = c * u[d[0]] + s * u[d[1]];
            x[d[1]] = -s * u[d[0]] + c * u[d[1]];
        }
        x
    }

    /// Forces on `x` from those on the displacements, `T^T f`.
    pub fn gather(&self, f: &[f64]) -> Vec<f64> {
        let mut out = f.to_vec();
        for &d in self.led.keys() {
            out[d] = 0.0;
        }
        let mut out = self.turn_back(&out);
        for (&d, row) in &self.led {
            for &(k, w) in row {
                out[k] += w * f[d];
            }
        }
        out
    }

    /// `T^T K T`
    pub fn condense(&self, k: &CscMatrix) -> Result<CscMatrix> {
        let mut rows: HashMap<usize, Vec<(usize, f64)>> = HashMap::new();
        for &(d, [c, s]) in &self.turned {
            rows.insert(d[0], vec![(d[0], c), (d[1], -s)]);
            rows.insert(d[1], vec![(d[0], s), (d[1], c)]);
        }
        rows.extend(self.led.iter().map(|(&d, row)| (d, row.clone())));
        let row_of = |d: usize| rows.get(&d).cloned().unwrap_or_else(|| vec![(d, 1.0)]);
        let mut out = SparseBuilder::with_capacity(k.n, k.values.len());
        for col in 0..k.n {
            let cols = row_of(col);
            for p in k.col_ptr[col]..k.col_ptr[col + 1] {
                let (r, v) = (k.row_idx[p], k.values[p]);
                match rows.get(&r) {
                    None => cols.iter().for_each(|&(c, wc)| out.add(r, c, v * wc)),
                    Some(own) => {
                        for &(i, wi) in own {
                            cols.iter().for_each(|&(c, wc)| out.add(i, c, wi * v * wc));
                        }
                    }
                }
            }
        }
        out.to_csc()
    }

    /// Reactions along the axes from those on `x`.
    pub fn reactions(&self, mut r: Vec<f64>) -> Vec<f64> {
        for &d in self.led.keys() {
            r[d] = 0.0;
        }
        for &(d, [c, s]) in &self.turned {
            (r[d[0]], r[d[1]]) = (c * r[d[0]] - s * r[d[1]], s * r[d[0]] + c * r[d[1]]);
        }
        r
    }
}
