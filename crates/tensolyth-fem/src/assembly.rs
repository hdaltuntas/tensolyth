//! Global DOF mapping with rotational DOFs (BEAM2), scalar slip DOFs (BOND4/TENDON3),
//! and tie-constraints for inactive interfaces using explicit `owner_mask` (fixes audit #8).

use std::collections::{BTreeSet, HashMap};
use tensolyth_core::ElemType;
use tensolyth_model::Mesh;

#[derive(Debug, Clone)]
pub struct DofMap {
    pub nn: usize,
    pub ndof: usize,
    /// `[ux, uy]` DOF index for each node (`usize::MAX` if unused).
    pub u_dof: Vec<[usize; 2]>,
    /// Rotational `rz` DOF index for each node (`usize::MAX` if no active beam).
    pub rz_dof: Vec<usize>,
    /// Scalar slip DOF index for `BOND4`/`TENDON3` slip nodes (`usize::MAX` otherwise).
    pub slip_dof: Vec<usize>,
    /// True if node is active in the current stage.
    pub used_nodes: Vec<bool>,
    /// True if node is the primary owner of its DOFs (false for tied slave nodes).
    pub owner_mask: Vec<bool>,
    /// True if node is a scalar slip node.
    pub scalar_nodes: Vec<bool>,
}

impl DofMap {
    pub fn build(
        mesh: &Mesh,
        active_regions: &BTreeSet<i32>,
        active_structures: &BTreeSet<String>,
    ) -> Self {
        let nn = mesh.nn();
        let mut used = vec![false; nn];
        let mut has_rz = vec![false; nn];
        let scalar_nodes = mesh.scalar_slip_nodes();

        // Union-Find for tying inactive interface face2 nodes to face1 nodes.
        let mut parent: Vec<usize> = (0..nn).collect();
        fn find(p: &mut [usize], mut x: usize) -> usize {
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        }

        for b in &mesh.blocks {
            if b.is_continuum() {
                if let Some(reg) = b.region {
                    if active_regions.contains(&reg) {
                        for &n in &b.conn {
                            used[n] = true;
                        }
                    }
                }
            } else if let Some(ref tag) = b.tag {
                let is_active = active_structures.contains(tag);
                if b.is_interface() {
                    if is_active {
                        for &n in &b.conn {
                            used[n] = true;
                        }
                    } else {
                        // Inactive interface: tie face2 nodes to face1 nodes so continuum is continuous.
                        let half = b.nen() / 2;
                        for e in 0..b.ne() {
                            let el = b.elem(e);
                            for k in 0..half {
                                let f1 = find(&mut parent, el[k]);
                                let f2 = find(&mut parent, el[half + k]);
                                if f1 != f2 {
                                    // Always make face1 root the owner.
                                    parent[f2] = f1;
                                }
                            }
                        }
                    }
                } else if is_active {
                    for &n in &b.conn {
                        used[n] = true;
                        if b.etype == ElemType::Beam2 {
                            has_rz[n] = true;
                        }
                    }
                }
            }
        }

        // Propagate `used` and `has_rz` across tied equivalence classes.
        for i in 0..nn {
            let r = find(&mut parent, i);
            if used[i] {
                used[r] = true;
            }
            if has_rz[i] {
                has_rz[r] = true;
            }
        }
        for i in 0..nn {
            let r = find(&mut parent, i);
            if used[r] {
                used[i] = true;
            }
            if has_rz[r] {
                has_rz[i] = true;
            }
        }

        let mut u_dof = vec![[usize::MAX; 2]; nn];
        let mut rz_dof = vec![usize::MAX; nn];
        let mut slip_dof = vec![usize::MAX; nn];
        let mut owner_mask = vec![false; nn];
        let mut root_u: HashMap<usize, [usize; 2]> = HashMap::new();
        let mut root_rz: HashMap<usize, usize> = HashMap::new();
        let mut ndof = 0usize;

        for i in 0..nn {
            if !used[i] {
                continue;
            }
            if scalar_nodes[i] {
                slip_dof[i] = ndof;
                owner_mask[i] = true;
                ndof += 1;
                continue;
            }
            let r = find(&mut parent, i);
            if i == r {
                owner_mask[i] = true;
            }
            let ud = *root_u.entry(r).or_insert_with(|| {
                let d = [ndof, ndof + 1];
                ndof += 2;
                d
            });
            u_dof[i] = ud;
            if has_rz[r] {
                let rzd = *root_rz.entry(r).or_insert_with(|| {
                    let d = ndof;
                    ndof += 1;
                    d
                });
                rz_dof[i] = rzd;
            }
        }

        Self {
            nn,
            ndof,
            u_dof,
            rz_dof,
            slip_dof,
            used_nodes: used,
            owner_mask,
            scalar_nodes,
        }
    }

    /// Gather nodal displacements `(nn, 2)` into global DOF vector using `owner_mask`
    /// so tied nodes always take the owner's value (fixes audit #8).
    pub fn gather_u(&self, nodal_u: &[[f64; 2]], nodal_rz: &[f64], nodal_slip: &[f64]) -> Vec<f64> {
        let mut g = vec![0.0; self.ndof];
        for i in 0..self.nn {
            if !self.owner_mask[i] {
                continue;
            }
            if self.scalar_nodes[i] {
                if self.slip_dof[i] != usize::MAX {
                    g[self.slip_dof[i]] = nodal_slip[i];
                }
            } else {
                let d = self.u_dof[i];
                if d[0] != usize::MAX {
                    g[d[0]] = nodal_u[i][0];
                    g[d[1]] = nodal_u[i][1];
                }
                if self.rz_dof[i] != usize::MAX {
                    g[self.rz_dof[i]] = nodal_rz[i];
                }
            }
        }
        g
    }

    /// Scatter global DOF vector back to nodal arrays `(u, rz, slip)`.
    pub fn scatter_u(
        &self,
        g: &[f64],
        nodal_u: &mut [[f64; 2]],
        nodal_rz: &mut [f64],
        nodal_slip: &mut [f64],
    ) {
        for i in 0..self.nn {
            if !self.used_nodes[i] {
                continue;
            }
            if self.scalar_nodes[i] {
                if self.slip_dof[i] != usize::MAX {
                    nodal_slip[i] = g[self.slip_dof[i]];
                }
            } else {
                let d = self.u_dof[i];
                if d[0] != usize::MAX {
                    nodal_u[i][0] = g[d[0]];
                    nodal_u[i][1] = g[d[1]];
                }
                if self.rz_dof[i] != usize::MAX {
                    nodal_rz[i] = g[self.rz_dof[i]];
                }
            }
        }
    }
}
