//! Global DOF mapping with rotational DOFs (BEAM2), scalar slip DOFs (BOND4/TENDON3),
//! and tie-constraints for inactive interfaces using explicit `owner_mask` (fixes audit #8).

use std::collections::{BTreeSet, HashMap, HashSet};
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
    /// Per mesh block, which interface elements transmit traction (empty for other blocks). An
    /// element of an active interface does not if the ground behind one of its faces is excavated.
    pub live_interfaces: Vec<Vec<bool>>,
    /// False for hanging nodes whose ground is excavated. Bolt elements there do nothing.
    pub grounded: Vec<bool>,
    /// Slip unknowns of bolts that lie only in excavated ground.
    pub idle_slip: Vec<usize>,
}

/// Undirected key of the edge between two nodes.
pub(crate) fn edge_key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// Node pairs joined by the active beams of a stage.
pub(crate) fn active_beam_edges(
    mesh: &Mesh,
    active_structures: &BTreeSet<String>,
) -> HashSet<(usize, usize)> {
    mesh.blocks
        .iter()
        .filter(|b| b.etype == ElemType::Beam2)
        .filter(|b| b.tag.as_ref().is_some_and(|t| active_structures.contains(t)))
        .flat_map(|b| b.conn.chunks(2).map(|el| edge_key(el[0], el[1])))
        .collect()
}

/// Whether beams run along an interface face `[c0, c1]` or `[c0, c1, mid]`.
pub(crate) fn beam_along(beams: &HashSet<(usize, usize)>, face: &[usize]) -> bool {
    match *face {
        [a, b, m] => beams.contains(&edge_key(a, m)) && beams.contains(&edge_key(m, b)),
        _ => beams.contains(&edge_key(face[0], face[1])),
    }
}

/// Find the interface elements that have something to press against on both faces: active ground,
/// an active beam, or another live interface in series. `root` maps tied nodes to their owner.
fn find_live_interfaces(
    mesh: &Mesh,
    active_regions: &BTreeSet<i32>,
    active_structures: &BTreeSet<String>,
    root: &[usize],
) -> Vec<Vec<bool>> {
    let mut live: Vec<Vec<bool>> = vec![Vec::new(); mesh.blocks.len()];
    let is_active =
        |tag: &Option<String>| tag.as_ref().is_some_and(|t| active_structures.contains(t));
    if !mesh.blocks.iter().any(|b| b.is_interface()) {
        return live;
    }

    let mut ground: HashSet<(usize, usize)> = HashSet::new();
    for (_, b) in mesh.continuum_blocks() {
        if !b.region.is_some_and(|r| active_regions.contains(&r)) {
            continue;
        }
        let nc = match b.etype {
            ElemType::Q4 | ElemType::Q8 => 4,
            _ => 3,
        };
        for el in b.conn.chunks(b.nen()) {
            for i in 0..nc {
                ground.insert(edge_key(root[el[i]], root[el[(i + 1) % nc]]));
            }
        }
    }
    let mut beams: HashSet<(usize, usize)> = active_beam_edges(mesh, active_structures)
        .into_iter()
        .map(|(a, b)| edge_key(root[a], root[b]))
        .collect();
    for b in mesh.blocks.iter().filter(|b| b.etype == ElemType::Bar2 && is_active(&b.tag)) {
        for el in b.conn.chunks(2) {
            beams.insert(edge_key(root[el[0]], root[el[1]]));
        }
    }

    // Faces resting on ground or a beam are held for good. The others need a second live interface
    // on the same edge, so drop elements until nothing changes.
    struct Candidate {
        block: usize,
        elem: usize,
        /// Edge of each face that is not held by itself.
        loose: Vec<(usize, usize)>,
        edges: [(usize, usize); 2],
    }
    let mut candidates: Vec<Candidate> = Vec::new();
    for (bi, b) in mesh.blocks.iter().enumerate().filter(|(_, b)| b.is_interface()) {
        live[bi] = vec![false; b.ne()];
        if !is_active(&b.tag) {
            continue;
        }
        for (elem, el) in b.conn.chunks(b.nen()).enumerate() {
            let faces: Vec<Vec<usize>> =
                el.chunks(b.nen() / 2).map(|f| f.iter().map(|&n| root[n]).collect()).collect();
            let edges = [0, 1].map(|f| edge_key(faces[f][0], faces[f][1]));
            let loose = (0..2)
                .filter(|&f| !ground.contains(&edges[f]) && !beam_along(&beams, &faces[f]))
                .map(|f| edges[f])
                .collect();
            candidates.push(Candidate { block: bi, elem, loose, edges });
        }
    }
    loop {
        let mut uses: HashMap<(usize, usize), usize> = HashMap::new();
        for edge in candidates.iter().flat_map(|c| c.edges) {
            *uses.entry(edge).or_insert(0) += 1;
        }
        let before = candidates.len();
        candidates.retain(|c| c.loose.iter().all(|e| uses[e] > 1));
        if candidates.len() == before {
            break;
        }
    }
    for c in candidates {
        live[c.block][c.elem] = true;
    }
    live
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
                    if !is_active {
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

        let root: Vec<usize> = (0..nn).map(|i| find(&mut parent, i)).collect();
        let mut grounded = vec![true; nn];
        if !mesh.hanging.is_empty() {
            let active = |b: &&tensolyth_model::ElementBlock| {
                b.region.is_some_and(|r| active_regions.contains(&r))
            };
            let blocks = mesh.blocks.iter().filter(|b| b.is_continuum()).filter(active);
            let ground: HashSet<usize> = blocks.flat_map(|b| &b.conn).map(|&n| root[n]).collect();
            for h in &mesh.hanging {
                grounded[h.node] = h.hosts.iter().all(|(n, _)| ground.contains(&root[*n]));
            }
        }
        let live_interfaces = find_live_interfaces(mesh, active_regions, active_structures, &root);
        for (b, live) in mesh.blocks.iter().zip(&live_interfaces) {
            for (el, _) in b.conn.chunks(b.nen()).zip(live).filter(|(_, &l)| l) {
                for &n in el {
                    used[n] = true;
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

        let mut idle_slip = Vec::new();
        if grounded.contains(&false) {
            let mut held: HashSet<usize> = HashSet::new();
            for b in &mesh.blocks {
                if !matches!(b.etype, ElemType::Bond4 | ElemType::Tendon3)
                    || !b.tag.as_ref().is_some_and(|t| active_structures.contains(t))
                {
                    continue;
                }
                // Two nodes in the ground come before those on the bar.
                let live = b.conn.chunks(b.nen()).filter(|el| el[..2].iter().all(|&n| grounded[n]));
                held.extend(live.flat_map(|el| &el[2..]));
            }
            let idle = (0..nn).filter(|n| slip_dof[*n] != usize::MAX && !held.contains(n));
            idle_slip = idle.map(|n| slip_dof[n]).collect();
        }

        Self {
            grounded,
            idle_slip,
            nn,
            ndof,
            u_dof,
            rz_dof,
            slip_dof,
            used_nodes: used,
            owner_mask,
            scalar_nodes,
            live_interfaces,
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
