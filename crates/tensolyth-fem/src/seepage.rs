//! Steady saturated-unsaturated groundwater seepage solver (van Genuchten-Mualem + Picard
//! iteration + seepage-face active-set switching).

use crate::assembly::{active_beam_edges, beam_along};
use crate::elements::{edge_shape_1d, gauss_1d, BlockGeometry};
use crate::linsolve::{SparseBuilder, SparseLU, SymbolicCache};
use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{Analysis, Result, TensoLythError};
use tensolyth_model::{FluxBC, HeadBC, MaterialSpec, Mesh};

/// van Genuchten-Mualem relative permeability `kr(psi)` where `psi = h - y` [m].
pub fn van_genuchten_kr(psi: f64, alpha: f64, n: f64, kr_min: f64) -> f64 {
    if psi >= 0.0 {
        return 1.0;
    }
    let m = 1.0 - 1.0 / n;
    let s_e = (1.0 + (alpha * (-psi)).powf(n)).powf(-m);
    let inner = (1.0 - s_e.powf(1.0 / m)).max(0.0);
    let kr = s_e.sqrt() * (1.0 - inner.powf(m)).powi(2);
    kr.clamp(kr_min, 1.0)
}

#[derive(Debug, Clone)]
pub struct SeepageResult {
    /// Total hydraulic head `h` [m] at every mesh node (`NaN` for inactive nodes).
    pub head: Vec<f64>,
    /// Nodal pore water pressure `p = max(gamma_w * (h - y), 0)` [kPa].
    pub nodal_pore: Vec<f64>,
    pub iterations: usize,
}

/// Solve steady saturated-unsaturated seepage on active continuum regions (treating all structures as active).
#[allow(clippy::too_many_arguments)]
pub fn solve_seepage(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    analysis: Analysis,
    active_regions: &BTreeSet<i32>,
    region_mats: &BTreeMap<i32, &MaterialSpec>,
    head_bcs: &[HeadBC],
    flux_bcs: &[FluxBC],
    seepage_faces: &[String],
) -> Result<SeepageResult> {
    let all_structures: BTreeSet<String> = mesh
        .blocks
        .iter()
        .filter_map(|b| b.tag.clone())
        .collect();
    solve_seepage_staged(
        mesh,
        geoms,
        analysis,
        active_regions,
        &all_structures,
        region_mats,
        head_bcs,
        flux_bcs,
        seepage_faces,
    )
}

/// Solve steady saturated-unsaturated seepage on active continuum regions, tying hydraulic head
/// DOFs across interfaces unless an active wall or lining runs along them. Joints without one let
/// water through.
#[allow(clippy::too_many_arguments)]
pub fn solve_seepage_staged(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    analysis: Analysis,
    active_regions: &BTreeSet<i32>,
    active_structures: &BTreeSet<String>,
    region_mats: &BTreeMap<i32, &MaterialSpec>,
    head_bcs: &[HeadBC],
    flux_bcs: &[FluxBC],
    seepage_faces: &[String],
) -> Result<SeepageResult> {
    let beams = active_beam_edges(mesh, active_structures);
    let nn = mesh.nn();
    let mut active_node = vec![false; nn];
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
                        active_node[n] = true;
                    }
                }
            }
        } else if b.is_interface() {
            let is_active = b
                .tag
                .as_ref()
                .is_some_and(|t| active_structures.contains(t));
            let half = b.nen() / 2;
            for e in 0..b.ne() {
                let el = b.elem(e);
                let along_beam = el.chunks(half).any(|face| beam_along(&beams, face));
                if !(is_active && along_beam) {
                    for k in 0..half {
                        let r1 = find(&mut parent, el[k]);
                        let r2 = find(&mut parent, el[half + k]);
                        if r1 != r2 {
                            parent[r2] = r1;
                        }
                    }
                }
            }
        }
    }

    for i in 0..nn {
        let r = find(&mut parent, i);
        if active_node[i] {
            active_node[r] = true;
        }
    }

    let mut node_to_dof = vec![usize::MAX; nn];
    let mut dof_to_node = Vec::new();
    for i in 0..nn {
        let r = find(&mut parent, i);
        if active_node[r] && node_to_dof[r] == usize::MAX {
            node_to_dof[r] = dof_to_node.len();
            dof_to_node.push(r);
        }
        node_to_dof[i] = node_to_dof[r];
    }
    let ndof = dof_to_node.len();
    if ndof == 0 {
        return Ok(SeepageResult {
            head: vec![f64::NAN; nn],
            nodal_pore: vec![0.0; nn],
            iterations: 0,
        });
    }

    // Prescribed head BCs.
    let mut fixed_head: BTreeMap<usize, f64> = BTreeMap::new();
    for hbc in head_bcs {
        if let Some(nodes) = mesh.node_sets.get(&hbc.node_set) {
            for &nid in nodes {
                if node_to_dof[nid] != usize::MAX {
                    fixed_head.insert(node_to_dof[nid], hbc.head);
                }
            }
        }
    }

    // Potential seepage-face nodes (initially active at h = y if not already fixed).
    let mut sf_dofs: BTreeSet<usize> = BTreeSet::new();
    for name in seepage_faces {
        if let Some(nodes) = mesh.node_sets.get(name) {
            for &nid in nodes {
                let d = node_to_dof[nid];
                if d != usize::MAX && !fixed_head.contains_key(&d) {
                    sf_dofs.insert(d);
                }
            }
        }
    }
    let mut sf_active: BTreeSet<usize> = sf_dofs.clone();

    // Assemble flux BCs into RHS vector `q_ext`.
    let mut q_ext = vec![0.0; ndof];
    let gpts = gauss_1d(3);
    for fbc in flux_bcs {
        if let Some(edges) = mesh.edge_sets.get(&fbc.edge_set) {
            for edge in edges {
                let nn_e = edge.len();
                for &(s, w) in &gpts {
                    let (n, dnds) = edge_shape_1d(nn_e, s);
                    let mut tx = 0.0;
                    let mut ty = 0.0;
                    let mut xg = 0.0;
                    for a in 0..nn_e {
                        let c = mesh.coords[edge[a]];
                        tx += dnds[a] * c[0];
                        ty += dnds[a] * c[1];
                        xg += n[a] * c[0];
                    }
                    let jac = tx.hypot(ty);
                    let r_fac = if analysis == Analysis::Axisymmetric {
                        xg.max(0.0)
                    } else {
                        1.0
                    };
                    let wt = w * jac * r_fac * fbc.q;
                    for a in 0..nn_e {
                        let d = node_to_dof[edge[a]];
                        if d != usize::MAX {
                            q_ext[d] += n[a] * wt;
                        }
                    }
                }
            }
        }
    }

    // Initial head guess: average of prescribed heads (or max y).
    let h_init = if !fixed_head.is_empty() {
        fixed_head.values().sum::<f64>() / (fixed_head.len() as f64)
    } else {
        dof_to_node
            .iter()
            .map(|&n| mesh.coords[n][1])
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let mut h = vec![h_init; ndof];
    let mut iters = 0usize;
    let mut sym_cache = SymbolicCache::new();

    for it in 0..60 {
        iters = it + 1;
        // Assemble hydraulic conductance matrix K(h).
        let mut kb = SparseBuilder::new(ndof);
        for (bi, b) in mesh.continuum_blocks() {
            let Some(reg) = b.region else { continue };
            if !active_regions.contains(&reg) {
                continue;
            }
            let Some(geom) = &geoms[bi] else { continue };
            let mat = region_mats[&reg];
            let [kx0, ky0] = mat.k_sat;
            let [alpha, n_vg, kr_min] = mat.vg;
            for e in 0..b.ne() {
                let el = b.elem(e);
                let dofs: Vec<usize> = el.iter().map(|&nid| node_to_dof[nid]).collect();
                for g in 0..geom.ngp {
                    let idx = e * geom.ngp + g;
                    let n_val = &geom.n_gp[g];
                    let mut hg = 0.0;
                    for a in 0..geom.nen {
                        hg += n_val[a] * h[dofs[a]];
                    }
                    let yg = geom.gp_xy[idx][1];
                    let kr = van_genuchten_kr(hg - yg, alpha, n_vg, kr_min);
                    let kx = kx0 * kr;
                    let ky = ky0 * kr;
                    let wd = geom.wdet[idx];
                    let gx = &geom.dndx[idx];
                    let gy = &geom.dndy[idx];
                    for a in 0..geom.nen {
                        for b_idx in 0..geom.nen {
                            let v = (kx * gx[a] * gx[b_idx] + ky * gy[a] * gy[b_idx]) * wd;
                            kb.add(dofs[a], dofs[b_idx], v);
                        }
                    }
                }
            }
        }
        let k_raw = kb.to_csc()?;

        // Build Dirichlet map (fixed_head + active seepage face at h = y).
        let mut dirichlet: BTreeMap<usize, f64> = fixed_head.clone();
        for &d in &sf_active {
            dirichlet.insert(d, mesh.coords[dof_to_node[d]][1]);
        }

        // Partition into free DOFs.
        let mut free_map = vec![usize::MAX; ndof];
        let mut free_dofs = Vec::new();
        for d in 0..ndof {
            if !dirichlet.contains_key(&d) {
                free_map[d] = free_dofs.len();
                free_dofs.push(d);
            }
        }

        let mut h_new = vec![0.0; ndof];
        for (&d, &val) in &dirichlet {
            h_new[d] = val;
        }
        if !free_dofs.is_empty() {
            let nf = free_dofs.len();
            let mut kff = SparseBuilder::new(nf);
            let mut rhs = vec![0.0; nf];
            for (fi, &d) in free_dofs.iter().enumerate() {
                rhs[fi] = q_ext[d];
            }
            for c in 0..ndof {
                let fc = free_map[c];
                for p in k_raw.col_ptr[c]..k_raw.col_ptr[c + 1] {
                    let r = k_raw.row_idx[p];
                    let v = k_raw.values[p];
                    let fr = free_map[r];
                    if fr != usize::MAX {
                        if fc != usize::MAX {
                            kff.add(fr, fc, v);
                        } else {
                            rhs[fr] -= v * h_new[c];
                        }
                    }
                }
            }
            let csc_ff = kff.to_csc()?;
            let lu = SparseLU::factorize_with_cache(&csc_ff, &mut sym_cache)?;
            let sol = lu.solve(&rhs)?;
            for (fi, &d) in free_dofs.iter().enumerate() {
                h_new[d] = sol[fi];
            }
        }

        // Relaxed Picard update.
        let omega = if it < 5 { 0.8 } else { 1.0 };
        let mut max_dh = 0.0_f64;
        for d in 0..ndof {
            let updated = (1.0 - omega) * h[d] + omega * h_new[d];
            max_dh = max_dh.max((updated - h[d]).abs());
            h[d] = updated;
        }

        // Update seepage-face active set:
        // Weak form K*h = q_in (inflow positive). Thus r = K*h - q_ext is the required inflow:
        // - r <= 0 means water flows OUT (valid active seepage face)
        // - r > 0 means water would have to flow IN from air -> deactivate!
        // - inactive node with h > y -> activate!
        let kh = k_raw.mul_vec(&h);
        let mut sf_changed = false;
        for &d in &sf_dofs {
            let y = mesh.coords[dof_to_node[d]][1];
            let r = kh[d] - q_ext[d];
            if sf_active.contains(&d) {
                if r > 1e-12 {
                    sf_active.remove(&d);
                    sf_changed = true;
                }
            } else if h[d] > y + 1e-6 {
                sf_active.insert(d);
                sf_changed = true;
            }
        }

        if max_dh < 1e-6 && !sf_changed {
            break;
        }
        if it == 59 {
            return Err(TensoLythError::Convergence(format!(
                "seepage Picard did not converge after 60 iterations (dh={max_dh:.3e})"
            )));
        }
    }

    let mut full_head = vec![f64::NAN; nn];
    let mut nodal_pore = vec![0.0; nn];
    for nid in 0..nn {
        let d = node_to_dof[nid];
        if d != usize::MAX {
            full_head[nid] = h[d];
            let psi = h[d] - mesh.coords[nid][1];
            nodal_pore[nid] = (tensolyth_core::GAMMA_W * psi).max(0.0);
        }
    }

    Ok(SeepageResult {
        head: full_head,
        nodal_pore,
        iterations: iters,
    })
}
