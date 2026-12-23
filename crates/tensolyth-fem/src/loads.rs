//! External force assembly: gravity/seismic body forces, edge tractions, and point loads.
//!
//! Fixes audit finding #11: guards `jac == 0` in `edge_traction_forces`.

use crate::assembly::DofMap;
use crate::elements::{edge_shape_1d, gauss_1d, BlockGeometry};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use tensolyth_core::{Analysis, ElemType, Result, TensoLythError};
use tensolyth_model::{EdgeLoad, MaterialSpec, Mesh, PointLoad, StageLoad};

/// Assemble gravity + pseudo-static seismic body forces into `f_ext`.
#[allow(clippy::too_many_arguments)]
pub fn add_body_forces(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    dm: &DofMap,
    active_regions: &BTreeSet<i32>,
    region_mats: &BTreeMap<i32, &MaterialSpec>,
    gp_pore: &[Vec<f64>],
    kh: f64,
    kv: f64,
    f_ext: &mut [f64],
) {
    for (bi, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !active_regions.contains(&reg) {
            continue;
        }
        let Some(geom) = &geoms[bi] else { continue };
        let mat = region_mats[&reg];
        let pore_b = &gp_pore[bi];
        for e in 0..b.ne() {
            let el = b.elem(e);
            for g in 0..geom.ngp {
                let idx = e * geom.ngp + g;
                let p = pore_b.get(idx).copied().unwrap_or(0.0);
                let gamma = if p > 0.0 && mat.gamma_sat > 0.0 {
                    mat.gamma_sat
                } else {
                    mat.gamma_unsat
                };
                if gamma == 0.0 {
                    continue;
                }
                let bx = gamma * kh;
                let by = -gamma * (1.0 - kv);
                let wd = geom.wdet[idx];
                let n = &geom.n_gp[g];
                for a in 0..geom.nen {
                    let d = dm.u_dof[el[a]];
                    if d[0] != usize::MAX {
                        f_ext[d[0]] += n[a] * bx * wd;
                        f_ext[d[1]] += n[a] * by * wd;
                    }
                }
            }
        }
    }
}

/// Build a lookup from undirected corner pair `(min(a,b), max(a,b))` to an interior point
/// of the adjacent active continuum element so outward normals are unambiguous.
pub fn build_edge_interior_map(
    mesh: &Mesh,
    active_regions: &BTreeSet<i32>,
) -> HashMap<(usize, usize), [f64; 2]> {
    let mut map = HashMap::new();
    for (_, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !active_regions.contains(&reg) {
            continue;
        }
        for e in 0..b.ne() {
            let el = b.elem(e);
            let nc = match b.etype {
                ElemType::T3 | ElemType::T6 => 3,
                ElemType::Q4 | ElemType::Q8 => 4,
                _ => continue,
            };
            let mut cx = 0.0;
            let mut cy = 0.0;
            for &nid in &el[..nc] {
                cx += mesh.coords[nid][0];
                cy += mesh.coords[nid][1];
            }
            let centroid = [cx / (nc as f64), cy / (nc as f64)];
            for i in 0..nc {
                let u = el[i];
                let v = el[(i + 1) % nc];
                let key = if u < v { (u, v) } else { (v, u) };
                map.entry(key).or_insert(centroid);
            }
        }
    }
    map
}

/// Assemble edge traction/pressure loads (`EdgeLoad.qn > 0` pushes INTO the material).
pub fn add_edge_load(
    mesh: &Mesh,
    dm: &DofMap,
    analysis: Analysis,
    load: &EdgeLoad,
    interior_map: &HashMap<(usize, usize), [f64; 2]>,
    f_ext: &mut [f64],
) -> Result<()> {
    let edges = mesh.edge_sets.get(&load.edge_set).ok_or_else(|| {
        TensoLythError::Model(format!("unknown edge_set '{}'", load.edge_set))
    })?;
    let gpts = gauss_1d(3);

    for edge in edges {
        let key = if edge[0] < edge[1] {
            (edge[0], edge[1])
        } else {
            (edge[1], edge[0])
        };
        let p0 = mesh.coords[edge[0]];
        let p1 = mesh.coords[edge[1]];
        let mid = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])];
        let dx0 = p1[0] - p0[0];
        let dy0 = p1[1] - p0[1];
        // Candidate outward normal (right-hand side of p0->p1): [dy0, -dx0].
        let mut sign = 1.0;
        if let Some(&cent) = interior_map.get(&key) {
            let dot = dy0 * (cent[0] - mid[0]) - dx0 * (cent[1] - mid[1]);
            // If candidate points toward centroid, flip it so n_out points away from element.
            if dot > 0.0 {
                sign = -1.0;
            }
        }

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
            // FIX (Audit #11): guard against zero-length degenerate edges.
            if jac <= 1e-15 {
                continue;
            }
            // Outward unit normal n_out = sign * [ty, -tx] / jac.
            let nx = sign * ty / jac;
            let ny = -sign * tx / jac;
            // Tangent rotated 90 deg CCW from n_out: t = [-ny, nx].
            let tgx = -ny;
            let tgy = nx;
            // Pressure qn > 0 pushes against n_out: traction = -qn * n_out + qt * t.
            let fx = -load.qn * nx + load.qt * tgx;
            let fy = -load.qn * ny + load.qt * tgy;
            let r_fac = if analysis == Analysis::Axisymmetric {
                xg.max(0.0)
            } else {
                1.0
            };
            let wt = w * jac * r_fac;
            for a in 0..nn_e {
                let d = dm.u_dof[edge[a]];
                if d[0] != usize::MAX {
                    f_ext[d[0]] += n[a] * fx * wt;
                    f_ext[d[1]] += n[a] * fy * wt;
                }
            }
        }
    }
    Ok(())
}

pub fn add_point_load(dm: &DofMap, load: &PointLoad, f_ext: &mut [f64]) {
    let d = dm.u_dof[load.node];
    if d[0] != usize::MAX {
        f_ext[d[0]] += load.fx;
        f_ext[d[1]] += load.fy;
    }
}

pub fn add_stage_loads(
    mesh: &Mesh,
    dm: &DofMap,
    analysis: Analysis,
    loads: &[StageLoad],
    interior_map: &HashMap<(usize, usize), [f64; 2]>,
    f_ext: &mut [f64],
) -> Result<()> {
    for ld in loads {
        match ld {
            StageLoad::Edge(el) => add_edge_load(mesh, dm, analysis, el, interior_map, f_ext)?,
            StageLoad::Point(pl) => add_point_load(dm, pl, f_ext),
        }
    }
    Ok(())
}
