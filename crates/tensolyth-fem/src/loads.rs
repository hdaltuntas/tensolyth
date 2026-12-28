//! External force assembly: gravity/seismic body forces, edge tractions, and point loads.
//!
//! Fixes audit finding #11: guards `jac == 0` in `edge_traction_forces`.

use crate::assembly::DofMap;
use crate::elements::BlockGeometry;
use crate::springs::edge_points;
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
                let gamma =
                    if p > 0.0 && mat.gamma_sat > 0.0 { mat.gamma_sat } else { mat.gamma_unsat };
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
    // Propagate interior centroids across interface faces so edges on structural walls
    // flanked by interfaces still resolve an unambiguous inward normal.
    for (_, b) in mesh.structural_blocks() {
        if !b.is_interface() {
            continue;
        }
        let half = b.nen() / 2;
        for el in b.conn.chunks(b.nen()) {
            let k1 = if el[0] < el[1] { (el[0], el[1]) } else { (el[1], el[0]) };
            let k2 = if el[half] < el[half + 1] {
                (el[half], el[half + 1])
            } else {
                (el[half + 1], el[half])
            };
            if let Some(&c) = map.get(&k1) {
                map.entry(k2).or_insert(c);
            } else if let Some(&c) = map.get(&k2) {
                map.entry(k1).or_insert(c);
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
    let edges = mesh
        .edge_sets
        .get(&load.edge_set)
        .ok_or_else(|| TensoLythError::Model(format!("unknown edge_set '{}'", load.edge_set)))?;
    for edge in edges {
        for p in edge_points(mesh, analysis, edge, interior_map) {
            let [nx, ny] = p.normal;
            // The tangent is the outward normal turned by 90 degrees counterclockwise, and pressure
            // acts against the normal.
            let factor = load.profile.as_ref().map_or(1.0, |f| f.factor(p.at)) * p.weight;
            let f = [
                factor * (load.q[0] - load.qn * nx - load.qt * ny),
                factor * (load.q[1] - load.qn * ny + load.qt * nx),
            ];
            for (&node, n) in edge.iter().zip(&p.shape) {
                let d = dm.u_dof[node];
                if d[0] != usize::MAX {
                    f_ext[d[0]] += n * f[0];
                    f_ext[d[1]] += n * f[1];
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
