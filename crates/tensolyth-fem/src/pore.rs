//! Pore water pressure evaluation (piezo line & seepage) and Biot effective stress coupling.
//!
//! Includes:
//! - Stage-aware seepage coupling (`evaluate_water_staged`) tying inactive interfaces.
//! - Biot pore-pressure skipping on total-stress `Drainage::UndrainedC` regions.
//! - Active exposed free-surface submerged ponded water tractions (covering newly excavated
//!   submerged pit/trench faces and submerged `Seepage` reservoir faces while excluding
//!   normal-restrained far-field truncation boundaries).

use crate::assembly::{active_beam_edges, beam_along, DofMap};
use crate::elements::{edge_shape_1d, gauss_1d, BlockGeometry};
use crate::seepage::{solve_seepage_staged, SeepageResult};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use tensolyth_core::{Analysis, Drainage, ElemType, Result, GAMMA_W};
use tensolyth_model::{Fixity, MaterialSpec, Mesh, WaterCondition};

/// Evaluate steady pore water pressures at all continuum Gauss points (treating all interfaces as active).
pub fn evaluate_water(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    analysis: Analysis,
    active_regions: &BTreeSet<i32>,
    region_mats: &BTreeMap<i32, &MaterialSpec>,
    water: &WaterCondition,
) -> Result<(Vec<Vec<f64>>, Option<SeepageResult>)> {
    let all_ifaces: BTreeSet<String> = mesh
        .blocks
        .iter()
        .filter(|b| b.is_interface())
        .filter_map(|b| b.tag.clone())
        .collect();
    evaluate_water_staged(
        mesh,
        geoms,
        analysis,
        active_regions,
        &all_ifaces,
        region_mats,
        water,
    )
}

/// Evaluate steady pore water pressures at all continuum Gauss points for a specific stage's
/// `active_regions` and `active_structures`.
pub fn evaluate_water_staged(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    analysis: Analysis,
    active_regions: &BTreeSet<i32>,
    active_structures: &BTreeSet<String>,
    region_mats: &BTreeMap<i32, &MaterialSpec>,
    water: &WaterCondition,
) -> Result<(Vec<Vec<f64>>, Option<SeepageResult>)> {
    let mut gp_pore: Vec<Vec<f64>> = geoms
        .iter()
        .map(|g| match g {
            Some(geom) => vec![0.0; geom.ne * geom.ngp],
            None => Vec::new(),
        })
        .collect();

    match water {
        WaterCondition::None => Ok((gp_pore, None)),
        WaterCondition::PiezoLine { .. } => {
            for (bi, b) in mesh.continuum_blocks() {
                let Some(reg) = b.region else { continue };
                if !active_regions.contains(&reg) {
                    continue;
                }
                let Some(geom) = &geoms[bi] else { continue };
                let out = &mut gp_pore[bi];
                for idx in 0..out.len() {
                    let [xg, yg] = geom.gp_xy[idx];
                    let h = water.head_at(xg);
                    out[idx] = (GAMMA_W * (h - yg)).max(0.0);
                }
            }
            Ok((gp_pore, None))
        }
        WaterCondition::Seepage {
            head_bcs,
            flux_bcs,
            seepage_faces,
        } => {
            let seep = solve_seepage_staged(
                mesh,
                geoms,
                analysis,
                active_regions,
                active_structures,
                region_mats,
                head_bcs,
                flux_bcs,
                seepage_faces,
            )?;
            for (bi, b) in mesh.continuum_blocks() {
                let Some(reg) = b.region else { continue };
                if !active_regions.contains(&reg) {
                    continue;
                }
                let Some(geom) = &geoms[bi] else { continue };
                let out = &mut gp_pore[bi];
                for e in 0..b.ne() {
                    let el = b.elem(e);
                    for g in 0..geom.ngp {
                        let idx = e * geom.ngp + g;
                        let n = &geom.n_gp[g];
                        let mut hg = 0.0;
                        for a in 0..geom.nen {
                            hg += n[a] * seep.head[el[a]];
                        }
                        let yg = geom.gp_xy[idx][1];
                        out[idx] = (GAMMA_W * (hg - yg)).max(0.0);
                    }
                }
            }
            Ok((gp_pore, Some(seep)))
        }
    }
}

/// Evaluate nodal steady pore water pressure `p >= 0` [kPa] for joint/interface effective stress coupling.
pub fn compute_nodal_pore(
    mesh: &Mesh,
    water: &WaterCondition,
    seep_res: Option<&SeepageResult>,
) -> Vec<f64> {
    let nn = mesh.nn();
    match water {
        WaterCondition::None => vec![0.0; nn],
        WaterCondition::PiezoLine { .. } => mesh
            .coords
            .iter()
            .map(|c| (GAMMA_W * (water.head_at(c[0]) - c[1])).max(0.0))
            .collect(),
        WaterCondition::Seepage { .. } => match seep_res {
            Some(s) => (0..nn)
                .map(|i| {
                    if s.head[i].is_finite() {
                        s.nodal_pore[i]
                    } else {
                        f64::NAN
                    }
                })
                .collect(),
            None => vec![0.0; nn],
        },
    }
}

/// Add Biot effective-stress pore-pressure internal force `-int B^T * m * p dV`,
/// skipping total-stress `Drainage::UndrainedC` regions so water pressure is never double-counted.
pub fn add_biot_pore_force(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    dm: &DofMap,
    active_regions: &BTreeSet<i32>,
    region_specs: &BTreeMap<i32, &MaterialSpec>,
    gp_pore: &[Vec<f64>],
    f_int: &mut [f64],
) {
    for (bi, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !active_regions.contains(&reg) {
            continue;
        }
        if region_specs
            .get(&reg)
            .is_some_and(|s| s.drainage == Drainage::UndrainedC)
        {
            continue;
        }
        let Some(geom) = &geoms[bi] else { continue };
        let ndof_e = 2 * geom.nen;
        let pore_b = &gp_pore[bi];
        for e in 0..b.ne() {
            let el = b.elem(e);
            for g in 0..geom.ngp {
                let idx = e * geom.ngp + g;
                let p = pore_b[idx];
                if p == 0.0 {
                    continue;
                }
                let wd = geom.wdet[idx];
                let bmat = &geom.b_mat[idx];
                for a in 0..geom.nen {
                    let d = dm.u_dof[el[a]];
                    if d[0] != usize::MAX {
                        let bx = bmat[2 * a] + bmat[ndof_e + 2 * a] + bmat[2 * ndof_e + 2 * a];
                        let by = bmat[2 * a + 1]
                            + bmat[ndof_e + 2 * a + 1]
                            + bmat[2 * ndof_e + 2 * a + 1];
                        f_int[d[0]] -= bx * p * wd;
                        f_int[d[1]] -= by * p * wd;
                    }
                }
            }
        }
    }
}

/// Extract active exposed continuum boundary sub-edges (`count == 1` among active continuum elements)
/// together with their owning active element centroid so newly excavated submerged pit/trench faces
/// receive hydrostatic ponded water tractions automatically. Wall faces whose ground is excavated are
/// included with a point on the wall side instead of the centroid.
fn collect_active_exposed_edges(
    mesh: &Mesh,
    dm: &DofMap,
    active_regions: &BTreeSet<i32>,
    active_structures: &BTreeSet<String>,
) -> Vec<(Vec<usize>, [f64; 2])> {
    // Key by primary DOF pairs `(min(dof0, dof1), max(dof0, dof1))` so inactive tied interfaces
    // are recognized as internal (`count == 2`), whereas active exposed faces have `count == 1`.
    let mut face_map: BTreeMap<(usize, usize), (usize, Vec<usize>, [f64; 2])> = BTreeMap::new();

    for (_, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !active_regions.contains(&reg) {
            continue;
        }
        let nc = match b.etype {
            ElemType::T3 | ElemType::T6 => 3,
            ElemType::Q4 | ElemType::Q8 => 4,
            _ => continue,
        };
        for e in 0..b.ne() {
            let el = b.elem(e);
            let mut cx = 0.0;
            let mut cy = 0.0;
            for &nid in &el[..nc] {
                cx += mesh.coords[nid][0];
                cy += mesh.coords[nid][1];
            }
            let centroid = [cx / (nc as f64), cy / (nc as f64)];

            let subs: Vec<Vec<usize>> = match b.etype {
                ElemType::T3 => vec![
                    vec![el[0], el[1]],
                    vec![el[1], el[2]],
                    vec![el[2], el[0]],
                ],
                ElemType::T6 => vec![
                    vec![el[0], el[1], el[3]],
                    vec![el[1], el[2], el[4]],
                    vec![el[2], el[0], el[5]],
                ],
                ElemType::Q4 => vec![
                    vec![el[0], el[1]],
                    vec![el[1], el[2]],
                    vec![el[2], el[3]],
                    vec![el[3], el[0]],
                ],
                ElemType::Q8 => vec![
                    vec![el[0], el[1], el[4]],
                    vec![el[1], el[2], el[5]],
                    vec![el[2], el[3], el[6]],
                    vec![el[3], el[0], el[7]],
                ],
                _ => continue,
            };

            for sub in subs {
                let d0 = dm.u_dof[sub[0]][0];
                let d1 = dm.u_dof[sub[1]][0];
                if d0 == usize::MAX || d1 == usize::MAX {
                    continue;
                }
                let key = if d0 < d1 { (d0, d1) } else { (d1, d0) };
                face_map
                    .entry(key)
                    .and_modify(|entry| entry.0 += 1)
                    .or_insert((1, sub, centroid));
            }
        }
    }

    // Faces of live interface elements are loaded via interface tractions. Where an element is not
    // live, a beam face without ground on it is a bare wall.
    let beams = active_beam_edges(mesh, active_structures);
    let mut bare_walls: Vec<(Vec<usize>, [f64; 2])> = Vec::new();
    let mut covered: Vec<(usize, usize)> = Vec::new();
    for (b, live) in mesh.blocks.iter().zip(&dm.live_interfaces) {
        for (el, &is_live) in b.conn.chunks(b.nen()).zip(live) {
            for (f, face) in el.chunks(b.nen() / 2).enumerate() {
                let d0 = dm.u_dof[face[0]][0];
                let d1 = dm.u_dof[face[1]][0];
                if d0 == usize::MAX || d1 == usize::MAX {
                    continue;
                }
                let key = if d0 < d1 { (d0, d1) } else { (d1, d0) };
                if is_live {
                    covered.push(key);
                } else if beam_along(&beams, face) && !face_map.contains_key(&key) {
                    // The interface normal, left of its first edge, points from face 1 to face 2,
                    // so the wall is behind it for face 1 and ahead of it for face 2.
                    let (a, c) = (mesh.coords[face[0]], mesh.coords[face[1]]);
                    let side = if f == 0 { -1.0 } else { 1.0 };
                    let wall_side = [
                        0.5 * (a[0] + c[0]) - side * (c[1] - a[1]),
                        0.5 * (a[1] + c[1]) + side * (c[0] - a[0]),
                    ];
                    bare_walls.push((face.to_vec(), wall_side));
                }
            }
        }
    }
    for key in covered {
        face_map.remove(&key);
    }

    face_map
        .into_values()
        .filter_map(|(cnt, edge, cent)| if cnt == 1 { Some((edge, cent)) } else { None })
        .chain(bare_walls)
        .collect()
}

/// Add hydrostatic water pressure load on active submerged unrestrained exterior/excavation edges
/// for both `WaterCondition::PiezoLine` and `WaterCondition::Seepage`.
#[allow(clippy::too_many_arguments)]
pub fn add_submerged_boundary_pressure(
    mesh: &Mesh,
    dm: &DofMap,
    analysis: Analysis,
    active_regions: &BTreeSet<i32>,
    active_structures: &BTreeSet<String>,
    fixities: &[Fixity],
    water: &WaterCondition,
    seep_res: Option<&SeepageResult>,
    _interior_map: &HashMap<(usize, usize), [f64; 2]>,
    f_ext: &mut [f64],
) {
    if matches!(water, WaterCondition::None) {
        return;
    }

    // Build per-node fixity flags `[fix_ux, fix_uy]` to skip normal-restrained artificial far-field
    // truncation walls (`left`, `right`, `bottom`) while loading all free submerged slopes & pits.
    let mut node_fix = vec![[false, false]; mesh.nn()];
    for fx in fixities {
        if let Some(nodes) = mesh.node_sets.get(&fx.node_set) {
            for &nid in nodes {
                if nid < mesh.nn() {
                    node_fix[nid][0] |= fx.ux;
                    node_fix[nid][1] |= fx.uy;
                }
            }
        }
    }

    // In Seepage mode, only edges with prescribed HeadBC (reservoir/pond boundaries) carry known
    // external ponded water heads; internal atmospheric seepage faces have p = 0 (`h <= y`).
    let mut seep_head_nodes = vec![false; mesh.nn()];
    if let WaterCondition::Seepage { head_bcs, .. } = water {
        for hbc in head_bcs {
            if let Some(nodes) = mesh.node_sets.get(&hbc.node_set) {
                for &nid in nodes {
                    if nid < mesh.nn() {
                        seep_head_nodes[nid] = true;
                    }
                }
            }
        }
    }

    let exposed = collect_active_exposed_edges(mesh, dm, active_regions, active_structures);
    let gpts = gauss_1d(3);

    for (edge, cent) in exposed {
        if matches!(water, WaterCondition::Seepage { .. })
            && !edge.iter().all(|&nid| seep_head_nodes[nid])
        {
            continue;
        }

        let any_wet = match water {
            WaterCondition::None => false,
            WaterCondition::PiezoLine { .. } => edge.iter().any(|&nid| {
                let c = mesh.coords[nid];
                water.head_at(c[0]) > c[1]
            }),
            WaterCondition::Seepage { .. } => seep_res.is_some_and(|sr| {
                edge.iter()
                    .any(|&nid| sr.head[nid].is_finite() && sr.head[nid] > mesh.coords[nid][1])
            }),
        };
        if !any_wet {
            continue;
        }

        let p0 = mesh.coords[edge[0]];
        let p1 = mesh.coords[edge[1]];
        let mid = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])];
        let dx0 = p1[0] - p0[0];
        let dy0 = p1[1] - p0[1];
        let chord = dx0.hypot(dy0);
        if chord <= 1e-15 {
            continue;
        }
        let mut sign = 1.0;
        let dot = dy0 * (cent[0] - mid[0]) - dx0 * (cent[1] - mid[1]);
        if dot > 0.0 {
            sign = -1.0;
        }
        let nx_avg = sign * dy0 / chord;
        let ny_avg = -sign * dx0 / chord;

        // Skip artificial far-field truncation boundaries restrained in the normal direction.
        let all_ux_fixed = edge.iter().all(|&nid| node_fix[nid][0]);
        let all_uy_fixed = edge.iter().all(|&nid| node_fix[nid][1]);
        if (all_ux_fixed && all_uy_fixed)
            || (nx_avg.abs() > 0.9 && all_ux_fixed)
            || (ny_avg.abs() > 0.9 && all_uy_fixed)
        {
            continue;
        }

        let nn_e = edge.len();
        for &(s, w) in &gpts {
            let (n, dnds) = edge_shape_1d(nn_e, s);
            let mut tx = 0.0;
            let mut ty = 0.0;
            let mut xg = 0.0;
            let mut yg = 0.0;
            let mut hg = 0.0;
            for a in 0..nn_e {
                let nid = edge[a];
                let c = mesh.coords[nid];
                tx += dnds[a] * c[0];
                ty += dnds[a] * c[1];
                xg += n[a] * c[0];
                yg += n[a] * c[1];
                if let Some(sr) = seep_res {
                    if sr.head[nid].is_finite() {
                        hg += n[a] * sr.head[nid];
                    }
                }
            }
            let head_loc = match water {
                WaterCondition::PiezoLine { .. } => water.head_at(xg),
                WaterCondition::Seepage { .. } => hg,
                WaterCondition::None => yg,
            };
            let p = (GAMMA_W * (head_loc - yg)).max(0.0);
            if p <= 0.0 {
                continue;
            }
            let jac = tx.hypot(ty);
            if jac <= 1e-15 {
                continue;
            }
            let nx = sign * ty / jac;
            let ny = -sign * tx / jac;
            let r_fac = if analysis == Analysis::Axisymmetric {
                xg.max(0.0)
            } else {
                1.0
            };
            let wt = w * jac * r_fac;
            for a in 0..nn_e {
                let d = dm.u_dof[edge[a]];
                if d[0] != usize::MAX {
                    f_ext[d[0]] -= n[a] * p * nx * wt;
                    f_ext[d[1]] -= n[a] * p * ny * wt;
                }
            }
        }
    }
}
