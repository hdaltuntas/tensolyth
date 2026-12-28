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
use crate::seepage::{effective_saturation, solve_seepage_staged, SeepageResult, SeepageStage};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use tensolyth_core::{Analysis, Drainage, ElemType, Result, TensoLythError, GAMMA_W};
use tensolyth_model::{Fixity, MaterialSpec, Mesh, Suction, WaterCondition};

/// Evaluate steady pore water pressures at all continuum Gauss points (treating all interfaces as active).
pub fn evaluate_water(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    analysis: Analysis,
    active_regions: &BTreeSet<i32>,
    region_mats: &BTreeMap<i32, &MaterialSpec>,
    water: &WaterCondition,
) -> Result<(Vec<Vec<f64>>, Option<SeepageResult>)> {
    let all_ifaces: BTreeSet<String> =
        mesh.blocks.iter().filter(|b| b.is_interface()).filter_map(|b| b.tag.clone()).collect();
    evaluate_water_staged(
        mesh,
        geoms,
        analysis,
        active_regions,
        &all_ifaces,
        region_mats,
        water,
        SeepageStage::default(),
    )
}

/// Pore pressure that counts in the effective stress at the pressure head `psi` [m]. Above the
/// water table it is zero, or minus the share of the suction that holds the ground together.
pub(crate) fn pore_pressure(material: &MaterialSpec, psi: f64) -> f64 {
    let p = GAMMA_W * psi;
    if p >= 0.0 || !p.is_finite() {
        return p.max(0.0);
    }
    match material.suction {
        Suction::Ignored => 0.0,
        Suction::Saturation { limit } => {
            let [alpha, n, _] = material.vg;
            -effective_saturation(psi, alpha, n) * limit.min(-p)
        }
        Suction::Angle { phi_b, limit } => {
            let phi = material.friction_angle().unwrap_or(phi_b).max(phi_b);
            -phi_b.to_radians().tan() / phi.to_radians().tan().max(1e-9) * limit.min(-p)
        }
    }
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
    stage: SeepageStage,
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
                    out[idx] = pore_pressure(region_mats[&reg], h - yg);
                }
            }
            Ok((gp_pore, None))
        }
        WaterCondition::Seepage { head_bcs, flux_bcs, seepage_faces } => {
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
                stage,
            )
            // Without this, a strength reduction would take it for a failure of the ground.
            .map_err(|e| match e {
                TensoLythError::Convergence(m) | TensoLythError::SingularSystem(m) => {
                    TensoLythError::Seepage(m)
                }
                e => e,
            })?;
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
                        out[idx] = pore_pressure(region_mats[&reg], hg - yg);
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
        WaterCondition::PiezoLine { .. } => {
            mesh.coords.iter().map(|c| (GAMMA_W * (water.head_at(c[0]) - c[1])).max(0.0)).collect()
        }
        WaterCondition::Seepage { .. } => match seep_res {
            Some(s) => (0..nn)
                .map(|i| if s.head[i].is_finite() { s.nodal_pore[i] } else { f64::NAN })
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
        if region_specs.get(&reg).is_some_and(|s| s.drainage == Drainage::UndrainedC) {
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
                ElemType::T3 => vec![vec![el[0], el[1]], vec![el[1], el[2]], vec![el[2], el[0]]],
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
                face_map.entry(key).and_modify(|entry| entry.0 += 1).or_insert((1, sub, centroid));
            }
        }
    }

    // Faces of live interface elements are loaded via interface tractions. Where an element is not
    // live, a beam face without ground on it is a bare wall. Also, if a beam has an interface on
    // only one side (retained side) and the opposite side was excavated, its beam face is bare.
    let beams = active_beam_edges(mesh, active_structures);
    let mut iface_key_uses: HashMap<(usize, usize), usize> = HashMap::new();
    for (b, live) in mesh.blocks.iter().zip(&dm.live_interfaces) {
        if !b.is_interface() || live.is_empty() {
            continue;
        }
        for el in b.conn.chunks(b.nen()) {
            for face in el.chunks(b.nen() / 2) {
                let d0 = dm.u_dof[face[0]][0];
                let d1 = dm.u_dof[face[1]][0];
                if d0 != usize::MAX && d1 != usize::MAX {
                    let key = if d0 < d1 { (d0, d1) } else { (d1, d0) };
                    *iface_key_uses.entry(key).or_insert(0) += 1;
                }
            }
        }
    }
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
                    if beam_along(&beams, face)
                        && !face_map.contains_key(&key)
                        && iface_key_uses.get(&key).copied().unwrap_or(0) == 1
                    {
                        let (a, c) = (mesh.coords[face[0]], mesh.coords[face[1]]);
                        let side = if f == 0 { 1.0 } else { -1.0 };
                        let wall_side = [
                            0.5 * (a[0] + c[0]) - side * (c[1] - a[1]),
                            0.5 * (a[1] + c[1]) + side * (c[0] - a[0]),
                        ];
                        bare_walls.push((face.to_vec(), wall_side));
                    }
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

/// Per node, whether `ux` and `uy` are fixed.
fn fixed_directions(mesh: &Mesh, fixities: &[Fixity]) -> Vec<[bool; 2]> {
    let mut out = vec![[false; 2]; mesh.nn()];
    for fx in fixities {
        for &n in mesh.node_sets.get(&fx.node_set).into_iter().flatten() {
            // Oblique rollers follow the edge of the model.
            out[n][0] |= fx.ux || fx.roller.is_some();
            out[n][1] |= fx.uy || fx.roller.is_some();
        }
    }
    out
}

/// Whether an edge is where the model was cut out of the ground (`left`, `right`, `bottom`): it is
/// fixed across its direction, unlike the slopes and pits that are free surfaces.
fn is_far_field(mesh: &Mesh, edge: &[usize], fixed: &[[bool; 2]]) -> bool {
    let (a, b) = (mesh.coords[edge[0]], mesh.coords[edge[1]]);
    let d = [b[0] - a[0], b[1] - a[1]];
    let length = d[0].hypot(d[1]);
    let all = |k: usize| edge.iter().all(|&n| fixed[n][k]);
    let steep = d[1].abs() > 0.9 * length;
    let flat = d[0].abs() > 0.9 * length;
    (all(0) && all(1)) || (steep && all(0)) || (flat && all(1))
}

/// Nodes of the free surfaces of a stage through which water can leave: not where the model was cut
/// out of the ground, and not behind something watertight.
pub(crate) fn free_surface_nodes(
    mesh: &Mesh,
    dm: &DofMap,
    active_regions: &BTreeSet<i32>,
    active_structures: &BTreeSet<String>,
    tight: &BTreeSet<String>,
    fixities: &[Fixity],
) -> BTreeSet<usize> {
    let fixed = fixed_directions(mesh, fixities);
    let wall_dofs: std::collections::HashSet<(usize, usize)> = active_beam_edges(mesh, tight)
        .into_iter()
        .filter_map(|(a, b)| {
            let (d0, d1) = (dm.u_dof[a][0], dm.u_dof[b][0]);
            (d0 != usize::MAX && d1 != usize::MAX).then_some(if d0 < d1 {
                (d0, d1)
            } else {
                (d1, d0)
            })
        })
        .collect();
    let behind_wall = |edge: &[usize]| {
        let (d0, d1) = (dm.u_dof[edge[0]][0], dm.u_dof[edge[1]][0]);
        if d0 == usize::MAX || d1 == usize::MAX {
            return false;
        }
        let key = if d0 < d1 { (d0, d1) } else { (d1, d0) };
        if wall_dofs.contains(&key) {
            return true;
        }
        if edge.len() == 3 {
            let dm2 = dm.u_dof[edge[2]][0];
            if dm2 != usize::MAX {
                let k1 = if d0 < dm2 { (d0, dm2) } else { (dm2, d0) };
                let k2 = if dm2 < d1 { (dm2, d1) } else { (d1, dm2) };
                return wall_dofs.contains(&k1) && wall_dofs.contains(&k2);
            }
        }
        false
    };
    collect_active_exposed_edges(mesh, dm, active_regions, active_structures)
        .into_iter()
        .map(|(edge, _)| edge)
        .filter(|edge| !is_far_field(mesh, edge, &fixed) && !behind_wall(edge))
        .flatten()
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

    let node_fix = fixed_directions(mesh, fixities);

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

        if is_far_field(mesh, &edge, &node_fix) {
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
            let r_fac = if analysis == Analysis::Axisymmetric { xg.max(0.0) } else { 1.0 };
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
