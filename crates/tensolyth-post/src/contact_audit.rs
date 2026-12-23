//! Normal contact point results, resultants, stage history, equilibrium audit, and
//! structural force profiles along arc-length `s`.

use serde::{Deserialize, Serialize};
use tensolyth_core::{ElemType, PlasticFlag};
use tensolyth_fem::{SolveResult, StageResult};
use tensolyth_model::Mesh;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContactPointRow {
    pub tag: String,
    pub elem: usize,
    pub point: usize,
    pub coord: [f64; 2],
    /// Contact pressure `p = -sigma_n` (compression positive, kPa).
    pub pressure: f64,
    /// Shear traction `tau_s` (kPa).
    pub shear: f64,
    /// Normal gap (opening positive, m).
    pub gap: f64,
    /// Tangential slip (m).
    pub slip: f64,
    pub status: &'static str,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContactResultants {
    pub tag: String,
    pub total_points: usize,
    pub closed_count: usize,
    pub open_count: usize,
    pub slip_count: usize,
    pub max_pressure: f64,
    pub max_gap: f64,
    /// Integrated force `[Fx, Fy]` acting on face 2 (kN/m).
    pub force: [f64; 2],
    /// Integrated moment `Mz` about origin (kNm/m).
    pub moment_origin: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContactHistoryRow {
    pub stage_index: usize,
    pub stage_name: String,
    pub tag: String,
    pub closed_count: usize,
    pub open_count: usize,
    pub max_pressure: f64,
    pub max_gap: f64,
    pub fy_resultant: f64,
}

/// Extract per-point contact table for all active interfaces in a stage.
pub fn extract_contact_results(mesh: &Mesh, stage: &StageResult) -> Vec<ContactPointRow> {
    let mut rows = Vec::new();
    for (_, b) in mesh.structural_blocks() {
        if !b.is_interface() {
            continue;
        }
        let Some(ref tag) = b.tag else { continue };
        let Some(pts) = stage.interfaces.get(tag) else {
            continue;
        };
        let n_face = if b.etype == ElemType::Iface6 { 3 } else { 2 };
        for e in 0..b.ne() {
            let el = b.elem(e);
            let order: Vec<usize> = if n_face == 3 {
                vec![el[0], el[2], el[1]]
            } else {
                vec![el[0], el[1]]
            };
            for (pi, &nid) in order.iter().enumerate() {
                let idx = e * n_face + pi;
                if let Some(&(tr, rd, flag)) = pts.get(idx) {
                    let status = match flag {
                        PlasticFlag::Elastic => "stick/closed",
                        PlasticFlag::Shear => "slip",
                        PlasticFlag::Tension => "open",
                        PlasticFlag::Apex => "apex/open",
                    };
                    rows.push(ContactPointRow {
                        tag: tag.clone(),
                        elem: e,
                        point: pi,
                        coord: mesh.coords[nid],
                        pressure: -tr[0],
                        shear: tr[1],
                        gap: rd[0],
                        slip: rd[1],
                        status,
                    });
                }
            }
        }
    }
    rows
}

/// Integrate contact resultants `[Fx, Fy, Mz]` on face 2 for each active interface in a stage.
pub fn compute_contact_resultants(mesh: &Mesh, stage: &StageResult) -> Vec<ContactResultants> {
    compute_contact_resultants_with_analysis(mesh, stage, tensolyth_core::Analysis::PlaneStrain)
}

/// Integrate contact resultants `[Fx, Fy, Mz]` using exact curved `IFACE6` / `IFACE4` shape-function
/// Jacobians and optional axisymmetric radius weighting.
pub fn compute_contact_resultants_with_analysis(
    mesh: &Mesh,
    stage: &StageResult,
    analysis: tensolyth_core::Analysis,
) -> Vec<ContactResultants> {
    let mut out = Vec::new();
    for (_, b) in mesh.structural_blocks() {
        if !b.is_interface() {
            continue;
        }
        let Some(ref tag) = b.tag else { continue };
        let Some(pts) = stage.interfaces.get(tag) else {
            continue;
        };
        let n_face = if b.etype == ElemType::Iface6 { 3 } else { 2 };
        // Matches `structural::assemble_interface` integration points (`[-1, 0, 1]` for IFACE6, `[-1, 1]` for IFACE4).
        let nc_pts: &[(f64, f64)] = if n_face == 3 {
            &[(-1.0, 1.0 / 3.0), (0.0, 4.0 / 3.0), (1.0, 1.0 / 3.0)]
        } else {
            &[(-1.0, 1.0), (1.0, 1.0)]
        };
        let mut closed = 0usize;
        let mut open = 0usize;
        let mut slip = 0usize;
        let mut max_p = 0.0_f64;
        let mut max_g = 0.0_f64;
        let mut fx = 0.0;
        let mut fy = 0.0;
        let mut mz = 0.0;

        for e in 0..b.ne() {
            let el = b.elem(e);
            let f1 = &el[0..n_face];
            for (pi, &(s, w_nc)) in nc_pts.iter().enumerate() {
                let idx = e * n_face + pi;
                let Some(&(tr, rd, flag)) = pts.get(idx) else {
                    continue;
                };
                let (n_sh, dnds) = tensolyth_fem::edge_shape_1d(n_face, s);
                let mut tx_raw = 0.0;
                let mut ty_raw = 0.0;
                let mut xg = 0.0;
                let mut yg = 0.0;
                for a in 0..n_face {
                    let c = mesh.coords[f1[a]];
                    tx_raw += dnds[a] * c[0];
                    ty_raw += dnds[a] * c[1];
                    xg += n_sh[a] * c[0];
                    yg += n_sh[a] * c[1];
                }
                let jac = tx_raw.hypot(ty_raw);
                if jac <= 1e-15 {
                    continue;
                }
                let tx = tx_raw / jac;
                let ty = ty_raw / jac;
                let nx = -ty;
                let ny = tx;

                let p = -tr[0];
                max_p = max_p.max(p);
                max_g = max_g.max(rd[0]);
                match flag {
                    PlasticFlag::Elastic => closed += 1,
                    PlasticFlag::Shear => {
                        closed += 1;
                        slip += 1;
                    }
                    PlasticFlag::Tension | PlasticFlag::Apex => open += 1,
                }
                let r_fac = if analysis == tensolyth_core::Analysis::Axisymmetric {
                    xg.max(0.0)
                } else {
                    1.0
                };
                let w = w_nc * jac * r_fac;
                let dfx = (tr[0] * nx + tr[1] * tx) * w;
                let dfy = (tr[0] * ny + tr[1] * ty) * w;
                fx += dfx;
                fy += dfy;
                mz += xg * dfy - yg * dfx;
            }
        }
        out.push(ContactResultants {
            tag: tag.clone(),
            total_points: pts.len(),
            closed_count: closed,
            open_count: open,
            slip_count: slip,
            max_pressure: max_p,
            max_gap: max_g,
            force: [fx, fy],
            moment_origin: mz,
        });
    }
    out
}

/// Extract multi-stage contact history across all stages of a `SolveResult`.
pub fn extract_contact_history(mesh: &Mesh, result: &SolveResult) -> Vec<ContactHistoryRow> {
    let mut history = Vec::new();
    for (si, st) in result.stages.iter().enumerate() {
        for r in compute_contact_resultants(mesh, st) {
            history.push(ContactHistoryRow {
                stage_index: si,
                stage_name: st.name.clone(),
                tag: r.tag,
                closed_count: r.closed_count,
                open_count: r.open_count,
                max_pressure: r.max_pressure,
                max_gap: r.max_gap,
                fy_resultant: r.force[1],
            });
        }
    }
    history
}

/// Arc-length profile of a beam/liner tag `[s, N, V, M]`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BeamForceProfile {
    pub tag: String,
    pub s: Vec<f64>,
    pub axial_n: Vec<f64>,
    pub shear_v: Vec<f64>,
    pub moment_m: Vec<f64>,
}

pub fn beam_force_profile(mesh: &Mesh, stage: &StageResult, tag: &str) -> Option<BeamForceProfile> {
    let forces = stage.beams.get(tag)?;
    let block = mesh
        .blocks
        .iter()
        .find(|b| b.etype == ElemType::Beam2 && b.tag.as_deref() == Some(tag))?;
    let mut s_acc = 0.0;
    let mut s = Vec::with_capacity(block.ne() * 2);
    let mut axial_n = Vec::with_capacity(block.ne() * 2);
    let mut shear_v = Vec::with_capacity(block.ne() * 2);
    let mut moment_m = Vec::with_capacity(block.ne() * 2);
    for (e, f) in forces.iter().enumerate() {
        let el = block.elem(e);
        let p0 = mesh.coords[el[0]];
        let p1 = mesh.coords[el[1]];
        let l = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
        s.push(s_acc);
        axial_n.push(f[0][0]);
        shear_v.push(f[0][1]);
        moment_m.push(f[0][2]);
        s_acc += l;
        s.push(s_acc);
        axial_n.push(f[1][0]);
        shear_v.push(f[1][1]);
        moment_m.push(f[1][2]);
    }
    Some(BeamForceProfile {
        tag: tag.to_string(),
        s,
        axial_n,
        shear_v,
        moment_m,
    })
}
