//! Global force-equilibrium and contact-resultant audit checks.
//!
//! Accounts for:
//! - Plane-strain and Axisymmetric (`r = x_g`) continuum Gauss-point weight integration,
//! - Unsaturated vs. saturated unit weights (`gamma_sat` where `pore > 0`),
//! - Pseudo-static vertical seismic coefficient `(1 - kv)`,
//! - Active `BEAM2` liner self-weight (`a * unit_weight * L * r_fac`),
//! - Prior pretensioned bolts and curing shotcrete stages.

use serde::{Deserialize, Serialize};
use tensolyth_core::{Analysis, ElemType, Result, TensoLythError};
use tensolyth_fem::{build_geoms_for_post, StageResult};
use tensolyth_model::Model;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EquilibriumBudget {
    pub reaction_sum: [f64; 2],
    pub total_weight: f64,
    pub vertical_imbalance: f64,
    pub relative_imbalance: f64,
    pub has_prior_pretension_or_curing: bool,
}

/// Compute global vertical force balance (reactions vs active self-weight) for `stage_index`.
pub fn gravity_equilibrium_budget(
    model: &Model,
    stage: &StageResult,
    stage_index: usize,
) -> Result<EquilibriumBudget> {
    if stage.reactions.len() != model.mesh.nn() {
        return Err(TensoLythError::Model(format!(
            "reactions length {} != mesh.nn() {}",
            stage.reactions.len(),
            model.mesh.nn()
        )));
    }

    let mut has_prior = false;
    for s in model.stages.iter().take(stage_index + 1) {
        for tag in &s.active_structures {
            if let Some(bolt) = model.bolts.get(tag) {
                if bolt.pretension > 0.0 {
                    has_prior = true;
                }
            }
            if let Some(liner) = model.liners.get(tag) {
                if liner.shotcrete_ea > 0.0 || liner.shotcrete_ei > 0.0 {
                    has_prior = true;
                }
            }
        }
    }

    let mut rx = 0.0;
    let mut ry = 0.0;
    for r in &stage.reactions {
        if r[0].is_finite() && r[1].is_finite() {
            rx += r[0];
            ry += r[1];
        }
    }
    for f in stage.springs.values() {
        if f[0].is_finite() && f[1].is_finite() {
            rx += f[0];
            ry += f[1];
        }
    }

    let use_gravity = match model.initial.mode {
        tensolyth_model::InitialStressMode::None => false,
        tensolyth_model::InitialStressMode::Field => model.initial.gravity,
        _ => true,
    };
    let kv = model.stages.get(stage_index).map(|s| s.seismic_kv).unwrap_or(0.0);
    let mut total_w = 0.0;
    if use_gravity {
        let geoms = build_geoms_for_post(&model.mesh, model.analysis, model.settings.gauss_order);
        for (bi, b) in model.mesh.continuum_blocks() {
            let Some(reg) = b.region else { continue };
            if !stage.active_regions.contains(&reg) {
                continue;
            }
            let mname = model
                .stages
                .get(stage_index)
                .and_then(|s| s.material_override.get(&reg))
                .unwrap_or(&model.region_material[&reg]);
            let mat = &model.materials[mname];
            if let Some(ref geom) = geoms[bi] {
                let pore_b = stage.pore.get(bi);
                for idx in 0..(geom.ne * geom.ngp) {
                    let p = pore_b.and_then(|pb| pb.get(idx)).copied().unwrap_or(0.0);
                    let gamma = if p > 0.0 && mat.gamma_sat > 0.0 {
                        mat.gamma_sat
                    } else {
                        mat.gamma_unsat
                    };
                    total_w += geom.wdet[idx] * gamma * (1.0 - kv);
                }
            }
        }

        // Active BEAM2 liner self-weight contribution.
        for (_, b) in model.mesh.structural_blocks() {
            if b.etype != ElemType::Beam2 {
                continue;
            }
            let Some(ref tag) = b.tag else { continue };
            if !stage.active_structures.contains(tag) {
                continue;
            }
            let Some(spec) = model.liners.get(tag) else {
                continue;
            };
            if spec.unit_weight == 0.0 || spec.a == 0.0 {
                continue;
            }
            for e in 0..b.ne() {
                let el = b.elem(e);
                let p0 = model.mesh.coords[el[0]];
                let p1 = model.mesh.coords[el[1]];
                let l = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
                let r_fac = if model.analysis == Analysis::Axisymmetric {
                    (0.5 * (p0[0] + p1[0])).max(0.0)
                } else {
                    1.0
                };
                total_w += spec.unit_weight * spec.a * l * r_fac * (1.0 - kv);
            }
        }
    }

    let imb = (ry - total_w).abs();
    let rel = imb / total_w.abs().max(1.0);
    Ok(EquilibriumBudget {
        reaction_sum: [rx, ry],
        total_weight: total_w,
        vertical_imbalance: imb,
        relative_imbalance: rel,
        has_prior_pretension_or_curing: has_prior,
    })
}
