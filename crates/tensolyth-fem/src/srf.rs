//! Strength Reduction Factor (SRF) slope/tunnel stability analysis by bracketing + bisection.
//!
//! Fixes audited bugs:
//! - Finding #3 (High): Reduces ALL plastic materials (Mohr-Coulomb, Drucker-Prager, Von Mises,
//!   Hoek-Brown, Modified Cam-Clay) and interfaces consistently — never silently skipping them.
//! - Finding #4 (Medium): Runs each trial with the exact model stages (preserving `load_split`
//!   consistency between `F = 1.0` and `F != 1.0`).
//! - Finding #7 (Medium): Validates `growth > 1.0`, `tol > 0.0`, and `f_first > 0.0`.
//! - Finding #9 (Low): Masks scalar slip DOFs (`NaN`) so they never contaminate `max_disp`.
//! - Finding #10 (Low): Caches seepage solutions across SRF trials so hydraulic flow is only
//!   solved once.

use crate::seepage::SeepageResult;
use crate::static_solver::run_model_internal;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, Ordering};
use tensolyth_core::{Result, TensoLythError};
use tensolyth_model::Model;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SrfTrial {
    pub factor: f64,
    pub converged: bool,
    pub max_disp: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SrfResult {
    /// Accepted factor of safety (highest converged SRF within `tol`).
    pub factor: f64,
    pub bracket: (f64, f64),
    pub trials: Vec<SrfTrial>,
    /// Nodal displacements `[ux, uy]` at the highest converged trial.
    pub u_safe: Vec<[f64; 2]>,
}

#[derive(Debug, Clone)]
pub struct SrfOptions {
    pub f_first: f64,
    pub growth: f64,
    pub tol: f64,
    pub max_bracket: usize,
    pub max_bisect: usize,
}

impl Default for SrfOptions {
    fn default() -> Self {
        Self {
            f_first: 1.0,
            growth: 1.5,
            tol: 0.02,
            max_bracket: 15,
            max_bisect: 25,
        }
    }
}

impl SrfOptions {
    pub fn validate(&self) -> Result<()> {
        if !self.f_first.is_finite() || self.f_first <= 0.0 {
            return Err(TensoLythError::Model("SRF f_first must be > 0".into()));
        }
        if !self.growth.is_finite() || self.growth <= 1.0 {
            return Err(TensoLythError::Model("SRF growth must be > 1.0".into()));
        }
        if !self.tol.is_finite() || self.tol <= 0.0 {
            return Err(TensoLythError::Model("SRF tol must be > 0".into()));
        }
        Ok(())
    }
}

/// Compute Strength Reduction Factor (SRF) by bracketing and bisection.
pub fn strength_reduction(
    model: &Model,
    opts: &SrfOptions,
    cancel: Option<&AtomicBool>,
) -> Result<SrfResult> {
    model.validate()?;
    opts.validate()?;

    let has_plastic = model.materials.values().any(|m| m.is_plastic())
        || model.interfaces.values().any(|i| i.c > 0.0 || i.phi > 0.0);
    if !has_plastic {
        return Err(TensoLythError::Model(
            "SRF requires at least one plastic material or frictional/cohesive interface".into(),
        ));
    }

    let mut seep_cache: BTreeMap<usize, (Vec<Vec<f64>>, Option<SeepageResult>)> = BTreeMap::new();
    let mut trials = Vec::new();
    let mut u_safe = vec![[0.0; 2]; model.mesh.nn()];

    let mut run_trial = |f: f64| -> Result<(bool, f64, Vec<[f64; 2]>)> {
        if let Some(flag) = cancel {
            if flag.load(Ordering::Relaxed) {
                return Err(TensoLythError::Cancelled);
            }
        }
        let mut trial_model = model.clone();
        for mat in trial_model.materials.values_mut() {
            *mat = mat.with_strength_factor(f);
        }
        for iface in trial_model.interfaces.values_mut() {
            *iface = iface.with_strength_factor(f);
        }
        match run_model_internal(&trial_model, cancel, &mut |_| {}, Some(&mut seep_cache)) {
            Ok((stages, _, _)) => {
                let u = stages
                    .last()
                    .map(|s| s.u.clone())
                    .unwrap_or_else(|| vec![[0.0; 2]; model.mesh.nn()]);
                // Scalar slip nodes are already masked to NaN in StageResult.u (Audit #9).
                let max_d = u
                    .iter()
                    .filter(|p| p[0].is_finite() && p[1].is_finite())
                    .map(|p| p[0].hypot(p[1]))
                    .fold(0.0_f64, f64::max);
                trials.push(SrfTrial {
                    factor: f,
                    converged: true,
                    max_disp: max_d,
                });
                Ok((true, max_d, u))
            }
            Err(TensoLythError::Cancelled) => Err(TensoLythError::Cancelled),
            Err(
                TensoLythError::Convergence(_)
                | TensoLythError::SingularSystem(_)
                | TensoLythError::MaterialIntegration(_),
            ) => {
                trials.push(SrfTrial {
                    factor: f,
                    converged: false,
                    max_disp: f64::NAN,
                });
                Ok((false, f64::NAN, Vec::new()))
            }
            Err(e) => Err(e),
        }
    };

    // 1. Bracket [f_lo (converged), f_hi (failed)].
    let (ok0, _, u0) = run_trial(opts.f_first)?;
    let (mut f_lo, mut f_hi);
    if ok0 {
        f_lo = opts.f_first;
        u_safe = u0;
        let mut f = opts.f_first * opts.growth;
        let mut found_hi = None;
        for _ in 0..opts.max_bracket {
            let (ok, _, u) = run_trial(f)?;
            if ok {
                f_lo = f;
                u_safe = u;
                f *= opts.growth;
            } else {
                found_hi = Some(f);
                break;
            }
        }
        f_hi = found_hi.ok_or_else(|| {
            TensoLythError::Convergence(format!("SRF did not fail up to F={f:.3}"))
        })?;
    } else {
        f_hi = opts.f_first;
        let mut f = opts.f_first / opts.growth;
        let mut found_lo = None;
        for _ in 0..opts.max_bracket {
            let (ok, _, u) = run_trial(f)?;
            if ok {
                found_lo = Some(f);
                u_safe = u;
                break;
            } else {
                f_hi = f;
                f /= opts.growth;
            }
        }
        f_lo = found_lo.ok_or_else(|| {
            TensoLythError::Convergence(format!("SRF failed even down to F={f:.3}"))
        })?;
    }

    // 2. Bisect until f_hi - f_lo <= tol.
    for _ in 0..opts.max_bisect {
        if f_hi - f_lo <= opts.tol {
            break;
        }
        let mid = 0.5 * (f_lo + f_hi);
        let (ok, _, u) = run_trial(mid)?;
        if ok {
            f_lo = mid;
            u_safe = u;
        } else {
            f_hi = mid;
        }
    }

    Ok(SrfResult {
        factor: f_lo,
        bracket: (f_lo, f_hi),
        trials,
        u_safe,
    })
}
