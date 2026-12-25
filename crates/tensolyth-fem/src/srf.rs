//! Strength Reduction Factor (SRF) slope/tunnel stability analysis by bracketing + bisection.
//!
//! - Reduces all plastic materials (Mohr-Coulomb, Drucker-Prager, Von Mises, Hoek-Brown, Modified
//!   Cam-Clay) and interfaces, except those that are excluded or outside the search area.
//! - Runs every trial with the exact stages of the model, so `F = 1` is the ordinary analysis.
//! - Solves seepage once and uses it in all trials.

use crate::nonlinear::SolveProgress;
use crate::seepage::SeepageResult;
use crate::static_solver::{run_model_internal, KeptStrength, SolveResult};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicBool, Ordering};
use tensolyth_core::{Result, TensoLythError};
use tensolyth_model::Model;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SrfTrial {
    pub factor: f64,
    /// Whether every stage found equilibrium.
    pub converged: bool,
    /// Largest displacement from the undeformed ground to the last stage, resets included; `NaN`
    /// without equilibrium.
    #[serde(deserialize_with = "crate::nan_json::value")]
    pub max_disp: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SrfResult {
    /// Accepted factor of safety (highest converged SRF within `tol`).
    pub factor: f64,
    pub bracket: (f64, f64),
    pub trials: Vec<SrfTrial>,
    /// The last stage at `factor`, on the verge of failure. It is the only stage in here, and its
    /// name tells the factor. Displacements and strains count from the undeformed ground. Files from before it was kept do not have it.
    #[serde(default)]
    pub critical: Option<SolveResult>,
    /// What the analysis was run with.
    #[serde(default)]
    pub options: Option<SrfOptions>,
}

/// What a running analysis reports.
#[derive(Debug, Clone)]
pub enum SrfProgress {
    /// A step of trial `number`, counted from 1.
    Step {
        number: usize,
        factor: f64,
        solve: SolveProgress,
    },
    Trial(SrfTrial),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct SrfOptions {
    pub f_first: f64,
    /// Smallest and largest factor to try.
    pub f_min: f64,
    pub f_max: f64,
    pub growth: f64,
    pub tol: f64,
    pub max_bracket: usize,
    pub max_bisect: usize,
    /// Opposite corners of the search area. Elements centered outside keep their strength.
    pub search_area: Option<[[f64; 2]; 2]>,
    /// Materials that keep their strength.
    pub excluded_materials: BTreeSet<String>,
    /// Interfaces that keep their strength.
    pub excluded_interfaces: BTreeSet<String>,
}

impl Default for SrfOptions {
    fn default() -> Self {
        Self {
            f_first: 1.0,
            f_min: 0.01,
            f_max: 100.0,
            growth: 1.5,
            tol: 0.02,
            max_bracket: 15,
            max_bisect: 25,
            search_area: None,
            excluded_materials: BTreeSet::new(),
            excluded_interfaces: BTreeSet::new(),
        }
    }
}

impl SrfOptions {
    pub fn validate(&self) -> Result<()> {
        let fail = |what: &str| Err(TensoLythError::Model(format!("SRF {what}")));
        if !self.f_first.is_finite() || self.f_first <= 0.0 {
            return fail("f_first must be > 0");
        }
        if !(self.f_min > 0.0 && self.f_min <= self.f_first && self.f_first <= self.f_max)
            || !self.f_max.is_finite()
        {
            return fail("needs 0 < f_min <= f_first <= f_max");
        }
        if !self.growth.is_finite() || self.growth <= 1.0 {
            return fail("growth must be > 1.0");
        }
        if !self.tol.is_finite() || self.tol <= 0.0 {
            return fail("tol must be > 0");
        }
        if let Some([a, b]) = self.search_area {
            let size = |k: usize| (a[k] - b[k]).abs();
            if !(size(0) > 0.0 && size(1) > 0.0 && size(0).is_finite() && size(1).is_finite()) {
                return fail("search area must have a width and a height");
            }
        }
        Ok(())
    }

    fn in_area(&self, p: [f64; 2]) -> bool {
        self.search_area
            .is_none_or(|[a, b]| (0..2).all(|k| a[k].min(b[k]) <= p[k] && p[k] <= a[k].max(b[k])))
    }

    /// The model with the strengths that are searched divided by `f`.
    fn reduced(&self, model: &Model, f: f64) -> Model {
        let mut reduced = model.clone();
        for (name, mat) in &mut reduced.materials {
            if !self.excluded_materials.contains(name) {
                *mat = mat.with_strength_factor(f);
            }
        }
        for (name, iface) in &mut reduced.interfaces {
            if !self.excluded_interfaces.contains(name) {
                *iface = iface.with_strength_factor(f);
            }
        }
        reduced
    }

    /// Whether there is any strength to reduce.
    fn affects(&self, model: &Model) -> bool {
        let materials_of = |region: i32| {
            let staged = model.stages.iter().filter_map(move |s| s.material_override.get(&region));
            staged.chain(model.region_material.get(&region))
        };
        let plastic = |region: i32| {
            materials_of(region).any(|name| {
                !self.excluded_materials.contains(name)
                    && model.materials.get(name).is_some_and(|m| m.is_plastic())
            })
        };
        model.mesh.blocks.iter().any(|b| {
            let reducible = if b.is_interface() {
                let tag = b.tag.as_ref().filter(|t| !self.excluded_interfaces.contains(*t));
                tag.and_then(|t| model.interfaces.get(t)).is_some_and(|i| i.c > 0.0 || i.phi > 0.0)
            } else {
                b.region.is_some_and(plastic)
            };
            reducible && (0..b.ne()).any(|e| self.in_area(center(model, b.elem(e))))
        })
    }
}

fn center(model: &Model, nodes: &[usize]) -> [f64; 2] {
    let sum = nodes.iter().map(|&n| model.mesh.coords[n]);
    let sum = sum.fold([0.0; 2], |s, p| [s[0] + p[0], s[1] + p[1]]);
    sum.map(|v| v / nodes.len() as f64)
}

/// Compute Strength Reduction Factor (SRF) by bracketing and bisection.
pub fn strength_reduction(
    model: &Model,
    opts: &SrfOptions,
    cancel: Option<&AtomicBool>,
) -> Result<SrfResult> {
    strength_reduction_with_progress(model, opts, cancel, |_| {})
}

/// Like [`strength_reduction`], reporting solver steps and finished trials.
pub fn strength_reduction_with_progress(
    model: &Model,
    opts: &SrfOptions,
    cancel: Option<&AtomicBool>,
    mut on_progress: impl FnMut(SrfProgress),
) -> Result<SrfResult> {
    model.validate()?;
    opts.validate()?;
    if !opts.affects(model) {
        return Err(TensoLythError::Model(
            "SRF requires at least one plastic material or frictional/cohesive interface that is \
             not excluded and lies in the search area"
                .into(),
        ));
    }

    if let Some(stage) = model.stages.iter().find(|s| s.dynamics.is_some()) {
        return Err(TensoLythError::Model(format!(
            "stage '{}' is dynamic; strength reduction needs static stages, so use a seismic \
             coefficient instead",
            stage.name
        )));
    }
    let kept = opts.search_area.map(|_| KeptStrength {
        model,
        elements: model
            .mesh
            .blocks
            .iter()
            .map(|b| (0..b.ne()).map(|e| !opts.in_area(center(model, b.elem(e)))).collect())
            .collect(),
    });
    let mut seep_cache: BTreeMap<usize, (Vec<Vec<f64>>, Option<SeepageResult>)> = BTreeMap::new();
    let mut trials: Vec<SrfTrial> = Vec::new();
    let mut critical = None;

    // Returns whether the model is stable at `f`. Trials only get closer to failure from there on,
    // so the last stable one is the critical one.
    let mut stable_at = |f: f64| -> Result<bool> {
        if cancel.is_some_and(|flag| flag.load(Ordering::Relaxed)) {
            return Err(TensoLythError::Cancelled);
        }
        let number = trials.len() + 1;
        let mut on_step = |solve| on_progress(SrfProgress::Step { number, factor: f, solve });
        let solved = run_model_internal(
            &opts.reduced(model, f),
            cancel,
            &mut on_step,
            Some(&mut seep_cache),
            kept.as_ref(),
        );
        let max_disp = match solved {
            Ok((mut stages, state, _)) => {
                let mut last = stages.pop().ok_or_else(|| {
                    TensoLythError::Model("SRF requires at least one stage".into())
                })?;
                // Gravity already acts on the reduced strength, so much of the failure mechanism
                // comes before the displacements are reset.
                state.undo_resets(&mut last);
                last.name = format!("{} at SRF {f:.3}", last.name);
                let sizes = last.u.iter().map(|p| p[0].hypot(p[1])).filter(|d| d.is_finite());
                let largest = sizes.fold(0.0_f64, f64::max);
                critical = Some(SolveResult { stages: vec![last] });
                Some(largest)
            }
            Err(
                TensoLythError::Convergence(_)
                | TensoLythError::SingularSystem(_)
                | TensoLythError::MaterialIntegration(_),
            ) => None,
            Err(e) => return Err(e),
        };
        let trial = SrfTrial {
            factor: f,
            converged: max_disp.is_some(),
            max_disp: max_disp.unwrap_or(f64::NAN),
        };
        trials.push(trial.clone());
        on_progress(SrfProgress::Trial(trial));
        Ok(max_disp.is_some())
    };

    // 1. Bracket [f_lo (converged), f_hi (failed)].
    let (mut f_lo, mut f_hi);
    let mut f = opts.f_first;
    if stable_at(f)? {
        let mut failed = None;
        for _ in 0..opts.max_bracket {
            if f >= opts.f_max {
                break;
            }
            let next = (f * opts.growth).min(opts.f_max);
            if !stable_at(next)? {
                failed = Some(next);
                break;
            }
            f = next;
        }
        f_lo = f;
        f_hi = failed.ok_or_else(|| {
            TensoLythError::Convergence(format!("still stable at the largest SRF tried, {f:.3}"))
        })?;
    } else {
        let mut stable = None;
        f_hi = f;
        for _ in 0..opts.max_bracket {
            if f_hi <= opts.f_min {
                break;
            }
            let next = (f_hi / opts.growth).max(opts.f_min);
            if stable_at(next)? {
                stable = Some(next);
                break;
            }
            f_hi = next;
        }
        f_lo = stable.ok_or_else(|| {
            TensoLythError::Convergence(format!(
                "no equilibrium even at the smallest SRF tried, {f_hi:.3}"
            ))
        })?;
    }

    // 2. Bisect until f_hi - f_lo <= tol.
    for _ in 0..opts.max_bisect {
        if f_hi - f_lo <= opts.tol {
            break;
        }
        let mid = 0.5 * (f_lo + f_hi);
        if stable_at(mid)? {
            f_lo = mid;
        } else {
            f_hi = mid;
        }
    }

    Ok(SrfResult {
        factor: f_lo,
        bracket: (f_lo, f_hi),
        trials,
        critical,
        options: Some(opts.clone()),
    })
}
