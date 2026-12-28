//! Adaptive load-stepping nonlinear Newton-Raphson / mNR / hybrid / initial-stiffness solver.

use crate::linsolve::{CscMatrix, SparseLU, SymbolicCache};
use std::sync::atomic::{AtomicBool, Ordering};
use tensolyth_core::{Result, TensoLythError};
use tensolyth_model::{NonlinearMethod, SolverSettings};

/// Callback output of evaluating the internal force and optional tangent matrix at `u_trial`.
pub struct EvalResult {
    pub f_int: Vec<f64>,
    pub k_tan: Option<CscMatrix>,
}

/// Progress update emitted during nonlinear solve.
#[derive(Debug, Clone)]
pub struct SolveProgress {
    pub stage_index: usize,
    pub stage_name: String,
    pub lam: f64,
    pub iter: usize,
    pub rel_force: f64,
}

#[derive(Debug, Clone)]
pub struct NonlinearStats {
    pub steps: usize,
    pub total_iters: usize,
    pub final_rel_force: f64,
}

/// Time in a stage, which goes with the load factor.
pub struct TimeSteps {
    /// Load factors at the ends of the time steps, the last one being 1.
    pub ends: Vec<f64>,
    /// Prescribed unknowns from this one on change at once instead of with the load factor.
    pub sudden_from: usize,
}

/// Smallest force that residuals are measured by [kN], far below any that matters.
const LEAST_FORCE: f64 = 1e-9;

/// Most parts that a time step is cut into. Ground that fails while its water flows can keep moving
/// in ever so small steps, each of which converges.
const MOST_PARTS: usize = 100;

/// Iterations of a load step in a strength reduction that may pass without any way to a smaller
/// residual. Its last trials are beyond failure, where searching on only takes time. Elsewhere the
/// search goes on, since about one wall in fifty close to failure ended too early with this limit.
pub const MOST_LOST_IN_TRIALS: usize = 1;

/// Solve a nonlinear incremental stage from `lam = 0` to `lam = 1` with adaptive step cutting.
///
/// Target external force at load factor `lam` is `f_base + lam * (f_target - f_base)`.
/// Prescribed Dirichlet DOFs ramp linearly from `u_base[d]` to `u_base[d] + du_prescribed[d]`.
/// `eval` and `commit` get the load factor as well. A load step is given up once more than
/// `most_lost` iterations found no way to a smaller residual.
#[allow(clippy::too_many_arguments)]
pub fn solve_nonlinear<F, C, P>(
    ndof: usize,
    u_start: &[f64],
    f_base: &[f64],
    f_target: &[f64],
    fixed_dofs: &[(usize, f64)], // (dof, total_delta_u_over_stage)
    settings: &SolverSettings,
    is_linear: bool,
    cancel: Option<&AtomicBool>,
    time: Option<&TimeSteps>,
    most_lost: usize,
    mut eval: F,
    mut commit: C,
    mut on_progress: P,
) -> Result<(Vec<f64>, Vec<f64>, NonlinearStats)>
where
    F: FnMut(&[f64], f64, bool) -> Result<EvalResult>,
    C: FnMut(&[f64], f64) -> Result<()>,
    P: FnMut(f64, usize, f64),
{
    if ndof == 0 {
        return Ok((
            Vec::new(),
            Vec::new(),
            NonlinearStats { steps: 0, total_iters: 0, final_rel_force: 0.0 },
        ));
    }

    let mut is_fixed = vec![false; ndof];
    let mut fixed_delta = vec![0.0; ndof];
    for &(d, du) in fixed_dofs {
        if d < ndof {
            is_fixed[d] = true;
            fixed_delta[d] = du;
        }
    }
    let mut free_map = vec![usize::MAX; ndof];
    let mut free_dofs = Vec::new();
    for d in 0..ndof {
        if !is_fixed[d] {
            free_map[d] = free_dofs.len();
            free_dofs.push(d);
        }
    }
    let nf = free_dofs.len();

    let mut df_stage = vec![0.0; ndof];
    let mut df_free_norm2 = 0.0;
    for d in 0..ndof {
        df_stage[d] = f_target[d] - f_base[d];
        if !is_fixed[d] {
            df_free_norm2 += df_stage[d] * df_stage[d];
        }
    }
    let has_external_load =
        df_free_norm2 > 0.0 || f_target.iter().enumerate().any(|(d, &v)| !is_fixed[d] && v != 0.0);
    let load_scale = df_free_norm2
        .sqrt()
        .max(
            f_target
                .iter()
                .enumerate()
                .filter(|(d, _)| !is_fixed[*d])
                .map(|(_, v)| v * v)
                .sum::<f64>()
                .sqrt(),
        )
        .max(LEAST_FORCE);

    let mut f_scale = load_scale;

    let mut sym_cache = SymbolicCache::new();

    // Helper: extract free-DOF submatrix and factorize (reusing symbolic pattern across NR steps).
    let mut factorize_free = |k_full: &CscMatrix| -> Result<SparseLU> {
        let mut sb = crate::linsolve::SparseBuilder::with_capacity(nf, k_full.values.len());
        for c in 0..ndof {
            let fc = free_map[c];
            if fc == usize::MAX {
                continue;
            }
            for p in k_full.col_ptr[c]..k_full.col_ptr[c + 1] {
                let fr = free_map[k_full.row_idx[p]];
                if fr != usize::MAX {
                    sb.add(fr, fc, k_full.values[p]);
                }
            }
        }
        let csc = sb.to_csc()?;
        SparseLU::factorize_with_cache(&csc, &mut sym_cache)
    };

    let mut u_comm = u_start.to_vec();
    let mut lam = 0.0_f64;
    let mut dlam = if is_linear || time.is_some() {
        1.0
    } else {
        settings.dlam0.clamp(settings.dlam_min, 1.0)
    };
    let mut steps = 0usize;
    // End of the current time step, and the parts of it so far.
    let mut parts = (0.0, 0usize);
    let mut total_iters = 0usize;
    let mut final_rel = 0.0_f64;
    let mut cached_lu: Option<SparseLU> = None;
    // Whether the step before did not converge.
    let mut failed = false;

    while lam < 1.0 - 1e-12 {
        if let Some(flag) = cancel {
            if flag.load(Ordering::Relaxed) {
                return Err(TensoLythError::Cancelled);
            }
        }
        let end = time.and_then(|t| t.ends.iter().copied().find(|&end| end > lam + 1e-12));
        let end = end.unwrap_or(1.0).min(1.0);
        if parts.0 != end {
            parts = (end, 0);
        }
        parts.1 += 1;
        if time.is_some() && parts.1 > MOST_PARTS {
            return Err(TensoLythError::Convergence(format!(
                "the ground keeps moving after {:.2} % of the time; if it should be stable, use \
                 more time steps",
                100.0 * lam
            )));
        }
        let dlam_try = dlam.min(end - lam);
        let lam_try = if dlam < end - lam { lam + dlam_try } else { end };

        let mut f_ext_try = vec![0.0; ndof];
        for d in 0..ndof {
            f_ext_try[d] = f_base[d] + lam_try * df_stage[d];
        }

        let mut u_try = u_comm.clone();
        for &(d, du) in fixed_dofs {
            if d < ndof {
                let sudden = time.is_some_and(|t| d >= t.sudden_from);
                u_try[d] = u_start[d] + if sudden { du } else { lam_try * du };
            }
        }

        let mut converged = false;
        let mut step_iters = 0usize;
        let mut prev_r_norm = f64::INFINITY;
        // Iterations of this step that found no way to a smaller residual.
        let mut lost = 0;
        let mut need_refactor =
            cached_lu.is_none() || settings.method == NonlinearMethod::NewtonRaphson;

        for iter in 0..settings.max_iter {
            if let Some(flag) = cancel {
                if flag.load(Ordering::Relaxed) {
                    return Err(TensoLythError::Cancelled);
                }
            }
            step_iters = iter + 1;
            total_iters += 1;

            let want_k = match settings.method {
                NonlinearMethod::NewtonRaphson => true,
                NonlinearMethod::ModifiedNewton => iter == 0 || need_refactor,
                NonlinearMethod::Hybrid => iter == 0 || need_refactor,
                NonlinearMethod::InitialStiffness => cached_lu.is_none(),
            };

            let ev = match eval(&u_try, lam_try, want_k) {
                Ok(e) => e,
                Err(TensoLythError::MaterialIntegration(_)) => {
                    converged = false;
                    break;
                }
                Err(e) => return Err(e),
            };

            // Under pure displacement control (zero external free-DOF loads), scale residual
            // against internal/reaction force magnitude. Loads below 1 kN count as that much only
            // if the ground carries it, so that small models are solved as closely as large ones.
            let fint_norm = ev.f_int.iter().map(|v| v * v).sum::<f64>().sqrt();
            if fint_norm.is_finite() && fint_norm > 0.0 {
                f_scale = match has_external_load {
                    true => load_scale.max(fint_norm.min(1.0)),
                    false => fint_norm,
                };
            }

            // Residual on free DOFs: R = f_ext - f_int.
            let mut rf = vec![0.0; nf];
            let mut r_norm2 = 0.0;
            for (fi, &d) in free_dofs.iter().enumerate() {
                let r = f_ext_try[d] - ev.f_int[d];
                rf[fi] = r;
                r_norm2 += r * r;
            }
            let r_norm = r_norm2.sqrt();
            let rel_force = r_norm / f_scale;
            final_rel = rel_force;
            on_progress(lam_try, step_iters, rel_force);

            // Check force convergence before solving if already converged (after at least 1 step or exact zero residual).
            if nf == 0 || (rel_force < settings.tol_force && (iter > 0 || rel_force <= 1e-30)) {
                converged = true;
                break;
            }

            if want_k {
                if let Some(ref k) = ev.k_tan {
                    match factorize_free(k) {
                        Ok(lu) => {
                            cached_lu = Some(lu);
                            need_refactor = false;
                        }
                        Err(TensoLythError::SingularSystem(_)) => {
                            // If a local apex/yield causes a singular tangent mid-iteration,
                            // reuse the last valid factorization (modified-NR fallback) before
                            // giving up and cutting the load step.
                            if cached_lu.is_none() || iter > 4 {
                                converged = false;
                                break;
                            }
                        }
                        Err(e) => return Err(e),
                    }
                }
            }

            let Some(ref lu) = cached_lu else {
                converged = false;
                break;
            };
            let ddu = match lu.solve(&rf) {
                Ok(sol) => sol,
                Err(TensoLythError::SingularSystem(_)) => {
                    converged = false;
                    break;
                }
                Err(e) => return Err(e),
            };

            let g_curr: f64 = ddu.iter().zip(&rf).map(|(a, b)| a * b).sum();

            // Optional backtracking line search.
            let mut alpha = 1.0_f64;
            if settings.line_search && iter > 0 && g_curr > 0.0 {
                let mut u_ls = u_try.clone();
                for _ in 0..5 {
                    for (fi, &d) in free_dofs.iter().enumerate() {
                        u_ls[d] = u_try[d] + alpha * ddu[fi];
                    }
                    if let Ok(ev_ls) = eval(&u_ls, lam_try, false) {
                        let g_ls: f64 = free_dofs
                            .iter()
                            .enumerate()
                            .map(|(fi, &d)| ddu[fi] * (f_ext_try[d] - ev_ls.f_int[d]))
                            .sum();
                        if g_ls.abs() <= 0.8 * g_curr.abs() {
                            break;
                        }
                    }
                    alpha *= 0.5;
                }
            }

            // Where little more than friction holds a piece of ground, full Newton steps overshoot
            // however small the load step is. After a failure, only steps that do not make the
            // residual much worse are taken.
            if failed && !settings.line_search {
                let from = u_try.clone();
                let limit = if iter == 0 { 2.0 * r_norm } else { 1.05 * r_norm };
                let mut found = false;
                let mut best_alpha = alpha;
                let mut best_r = f64::INFINITY;
                for _ in 0..6 {
                    for (fi, &d) in free_dofs.iter().enumerate() {
                        u_try[d] = from[d] + alpha * ddu[fi];
                    }
                    let residual = eval(&u_try, lam_try, false).map(|ev| {
                        let off = |&d: &usize| (f_ext_try[d] - ev.f_int[d]).powi(2);
                        free_dofs.iter().map(off).sum::<f64>().sqrt()
                    });
                    if let Ok(r) = residual {
                        if r < best_r {
                            best_r = r;
                            best_alpha = alpha;
                        }
                        if r <= limit {
                            found = true;
                            break;
                        }
                    }
                    alpha *= 0.5;
                }
                if !found && best_r.is_finite() {
                    alpha = best_alpha;
                }
                u_try = from;
                lost += usize::from(!found);
                if lost > most_lost {
                    break;
                }
            }

            for (fi, &d) in free_dofs.iter().enumerate() {
                u_try[d] += alpha * ddu[fi];
            }

            // For linear problems, one exact solve finishes the step.
            if is_linear {
                let ev_check = eval(&u_try, lam_try, false)?;
                let mut r2 = 0.0;
                for &d in &free_dofs {
                    let r = f_ext_try[d] - ev_check.f_int[d];
                    r2 += r * r;
                }
                final_rel = r2.sqrt() / f_scale;
                if final_rel < settings.tol_force.max(1e-6) {
                    converged = true;
                    break;
                }
            }

            if settings.method == NonlinearMethod::Hybrid
                && r_norm > settings.hybrid_ratio * prev_r_norm
            {
                need_refactor = true;
            }
            prev_r_norm = r_norm;

            if !r_norm.is_finite() || r_norm > 1e8 * f_scale {
                converged = false;
                break;
            }
        }

        if converged {
            commit(&u_try, lam_try)?;
            u_comm = u_try;
            lam = lam_try;
            steps += 1;
            failed = false;
            if !is_linear && step_iters <= settings.fast_iter {
                let most = if time.is_some() { 1.0 } else { settings.dlam_max };
                dlam = (dlam * 1.5).min(most);
            }
        } else {
            // Cut load step and retry from last committed state.
            cached_lu = None;
            failed = true;
            // The first time steps are short, so there the limit goes by their size.
            let (tried, least) = match time {
                Some(t) => (dlam_try, settings.dlam_min * t.ends[0].min(1.0)),
                // What is left of the stage may be shorter than the least step already.
                None => (dlam_try, settings.dlam_min.min(0.25 * (1.0 - lam))),
            };
            dlam = 0.5 * tried;
            if dlam < least {
                return Err(TensoLythError::Convergence(format!(
                    "nonlinear solver did not converge at lam={lam:.4} (dlam={dlam:.2e} < dlam_min, rel={final_rel:.3e})"
                )));
            }
        }
    }

    // Final internal force evaluation for reactions: R_react = f_int - f_ext.
    let ev_final = eval(&u_comm, 1.0, false)?;
    let mut reactions = vec![0.0; ndof];
    for d in 0..ndof {
        if is_fixed[d] {
            reactions[d] = ev_final.f_int[d] - f_target[d];
        }
    }

    Ok((u_comm, reactions, NonlinearStats { steps, total_iters, final_rel_force: final_rel }))
}
