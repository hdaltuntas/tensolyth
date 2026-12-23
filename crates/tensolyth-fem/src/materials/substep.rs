//! Explicit adaptive substepping (Sloan 1987 modified Euler) with Kuhn-Tucker-consistent
//! yield drift correction.
//!
//! Fixes audited bugs (Finding #1):
//! - Checks `if fv <= ftol { break; }` instead of `abs(fv) <= ftol`, preventing negative
//!   plastic multiplier `dl < 0` on elastic unloading inside the yield surface.
//! - Guards denominator `a @ Db + H <= 0` in drift correction and continuum tangent.
//! - Returns the elastic tangent `D` when the final substep unloaded elastically.

use super::mat4_vec;
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};

pub trait SmoothYieldModel {
    fn elastic_d(&self) -> Tangent4;
    fn f_yield(&self, sig: &Stress4, q: f64) -> f64;
    fn df_dsig(&self, sig: &Stress4, q: f64) -> [f64; 4];
    fn dg_dsig(&self, sig: &Stress4, q: f64) -> [f64; 4];
    fn hardening_h(&self, sig: &Stress4, q: f64) -> f64;
    fn dq_dlam(&self, sig: &Stress4, q: f64) -> f64;
}

#[inline]
fn dot4(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

fn plastic_step<M: SmoothYieldModel>(
    model: &M,
    sig: &Stress4,
    q: f64,
    deps: &Strain4,
) -> ([f64; 4], f64, bool) {
    let d = model.elastic_d();
    let dsig_e = mat4_vec(&d, deps);
    let a = model.df_dsig(sig, q);
    let b = model.dg_dsig(sig, q);
    let db = mat4_vec(&d, &b);
    let h = model.hardening_h(sig, q);
    let denom = dot4(&a, &db) + h;
    if denom <= 1e-30 {
        return (dsig_e, 0.0, false);
    }
    let num = dot4(&a, &dsig_e);
    if num <= 0.0 {
        return (dsig_e, 0.0, false);
    }
    let dlam = num / denom;
    let dsig = [
        dsig_e[0] - dlam * db[0],
        dsig_e[1] - dlam * db[1],
        dsig_e[2] - dlam * db[2],
        dsig_e[3] - dlam * db[3],
    ];
    let dq = dlam * model.dq_dlam(sig, q);
    (dsig, dq, true)
}

pub fn integrate_substep<M: SmoothYieldModel>(
    model: &M,
    sig_old: &Stress4,
    deps: &Strain4,
    q_old: f64,
    stol: f64,
    ftol: f64,
) -> Result<(Stress4, f64, Tangent4, PlasticFlag)> {
    let d = model.elastic_d();
    let dsig_tot = mat4_vec(&d, deps);
    let sig_tr = [
        sig_old[0] + dsig_tot[0],
        sig_old[1] + dsig_tot[1],
        sig_old[2] + dsig_tot[2],
        sig_old[3] + dsig_tot[3],
    ];
    if model.f_yield(&sig_tr, q_old) <= ftol {
        return Ok((sig_tr, q_old, d, PlasticFlag::Elastic));
    }

    let mut sig = *sig_old;
    let q = q_old;
    let mut rem_deps = *deps;
    // Elastic-to-plastic yield-surface intersection fraction `alpha` (Sloan 1987).
    if model.f_yield(&sig, q) < -ftol {
        let mut lo = 0.0_f64;
        let mut hi = 1.0_f64;
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            let s_m = [
                sig_old[0] + mid * dsig_tot[0],
                sig_old[1] + mid * dsig_tot[1],
                sig_old[2] + mid * dsig_tot[2],
                sig_old[3] + mid * dsig_tot[3],
            ];
            let fm = model.f_yield(&s_m, q);
            if fm.abs() <= ftol {
                lo = mid;
                hi = mid;
                break;
            }
            if fm < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let alpha = 0.5 * (lo + hi);
        for k in 0..4 {
            sig[k] = sig_old[k] + alpha * dsig_tot[k];
            rem_deps[k] = (1.0 - alpha) * deps[k];
        }
    }

    let mut q = q;
    let mut t = 0.0_f64;
    let mut dt = 1.0_f64;
    let mut ever_plastic = true;
    let mut last_plastic = true;

    for _ in 0..2000 {
        if t >= 1.0 - 1e-12 {
            break;
        }
        dt = dt.min(1.0 - t);
        let de = [
            rem_deps[0] * dt,
            rem_deps[1] * dt,
            rem_deps[2] * dt,
            rem_deps[3] * dt,
        ];

        let (ds1, dq1, p1) = plastic_step(model, &sig, q, &de);
        let s_mid = [
            sig[0] + ds1[0],
            sig[1] + ds1[1],
            sig[2] + ds1[2],
            sig[3] + ds1[3],
        ];
        let q_mid = q + dq1;
        let (ds2, dq2, p2) = plastic_step(model, &s_mid, q_mid, &de);

        let err_vec = [
            0.5 * (ds2[0] - ds1[0]),
            0.5 * (ds2[1] - ds1[1]),
            0.5 * (ds2[2] - ds1[2]),
            0.5 * (ds2[3] - ds1[3]),
        ];
        let err_norm = dot4(&err_vec, &err_vec).sqrt();
        let sig_norm = dot4(&s_mid, &s_mid).sqrt().max(1.0);
        let r = err_norm / sig_norm;

        if r <= stol || dt <= 1e-6 {
            sig = [
                sig[0] + 0.5 * (ds1[0] + ds2[0]),
                sig[1] + 0.5 * (ds1[1] + ds2[1]),
                sig[2] + 0.5 * (ds1[2] + ds2[2]),
                sig[3] + 0.5 * (ds1[3] + ds2[3]),
            ];
            q += 0.5 * (dq1 + dq2);
            last_plastic = p1 || p2;
            ever_plastic |= last_plastic;

            // FIX (Audit #1): Kuhn-Tucker-consistent drift correction ONLY when fv > ftol!
            for _ in 0..10 {
                let fv = model.f_yield(&sig, q);
                if fv <= ftol {
                    break;
                }
                let a = model.df_dsig(&sig, q);
                let b = model.dg_dsig(&sig, q);
                let db = mat4_vec(&d, &b);
                let h = model.hardening_h(&sig, q);
                let denom = dot4(&a, &db) + h;
                if denom <= 1e-30 {
                    return Err(TensoLythError::MaterialIntegration(
                        "substep drift correction hit non-positive denominator".into(),
                    ));
                }
                let dl = fv / denom;
                for i in 0..4 {
                    sig[i] -= dl * db[i];
                }
                q += dl * model.dq_dlam(&sig, q);
                last_plastic = true;
                ever_plastic = true;
            }

            t += dt;
            let fac = if r > 1e-16 {
                (0.9 * (stol / r).sqrt()).clamp(0.5, 2.0)
            } else {
                2.0
            };
            dt *= fac;
        } else {
            let fac = (0.9 * (stol / r).sqrt()).clamp(0.1, 0.5);
            dt *= fac;
        }
    }

    // FIX (Audit #1): return elastic tangent if final substep unloaded elastically,
    // and guard denominator <= 0.
    let mut dep = d;
    if last_plastic {
        let a = model.df_dsig(&sig, q);
        let b = model.dg_dsig(&sig, q);
        let db = mat4_vec(&d, &b);
        let ad = mat4_vec(&d, &a);
        let h = model.hardening_h(&sig, q);
        let denom = dot4(&a, &db) + h;
        if denom > 1e-30 {
            for i in 0..4 {
                for j in 0..4 {
                    dep[i][j] -= db[i] * ad[j] / denom;
                }
            }
        }
    }

    let flag = if ever_plastic {
        PlasticFlag::Shear
    } else {
        PlasticFlag::Elastic
    };
    Ok((sig, q, dep, flag))
}
