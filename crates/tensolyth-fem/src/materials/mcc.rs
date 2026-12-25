//! Modified Cam-Clay (Borja & Lee, 1990) implicit constitutive model.
//!
//! Internal state `q = [eps_p_bar, pc]` where `pc > 0` is the preconsolidation pressure
//! (compression positive). Stress follows the core tension-positive convention, so
//! `p = -(sxx + syy + szz) / 3` (compression positive).
//!
//! Includes:
//! - Exact Borja-Lee hypoelastic coupling `dg_tr / d(dv) = beta * g_tr` in both elastic and
//!   elasto-plastic consistent tangents.
//! - Clean tensile / zero-confinement origin cutoff (`p -> 0, q -> 0`, `PlasticFlag::Apex`) so
//!   shallow slope/crest elements never fail local Newton under tensile unloading.

use super::{solve_small, strength_ratio, ConstitutiveModel, MaterialOutput};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};

#[derive(Debug, Clone)]
pub struct ModifiedCamClay {
    pub nu: f64,
    pub m: f64,
    pub lam: f64,
    pub kappa: f64,
    pub e0: f64,
    pub ocr: f64,
    pub p_min: f64,
    pub p_ref: f64,
    pub beta: f64,  // (1 + e0) / kappa
    pub theta: f64, // (1 + e0) / (lam - kappa)
    pub apex_stiffness_ratio: f64,
}

impl ModifiedCamClay {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        nu: f64,
        m: f64,
        lam: f64,
        kappa: f64,
        e0: f64,
        ocr: f64,
        p_min: f64,
        p_ref: f64,
    ) -> Result<Self> {
        Self::with_apex_ratio(nu, m, lam, kappa, e0, ocr, p_min, p_ref, 1e-4)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn with_apex_ratio(
        nu: f64,
        m: f64,
        lam: f64,
        kappa: f64,
        e0: f64,
        ocr: f64,
        p_min: f64,
        p_ref: f64,
        apex_stiffness_ratio: f64,
    ) -> Result<Self> {
        if !(-1.0 < nu && nu < 0.5) || m <= 0.0 || !(0.0 < kappa && kappa < lam) || e0 <= 0.0 {
            return Err(TensoLythError::Model(
                "ModifiedCamClay: invalid parameters".into(),
            ));
        }
        let beta = (1.0 + e0) / kappa;
        let theta = (1.0 + e0) / (lam - kappa);
        Ok(Self {
            nu,
            m,
            lam,
            kappa,
            e0,
            ocr,
            p_min,
            p_ref,
            beta,
            theta,
            apex_stiffness_ratio: apex_stiffness_ratio.max(1e-6),
        })
    }

    #[inline]
    fn k_at(&self, p: f64) -> f64 {
        self.beta * (p.max(0.0) + self.p_min)
    }

    #[inline]
    fn g_at(&self, k: f64) -> f64 {
        1.5 * k * (1.0 - 2.0 * self.nu) / (1.0 + self.nu)
    }

    fn elastic_d_from_kg(k: f64, g: f64) -> Tangent4 {
        let lam_e = k - (2.0 / 3.0) * g;
        let c11 = lam_e + 2.0 * g;
        [
            [c11, lam_e, lam_e, 0.0],
            [lam_e, c11, lam_e, 0.0],
            [lam_e, lam_e, c11, 0.0],
            [0.0, 0.0, 0.0, g],
        ]
    }
}

impl ConstitutiveModel for ModifiedCamClay {
    /// Here the whole stress is scaled, not the deviator: clay also yields without shear, so the
    /// factor is the preconsolidation pressure over that of the ellipse through the stress.
    fn strength_factor(&self, sig: &Stress4, q: &[f64]) -> Option<f64> {
        let p = -(sig[0] + sig[1] + sig[2]) / 3.0;
        let pc = q.get(1).copied().unwrap_or(self.p_ref);
        let tol = 1e-7 * pc.max(1.0);
        if p <= tol {
            return Some(1.0); // At the tension cutoff.
        }
        let s = [sig[0] + p, sig[1] + p, sig[2] + p];
        let j2 = 0.5 * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) + sig[3] * sig[3];
        Some(strength_ratio(pc, p + 3.0 * j2 / (self.m * self.m * p), tol))
    }

    fn n_internal(&self) -> usize {
        2 // [eps_p_bar, pc]
    }

    fn initial_internal(&self, sig: &Stress4) -> Vec<f64> {
        let p = (-(sig[0] + sig[1] + sig[2]) / 3.0).max(self.p_min);
        let s = [sig[0] + p, sig[1] + p, sig[2] + p, sig[3]];
        let j2 = 0.5 * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) + s[3] * s[3];
        let q = (3.0 * j2).sqrt();
        let p_eq = p + (q * q) / (self.m * self.m * p);
        let pc = (self.ocr * p_eq).max(self.p_ref.min(self.p_min * 2.0));
        vec![0.0, pc]
    }

    fn elastic_tangent(&self, sig: &Stress4, _q: &[f64]) -> Tangent4 {
        let p = -(sig[0] + sig[1] + sig[2]) / 3.0;
        let k = self.k_at(p);
        let g = self.g_at(k);
        Self::elastic_d_from_kg(k, g)
    }

    fn bulk_modulus(&self, sig: &Stress4, _q: &[f64]) -> f64 {
        let p = -(sig[0] + sig[1] + sig[2]) / 3.0;
        self.k_at(p)
    }

    fn integrate(
        &self,
        sig_old: &Stress4,
        deps: &Strain4,
        q_old: &[f64],
    ) -> Result<MaterialOutput> {
        let ep_bar_old = q_old.first().copied().unwrap_or(0.0);
        let pc_old = q_old.get(1).copied().unwrap_or(self.p_ref).max(self.p_min);

        // Compression-positive volumetric strain increment dv = -(dexx + deyy + dezz).
        let dv = -(deps[0] + deps[1] + deps[2]);
        let de_mean = (deps[0] + deps[1] + deps[2]) / 3.0;
        let de_dev = [
            deps[0] - de_mean,
            deps[1] - de_mean,
            deps[2] - de_mean,
            deps[3], // engineering shear
        ];

        let p_old = -(sig_old[0] + sig_old[1] + sig_old[2]) / 3.0;
        let s_old = [
            sig_old[0] + p_old,
            sig_old[1] + p_old,
            sig_old[2] + p_old,
            sig_old[3],
        ];

        // Borja-Lee logarithmic elastic trial mean pressure:
        // p_tr + p_min = (p_old.max(0) + p_min) * exp(beta * dv)
        let raw_arg_tr = self.beta * dv;
        let clip_tr = !(-50.0..=50.0).contains(&raw_arg_tr);
        let arg_tr = raw_arg_tr.clamp(-50.0, 50.0);
        let p_tr = (p_old.max(0.0) + self.p_min) * arg_tr.exp() - self.p_min;
        let k_tr = self.k_at(p_tr);
        let g_tr = self.g_at(k_tr);
        // Exact derivative dg_tr / d(dv): nonzero whenever p_tr > 0 and unclipped.
        let dgtr_ddv = if p_tr > 0.0 && !clip_tr {
            self.beta * g_tr
        } else {
            0.0
        };

        let ds_tr = [
            2.0 * g_tr * de_dev[0],
            2.0 * g_tr * de_dev[1],
            2.0 * g_tr * de_dev[2],
            g_tr * de_dev[3],
        ];
        let s_tr = [
            s_old[0] + ds_tr[0],
            s_old[1] + ds_tr[1],
            s_old[2] + ds_tr[2],
            s_old[3] + ds_tr[3],
        ];
        let j2_tr =
            0.5 * (s_tr[0] * s_tr[0] + s_tr[1] * s_tr[1] + s_tr[2] * s_tr[2]) + s_tr[3] * s_tr[3];
        let q_tr = (3.0 * j2_tr).sqrt();

        let m2 = self.m * self.m;
        let f_tr = q_tr * q_tr / m2 + p_tr * (p_tr - pc_old);
        let scale = (pc_old * pc_old).max(p_tr * p_tr).max(1.0);
        let m_vec = [1.0, 1.0, 1.0, 0.0];

        if p_tr >= 0.0 && f_tr <= 1e-10 * scale {
            let sig = [s_tr[0] - p_tr, s_tr[1] - p_tr, s_tr[2] - p_tr, s_tr[3]];
            let mut dep = Self::elastic_d_from_kg(k_tr, g_tr);
            // Include Borja-Lee hypoelastic coupling d(s_tr)/d(eps_v) = -(dg_tr/ddv / g_tr) * ds_tr * m^T.
            if dgtr_ddv != 0.0 {
                let ratio = dgtr_ddv / g_tr;
                for i in 0..4 {
                    for j_col in 0..3 {
                        dep[i][j_col] -= ratio * ds_tr[i] * m_vec[j_col];
                    }
                }
            }
            return Ok(MaterialOutput {
                sig,
                q: vec![ep_bar_old, pc_old],
                dep,
                flag: PlasticFlag::Elastic,
            });
        }

        // Local 3x3 Newton for (p, pc, dl):
        let mut p = p_tr.clamp(0.25 * self.p_min, pc_old);
        let mut pc = pc_old;
        let mut dl = 0.0_f64;

        let eval_res = |p: f64, pc: f64, dl: f64| -> ([f64; 3], f64, f64, bool, bool) {
            let evp = dl * (2.0 * p - pc);
            let a1_raw = self.beta * (dv - evp);
            let a2_raw = self.theta * evp;
            let clip1 = !(-50.0..=50.0).contains(&a1_raw);
            let clip2 = !(-50.0..=50.0).contains(&a2_raw);
            let e1 = (p_old.max(0.0) + self.p_min) * a1_raw.clamp(-50.0, 50.0).exp();
            let e2 = pc_old * a2_raw.clamp(-50.0, 50.0).exp();
            let denom = 1.0 + 6.0 * g_tr * dl / m2;
            let q = q_tr / denom;
            let r0 = (p + self.p_min) - e1;
            let r1 = pc - e2;
            let r2 = q * q / m2 + p * (p - pc);
            ([r0, r1, r2], e1, e2, clip1, clip2)
        };

        let mut converged = false;
        let mut final_e1 = 0.0;
        let mut final_e2 = 0.0;
        let mut final_clip1 = false;
        let mut final_clip2 = false;

        for _ in 0..60 {
            let (r, e1, e2, clip1, clip2) = eval_res(p, pc, dl);
            let err = (r[0].abs() / pc.max(1.0))
                .max(r[1].abs() / pc.max(1.0))
                .max(r[2].abs() / scale);
            if err < 1e-10 {
                converged = true;
                final_e1 = e1;
                final_e2 = e2;
                final_clip1 = clip1;
                final_clip2 = clip2;
                break;
            }
            let d1 = if clip1 { 0.0 } else { self.beta * e1 };
            let d2 = if clip2 { 0.0 } else { self.theta * e2 };
            let denom = 1.0 + 6.0 * g_tr * dl / m2;
            let q = q_tr / denom;
            let dq_ddl = -q * (6.0 * g_tr / m2) / denom;

            let j = [
                [1.0 + d1 * 2.0 * dl, -d1 * dl, d1 * (2.0 * p - pc)],
                [-d2 * 2.0 * dl, 1.0 + d2 * dl, -d2 * (2.0 * p - pc)],
                [2.0 * p - pc, -p, 2.0 * q * dq_ddl / m2],
            ];
            let Some(step) = solve_small(j, [-r[0], -r[1], -r[2]]) else {
                break;
            };

            // Damped backtracking update so p/pc/dl stay inside well-behaved domain.
            let mut alpha = 1.0_f64;
            let (mut p_next, mut pc_next, mut dl_next) = (p, pc, dl);
            let mut best_post = (r, e1, e2, clip1, clip2);
            let mut best_err = err;
            for _ in 0..6 {
                let p_cand = (p + alpha * step[0]).max(0.0);
                let pc_cand = (pc + alpha * step[1]).max(self.p_min);
                let dl_cand = (dl + alpha * step[2]).max(0.0);
                let post = eval_res(p_cand, pc_cand, dl_cand);
                let err_cand = (post.0[0].abs() / pc_cand.max(1.0))
                    .max(post.0[1].abs() / pc_cand.max(1.0))
                    .max(post.0[2].abs() / scale);
                p_next = p_cand;
                pc_next = pc_cand;
                dl_next = dl_cand;
                best_post = post;
                best_err = err_cand;
                if err_cand < err {
                    break;
                }
                alpha *= 0.5;
            }
            p = p_next;
            pc = pc_next;
            dl = dl_next;

            if best_err < 1e-10 {
                converged = true;
                final_e1 = best_post.1;
                final_e2 = best_post.2;
                final_clip1 = best_post.3;
                final_clip2 = best_post.4;
                break;
            }
        }

        // Tensile / zero-confinement apex cutoff: when trial mean pressure is tensile (`p_tr < 0`)
        // and no interior `p > 0` root exists on the dry side of the Cam-Clay ellipse, project cleanly
        // onto the zero-confinement origin `(p = 0, s = 0)` instead of failing local Newton.
        if !converged {
            if p_tr < 0.0 || p <= 1e-8 * pc_old {
                let evp_apex = (dv - (self.p_min / (p_old.max(0.0) + self.p_min)).ln() / self.beta)
                    .min(0.0);
                let pc_apex = (pc_old * (self.theta * evp_apex).clamp(-50.0, 50.0).exp())
                    .max(self.p_min);
                let k_min = self.k_at(0.0) * self.apex_stiffness_ratio;
                let g_min = self.g_at(k_min);
                let dep = Self::elastic_d_from_kg(k_min, g_min);
                let dq_p = ((2.0 / 9.0) * evp_apex * evp_apex + (q_tr / (3.0 * g_tr)).powi(2)).sqrt();
                return Ok(MaterialOutput {
                    sig: [0.0; 4],
                    q: vec![ep_bar_old + dq_p, pc_apex],
                    dep,
                    flag: PlasticFlag::Apex,
                });
            }
            return Err(TensoLythError::MaterialIntegration(
                "MCC local Newton did not converge".into(),
            ));
        }

        let denom = 1.0 + 6.0 * g_tr * dl / m2;
        let s_new = [
            s_tr[0] / denom,
            s_tr[1] / denom,
            s_tr[2] / denom,
            s_tr[3] / denom,
        ];
        let sig = [s_new[0] - p, s_new[1] - p, s_new[2] - p, s_new[3]];
        let q_new = q_tr / denom;
        let deps_q_p = 2.0 * dl * q_new / m2;

        // Consistent algorithmic tangent (including clip-consistent derivatives & dg_tr/ddv).
        let d1 = if final_clip1 { 0.0 } else { self.beta * final_e1 };
        let d2 = if final_clip2 { 0.0 } else { self.theta * final_e2 };
        let dq_ddl = -q_new * (6.0 * g_tr / m2) / denom;
        let j = [
            [1.0 + d1 * 2.0 * dl, -d1 * dl, d1 * (2.0 * p - pc)],
            [-d2 * 2.0 * dl, 1.0 + d2 * dl, -d2 * (2.0 * p - pc)],
            [2.0 * p - pc, -p, 2.0 * q_new * dq_ddl / m2],
        ];

        // Partial derivative of q_tr wrt dv via g_tr(dv):
        let dqtr_dgtr = if q_tr > 1e-30 {
            let dot = s_tr[0] * ds_tr[0]
                + s_tr[1] * ds_tr[1]
                + s_tr[2] * ds_tr[2]
                + 2.0 * s_tr[3] * ds_tr[3];
            1.5 * dot / (q_tr * g_tr)
        } else {
            0.0
        };
        let dqtr_ddv = dqtr_dgtr * dgtr_ddv;
        // At fixed (p, pc, dl), q = q_tr(dv) / (1 + 6 * g_tr(dv) * dl / m^2):
        let dq_ddv_fixed =
            (dqtr_ddv / denom) - (q_new / denom) * (6.0 * dl / m2) * dgtr_ddv;
        let dr2_ddv_fixed = 2.0 * q_new * dq_ddv_fixed / m2;

        let sol_dv =
            solve_small(j, [d1, 0.0, -dr2_ddv_fixed]).unwrap_or([k_tr, 0.0, 0.0]);
        let sol_dq =
            solve_small(j, [0.0, 0.0, -2.0 * q_new / (m2 * denom)]).unwrap_or([0.0, 0.0, 0.0]);

        let dp_ddv = sol_dv[0];
        let ddl_ddv = sol_dv[2];
        let dp_dqtr = sol_dq[0];
        let ddl_dqtr = sol_dq[2];

        let mut dep = [[0.0; 4]; 4];
        let p_dev = [
            [2.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0, 0.0],
            [-1.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0, 0.0],
            [-1.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0, 0.0],
            [0.0, 0.0, 0.0, 0.5],
        ];
        let n_s = if q_tr > 1e-30 {
            [
                s_tr[0] / q_tr,
                s_tr[1] / q_tr,
                s_tr[2] / q_tr,
                s_tr[3] / q_tr,
            ]
        } else {
            [0.0; 4]
        };

        // Total derivative of s_new = s_tr / denom:
        // ds_new / d(eps_dev_part) + ds_new / d(dv) * (-m^T):
        let ddenom_ddv = (6.0 / m2) * (dgtr_ddv * dl + g_tr * ddl_ddv);
        let ddenom_dqtr = (6.0 * g_tr / m2) * ddl_dqtr;
        let ds_ddv = [
            (ds_tr[0] * (dgtr_ddv / g_tr)) / denom - s_new[0] * (ddenom_ddv / denom),
            (ds_tr[1] * (dgtr_ddv / g_tr)) / denom - s_new[1] * (ddenom_ddv / denom),
            (ds_tr[2] * (dgtr_ddv / g_tr)) / denom - s_new[2] * (ddenom_ddv / denom),
            (ds_tr[3] * (dgtr_ddv / g_tr)) / denom - s_new[3] * (ddenom_ddv / denom),
        ];
        let dq_dqtr = 1.0 / denom - q_new * (ddenom_dqtr / denom);

        for i in 0..4 {
            for j_col in 0..4 {
                dep[i][j_col] = dp_ddv * m_vec[i] * m_vec[j_col]
                    - dp_dqtr * 3.0 * g_tr * m_vec[i] * n_s[j_col]
                    + (2.0 * g_tr / denom) * p_dev[i][j_col]
                    + (dq_dqtr - 1.0 / denom) * 3.0 * g_tr * n_s[i] * n_s[j_col]
                    - ds_ddv[i] * m_vec[j_col];
            }
        }

        Ok(MaterialOutput {
            sig,
            q: vec![ep_bar_old + deps_q_p.abs(), pc],
            dep,
            flag: PlasticFlag::Shear,
        })
    }
}
