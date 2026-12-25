//! Generalized Hoek-Brown (2002) constitutive model in principal stress space.
//!
//! Tension-positive yield function:
//!   `f(s1, s3) = s1 - s3 - sigci * (s - mb * s1 / sigci)^a <= 0`
//! with tensile cutoff at the apex `s1 = s2 = s3 = s * sigci / mb`.
//! Plastic potential: Mohr-Coulomb linear potential with dilation angle `psi`.

use super::{
    equivalent_plastic_strain_principal, isotropic_elastic_d, isotropic_principal_d, mat4_vec,
    principal_tangent_from_active, reconstruct_from_principal, solve_small, spectral_decompose,
    mean_and_deviators, strength_ratio, ConstitutiveModel, MaterialOutput, MAX_STRENGTH_FACTOR,
};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};

/// Compute Generalized Hoek-Brown (2002) parameters `(mb, s, a)` from `(gsi, mi, d)`.
pub fn hb_parameters(gsi: f64, mi: f64, d: f64) -> (f64, f64, f64) {
    let mb = mi * ((gsi - 100.0) / (28.0 - 14.0 * d)).exp();
    let s = ((gsi - 100.0) / (9.0 - 3.0 * d)).exp();
    let a = 0.5 + (1.0 / 6.0) * ((-gsi / 15.0).exp() - (-20.0_f64 / 3.0).exp());
    (mb, s, a)
}

#[derive(Debug, Clone)]
pub struct HoekBrown {
    pub e: f64,
    pub nu: f64,
    pub g: f64,
    pub k_bulk: f64,
    pub sigci: f64,
    pub mb: f64,
    pub s: f64,
    pub a: f64,
    pub s_apex: f64,
    pub sin_psi: f64,
    pub apex_stiffness_ratio: f64,
    pub d: Tangent4,
    pub dp: [[f64; 3]; 3],
    pub dp_inv: [[f64; 3]; 3],
}

impl HoekBrown {
    pub fn new(
        e: f64,
        nu: f64,
        sigci: f64,
        gsi: f64,
        mi: f64,
        dist: f64,
        psi_deg: f64,
    ) -> Result<Self> {
        Self::with_apex_ratio(e, nu, sigci, gsi, mi, dist, psi_deg, 0.0)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn with_apex_ratio(
        e: f64,
        nu: f64,
        sigci: f64,
        gsi: f64,
        mi: f64,
        dist: f64,
        psi_deg: f64,
        apex_stiffness_ratio: f64,
    ) -> Result<Self> {
        if !e.is_finite() || e <= 0.0 || !(-1.0 < nu && nu < 0.5) {
            return Err(TensoLythError::Model("HoekBrown: invalid E or nu".into()));
        }
        let g = e / (2.0 * (1.0 + nu));
        let k_bulk = e / (3.0 * (1.0 - 2.0 * nu));
        let (mb, s, a) = hb_parameters(gsi, mi, dist);
        let s_apex = s * sigci / mb;
        let sin_psi = psi_deg.to_radians().sin();
        let d = isotropic_elastic_d(e, nu);
        let dp = isotropic_principal_d(e, nu);
        let inv_e = 1.0 / e;
        let dp_inv = [
            [inv_e, -nu * inv_e, -nu * inv_e],
            [-nu * inv_e, inv_e, -nu * inv_e],
            [-nu * inv_e, -nu * inv_e, inv_e],
        ];
        Ok(Self {
            e,
            nu,
            g,
            k_bulk,
            sigci,
            mb,
            s,
            a,
            s_apex,
            sin_psi,
            apex_stiffness_ratio: apex_stiffness_ratio.max(0.0),
            d,
            dp,
            dp_inv,
        })
    }

    #[inline]
    fn f_hb(&self, s_max: f64, s_min: f64) -> f64 {
        let x = self.s - self.mb * s_max / self.sigci;
        if x <= 0.0 {
            s_max - s_min + (-x) * self.sigci
        } else {
            s_max - s_min - self.sigci * x.powf(self.a)
        }
    }

    #[inline]
    fn df_dsmax(&self, s_max: f64) -> f64 {
        let x = (self.s - self.mb * s_max / self.sigci).max(1e-18);
        1.0 + self.a * self.mb * x.powf(self.a - 1.0)
    }

    fn apex_principal_tangent(&self) -> [[f64; 3]; 3] {
        let r = self.apex_stiffness_ratio;
        if r <= 0.0 {
            [[0.0; 3]; 3]
        } else {
            let mut cp = self.dp;
            for row in &mut cp {
                for v in row.iter_mut() {
                    *v *= r;
                }
            }
            cp
        }
    }

    fn return_principal(&self, s_tr: [f64; 3]) -> Result<([f64; 3], [[f64; 3]; 3], PlasticFlag)> {
        let scale = s_tr[0]
            .abs()
            .max(s_tr[1].abs())
            .max(s_tr[2].abs())
            .max(self.sigci)
            .max(1.0);
        let ftol = 1e-8 * scale;

        if s_tr[0] <= self.s_apex + ftol && self.f_hb(s_tr[0], s_tr[2]) <= ftol {
            return Ok((s_tr, self.dp, PlasticFlag::Elastic));
        }

        let b0 = [1.0 + self.sin_psi, 0.0, -(1.0 - self.sin_psi)];
        let b1 = [1.0 + self.sin_psi, -(1.0 - self.sin_psi), 0.0];
        let b2 = [0.0, 1.0 + self.sin_psi, -(1.0 - self.sin_psi)];
        let mul_dp = |v: [f64; 3]| -> [f64; 3] {
            [
                self.dp[0][0] * v[0] + self.dp[0][1] * v[1] + self.dp[0][2] * v[2],
                self.dp[1][0] * v[0] + self.dp[1][1] * v[1] + self.dp[1][2] * v[2],
                self.dp[2][0] * v[0] + self.dp[2][1] * v[1] + self.dp[2][2] * v[2],
            ]
        };
        let db0 = mul_dp(b0);
        let db1 = mul_dp(b1);
        let db2 = mul_dp(b2);

        // 1. Smooth main surface return: s(lam) = s_tr - lam * db0, solve f(s1(lam), s3(lam)) = 0.
        if let Some(lam) = self.solve_1d_return(s_tr[0], s_tr[2], db0[0], db0[2], ftol) {
            if lam >= -1e-10 * scale / self.g.max(1e-300) {
                let s = [
                    s_tr[0] - lam * db0[0],
                    s_tr[1] - lam * db0[1],
                    s_tr[2] - lam * db0[2],
                ];
                if s[0] <= self.s_apex + ftol
                    && s[0] + ftol >= s[1]
                    && s[1] + ftol >= s[2]
                    && self.f_hb(s[0], s[2]).abs() <= 10.0 * ftol
                {
                    let a_vec = [self.df_dsmax(s[0]), 0.0, -1.0];
                    if let Some(cp) = principal_tangent_from_active(&self.dp, &[a_vec], &[b0]) {
                        return Ok((s, cp, PlasticFlag::Shear));
                    }
                }
            }
        }

        // 2. Left triaxial edge (s1 == s2 >= s3): analytical 1D reduction + guarded bisection/Newton!
        if let Some((s, l0, l2)) = self.solve_edge_exact_1d(s_tr, db0, db2, true, ftol) {
            let l_tol = -1e-9 * scale / self.g.max(1e-300);
            if l0 >= l_tol
                && l2 >= l_tol
                && s[0] <= self.s_apex + ftol
                && s[0] + ftol >= s[2]
                && self.f_hb(s[0], s[2]).abs() <= 10.0 * ftol
            {
                let df = self.df_dsmax(s[0]);
                let a0 = [df, 0.0, -1.0];
                let a2 = [0.0, df, -1.0];
                if let Some(cp) = principal_tangent_from_active(&self.dp, &[a0, a2], &[b0, b2]) {
                    return Ok((s, cp, PlasticFlag::Shear));
                }
            }
        }

        // 3. Right triaxial edge (s1 >= s2 == s3): analytical 1D reduction + guarded bisection/Newton!
        if let Some((s, l0, l1)) = self.solve_edge_exact_1d(s_tr, db0, db1, false, ftol) {
            let l_tol = -1e-9 * scale / self.g.max(1e-300);
            if l0 >= l_tol
                && l1 >= l_tol
                && s[0] <= self.s_apex + ftol
                && s[0] + ftol >= s[1]
                && self.f_hb(s[0], s[2]).abs() <= 10.0 * ftol
            {
                let df = self.df_dsmax(s[0]);
                let a0 = [df, 0.0, -1.0];
                let a1 = [df, -1.0, 0.0];
                if let Some(cp) = principal_tangent_from_active(&self.dp, &[a0, a1], &[b0, b1]) {
                    return Ok((s, cp, PlasticFlag::Shear));
                }
            }
        }

        // 4. Tensile apex cone check: verify returning to `s_apex` requires tensile plastic flow
        // (`ds = s_tr - s_apex` has positive volumetric expansion or `s_tr[0] > s_apex`).
        // Never allow a deep compressive trial state to snap spuriously to isotropic tension!
        let ds_ap = [
            s_tr[0] - self.s_apex,
            s_tr[1] - self.s_apex,
            s_tr[2] - self.s_apex,
        ];
        let ep_ap = [
            self.dp_inv[0][0] * ds_ap[0]
                + self.dp_inv[0][1] * ds_ap[1]
                + self.dp_inv[0][2] * ds_ap[2],
            self.dp_inv[1][0] * ds_ap[0]
                + self.dp_inv[1][1] * ds_ap[1]
                + self.dp_inv[1][2] * ds_ap[2],
            self.dp_inv[2][0] * ds_ap[0]
                + self.dp_inv[2][1] * ds_ap[1]
                + self.dp_inv[2][2] * ds_ap[2],
        ];
        let ep_vol = ep_ap[0] + ep_ap[1] + ep_ap[2];
        if s_tr[0] >= self.s_apex - ftol && ep_vol >= -1e-9 * scale / self.k_bulk.max(1.0) {
            let s_ap = [self.s_apex; 3];
            return Ok((s_ap, self.apex_principal_tangent(), PlasticFlag::Apex));
        }

        // Fallback damped 2D edge solver if numerical rounding rejected strict edge tolerances.
        if let Some((s, _, _)) = self.solve_2d_edge(s_tr, db0, db2, true, ftol, scale) {
            let df = self.df_dsmax(s[0]);
            let a0 = [df, 0.0, -1.0];
            let a2 = [0.0, df, -1.0];
            let cp = principal_tangent_from_active(&self.dp, &[a0, a2], &[b0, b2])
                .unwrap_or_else(|| self.apex_principal_tangent());
            return Ok((s, cp, PlasticFlag::Shear));
        }
        if let Some((s, _, _)) = self.solve_2d_edge(s_tr, db0, db1, false, ftol, scale) {
            let df = self.df_dsmax(s[0]);
            let a0 = [df, 0.0, -1.0];
            let a1 = [df, -1.0, 0.0];
            let cp = principal_tangent_from_active(&self.dp, &[a0, a1], &[b0, b1])
                .unwrap_or_else(|| self.apex_principal_tangent());
            return Ok((s, cp, PlasticFlag::Shear));
        }

        Err(TensoLythError::MaterialIntegration(
            "Hoek-Brown return mapping did not converge to an admissible surface/edge/apex".into(),
        ))
    }

    /// Analytical reduction of 2-surface triaxial edge (`s1 == s2` for `left_edge`, `s2 == s3` for right)
    /// to an exact 1D monotonic return problem solved via guarded Newton-bisection.
    fn solve_edge_exact_1d(
        &self,
        s_tr: [f64; 3],
        dba: [f64; 3],
        dbb: [f64; 3],
        left_edge: bool,
        ftol: f64,
    ) -> Option<([f64; 3], f64, f64)> {
        // Parametrize la = 0.5 * (lam + delta), lb = 0.5 * (lam - delta).
        // Sum vector d_sum = 0.5 * (dba + dbb), diff vector d_dif = 0.5 * (dba - dbb).
        let d_sum = [
            0.5 * (dba[0] + dbb[0]),
            0.5 * (dba[1] + dbb[1]),
            0.5 * (dba[2] + dbb[2]),
        ];
        let d_dif = [
            0.5 * (dba[0] - dbb[0]),
            0.5 * (dba[1] - dbb[1]),
            0.5 * (dba[2] - dbb[2]),
        ];
        // Notice: by symmetry of `b0` and `b2` (left edge: d_sum[0] == d_sum[1]) or `b0` and `b1`
        // (right edge: d_sum[1] == d_sum[2]), `delta` is determined CONSTANTLY from `s_tr` alone!
        let delta = if left_edge {
            // Enforce s[0] == s[1]: s_tr[0] - lam*d_sum[0] - delta*d_dif[0] == s_tr[1] - lam*d_sum[1] - delta*d_dif[1]
            // Since d_sum[0] == d_sum[1], (d_dif[0] - d_dif[1]) * delta = s_tr[0] - s_tr[1]!
            let denom = d_dif[0] - d_dif[1];
            if denom.abs() < 1e-30 {
                return None;
            }
            (s_tr[0] - s_tr[1]) / denom
        } else {
            // Enforce s[1] == s[2]: (d_dif[1] - d_dif[2]) * delta = s_tr[1] - s_tr[2]!
            let denom = d_dif[1] - d_dif[2];
            if denom.abs() < 1e-30 {
                return None;
            }
            (s_tr[1] - s_tr[2]) / denom
        };

        let s_base = [
            s_tr[0] - delta * d_dif[0],
            s_tr[1] - delta * d_dif[1],
            s_tr[2] - delta * d_dif[2],
        ];
        let lam = self.solve_1d_return(s_base[0], s_base[2], d_sum[0], d_sum[2], ftol)?;
        let la = 0.5 * (lam + delta);
        let lb = 0.5 * (lam - delta);
        let s = [
            s_base[0] - lam * d_sum[0],
            s_base[1] - lam * d_sum[1],
            s_base[2] - lam * d_sum[2],
        ];
        Some((s, la, lb))
    }

    /// Solve `f(s1 - lam*d1, s3 - lam*d3) = 0` for `lam >= 0` with guarded Newton + bisection.
    fn solve_1d_return(&self, s1_tr: f64, s3_tr: f64, d1: f64, d3: f64, ftol: f64) -> Option<f64> {
        let lam_min = if d1 > 0.0 {
            ((s1_tr - self.s_apex) / d1).max(0.0)
        } else {
            0.0
        };
        let f_at = |lam: f64| self.f_hb(s1_tr - lam * d1, s3_tr - lam * d3);
        let f_lo = f_at(lam_min);
        if f_lo <= 0.0 {
            return Some(lam_min);
        }
        let mut lo = lam_min;
        let mut hi = (lam_min + f_lo / (d1 - d3).abs().max(self.g)).max(1e-12);
        for _ in 0..50 {
            if f_at(hi) <= 0.0 {
                break;
            }
            hi *= 2.0;
        }
        if f_at(hi) > 0.0 {
            return None;
        }
        let mut lam = 0.5 * (lo + hi);
        for _ in 0..60 {
            let s1 = s1_tr - lam * d1;
            let s3 = s3_tr - lam * d3;
            let fv = self.f_hb(s1, s3);
            if fv.abs() <= ftol {
                return Some(lam);
            }
            if fv > 0.0 {
                lo = lam;
            } else {
                hi = lam;
            }
            let df_dlam = -self.df_dsmax(s1) * d1 + d3;
            let cand = if df_dlam.abs() > 1e-30 {
                lam - fv / df_dlam
            } else {
                0.5 * (lo + hi)
            };
            lam = if cand > lo && cand < hi {
                cand
            } else {
                0.5 * (lo + hi)
            };
        }
        Some(0.5 * (lo + hi))
    }

    /// Damped 2-surface Hoek-Brown edge return fallback with clamp-consistent Jacobian.
    fn solve_2d_edge(
        &self,
        s_tr: [f64; 3],
        dba: [f64; 3],
        dbb: [f64; 3],
        left_edge: bool,
        ftol: f64,
        scale: f64,
    ) -> Option<([f64; 3], f64, f64)> {
        let mut l0 = if dba[0] > 0.0 {
            ((s_tr[0] - self.s_apex) / dba[0]).max(0.0)
        } else {
            0.0
        };
        let mut l1 = 0.0;
        let s_max_lim = self.s_apex - 1e-12 * scale;

        for _ in 0..60 {
            let mut s = [
                s_tr[0] - l0 * dba[0] - l1 * dbb[0],
                s_tr[1] - l0 * dba[1] - l1 * dbb[1],
                s_tr[2] - l0 * dba[2] - l1 * dbb[2],
            ];
            let clamp0 = s[0] > s_max_lim;
            if clamp0 {
                s[0] = s_max_lim;
            }
            let clamp1 = left_edge && s[1] > s_max_lim;
            if clamp1 {
                s[1] = s_max_lim;
            }
            let (r0, r1, j) = if left_edge {
                let f0 = self.f_hb(s[0], s[2]);
                let f1 = self.f_hb(s[1], s[2]);
                let df0 = if clamp0 { 1.0 + self.mb } else { self.df_dsmax(s[0]) };
                let df1 = if clamp1 { 1.0 + self.mb } else { self.df_dsmax(s[1]) };
                let j00 = -df0 * dba[0] + dba[2];
                let j01 = -df0 * dbb[0] + dbb[2];
                let j10 = -df1 * dba[1] + dba[2];
                let j11 = -df1 * dbb[1] + dbb[2];
                (f0, f1, [[j00, j01], [j10, j11]])
            } else {
                let f0 = self.f_hb(s[0], s[2]);
                let f1 = self.f_hb(s[0], s[1]);
                let df0 = if clamp0 { 1.0 + self.mb } else { self.df_dsmax(s[0]) };
                let j00 = -df0 * dba[0] + dba[2];
                let j01 = -df0 * dbb[0] + dbb[2];
                let j10 = -df0 * dba[0] + dba[1];
                let j11 = -df0 * dbb[0] + dbb[1];
                (f0, f1, [[j00, j01], [j10, j11]])
            };
            let res_norm = r0.abs().max(r1.abs());
            if res_norm <= ftol && !clamp0 && !clamp1 {
                return Some((s, l0, l1));
            }
            let dl = solve_small(j, [-r0, -r1])?;
            l0 = (l0 + dl[0]).max(0.0);
            l1 = (l1 + dl[1]).max(0.0);
        }
        None
    }
}

impl ConstitutiveModel for HoekBrown {
    fn strength_factor(&self, sig: &Stress4, _q: &[f64]) -> Option<f64> {
        let (p, d1, d3) = mean_and_deviators(sig);
        let tol = 1e-7 * (p.abs() + d1 - d3).max(1.0);
        if d1 - d3 <= tol {
            return Some(strength_ratio(self.s_apex - p, 0.0, tol));
        }
        // The yield function grows with the deviator, so its zero can be bisected.
        let yields = |t: f64| self.f_hb(p + t * d1, p + t * d3) > 0.0;
        let (mut lo, mut hi) = (0.0, MAX_STRENGTH_FACTOR);
        if !yields(hi) {
            return Some(hi);
        }
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if yields(mid) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        Some(lo)
    }

    fn n_internal(&self) -> usize {
        1
    }

    fn elastic_tangent(&self, _sig: &Stress4, _q: &[f64]) -> Tangent4 {
        self.d
    }

    fn bulk_modulus(&self, _sig: &Stress4, _q: &[f64]) -> f64 {
        self.k_bulk
    }

    fn integrate(
        &self,
        sig_old: &Stress4,
        deps: &Strain4,
        q_old: &[f64],
    ) -> Result<MaterialOutput> {
        let dsig = mat4_vec(&self.d, deps);
        let sig_tr = [
            sig_old[0] + dsig[0],
            sig_old[1] + dsig[1],
            sig_old[2] + dsig[2],
            sig_old[3] + dsig[3],
        ];
        let (s_tr, perm, c, s) = spectral_decompose(&sig_tr);
        let (s_new, cp, flag) = self.return_principal(s_tr)?;
        let q0 = q_old.first().copied().unwrap_or(0.0);
        if flag == PlasticFlag::Elastic {
            return Ok(MaterialOutput {
                sig: sig_tr,
                q: vec![q0],
                dep: self.d,
                flag,
            });
        }
        let ds = [s_tr[0] - s_new[0], s_tr[1] - s_new[1], s_tr[2] - s_new[2]];
        let ep_p = [
            self.dp_inv[0][0] * ds[0] + self.dp_inv[0][1] * ds[1] + self.dp_inv[0][2] * ds[2],
            self.dp_inv[1][0] * ds[0] + self.dp_inv[1][1] * ds[1] + self.dp_inv[1][2] * ds[2],
            self.dp_inv[2][0] * ds[0] + self.dp_inv[2][1] * ds[1] + self.dp_inv[2][2] * ds[2],
        ];
        let dq = equivalent_plastic_strain_principal(&ep_p);
        let (sig, dep) = reconstruct_from_principal(&s_tr, &s_new, &cp, &perm, c, s, self.g);
        Ok(MaterialOutput {
            sig,
            q: vec![q0 + dq],
            dep,
            flag,
        })
    }
}
