//! Mohr-Coulomb elasto-plastic constitutive model in principal stress space.
//!
//! Features:
//! - Non-associated flow rule (`0 <= psi <= phi < 90 deg`).
//! - Optional Rankine tension cutoff (`sig_t`) or coincident apex Rankine (`rankine_at_apex`).
//! - Exact multi-surface active-set return mapping (planes, edges, corners/apex) & consistent tangent.
//! - FIXES audit finding #2: uses strain-scaled tolerance `-1e-12 * scale / max(G, 1e-300)`
//!   in `_in_cone` instead of unscaled `1e-10`.

use super::{
    equivalent_plastic_strain_principal, isotropic_elastic_d, isotropic_principal_d, mat4_vec,
    principal_tangent_from_active, reconstruct_from_principal, solve_small, spectral_decompose,
    mean_and_deviators, strength_ratio, ConstitutiveModel, MaterialOutput,
};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};

#[derive(Debug, Clone)]
pub struct MohrCoulomb {
    pub e: f64,
    pub nu: f64,
    pub g: f64,
    pub k_bulk: f64,
    pub c: f64,
    pub phi_rad: f64,
    pub psi_rad: f64,
    pub sin_phi: f64,
    pub cos_phi: f64,
    pub sin_psi: f64,
    pub n_phi: f64,
    pub n_psi: f64,
    pub sig_c: f64,
    pub sig_t: Option<f64>,
    pub apex_stiffness_ratio: f64,
    pub d: Tangent4,
    pub dp: [[f64; 3]; 3],
    pub dp_inv: [[f64; 3]; 3],
}

impl MohrCoulomb {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        e: f64,
        nu: f64,
        c: f64,
        phi_deg: f64,
        psi_deg: f64,
        sig_t: Option<f64>,
        rankine_at_apex: bool,
        apex_stiffness_ratio: f64,
    ) -> Result<Self> {
        if !e.is_finite() || e <= 0.0 || !(-1.0 < nu && nu < 0.5) {
            return Err(TensoLythError::Model("MohrCoulomb: invalid E or nu".into()));
        }
        let g = e / (2.0 * (1.0 + nu));
        let k_bulk = e / (3.0 * (1.0 - 2.0 * nu));
        let phi_rad = phi_deg.to_radians();
        let psi_rad = psi_deg.to_radians();
        let sin_phi = phi_rad.sin();
        let cos_phi = phi_rad.cos();
        let sin_psi = psi_rad.sin();
        let n_phi = (1.0 + sin_phi) / (1.0 - sin_phi);
        let n_psi = (1.0 + sin_psi) / (1.0 - sin_psi);
        let sig_c = 2.0 * c * cos_phi / (1.0 - sin_phi);

        let eff_sig_t = if rankine_at_apex && phi_deg > 0.0 {
            Some(c / phi_rad.tan())
        } else if let Some(st) = sig_t {
            if phi_deg > 0.0 {
                Some(st.min(c / phi_rad.tan()))
            } else {
                Some(st)
            }
        } else {
            None
        };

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
            c,
            phi_rad,
            psi_rad,
            sin_phi,
            cos_phi,
            sin_psi,
            n_phi,
            n_psi,
            sig_c,
            sig_t: eff_sig_t,
            apex_stiffness_ratio,
            d,
            dp,
            dp_inv,
        })
    }

    /// Shear yield function `f_s(s1, s3) = s1 * n_phi - s3 - sig_c <= 0` (tension positive).
    /// Equivalently: `(s1 - s3) + (s1 + s3)*sin(phi) - 2*c*cos(phi) <= 0`.
    #[inline]
    fn f_shear(&self, s1: f64, s3: f64) -> f64 {
        (s1 - s3) + (s1 + s3) * self.sin_phi - 2.0 * self.c * self.cos_phi
    }

    #[inline]
    fn f_tension(&self, s1: f64) -> f64 {
        match self.sig_t {
            Some(st) => s1 - st,
            None => f64::NEG_INFINITY,
        }
    }

    /// Check if `x = s_tr - s` lies inside the positive cone of flow vectors `Dp * b_k`,
    /// using strain-scaled tolerance (fixes audit finding #2).
    fn in_cone(&self, x: [f64; 3], b_vecs: &[[f64; 3]], scale: f64) -> bool {
        let m = b_vecs.len();
        if m == 0 {
            return true;
        }
        let mul_dp = |v: [f64; 3]| -> [f64; 3] {
            [
                self.dp[0][0] * v[0] + self.dp[0][1] * v[1] + self.dp[0][2] * v[2],
                self.dp[1][0] * v[0] + self.dp[1][1] * v[1] + self.dp[1][2] * v[2],
                self.dp[2][0] * v[0] + self.dp[2][1] * v[1] + self.dp[2][2] * v[2],
            ]
        };
        let v: Vec<[f64; 3]> = b_vecs.iter().map(|&b| mul_dp(b)).collect();
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let lam_tol = -1e-10 * scale / self.g.max(1e-300);

        match m {
            1 => {
                let d00 = dot(v[0], v[0]);
                if d00 < 1e-30 {
                    return false;
                }
                dot(v[0], x) / d00 >= lam_tol
            }
            2 => {
                let mmat = [[dot(v[0], v[0]), dot(v[0], v[1])], [dot(v[1], v[0]), dot(v[1], v[1])]];
                let rhs = [dot(v[0], x), dot(v[1], x)];
                if let Some(c) = solve_small(mmat, rhs) {
                    c[0] >= lam_tol && c[1] >= lam_tol
                } else {
                    false
                }
            }
            3 => {
                let mmat = [
                    [v[0][0], v[1][0], v[2][0]],
                    [v[0][1], v[1][1], v[2][1]],
                    [v[0][2], v[1][2], v[2][2]],
                ];
                if let Some(c) = solve_small(mmat, x) {
                    c[0] >= lam_tol && c[1] >= lam_tol && c[2] >= lam_tol
                } else {
                    false
                }
            }
            _ => false,
        }
    }

    /// Whether three of the flow vectors span a cone that contains `x`.
    fn in_any_cone(&self, x: [f64; 3], flows: &[[f64; 3]], scale: f64) -> bool {
        let n = flows.len();
        (0..n).any(|i| {
            (i + 1..n).any(|j| {
                (j + 1..n).any(|k| self.in_cone(x, &[flows[i], flows[j], flows[k]], scale))
            })
        })
    }

    fn return_principal(&self, s_tr: [f64; 3]) -> Result<([f64; 3], [[f64; 3]; 3], PlasticFlag)> {
        let scale = s_tr[0]
            .abs()
            .max(s_tr[1].abs())
            .max(s_tr[2].abs())
            .max(self.c)
            .max(1.0);
        let ftol = 1e-9 * scale;
        let lam_tol = -1e-10 * scale / self.g.max(1e-300);

        let fs0 = self.f_shear(s_tr[0], s_tr[2]);
        let ft0 = self.f_tension(s_tr[0]);
        if fs0 <= ftol && ft0 <= ftol {
            return Ok((s_tr, self.dp, PlasticFlag::Elastic));
        }

        // Yield surface normals and flow vectors in sorted principal space [s1 >= s2 >= s3]:
        // Surface 0 (main shear): f0 = (1+sin_phi)*s1 - (1-sin_phi)*s3 - 2*c*cos_phi
        let a_s0 = [1.0 + self.sin_phi, 0.0, -(1.0 - self.sin_phi)];
        let b_s0 = [1.0 + self.sin_psi, 0.0, -(1.0 - self.sin_psi)];
        // Surface 1 (right edge s2=s3): f1 = (1+sin_phi)*s1 - (1-sin_phi)*s2 - 2*c*cos_phi
        let a_s1 = [1.0 + self.sin_phi, -(1.0 - self.sin_phi), 0.0];
        let b_s1 = [1.0 + self.sin_psi, -(1.0 - self.sin_psi), 0.0];
        // Surface 2 (left edge s1=s2): f2 = (1+sin_phi)*s2 - (1-sin_phi)*s3 - 2*c*cos_phi
        let a_s2 = [0.0, 1.0 + self.sin_phi, -(1.0 - self.sin_phi)];
        let b_s2 = [0.0, 1.0 + self.sin_psi, -(1.0 - self.sin_psi)];
        // Tension surfaces (associated): t1: s1 - st, t2: s2 - st, t3: s3 - st
        let a_t1 = [1.0, 0.0, 0.0];
        let a_t2 = [0.0, 1.0, 0.0];
        let a_t3 = [0.0, 0.0, 1.0];

        let mul_dp = |v: [f64; 3]| -> [f64; 3] {
            [
                self.dp[0][0] * v[0] + self.dp[0][1] * v[1] + self.dp[0][2] * v[2],
                self.dp[1][0] * v[0] + self.dp[1][1] * v[1] + self.dp[1][2] * v[2],
                self.dp[2][0] * v[0] + self.dp[2][1] * v[1] + self.dp[2][2] * v[2],
            ]
        };
        let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];

        let is_admissible = |s: [f64; 3]| -> bool {
            let s_max = s[0].max(s[1]).max(s[2]);
            let s_min = s[0].min(s[1]).min(s[2]);
            self.f_shear(s_max, s_min) <= ftol && self.f_tension(s_max) <= ftol
        };

        // Helper: try 1-surface linear return.
        let try_1 = |f_val: f64, a: [f64; 3], b: [f64; 3], flag: PlasticFlag| {
            let db = mul_dp(b);
            let denom = dot(a, db);
            if denom.abs() < 1e-30 {
                return None;
            }
            let lam = f_val / denom;
            if lam < lam_tol {
                return None;
            }
            let s = [
                s_tr[0] - lam * db[0],
                s_tr[1] - lam * db[1],
                s_tr[2] - lam * db[2],
            ];
            if s[0] + ftol >= s[1] && s[1] + ftol >= s[2] && is_admissible(s) {
                let cp = principal_tangent_from_active(&self.dp, &[a], &[b])?;
                return Some((s, cp, flag));
            }
            None
        };

        // Helper: try 2-surface linear return.
        let try_2 = |f_vals: [f64; 2],
                     a: [[f64; 3]; 2],
                     b: [[f64; 3]; 2],
                     flag: PlasticFlag| {
            let db0 = mul_dp(b[0]);
            let db1 = mul_dp(b[1]);
            let mat = [
                [dot(a[0], db0), dot(a[0], db1)],
                [dot(a[1], db0), dot(a[1], db1)],
            ];
            let lams = solve_small(mat, f_vals)?;
            if lams[0] < lam_tol || lams[1] < lam_tol {
                return None;
            }
            let s = [
                s_tr[0] - lams[0] * db0[0] - lams[1] * db1[0],
                s_tr[1] - lams[0] * db0[1] - lams[1] * db1[1],
                s_tr[2] - lams[0] * db0[2] - lams[1] * db1[2],
            ];
            if s[0] + ftol >= s[1] && s[1] + ftol >= s[2] && is_admissible(s) {
                let cp = principal_tangent_from_active(&self.dp, &a, &b)?;
                return Some((s, cp, flag));
            }
            None
        };

        // 1. Try single-surface returns: main shear, then tension plane 1.
        if fs0 > ftol {
            if let Some(res) = try_1(fs0, a_s0, b_s0, PlasticFlag::Shear) {
                return Ok(res);
            }
        }
        if let Some(st) = self.sig_t {
            if ft0 > ftol {
                if let Some(res) = try_1(s_tr[0] - st, a_t1, a_t1, PlasticFlag::Tension) {
                    return Ok(res);
                }
            }
        }

        // 2. Try 2-surface edge returns:
        //    - Shear-shear left edge (s1 = s2 > s3): (s0, s2)
        //    - Shear-shear right edge (s1 > s2 = s3): (s0, s1)
        let f_s1 = self.f_shear(s_tr[0], s_tr[1]);
        let f_s2 = self.f_shear(s_tr[1], s_tr[2]);
        if let Some(res) = try_2([fs0, f_s2], [a_s0, a_s2], [b_s0, b_s2], PlasticFlag::Shear) {
            return Ok(res);
        }
        if let Some(res) = try_2([fs0, f_s1], [a_s0, a_s1], [b_s0, b_s1], PlasticFlag::Shear) {
            return Ok(res);
        }

        //    - Tension edges & shear-tension edges if sig_t is active:
        if let Some(st) = self.sig_t {
            // Tension-tension edge (s1 = s2 = st > s3)
            if let Some(res) = try_2(
                [s_tr[0] - st, s_tr[1] - st],
                [a_t1, a_t2],
                [a_t1, a_t2],
                PlasticFlag::Tension,
            ) {
                return Ok(res);
            }
            // Main shear + tension 1 (s1 = st, f_s(st, s3) = 0)
            if let Some(res) = try_2(
                [fs0, s_tr[0] - st],
                [a_s0, a_t1],
                [b_s0, a_t1],
                PlasticFlag::Tension,
            ) {
                return Ok(res);
            }
            // Corners of the tension cut-off, each with every surface that meets there.
            let s3_st = st * self.n_phi - self.sig_c;
            let shear = [b_s0, b_s1, b_s2];
            let mut corners = Vec::with_capacity(3);
            if s3_st <= st + ftol {
                corners.push(([st, st, s3_st], vec![a_t1, a_t2, shear[0], shear[2]]));
                corners.push(([st, s3_st, s3_st], vec![a_t1, shear[0], shear[1]]));
            }
            if self.f_shear(st, st) <= ftol {
                let mut all = vec![a_t1, a_t2, a_t3];
                // The cut-off may pass through the shear apex.
                if s3_st >= st - ftol {
                    all.extend(shear);
                }
                corners.push(([st; 3], all));
            }
            for (corner, flows) in corners {
                let x = [0, 1, 2].map(|k| s_tr[k] - corner[k]);
                if self.in_any_cone(x, &flows, scale) {
                    return Ok((corner, self.apex_cp(), PlasticFlag::Apex));
                }
            }
        }

        // 3. Shear apex (s1 = s2 = s3 = c * cot(phi)) when phi > 0.
        if self.sin_phi > 1e-12 {
            let p_apex = self.c * self.cos_phi / self.sin_phi;
            let s_apex = [p_apex, p_apex, p_apex];
            let x = [
                s_tr[0] - s_apex[0],
                s_tr[1] - s_apex[1],
                s_tr[2] - s_apex[2],
            ];
            if self.in_cone(x, &[b_s0, b_s1, b_s2], scale)
                || (self.sig_t.is_some() && self.in_cone(x, &[a_t1, a_t2, a_t3], scale))
            {
                return Ok((s_apex, self.apex_cp(), PlasticFlag::Apex));
            }
        }

        Err(TensoLythError::MaterialIntegration(format!(
            "Mohr-Coulomb return failed for s_tr={s_tr:?} (c={}, phi={:.2}, psi={:.2})",
            self.c,
            self.phi_rad.to_degrees(),
            self.psi_rad.to_degrees()
        )))
    }

    fn apex_cp(&self) -> [[f64; 3]; 3] {
        let r = self.apex_stiffness_ratio;
        if r <= 0.0 {
            [[0.0; 3]; 3]
        } else {
            let mut cp = self.dp;
            for row in &mut cp {
                for v in row {
                    *v *= r;
                }
            }
            cp
        }
    }
}

impl ConstitutiveModel for MohrCoulomb {
    fn strength_factor(&self, sig: &Stress4, _q: &[f64]) -> Option<f64> {
        let (p, d1, d3) = mean_and_deviators(sig);
        let tol = 1e-7 * (p.abs() + d1 - d3).max(self.c).max(1.0);
        let capacity = 2.0 * (self.c * self.cos_phi - p * self.sin_phi);
        let shear = strength_ratio(capacity, (d1 - d3) + (d1 + d3) * self.sin_phi, tol);
        let tension = self.sig_t.map(|st| strength_ratio(st - p, d1, tol));
        Some(tension.map_or(shear, |t| t.min(shear)))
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

        // Principal plastic strain increment: dep_p = Dp^{-1} * (s_tr - s_new).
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_trial_stress_returns_with_a_tension_cutoff() {
        let mut seed = 1_u64;
        let mut random = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as f64 / (1_u64 << 31) as f64
        };
        let cutoffs = [(None, true), (Some(0.0), false), (Some(40.0), false)];
        for (sig_t, at_apex) in cutoffs {
            for (phi, psi) in [(32.0, 0.0), (32.0, 10.0), (32.0, 32.0), (20.0, 0.0), (0.0, 0.0)] {
                if phi == 0.0 && at_apex {
                    continue;
                }
                let mc = MohrCoulomb::new(5e5, 0.25, 60.0, phi, psi, sig_t, at_apex, 0.0).unwrap();
                for _ in 0..20_000 {
                    let mut s_tr = [0; 3].map(|_| 3000.0 * random() - 1500.0);
                    s_tr.sort_by(|a, b| b.total_cmp(a));
                    let (s, _, _) = mc.return_principal(s_tr).unwrap();
                    let (hi, lo) = (s[0].max(s[1]).max(s[2]), s[0].min(s[1]).min(s[2]));
                    assert!(mc.f_shear(hi, lo) < 1e-3 && mc.f_tension(hi) < 1e-3, "{s_tr:?}");
                }
            }
        }
    }
}
