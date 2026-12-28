//! Drucker-Prager and Von Mises constitutive models with linear isotropic hardening.
//!
//! Fixes audited bugs (Finding #3):
//! - `q[0]` strictly stores true equivalent plastic strain `sqrt(2/3 * e_p : e_p)` on both
//!   the cone and the apex (resolving the `sqrt(3)` mismatch in the legacy Python code).
//! - Validates `G + K * alpha * beta + H_gamma > 0` at construction time to prevent
//!   division-by-zero or negative plastic multipliers under softening.

use super::{
    equivalent_plastic_strain_inc, isotropic_elastic_d, mat4_vec, strength_ratio,
    ConstitutiveModel, MaterialOutput,
};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};
use tensolyth_model::DpMatch;

/// Yield function: `f = sqrt(J2) + alpha * I1 - k(eps_p) <= 0` (tension positive).
/// Plastic potential: `g = sqrt(J2) + beta * I1`.
#[derive(Debug, Clone)]
pub struct DruckerPrager {
    pub e: f64,
    pub nu: f64,
    pub g: f64,
    pub k_bulk: f64,
    pub alpha: f64,
    pub beta: f64,
    pub k0: f64,
    /// Hardening modulus wrt equivalent plastic strain `dk / d(eps_p_bar)`.
    pub h_bar: f64,
    pub d: Tangent4,
    pub apex_stiffness_ratio: f64,
}

impl DruckerPrager {
    pub fn from_mc(
        e: f64,
        nu: f64,
        c: f64,
        phi_deg: f64,
        psi_deg: f64,
        match_mode: DpMatch,
        h_bar: f64,
    ) -> Result<Self> {
        let phi = phi_deg.to_radians();
        let psi = psi_deg.to_radians();
        let (alpha, k0) = mc_to_dp(c, phi, match_mode);
        let (beta, _) = mc_to_dp(c, psi, match_mode);
        Self::new(e, nu, alpha, beta, k0, h_bar)
    }

    pub fn von_mises(e: f64, nu: f64, sy: f64, h_uniaxial: f64) -> Result<Self> {
        // Von Mises: sqrt(3 J2) = sy + H * eps_p_bar  <=>  sqrt(J2) = sy/sqrt(3) + (H/sqrt(3)) * eps_p_bar.
        let s3 = 3.0_f64.sqrt();
        Self::new(e, nu, 0.0, 0.0, sy / s3, h_uniaxial / s3)
    }

    pub fn with_apex_ratio(mut self, ratio: f64) -> Self {
        self.apex_stiffness_ratio = ratio.max(0.0);
        self
    }

    pub fn new(e: f64, nu: f64, alpha: f64, beta: f64, k0: f64, h_bar: f64) -> Result<Self> {
        if !e.is_finite() || e <= 0.0 || !(-1.0 < nu && nu < 0.5) {
            return Err(TensoLythError::Model("DruckerPrager: invalid E or nu".into()));
        }
        let g = e / (2.0 * (1.0 + nu));
        let k_bulk = e / (3.0 * (1.0 - 2.0 * nu));
        // On the cone: d(eps_p_bar) = dgamma / sqrt(3), so dk/dgamma = h_bar / sqrt(3).
        let h_gamma = h_bar / 3.0_f64.sqrt();
        let denom = g + 9.0 * k_bulk * alpha * beta + h_gamma;
        if !denom.is_finite() || denom <= 0.0 {
            return Err(TensoLythError::Model(format!(
                "DruckerPrager: non-positive plastic denominator ({denom:.3e}); check softening H"
            )));
        }
        let d = isotropic_elastic_d(e, nu);
        Ok(Self { e, nu, g, k_bulk, alpha, beta, k0, h_bar, d, apex_stiffness_ratio: 0.0 })
    }
}

fn mc_to_dp(c: f64, phi: f64, mode: DpMatch) -> (f64, f64) {
    let sp = phi.sin();
    let cp = phi.cos();
    match mode {
        DpMatch::PlaneStrain => {
            let d = (9.0 + 3.0 * sp * sp).sqrt();
            (sp / d, 3.0 * c * cp / d)
        }
        DpMatch::Outer => {
            let s3 = 3.0_f64.sqrt();
            (2.0 * sp / (s3 * (3.0 - sp)), 6.0 * c * cp / (s3 * (3.0 - sp)))
        }
        DpMatch::Inner => {
            let s3 = 3.0_f64.sqrt();
            (2.0 * sp / (s3 * (3.0 + sp)), 6.0 * c * cp / (s3 * (3.0 + sp)))
        }
    }
}

impl ConstitutiveModel for DruckerPrager {
    fn strength_factor(&self, sig: &Stress4, q: &[f64]) -> Option<f64> {
        let i1 = sig[0] + sig[1] + sig[2];
        let s = [sig[0] - i1 / 3.0, sig[1] - i1 / 3.0, sig[2] - i1 / 3.0];
        let j2 = 0.5 * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) + sig[3] * sig[3];
        let k = (self.k0 + self.h_bar * q.first().copied().unwrap_or(0.0)).max(0.0);
        let tol = 1e-7 * (i1.abs() + j2.sqrt()).max(k).max(1.0);
        Some(strength_ratio(k - self.alpha * i1, j2.sqrt(), tol))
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
        let ep_bar_old = q_old.first().copied().unwrap_or(0.0);
        let dsig = mat4_vec(&self.d, deps);
        let sig_tr = [
            sig_old[0] + dsig[0],
            sig_old[1] + dsig[1],
            sig_old[2] + dsig[2],
            sig_old[3] + dsig[3],
        ];

        let i1 = sig_tr[0] + sig_tr[1] + sig_tr[2];
        let p = i1 / 3.0;
        let s_dev = [sig_tr[0] - p, sig_tr[1] - p, sig_tr[2] - p, sig_tr[3]];
        let j2 = 0.5 * (s_dev[0] * s_dev[0] + s_dev[1] * s_dev[1] + s_dev[2] * s_dev[2])
            + s_dev[3] * s_dev[3];
        let rho = j2.sqrt();

        let k_curr = (self.k0 + self.h_bar * ep_bar_old).max(0.0);
        let f_tr = rho + self.alpha * i1 - k_curr;
        let scale = rho.max(i1.abs()).max(k_curr).max(1.0);
        if f_tr <= 1e-10 * scale {
            return Ok(MaterialOutput {
                sig: sig_tr,
                q: vec![ep_bar_old],
                dep: self.d,
                flag: PlasticFlag::Elastic,
            });
        }

        let s3 = 3.0_f64.sqrt();
        let h_gamma = self.h_bar / s3;
        let perfect = self.g + 9.0 * self.k_bulk * self.alpha * self.beta;
        let (mut denom, mut dgamma) = (perfect + h_gamma, f_tr / (perfect + h_gamma));
        if k_curr + h_gamma * dgamma < 0.0 {
            // Softening uses up the strength within the step. From there on it stays at zero.
            (denom, dgamma) = (perfect, (f_tr + k_curr) / perfect);
        }

        // Check if return reaches the apex (rho - G * dgamma <= 0).
        if self.alpha > 1e-14 && rho - self.g * dgamma <= 0.0 {
            let left = k_curr + self.h_bar * rho / (self.g * s3);
            let p_apex = left.max(0.0) / (3.0 * self.alpha);
            let sig = [p_apex, p_apex, p_apex, 0.0];
            // Plastic strain increment: dep_p = D^{-1} * (sig_tr - sig).
            let ds =
                [sig_tr[0] - sig[0], sig_tr[1] - sig[1], sig_tr[2] - sig[2], sig_tr[3] - sig[3]];
            let inv_e = 1.0 / self.e;
            let dep_p = [
                inv_e * (ds[0] - self.nu * (ds[1] + ds[2])),
                inv_e * (ds[1] - self.nu * (ds[0] + ds[2])),
                inv_e * (ds[2] - self.nu * (ds[0] + ds[1])),
                ds[3] / self.g,
            ];
            let dq = equivalent_plastic_strain_inc(&dep_p);
            let mut dep = [[0.0; 4]; 4];
            if self.h_bar != 0.0 && left > 0.0 && rho > 1e-30 {
                let coeff = self.h_bar / (3.0 * s3 * self.alpha * rho);
                for i in 0..3 {
                    for j in 0..4 {
                        dep[i][j] = coeff * s_dev[j];
                    }
                }
            } else if self.apex_stiffness_ratio > 0.0 {
                for i in 0..4 {
                    for j in 0..4 {
                        dep[i][j] = self.apex_stiffness_ratio * self.d[i][j];
                    }
                }
            }
            return Ok(MaterialOutput {
                sig,
                q: vec![ep_bar_old + dq],
                dep,
                flag: PlasticFlag::Apex,
            });
        }

        // Smooth cone radial return.
        let factor = if rho > 1e-30 { (1.0 - self.g * dgamma / rho).max(0.0) } else { 0.0 };
        let p_new = p - 3.0 * self.k_bulk * self.beta * dgamma;
        let sig = [
            p_new + factor * s_dev[0],
            p_new + factor * s_dev[1],
            p_new + factor * s_dev[2],
            factor * s_dev[3],
        ];
        // True equivalent plastic strain increment on the cone:
        // e_p_dev = dgamma * s_dev / (2 * rho) => sqrt(2/3 * e_p_dev : e_p_dev) = dgamma / sqrt(3).
        let dq = dgamma / s3;

        // Consistent algorithmic tangent on the smooth cone.
        let n_dev = if rho > 1e-30 {
            [s_dev[0] / rho, s_dev[1] / rho, s_dev[2] / rho, s_dev[3] / rho]
        } else {
            [0.0; 4]
        };
        // Engineering Voigt weight for shear component in dot products: [1, 1, 1, 2].
        // Note: d(rho)/d(sig) = [n0/2, n1/2, n2/2, n3] in stress space, and D*n_flow = G*n_dev + 3*K*beta*I.
        let mut dep = self.d;
        // Deviatoric projection factor from radial return:
        let c_dev = if rho > 1e-30 { 2.0 * self.g * self.g * dgamma / rho } else { 0.0 };
        // P_dev in engineering Voigt:
        let p_dev = [
            [2.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0, 0.0],
            [-1.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0, 0.0],
            [-1.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0, 0.0],
            [0.0, 0.0, 0.0, 0.5],
        ];
        // Rank-1 correction:
        // a_vec = D * (df/dsig) = G * n_dev + 3 * K * alpha * m
        // b_vec = D * (dg/dsig) = G * n_dev + 3 * K * beta * m
        // Wait: df/ds_ij = s_ij / (2 * rho) + alpha * delta_ij.
        // In engineering Voigt, D * [n0/2, n1/2, n2/2, n3]^T = [G*n0, G*n1, G*n2, G*n3]^T!
        let m = [1.0, 1.0, 1.0, 0.0];
        let a_d = [
            self.g * n_dev[0] + 3.0 * self.k_bulk * self.alpha * m[0],
            self.g * n_dev[1] + 3.0 * self.k_bulk * self.alpha * m[1],
            self.g * n_dev[2] + 3.0 * self.k_bulk * self.alpha * m[2],
            self.g * n_dev[3],
        ];
        let b_d = [
            self.g * n_dev[0] + 3.0 * self.k_bulk * self.beta * m[0],
            self.g * n_dev[1] + 3.0 * self.k_bulk * self.beta * m[1],
            self.g * n_dev[2] + 3.0 * self.k_bulk * self.beta * m[2],
            self.g * n_dev[3],
        ];
        let c_nn = if rho > 1e-30 { self.g * self.g * dgamma / rho } else { 0.0 };

        for i in 0..4 {
            for j in 0..4 {
                dep[i][j] -=
                    c_dev * p_dev[i][j] - c_nn * n_dev[i] * n_dev[j] + b_d[i] * a_d[j] / denom;
            }
        }

        Ok(MaterialOutput { sig, q: vec![ep_bar_old + dq], dep, flag: PlasticFlag::Shear })
    }
}
