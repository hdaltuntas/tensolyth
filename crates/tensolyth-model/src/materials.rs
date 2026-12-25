//! Material and structural property specifications (L1).

use serde::{Deserialize, Serialize};
use tensolyth_core::{Drainage, Result, TensoLythError};

/// `Erm / Ei` of Hoek & Diederichs (2006); `d` is the blast disturbance factor.
pub fn hoek_diederichs_ratio(gsi: f64, d: f64) -> f64 {
    0.02 + (1.0 - d / 2.0) / (1.0 + ((60.0 + 15.0 * d - gsi) / 11.0).exp())
}

/// Drucker-Prager Mohr-Coulomb matching convention.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DpMatch {
    PlaneStrain,
    Outer,
    Inner,
}

impl Default for DpMatch {
    fn default() -> Self {
        Self::PlaneStrain
    }
}

/// Strongly typed constitutive parameter set (eliminates float coercion bugs on JSON round-trip).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "model", rename_all = "snake_case")]
pub enum ConstitutiveParams {
    Elastic {
        e: f64,
        nu: f64,
    },
    MohrCoulomb {
        e: f64,
        nu: f64,
        c: f64,
        /// Friction angle in degrees.
        phi: f64,
        /// Dilation angle in degrees.
        #[serde(default)]
        psi: f64,
        /// Optional fixed tensile strength cutoff.
        #[serde(default)]
        sig_t: Option<f64>,
        /// Explicit associated Rankine tension cutoff at `c * cot(phi)`.
        #[serde(default)]
        rankine_at_apex: bool,
    },
    DruckerPrager {
        e: f64,
        nu: f64,
        c: f64,
        phi: f64,
        #[serde(default)]
        psi: f64,
        #[serde(default)]
        match_mode: DpMatch,
        #[serde(default)]
        h: f64,
    },
    VonMises {
        e: f64,
        nu: f64,
        sy: f64,
        #[serde(default)]
        h: f64,
    },
    HoekBrown {
        e: f64,
        nu: f64,
        sigci: f64,
        gsi: f64,
        mi: f64,
        #[serde(default)]
        d: f64,
        #[serde(default)]
        psi: f64,
    },
    ModifiedCamClay {
        nu: f64,
        m: f64,
        lam: f64,
        kappa: f64,
        e0: f64,
        #[serde(default = "default_one")]
        ocr: f64,
        #[serde(default = "default_one")]
        p_min: f64,
        #[serde(default = "default_pref")]
        p_ref: f64,
    },
}

fn default_one() -> f64 {
    1.0
}
fn default_pref() -> f64 {
    100.0
}

/// Soil/rock constitutive, unit-weight, drainage, and hydraulic specification.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MaterialSpec {
    pub name: String,
    #[serde(flatten)]
    pub params: ConstitutiveParams,
    #[serde(default)]
    pub gamma_unsat: f64,
    #[serde(default)]
    pub gamma_sat: f64,
    #[serde(default)]
    pub drainage: Drainage,
    /// Optional explicit pore-water bulk stiffness `Kw / n` (kPa) for Undrained A/B.
    #[serde(default)]
    pub kw_n: Option<f64>,
    /// Optional explicit lateral earth pressure coefficient `K0` for `InitialStressMode::K0Field`.
    #[serde(default)]
    pub k0: Option<f64>,
    /// Saturated permeability `(kx, ky)` [m/s].
    #[serde(default = "default_k_sat")]
    pub k_sat: [f64; 2],
    /// van Genuchten-Mualem `[alpha (1/m), n (-), kr_min]`.
    #[serde(default = "default_vg")]
    pub vg: [f64; 3],
    /// Direction of `k_sat[0]`, counterclockwise from the x axis [deg]. `k_sat[1]` is across it.
    #[serde(default)]
    pub k_angle: f64,
    /// Specific storage of saturated ground [1/m], for transient seepage.
    #[serde(default = "default_storage")]
    pub storage: f64,
    /// Share of the volume that is pores, for transient seepage.
    #[serde(default = "default_porosity")]
    pub porosity: f64,
    /// Share of the pores that never drains, for transient seepage.
    #[serde(default = "default_residual_saturation")]
    pub residual_saturation: f64,
    /// Strength from suction above the water table.
    #[serde(default)]
    pub suction: Suction,
}

/// How suction above the water table adds to the effective stress, as a share `chi` of it.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Suction {
    /// No effect.
    #[default]
    Ignored,
    /// Bishop's `chi` is the effective degree of saturation of the van Genuchten curve. `limit` is
    /// the largest suction that counts [kPa].
    Saturation { limit: f64 },
    /// The strength grows with the angle `phi_b` [deg]: `chi = tan(phi_b) / tan(phi)`.
    Angle { phi_b: f64, limit: f64 },
}

fn default_storage() -> f64 {
    1e-4
}
fn default_porosity() -> f64 {
    0.4
}
fn default_residual_saturation() -> f64 {
    0.1
}

fn default_k_sat() -> [f64; 2] {
    [1e-7, 1e-7]
}
fn default_vg() -> [f64; 3] {
    [1.0, 2.0, 1e-4]
}

impl MaterialSpec {
    pub fn elastic(name: impl Into<String>, e: f64, nu: f64, gamma: f64) -> Self {
        Self {
            name: name.into(),
            params: ConstitutiveParams::Elastic { e, nu },
            gamma_unsat: gamma,
            gamma_sat: gamma,
            drainage: Drainage::Drained,
            kw_n: None,
            k0: None,
            k_sat: default_k_sat(),
            vg: default_vg(),
            k_angle: 0.0,
            storage: default_storage(),
            porosity: default_porosity(),
            residual_saturation: default_residual_saturation(),
            suction: Suction::Ignored,
        }
    }

    pub fn mohr_coulomb(
        name: impl Into<String>,
        e: f64,
        nu: f64,
        c: f64,
        phi: f64,
        psi: f64,
        gamma: f64,
    ) -> Self {
        Self {
            name: name.into(),
            params: ConstitutiveParams::MohrCoulomb {
                e,
                nu,
                c,
                phi,
                psi,
                sig_t: None,
                rankine_at_apex: false,
            },
            gamma_unsat: gamma,
            gamma_sat: gamma,
            drainage: Drainage::Drained,
            kw_n: None,
            k0: None,
            k_sat: default_k_sat(),
            vg: default_vg(),
            k_angle: 0.0,
            storage: default_storage(),
            porosity: default_porosity(),
            residual_saturation: default_residual_saturation(),
            suction: Suction::Ignored,
        }
    }

    pub fn with_rankine_apex(mut self, enabled: bool) -> Self {
        if let ConstitutiveParams::MohrCoulomb {
            ref mut rankine_at_apex,
            ref mut sig_t,
            ..
        } = self.params
        {
            *rankine_at_apex = enabled;
            if enabled {
                *sig_t = None;
            }
        }
        self
    }

    pub fn with_sig_t(mut self, st: f64) -> Self {
        if let ConstitutiveParams::MohrCoulomb {
            ref mut sig_t,
            ref mut rankine_at_apex,
            ..
        } = self.params
        {
            *sig_t = Some(st);
            *rankine_at_apex = false;
        }
        self
    }

    pub fn drucker_prager(
        name: impl Into<String>,
        e: f64,
        nu: f64,
        c: f64,
        phi: f64,
        psi: f64,
        match_mode: DpMatch,
        gamma: f64,
    ) -> Self {
        Self {
            name: name.into(),
            params: ConstitutiveParams::DruckerPrager {
                e,
                nu,
                c,
                phi,
                psi,
                match_mode,
                h: 0.0,
            },
            gamma_unsat: gamma,
            gamma_sat: gamma,
            drainage: Drainage::Drained,
            kw_n: None,
            k0: None,
            k_sat: default_k_sat(),
            vg: default_vg(),
            k_angle: 0.0,
            storage: default_storage(),
            porosity: default_porosity(),
            residual_saturation: default_residual_saturation(),
            suction: Suction::Ignored,
        }
    }

    pub fn von_mises(name: impl Into<String>, e: f64, nu: f64, sy: f64, h: f64, gamma: f64) -> Self {
        Self {
            name: name.into(),
            params: ConstitutiveParams::VonMises { e, nu, sy, h },
            gamma_unsat: gamma,
            gamma_sat: gamma,
            drainage: Drainage::Drained,
            kw_n: None,
            k0: None,
            k_sat: default_k_sat(),
            vg: default_vg(),
            k_angle: 0.0,
            storage: default_storage(),
            porosity: default_porosity(),
            residual_saturation: default_residual_saturation(),
            suction: Suction::Ignored,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn hoek_brown(
        name: impl Into<String>,
        e: f64,
        nu: f64,
        sigci: f64,
        gsi: f64,
        mi: f64,
        d: f64,
        psi: f64,
        gamma: f64,
    ) -> Self {
        Self {
            name: name.into(),
            params: ConstitutiveParams::HoekBrown {
                e,
                nu,
                sigci,
                gsi,
                mi,
                d,
                psi,
            },
            gamma_unsat: gamma,
            gamma_sat: gamma,
            drainage: Drainage::Drained,
            kw_n: None,
            k0: None,
            k_sat: default_k_sat(),
            vg: default_vg(),
            k_angle: 0.0,
            storage: default_storage(),
            porosity: default_porosity(),
            residual_saturation: default_residual_saturation(),
            suction: Suction::Ignored,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn mcc(
        name: impl Into<String>,
        nu: f64,
        m: f64,
        lam: f64,
        kappa: f64,
        e0: f64,
        ocr: f64,
        gamma: f64,
        gamma_sat: f64,
        drainage: Drainage,
    ) -> Self {
        Self {
            name: name.into(),
            params: ConstitutiveParams::ModifiedCamClay {
                nu,
                m,
                lam,
                kappa,
                e0,
                ocr,
                p_min: 1.0,
                p_ref: 100.0,
            },
            gamma_unsat: gamma,
            gamma_sat,
            drainage,
            kw_n: None,
            k0: None,
            k_sat: default_k_sat(),
            vg: default_vg(),
            k_angle: 0.0,
            storage: default_storage(),
            porosity: default_porosity(),
            residual_saturation: default_residual_saturation(),
            suction: Suction::Ignored,
        }
    }

    pub fn with_gamma_sat(mut self, gamma_sat: f64) -> Self {
        self.gamma_sat = gamma_sat;
        self
    }

    pub fn with_drainage(mut self, drainage: Drainage, kw_n: Option<f64>) -> Self {
        self.drainage = drainage;
        self.kw_n = kw_n;
        self
    }

    /// Saturated permeability tensor `[kxx, kxy, kyy]` [m/s].
    pub fn permeability(&self) -> [f64; 3] {
        let [k1, k2] = self.k_sat;
        if self.k_angle == 0.0 {
            return [k1, 0.0, k2];
        }
        let (s, c) = self.k_angle.to_radians().sin_cos();
        [k1 * c * c + k2 * s * s, (k1 - k2) * s * c, k1 * s * s + k2 * c * c]
    }

    /// Friction angle [deg] of the laws that have one.
    pub fn friction_angle(&self) -> Option<f64> {
        match self.params {
            ConstitutiveParams::MohrCoulomb { phi, .. }
            | ConstitutiveParams::DruckerPrager { phi, .. } => Some(phi),
            _ => None,
        }
    }

    pub fn with_hydraulics(mut self, k_sat: [f64; 2], vg: [f64; 3]) -> Self {
        self.k_sat = k_sat;
        self.vg = vg;
        self
    }

    pub fn with_k0(mut self, k0: f64) -> Self {
        self.k0 = Some(k0);
        self
    }

    /// Hoek-Brown copy with blast disturbance `d_new` and Hoek-Diederichs reduced `E`.
    pub fn with_disturbance(&self, d_new: f64, new_name: Option<String>) -> Result<Self> {
        if !(0.0..=1.0).contains(&d_new) {
            return Err(TensoLythError::Model(format!(
                "material '{}': disturbance D must be in [0, 1]",
                self.name
            )));
        }
        match self.params {
            ConstitutiveParams::HoekBrown {
                e,
                nu,
                sigci,
                gsi,
                mi,
                d,
                psi,
            } => {
                let e_new = e * hoek_diederichs_ratio(gsi, d_new) / hoek_diederichs_ratio(gsi, d);
                let mut copy = self.clone();
                copy.name = new_name.unwrap_or_else(|| format!("{}_D{d_new}", self.name));
                copy.params = ConstitutiveParams::HoekBrown {
                    e: e_new,
                    nu,
                    sigci,
                    gsi,
                    mi,
                    d: d_new,
                    psi,
                };
                Ok(copy)
            }
            _ => Err(TensoLythError::Model(
                "disturbance is only defined for Hoek-Brown rock".into(),
            )),
        }
    }

    /// True if this material has plastic strength parameters that can be reduced in SRF.
    pub fn is_plastic(&self) -> bool {
        !matches!(self.params, ConstitutiveParams::Elastic { .. })
    }

    /// Return material with strength reduced by factor `f > 0` for SRF.
    ///
    /// Fixes the audit finding where Hoek-Brown, MCC, and Von Mises were silently
    /// left unreduced in mixed-material SRF models.
    pub fn with_strength_factor(&self, f: f64) -> Self {
        let mut copy = self.clone();
        // Lock unfactored initial K0 so InitialStressMode::K0Field never mutates across SRF trials.
        copy.k0 = Some(self.effective_k0());
        copy.name = format!("{}@F={f:.6}", self.name);
        match &mut copy.params {
            ConstitutiveParams::Elastic { .. } => {
                copy.name = self.name.clone();
            }
            ConstitutiveParams::MohrCoulomb {
                c,
                phi,
                psi,
                sig_t,
                ..
            } => {
                *c /= f;
                let phi_f = (phi.to_radians().tan() / f).atan().to_degrees();
                *phi = phi_f;
                *psi = psi.min(phi_f);
                if let Some(ref mut st) = sig_t {
                    *st /= f;
                }
            }
            ConstitutiveParams::DruckerPrager { c, phi, psi, .. } => {
                *c /= f;
                let phi_f = (phi.to_radians().tan() / f).atan().to_degrees();
                *phi = phi_f;
                *psi = psi.min(phi_f);
            }
            ConstitutiveParams::VonMises { sy, .. } => {
                *sy /= f;
            }
            ConstitutiveParams::HoekBrown {
                sigci, mi, psi, ..
            } => {
                // Scale BOTH sigci and mi (=> mb) by 1/F so (s1' - s3') = sigci*(mb*s3'/sigci + s)^a
                // reduces shear capacity by exact 1/F across all confining pressures (rather than sqrt(F)).
                *sigci /= f;
                *mi /= f;
                *psi = (psi.to_radians().tan() / f).atan().to_degrees();
            }
            ConstitutiveParams::ModifiedCamClay { m, .. } => {
                // Reduce critical-state friction angle: tan(phi_F) = tan(phi_cs) / F.
                let sin_phi = (3.0 * *m) / (6.0 + *m);
                let phi = sin_phi.clamp(-0.9999, 0.9999).asin();
                let phi_f = (phi.tan() / f).atan();
                let s = phi_f.sin();
                *m = 6.0 * s / (3.0 - s);
            }
        }
        copy
    }

    /// Effective K0: explicit `self.k0` if set, otherwise `self.default_k0()`.
    pub fn effective_k0(&self) -> f64 {
        self.k0.unwrap_or_else(|| self.default_k0())
    }

    /// Default K0 = 1 - sin(phi) for frictional models, or nu / (1 - nu) for elastic/VM.
    pub fn default_k0(&self) -> f64 {
        match self.params {
            ConstitutiveParams::MohrCoulomb { phi, .. }
            | ConstitutiveParams::DruckerPrager { phi, .. } => {
                (1.0 - phi.to_radians().sin()).clamp(0.1, 1.0)
            }
            ConstitutiveParams::ModifiedCamClay { m, .. } => {
                let sin_phi = (3.0 * m) / (6.0 + m);
                (1.0 - sin_phi).clamp(0.1, 1.0)
            }
            ConstitutiveParams::Elastic { nu, .. }
            | ConstitutiveParams::VonMises { nu, .. }
            | ConstitutiveParams::HoekBrown { nu, .. } => nu / (1.0 - nu),
        }
    }

    pub fn elastic_e_nu(&self) -> Option<(f64, f64)> {
        match self.params {
            ConstitutiveParams::Elastic { e, nu }
            | ConstitutiveParams::MohrCoulomb { e, nu, .. }
            | ConstitutiveParams::DruckerPrager { e, nu, .. }
            | ConstitutiveParams::VonMises { e, nu, .. }
            | ConstitutiveParams::HoekBrown { e, nu, .. } => Some((e, nu)),
            ConstitutiveParams::ModifiedCamClay { .. } => None,
        }
    }

    pub fn validate(&self) -> Result<()> {
        if self.name.trim().is_empty() {
            return Err(TensoLythError::Model(
                "material name must not be empty".into(),
            ));
        }
        if !self.gamma_unsat.is_finite()
            || self.gamma_unsat < 0.0
            || !self.gamma_sat.is_finite()
            || self.gamma_sat < 0.0
        {
            return Err(TensoLythError::Model(format!(
                "material '{}': unit weights must be finite and >= 0",
                self.name
            )));
        }
        if let Some(k0_val) = self.k0 {
            if !k0_val.is_finite() || k0_val <= 0.0 {
                return Err(TensoLythError::Model(format!(
                    "material '{}': k0 must be finite and positive",
                    self.name
                )));
            }
        }
        if !self.k_sat.iter().all(|v| v.is_finite() && *v >= 0.0)
            || !self.vg.iter().all(|v| v.is_finite())
            || self.vg[0] <= 0.0
            || self.vg[1] <= 1.0
            || !(0.0 < self.vg[2] && self.vg[2] <= 1.0)
        {
            return Err(TensoLythError::Model(format!(
                "material '{}': invalid hydraulic parameters",
                self.name
            )));
        }
        if !self.k_angle.is_finite()
            || !(self.storage.is_finite() && self.storage >= 0.0)
            || !(0.0 < self.porosity && self.porosity < 1.0)
            || !(0.0..1.0).contains(&self.residual_saturation)
        {
            return Err(TensoLythError::Model(format!(
                "material '{}': needs storage >= 0, porosity in (0, 1), and residual saturation in \
                 [0, 1)",
                self.name
            )));
        }
        if let Suction::Saturation { limit } | Suction::Angle { limit, .. } = self.suction {
            if !limit.is_finite() || limit < 0.0 {
                return Err(TensoLythError::Model(format!(
                    "material '{}': the largest suction must be >= 0",
                    self.name
                )));
            }
        }
        if let Suction::Angle { phi_b, .. } = self.suction {
            // Strength reduction lowers the friction, so `phi_b` may exceed it a little there.
            if !(0.0..90.0).contains(&phi_b) || !self.friction_angle().is_some_and(|phi| phi > 0.0) {
                return Err(TensoLythError::Model(format!(
                    "material '{}': phi_b needs a law with a friction angle",
                    self.name
                )));
            }
        }
        match self.params {
            ConstitutiveParams::Elastic { e, nu } => {
                check_e_nu(&self.name, e, nu)?;
            }
            ConstitutiveParams::MohrCoulomb {
                e,
                nu,
                c,
                phi,
                psi,
                sig_t,
                rankine_at_apex,
            } => {
                check_e_nu(&self.name, e, nu)?;
                if !c.is_finite() || c < 0.0 || !(0.0 <= psi && psi <= phi && phi < 90.0) {
                    return Err(TensoLythError::Model(format!(
                        "material '{}': need c >= 0 and 0 <= psi <= phi < 90",
                        self.name
                    )));
                }
                if let Some(st) = sig_t {
                    if !st.is_finite() || st < 0.0 {
                        return Err(TensoLythError::Model(format!(
                            "material '{}': sig_t must be finite and >= 0",
                            self.name
                        )));
                    }
                }
                if rankine_at_apex && (phi <= 0.0 || sig_t.is_some()) {
                    return Err(TensoLythError::Model(format!(
                        "material '{}': rankine_at_apex requires phi > 0 and no sig_t",
                        self.name
                    )));
                }
                if matches!(self.drainage, Drainage::UndrainedB | Drainage::UndrainedC)
                    && phi != 0.0
                {
                    return Err(TensoLythError::Model(
                        "undrained B/C requires phi = 0 and c = su".into(),
                    ));
                }
            }
            ConstitutiveParams::DruckerPrager {
                e,
                nu,
                c,
                phi,
                psi,
                h,
                ..
            } => {
                check_e_nu(&self.name, e, nu)?;
                if !c.is_finite()
                    || c < 0.0
                    || !(0.0 <= psi && psi <= phi && phi < 90.0)
                    || !h.is_finite()
                {
                    return Err(TensoLythError::Model(format!(
                        "material '{}': invalid Drucker-Prager parameters",
                        self.name
                    )));
                }
                if matches!(self.drainage, Drainage::UndrainedB | Drainage::UndrainedC)
                    && phi != 0.0
                {
                    return Err(TensoLythError::Model(
                        "undrained B/C requires phi = 0 and c = su".into(),
                    ));
                }
            }
            ConstitutiveParams::VonMises { e, nu, sy, h } => {
                check_e_nu(&self.name, e, nu)?;
                if !sy.is_finite() || sy <= 0.0 || !h.is_finite() {
                    return Err(TensoLythError::Model(format!(
                        "material '{}': invalid Von Mises parameters",
                        self.name
                    )));
                }
            }
            ConstitutiveParams::HoekBrown {
                e,
                nu,
                sigci,
                gsi,
                mi,
                d,
                psi,
            } => {
                check_e_nu(&self.name, e, nu)?;
                if !sigci.is_finite()
                    || sigci <= 0.0
                    || !(0.0 < gsi && gsi <= 100.0)
                    || !mi.is_finite()
                    || mi <= 0.0
                    || !(0.0..=1.0).contains(&d)
                    || !(0.0 <= psi && psi < 90.0)
                {
                    return Err(TensoLythError::Model(format!(
                        "material '{}': invalid Hoek-Brown parameters",
                        self.name
                    )));
                }
                if matches!(self.drainage, Drainage::UndrainedB | Drainage::UndrainedC) {
                    return Err(TensoLythError::Model(
                        "undrained B/C is not supported for Hoek-Brown".into(),
                    ));
                }
            }
            ConstitutiveParams::ModifiedCamClay {
                nu,
                m,
                lam,
                kappa,
                e0,
                ocr,
                p_min,
                p_ref,
            } => {
                if !(-1.0 < nu && nu < 0.5)
                    || !m.is_finite()
                    || m <= 0.0
                    || !lam.is_finite()
                    || !kappa.is_finite()
                    || !(0.0 < kappa && kappa < lam)
                    || !e0.is_finite()
                    || e0 <= 0.0
                    || !ocr.is_finite()
                    || ocr < 1.0
                    || !p_min.is_finite()
                    || p_min <= 0.0
                    || !p_ref.is_finite()
                    || p_ref <= 0.0
                {
                    return Err(TensoLythError::Model(format!(
                        "material '{}': invalid Modified Cam-Clay parameters",
                        self.name
                    )));
                }
                if matches!(self.drainage, Drainage::UndrainedB | Drainage::UndrainedC) {
                    return Err(TensoLythError::Model(format!(
                        "material '{}': MCC only supports Drained or UndrainedA",
                        self.name
                    )));
                }
            }
        }
        Ok(())
    }
}

fn check_e_nu(name: &str, e: f64, nu: f64) -> Result<()> {
    if !e.is_finite() || e <= 0.0 {
        return Err(TensoLythError::Model(format!(
            "material '{name}': E must be finite and positive"
        )));
    }
    if !nu.is_finite() || !(-1.0 < nu && nu < 0.5) {
        return Err(TensoLythError::Model(format!(
            "material '{name}': nu must be in (-1, 0.5)"
        )));
    }
    Ok(())
}

/// Timoshenko beam / liner / sheet-pile wall specification (per meter out of plane).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LinerSpec {
    pub name: String,
    pub e: f64,
    pub nu: f64,
    pub a: f64,
    pub i: f64,
    pub a_s: f64,
    #[serde(default)]
    pub unit_weight: f64,
    #[serde(default)]
    pub shotcrete_ea: f64,
    #[serde(default)]
    pub shotcrete_ei: f64,
    #[serde(default = "default_100")]
    pub initial_capacity_percent: f64,
    /// What the section is made of, for checking its strength. The solver does not use it.
    #[serde(default)]
    pub section: Option<LinerSection>,
    /// Lets water through, unlike a wall or a sealed lining.
    #[serde(default)]
    pub permeable: bool,
}

/// Concrete and steel of a liner, each optional. They share the forces by stiffness.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct LinerSection {
    pub concrete: Option<ConcreteSection>,
    pub steel: Option<SteelSection>,
}

/// Concrete or shotcrete, 1 m wide.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConcreteSection {
    pub thickness: f64,
    pub e: f64,
    /// Compressive and tensile strength, both positive [kPa].
    pub compressive: f64,
    pub tensile: f64,
}

/// Steel ribs, reinforcement, or sheet piles; values of one of them.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SteelSection {
    pub e: f64,
    pub area: f64,
    pub inertia: f64,
    /// Distance between the outermost fibres [m].
    pub height: f64,
    /// Area that carries shear, such as the web. Zero leaves all shear to the concrete.
    pub shear_area: f64,
    pub yield_strength: f64,
    pub spacing: f64,
    /// Distance from the middle of the concrete [m].
    pub offset: f64,
}

impl ConcreteSection {
    pub fn inertia(&self) -> f64 {
        self.thickness.powi(3) / 12.0
    }
}

impl LinerSection {
    /// A plain section with the stiffness of the liner, with usual strengths for C25 concrete or
    /// for S275 steel, whichever its modulus is closer to.
    pub fn plain(liner: &LinerSpec) -> Self {
        let height = (12.0 * liner.i / liner.a).sqrt();
        if liner.e < 1e8 {
            // The rectangle of the same A and I has another modulus unless the liner is one.
            Self {
                concrete: Some(ConcreteSection {
                    thickness: height,
                    e: liner.e * liner.a / height,
                    compressive: 25e3,
                    tensile: 2.5e3,
                }),
                steel: None,
            }
        } else {
            Self {
                concrete: None,
                steel: Some(SteelSection {
                    e: liner.e,
                    area: liner.a,
                    inertia: liner.i,
                    height,
                    shear_area: liner.a_s,
                    yield_strength: 275e3,
                    spacing: 1.0,
                    offset: 0.0,
                }),
            }
        }
    }

    /// Axial and bending stiffness per metre of tunnel or wall.
    pub fn stiffness(&self) -> [f64; 2] {
        let concrete = self.concrete.as_ref().map_or([0.0; 2], |c| {
            [c.e * c.thickness, c.e * c.inertia()]
        });
        let Some(s) = &self.steel else { return concrete };
        let steel = [s.area, s.inertia].map(|v| s.e * v / s.spacing);
        let ea = concrete[0] + steel[0];
        let apart = concrete[0] * steel[0] / ea * s.offset * s.offset;
        [ea, concrete[1] + steel[1] + apart]
    }

    pub fn validate(&self) -> Result<()> {
        let positive = |v: &[f64]| v.iter().all(|v| v.is_finite() && *v > 0.0);
        let concrete = self.concrete.as_ref().is_none_or(|c| {
            positive(&[c.thickness, c.e, c.compressive]) && c.tensile.is_finite() && c.tensile >= 0.0
        });
        let steel = self.steel.as_ref().is_none_or(|s| {
            positive(&[s.e, s.area, s.inertia, s.height, s.yield_strength, s.spacing])
                && s.shear_area.is_finite()
                && s.shear_area >= 0.0
                && s.offset.is_finite()
        });
        if concrete && steel {
            return Ok(());
        }
        Err(TensoLythError::Model("liner section: invalid dimensions or strengths".into()))
    }
}

fn default_100() -> f64 {
    100.0
}

impl LinerSpec {
    pub fn validate(&self) -> Result<()> {
        if !self.e.is_finite()
            || self.e <= 0.0
            || !self.a.is_finite()
            || self.a <= 0.0
            || !self.i.is_finite()
            || self.i <= 0.0
        {
            return Err(TensoLythError::Model(format!(
                "liner '{}': E, A, I must be finite and positive",
                self.name
            )));
        }
        if !self.a_s.is_finite()
            || self.a_s < 0.0
            || !(-1.0 < self.nu && self.nu < 0.5)
            || !self.unit_weight.is_finite()
            || self.unit_weight < 0.0
        {
            return Err(TensoLythError::Model(format!(
                "liner '{}': invalid As, nu, or unit_weight",
                self.name
            )));
        }
        if !self.shotcrete_ea.is_finite()
            || self.shotcrete_ea < 0.0
            || !self.shotcrete_ei.is_finite()
            || self.shotcrete_ei < 0.0
            || self.shotcrete_ea > self.e * self.a * (1.0 + 1e-9)
            || self.shotcrete_ei > self.e * self.i * (1.0 + 1e-9)
            || !(0.0 < self.initial_capacity_percent && self.initial_capacity_percent <= 100.0)
        {
            return Err(TensoLythError::Model(format!(
                "liner '{}': invalid shotcrete curing parameters",
                self.name
            )));
        }
        self.section.as_ref().map_or(Ok(()), LinerSection::validate)
    }

    /// Let the whole section stiffen like shotcrete, or none of it.
    pub fn set_curing(&mut self, cures: bool) {
        let share = if cures { self.e } else { 0.0 };
        self.shotcrete_ea = share * self.a;
        self.shotcrete_ei = share * self.i;
        if !cures {
            self.initial_capacity_percent = 100.0;
        }
    }

    pub fn at_shotcrete_capacity(&self, percent: f64) -> Result<Self> {
        if !percent.is_finite() || !(0.0 < percent && percent <= 100.0) {
            return Err(TensoLythError::Model(
                "shotcrete percentage must be in (0, 100]".into(),
            ));
        }
        let factor = percent / 100.0;
        let ea = self.e * self.a - (1.0 - factor) * self.shotcrete_ea;
        let ei = self.e * self.i - (1.0 - factor) * self.shotcrete_ei;
        let new_a = ea / self.e;
        Ok(Self {
            name: self.name.clone(),
            e: self.e,
            nu: self.nu,
            a: new_a,
            i: ei / self.e,
            a_s: self.a_s * ea / (self.e * self.a),
            unit_weight: self.unit_weight * (self.a / new_a),
            shotcrete_ea: 0.0,
            shotcrete_ei: 0.0,
            initial_capacity_percent: 100.0,
            section: self.section.clone(),
            permeable: self.permeable,
        })
    }
}

/// Contact law type for interface elements.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InterfaceLaw {
    Goodman,
    UnilateralNormal,
}

impl Default for InterfaceLaw {
    fn default() -> Self {
        Self::Goodman
    }
}

/// Zero-thickness Goodman or unilateral normal contact interface specification.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InterfaceSpec {
    pub name: String,
    pub kn: f64,
    #[serde(default)]
    pub ks: f64,
    #[serde(default)]
    pub c: f64,
    #[serde(default)]
    pub phi: f64,
    #[serde(default)]
    pub psi: f64,
    #[serde(default)]
    pub sig_t: f64,
    #[serde(default)]
    pub law: InterfaceLaw,
    #[serde(default)]
    pub initial_gap: f64,
    /// Holds water back even without a wall along it, like a joint filled with clay.
    #[serde(default)]
    pub impermeable: bool,
}

impl InterfaceSpec {
    pub fn unilateral_normal(name: impl Into<String>, kn: f64, initial_gap: f64) -> Self {
        Self {
            name: name.into(),
            kn,
            ks: 0.0,
            c: 0.0,
            phi: 0.0,
            psi: 0.0,
            sig_t: 0.0,
            law: InterfaceLaw::UnilateralNormal,
            initial_gap,
            impermeable: false,
        }
    }

    pub fn from_soil(
        name: impl Into<String>,
        soil: &MaterialSpec,
        r: f64,
        t_v: f64,
        r_stiffness: Option<f64>,
    ) -> Result<Self> {
        let name = name.into();
        let (e, nu) = soil.elastic_e_nu().ok_or_else(|| {
            TensoLythError::Model(format!(
                "interface '{name}': cannot derive stiffness from '{}' (no constant E/nu)",
                soil.name
            ))
        })?;
        if !t_v.is_finite() || t_v <= 0.0 {
            return Err(TensoLythError::Model(format!(
                "interface '{name}': virtual thickness t_v must be positive"
            )));
        }
        let rs = r_stiffness.unwrap_or(r);
        if !(0.0 < r && r <= 1.0 && 0.0 < rs && rs <= 1.0) {
            return Err(TensoLythError::Model(format!(
                "interface '{name}': R and R_stiffness must be in (0, 1]"
            )));
        }
        let ei = rs * rs * e;
        let g = ei / (2.0 * (1.0 + nu));
        let eoed = ei * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
        let (soil_c, soil_phi, soil_sigt) = match soil.params {
            ConstitutiveParams::MohrCoulomb {
                c, phi, sig_t, ..
            } => (c, phi, sig_t.unwrap_or(0.0)),
            ConstitutiveParams::DruckerPrager { c, phi, .. } => (c, phi, 0.0),
            _ => (0.0, 0.0, 0.0),
        };
        let phi = (r * soil_phi.to_radians().tan()).atan().to_degrees();
        Ok(Self {
            name,
            kn: eoed / t_v,
            ks: g / t_v,
            c: r * soil_c,
            phi,
            psi: 0.0,
            sig_t: r * soil_sigt,
            law: InterfaceLaw::Goodman,
            initial_gap: 0.0,
            impermeable: false,
        })
    }

    pub fn with_strength_factor(&self, f: f64) -> Self {
        if self.law == InterfaceLaw::UnilateralNormal {
            return self.clone();
        }
        let mut copy = self.clone();
        copy.c /= f;
        copy.sig_t /= f;
        let phi_f = (self.phi.to_radians().tan() / f).atan().to_degrees();
        copy.phi = phi_f;
        copy.psi = self.psi.min(phi_f);
        copy
    }

    pub fn validate(&self) -> Result<()> {
        if !self.kn.is_finite()
            || !self.ks.is_finite()
            || !self.c.is_finite()
            || !self.phi.is_finite()
            || !self.psi.is_finite()
            || !self.sig_t.is_finite()
            || !self.initial_gap.is_finite()
            || self.initial_gap < 0.0
        {
            return Err(TensoLythError::Model(format!(
                "interface '{}': non-finite or invalid property",
                self.name
            )));
        }
        if self.law == InterfaceLaw::Goodman && self.initial_gap != 0.0 {
            return Err(TensoLythError::Model(
                "Goodman interfaces do not accept initial_gap".into(),
            ));
        }
        if self.law == InterfaceLaw::UnilateralNormal
            && (self.ks != 0.0
                || self.c != 0.0
                || self.phi != 0.0
                || self.psi != 0.0
                || self.sig_t != 0.0)
        {
            return Err(TensoLythError::Model(
                "Unilateral normal contact requires ks=c=phi=psi=sig_t=0".into(),
            ));
        }
        if self.kn <= 0.0
            || self.ks < 0.0
            || !(0.0 <= self.psi && self.psi <= self.phi && self.phi < 90.0)
            || self.c < 0.0
            || self.sig_t < 0.0
        {
            return Err(TensoLythError::Model(format!(
                "interface '{}': invalid stiffness or strength",
                self.name
            )));
        }
        Ok(())
    }
}

/// Axial bolt/grout bond-slip law per unit bonded length.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BondSlipSpec {
    pub name: String,
    pub stiffness: f64,
    pub strength: f64,
}

impl BondSlipSpec {
    pub fn validate(&self) -> Result<()> {
        if self.name.trim().is_empty()
            || !self.stiffness.is_finite()
            || self.stiffness <= 0.0
            || !self.strength.is_finite()
            || self.strength <= 0.0
        {
            return Err(TensoLythError::Model(format!(
                "bond-slip '{}': invalid name, stiffness, or strength",
                self.name
            )));
        }
        Ok(())
    }
}

/// End-anchored or fully bonded rock bolt / tieback anchor.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BoltSpec {
    pub name: String,
    pub ea: f64,
    pub t_yield: f64,
    #[serde(default)]
    pub pretension: f64,
    #[serde(default = "default_one")]
    pub spacing_out_of_plane: f64,
    #[serde(default)]
    pub bond: Option<BondSlipSpec>,
}

impl BoltSpec {
    pub fn validate(&self) -> Result<()> {
        if !self.ea.is_finite()
            || self.ea <= 0.0
            || !self.t_yield.is_finite()
            || self.t_yield <= 0.0
            || !self.spacing_out_of_plane.is_finite()
            || self.spacing_out_of_plane <= 0.0
            || !self.pretension.is_finite()
            || self.pretension < 0.0
        {
            return Err(TensoLythError::Model(format!(
                "bolt '{}': invalid EA, yield force, spacing, or pretension",
                self.name
            )));
        }
        if let Some(ref bond) = self.bond {
            bond.validate()?;
        }
        Ok(())
    }
}
