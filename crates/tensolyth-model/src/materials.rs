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
#[derive(Default)]
pub enum DpMatch {
    #[default]
    PlaneStrain,
    Outer,
    Inner,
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
    /// Elastic ground with layers, equally stiff in all directions along them.
    TransverselyIsotropic {
        /// Along the layers.
        e: f64,
        /// Across the layers.
        e_n: f64,
        /// Strain along the layers from stress along them.
        nu: f64,
        /// Strain along the layers from stress across them.
        nu_n: f64,
        /// Shear modulus between the directions along and across the layers.
        g_n: f64,
        /// Direction of the layers, counterclockwise from the x axis [deg].
        angle: f64,
    },
    /// Hardening Soil (Schanz et al. 1999). Stiffnesses are for the minor compressive stress
    /// `p_ref`, except `eoed`, which is for the major one.
    HardeningSoil {
        /// Secant stiffness at half the strength in a triaxial test.
        e50: f64,
        /// Tangent stiffness in an oedometer.
        eoed: f64,
        /// Stiffness when unloaded and loaded again.
        eur: f64,
        nu_ur: f64,
        /// Power of the stress dependence.
        m: f64,
        #[serde(default = "default_pref")]
        p_ref: f64,
        c: f64,
        phi: f64,
        #[serde(default)]
        psi: f64,
        /// Strength over the asymptote of the hyperbola.
        #[serde(default = "default_rf")]
        rf: f64,
        /// Lateral pressure ratio in first loading, `1 - sin(phi)` if `None`.
        #[serde(default)]
        k0_nc: Option<f64>,
        #[serde(default = "default_one")]
        ocr: f64,
        #[serde(default)]
        sig_t: f64,
        #[serde(default)]
        small_strain: Option<SmallStrain>,
    },
    /// Soft Soil, or Soft Soil Creep with `mu_star`.
    SoftSoil {
        /// Volume strain for each e-fold of the stress in first loading.
        lam_star: f64,
        /// The same in unloading.
        kappa_star: f64,
        nu_ur: f64,
        c: f64,
        phi: f64,
        #[serde(default)]
        psi: f64,
        #[serde(default)]
        k0_nc: Option<f64>,
        #[serde(default = "default_one")]
        ocr: f64,
        #[serde(default)]
        sig_t: f64,
        /// Volume strain for each e-fold of the time.
        #[serde(default)]
        mu_star: Option<f64>,
    },
}

/// Stiffness at very small strains (Hardin-Drnevich curve of Santos and Correia).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SmallStrain {
    /// Shear modulus at `p_ref` [kPa].
    pub g0: f64,
    /// Shear strain at which the secant modulus has fallen to 72 % of `g0`.
    pub gamma_07: f64,
}

/// Strength left after yielding. It falls from the peak in proportion to the plastic strain and
/// reaches this at `strain`, or at once if that is zero.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Residual {
    #[serde(flatten)]
    pub strength: ResidualStrength,
    /// Equivalent plastic strain at which the residual strength is reached.
    #[serde(default)]
    pub strain: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "law", rename_all = "snake_case")]
pub enum ResidualStrength {
    MohrCoulomb {
        c: f64,
        phi: f64,
        #[serde(default)]
        psi: f64,
        #[serde(default)]
        sig_t: f64,
    },
    /// Hoek-Brown with a lower GSI (Cai et al. 2007).
    HoekBrown { gsi: f64 },
}

/// Parallel joints too close to draw one by one (ubiquitous joints).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct JointSet {
    /// Direction of the joints, counterclockwise from the x axis [deg].
    pub angle: f64,
    pub c: f64,
    pub phi: f64,
    #[serde(default)]
    pub psi: f64,
    #[serde(default)]
    pub sig_t: f64,
}

fn default_rf() -> f64 {
    0.9
}
fn is_one(v: &f64) -> bool {
    *v == 1.0
}

/// `phi` with its tangent divided by `f` [deg].
fn reduced_angle(phi: f64, f: f64) -> f64 {
    (phi.to_radians().tan() / f).atan().to_degrees()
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
    /// Strength after yielding, for Mohr-Coulomb and Hoek-Brown.
    #[serde(default)]
    pub residual: Option<Residual>,
    /// Joint sets that weaken ground of constant stiffness.
    #[serde(default)]
    pub joint_sets: Vec<JointSet>,
    /// Factor by which a strength reduction divides the strength of laws whose stiffness also
    /// depends on it, which has to stay the same.
    #[serde(default = "default_one", skip_serializing_if = "is_one")]
    pub reduction: f64,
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
            residual: None,
            joint_sets: Vec::new(),
            reduction: 1.0,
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
            residual: None,
            joint_sets: Vec::new(),
            reduction: 1.0,
        }
    }

    pub fn with_rankine_apex(mut self, enabled: bool) -> Self {
        if let ConstitutiveParams::MohrCoulomb { ref mut rankine_at_apex, ref mut sig_t, .. } =
            self.params
        {
            *rankine_at_apex = enabled;
            if enabled {
                *sig_t = None;
            }
        }
        self
    }

    pub fn with_sig_t(mut self, st: f64) -> Self {
        if let ConstitutiveParams::MohrCoulomb { ref mut sig_t, ref mut rankine_at_apex, .. } =
            self.params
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
            params: ConstitutiveParams::DruckerPrager { e, nu, c, phi, psi, match_mode, h: 0.0 },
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
            residual: None,
            joint_sets: Vec::new(),
            reduction: 1.0,
        }
    }

    pub fn von_mises(
        name: impl Into<String>,
        e: f64,
        nu: f64,
        sy: f64,
        h: f64,
        gamma: f64,
    ) -> Self {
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
            residual: None,
            joint_sets: Vec::new(),
            reduction: 1.0,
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
            params: ConstitutiveParams::HoekBrown { e, nu, sigci, gsi, mi, d, psi },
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
            residual: None,
            joint_sets: Vec::new(),
            reduction: 1.0,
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
            residual: None,
            joint_sets: Vec::new(),
            reduction: 1.0,
        }
    }

    /// The same material with another law.
    pub fn with_params(mut self, params: ConstitutiveParams) -> Self {
        self.params = params;
        self
    }

    /// Hardening Soil with the usual ratios `eoed = e50` and `eur = 3 e50`.
    pub fn hardening_soil(name: impl Into<String>, e50: f64, c: f64, phi: f64, gamma: f64) -> Self {
        Self::elastic(name, e50, 0.2, gamma).with_params(ConstitutiveParams::HardeningSoil {
            e50,
            eoed: e50,
            eur: 3.0 * e50,
            nu_ur: 0.2,
            m: 0.5,
            p_ref: default_pref(),
            c,
            phi,
            psi: 0.0,
            rf: default_rf(),
            k0_nc: None,
            ocr: 1.0,
            sig_t: 0.0,
            small_strain: None,
        })
    }

    pub fn soft_soil(
        name: impl Into<String>,
        lam_star: f64,
        kappa_star: f64,
        c: f64,
        phi: f64,
        gamma: f64,
    ) -> Self {
        Self::elastic(name, 1.0, 0.15, gamma).with_params(ConstitutiveParams::SoftSoil {
            lam_star,
            kappa_star,
            nu_ur: 0.15,
            c,
            phi,
            psi: 0.0,
            k0_nc: None,
            ocr: 1.0,
            sig_t: 0.0,
            mu_star: None,
        })
    }

    /// Whether the ground goes on deforming under constant stress.
    pub fn creeps(&self) -> bool {
        matches!(self.params, ConstitutiveParams::SoftSoil { mu_star: Some(_), .. })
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

    /// Whether the law has a cohesion and a friction angle that an interface can take over.
    pub fn has_cohesion_and_friction(&self) -> bool {
        self.friction_angle().is_some()
    }

    /// Friction angle [deg] of the laws that have one.
    pub fn friction_angle(&self) -> Option<f64> {
        match self.params {
            ConstitutiveParams::MohrCoulomb { phi, .. }
            | ConstitutiveParams::DruckerPrager { phi, .. }
            | ConstitutiveParams::HardeningSoil { phi, .. }
            | ConstitutiveParams::SoftSoil { phi, .. } => Some(phi),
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
            ConstitutiveParams::HoekBrown { e, nu, sigci, gsi, mi, d, psi } => {
                let e_new = e * hoek_diederichs_ratio(gsi, d_new) / hoek_diederichs_ratio(gsi, d);
                let mut copy = self.clone();
                copy.name = new_name.unwrap_or_else(|| format!("{}_D{d_new}", self.name));
                copy.params =
                    ConstitutiveParams::HoekBrown { e: e_new, nu, sigci, gsi, mi, d: d_new, psi };
                Ok(copy)
            }
            _ => {
                Err(TensoLythError::Model("disturbance is only defined for Hoek-Brown rock".into()))
            }
        }
    }

    /// The same ground with its stiffness reduced to a share of it.
    pub fn with_stiffness_share(&self, share: f64) -> Self {
        let mut copy = self.clone();
        match &mut copy.params {
            ConstitutiveParams::Elastic { e, .. }
            | ConstitutiveParams::MohrCoulomb { e, .. }
            | ConstitutiveParams::DruckerPrager { e, .. }
            | ConstitutiveParams::VonMises { e, .. }
            | ConstitutiveParams::HoekBrown { e, .. } => *e *= share,
            ConstitutiveParams::TransverselyIsotropic { e, e_n, g_n, .. } => {
                *e *= share;
                *e_n *= share;
                *g_n *= share;
            }
            ConstitutiveParams::HardeningSoil { e50, eoed, eur, small_strain, .. } => {
                *e50 *= share;
                *eoed *= share;
                *eur *= share;
                if let Some(small) = small_strain {
                    small.g0 *= share;
                }
            }
            ConstitutiveParams::SoftSoil { lam_star, kappa_star, .. } => {
                *lam_star /= share;
                *kappa_star /= share;
            }
            ConstitutiveParams::ModifiedCamClay { lam, kappa, .. } => {
                *lam /= share;
                *kappa /= share;
            }
        }
        copy
    }

    /// True if this material has plastic strength parameters that can be reduced in SRF.
    pub fn is_plastic(&self) -> bool {
        !self.joint_sets.is_empty()
            || !matches!(
                self.params,
                ConstitutiveParams::Elastic { .. }
                    | ConstitutiveParams::TransverselyIsotropic { .. }
            )
    }

    /// Return material with strength reduced by factor `f > 0` for SRF.
    ///
    /// Fixes the audit finding where Hoek-Brown, MCC, and Von Mises were silently
    /// left unreduced in mixed-material SRF models.
    pub fn with_strength_factor(&self, f: f64) -> Self {
        let mut copy = self.clone();
        // Lock unfactored initial K0 so InitialStressMode::K0Field never mutates across SRF trials.
        // Laws without a friction angle take it from Poisson's ratio, which stays, and may give 0.
        if self.k0_follows_strength() {
            copy.k0 = Some(self.effective_k0());
        }
        // The pore pressures hold `tan(phi_b) / tan(phi)` of the suction, so both angles go down
        // together. The soil laws divide their whole strength in `reduction` instead.
        if let Suction::Angle { phi_b, .. } = &mut copy.suction {
            if matches!(
                self.params,
                ConstitutiveParams::MohrCoulomb { .. } | ConstitutiveParams::DruckerPrager { .. }
            ) {
                *phi_b = reduced_angle(*phi_b, f);
            }
        }
        copy.name = format!("{}@F={f:.6}", self.name);
        if let Some(residual) = &mut copy.residual {
            match &mut residual.strength {
                ResidualStrength::MohrCoulomb { c, phi, psi, sig_t } => {
                    *c /= f;
                    *phi = reduced_angle(*phi, f);
                    *psi = psi.min(*phi);
                    *sig_t /= f;
                }
                // It shares `sigci` and `mi` with the peak.
                ResidualStrength::HoekBrown { .. } => {}
            }
        }
        for set in &mut copy.joint_sets {
            set.c /= f;
            set.phi = reduced_angle(set.phi, f);
            set.psi = set.psi.min(set.phi);
            set.sig_t /= f;
        }
        match &mut copy.params {
            ConstitutiveParams::Elastic { .. }
            | ConstitutiveParams::TransverselyIsotropic { .. } => {
                if copy.joint_sets.is_empty() {
                    copy.name = self.name.clone();
                }
            }
            ConstitutiveParams::HardeningSoil { .. } | ConstitutiveParams::SoftSoil { .. } => {
                copy.reduction *= f;
            }
            ConstitutiveParams::MohrCoulomb { c, phi, psi, sig_t, .. } => {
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
            ConstitutiveParams::HoekBrown { sigci, mi, psi, .. } => {
                // Scale BOTH sigci and mi (=> mb) by 1/F so (s1' - s3') = sigci*(mb*s3'/sigci + s)^a
                // reduces shear capacity by exact 1/F across all confining pressures (rather than sqrt(F)).
                // The tensile strength `s * sigci / mb` stays the same: with it, no choice of
                // `sigci`, `mi`, and `s` divides the shear strength by the same factor everywhere.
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

    /// Whether the default K0 comes from the strength.
    fn k0_follows_strength(&self) -> bool {
        matches!(
            self.params,
            ConstitutiveParams::MohrCoulomb { .. }
                | ConstitutiveParams::DruckerPrager { .. }
                | ConstitutiveParams::ModifiedCamClay { .. }
                | ConstitutiveParams::HardeningSoil { .. }
                | ConstitutiveParams::SoftSoil { .. }
        )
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
            ConstitutiveParams::HardeningSoil { phi, k0_nc, ocr, nu_ur: nu, .. }
            | ConstitutiveParams::SoftSoil { phi, k0_nc, ocr, nu_ur: nu, .. } => {
                // The ground has been unloaded from `ocr` times its stress.
                let first = k0_nc.unwrap_or(1.0 - phi.to_radians().sin());
                (first * ocr - nu / (1.0 - nu) * (ocr - 1.0)).clamp(0.1, 3.0)
            }
            ConstitutiveParams::TransverselyIsotropic { e, e_n, nu, nu_n, angle, .. } => {
                // Level layers without sideways strain; steep ones as if equally stiff.
                if angle.to_radians().sin().abs() < 0.5 {
                    nu_n * e / (e_n * (1.0 - nu))
                } else {
                    nu / (1.0 - nu)
                }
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
            ConstitutiveParams::TransverselyIsotropic { e, e_n, nu, .. } => Some((e.min(e_n), nu)),
            ConstitutiveParams::HardeningSoil { e50, nu_ur, .. } => Some((e50, nu_ur)),
            ConstitutiveParams::SoftSoil { kappa_star, nu_ur, .. } => {
                let bulk = default_pref() / kappa_star;
                Some((3.0 * bulk * (1.0 - 2.0 * nu_ur), nu_ur))
            }
            ConstitutiveParams::ModifiedCamClay { .. } => None,
        }
    }

    pub fn validate(&self) -> Result<()> {
        if self.name.trim().is_empty() {
            return Err(TensoLythError::Model("material name must not be empty".into()));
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
        let undrained = matches!(self.drainage, Drainage::UndrainedA | Drainage::UndrainedB);
        if undrained && self.kw_n.is_some_and(|k| !(k.is_finite() && k > 0.0)) {
            return self.invalid("Kw / n must be finite and positive");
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
            if !(0.0..90.0).contains(&phi_b) || !self.friction_angle().is_some_and(|phi| phi > 0.0)
            {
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
            ConstitutiveParams::MohrCoulomb { e, nu, c, phi, psi, sig_t, rankine_at_apex } => {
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
            ConstitutiveParams::DruckerPrager { e, nu, c, phi, psi, h, .. } => {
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
            ConstitutiveParams::HoekBrown { e, nu, sigci, gsi, mi, d, psi } => {
                check_e_nu(&self.name, e, nu)?;
                if !sigci.is_finite()
                    || sigci <= 0.0
                    || !(0.0 < gsi && gsi <= 100.0)
                    || !mi.is_finite()
                    || mi <= 0.0
                    || !(0.0..=1.0).contains(&d)
                    || !(0.0..90.0).contains(&psi)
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
            ConstitutiveParams::ModifiedCamClay { nu, m, lam, kappa, e0, ocr, p_min, p_ref } => {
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
            ConstitutiveParams::TransverselyIsotropic { e, e_n, nu, nu_n, g_n, angle } => {
                check_e_nu(&self.name, e, nu)?;
                let stiff = [e_n, g_n].iter().all(|v| v.is_finite() && *v > 0.0);
                if !stiff || !angle.is_finite() || !(1.0 - nu - 2.0 * nu_n * nu_n * e / e_n > 0.0) {
                    return self.invalid("layers need E, G > 0 and 1 - nu > 2 nu_n^2 E / E_n");
                }
            }
            ConstitutiveParams::HardeningSoil {
                e50,
                eoed,
                eur,
                nu_ur,
                m,
                p_ref,
                rf,
                small_strain,
                ..
            } => {
                self.check_soil()?;
                if ![e50, eoed, p_ref].iter().all(|v| v.is_finite() && *v > 0.0)
                    || !(0.0 < rf && rf < 1.0)
                    || !(eur.is_finite() && eur * (2.0 - rf) > 2.0 * e50)
                    || !(0.0..=1.0).contains(&m)
                {
                    return self.invalid(
                        "needs E50, Eoed > 0, Eur > 2 E50 / (2 - Rf), m in [0, 1], Rf in (0, 1)",
                    );
                }
                if let Some(SmallStrain { g0, gamma_07 }) = small_strain {
                    let g_ur = eur / (2.0 * (1.0 + nu_ur));
                    if !(g0.is_finite() && g0 > g_ur) || !(0.0 < gamma_07 && gamma_07 < 0.1) {
                        return self.invalid("needs G0 > Gur and gamma_07 in (0, 0.1)");
                    }
                }
            }
            ConstitutiveParams::SoftSoil {
                lam_star,
                kappa_star,
                nu_ur,
                phi,
                k0_nc,
                mu_star,
                ..
            } => {
                self.check_soil()?;
                if !(0.0 < kappa_star && kappa_star < lam_star && lam_star < 1.0) {
                    return self.invalid("needs 0 < kappa* < lambda* < 1");
                }
                if mu_star.is_some_and(|mu| !(0.0 < mu && mu < lam_star - kappa_star)) {
                    return self.invalid("needs 0 < mu* < lambda* - kappa*");
                }
                let k0 = k0_nc.unwrap_or(1.0 - phi.to_radians().sin());
                let ratio = lam_star / kappa_star;
                let below =
                    (1.0 + 2.0 * k0) * (1.0 - 2.0 * nu_ur) * ratio - (1.0 - k0) * (1.0 + nu_ur);
                if !(below > 0.0) {
                    return self.invalid("Soft Soil: no cap gives this K0nc");
                }
            }
        }
        if let Some(Residual { strength, strain }) = self.residual {
            let fits = match (strength, &self.params) {
                (
                    ResidualStrength::MohrCoulomb { c, phi, psi, sig_t },
                    &ConstitutiveParams::MohrCoulomb { c: c0, phi: phi0, .. },
                ) => {
                    let ordered = 0.0 <= psi && psi <= phi && phi <= phi0;
                    (0.0..=c0).contains(&c) && ordered && sig_t.is_finite() && sig_t >= 0.0
                }
                (
                    ResidualStrength::HoekBrown { gsi },
                    &ConstitutiveParams::HoekBrown { gsi: gsi0, .. },
                ) => 0.0 < gsi && gsi <= gsi0,
                _ => false,
            };
            if !fits || !(strain.is_finite() && strain >= 0.0) {
                return self.invalid(
                    "the residual strength must be of the same law and not above the peak",
                );
            }
        }
        for set in &self.joint_sets {
            let finite = [set.angle, set.c, set.sig_t].iter().all(|v| v.is_finite());
            let ordered = 0.0 <= set.psi && set.psi <= set.phi && set.phi < 90.0;
            if !finite || !ordered || set.c < 0.0 || set.sig_t < 0.0 {
                return self.invalid("joint sets need c, sig_t >= 0 and 0 <= psi <= phi < 90");
            }
        }
        let varies = matches!(
            self.params,
            ConstitutiveParams::ModifiedCamClay { .. }
                | ConstitutiveParams::HardeningSoil { .. }
                | ConstitutiveParams::SoftSoil { .. }
        );
        if varies && !self.joint_sets.is_empty() {
            return self.invalid("joint sets need a law with constant stiffness");
        }
        if !(self.reduction.is_finite() && self.reduction > 0.0) {
            return self.invalid("the strength reduction must be positive");
        }
        Ok(())
    }

    fn invalid(&self, what: &str) -> Result<()> {
        Err(TensoLythError::Model(format!("material '{}': {what}", self.name)))
    }

    /// Values that Hardening Soil and Soft Soil have in common.
    fn check_soil(&self) -> Result<()> {
        let (ConstitutiveParams::HardeningSoil { c, phi, psi, nu_ur, k0_nc, ocr, sig_t, .. }
        | ConstitutiveParams::SoftSoil { c, phi, psi, nu_ur, k0_nc, ocr, sig_t, .. }) = self.params
        else {
            return Ok(());
        };
        if !(c.is_finite() && c >= 0.0) || !(0.0 <= psi && psi <= phi && 0.0 < phi && phi < 60.0) {
            return self.invalid("needs c >= 0, 0 < phi < 60, and 0 <= psi <= phi");
        }
        if !(0.0..0.5).contains(&nu_ur) || !(sig_t.is_finite() && sig_t >= 0.0) {
            return self.invalid("needs nu_ur in [0, 0.5) and sig_t >= 0");
        }
        if !(ocr.is_finite() && ocr >= 1.0) || k0_nc.is_some_and(|k| !(0.0 < k && k < 1.0)) {
            return self.invalid("needs OCR >= 1 and K0nc in (0, 1)");
        }
        if matches!(self.drainage, Drainage::UndrainedB | Drainage::UndrainedC) {
            return self.invalid("only drained and undrained A work with this law");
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
        return Err(TensoLythError::Model(format!("material '{name}': nu must be in (-1, 0.5)")));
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
    /// What the section is made of, for checking its strength. The solver uses it only for
    /// `LinerStrength::Section`.
    #[serde(default)]
    pub section: Option<LinerSection>,
    /// Lets water through, unlike a wall or a sealed lining.
    #[serde(default)]
    pub permeable: bool,
    /// Forces that the section can take before it yields. `None` stays elastic.
    #[serde(default)]
    pub yields_at: Option<LinerStrength>,
    /// Distance of the middle of the section from the drawn line, to the left of its direction [m].
    #[serde(default)]
    pub offset: f64,
    /// Lining that this one is a layer of. It follows the same line and has its own stages.
    #[serde(default)]
    pub layer_of: Option<String>,
}

/// Fully plastic strength of a liner per metre out of plane.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LinerStrength {
    /// From the concrete and steel of `LinerSpec::section`, or of a plain section without it.
    Section,
    /// Compression and tension without moment [kN/m], and the moment without axial force [kNm/m].
    /// The moment falls linearly towards both.
    Given { compression: f64, tension: f64, moment: f64 },
}

/// Moment and axial force that a section carries at most: `a_n * n + a_m * m <= limit` for each
/// `[a_n, a_m, limit]`, with tension and the moment that pulls on the left side positive.
pub type YieldSides = Vec<[f64; 3]>;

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
        let concrete =
            self.concrete.as_ref().map_or([0.0; 2], |c| [c.e * c.thickness, c.e * c.inertia()]);
        let Some(s) = &self.steel else { return concrete };
        let steel = [s.area, s.inertia].map(|v| s.e * v / s.spacing);
        let ea = concrete[0] + steel[0];
        let apart = concrete[0] * steel[0] / ea * s.offset * s.offset;
        [ea, concrete[1] + steel[1] + apart]
    }

    /// Corners `[n, m]`, counterclockwise, of the forces per metre that the section carries when all
    /// of it yields, in tension on one side of a line and in compression on the other. The steel
    /// counts as two flanges with its area and plastic moment.
    fn plastic_corners(&self, cured: f64) -> Vec<[f64; 2]> {
        const STRIPS: usize = 24;
        // Position to the left, tension, and compression that a part of the section carries.
        let mut parts: Vec<[f64; 3]> = Vec::new();
        if let Some(c) = &self.concrete {
            let strip = c.thickness / STRIPS as f64;
            for i in 0..STRIPS {
                let y = -0.5 * c.thickness + (i as f64 + 0.5) * strip;
                parts.push([y, c.tensile * cured * strip, c.compressive * cured * cured * strip]);
            }
        }
        if let Some(s) = &self.steel {
            // Flanges as far apart as they are in a section of the same inertia.
            let arm = (s.inertia / s.area).sqrt().min(0.5 * s.height);
            let force = 0.5 * s.area * s.yield_strength / s.spacing;
            parts.extend([-arm, arm].map(|y| [s.offset + y, force, force]));
        }
        parts.sort_by(|a, b| a[0].total_cmp(&b[0]));
        // Axial forces act in the elastic centre, where the liner has its axis.
        let steel = self.steel.as_ref().map_or([0.0; 2], |s| [s.e * s.area / s.spacing, s.offset]);
        let concrete = self.concrete.as_ref().map_or(0.0, |c| c.e * c.thickness);
        let axis = steel[0] * steel[1] / (steel[0] + concrete).max(1e-30);
        let forces = |stretched: &dyn Fn(usize) -> bool| {
            parts.iter().enumerate().fold([0.0; 2], |[n, m], (i, [y, tension, compression])| {
                let f = if stretched(i) { *tension } else { -compression };
                [n + f, m + f * (y - axis)]
            })
        };
        let count = parts.len();
        // From all in tension over the left side in tension to all in compression, and back.
        let there = (0..count).map(|k| forces(&|i| i >= k));
        let back = (0..count).map(|k| forces(&|i| i < k));
        let mut corners: Vec<[f64; 2]> = there.collect();
        corners.extend(back);
        corners
    }

    pub fn validate(&self) -> Result<()> {
        let positive = |v: &[f64]| v.iter().all(|v| v.is_finite() && *v > 0.0);
        let concrete = self.concrete.as_ref().is_none_or(|c| {
            positive(&[c.thickness, c.e, c.compressive])
                && c.tensile.is_finite()
                && c.tensile >= 0.0
        });
        let steel = self.steel.as_ref().is_none_or(|s| {
            positive(&[s.e, s.area, s.inertia, s.height, s.yield_strength, s.spacing])
                && s.shear_area.is_finite()
                && s.shear_area >= 0.0
                && s.offset.is_finite()
        });
        if (self.concrete.is_some() || self.steel.is_some()) && concrete && steel {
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
        if let Some(LinerStrength::Given { compression, tension, moment }) = self.yields_at {
            if ![compression, tension, moment].iter().all(|v| v.is_finite() && *v > 0.0) {
                return Err(TensoLythError::Model(format!(
                    "liner '{}': the strengths must be positive",
                    self.name
                )));
            }
        }
        if !self.offset.is_finite() || self.layer_of.as_ref() == Some(&self.name) {
            return Err(TensoLythError::Model(format!(
                "liner '{}': invalid offset or layer",
                self.name
            )));
        }
        self.section.as_ref().map_or(Ok(()), LinerSection::validate)
    }

    /// Sides of the region of axial forces and moments that the section can take. `cured` is the
    /// share of the final stiffness that shotcrete has reached; its strengths follow from the usual
    /// relations E ~ sqrt(fc) and ft ~ sqrt(fc). Empty if the liner stays elastic.
    pub fn yield_sides(&self, cured: f64) -> YieldSides {
        let corners: Vec<[f64; 2]> = match self.yields_at {
            None => return Vec::new(),
            Some(LinerStrength::Given { compression, tension, moment }) => {
                let k = cured * cured;
                vec![
                    [tension * k, 0.0],
                    [0.0, moment * k],
                    [-compression * k, 0.0],
                    [0.0, -moment * k],
                ]
            }
            Some(LinerStrength::Section) => {
                let plain;
                let section = match &self.section {
                    Some(section) => section,
                    None => {
                        plain = LinerSection::plain(self);
                        &plain
                    }
                };
                section.plastic_corners(cured)
            }
        };
        let next = corners.iter().cycle().skip(1);
        let sides = corners.iter().zip(next).filter_map(|(a, b)| {
            let (dn, dm) = (b[0] - a[0], b[1] - a[1]);
            let length = dn.hypot(dm);
            // Corners go around counterclockwise in the plane of axial force and moment.
            let (a_n, a_m) = (dm / length, -dn / length);
            (length > 1e-9).then_some([a_n, a_m, a_n * a[0] + a_m * a[1]])
        });
        sides.collect()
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
            return Err(TensoLythError::Model("shotcrete percentage must be in (0, 100]".into()));
        }
        let factor = percent / 100.0;
        let ea_steel = (self.e * self.a - self.shotcrete_ea).max(0.0);
        let ea = (ea_steel + factor * self.shotcrete_ea).max(factor * self.e * self.a * 1e-12);
        let ei = if self.shotcrete_ea > 0.0 || self.shotcrete_ei > 0.0 {
            if let Some(sec) = &self.section {
                if let (Some(c), Some(s)) = (&sec.concrete, &sec.steel) {
                    let ea_c = c.e * factor * c.thickness;
                    let ei_c = c.e * factor * c.inertia();
                    let ea_s = s.e * s.area / s.spacing;
                    let ei_s = s.e * s.inertia / s.spacing;
                    let ea_t = ea_c + ea_s;
                    ei_c + ei_s
                        + if ea_t > 0.0 { ea_c * ea_s / ea_t * s.offset * s.offset } else { 0.0 }
                } else {
                    let ei_steel = (self.e * self.i - self.shotcrete_ei).max(0.0);
                    (ei_steel + factor * self.shotcrete_ei).max(factor * self.e * self.i * 1e-12)
                }
            } else {
                let ei_steel = (self.e * self.i - self.shotcrete_ei).max(0.0);
                (ei_steel + factor * self.shotcrete_ei).max(factor * self.e * self.i * 1e-12)
            }
        } else {
            self.e * self.i
        };
        let new_a = ea / self.e;
        let unit_weight = if self.unit_weight == 0.0 || new_a <= 0.0 {
            0.0
        } else {
            self.unit_weight * (self.a / new_a)
        };
        Ok(Self {
            name: self.name.clone(),
            e: self.e,
            nu: self.nu,
            a: new_a,
            i: ei / self.e,
            a_s: self.a_s * ea / (self.e * self.a),
            unit_weight,
            shotcrete_ea: 0.0,
            shotcrete_ei: 0.0,
            initial_capacity_percent: 100.0,
            section: self.section.clone(),
            ..self.clone()
        })
    }
}

/// Contact law type for interface elements.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[derive(Default)]
pub enum InterfaceLaw {
    #[default]
    Goodman,
    UnilateralNormal,
    /// Rough rock joint (Barton and Bandis): `phi` is the residual friction, and `jrc` and `jcs`
    /// add to it at low normal stress.
    BartonBandis,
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
    /// Joint roughness coefficient, for `BartonBandis`.
    #[serde(default)]
    pub jrc: f64,
    /// Compressive strength of the joint walls [kPa], for `BartonBandis`.
    #[serde(default)]
    pub jcs: f64,
    /// Factor by which a strength reduction divides the strength of `BartonBandis`.
    #[serde(default = "default_one", skip_serializing_if = "is_one")]
    pub reduction: f64,
}

/// Largest friction angle of rough joints [deg], as Barton suggests for low normal stress.
const STEEPEST_JOINT: f64 = 70.0;

impl InterfaceSpec {
    /// Rough rock joint with the residual friction `phi_r`.
    pub fn barton_bandis(
        name: impl Into<String>,
        kn: f64,
        ks: f64,
        jrc: f64,
        jcs: f64,
        phi_r: f64,
    ) -> Self {
        Self {
            ks,
            phi: phi_r,
            law: InterfaceLaw::BartonBandis,
            jrc,
            jcs,
            ..Self::unilateral_normal(name, kn, 0.0)
        }
    }

    /// Shear strength of a `BartonBandis` joint at the normal pressure `n`, and its slope.
    pub fn barton_strength(&self, n: f64) -> (f64, f64) {
        if n <= 0.0 {
            return (0.0, STEEPEST_JOINT.to_radians().tan() / self.reduction);
        }
        let rough = self.jrc * (self.jcs / n).log10();
        let (angle, falls) = if rough <= 0.0 {
            (self.phi, false)
        } else if self.phi + rough >= STEEPEST_JOINT {
            (STEEPEST_JOINT, false)
        } else {
            (self.phi + rough, true)
        };
        let tan = angle.to_radians().tan();
        // The angle changes by `-jrc / ln(10)` degrees for each e-fold of the pressure.
        let bend = if falls {
            (1.0 + tan * tan) * (self.jrc / std::f64::consts::LN_10).to_radians()
        } else {
            0.0
        };
        (n * tan / self.reduction, (tan - bend) / self.reduction)
    }

    /// Tangent of the dilation angle of a `BartonBandis` joint at the normal pressure `n`, half the
    /// share of the roughness in the friction angle, and its slope.
    pub fn barton_dilation(&self, n: f64) -> (f64, f64) {
        let most = STEEPEST_JOINT - self.phi;
        let rough = match n > 0.0 {
            true => self.jrc * (self.jcs / n).log10(),
            // A smooth joint does not dilate, however little presses on it.
            false if self.jrc > 0.0 => most,
            false => 0.0,
        };
        if rough <= 0.0 {
            return (0.0, 0.0);
        }
        let tan = (0.5 * rough.min(most)).to_radians().tan();
        if rough >= most {
            return (tan / self.reduction, 0.0);
        }
        let turn = -(0.5 * self.jrc / std::f64::consts::LN_10).to_radians() / n;
        (tan / self.reduction, (1.0 + tan * tan) * turn / self.reduction)
    }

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
            jrc: 0.0,
            jcs: 0.0,
            reduction: 1.0,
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
            ConstitutiveParams::MohrCoulomb { c, phi, sig_t, .. } => (c, phi, sig_t.unwrap_or(0.0)),
            ConstitutiveParams::DruckerPrager { c, phi, .. } => (c, phi, 0.0),
            ConstitutiveParams::HardeningSoil { c, phi, sig_t, .. }
            | ConstitutiveParams::SoftSoil { c, phi, sig_t, .. } => (c, phi, sig_t),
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
            jrc: 0.0,
            jcs: 0.0,
            reduction: 1.0,
        })
    }

    pub fn with_strength_factor(&self, f: f64) -> Self {
        if self.law == InterfaceLaw::UnilateralNormal {
            return self.clone();
        }
        let mut copy = self.clone();
        if self.law == InterfaceLaw::BartonBandis {
            copy.reduction *= f;
            return copy;
        }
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
        if self.law != InterfaceLaw::UnilateralNormal && self.initial_gap != 0.0 {
            return Err(TensoLythError::Model(
                "only unilateral normal contacts accept initial_gap".into(),
            ));
        }
        if self.law == InterfaceLaw::BartonBandis {
            let sound = (0.0..=20.0).contains(&self.jrc)
                && self.jcs.is_finite()
                && self.jcs > 0.0
                && 0.0 < self.phi
                && self.phi < STEEPEST_JOINT
                && self.ks > 0.0
                && self.reduction > 0.0;
            if !sound || [self.c, self.psi, self.sig_t] != [0.0; 3] {
                return Err(TensoLythError::Model(format!(
                    "interface '{}': Barton-Bandis needs JRC in [0, 20], JCS > 0, ks > 0, a residual \
                     friction in (0, 70), and no c, psi, or sig_t",
                    self.name
                )));
            }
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
    /// Friction angle between the bolt or grout and the rock [deg], which adds to the strength with
    /// the pressure of the ground on `perimeter`: friction bolts and cable bolts.
    #[serde(default)]
    pub friction: f64,
    /// [m]
    #[serde(default)]
    pub perimeter: f64,
}

impl BondSlipSpec {
    /// Strength per length under the pressure `confinement` of the ground [kN/m].
    pub fn strength_under(&self, confinement: f64) -> f64 {
        self.strength + self.friction.to_radians().tan() * self.perimeter * confinement.max(0.0)
    }

    pub fn validate(&self) -> Result<()> {
        if self.name.trim().is_empty()
            || !self.stiffness.is_finite()
            || self.stiffness <= 0.0
            || !self.strength.is_finite()
            || self.strength < 0.0
            || !(0.0..90.0).contains(&self.friction)
            || !self.perimeter.is_finite()
            || self.perimeter < 0.0
            || self.strength + self.friction * self.perimeter <= 0.0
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
    /// Goes slack instead of taking compression, like cables, geotextiles, and geogrids.
    #[serde(default)]
    pub tension_only: bool,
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
