//! Mohr-Coulomb and Hoek-Brown rock that loses strength after yielding (peak and residual).
//!
//! The strength follows the equivalent plastic strain `q[0]` and is found together with the stress
//! at the end of the step. A brittle material drops to the residual strength when it first yields.
//! As in every softening analysis without an internal length, bands of failing ground are one
//! element wide, so results depend on the mesh.

use super::surfaces::difference_tangent;
use super::{ConstitutiveModel, HoekBrown, MaterialOutput, MohrCoulomb};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};
use tensolyth_model::{ConstitutiveParams, Residual, ResidualStrength};

pub struct Softening {
    params: ConstitutiveParams,
    residual: Residual,
    apex_stiffness_ratio: f64,
    peak: Box<dyn ConstitutiveModel>,
    rest: Box<dyn ConstitutiveModel>,
}

impl Softening {
    pub fn new(params: &ConstitutiveParams, residual: Residual, apex: f64) -> Result<Self> {
        Ok(Self {
            peak: weakened(params, &residual, 0.0, apex)?,
            rest: weakened(params, &residual, 1.0, apex)?,
            params: params.clone(),
            residual,
            apex_stiffness_ratio: apex,
        })
    }

    /// Run `act` with the strength at the plastic strain `eps`.
    fn at<T>(&self, eps: f64, act: impl Fn(&dyn ConstitutiveModel) -> T) -> Result<T> {
        if eps <= 0.0 {
            Ok(act(&*self.peak))
        } else if eps >= self.residual.strain {
            Ok(act(&*self.rest))
        } else {
            let share = eps / self.residual.strain;
            let now = weakened(&self.params, &self.residual, share, self.apex_stiffness_ratio)?;
            Ok(act(&*now))
        }
    }

    fn update(&self, sig: &Stress4, deps: &Strain4, q: &[f64]) -> Result<MaterialOutput> {
        let step = |eps| self.at(eps, |m| m.integrate(sig, deps, q))?;
        let before = q.first().copied().unwrap_or(0.0);
        let mut out = step(before)?;
        let at_rest = before > 0.0 && before >= self.residual.strain;
        if out.flag == PlasticFlag::Elastic || at_rest {
            return Ok(out);
        }
        if self.residual.strain <= 0.0 {
            return self.rest.integrate(sig, deps, q);
        }
        // The plastic strain grows as the strength falls, so this climbs to the first state where
        // they agree, or on to the residual strength.
        let mut eps = before;
        for _ in 0..200 {
            let next = out.q[0];
            if (next - eps).abs() <= 1e-12 + 1e-9 * next {
                return Ok(out);
            }
            eps = next;
            if eps >= self.residual.strain {
                break;
            }
            out = step(eps)?;
        }
        self.rest.integrate(sig, deps, q)
    }
}

/// The law on its way from the peak (`share = 0`) to the residual strength (`share = 1`).
fn weakened(
    params: &ConstitutiveParams,
    residual: &Residual,
    share: f64,
    apex: f64,
) -> Result<Box<dyn ConstitutiveModel>> {
    let mix = |peak: f64, rest: f64| peak + share * (rest - peak);
    match (params, residual.strength) {
        (
            &ConstitutiveParams::MohrCoulomb { e, nu, c, phi, psi, sig_t, rankine_at_apex },
            ResidualStrength::MohrCoulomb { c: c_r, phi: phi_r, psi: psi_r, sig_t: t_r },
        ) => {
            let phi_now = mix(phi, phi_r);
            let psi_now = mix(psi, psi_r).min(phi_now);
            let c_now = mix(c, c_r);
            let (sig_t_now, rankine_now) = if let Some(t) = sig_t {
                (Some(mix(t, t_r.min(t))), false)
            } else if rankine_at_apex {
                let peak_t = if phi > 1e-9 { c / phi.to_radians().tan() } else { 0.0 };
                let t_now = mix(peak_t, t_r.min(peak_t));
                let apex_now =
                    if phi_now > 1e-9 { c_now / phi_now.to_radians().tan() } else { t_now };
                (Some(t_now.min(apex_now)), false)
            } else {
                (None, false)
            };
            Ok(Box::new(MohrCoulomb::new(
                e,
                nu,
                c_now,
                phi_now,
                psi_now,
                sig_t_now,
                rankine_now,
                apex,
            )?))
        }
        (
            &ConstitutiveParams::HoekBrown { e, nu, sigci, gsi, mi, d, psi },
            ResidualStrength::HoekBrown { gsi: gsi_r },
        ) => {
            let gsi = mix(gsi, gsi_r);
            Ok(Box::new(HoekBrown::with_apex_ratio(e, nu, sigci, gsi, mi, d, psi, apex)?))
        }
        _ => Err(TensoLythError::Model("the residual strength is of another law".into())),
    }
}

impl ConstitutiveModel for Softening {
    fn n_internal(&self) -> usize {
        1
    }

    fn elastic_tangent(&self, sig: &Stress4, q: &[f64]) -> Tangent4 {
        self.peak.elastic_tangent(sig, q)
    }

    fn bulk_modulus(&self, sig: &Stress4, q: &[f64]) -> f64 {
        self.peak.bulk_modulus(sig, q)
    }

    fn integrate(&self, sig: &Stress4, deps: &Strain4, q: &[f64]) -> Result<MaterialOutput> {
        let mut out = self.update(sig, deps, q)?;
        // While the strength falls, the tangent has to know of it.
        if out.flag != PlasticFlag::Elastic && out.q[0] < self.residual.strain {
            let update = |d: &Strain4| Ok(self.update(sig, d, q)?.sig);
            if let Ok(dep) = difference_tangent(deps, &out.sig, update) {
                out.dep = dep;
            }
        }
        Ok(out)
    }

    fn strength_factor(&self, sig: &Stress4, q: &[f64]) -> Option<f64> {
        let eps = q.first().copied().unwrap_or(0.0);
        self.at(eps, |m| m.strength_factor(sig, q)).ok()?
    }
}
