//! Soft Soil and Soft Soil Creep (Vermeer and Neher 1999) for normally consolidated clay.
//!
//! State `q = [eps_p, p_c]`. The volume follows the logarithm of the stress, with `lambda*` in
//! first loading and `kappa*` otherwise. With `mu*` there is no yielding in compression. Instead
//! the clay creeps all the time, faster the closer it is to `p_c`, so first loading needs time.

use super::surfaces::{
    deviator, difference_tangent, extremes, from_principal, mean, principal, return_to_surfaces,
    shares, Returned, Strength, Surface, STRENGTHS, V3,
};
use super::{
    equivalent_plastic_strain_principal, isotropic_elastic_d, mat4_vec, ConstitutiveModel,
    MaterialOutput,
};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};
use tensolyth_model::ConstitutiveParams;

const CAP: usize = STRENGTHS;
/// Smallest mean stress that counts for the stiffness [kPa].
const LEAST: f64 = 1.0;
/// Age of normally consolidated clay [days].
const AGE: f64 = 1.0;

pub struct SoftSoil {
    kappa: f64,
    /// `lambda* - kappa*`.
    beta: f64,
    nu: f64,
    /// `c cot(phi)`.
    a: f64,
    k0_nc: f64,
    ocr: f64,
    mu: Option<f64>,
    strength: Strength,
    sin_psi: f64,
    /// Square of the slope of the cap.
    m2: f64,
}

impl SoftSoil {
    pub fn new(params: &ConstitutiveParams, reduction: f64) -> Result<Self> {
        let &ConstitutiveParams::SoftSoil {
            lam_star,
            kappa_star,
            nu_ur,
            c,
            phi,
            psi,
            k0_nc,
            ocr,
            sig_t,
            mu_star,
        } = params
        else {
            return Err(TensoLythError::Model("not a Soft Soil".into()));
        };
        let k0 = k0_nc.unwrap_or(1.0 - phi.to_radians().sin());
        // Slope of the cap that gives K0nc in first loading (Brinkgreve 1994).
        let ratio = lam_star / kappa_star;
        let (all, side) = (1.0 + 2.0 * k0, 1.0 - k0);
        let below = all * (1.0 - 2.0 * nu_ur) * ratio - side * (1.0 + nu_ur);
        if below <= 0.0 {
            return Err(TensoLythError::Model("Soft Soil: no cap gives this K0nc".into()));
        }
        let m2 =
            9.0 * (side * side / (all * all) + side * (1.0 - 2.0 * nu_ur) * (ratio - 1.0) / below);
        let strength = Strength::new(c, phi, sig_t, reduction);
        Ok(Self {
            kappa: kappa_star,
            beta: lam_star - kappa_star,
            nu: nu_ur,
            a: c / phi.to_radians().tan(),
            k0_nc: k0,
            ocr,
            mu: mu_star,
            strength,
            sin_psi: psi.to_radians().sin().min(strength.sin_phi),
            m2,
        })
    }

    /// Mean stress on the same cap as `s`.
    fn equivalent(&self, s: &V3) -> f64 {
        let (p, q) = (mean(s), deviator(s));
        p + q * q / (self.m2 * (p + self.a).max(LEAST))
    }

    fn cap_normal(&self, s: &V3) -> V3 {
        let (p, q) = (mean(s), deviator(s));
        let base = (p + self.a).max(LEAST);
        let volume = if p + self.a > LEAST { 1.0 - q * q / (self.m2 * base * base) } else { 1.0 };
        s.map(|v| 3.0 * (v - p) / (self.m2 * base) + volume / 3.0)
    }

    /// Like `cap_normal`, but without loss of strength beyond the critical state.
    fn cap_flow(&self, s: &V3) -> V3 {
        let n = self.cap_normal(s);
        let short = (-n.iter().sum::<f64>()).max(0.0) / 3.0;
        n.map(|v| v + short)
    }

    /// The flow of the cap is that at the start of the substep.
    fn surface(&self, id: usize, s: &V3, pc: f64, flow: &V3) -> Surface {
        if id < STRENGTHS {
            return self.strength.surface(id, s, self.sin_psi);
        }
        Surface {
            f: self.equivalent(s) - pc,
            normal: self.cap_normal(s),
            flow: *flow,
            hardening: (pc + self.a) / self.beta * flow.iter().sum::<f64>(),
            // Compression is not failure, so this is not shown as yielding.
            flag: PlasticFlag::Elastic,
        }
    }

    fn returned(&self, s: V3, e: f64, pc: &mut f64, flow: &V3) -> Result<Returned> {
        // Clay that creeps has no cap.
        let count = if self.mu.is_some() { STRENGTHS } else { CAP + 1 };
        return_to_surfaces(
            s,
            e,
            self.nu,
            pc,
            count,
            |id, s, pc| self.surface(id, s, *pc, flow),
            |pc, id, strain, _| {
                if id == CAP {
                    let volume: f64 = strain.iter().sum();
                    *pc = (*pc + self.a) * (volume / self.beta).exp() - self.a;
                }
            },
        )
    }

    /// Creep for `days` under the trial stress `s`: relaxes the stress, hardens the clay, and
    /// returns the strain. The rate is that at the end of the step.
    fn creep(&self, s: &mut V3, pc: &mut f64, e: f64, mu: f64, days: f64) -> V3 {
        let trial = *s;
        let p_tr = mean(&trial);
        let dev_tr = trial.map(|v| v - p_tr);
        let k_bulk = e / (3.0 * (1.0 - 2.0 * self.nu));
        let g_shear = e / (2.0 * (1.0 + self.nu));
        let mut out = [0.0; 3];
        for _ in 0..5 {
            let p_cur = mean(s);
            let base = (p_cur + self.a).max(LEAST);
            let normal = self.cap_normal(s);
            let volume: f64 = normal.iter().sum();
            if volume <= 1e-3 {
                break; // At the critical state clay only shears.
            }
            let c_dev = 6.0 * g_shear / (self.m2 * base * volume);
            let at = |x: f64| {
                let p_x = p_tr - k_bulk * x;
                let scale = 1.0 / (1.0 + x * c_dev);
                dev_tr.map(|d| p_x + d * scale)
            };
            let crept = |x: f64| {
                let load = (self.equivalent(&at(x)) + self.a) / (*pc + self.a);
                let log = load.max(1e-300).ln() - x / self.beta;
                days * mu / AGE * (self.beta / mu * log).min(300.0).exp()
            };
            // The rate falls monotonically as the volumetric creep strain grows.
            let most = (p_tr + self.a).max(0.0) / k_bulk;
            let (mut lo, mut hi) = (0.0, most);
            for _ in 0..60 {
                let x = 0.5 * (lo + hi);
                if crept(x) > x {
                    lo = x;
                } else {
                    hi = x;
                }
            }
            let s_new = at(lo);
            let p_new = mean(&s_new);
            *s = s_new;
            for k in 0..3 {
                let dev_new = s_new[k] - p_new;
                out[k] = lo / 3.0 + (dev_tr[k] - dev_new) / (2.0 * g_shear);
            }
        }
        let volume: f64 = out.iter().sum();
        *pc = (*pc + self.a) * (volume / self.beta).exp() - self.a;
        out
    }

    fn update(
        &self,
        sig: &Stress4,
        deps: &Strain4,
        q: &[f64],
        days: f64,
    ) -> Result<MaterialOutput> {
        let size = deps.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        let least = if self.mu.is_some() && days > 0.0 { 4.0 } else { 1.0 };
        let parts = (size / (0.05 * self.kappa)).max(least);
        let mut sig = *sig;
        let (mut eps, mut pc) = (q[0], q[1]);
        let merge_flag = |prev: PlasticFlag, next: PlasticFlag| match (prev, next) {
            (_, PlasticFlag::Elastic) => prev,
            (PlasticFlag::Elastic, _) => next,
            (PlasticFlag::Apex, _) | (_, PlasticFlag::Apex) => PlasticFlag::Apex,
            (PlasticFlag::Tension, _) | (_, PlasticFlag::Tension) => PlasticFlag::Tension,
            (PlasticFlag::Shear, PlasticFlag::Shear) => PlasticFlag::Shear,
        };
        let mut flag = PlasticFlag::Elastic;
        for share in shares(parts) {
            let flow = self.cap_flow(&principal(&sig).0);
            let step = deps.map(|e| e * share);
            // Compression over `kappa*`, which is the change of the logarithm of the pressure.
            let x = -(step[0] + step[1] + step[2]) / self.kappa;
            let growth = if x.abs() > 1e-6 { x.exp_m1() / x } else { 1.0 + 0.5 * x };
            let e = self.stiffness(&sig) * growth;
            let more = mat4_vec(&isotropic_elastic_d(e, self.nu), &step);
            for k in 0..4 {
                sig[k] += more[k];
            }
            let (mut s, frame) = principal(&sig);
            if let Some(mu) = self.mu.filter(|_| days > 0.0) {
                let back = self.returned(s, e, &mut pc, &flow)?;
                s = back.s;
                eps += equivalent_plastic_strain_principal(&back.strain);
                flag = merge_flag(flag, back.flag);
                let crept = self.creep(&mut s, &mut pc, e, mu, days * share);
                eps += equivalent_plastic_strain_principal(&crept);
            }
            let back = self.returned(s, e, &mut pc, &flow)?;
            sig = from_principal(&back.s, &frame);
            eps += equivalent_plastic_strain_principal(&back.strain);
            flag = merge_flag(flag, back.flag);
        }
        Ok(MaterialOutput { sig, q: vec![eps, pc], dep: [[0.0; 4]; 4], flag })
    }

    /// Young's modulus in unloading.
    fn stiffness(&self, sig: &Stress4) -> f64 {
        let bulk = (mean(&principal(sig).0) + self.a).max(LEAST) / self.kappa;
        3.0 * bulk * (1.0 - 2.0 * self.nu)
    }
}

impl ConstitutiveModel for SoftSoil {
    fn n_internal(&self) -> usize {
        2
    }

    /// The clay was once loaded to `ocr` times its stress at `K0nc`.
    fn initial_internal(&self, sig: &Stress4) -> Vec<f64> {
        let (s, _) = principal(sig);
        let once = self.ocr * s[extremes(&s).0].max(0.0);
        let past = [once, self.k0_nc * once, self.k0_nc * once];
        vec![0.0, self.equivalent(&s).max(self.equivalent(&past)).max(LEAST)]
    }

    fn elastic_tangent(&self, sig: &Stress4, _q: &[f64]) -> Tangent4 {
        isotropic_elastic_d(self.stiffness(sig), self.nu)
    }

    fn bulk_modulus(&self, sig: &Stress4, _q: &[f64]) -> f64 {
        self.stiffness(sig) / (3.0 * (1.0 - 2.0 * self.nu))
    }

    fn integrate(&self, sig: &Stress4, deps: &Strain4, q: &[f64]) -> Result<MaterialOutput> {
        self.integrate_over(sig, deps, q, 0.0)
    }

    fn integrate_over(
        &self,
        sig: &Stress4,
        deps: &Strain4,
        q: &[f64],
        days: f64,
    ) -> Result<MaterialOutput> {
        let mut out = self.update(sig, deps, q, days)?;
        if *deps == [0.0; 4] {
            // Without a direction yet. Pulling would find nothing that holds.
            out.dep = self.elastic_tangent(sig, q);
            return Ok(out);
        }
        let update = |d: &Strain4| Ok(self.update(sig, d, q, days)?.sig);
        out.dep = difference_tangent(deps, &out.sig, update)?;
        Ok(out)
    }

    fn strength_factor(&self, sig: &Stress4, _q: &[f64]) -> Option<f64> {
        Some(self.strength.factor(sig))
    }
}
