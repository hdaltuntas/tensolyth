//! Hardening Soil (Schanz, Vermeer and Bonnier 1999), stiffer at small strains if `SmallStrain` is
//! given.
//!
//! State `q = [eps_p, gamma_p, p_c]`, and with small strains also the deviatoric strain
//! `[exx, eyy, ezz, exy]` since the last turn of the loading.
//!
//! Three parts yield: hyperbolic shear hardening up to the Mohr-Coulomb strength, an elliptic cap
//! for compression, and a tension cutoff. The shape and the hardening of the cap follow from
//! `K0nc` and `Eoed`. The cap takes the von Mises stress instead of the skewed one of the original
//! paper, which is the same on the oedometer path.

use super::surfaces::{
    deviator, difference_tangent, extremes, from_principal, mean, principal, return_to_surfaces,
    shares, Strength, Surface, PAIRS, STRENGTHS, TENSION, V3,
};
use super::{
    equivalent_plastic_strain_principal, isotropic_elastic_d, mat4_vec, ConstitutiveModel,
    MaterialOutput,
};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};
use tensolyth_model::{ConstitutiveParams, SmallStrain};

/// The surface after those of `Strength`.
const CAP: usize = STRENGTHS;

pub struct HardeningSoil {
    e50: f64,
    eur: f64,
    nu: f64,
    m: f64,
    p_ref: f64,
    c: f64,
    sin_phi: f64,
    cos_phi: f64,
    sin_cv: f64,
    rf: f64,
    k0_nc: f64,
    ocr: f64,
    small: Option<SmallStrain>,
    /// Strength at failure, which a strength reduction lowers.
    strength: Strength,
    sin_psi: f64,
    /// Square of the slope of the cap.
    m2: f64,
    /// Stiffness of the cap at `p_ref`.
    cap_h: f64,
}

#[derive(Clone, Copy)]
struct Hardened {
    gamma: f64,
    pc: f64,
}

impl HardeningSoil {
    pub fn new(params: &ConstitutiveParams, reduction: f64) -> Result<Self> {
        let &ConstitutiveParams::HardeningSoil {
            e50,
            eoed,
            eur,
            nu_ur,
            m,
            p_ref,
            c,
            phi,
            psi,
            rf,
            k0_nc,
            ocr,
            sig_t,
            small_strain,
        } = params
        else {
            return Err(TensoLythError::Model("not a Hardening Soil".into()));
        };
        let (sin_phi, cos_phi) = phi.to_radians().sin_cos();
        let sin_psi = psi.to_radians().sin();
        let strength = Strength::new(c, phi, sig_t, reduction);
        let mut soil = Self {
            e50,
            eur,
            nu: nu_ur,
            m,
            p_ref,
            c,
            sin_phi,
            cos_phi,
            sin_cv: (sin_phi - sin_psi) / (1.0 - sin_phi * sin_psi),
            rf,
            k0_nc: k0_nc.unwrap_or(1.0 - sin_phi),
            ocr,
            small: small_strain,
            strength,
            sin_psi: sin_psi.min(strength.sin_phi),
            m2: 1.0,
            cap_h: 1.0,
        };
        soil.fit_cap(eoed)?;
        Ok(soil)
    }

    /// Find the cap that gives `K0nc` and `eoed` in first loading at `p_ref`.
    fn fit_cap(&mut self, eoed: f64) -> Result<()> {
        let k0 = self.k0_nc;
        let s = [self.p_ref, k0 * self.p_ref, k0 * self.p_ref];
        // Stress for a unit of vertical strain, and the elastic part of the strain.
        let rate = [eoed, k0 * eoed, k0 * eoed];
        let e = self.eur * self.ratio(s[2]);
        let elastic = [0, 1].map(|k| {
            let others = rate[0] + rate[1] + rate[2] - rate[k];
            (rate[k] - self.nu * others) / e
        });
        let q = s[0] - s[2];
        if q >= 0.99 * self.rf * self.asymptote(s[2]) {
            return Err(TensoLythError::Model(
                "Hardening Soil: the ground fails at this K0nc; raise it".into(),
            ));
        }
        let t = 1e-5;
        let more = self.shear_strain(q * (1.0 + t), s[2] * (1.0 + t)).0;
        let slip = ((more - self.shear_strain(q, s[2]).0) / (t * self.p_ref) * eoed).max(0.0);
        let sin_psi = self.mobilized_dilation(&s);
        let left = [
            1.0 - elastic[0] - 0.5 * (1.0 - sin_psi) * slip,
            -elastic[1] + 0.25 * (1.0 + sin_psi) * slip,
        ];
        let p = mean(&s);
        let (volume, shear) = (left[0] + 2.0 * left[1], left[0] - left[1]);
        if !(volume > 0.0 && shear > 0.0) {
            return Err(TensoLythError::Model(format!(
                "Hardening Soil: no cap gives K0nc = {k0:.2} with these stiffnesses; {}",
                if volume > 0.0 { "raise E50 or lower Eoed" } else { "lower Eoed or raise Eur" }
            )));
        }
        self.m2 = 1.5 * q * volume / (p * shear);
        let pc = self.cap_pressure(&s);
        let a = self.attraction();
        self.cap_h = pc / self.p_ref * eoed / volume / ((pc + a) / (self.p_ref + a)).powf(self.m);
        Ok(())
    }

    fn attraction(&self) -> f64 {
        self.c * self.cos_phi / self.sin_phi
    }

    /// Stiffness at the minor stress `s3` over that at `p_ref`.
    fn ratio(&self, s3: f64) -> f64 {
        let at = |s: f64| self.c * self.cos_phi + s * self.sin_phi;
        (at(s3.max(0.01 * self.p_ref)) / at(self.p_ref)).powf(self.m)
    }

    fn asymptote(&self, s3: f64) -> f64 {
        let s3 = s3.max(0.01 * self.p_ref);
        2.0 * self.sin_phi * (s3 + self.attraction()) / (1.0 - self.sin_phi) / self.rf
    }

    /// Plastic shear strain on the hyperbola, and its slopes over `q` and `s3`. Beyond the strength
    /// it goes on along the tangent.
    fn shear_strain(&self, q: f64, s3: f64) -> (f64, f64, f64) {
        let (qa, r) = (self.asymptote(s3), self.ratio(s3));
        let u = q / qa;
        let bent = u.clamp(0.0, self.rf);
        let slope = 1.0 / ((1.0 - bent) * (1.0 - bent));
        let g = bent / (1.0 - bent) + slope * (u - bent);
        let (soft, stiff) = ((2.0 - self.rf) / self.e50, 2.0 / self.eur);
        let value = (soft * qa * g - stiff * q) / r;
        let over_q = (soft * slope - stiff) / r;
        if s3 <= 0.01 * self.p_ref {
            return (value, over_q, 0.0);
        }
        let over_qa = soft * (g - u * slope) / r;
        let dqa = qa / (s3 + self.attraction());
        let dr = self.m * self.sin_phi / (self.c * self.cos_phi + s3 * self.sin_phi);
        (value, over_q, over_qa * dqa - value * dr)
    }

    fn cap_pressure(&self, s: &V3) -> f64 {
        let (p, q) = (mean(s).max(0.0), deviator(s));
        (q * q / self.m2 + p * p).sqrt()
    }

    /// Rowe's dilation at the friction mobilized by `s`, without contraction.
    fn mobilized_dilation(&self, s: &V3) -> f64 {
        let (hi, lo) = extremes(s);
        let sum = s[hi] + s[lo] + 2.0 * self.attraction();
        let sin_m = if sum > 0.0 { (s[hi] - s[lo]) / sum } else { self.sin_phi };
        let sin_m = sin_m.min(self.sin_phi);
        ((sin_m - self.sin_cv) / (1.0 - sin_m * self.sin_cv)).clamp(0.0, self.sin_psi)
    }

    fn cap_normal(&self, s: &V3) -> V3 {
        let (p, r) = (mean(s), self.cap_pressure(s));
        if r <= 0.0 {
            return [1.0 / 3.0; 3];
        }
        s.map(|v| (1.5 * (v - p) / self.m2 + p.max(0.0) / 3.0) / r)
    }

    /// Dilation and flow of the cap are those at the start of the substep.
    fn surface(&self, id: usize, s: &V3, state: &Hardened, sin_psi: f64, flow: &V3) -> Surface {
        // Hardening is not failure, so it is not shown as yielding.
        let flag = PlasticFlag::Elastic;
        if id == CAP {
            let f = self.cap_pressure(s) - state.pc;
            let hardening = self.cap_stiffness(state.pc) * flow.iter().sum::<f64>();
            return Surface { f, normal: self.cap_normal(s), flow: *flow, hardening, flag };
        }
        let mut failure = self.strength.surface(id, s, sin_psi);
        if id >= TENSION {
            return failure;
        }
        // Shear hardening ends at the strength. Both flow alike, so they are one surface.
        let (hi, lo) = PAIRS[id];
        let share = failure.normal[hi];
        failure.f /= share;
        failure.normal = failure.normal.map(|v| v / share);
        let (value, over_q, over_s3) = self.shear_strain(s[hi] - s[lo], s[lo]);
        let f = (value - state.gamma) / over_q;
        if f <= failure.f {
            return failure;
        }
        let mut normal = [0.0; 3];
        normal[hi] = 1.0;
        normal[lo] = -1.0 + over_s3 / over_q;
        Surface { f, normal, flow: failure.flow, hardening: 1.0 / over_q, flag }
    }

    /// Growth of the cap pressure with its volume strain.
    fn cap_stiffness(&self, pc: f64) -> f64 {
        let a = self.attraction();
        self.cap_h * ((pc + a) / (self.p_ref + a)).powf(self.m)
    }

    /// Young's modulus for the strain `step` after `history`, which is empty without small strains.
    fn stiffness(&self, s3: f64, history: &mut [f64], step: &Strain4) -> f64 {
        let r = self.ratio(s3);
        let least = self.eur * r;
        let (Some(small), [xx, yy, zz, xy]) = (self.small, history) else { return least };
        let v = (step[0] + step[1] + step[2]) / 3.0;
        let d = [step[0] - v, step[1] - v, step[2] - v, 0.5 * step[3]];
        // The engineering shear strain in simple shear.
        let size = |e: [f64; 4]| {
            (2.0 * (e[0] * e[0] + e[1] * e[1] + e[2] * e[2] + 2.0 * e[3] * e[3])).sqrt()
        };
        // Turning back clears the history, and turning sideways by more than a right angle a part.
        let along = 2.0 * (*xx * d[0] + *yy * d[1] + *zz * d[2] + 2.0 * *xy * d[3]);
        let turn = along / (size([*xx, *yy, *zz, *xy]) * size(d)).max(1e-300);
        let kept = (1.0 + 2.0 * turn).clamp(0.0, 1.0);
        (*xx, *yy, *zz, *xy) = (*xx * kept, *yy * kept, *zz * kept, *xy * kept);
        let before = size([*xx, *yy, *zz, *xy]);
        (*xx, *yy, *zz, *xy) = (*xx + d[0], *yy + d[1], *zz + d[2], *xy + d[3]);
        let after = size([*xx, *yy, *zz, *xy]);
        // Mean slope of `tau = G0 gamma / (1 + 0.385 gamma / gamma_07)` over the step.
        let part = |g: f64| 1.0 + 0.385 * g / small.gamma_07;
        let g = small.g0 / (part(before) * part(after)) * r;
        (2.0 * (1.0 + self.nu) * g).max(least)
    }

    fn update(&self, sig: &Stress4, deps: &Strain4, q: &[f64]) -> Result<MaterialOutput> {
        let parts = self.parts(sig, deps, q);
        let mut sig = *sig;
        let mut out = q.to_vec();
        let mut flag = PlasticFlag::Elastic;
        let mut state = Hardened { gamma: q[1], pc: q[2] };
        for share in shares(parts) {
            let step = deps.map(|e| e * share);
            let (s, _) = principal(&sig);
            let (sin_psi, flow) = (self.mobilized_dilation(&s), self.cap_normal(&s));
            let e = self.stiffness(s[extremes(&s).1], &mut out[3..], &step);
            let more = mat4_vec(&isotropic_elastic_d(e, self.nu), &step);
            for k in 0..4 {
                sig[k] += more[k];
            }
            let (s, frame) = principal(&sig);
            let before = state;
            let returned = |state: &mut Hardened, flow: Option<&V3>| {
                return_to_surfaces(
                    s,
                    e,
                    self.nu,
                    state,
                    CAP + 1,
                    |id, s, state| match flow {
                        Some(flow) => self.surface(id, s, state, sin_psi, flow),
                        None => self.surface(id, s, state, sin_psi, &self.cap_normal(s)),
                    },
                    |state, id, strain, step| match id {
                        CAP => {
                            state.pc += self.cap_stiffness(state.pc) * strain.iter().sum::<f64>()
                        }
                        TENSION..STRENGTHS => {}
                        _ => state.gamma += step,
                    },
                )
            };
            // Where the ground tears, the cap and the tension cutoff can push the stress to and fro
            // with the flow of the start. That of the present stress leads to where they meet.
            let back = returned(&mut state, Some(&flow)).or_else(|_| {
                state = before;
                returned(&mut state, None)
            })?;
            sig = from_principal(&back.s, &frame);
            out[0] += equivalent_plastic_strain_principal(&back.strain);
            flag = match (flag, back.flag) {
                (_, PlasticFlag::Elastic) => flag,
                (PlasticFlag::Elastic, _) => back.flag,
                (PlasticFlag::Apex, _) | (_, PlasticFlag::Apex) => PlasticFlag::Apex,
                (PlasticFlag::Tension, _) | (_, PlasticFlag::Tension) => PlasticFlag::Tension,
                (PlasticFlag::Shear, PlasticFlag::Shear) => PlasticFlag::Shear,
            };
        }
        (out[1], out[2]) = (state.gamma, state.pc);
        Ok(MaterialOutput { sig, q: out, dep: [[0.0; 4]; 4], flag })
    }

    /// How many substeps are needed so that the elastic stress changes little in each.
    fn parts(&self, sig: &Stress4, deps: &Strain4, q: &[f64]) -> f64 {
        let (s, _) = principal(sig);
        let s3 = s[extremes(&s).1];
        let e = self.stiffness(s3, &mut q[3..].to_vec(), &deps.map(|e| e / 10.0));
        let more = mat4_vec(&isotropic_elastic_d(e, self.nu), deps);
        let size = more.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        let base = mean(&s).max(0.0) + self.attraction() + 0.05 * self.p_ref;
        size / (0.05 * base)
    }
}

impl ConstitutiveModel for HardeningSoil {
    fn n_internal(&self) -> usize {
        if self.small.is_some() {
            7
        } else {
            3
        }
    }

    /// The ground was once loaded to `ocr` times its stress at `K0nc`.
    fn initial_internal(&self, sig: &Stress4) -> Vec<f64> {
        let (s, _) = principal(sig);
        let (hi, lo) = extremes(&s);
        let once = self.ocr * s[hi].max(0.0);
        let past = [once, self.k0_nc * once, self.k0_nc * once];
        let strain = |s1: f64, s3: f64| self.shear_strain((s1 - s3).max(0.0), s3).0;
        let gamma = strain(s[hi], s[lo]).max(strain(past[0], past[2]));
        let pc = self.cap_pressure(&s).max(self.cap_pressure(&past)).max(0.01 * self.p_ref);
        let mut q = vec![0.0, gamma, pc];
        q.resize(self.n_internal(), 0.0);
        q
    }

    fn elastic_tangent(&self, sig: &Stress4, _q: &[f64]) -> Tangent4 {
        let (s, _) = principal(sig);
        isotropic_elastic_d(self.eur * self.ratio(s[extremes(&s).1]), self.nu)
    }

    fn bulk_modulus(&self, sig: &Stress4, _q: &[f64]) -> f64 {
        let (s, _) = principal(sig);
        self.eur * self.ratio(s[extremes(&s).1]) / (3.0 * (1.0 - 2.0 * self.nu))
    }

    fn integrate(&self, sig: &Stress4, deps: &Strain4, q: &[f64]) -> Result<MaterialOutput> {
        let mut out = self.update(sig, deps, q)?;
        if *deps == [0.0; 4] {
            // Without a direction yet. Pulling would find nothing that holds.
            let (s, _) = principal(sig);
            let e = self.stiffness(s[extremes(&s).1], &mut q[3..].to_vec(), deps);
            out.dep = isotropic_elastic_d(e, self.nu);
            return Ok(out);
        }
        let update = |d: &Strain4| Ok(self.update(sig, d, q)?.sig);
        out.dep = difference_tangent(deps, &out.sig, update)?;
        Ok(out)
    }

    fn strength_factor(&self, sig: &Stress4, _q: &[f64]) -> Option<f64> {
        Some(self.strength.factor(sig))
    }
}
