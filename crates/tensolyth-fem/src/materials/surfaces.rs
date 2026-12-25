//! Return to several yield surfaces at once in principal space, for laws whose stiffness is
//! constant within a substep.
//!
//! The surfaces are satisfied in turn by cutting planes (Ortiz and Simo 1986), the worst one first.
//! A surface that others leave behind gives back what it did too much, so that corners come out as
//! if all were solved together (Hildreth 1957).

use super::{isotropic_principal_d, spectral_decompose};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};

pub(crate) type V3 = [f64; 3];

/// A yield surface at the current principal stresses (compression positive).
pub(crate) struct Surface {
    /// How far the stress is outside [kPa].
    pub f: f64,
    pub normal: V3,
    pub flow: V3,
    /// Growth of the strength with the multiplier.
    pub hardening: f64,
    pub flag: PlasticFlag,
}

/// Pairs of the larger and the smaller compression. `principal` puts the largest last.
pub(crate) const PAIRS: [(usize, usize); 3] = [(2, 0), (2, 1), (1, 0)];

/// Mohr-Coulomb strength with a tension cutoff, in compression-positive principal stresses.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Strength {
    pub c: f64,
    pub sin_phi: f64,
    pub cos_phi: f64,
    pub sig_t: f64,
}

/// Surfaces of `Strength`: a shear plane for each of `PAIRS`, then a cutoff for each direction.
pub(crate) const TENSION: usize = 3;
pub(crate) const STRENGTHS: usize = 6;

impl Strength {
    /// `c`, `phi` [deg], and `sig_t` divided by `reduction`.
    pub fn new(c: f64, phi: f64, sig_t: f64, reduction: f64) -> Self {
        let phi = (phi.to_radians().tan() / reduction).atan();
        let c = c / reduction;
        Self {
            c,
            sin_phi: phi.sin(),
            cos_phi: phi.cos(),
            sig_t: (sig_t / reduction).min(c / phi.tan()),
        }
    }

    /// Surface `id` below `STRENGTHS`, with the dilation `sin_psi`.
    pub fn surface(&self, id: usize, s: &V3, sin_psi: f64) -> Surface {
        if id >= TENSION {
            let k = id - TENSION;
            let mut normal = [0.0; 3];
            normal[k] = -1.0;
            let f = -s[k] - self.sig_t;
            return Surface { f, normal, flow: normal, hardening: 0.0, flag: PlasticFlag::Tension };
        }
        let (hi, lo) = PAIRS[id];
        let mut normal = [0.0; 3];
        normal[hi] = 1.0 - self.sin_phi;
        normal[lo] = -1.0 - self.sin_phi;
        Surface {
            f: s[hi] - s[lo] - (s[hi] + s[lo]) * self.sin_phi - 2.0 * self.c * self.cos_phi,
            normal,
            flow: shear_flow(hi, lo, sin_psi),
            hardening: 0.0,
            flag: PlasticFlag::Shear,
        }
    }

    pub fn factor(&self, sig: &Stress4) -> f64 {
        let (p, d1, d3) = super::mean_and_deviators(sig);
        let tol = 1e-7 * (p.abs() + d1 - d3).max(self.c).max(1.0);
        let capacity = 2.0 * (self.c * self.cos_phi - p * self.sin_phi);
        let shear = super::strength_ratio(capacity, (d1 - d3) + (d1 + d3) * self.sin_phi, tol);
        shear.min(super::strength_ratio(self.sig_t - p, d1, tol))
    }
}

/// Indices of the largest and the smallest value.
pub(crate) fn extremes(s: &V3) -> (usize, usize) {
    let (mut hi, mut lo) = (0, 2);
    for k in 0..3 {
        if s[k] > s[hi] {
            hi = k;
        }
        if s[k] < s[lo] {
            lo = k;
        }
    }
    (hi, lo)
}

/// Plastic strain for a unit of `gamma_p = 2 eps_1 - eps_v` between two principal directions.
pub(crate) fn shear_flow(hi: usize, lo: usize, sin_psi: f64) -> V3 {
    let mut out = [0.0; 3];
    out[hi] += 0.5 * (1.0 - sin_psi);
    out[lo] -= 0.5 * (1.0 + sin_psi);
    out
}

pub(crate) fn mean(s: &V3) -> f64 {
    (s[0] + s[1] + s[2]) / 3.0
}

/// Von Mises stress.
pub(crate) fn deviator(s: &V3) -> f64 {
    let d = |a: usize, b: usize| (s[a] - s[b]) * (s[a] - s[b]);
    (0.5 * (d(0, 1) + d(1, 2) + d(0, 2))).sqrt()
}

/// How principal stresses lie in the plane, from `spectral_decompose`.
pub(crate) struct Frame {
    perm: [usize; 3],
    c: f64,
    s: f64,
}

/// Principal stresses, compression positive, and how to turn them back.
pub(crate) fn principal(sig: &Stress4) -> (V3, Frame) {
    let (values, perm, c, s) = spectral_decompose(sig);
    (values.map(|v| -v), Frame { perm, c, s })
}

/// Stress from compression-positive principal stresses.
pub(crate) fn from_principal(s: &V3, frame: &Frame) -> Stress4 {
    let mut raw = [0.0; 3];
    for k in 0..3 {
        raw[frame.perm[k]] = -s[k];
    }
    let (c, sn) = (frame.c, frame.s);
    [
        c * c * raw[0] + sn * sn * raw[1],
        sn * sn * raw[0] + c * c * raw[1],
        raw[2],
        c * sn * (raw[0] - raw[1]),
    ]
}

/// What a return did.
pub(crate) struct Returned {
    pub s: V3,
    /// Plastic strain, compression positive.
    pub strain: V3,
    pub flag: PlasticFlag,
}

/// Bring `s` back inside the surfaces `0..count`. `harden` moves surface `id` by a multiplier along
/// its flow, back if that is negative.
pub(crate) fn return_to_surfaces<S>(
    mut s: V3,
    e: f64,
    nu: f64,
    state: &mut S,
    count: usize,
    surface: impl Fn(usize, &V3, &S) -> Surface,
    harden: impl Fn(&mut S, usize, &V3, f64),
) -> Result<Returned> {
    let d = isotropic_principal_d(e, nu);
    let dot = |a: &V3, b: &V3| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let size = s.iter().fold(1.0, |m: f64, v| m.max(v.abs()));
    let mut out = Returned { s, strain: [0.0; 3], flag: PlasticFlag::Elastic };
    let mut moved = [0.0; 10];
    for round in 0..2000 {
        // Surfaces that nearly face each other converge slowly.
        let tol = if round < 200 { 1e-10 } else { 1e-7 } * size;
        let mut worst: Option<(usize, f64, f64, V3, V3)> = None;
        for id in 0..count {
            let mut now = surface(id, &s, state);
            if now.f <= tol && moved[id] <= 0.0 {
                continue;
            }
            let mut back = d.map(|row| dot(&row, &now.flow));
            let toward = d.map(|row| dot(&row, &now.normal));
            if dot(&now.normal, &back) < 0.02 * dot(&now.normal, &toward) {
                // The flow of a curved surface, taken elsewhere on it, leads away from here.
                (now.flow, back) = (now.normal, toward);
            }
            let stiffness = dot(&now.normal, &back) + now.hardening;
            if stiffness <= 0.0 || !now.f.is_finite() {
                return Err(TensoLythError::MaterialIntegration(format!(
                    "no return for the principal stresses {s:?}"
                )));
            }
            let miss = now.f.max(-moved[id] * stiffness);
            if miss.abs() > tol && worst.as_ref().is_none_or(|w| miss.abs() > w.1.abs()) {
                let step = miss / stiffness;
                worst = Some((id, miss, step, now.flow.map(|v| v * step), back.map(|v| v * step)));
            }
        }
        let Some((id, _, step, strain, relief)) = worst else {
            for id in (0..count).filter(|&id| moved[id] > 0.0) {
                let flag = surface(id, &s, state).flag;
                if flag != PlasticFlag::Elastic && out.flag != PlasticFlag::Tension {
                    out.flag = flag;
                }
            }
            out.s = s;
            return Ok(out);
        };
        moved[id] += step;
        for k in 0..3 {
            s[k] -= relief[k];
            out.strain[k] += strain[k];
        }
        harden(state, id, &strain, step);
    }
    Err(TensoLythError::MaterialIntegration(format!("no return for the principal stresses {s:?}")))
}

/// Shares of a step that needs `parts` substeps, which need not be a whole number. All are equal but
/// the last, so that the result has no jump where one more substep starts.
pub(crate) fn shares(parts: f64) -> impl Iterator<Item = f64> {
    let parts = parts.clamp(1.0, 200.0);
    let whole = parts.ceil() as usize;
    (1..=whole).map(move |i| if i < whole { 1.0 / parts } else { 1.0 - (whole - 1) as f64 / parts })
}

/// Derivative of a stress update by differences, which is exact enough for a Newton iteration.
pub(crate) fn difference_tangent(
    deps: &Strain4,
    sig: &Stress4,
    update: impl Fn(&Strain4) -> Result<Stress4>,
) -> Result<Tangent4> {
    let size = deps.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
    let h = 1e-8_f64.max(1e-5 * size);
    let mut out = [[0.0; 4]; 4];
    for j in 0..4 {
        // Go on in the direction of the step, where the ground yields if it does.
        let h = if deps[j] < 0.0 { -h } else { h };
        let mut more = *deps;
        more[j] += h;
        let moved = update(&more)?;
        for i in 0..4 {
            out[i][j] = (moved[i] - sig[i]) / h;
        }
    }
    Ok(out)
}
