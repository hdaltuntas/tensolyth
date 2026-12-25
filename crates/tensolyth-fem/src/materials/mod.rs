//! Constitutive models (L3): Elastic, Mohr-Coulomb, Drucker-Prager, Von Mises,
//! Generalized Hoek-Brown (2002), Modified Cam-Clay (Borja-Lee), Hardening Soil, Soft Soil (Creep),
//! residual strengths, layered rock, joint sets, and adaptive substepping.

pub mod drucker_prager;
pub mod elastic;
pub mod hardening_soil;
pub mod hoek_brown;
pub mod jointed;
pub mod mcc;
pub mod mohr_coulomb;
pub mod soft_soil;
pub mod softening;
pub mod substep;
mod surfaces;

pub use drucker_prager::DruckerPrager;
pub use elastic::{LayeredElastic, LinearElastic};
pub use hardening_soil::HardeningSoil;
pub use hoek_brown::HoekBrown;
pub use jointed::JointedRock;
pub use mcc::ModifiedCamClay;
pub use mohr_coulomb::MohrCoulomb;
pub use soft_soil::SoftSoil;
pub use softening::Softening;

use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4};
use tensolyth_model::{ConstitutiveParams, MaterialSpec};

/// Output of a constitutive stress update at a single Gauss point.
#[derive(Debug, Clone)]
pub struct MaterialOutput {
    pub sig: Stress4,
    pub q: Vec<f64>,
    pub dep: Tangent4,
    pub flag: PlasticFlag,
}

/// Trait implemented by all 2D plane-strain / axisymmetric constitutive models.
///
/// Convention:
/// - Tension positive, stress `[sxx, syy, szz, txy]`.
/// - Engineering shear strain `[exx, eyy, ezz, gxy]`.
/// - `q[0]` is ALWAYS equivalent plastic strain `sqrt(2/3 * e_p : e_p)`.
pub trait ConstitutiveModel: Send + Sync {
    fn n_internal(&self) -> usize;
    fn elastic_tangent(&self, sig: &Stress4, q: &[f64]) -> Tangent4;
    fn bulk_modulus(&self, sig: &Stress4, q: &[f64]) -> f64;
    fn initial_internal(&self, sig: &Stress4) -> Vec<f64> {
        let _ = sig;
        vec![0.0; self.n_internal()]
    }
    fn integrate(&self, sig_old: &Stress4, deps: &Strain4, q_old: &[f64])
        -> Result<MaterialOutput>;

    /// Like `integrate`, for a step that takes `days`. It only matters for ground that creeps.
    fn integrate_over(
        &self,
        sig_old: &Stress4,
        deps: &Strain4,
        q_old: &[f64],
        days: f64,
    ) -> Result<MaterialOutput> {
        let _ = days;
        self.integrate(sig_old, deps, q_old)
    }

    /// How many times larger the deviatoric stress could be at the same mean stress before the
    /// ground yields: 1 on the yield surface, at most `MAX_STRENGTH_FACTOR`. `None` without a
    /// strength.
    fn strength_factor(&self, sig: &Stress4, q: &[f64]) -> Option<f64> {
        let _ = (sig, q);
        None
    }
}

/// Strength factors stop here, as they have no limit where the ground carries no shear.
pub const MAX_STRENGTH_FACTOR: f64 = 10.0;

/// Capacity over demand, where demands below `tol` are rounding errors.
fn strength_ratio(capacity: f64, demand: f64, tol: f64) -> f64 {
    if demand > tol {
        (capacity / demand).clamp(0.0, MAX_STRENGTH_FACTOR)
    } else if capacity > tol {
        MAX_STRENGTH_FACTOR
    } else {
        1.0 // At the apex, where the yield surface has shrunk to a point.
    }
}

/// Mean stress and the largest and smallest principal deviators.
fn mean_and_deviators(sig: &Stress4) -> (f64, f64, f64) {
    let (s, ..) = spectral_decompose(sig);
    let p = (s[0] + s[1] + s[2]) / 3.0;
    (p, s[0] - p, s[2] - p)
}

/// Build a boxed constitutive model from a `MaterialSpec`.
pub fn build_material(spec: &MaterialSpec, apex_stiffness_ratio: f64) -> Result<Box<dyn ConstitutiveModel>> {
    spec.validate()?;
    let intact = match spec.residual {
        Some(residual) => Box::new(Softening::new(&spec.params, residual, apex_stiffness_ratio)?),
        None => build_intact(spec, apex_stiffness_ratio)?,
    };
    Ok(match &spec.joint_sets[..] {
        [] => intact,
        sets => Box::new(JointedRock::new(intact, sets)),
    })
}

/// The law without residual strength and joints.
fn build_intact(spec: &MaterialSpec, apex_stiffness_ratio: f64) -> Result<Box<dyn ConstitutiveModel>> {
    match spec.params {
        ConstitutiveParams::TransverselyIsotropic { e, e_n, nu, nu_n, g_n, angle } => {
            Ok(Box::new(LayeredElastic::new(e, e_n, nu, nu_n, g_n, angle)?))
        }
        ConstitutiveParams::HardeningSoil { .. } => {
            Ok(Box::new(HardeningSoil::new(&spec.params, spec.reduction)?))
        }
        ConstitutiveParams::SoftSoil { .. } => {
            Ok(Box::new(SoftSoil::new(&spec.params, spec.reduction)?))
        }
        ConstitutiveParams::Elastic { e, nu } => Ok(Box::new(LinearElastic::new(e, nu)?)),
        ConstitutiveParams::MohrCoulomb {
            e,
            nu,
            c,
            phi,
            psi,
            sig_t,
            rankine_at_apex,
        } => Ok(Box::new(MohrCoulomb::new(
            e,
            nu,
            c,
            phi,
            psi,
            sig_t,
            rankine_at_apex,
            apex_stiffness_ratio,
        )?)),
        ConstitutiveParams::DruckerPrager {
            e,
            nu,
            c,
            phi,
            psi,
            match_mode,
            h,
        } => Ok(Box::new(DruckerPrager::from_mc(
            e, nu, c, phi, psi, match_mode, h,
        )?)),
        ConstitutiveParams::VonMises { e, nu, sy, h } => {
            Ok(Box::new(DruckerPrager::von_mises(e, nu, sy, h)?))
        }
        ConstitutiveParams::HoekBrown {
            e,
            nu,
            sigci,
            gsi,
            mi,
            d,
            psi,
        } => Ok(Box::new(HoekBrown::with_apex_ratio(
            e,
            nu,
            sigci,
            gsi,
            mi,
            d,
            psi,
            apex_stiffness_ratio,
        )?)),
        ConstitutiveParams::ModifiedCamClay {
            nu,
            m,
            lam,
            kappa,
            e0,
            ocr,
            p_min,
            p_ref,
        } => Ok(Box::new(ModifiedCamClay::with_apex_ratio(
            nu,
            m,
            lam,
            kappa,
            e0,
            ocr,
            p_min,
            p_ref,
            apex_stiffness_ratio.max(1e-4),
        )?)),
    }
}

/// Isotropic 4x4 elastic stiffness matrix for `[sxx, syy, szz, txy]` and `[exx, eyy, ezz, gxy]`.
pub fn isotropic_elastic_d(e: f64, nu: f64) -> Tangent4 {
    let g = e / (2.0 * (1.0 + nu));
    let lam = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let c11 = lam + 2.0 * g;
    [
        [c11, lam, lam, 0.0],
        [lam, c11, lam, 0.0],
        [lam, lam, c11, 0.0],
        [0.0, 0.0, 0.0, g],
    ]
}

/// Isotropic 3x3 principal-space elastic stiffness matrix `D_p`.
pub fn isotropic_principal_d(e: f64, nu: f64) -> [[f64; 3]; 3] {
    let g = e / (2.0 * (1.0 + nu));
    let lam = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let c11 = lam + 2.0 * g;
    [
        [c11, lam, lam],
        [lam, c11, lam],
        [lam, lam, c11],
    ]
}

/// Multiply 4x4 matrix by 4-vector.
#[inline]
pub fn mat4_vec(m: &Tangent4, v: &[f64; 4]) -> [f64; 4] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2] + m[0][3] * v[3],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2] + m[1][3] * v[3],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2] + m[2][3] * v[3],
        m[3][0] * v[0] + m[3][1] * v[1] + m[3][2] * v[2] + m[3][3] * v[3],
    ]
}

/// Equivalent plastic strain increment `sqrt(2/3 * e_p : e_p)` from plastic strain tensor
/// in engineering Voigt form `[ep_xx, ep_yy, ep_zz, gp_xy]`.
#[inline]
pub fn equivalent_plastic_strain_inc(dep_p: &[f64; 4]) -> f64 {
    let mean = (dep_p[0] + dep_p[1] + dep_p[2]) / 3.0;
    let e0 = dep_p[0] - mean;
    let e1 = dep_p[1] - mean;
    let e2 = dep_p[2] - mean;
    let exy = 0.5 * dep_p[3];
    ((2.0 / 3.0) * (e0 * e0 + e1 * e1 + e2 * e2 + 2.0 * exy * exy)).sqrt()
}

/// Equivalent plastic strain increment from principal plastic strain increments `[ep1, ep2, ep3]`.
#[inline]
pub fn equivalent_plastic_strain_principal(ep: &[f64; 3]) -> f64 {
    let mean = (ep[0] + ep[1] + ep[2]) / 3.0;
    let e0 = ep[0] - mean;
    let e1 = ep[1] - mean;
    let e2 = ep[2] - mean;
    ((2.0 / 3.0) * (e0 * e0 + e1 * e1 + e2 * e2)).sqrt()
}

/// Spectral decomposition of 2D plane-strain/axisymmetric stress `[sxx, syy, szz, txy]`.
///
/// Returns `(s_sorted, perm, cos_t, sin_t)` where:
/// - `s_sorted` has `s1 >= s2 >= s3` (tension positive)
/// - `perm[k]` is the index in `[sa, sb, szz]` corresponding to `s_sorted[k]`
/// - `(cos_t, sin_t)` is the in-plane eigenvector rotation for `sa >= sb`.
pub fn spectral_decompose(sig: &Stress4) -> ([f64; 3], [usize; 3], f64, f64) {
    let sxx = sig[0];
    let syy = sig[1];
    let szz = sig[2];
    let txy = sig[3];

    let mid = 0.5 * (sxx + syy);
    let diff = 0.5 * (sxx - syy);
    let rad = diff.hypot(txy);
    let sa = mid + rad;
    let sb = mid - rad;

    let (c, s) = if rad > 1e-30 {
        let theta = 0.5 * txy.atan2(diff);
        (theta.cos(), theta.sin())
    } else {
        (1.0, 0.0)
    };

    let raw = [sa, sb, szz];
    let mut perm = [0usize, 1, 2];
    // Sort descending: s_sorted[0] >= s_sorted[1] >= s_sorted[2].
    if raw[perm[0]] < raw[perm[1]] {
        perm.swap(0, 1);
    }
    if raw[perm[1]] < raw[perm[2]] {
        perm.swap(1, 2);
    }
    if raw[perm[0]] < raw[perm[1]] {
        perm.swap(0, 1);
    }
    let sorted = [raw[perm[0]], raw[perm[1]], raw[perm[2]]];
    (sorted, perm, c, s)
}

/// Reconstruct `[sxx, syy, szz, txy]` and consistent 4x4 tangent `D_ep` from principal-space
/// stress `s_sorted` and 3x3 principal tangent `cp_sorted` (including exact spin term).
pub fn reconstruct_from_principal(
    s_tr_sorted: &[f64; 3],
    s_sorted: &[f64; 3],
    cp_sorted: &[[f64; 3]; 3],
    perm: &[usize; 3],
    c: f64,
    s: f64,
    g_elastic: f64,
) -> (Stress4, Tangent4) {
    // Unsort back to [sa, sb, szz] order.
    let mut inv = [0usize; 3];
    for k in 0..3 {
        inv[perm[k]] = k;
    }
    let qa = s_sorted[inv[0]];
    let qb = s_sorted[inv[1]];
    let qz = s_sorted[inv[2]];

    let pa = s_tr_sorted[inv[0]];
    let pb = s_tr_sorted[inv[1]];

    let c2 = c * c;
    let s2 = s * s;
    let cs = c * s;

    let sig = [
        c2 * qa + s2 * qb,
        s2 * qa + c2 * qb,
        qz,
        cs * (qa - qb),
    ];

    // Unsort 3x3 tangent into [sa, sb, szz] order.
    let mut cp = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            cp[i][j] = cp_sorted[inv[i]][inv[j]];
        }
    }

    // Transformation matrix T (4x3) mapping principal [sa, sb, szz] -> Voigt [sxx, syy, szz, txy]:
    // T = [[c^2, s^2, 0], [s^2, c^2, 0], [0, 0, 1], [cs, -cs, 0]]
    // Note: T^T maps engineering strain [exx, eyy, ezz, gxy] -> principal strain [ea, eb, ezz].
    let t = [
        [c2, s2, 0.0],
        [s2, c2, 0.0],
        [0.0, 0.0, 1.0],
        [cs, -cs, 0.0],
    ];

    // D_ep = T * Cp * T^T + G_spin * (v * v^T)
    // where v = [-2cs, 2cs, 0, c^2 - s^2]^T / sqrt(2) -> outer product gives shear spin term.
    let mut dep = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            let mut sum = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    sum += t[i][a] * cp[a][b] * t[j][b];
                }
            }
            dep[i][j] = sum;
        }
    }

    // Spin modulus G_spin = G * (qa - qb) / (pa - pb) if |pa - pb| > eps, else 0.5*(cp[0][0]+cp[1][1]-cp[0][1]-cp[1][0])/2.
    let dp_ab = pa - pb;
    let g_spin = if dp_ab.abs() > 1e-12 * (pa.abs() + pb.abs() + 1.0) {
        g_elastic * (qa - qb) / dp_ab
    } else {
        0.25 * (cp[0][0] + cp[1][1] - cp[0][1] - cp[1][0])
    };
    let w = [-2.0 * cs, 2.0 * cs, 0.0, c2 - s2];
    // For engineering shear strain: d(tau_ab)/d(gamma_ab) = G_spin,
    // and in global coords: delta_sig = G_spin * 0.5 * w * (w^T * delta_eps) for the in-plane shear mode.
    // Wait: let's verify at theta=0 (c=1, s=0): w = [0, 0, 0, 1].
    // Then dep[3][3] += g_spin * 1 * 1 = g_spin!
    // At theta=45 deg (c=s=1/sqrt(2)): w = [-1, 1, 0, 0].
    // For pure shear exx=-e, eyy=e, gxy=0: d_sxx = -2*G*e, d_syy = 2*G*e.
    // With T*Cp*T^T + g_spin * (0.5 * w_bar * w_bar^T)? Wait:
    // Let's check theta=45 deg on linear elastic (cp = Dp):
    // T = [[0.5, 0.5, 0], [0.5, 0.5, 0], [0, 0, 1], [0.5, -0.5, 0]]
    // (T*Dp*T^T)[0][0] = 0.25*(c11 + 2*lam + c11) = lam + G.
    // True D[0][0] = lam + 2*G, so missing part is +G!
    // w[0] = -2*(0.5) = -1, so w[0]*w[0] = 1 -> adding g_spin * w[i] * w[j] gives +G on [0][0], -G on [0][1], +G on [1][1]!
    // Check theta=0: w = [0, 0, 0, 1] -> adds +G on [3][3], 0 elsewhere!
    // Exact!
    for i in 0..4 {
        for j in 0..4 {
            dep[i][j] += g_spin * w[i] * w[j];
        }
    }

    (sig, dep)
}

/// Solve a small dense linear system `A x = b` of size `n <= 3` with partial pivoting.
pub fn solve_small<const N: usize>(mut a: [[f64; N]; N], mut b: [f64; N]) -> Option<[f64; N]> {
    for k in 0..N {
        let mut piv = k;
        let mut best = a[k][k].abs();
        for i in (k + 1)..N {
            let v = a[i][k].abs();
            if v > best {
                best = v;
                piv = i;
            }
        }
        if !best.is_finite() || best < 1e-30 {
            return None;
        }
        if piv != k {
            a.swap(k, piv);
            b.swap(k, piv);
        }
        let diag = a[k][k];
        for i in (k + 1)..N {
            let f = a[i][k] / diag;
            for j in (k + 1)..N {
                a[i][j] -= f * a[k][j];
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = [0.0; N];
    for k in (0..N).rev() {
        let mut sum = b[k];
        for j in (k + 1)..N {
            sum -= a[k][j] * x[j];
        }
        x[k] = sum / a[k][k];
        if !x[k].is_finite() {
            return None;
        }
    }
    Some(x)
}

/// Compute 3x3 principal-space consistent tangent `Cp = Dp - Dp * B * (A^T Dp B)^{-1} * A^T * Dp`
/// for `M` active yield surfaces with normals `a_vecs` (`df/ds`) and flow vectors `b_vecs` (`dg/ds`).
pub fn principal_tangent_from_active(
    dp: &[[f64; 3]; 3],
    a_vecs: &[[f64; 3]],
    b_vecs: &[[f64; 3]],
) -> Option<[[f64; 3]; 3]> {
    let m = a_vecs.len();
    if m == 0 {
        return Some(*dp);
    }
    let mul_dp = |v: [f64; 3]| -> [f64; 3] {
        [
            dp[0][0] * v[0] + dp[0][1] * v[1] + dp[0][2] * v[2],
            dp[1][0] * v[0] + dp[1][1] * v[1] + dp[1][2] * v[2],
            dp[2][0] * v[0] + dp[2][1] * v[1] + dp[2][2] * v[2],
        ]
    };
    let dot3 = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];

    let mut db = Vec::with_capacity(m);
    let mut ad = Vec::with_capacity(m);
    for k in 0..m {
        db.push(mul_dp(b_vecs[k]));
        ad.push(mul_dp(a_vecs[k]));
    }

    let mut cp = *dp;
    match m {
        1 => {
            let denom = dot3(a_vecs[0], db[0]);
            if !denom.is_finite() || denom.abs() < 1e-30 {
                return None;
            }
            for i in 0..3 {
                for j in 0..3 {
                    cp[i][j] -= db[0][i] * ad[0][j] / denom;
                }
            }
        }
        2 => {
            let g00 = dot3(a_vecs[0], db[0]);
            let g01 = dot3(a_vecs[0], db[1]);
            let g10 = dot3(a_vecs[1], db[0]);
            let g11 = dot3(a_vecs[1], db[1]);
            // Scale by max magnitude to prevent overflow near cusps (fixes Hoek-Brown audit #5).
            let scale = g00.abs().max(g01.abs()).max(g10.abs()).max(g11.abs());
            if !scale.is_finite() || scale < 1e-30 {
                return None;
            }
            let s00 = g00 / scale;
            let s01 = g01 / scale;
            let s10 = g10 / scale;
            let s11 = g11 / scale;
            let det = s00 * s11 - s01 * s10;
            if !det.is_finite() || det.abs() < 1e-24 {
                return None;
            }
            let inv = [
                [s11 / (det * scale), -s01 / (det * scale)],
                [-s10 / (det * scale), s00 / (det * scale)],
            ];
            for i in 0..3 {
                for j in 0..3 {
                    let mut sub = 0.0;
                    for p in 0..2 {
                        for q in 0..2 {
                            sub += db[p][i] * inv[p][q] * ad[q][j];
                        }
                    }
                    cp[i][j] -= sub;
                }
            }
        }
        _ => {
            // 3 active linearly independent surfaces lock stress at a fixed apex -> Cp = 0.
            cp = [[0.0; 3]; 3];
        }
    }
    Some(cp)
}

#[cfg(test)]
mod strength_factor_tests {
    use super::*;
    use tensolyth_model::DpMatch;

    /// Stress with the deviator scaled by `t` at the same mean stress.
    fn scaled(sig: &Stress4, t: f64) -> Stress4 {
        let p = (sig[0] + sig[1] + sig[2]) / 3.0;
        [p + t * (sig[0] - p), p + t * (sig[1] - p), p + t * (sig[2] - p), t * sig[3]]
    }

    #[test]
    fn scaling_the_deviator_by_the_factor_reaches_yield() {
        let (e, nu) = (3e4, 0.3);
        let mc = |phi, sig_t| MohrCoulomb::new(e, nu, 20.0, phi, 0.0, sig_t, false, 0.0).unwrap();
        let dp = DruckerPrager::from_mc(e, nu, 20.0, 25.0, 0.0, DpMatch::Inner, 50.0).unwrap();
        let hb = HoekBrown::new(5e6, 0.25, 30e3, 50.0, 10.0, 0.0, 0.0).unwrap();
        let models: [(&dyn ConstitutiveModel, Stress4); 6] = [
            (&mc(30.0, None), [-80.0, -110.0, -70.0, 12.0]),
            (&mc(0.0, None), [-80.0, -100.0, -85.0, 5.0]),
            // The tension cutoff decides here.
            (&mc(30.0, Some(1.0)), [-4.0, -9.0, -7.0, 2.0]),
            (&dp, [-60.0, -90.0, -75.0, 10.0]),
            (&DruckerPrager::von_mises(e, nu, 100.0, 0.0).unwrap(), [30.0, -10.0, 5.0, 8.0]),
            (&hb, [-900.0, -3000.0, -1200.0, 400.0]),
        ];
        for (i, (model, sig)) in models.iter().enumerate() {
            let q = vec![0.05; model.n_internal()];
            let f = model.strength_factor(sig, &q).unwrap();
            assert!(f > 1.0 && f < MAX_STRENGTH_FACTOR, "model {i}: {f}");
            let flag = |t| model.integrate(&scaled(sig, t), &[0.0; 4], &q).unwrap().flag;
            assert_eq!(flag(0.999 * f), PlasticFlag::Elastic, "model {i}");
            assert_ne!(flag(1.001 * f), PlasticFlag::Elastic, "model {i}");
        }
    }

    #[test]
    fn cam_clay_compares_with_the_preconsolidation_pressure() {
        let model = ModifiedCamClay::new(0.3, 1.0, 0.2, 0.04, 1.0, 1.0, 1.0, 100.0).unwrap();
        let sig = [-60.0, -100.0, -60.0, 0.0];
        let q = model.initial_internal(&sig);
        assert!((model.strength_factor(&sig, &q).unwrap() - 1.0).abs() < 1e-9);
        let half = sig.map(|s| 0.5 * s);
        assert!((model.strength_factor(&half, &q).unwrap() - 2.0).abs() < 1e-9);
    }

    #[test]
    fn factor_is_bounded_and_one_at_the_apex() {
        let mc = MohrCoulomb::new(3e4, 0.3, 20.0, 30.0, 0.0, None, false, 0.0).unwrap();
        let apex = 20.0 / 30f64.to_radians().tan();
        let at = |p| mc.strength_factor(&[p, p, p, 0.0], &[0.0]).unwrap();
        assert_eq!((at(-50.0), at(apex)), (MAX_STRENGTH_FACTOR, 1.0));
        let beyond = [apex + 5.0, apex + 3.0, apex + 4.0, 0.0];
        assert_eq!(mc.strength_factor(&beyond, &[0.0]), Some(0.0));
        assert!(LinearElastic::new(3e4, 0.3).unwrap().strength_factor(&beyond, &[]).is_none());
    }
}
