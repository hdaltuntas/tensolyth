//! Stress recovery (nodal averaging & Zienkiewicz-Zhu SPR), principal stresses, and invariants.
//!
//! Fixes audited bugs:
//! - Post Finding #1: SPR mid-side node recovery averages across ALL adjacent elements sharing
//!   the edge and does NOT pollute valid end-corner edges with `1e-3` opposite-corner weights.
//! - Post Finding #2: Boundary fallback is region-aware and excludes interior interface seams.
//! - Post Finding #3: Provides a single canonical `recover_nodal_stress` used by Canvas,
//!   Query Line, VTU, CSV, and HTML exports.

use nalgebra::{DMatrix, DVector};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use tensolyth_core::{Analysis, ElemType, Stress4};
use tensolyth_fem::{build_geoms_for_post, StageResult};
use tensolyth_model::{GaussOrder, Mesh};

/// Principal stress summary (explicitly tension-positive: `s1 >= s2 >= s3`).
#[derive(Debug, Clone, Copy)]
pub struct PrincipalStress {
    pub s1: f64,
    pub s2: f64,
    pub s3: f64,
    pub s1_inplane: f64,
    pub s3_inplane: f64,
    /// Angle of `s1_inplane` from +x axis in radians.
    pub angle_s1: f64,
    /// Mean stress `p_mean = (s1 + s2 + s3) / 3` (tension positive).
    pub mean: f64,
    /// Von Mises equivalent stress `q = sqrt(3 * J2)`.
    pub von_mises: f64,
}

impl PrincipalStress {
    /// Geotechnical compression-positive major principal stress `sigma_1 = -s3`.
    pub fn geotech_sigma1(&self) -> f64 {
        -self.s3
    }
    /// Geotechnical compression-positive minor principal stress `sigma_3 = -s1`.
    pub fn geotech_sigma3(&self) -> f64 {
        -self.s1
    }
}

/// Compute principal stresses and invariants from tension-positive `[sxx, syy, szz, txy]`.
pub fn principal_stresses(sig: &Stress4) -> PrincipalStress {
    let [sxx, syy, szz, txy] = *sig;
    let mid = 0.5 * (sxx + syy);
    let diff = 0.5 * (sxx - syy);
    let rad = diff.hypot(txy);
    let s1_ip = mid + rad;
    let s3_ip = mid - rad;
    let angle_s1 = 0.5 * txy.atan2(diff);

    let mut arr = [s1_ip, s3_ip, szz];
    arr.sort_by(|a, b| b.total_cmp(a));
    let mean = (sxx + syy + szz) / 3.0;
    let d0 = sxx - mean;
    let d1 = syy - mean;
    let d2 = szz - mean;
    let j2 = 0.5 * (d0 * d0 + d1 * d1 + d2 * d2) + txy * txy;
    let von_mises = (3.0 * j2.max(0.0)).sqrt();

    PrincipalStress {
        s1: arr[0],
        s2: arr[1],
        s3: arr[2],
        s1_inplane: s1_ip,
        s3_inplane: s3_ip,
        angle_s1,
        mean,
        von_mises,
    }
}

fn effective_stress_blocks<'a>(
    mesh: &Mesh,
    stage: &'a StageResult,
) -> std::borrow::Cow<'a, [Vec<Stress4>]> {
    let Some(total) = &stage.total_stress_regions else {
        return std::borrow::Cow::Borrowed(&stage.stress);
    };
    if total.is_empty() {
        return std::borrow::Cow::Borrowed(&stage.stress);
    }
    let mut out = std::borrow::Cow::Borrowed(stage.stress.as_slice());
    for (bi, b) in mesh.continuum_blocks() {
        if !b.region.is_some_and(|r| total.contains(&r)) {
            continue;
        }
        if let Some(pore) = stage.pore.get(bi) {
            for (s, &p) in out.to_mut()[bi].iter_mut().zip(pore) {
                s[..3].iter_mut().for_each(|v| *v += p);
            }
        }
    }
    out
}

/// Region-aware nodal averaging of Gauss-point effective stresses strictly over active regions.
pub fn nodal_average_stress(
    mesh: &Mesh,
    stage: &StageResult,
    region_filter: Option<i32>,
) -> Vec<Stress4> {
    let eff = effective_stress_blocks(mesh, stage);
    average_stress(mesh, stage, &eff, region_filter)
}

fn average_stress(
    mesh: &Mesh,
    stage: &StageResult,
    stress: &[Vec<Stress4>],
    region_filter: Option<i32>,
) -> Vec<Stress4> {
    let nn = mesh.nn();
    let mut sum = vec![[0.0; 4]; nn];
    let mut cnt = vec![0usize; nn];

    for (bi, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !stage.active_regions.contains(&reg) {
            continue;
        }
        if let Some(rf) = region_filter {
            if reg != rf {
                continue;
            }
        }
        let sig_b = &stress[bi];
        if b.ne() == 0 || sig_b.is_empty() {
            continue;
        }
        let ngp = sig_b.len() / b.ne();
        for e in 0..b.ne() {
            let mut mean = [0.0; 4];
            for g in 0..ngp {
                let s = sig_b[e * ngp + g];
                for k in 0..4 {
                    mean[k] += s[k];
                }
            }
            for v in &mut mean {
                *v /= ngp as f64;
            }
            for &nid in b.elem(e) {
                for k in 0..4 {
                    sum[nid][k] += mean[k];
                }
                cnt[nid] += 1;
            }
        }
    }

    (0..nn)
        .map(|i| {
            if cnt[i] > 0 {
                let c = cnt[i] as f64;
                [sum[i][0] / c, sum[i][1] / c, sum[i][2] / c, sum[i][3] / c]
            } else {
                [f64::NAN; 4]
            }
        })
        .collect()
}

/// Superconvergent Patch Recovery (Zienkiewicz-Zhu SPR) of effective stresses per region,
/// with fixed mid-side averaging across all adjacent elements and region-aware boundary fallback.
pub fn spr_stress(mesh: &Mesh, stage: &StageResult) -> Vec<Stress4> {
    let eff = effective_stress_blocks(mesh, stage);
    recover_stress(mesh, stage, &eff)
}

/// `spr_stress` of the total stresses: effective stresses less steady and excess pore pressures.
/// `NaN` for results from files that do not tell which stresses are total already.
pub fn spr_total_stress(mesh: &Mesh, stage: &StageResult) -> Vec<Stress4> {
    let Some(total) = &stage.total_stress_regions else {
        return vec![[f64::NAN; 4]; mesh.nn()];
    };
    let mut stress = stage.stress.clone();
    for (bi, b) in mesh.continuum_blocks() {
        if b.region.is_some_and(|r| total.contains(&r)) {
            continue;
        }
        let water = stage.pore[bi].iter().zip(&stage.excess_pore[bi]);
        for (s, (p, pe)) in stress[bi].iter_mut().zip(water) {
            s[..3].iter_mut().for_each(|v| *v -= p + pe);
        }
    }
    recover_stress(mesh, stage, &stress)
}

fn recover_stress(mesh: &Mesh, stage: &StageResult, stress: &[Vec<Stress4>]) -> Vec<Stress4> {
    let nn = mesh.nn();
    let geoms_def = build_geoms_for_post(mesh, Analysis::PlaneStrain, GaussOrder::Default);
    // Q8 has 9 points in the other orders, so its 4 of the reduced one tell it apart.
    let mut geoms_reduced: Option<Vec<Option<tensolyth_fem::BlockGeometry>>> = None;
    let mut geoms_high: Option<Vec<Option<tensolyth_fem::BlockGeometry>>> = None;

    // Group active continuum blocks by region so cross-region jumps are preserved.
    let mut regions: BTreeSet<i32> = BTreeSet::new();
    for (_, b) in mesh.continuum_blocks() {
        if let Some(reg) = b.region {
            if stage.active_regions.contains(&reg) {
                regions.insert(reg);
            }
        }
    }

    let mut global_sum = vec![[0.0; 4]; nn];
    let mut global_cnt = vec![0usize; nn];

    for reg in regions {
        // Collect corner-node patches: node -> list of (gp_xy, stress).
        let mut patches: HashMap<usize, Vec<([f64; 2], Stress4)>> = HashMap::new();
        let mut reg_blocks: Vec<usize> = Vec::new();

        for (bi, b) in mesh.continuum_blocks() {
            if b.region != Some(reg) {
                continue;
            }
            reg_blocks.push(bi);
            let sig_b = &stress[bi];
            if b.ne() == 0 || sig_b.is_empty() {
                continue;
            }
            let actual_ngp = sig_b.len() / b.ne();
            // Automatically select Default vs High quadrature geometry matching `stage.stress[bi]`!
            let geom_opt = if geoms_def[bi].as_ref().is_some_and(|g| g.ngp == actual_ngp) {
                geoms_def[bi].as_ref()
            } else if b.etype == ElemType::Q8 {
                let gr = geoms_reduced.get_or_insert_with(|| {
                    build_geoms_for_post(mesh, Analysis::PlaneStrain, GaussOrder::Reduced)
                });
                gr[bi].as_ref().filter(|g| g.ngp == actual_ngp)
            } else {
                let gh = geoms_high.get_or_insert_with(|| {
                    build_geoms_for_post(mesh, Analysis::PlaneStrain, GaussOrder::High)
                });
                gh[bi].as_ref().filter(|g| g.ngp == actual_ngp)
            };
            let Some(geom) = geom_opt else { continue };
            let n_corners = match b.etype {
                ElemType::T3 | ElemType::T6 => 3,
                ElemType::Q4 | ElemType::Q8 => 4,
                _ => continue,
            };
            for e in 0..b.ne() {
                let el = b.elem(e);
                for &cn in &el[..n_corners] {
                    let entry = patches.entry(cn).or_default();
                    for g in 0..geom.ngp {
                        let idx = e * geom.ngp + g;
                        entry.push((geom.gp_xy[idx], sig_b[idx]));
                    }
                }
            }
        }

        // Fit linear polynomial `[1, x - x0, y - y0]` at each corner node with >= 3 samples.
        let mut corner_poly: HashMap<usize, ([f64; 2], [[f64; 3]; 4])> = HashMap::new();
        let mut reg_nodal: BTreeMap<usize, Stress4> = BTreeMap::new();
        let fallback = average_stress(mesh, stage, stress, Some(reg));

        for (&cn, samples) in &patches {
            if samples.len() >= 3 {
                let c0 = mesh.coords[cn];
                let m = samples.len();
                let mut a = DMatrix::<f64>::zeros(m, 3);
                for (i, (pt, _)) in samples.iter().enumerate() {
                    a[(i, 0)] = 1.0;
                    a[(i, 1)] = pt[0] - c0[0];
                    a[(i, 2)] = pt[1] - c0[1];
                }
                let ata = a.transpose() * &a;
                let diag_prod = (ata[(0, 0)] * ata[(1, 1)] * ata[(2, 2)]).abs();
                let well_conditioned =
                    diag_prod > 0.0 && ata.determinant().abs() > 1e-12 * diag_prod;
                if let Some(lu) = well_conditioned.then(|| ata.lu().try_inverse()).flatten() {
                    let pinv = lu * a.transpose();
                    let mut coeffs = [[0.0; 3]; 4];
                    let mut sig_c = [0.0; 4];
                    for comp in 0..4 {
                        let bvec = DVector::from_iterator(m, samples.iter().map(|(_, s)| s[comp]));
                        let coef = &pinv * bvec;
                        coeffs[comp] = [coef[0], coef[1], coef[2]];
                        sig_c[comp] = coef[0];
                    }
                    corner_poly.insert(cn, (c0, coeffs));
                    reg_nodal.insert(cn, sig_c);
                } else {
                    reg_nodal.insert(cn, fallback[cn]);
                }
            } else {
                reg_nodal.insert(cn, fallback[cn]);
            }
        }

        // FIX (Post #1): Recover mid-side nodes by averaging ONLY the edge's own valid end-corner
        // polynomials across ALL adjacent elements sharing that mid-side node!
        let mut mid_sum: HashMap<usize, [f64; 4]> = HashMap::new();
        let mut mid_cnt: HashMap<usize, usize> = HashMap::new();
        let mut mid_seen: BTreeSet<usize> = BTreeSet::new();
        for &bi in &reg_blocks {
            let b = &mesh.blocks[bi];
            if !b.etype.is_quadratic() {
                continue;
            }
            let edge_defs: &[(usize, usize, usize)] = match b.etype {
                ElemType::T6 => &[(0, 1, 3), (1, 2, 4), (2, 0, 5)],
                ElemType::Q8 => &[(0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)],
                _ => &[],
            };
            for e in 0..b.ne() {
                let el = b.elem(e);
                for &(c0_i, c1_i, mid_i) in edge_defs {
                    let mid = el[mid_i];
                    mid_seen.insert(mid);
                    let pm = mesh.coords[mid];
                    for &cn in &[el[c0_i], el[c1_i]] {
                        if let Some(&(origin, coeffs)) = corner_poly.get(&cn) {
                            let dx = pm[0] - origin[0];
                            let dy = pm[1] - origin[1];
                            let entry = mid_sum.entry(mid).or_insert([0.0; 4]);
                            for comp in 0..4 {
                                entry[comp] +=
                                    coeffs[comp][0] + coeffs[comp][1] * dx + coeffs[comp][2] * dy;
                            }
                            *mid_cnt.entry(mid).or_insert(0) += 1;
                        }
                    }
                }
            }
        }
        for mid in mid_seen {
            if let Some(sum_v) = mid_sum.get(&mid) {
                let c = mid_cnt[&mid] as f64;
                reg_nodal.insert(mid, [sum_v[0] / c, sum_v[1] / c, sum_v[2] / c, sum_v[3] / c]);
            } else {
                reg_nodal.insert(mid, fallback[mid]);
            }
        }

        // Accumulate region-recovered stresses into global nodal array.
        for (nid, sig) in reg_nodal {
            if sig[0].is_finite() {
                for k in 0..4 {
                    global_sum[nid][k] += sig[k];
                }
                global_cnt[nid] += 1;
            }
        }
    }

    (0..nn)
        .map(|i| {
            if global_cnt[i] > 0 {
                let c = global_cnt[i] as f64;
                [
                    global_sum[i][0] / c,
                    global_sum[i][1] / c,
                    global_sum[i][2] / c,
                    global_sum[i][3] / c,
                ]
            } else {
                [f64::NAN; 4]
            }
        })
        .collect()
}

/// Scalar nodal field selector shared across Canvas, Query Line, and VTU/CSV exports.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ScalarField {
    DispMag,
    Ux,
    Uy,
    Sxx,
    Syy,
    Szz,
    Txy,
    S1,
    S3,
    VonMises,
    SxxTotal,
    SyyTotal,
    S1Total,
    S3Total,
    /// Strength over stress; see `ConstitutiveModel::strength_factor`.
    StrengthFactor,
    EpsP,
    Exx,
    Eyy,
    /// Volumetric strain.
    Ev,
    /// Largest engineering shear strain in the plane, which shows shear bands best.
    GammaMax,
    Pore,
    ExcessPore,
    Head,
}

impl ScalarField {
    pub fn label(self) -> &'static str {
        match self {
            Self::DispMag => "|u| [m]",
            Self::Ux => "ux [m]",
            Self::Uy => "uy [m]",
            Self::Sxx => "sxx [kPa]",
            Self::Syy => "syy [kPa]",
            Self::Szz => "szz [kPa]",
            Self::Txy => "txy [kPa]",
            Self::S1 => "s1 (max) [kPa]",
            Self::S3 => "s3 (min) [kPa]",
            Self::VonMises => "q (von Mises) [kPa]",
            Self::SxxTotal => "sxx total [kPa]",
            Self::SyyTotal => "syy total [kPa]",
            Self::S1Total => "s1 total (max) [kPa]",
            Self::S3Total => "s3 total (min) [kPa]",
            Self::StrengthFactor => "strength factor [-]",
            Self::EpsP => "eps_p [-]",
            Self::Exx => "exx [-]",
            Self::Eyy => "eyy [-]",
            Self::Ev => "ev (volumetric) [-]",
            Self::GammaMax => "gamma_max [-]",
            Self::Pore => "pore pressure [kPa]",
            Self::ExcessPore => "excess pore [kPa]",
            Self::Head => "total head [m]",
        }
    }

    /// Whether `of_stress` takes the total stress for this field, not the effective one.
    pub fn is_total_stress(self) -> bool {
        matches!(self, Self::SxxTotal | Self::SyyTotal | Self::S1Total | Self::S3Total)
    }

    /// The value of a stress field, tension positive; `None` for fields that are not stresses.
    pub fn of_stress(self, s: &Stress4) -> Option<f64> {
        let principal = || principal_stresses(s);
        let value = match self {
            Self::Sxx | Self::SxxTotal => s[0],
            Self::Syy | Self::SyyTotal => s[1],
            Self::Szz => s[2],
            Self::Txy => s[3],
            Self::S1 | Self::S1Total => principal().s1,
            Self::S3 | Self::S3Total => principal().s3,
            Self::VonMises => principal().von_mises,
            _ => return None,
        };
        Some(if s[0].is_finite() { value } else { f64::NAN })
    }
}

/// Sign convention for showing stresses and strains. Results are always stored tension positive.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum StressSign {
    #[default]
    TensionPositive,
    /// Geotechnical convention, with `s1` the largest compression.
    CompressionPositive,
}

impl StressSign {
    /// The stored field that shows `field` in this convention, and the factor to multiply it by.
    ///
    /// Pore pressures are compression positive in both conventions.
    pub fn source(self, field: ScalarField) -> (ScalarField, f64) {
        use ScalarField::*;
        match (self, field) {
            (Self::CompressionPositive, S1) => (S3, -1.0),
            (Self::CompressionPositive, S3) => (S1, -1.0),
            (Self::CompressionPositive, S1Total) => (S3Total, -1.0),
            (Self::CompressionPositive, S3Total) => (S1Total, -1.0),
            (
                Self::CompressionPositive,
                Sxx | Syy | Szz | Txy | SxxTotal | SyyTotal | Exx | Eyy | Ev,
            ) => (field, -1.0),
            _ => (field, 1.0),
        }
    }

    /// What to write next to the name of a field whose sign depends on the convention.
    pub fn note(self, field: ScalarField) -> &'static str {
        use ScalarField::*;
        match (self, field) {
            (_, Pore | ExcessPore) => "compression +",
            (
                sign,
                Sxx | Syy | Szz | Txy | S1 | S3 | SxxTotal | SyyTotal | S1Total | S3Total | Exx
                | Eyy | Ev,
            ) => match sign {
                Self::TensionPositive => "tension +",
                Self::CompressionPositive => "compression +",
            },
            _ => "",
        }
    }
}

/// Compute a canonical nodal scalar field (used identically by GUI, Query Line, and Exports — Fixes Post #3).
pub fn nodal_scalar_field(mesh: &Mesh, stage: &StageResult, field: ScalarField) -> Vec<f64> {
    let nn = mesh.nn();
    match field {
        ScalarField::DispMag => stage
            .u
            .iter()
            .map(|p| if p[0].is_finite() && p[1].is_finite() { p[0].hypot(p[1]) } else { f64::NAN })
            .collect(),
        ScalarField::Ux => stage.u.iter().map(|p| p[0]).collect(),
        ScalarField::Uy => stage.u.iter().map(|p| p[1]).collect(),
        ScalarField::Head => stage.head.clone().unwrap_or_else(|| vec![f64::NAN; nn]),
        ScalarField::Sxx
        | ScalarField::Syy
        | ScalarField::Szz
        | ScalarField::Txy
        | ScalarField::S1
        | ScalarField::S3
        | ScalarField::VonMises => {
            let sigs = spr_stress(mesh, stage);
            sigs.iter().map(|s| field.of_stress(s).unwrap_or(f64::NAN)).collect()
        }
        ScalarField::SxxTotal
        | ScalarField::SyyTotal
        | ScalarField::S1Total
        | ScalarField::S3Total => {
            let sigs = spr_total_stress(mesh, stage);
            sigs.iter().map(|s| field.of_stress(s).unwrap_or(f64::NAN)).collect()
        }
        ScalarField::StrengthFactor if stage.strength_factor.is_empty() => vec![f64::NAN; nn],
        ScalarField::StrengthFactor => {
            average_gp_scalar(mesh, stage, &stage.strength_factor, false)
        }
        ScalarField::EpsP => average_gp_scalar(mesh, stage, &stage.eps_p, false),
        ScalarField::Exx | ScalarField::Eyy | ScalarField::Ev | ScalarField::GammaMax => {
            if stage.strain.is_empty() {
                return vec![f64::NAN; nn];
            }
            let value = |e: &[f64; 4]| match field {
                ScalarField::Exx => e[0],
                ScalarField::Eyy => e[1],
                ScalarField::Ev => e[0] + e[1] + e[2],
                _ => (e[0] - e[1]).hypot(e[3]),
            };
            let blocks: Vec<Vec<f64>> =
                stage.strain.iter().map(|b| b.iter().map(value).collect()).collect();
            average_gp_scalar(mesh, stage, &blocks, false)
        }
        ScalarField::Pore => average_gp_scalar(mesh, stage, &stage.pore, false),
        ScalarField::ExcessPore => average_gp_scalar(mesh, stage, &stage.excess_pore, true),
    }
}

fn average_gp_scalar(
    mesh: &Mesh,
    stage: &StageResult,
    gp_blocks: &[Vec<f64>],
    nan_if_all_zero: bool,
) -> Vec<f64> {
    let nn = mesh.nn();
    let mut sum = vec![0.0; nn];
    let mut cnt = vec![0usize; nn];
    let mut any_nonzero = false;

    for (bi, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !stage.active_regions.contains(&reg) {
            continue;
        }
        let vals = &gp_blocks[bi];
        if b.ne() == 0 || vals.is_empty() {
            continue;
        }
        let ngp = vals.len() / b.ne();
        for e in 0..b.ne() {
            let mut m = 0.0;
            for g in 0..ngp {
                let v = vals[e * ngp + g];
                if v != 0.0 {
                    any_nonzero = true;
                }
                m += v;
            }
            m /= ngp as f64;
            for &nid in b.elem(e) {
                sum[nid] += m;
                cnt[nid] += 1;
            }
        }
    }
    if nan_if_all_zero && !any_nonzero {
        // FIX (Post #3): do not fabricate zeros for drained stages with no excess pore pressure.
        return vec![f64::NAN; nn];
    }
    (0..nn).map(|i| if cnt[i] > 0 { sum[i] / (cnt[i] as f64) } else { f64::NAN }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compression_positive_fields_match_the_geotechnical_stresses() {
        let sig = [-120.0, -300.0, -90.0, 40.0];
        let pr = principal_stresses(&sig);
        let shown = |field| {
            let (source, factor) = StressSign::CompressionPositive.source(field);
            source.of_stress(&sig).unwrap() * factor
        };
        assert_eq!(shown(ScalarField::S1), pr.geotech_sigma1());
        assert_eq!(shown(ScalarField::S3), pr.geotech_sigma3());
        assert!(shown(ScalarField::S1) >= shown(ScalarField::S3));
        assert_eq!(shown(ScalarField::Syy), 300.0);
        assert_eq!(shown(ScalarField::VonMises), pr.von_mises);
        assert_eq!(shown(ScalarField::S1Total), pr.geotech_sigma1());
        assert_eq!(shown(ScalarField::S3Total), pr.geotech_sigma3());
        for field in [ScalarField::Exx, ScalarField::Eyy, ScalarField::Ev] {
            assert_eq!(StressSign::CompressionPositive.source(field), (field, -1.0));
            assert_eq!(StressSign::CompressionPositive.note(field), "compression +");
        }
        for field in [ScalarField::Pore, ScalarField::Uy, ScalarField::Head] {
            assert_eq!(StressSign::CompressionPositive.source(field), (field, 1.0));
            assert_eq!(field.of_stress(&sig), None);
        }
        assert!(ScalarField::S1.of_stress(&[f64::NAN; 4]).unwrap().is_nan());
    }
}
