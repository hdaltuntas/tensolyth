//! Rock with sets of close parallel joints (ubiquitous joints) in any law of constant stiffness.
//!
//! The rock yields first, then each joint set slips or opens on what is left, and this repeats
//! until the stress fits all of them.

use super::surfaces::difference_tangent;
use super::{
    equivalent_plastic_strain_inc, mat4_vec, solve_small, strength_ratio, ConstitutiveModel,
    MaterialOutput,
};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};
use tensolyth_model::JointSet;

struct Joint {
    c: f64,
    tan_phi: f64,
    tan_psi: f64,
    sig_t: f64,
    /// Give the normal and shear stress on the joint, and the strain from its opening and slip.
    on_joint: [[f64; 4]; 2],
    /// Stress relieved by a unit of opening and of slip.
    relief: [[f64; 4]; 2],
    /// Traction relieved by them.
    stiffness: [[f64; 2]; 2],
}

/// State `q`: plastic strain of rock and joints together, then the state of the rock.
pub struct JointedRock {
    rock: Box<dyn ConstitutiveModel>,
    joints: Vec<Joint>,
}

fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

impl Joint {
    fn new(set: &JointSet, d: &Tangent4) -> Self {
        let (s, c) = set.angle.to_radians().sin_cos();
        let on_joint = [[s * s, c * c, 0.0, -2.0 * s * c], [-s * c, s * c, 0.0, c * c - s * s]];
        let relief = on_joint.map(|v| mat4_vec(d, &v));
        let stiffness = on_joint.map(|v| [dot(&v, &relief[0]), dot(&v, &relief[1])]);
        let tan_phi = set.phi.to_radians().tan();
        let apex = if tan_phi > 0.0 { set.c / tan_phi } else { f64::INFINITY };
        Self {
            c: set.c,
            tan_phi,
            tan_psi: set.psi.to_radians().tan(),
            sig_t: set.sig_t.min(apex),
            on_joint,
            relief,
            stiffness,
        }
    }

    fn traction(&self, sig: &Stress4) -> [f64; 2] {
        self.on_joint.map(|v| dot(&v, sig))
    }

    /// How far the traction is outside the slip and the tension line.
    fn excess(&self, [sn, tau]: [f64; 2]) -> [f64; 2] {
        [tau.abs() + sn * self.tan_phi - self.c, sn - self.sig_t]
    }

    /// Opening and slip that bring the traction back to the strength.
    fn movement(&self, t: [f64; 2], tol: f64) -> Option<([f64; 2], PlasticFlag)> {
        let [slip, open] = self.excess(t);
        if slip <= tol && open <= tol {
            return None;
        }
        let k = &self.stiffness;
        let after = |u: [f64; 2]| [0, 1].map(|i| t[i] - k[i][0] * u[0] - k[i][1] * u[1]);
        let fits = |t| self.excess(t).iter().all(|e| *e <= tol);
        let sign = if t[1] < 0.0 { -1.0 } else { 1.0 };
        // Slip alone, opening alone, or both where the two lines meet.
        let give = [self.tan_psi, sign];
        let across = [self.tan_phi, sign];
        let rate: f64 = (0..2).map(|i| across[i] * (k[i][0] * give[0] + k[i][1] * give[1])).sum();
        let u = give.map(|g| g * slip / rate);
        if slip > tol && rate > 0.0 && fits(after(u)) && after(u)[1] * sign >= -tol {
            return Some((u, PlasticFlag::Shear));
        }
        let u_open = [open / k[0][0], 0.0];
        let t_open = after(u_open);
        if open > tol && fits(t_open) {
            return Some((u_open, PlasticFlag::Tension));
        }
        let corner_sign =
            if open > tol && t_open[1].abs() > tol { t_open[1].signum() } else { sign };
        let left = (self.c - self.sig_t * self.tan_phi).max(0.0);
        let u = solve_small(*k, [t[0] - self.sig_t, t[1] - corner_sign * left])?;
        Some((u, PlasticFlag::Tension))
    }
}

impl JointedRock {
    pub fn new(rock: Box<dyn ConstitutiveModel>, sets: &[JointSet]) -> Self {
        let d = rock.elastic_tangent(&[0.0; 4], &[]);
        Self { joints: sets.iter().map(|s| Joint::new(s, &d)).collect(), rock }
    }

    /// The new state, and whether a joint moved, so that the tangent is not that of the rock.
    fn update(&self, sig: &Stress4, deps: &Strain4, q: &[f64]) -> Result<(MaterialOutput, bool)> {
        let mut out = self.rock.integrate(sig, deps, &q[1..])?;
        let mut flag = out.flag;
        let mut slipped = [0.0; 4];
        let mut any = false;
        for round in 0.. {
            let size = out.sig.iter().fold(1.0, |m: f64, v| m.max(v.abs()));
            // Surfaces that nearly face each other converge slowly.
            let tol = if round < 60 { 1e-9 } else { 1e-6 } * size;
            let mut moved = false;
            for joint in &self.joints {
                let Some((u, how)) = joint.movement(joint.traction(&out.sig), tol) else {
                    continue;
                };
                for i in 0..4 {
                    out.sig[i] -= joint.relief[0][i] * u[0] + joint.relief[1][i] * u[1];
                    slipped[i] += joint.on_joint[0][i] * u[0] + joint.on_joint[1][i] * u[1];
                }
                moved = true;
                if flag != PlasticFlag::Tension {
                    flag = how;
                }
            }
            if !moved {
                break;
            }
            any = true;
            let next = self.rock.integrate(&out.sig, &[0.0; 4], &out.q)?;
            if next.flag != PlasticFlag::Elastic {
                out = next;
            } else if self.joints.len() == 1 {
                break;
            }
            if round > 400 {
                return Err(TensoLythError::MaterialIntegration(
                    "the rock and its joints found no common stress".into(),
                ));
            }
        }
        let first = |q: &[f64], i: usize| q.get(i).copied().unwrap_or(0.0);
        let rock = first(&out.q, 0) - first(q, 1);
        out.q.insert(0, q[0] + rock + equivalent_plastic_strain_inc(&slipped));
        out.flag = flag;
        Ok((out, any))
    }
}

impl ConstitutiveModel for JointedRock {
    fn n_internal(&self) -> usize {
        1 + self.rock.n_internal()
    }

    fn initial_internal(&self, sig: &Stress4) -> Vec<f64> {
        let mut q = self.rock.initial_internal(sig);
        q.insert(0, 0.0);
        q
    }

    fn elastic_tangent(&self, sig: &Stress4, q: &[f64]) -> Tangent4 {
        self.rock.elastic_tangent(sig, q.get(1..).unwrap_or(&[]))
    }

    fn bulk_modulus(&self, sig: &Stress4, q: &[f64]) -> f64 {
        self.rock.bulk_modulus(sig, q.get(1..).unwrap_or(&[]))
    }

    fn integrate(&self, sig: &Stress4, deps: &Strain4, q: &[f64]) -> Result<MaterialOutput> {
        let (mut out, joints_moved) = self.update(sig, deps, q)?;
        if joints_moved {
            let update = |d: &Strain4| Ok(self.update(sig, d, q)?.0.sig);
            out.dep = difference_tangent(deps, &out.sig, update)?;
            // Where joints slip or open around a block, nothing else may hold it, and a trial throws
            // it far away. A small elastic share prevents that and hardly slows the iteration.
            let elastic = self.elastic_tangent(sig, q);
            for (row, stiff) in out.dep.iter_mut().zip(&elastic) {
                row.iter_mut().zip(stiff).for_each(|(d, e)| *d += 0.02 * (e - *d));
            }
        }
        Ok(out)
    }

    fn strength_factor(&self, sig: &Stress4, q: &[f64]) -> Option<f64> {
        let p = (sig[0] + sig[1] + sig[2]) / 3.0;
        let ratio = |cap: f64, dem: f64, tol: f64| {
            if dem <= tol && dem <= cap + tol {
                super::MAX_STRENGTH_FACTOR
            } else {
                strength_ratio(cap, dem, tol)
            }
        };
        let of_joint = |j: &Joint| {
            let [sn, tau] = j.traction(sig);
            let tol = 1e-7 * (p.abs() + tau.abs()).max(j.c).max(1.0);
            let slip = ratio(j.c - p * j.tan_phi, tau.abs() + (sn - p) * j.tan_phi, tol);
            slip.min(ratio(j.sig_t - p, sn - p, tol))
        };
        let rock = self.rock.strength_factor(sig, q.get(1..).unwrap_or(&[]));
        self.joints.iter().map(of_joint).chain(rock).min_by(f64::total_cmp)
    }
}
