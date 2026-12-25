//! Isotropic linear elastic constitutive model (with strict E, nu validation — audit #6).

use super::{isotropic_elastic_d, mat4_vec, ConstitutiveModel, MaterialOutput};
use tensolyth_core::{PlasticFlag, Result, Strain4, Stress4, Tangent4, TensoLythError};

#[derive(Debug, Clone)]
pub struct LinearElastic {
    pub e: f64,
    pub nu: f64,
    pub k_bulk: f64,
    pub d: Tangent4,
}

impl LinearElastic {
    pub fn new(e: f64, nu: f64) -> Result<Self> {
        if !e.is_finite() || e <= 0.0 || !nu.is_finite() || !(-1.0 < nu && nu < 0.5) {
            return Err(TensoLythError::Model(format!(
                "LinearElastic: invalid E={e} or nu={nu}"
            )));
        }
        let k_bulk = e / (3.0 * (1.0 - 2.0 * nu));
        let d = isotropic_elastic_d(e, nu);
        Ok(Self { e, nu, k_bulk, d })
    }
}

impl ConstitutiveModel for LinearElastic {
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
        let dsig = mat4_vec(&self.d, deps);
        let sig = [
            sig_old[0] + dsig[0],
            sig_old[1] + dsig[1],
            sig_old[2] + dsig[2],
            sig_old[3] + dsig[3],
        ];
        Ok(MaterialOutput {
            sig,
            q: if q_old.is_empty() {
                vec![0.0]
            } else {
                q_old.to_vec()
            },
            dep: self.d,
            flag: PlasticFlag::Elastic,
        })
    }
}

/// Elastic ground with layers, equally stiff in all directions along them.
#[derive(Debug, Clone)]
pub struct LayeredElastic {
    d: Tangent4,
    k_bulk: f64,
}

impl LayeredElastic {
    /// See `ConstitutiveParams::TransverselyIsotropic`.
    pub fn new(e: f64, e_n: f64, nu: f64, nu_n: f64, g_n: f64, angle: f64) -> Result<Self> {
        // Strain along the layers, across them, and out of the plane from the stresses.
        let across = -nu_n / e_n;
        let compliance = [
            [1.0 / e, across, -nu / e],
            [across, 1.0 / e_n, across],
            [-nu / e, across, 1.0 / e],
        ];
        let mut layers = [[0.0; 4]; 4];
        for j in 0..3 {
            let mut unit = [0.0; 3];
            unit[j] = 1.0;
            let column = super::solve_small(compliance, unit)
                .ok_or_else(|| TensoLythError::Model("layered rock: singular stiffness".into()))?;
            for i in 0..3 {
                layers[i][j] = column[i];
            }
        }
        layers[3][3] = g_n;
        // Strain in the axes of the layers from that in x and y.
        let (s, c) = angle.to_radians().sin_cos();
        let turn = [
            [c * c, s * s, 0.0, s * c],
            [s * s, c * c, 0.0, -s * c],
            [0.0, 0.0, 1.0, 0.0],
            [-2.0 * s * c, 2.0 * s * c, 0.0, c * c - s * s],
        ];
        let mut d = [[0.0; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                for a in 0..4 {
                    for b in 0..4 {
                        d[i][j] += turn[a][i] * layers[a][b] * turn[b][j];
                    }
                }
            }
        }
        let k_bulk = layers[..3].iter().map(|r| r[..3].iter().sum::<f64>()).sum::<f64>() / 9.0;
        Ok(Self { d, k_bulk })
    }
}

impl ConstitutiveModel for LayeredElastic {
    fn n_internal(&self) -> usize {
        1
    }

    fn elastic_tangent(&self, _sig: &Stress4, _q: &[f64]) -> Tangent4 {
        self.d
    }

    fn bulk_modulus(&self, _sig: &Stress4, _q: &[f64]) -> f64 {
        self.k_bulk
    }

    fn integrate(&self, sig: &Stress4, deps: &Strain4, q: &[f64]) -> Result<MaterialOutput> {
        let more = mat4_vec(&self.d, deps);
        Ok(MaterialOutput {
            sig: [0, 1, 2, 3].map(|k| sig[k] + more[k]),
            q: vec![q.first().copied().unwrap_or(0.0)],
            dep: self.d,
            flag: PlasticFlag::Elastic,
        })
    }
}
