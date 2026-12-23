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
