//! Standalone 1D Terzaghi consolidation settlement and time-rate calculator.

use serde::{Deserialize, Serialize};
use tensolyth_core::{Result, TensoLythError};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DrainageBoundary {
    Single,
    Double,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConsolidationInput {
    /// Layer thickness H [m].
    pub thickness: f64,
    /// Coefficient of consolidation Cv [m^2/s] (or consistent with time unit).
    pub cv: f64,
    /// Applied vertical stress increment delta_sigma [kPa].
    pub delta_sigma: f64,
    /// Drainage condition (single: Hdr = H, double: Hdr = H/2).
    pub drainage: DrainageBoundary,
    /// Either `mv` [1/kPa] OR `(cc, e0, sigma0)` for logarithmic compression.
    pub mv: Option<f64>,
    pub cc: Option<f64>,
    pub e0: Option<f64>,
    pub sigma0: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConsolidationResult {
    pub ultimate_settlement: f64,
    pub drainage_path: f64,
    pub t50: f64,
    pub t90: f64,
    pub times: Vec<f64>,
    pub tv: Vec<f64>,
    pub degree_u: Vec<f64>,
    pub settlements: Vec<f64>,
}

/// Exact 1D Terzaghi average degree of consolidation `U(Tv)` in `[0, 1]`.
pub fn terzaghi_u(tv: f64) -> f64 {
    if tv <= 0.0 {
        return 0.0;
    }
    if tv < 0.01 {
        return (2.0 * (tv / std::f64::consts::PI).sqrt()).clamp(0.0, 1.0);
    }
    let mut sum = 0.0;
    for m in 0..50 {
        let k = (2 * m + 1) as f64 * std::f64::consts::FRAC_PI_2;
        let term = (2.0 / (k * k)) * (-k * k * tv).exp();
        sum += term;
        if term < 1e-16 {
            break;
        }
    }
    (1.0 - sum).clamp(0.0, 1.0)
}

pub fn run_consolidation(input: &ConsolidationInput, times: &[f64]) -> Result<ConsolidationResult> {
    if !input.thickness.is_finite() || input.thickness <= 0.0 {
        return Err(TensoLythError::Model("thickness must be positive".into()));
    }
    if !input.cv.is_finite() || input.cv <= 0.0 {
        return Err(TensoLythError::Model("Cv must be positive".into()));
    }
    if !input.delta_sigma.is_finite() || input.delta_sigma <= 0.0 {
        return Err(TensoLythError::Model(
            "delta_sigma must be positive".into(),
        ));
    }

    let s_ult = if let Some(mv) = input.mv {
        if !mv.is_finite() || mv <= 0.0 {
            return Err(TensoLythError::Model("mv must be positive".into()));
        }
        mv * input.delta_sigma * input.thickness
    } else if let (Some(cc), Some(e0), Some(s0)) = (input.cc, input.e0, input.sigma0) {
        if cc <= 0.0 || e0 <= 0.0 || s0 <= 0.0 {
            return Err(TensoLythError::Model(
                "Cc, e0, sigma0 must be positive".into(),
            ));
        }
        (cc / (1.0 + e0)) * input.thickness * ((s0 + input.delta_sigma) / s0).log10()
    } else {
        return Err(TensoLythError::Model(
            "provide either mv or (cc, e0, sigma0)".into(),
        ));
    };

    let hdr = match input.drainage {
        DrainageBoundary::Single => input.thickness,
        DrainageBoundary::Double => 0.5 * input.thickness,
    };
    let t50 = 0.197 * hdr * hdr / input.cv;
    let t90 = 0.848 * hdr * hdr / input.cv;

    let mut tv_vec = Vec::with_capacity(times.len());
    let mut u_vec = Vec::with_capacity(times.len());
    let mut s_vec = Vec::with_capacity(times.len());
    for &t in times {
        let tv = (input.cv * t.max(0.0)) / (hdr * hdr);
        let u = terzaghi_u(tv);
        tv_vec.push(tv);
        u_vec.push(u);
        s_vec.push(u * s_ult);
    }

    Ok(ConsolidationResult {
        ultimate_settlement: s_ult,
        drainage_path: hdr,
        t50,
        t90,
        times: times.to_vec(),
        tv: tv_vec,
        degree_u: u_vec,
        settlements: s_vec,
    })
}
