//! Shaking of the ground over time.

use crate::boundary::is_increasing;
use serde::{Deserialize, Serialize};
use tensolyth_core::{Result, TensoLythError};

/// A stage in which inertia counts. Displacements in it are relative to a rigid base, or absolute
/// if the base is compliant.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Dynamics {
    /// [s]
    pub duration: f64,
    /// Equal time steps.
    pub steps: usize,
    /// Horizontal and vertical acceleration of the base, or of rock outcrop next to the model if
    /// the base is compliant, as `[time, m/s^2]`. Zero after the last point.
    #[serde(default)]
    pub record: Vec<[f64; 2]>,
    #[serde(default)]
    pub vertical_record: Vec<[f64; 2]>,
    /// Edge set through which waves leave downwards and the motion comes in. `None` for a rigid
    /// base held by the supports.
    #[serde(default)]
    pub compliant_base: Option<String>,
    /// Edge sets at the sides beyond which the ground shakes as if there were no model.
    #[serde(default)]
    pub free_field: Vec<String>,
    /// Edge sets that take up the waves that reach them (Lysmer and Kuhlemeyer).
    #[serde(default)]
    pub viscous: Vec<String>,
    /// Rayleigh damping: factors of the mass [1/s] and of the stiffness [s].
    #[serde(default)]
    pub rayleigh: [f64; 2],
    /// Numerical damping of fast vibrations (HHT), from -1/3 to 0.
    #[serde(default = "default_hht")]
    pub hht: f64,
    /// Positions whose motion is recorded, by name.
    #[serde(default)]
    pub watch: Vec<WatchPoint>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WatchPoint {
    pub name: String,
    pub at: [f64; 2],
}

fn default_hht() -> f64 {
    -0.05
}

impl Dynamics {
    pub fn new(duration: f64, steps: usize) -> Self {
        Self {
            duration,
            steps,
            record: Vec::new(),
            vertical_record: Vec::new(),
            compliant_base: None,
            free_field: Vec::new(),
            viscous: Vec::new(),
            rayleigh: [0.0; 2],
            hht: default_hht(),
            watch: Vec::new(),
        }
    }

    /// Rayleigh factors that damp both frequencies [Hz] by the same share of the critical damping.
    pub fn rayleigh_for(ratio: f64, frequencies: [f64; 2]) -> [f64; 2] {
        let [a, b] = frequencies.map(|f| 2.0 * std::f64::consts::PI * f);
        [2.0 * ratio * a * b / (a + b), 2.0 * ratio / (a + b)]
    }

    /// Acceleration along x and y at a time.
    pub fn acceleration(&self, time: f64) -> [f64; 2] {
        [&self.record, &self.vertical_record].map(|r| acceleration_at(r, time))
    }

    /// Velocity along x and y at a time, from rest.
    pub fn velocity(&self, time: f64) -> [f64; 2] {
        [&self.record, &self.vertical_record].map(|record| {
            let inner = record.iter().map(|p| p[0]).filter(|&t| 0.0 < t && t < time);
            let mut times = vec![0.0];
            times.extend(inner);
            times.push(time);
            let part = |w: &[f64]| {
                // The record jumps to zero after its end, so look just inside the interval.
                let inset = 1e-9 * (w[1] - w[0]);
                let (a, b) =
                    (acceleration_at(record, w[0] + inset), acceleration_at(record, w[1] - inset));
                0.5 * (w[1] - w[0]) * (a + b)
            };
            times.windows(2).map(part).sum()
        })
    }

    /// Edge sets that move freely, so that supports on them are off during the stage.
    pub fn open_edges(&self) -> impl Iterator<Item = &String> {
        self.free_field.iter().chain(&self.viscous).chain(&self.compliant_base)
    }

    pub fn validate(&self) -> Result<()> {
        let fail = |what: &str| Err(TensoLythError::Model(format!("dynamic stage: {what}")));
        if !self.duration.is_finite()
            || self.duration <= 0.0
            || !(1..=1_000_000).contains(&self.steps)
        {
            return fail("the duration must be positive, with 1 to 1000000 time steps");
        }
        if !is_increasing(&self.record) || !is_increasing(&self.vertical_record) {
            return fail("the times of a record must increase");
        }
        if !self.rayleigh.iter().all(|v| v.is_finite() && *v >= 0.0) {
            return fail("Rayleigh factors must not be negative");
        }
        if !(-1.0 / 3.0..=0.0).contains(&self.hht) {
            return fail("the HHT factor must be from -1/3 to 0");
        }
        if !self.watch.iter().flat_map(|w| w.at).all(f64::is_finite) {
            return fail("watched positions must be finite");
        }
        Ok(())
    }
}

fn acceleration_at(record: &[[f64; 2]], time: f64) -> f64 {
    match record.last() {
        Some(last) if time <= last[0] => crate::interpolate(record, time).unwrap_or(0.0),
        _ => 0.0,
    }
}
