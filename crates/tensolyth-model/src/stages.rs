//! Stage, initial-stress, and solver-settings definitions (L1).

use crate::boundary::{Displacement, HeadBC, StageLoad, WaterCondition};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{Result, Stress4, TensoLythError};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Stage {
    pub name: String,
    /// `None` means all continuum regions are active.
    #[serde(default)]
    pub active_regions: Option<BTreeSet<i32>>,
    #[serde(default)]
    pub active_structures: BTreeSet<String>,
    /// Stiffness of the shotcrete in a lining in this stage [%]. Linings not listed have
    /// `LinerSpec::initial_capacity_percent` in the stage that installs them and 100 % later.
    #[serde(default)]
    pub liner_capacity: BTreeMap<String, f64>,
    #[serde(default)]
    pub material_override: BTreeMap<i32, String>,
    #[serde(default)]
    pub loads: Vec<StageLoad>,
    #[serde(default)]
    pub water: WaterCondition,
    #[serde(default = "default_one")]
    pub load_split: f64,
    #[serde(default)]
    pub reset_displacements: bool,
    #[serde(default)]
    pub displacements: Vec<Displacement>,
    /// Ignore undrained behaviour in this stage and dissipate excess pore pressure.
    #[serde(default)]
    pub drained: bool,
    #[serde(default)]
    pub seismic_kh: f64,
    #[serde(default)]
    pub seismic_kv: f64,
    /// How long the stage lasts. Excess pore pressures of undrained ground then dissipate by flow
    /// instead of staying or vanishing. `None` for stages in which no time passes.
    #[serde(default)]
    pub time: Option<StageTime>,
    /// Drains: the head at these nodes does not rise above the given one, and excess pore pressure
    /// leaves there.
    #[serde(default)]
    pub drains: Vec<HeadBC>,
    /// Node sets of free surfaces through which excess pore pressure does not leave.
    #[serde(default)]
    pub sealed: Vec<String>,
}

/// Duration of a stage.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StageTime {
    /// [s]
    pub duration: f64,
    /// Time steps, which grow from the first to the last.
    #[serde(default = "default_time_steps")]
    pub steps: usize,
    /// Let the heads of a seepage analysis change over time from those of the stage before,
    /// instead of taking the steady ones at once.
    #[serde(default)]
    pub transient_seepage: bool,
}

fn default_time_steps() -> usize {
    20
}

impl StageTime {
    pub fn new(duration: f64) -> Self {
        Self { duration, steps: default_time_steps(), transient_seepage: false }
    }

    /// Ends of the time steps as shares of the duration. Pressures change fastest at first, so the
    /// steps grow in proportion to their number.
    pub fn schedule(&self) -> Vec<f64> {
        let n = self.steps.max(1) as f64;
        (1..=self.steps.max(1)).map(|i| (i as f64 / n).powi(2)).collect()
    }
}

fn default_one() -> f64 {
    1.0
}

impl Stage {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            active_regions: None,
            active_structures: BTreeSet::new(),
            liner_capacity: BTreeMap::new(),
            material_override: BTreeMap::new(),
            loads: Vec::new(),
            water: WaterCondition::None,
            load_split: 1.0,
            reset_displacements: false,
            displacements: Vec::new(),
            drained: false,
            seismic_kh: 0.0,
            seismic_kv: 0.0,
            time: None,
            drains: Vec::new(),
            sealed: Vec::new(),
        }
    }

    /// A stage after this one that changes nothing by itself: regions, supports, overrides, loads,
    /// and water are totals in every stage, so they are kept. One-time settings start fresh.
    pub fn following(&self, name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            load_split: 1.0,
            reset_displacements: false,
            drained: false,
            time: None,
            ..self.clone()
        }
    }

    pub fn validate(&self) -> Result<()> {
        if !(0.0 < self.load_split && self.load_split <= 1.0) {
            return Err(TensoLythError::Model(format!(
                "stage '{}': load_split must be in (0, 1]",
                self.name
            )));
        }
        if !self.seismic_kh.is_finite()
            || self.seismic_kh.abs() > 1.0
            || !self.seismic_kv.is_finite()
            || self.seismic_kv.abs() > 1.0
        {
            return Err(TensoLythError::Model(format!(
                "stage '{}': seismic kh and kv must be finite and in [-1, 1]",
                self.name
            )));
        }
        for (tag, percent) in &self.liner_capacity {
            if !(0.0 < *percent && *percent <= 100.0) {
                return Err(TensoLythError::Model(format!(
                    "stage '{}': the shotcrete stiffness of '{tag}' must be in (0, 100] %",
                    self.name
                )));
            }
        }
        if let Some(time) = &self.time {
            let fail = |what: &str| Err(TensoLythError::Model(format!("stage '{}': {what}", self.name)));
            if !time.duration.is_finite() || time.duration <= 0.0 {
                return fail("the duration must be positive");
            }
            if !(1..=10_000).contains(&time.steps) {
                return fail("the number of time steps must be from 1 to 10000");
            }
            if self.drained {
                return fail("a drained stage has no excess pore pressure left to dissipate over time");
            }
            if time.transient_seepage && !matches!(self.water, WaterCondition::Seepage { .. }) {
                return fail("transient seepage needs seepage conditions");
            }
        }
        if self.drains.iter().any(|d| !d.head.is_finite()) {
            return Err(TensoLythError::Model(format!("stage '{}': drain heads must be finite", self.name)));
        }
        self.water.validate()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InitialStressMode {
    Gravity,
    K0Field,
    Field,
    None,
}

impl Default for InitialStressMode {
    fn default() -> Self {
        Self::Gravity
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InitialStress {
    #[serde(default)]
    pub mode: InitialStressMode,
    #[serde(default)]
    pub k0: Option<f64>,
    #[serde(default)]
    pub surface_y: Option<f64>,
    #[serde(default)]
    pub field: Option<Stress4>,
    #[serde(default)]
    pub gravity: bool,
    #[serde(default)]
    pub active_regions: Option<BTreeSet<i32>>,
    #[serde(default)]
    pub active_structures: Option<BTreeSet<String>>,
    #[serde(default)]
    pub water: WaterCondition,
}

impl Default for InitialStress {
    fn default() -> Self {
        Self {
            mode: InitialStressMode::Gravity,
            k0: None,
            surface_y: None,
            field: None,
            gravity: false,
            active_regions: None,
            active_structures: None,
            water: WaterCondition::None,
        }
    }
}

impl InitialStress {
    pub fn none() -> Self {
        Self {
            mode: InitialStressMode::None,
            ..Self::default()
        }
    }

    pub fn gravity() -> Self {
        Self {
            mode: InitialStressMode::Gravity,
            ..Self::default()
        }
    }

    pub fn k0_field(k0: Option<f64>, surface_y: Option<f64>) -> Self {
        Self {
            mode: InitialStressMode::K0Field,
            k0,
            surface_y,
            ..Self::default()
        }
    }

    pub fn constant_field(stress: Stress4, gravity: bool) -> Self {
        Self {
            mode: InitialStressMode::Field,
            field: Some(stress),
            gravity,
            ..Self::default()
        }
    }

    pub fn validate(&self) -> Result<()> {
        if self.mode == InitialStressMode::Field && self.field.is_none() {
            return Err(TensoLythError::Model(
                "initial stress mode 'field' requires a stress vector".into(),
            ));
        }
        if let Some(f) = self.field {
            if !f.iter().all(|v| v.is_finite()) {
                return Err(TensoLythError::Model(
                    "initial stress field must be finite".into(),
                ));
            }
        }
        if let Some(k0) = self.k0 {
            if !k0.is_finite() || k0 < 0.0 {
                return Err(TensoLythError::Model(
                    "initial K0 must be finite and >= 0".into(),
                ));
            }
        }
        self.water.validate()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum NonlinearMethod {
    #[serde(rename = "NR")]
    NewtonRaphson,
    #[serde(rename = "mNR")]
    ModifiedNewton,
    #[serde(rename = "hybrid")]
    Hybrid,
    #[serde(rename = "initial")]
    InitialStiffness,
}

impl Default for NonlinearMethod {
    fn default() -> Self {
        Self::NewtonRaphson
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GaussOrder {
    /// 2 x 2 points in `Q8`, which keeps it from locking when the volume cannot change.
    Reduced,
    Default,
    High,
}

impl Default for GaussOrder {
    fn default() -> Self {
        Self::Default
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SolverSettings {
    #[serde(default)]
    pub gauss_order: GaussOrder,
    #[serde(default)]
    pub method: NonlinearMethod,
    #[serde(default = "default_max_iter")]
    pub max_iter: usize,
    #[serde(default = "default_tol")]
    pub tol_force: f64,
    #[serde(default = "default_tol")]
    pub tol_energy: f64,
    #[serde(default = "default_dlam0")]
    pub dlam0: f64,
    #[serde(default = "default_dlam_min")]
    pub dlam_min: f64,
    #[serde(default = "default_dlam_max")]
    pub dlam_max: f64,
    #[serde(default = "default_fast_iter")]
    pub fast_iter: usize,
    #[serde(default)]
    pub line_search: bool,
    #[serde(default = "default_hybrid_ratio")]
    pub hybrid_ratio: f64,
    #[serde(default)]
    pub apex_stiffness_ratio: f64,
    /// Solve undrained stages with pore pressures at the nodes as unknowns. Without it, `T3`
    /// elements are far too stiff there.
    #[serde(default)]
    pub mixed_undrained: bool,
}

fn default_max_iter() -> usize {
    30
}
fn default_tol() -> f64 {
    1e-3
}
fn default_dlam0() -> f64 {
    0.1
}
fn default_dlam_min() -> f64 {
    1e-4
}
fn default_dlam_max() -> f64 {
    0.5
}
fn default_fast_iter() -> usize {
    4
}
fn default_hybrid_ratio() -> f64 {
    0.5
}

impl Default for SolverSettings {
    fn default() -> Self {
        Self {
            gauss_order: GaussOrder::Default,
            method: NonlinearMethod::NewtonRaphson,
            max_iter: 30,
            tol_force: 1e-3,
            tol_energy: 1e-3,
            dlam0: 0.1,
            dlam_min: 1e-4,
            dlam_max: 0.5,
            fast_iter: 4,
            line_search: false,
            hybrid_ratio: 0.5,
            apex_stiffness_ratio: 0.0,
            mixed_undrained: false,
        }
    }
}

impl SolverSettings {
    /// Complete validation of solver settings (fixes audit finding #5).
    pub fn validate(&self) -> Result<()> {
        if self.max_iter == 0 {
            return Err(TensoLythError::Model("max_iter must be >= 1".into()));
        }
        if !self.tol_force.is_finite() || self.tol_force <= 0.0 {
            return Err(TensoLythError::Model("tol_force must be finite and > 0".into()));
        }
        if !self.tol_energy.is_finite() || self.tol_energy <= 0.0 {
            return Err(TensoLythError::Model("tol_energy must be finite and > 0".into()));
        }
        if !self.dlam_min.is_finite()
            || !self.dlam0.is_finite()
            || !self.dlam_max.is_finite()
            || !(0.0 < self.dlam_min
                && self.dlam_min <= self.dlam0
                && self.dlam0 <= self.dlam_max
                && self.dlam_max <= 1.0)
        {
            return Err(TensoLythError::Model(
                "require 0 < dlam_min <= dlam0 <= dlam_max <= 1".into(),
            ));
        }
        if self.fast_iter == 0 {
            return Err(TensoLythError::Model("fast_iter must be >= 1".into()));
        }
        if !self.hybrid_ratio.is_finite() || !(0.0 < self.hybrid_ratio && self.hybrid_ratio <= 1.0)
        {
            return Err(TensoLythError::Model(
                "hybrid_ratio must be in (0, 1]".into(),
            ));
        }
        if !self.apex_stiffness_ratio.is_finite()
            || !(0.0..=1.0).contains(&self.apex_stiffness_ratio)
        {
            return Err(TensoLythError::Model(
                "apex_stiffness_ratio must be in [0, 1]".into(),
            ));
        }
        Ok(())
    }
}
