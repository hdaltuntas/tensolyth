//! Boundary conditions, loads, and groundwater conditions (L1).

use serde::{Deserialize, Serialize};
use tensolyth_core::{Result, TensoLythError};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Fixity {
    pub node_set: String,
    pub ux: bool,
    pub uy: bool,
    #[serde(default)]
    pub rz: bool,
}

impl Fixity {
    pub fn new(node_set: impl Into<String>, ux: bool, uy: bool) -> Self {
        Self {
            node_set: node_set.into(),
            ux,
            uy,
            rz: false,
        }
    }

    pub fn with_rz(mut self, rz: bool) -> Self {
        self.rz = rz;
        self
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Displacement {
    pub node_set: String,
    #[serde(default)]
    pub ux: Option<f64>,
    #[serde(default)]
    pub uy: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EdgeLoad {
    pub edge_set: String,
    /// Pressure [kPa], positive pushes into the material.
    #[serde(default)]
    pub qn: f64,
    /// Tangential traction [kPa].
    #[serde(default)]
    pub qt: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PointLoad {
    pub node: usize,
    /// Where the load acts, if it was placed at a position. A new mesh finds its node from this.
    #[serde(default)]
    pub at: Option<[f64; 2]>,
    #[serde(default)]
    pub fx: f64,
    #[serde(default)]
    pub fy: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum StageLoad {
    Edge(EdgeLoad),
    Point(PointLoad),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeadBC {
    pub node_set: String,
    pub head: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FluxBC {
    pub edge_set: String,
    pub q: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "mode", rename_all = "snake_case")]
pub enum WaterCondition {
    None,
    PiezoLine {
        /// Sorted `[x, h]` vertices with strictly increasing `x`.
        polyline: Vec<[f64; 2]>,
    },
    Seepage {
        #[serde(default)]
        head_bcs: Vec<HeadBC>,
        #[serde(default)]
        flux_bcs: Vec<FluxBC>,
        #[serde(default)]
        seepage_faces: Vec<String>,
    },
}

impl Default for WaterCondition {
    fn default() -> Self {
        Self::None
    }
}

impl WaterCondition {
    pub fn piezo(mut points: Vec<[f64; 2]>) -> Result<Self> {
        if points.is_empty() {
            return Err(TensoLythError::Model(
                "piezo_line requires at least one point".into(),
            ));
        }
        for p in &points {
            if !p[0].is_finite() || !p[1].is_finite() {
                return Err(TensoLythError::Model(
                    "piezo_line points must be finite".into(),
                ));
            }
        }
        points.sort_by(|a, b| a[0].total_cmp(&b[0]));
        for w in points.windows(2) {
            if w[1][0] <= w[0][0] {
                return Err(TensoLythError::Model(
                    "piezo_line x coordinates must be distinct".into(),
                ));
            }
        }
        Ok(Self::PiezoLine { polyline: points })
    }

    pub fn seepage(
        head_bcs: Vec<HeadBC>,
        flux_bcs: Vec<FluxBC>,
        seepage_faces: Vec<String>,
    ) -> Result<Self> {
        let w = Self::Seepage {
            head_bcs,
            flux_bcs,
            seepage_faces,
        };
        w.validate()?;
        Ok(w)
    }

    /// Evaluate piezometric head `h(x)` (`-inf` when dry).
    pub fn head_at(&self, x: f64) -> f64 {
        match self {
            Self::PiezoLine { polyline } if !polyline.is_empty() => {
                if polyline.len() == 1 || x <= polyline[0][0] {
                    return polyline[0][1];
                }
                let last = polyline.len() - 1;
                if x >= polyline[last][0] {
                    return polyline[last][1];
                }
                let idx = polyline.partition_point(|p| p[0] < x);
                let p0 = polyline[idx - 1];
                let p1 = polyline[idx];
                let t = (x - p0[0]) / (p1[0] - p0[0]);
                p0[1] + t * (p1[1] - p0[1])
            }
            _ => f64::NEG_INFINITY,
        }
    }

    pub fn validate(&self) -> Result<()> {
        match self {
            Self::None => Ok(()),
            Self::PiezoLine { polyline } => {
                if polyline.is_empty() {
                    return Err(TensoLythError::Model(
                        "piezo_line requires at least one point".into(),
                    ));
                }
                for p in polyline {
                    if !p[0].is_finite() || !p[1].is_finite() {
                        return Err(TensoLythError::Model(
                            "piezo_line coordinates must be finite".into(),
                        ));
                    }
                }
                for w in polyline.windows(2) {
                    if w[1][0] <= w[0][0] {
                        return Err(TensoLythError::Model(
                            "piezo_line x coordinates must be strictly increasing".into(),
                        ));
                    }
                }
                Ok(())
            }
            Self::Seepage {
                head_bcs,
                flux_bcs,
                seepage_faces,
            } => {
                if head_bcs.is_empty() && seepage_faces.is_empty() {
                    return Err(TensoLythError::Model(
                        "seepage water condition requires head_bcs or seepage_faces".into(),
                    ));
                }
                for h in head_bcs {
                    if !h.head.is_finite() {
                        return Err(TensoLythError::Model(
                            "prescribed heads must be finite".into(),
                        ));
                    }
                }
                for f in flux_bcs {
                    if !f.q.is_finite() {
                        return Err(TensoLythError::Model(
                            "prescribed fluxes must be finite".into(),
                        ));
                    }
                }
                Ok(())
            }
        }
    }
}
