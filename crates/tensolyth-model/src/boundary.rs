//! Boundary conditions, loads, and groundwater conditions (L1).

use serde::{Deserialize, Serialize};
use tensolyth_core::{Result, TensoLythError};

/// Direction in which a support holds its nodes, if not along the axes. They slide across it.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Roller {
    /// Counterclockwise from the x axis [deg].
    Along(f64),
    /// Across the surface that the nodes lie on.
    Normal,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Fixity {
    pub node_set: String,
    pub ux: bool,
    pub uy: bool,
    #[serde(default)]
    pub rz: bool,
    /// Holds one oblique direction. `ux` and `uy` are off then.
    #[serde(default)]
    pub roller: Option<Roller>,
}

impl Fixity {
    pub fn new(node_set: impl Into<String>, ux: bool, uy: bool) -> Self {
        Self { node_set: node_set.into(), ux, uy, rz: false, roller: None }
    }

    pub fn sliding(node_set: impl Into<String>, roller: Roller) -> Self {
        Self { roller: Some(roller), ..Self::new(node_set, false, false) }
    }

    pub fn validate(&self) -> Result<()> {
        let turned = matches!(self.roller, Some(Roller::Along(angle)) if !angle.is_finite());
        if turned || self.roller.is_some() && (self.ux || self.uy) {
            return Err(TensoLythError::Model(format!(
                "support '{}': an oblique roller needs a finite angle and holds neither x nor y",
                self.node_set
            )));
        }
        Ok(())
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

/// Springs between the ground or a structure and a fixed base. They are free of force where they
/// are installed.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Spring {
    pub name: String,
    pub place: SpringPlace,
    /// At nodes along x and y [kN/m per metre out of plane]; for a bed across the surface and along
    /// it [kPa/m].
    pub stiffness: [f64; 2],
    /// A bed that lets go where the surface moves away from it.
    #[serde(default)]
    pub compression_only: bool,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SpringPlace {
    /// One spring at each node of a set.
    Nodes(String),
    /// Winkler bed along an edge set.
    Bed(String),
}

impl SpringPlace {
    /// Name of the node or edge set.
    pub fn set(&self) -> &str {
        match self {
            Self::Nodes(set) | Self::Bed(set) => set,
        }
    }
}

impl Spring {
    pub fn validate(&self) -> Result<()> {
        let sound = self.stiffness.iter().all(|k| k.is_finite() && *k >= 0.0)
            && self.stiffness != [0.0; 2]
            && !self.name.trim().is_empty();
        if !sound || self.compression_only && !matches!(self.place, SpringPlace::Bed(_)) {
            return Err(TensoLythError::Model(format!(
                "spring '{}': needs a name and a stiffness that is not negative, and only a bed can \
                 be limited to compression",
                self.name
            )));
        }
        Ok(())
    }
}

/// How a load changes along an axis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LoadProfile {
    /// Over the height instead of along x.
    #[serde(default)]
    pub vertical: bool,
    /// `[coordinate, factor]` with increasing coordinates. The factor is linear in between and
    /// stays the same beyond the ends.
    pub points: Vec<[f64; 2]>,
}

impl LoadProfile {
    pub fn factor(&self, p: [f64; 2]) -> f64 {
        interpolate(&self.points, p[usize::from(self.vertical)]).unwrap_or(1.0)
    }
}

/// Value at `x` on a line through points with increasing `x`, constant beyond its ends.
pub fn interpolate(points: &[[f64; 2]], x: f64) -> Option<f64> {
    let (first, last) = (points.first()?, points.last()?);
    if x <= first[0] {
        return Some(first[1]);
    }
    if x >= last[0] {
        return Some(last[1]);
    }
    let i = points.partition_point(|p| p[0] < x);
    let (a, b) = (points[i - 1], points[i]);
    Some(a[1] + (x - a[0]) / (b[0] - a[0]) * (b[1] - a[1]))
}

pub(crate) fn is_increasing(points: &[[f64; 2]]) -> bool {
    points.iter().flatten().all(|v| v.is_finite()) && points.windows(2).all(|w| w[0][0] < w[1][0])
}

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct EdgeLoad {
    pub edge_set: String,
    /// Pressure [kPa], positive pushes into the material.
    #[serde(default)]
    pub qn: f64,
    /// Tangential traction [kPa].
    #[serde(default)]
    pub qt: f64,
    /// Traction along x and y whatever way the surface faces, per area of the surface [kPa].
    #[serde(default)]
    pub q: [f64; 2],
    /// Triangular, trapezoidal, and depth-dependent loads. `None` for a uniform one.
    #[serde(default)]
    pub profile: Option<LoadProfile>,
}

impl EdgeLoad {
    pub fn validate(&self) -> Result<()> {
        let finite = [self.qn, self.qt, self.q[0], self.q[1]].iter().all(|v| v.is_finite());
        let profile = |p: &LoadProfile| !p.points.is_empty() && is_increasing(&p.points);
        if finite && self.profile.as_ref().is_none_or(profile) {
            return Ok(());
        }
        Err(TensoLythError::Model(format!(
            "load on '{}': values must be finite and the coordinates of a profile must increase",
            self.edge_set
        )))
    }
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

/// Pore pressure of one material, in place of what the stage's water gives it. Water in front of
/// free surfaces and in interfaces still follows from the stage's water.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PoreRule {
    Dry,
    /// Own piezometric line.
    Line {
        polyline: Vec<[f64; 2]>,
        /// Pressure over that of water standing up to the line (`Hu`). `None` takes the squared
        /// cosine of the slope of the line, as for flow along it.
        #[serde(default)]
        hu: Option<f64>,
    },
    /// Share of the weight of the ground above (`Ru`).
    Overburden {
        ru: f64,
    },
    /// Measured or computed elsewhere: `[x, y, p]` with the pressure in kPa.
    Grid {
        points: Vec<[f64; 3]>,
    },
}

impl PoreRule {
    pub fn validate(&self) -> Result<()> {
        let sound = match self {
            Self::Dry => true,
            Self::Line { polyline, hu } => {
                !polyline.is_empty()
                    && is_increasing(polyline)
                    && hu.is_none_or(|h| (0.0..=1.0).contains(&h))
            }
            Self::Overburden { ru } => (0.0..=1.0).contains(ru),
            Self::Grid { points } => {
                !points.is_empty() && points.iter().flatten().all(|v| v.is_finite())
            }
        };
        if sound {
            return Ok(());
        }
        Err(TensoLythError::Model(
            "pore pressure of a material: Hu and Ru must be from 0 to 1, a line needs points with \
             increasing x, and a grid needs points"
                .into(),
        ))
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "mode", rename_all = "snake_case")]
#[derive(Default)]
pub enum WaterCondition {
    #[default]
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

impl WaterCondition {
    pub fn piezo(mut points: Vec<[f64; 2]>) -> Result<Self> {
        if points.is_empty() {
            return Err(TensoLythError::Model("piezo_line requires at least one point".into()));
        }
        for p in &points {
            if !p[0].is_finite() || !p[1].is_finite() {
                return Err(TensoLythError::Model("piezo_line points must be finite".into()));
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
        let w = Self::Seepage { head_bcs, flux_bcs, seepage_faces };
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
            Self::Seepage { head_bcs, flux_bcs, seepage_faces } => {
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
