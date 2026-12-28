//! Element size fields for graded unstructured meshing (`ConstantSize`, `DistanceSize`,
//! `RefinementZone`, `MinSize`).

use serde::{Deserialize, Serialize};
use tensolyth_core::{Result, TensoLythError};

/// Spatial element size field `h(x, y)`.
pub trait SizeField: Send + Sync {
    fn size_at(&self, x: f64, y: f64) -> f64;
    fn min_size(&self) -> f64;
    fn max_size(&self) -> f64;
}

/// Uniform target element size.
#[derive(Debug, Clone, Copy)]
pub struct ConstantSize(pub f64);

impl SizeField for ConstantSize {
    fn size_at(&self, _x: f64, _y: f64) -> f64 {
        self.0
    }
    fn min_size(&self) -> f64 {
        self.0
    }
    fn max_size(&self) -> f64 {
        self.0
    }
}

/// Graded size field away from polylines and points:
/// `h(d) = min(h_max, h_min + (growth - 1.0) * d)`.
#[derive(Debug, Clone)]
pub struct DistanceSize {
    pub h_min: f64,
    pub h_max: f64,
    pub growth: f64,
    pub segments: Vec<([f64; 2], [f64; 2])>,
    pub points: Vec<[f64; 2]>,
}

impl DistanceSize {
    pub fn new(
        h_min: f64,
        h_max: f64,
        growth: f64,
        lines: &[(&[[f64; 2]], bool)],
        points: Vec<[f64; 2]>,
    ) -> Result<Self> {
        if !h_min.is_finite() || !h_max.is_finite() || !(0.0 < h_min && h_min <= h_max) {
            return Err(TensoLythError::Mesh("DistanceSize requires 0 < h_min <= h_max".into()));
        }
        if !growth.is_finite() || growth < 1.0 {
            return Err(TensoLythError::Mesh("DistanceSize requires growth >= 1.0".into()));
        }
        let mut segments = Vec::new();
        for &(pts, closed) in lines {
            if pts.iter().any(|p| !p[0].is_finite() || !p[1].is_finite()) {
                return Err(TensoLythError::Mesh(
                    "DistanceSize line coordinates must be finite".into(),
                ));
            }
            if pts.len() < 2 {
                continue;
            }
            for w in pts.windows(2) {
                segments.push((w[0], w[1]));
            }
            if closed && pts.len() >= 3 {
                segments.push((pts[pts.len() - 1], pts[0]));
            }
        }
        if points.iter().any(|p| !p[0].is_finite() || !p[1].is_finite()) {
            return Err(TensoLythError::Mesh(
                "DistanceSize point coordinates must be finite".into(),
            ));
        }
        if segments.is_empty() && points.is_empty() {
            return Err(TensoLythError::Mesh(
                "DistanceSize requires at least one line or point".into(),
            ));
        }
        Ok(Self { h_min, h_max, growth, segments, points })
    }

    pub fn distance(&self, x: f64, y: f64) -> f64 {
        let mut d2 = f64::INFINITY;
        for &(a, b) in &self.segments {
            let abx = b[0] - a[0];
            let aby = b[1] - a[1];
            let l2 = (abx * abx + aby * aby).max(1e-300);
            let t = (((x - a[0]) * abx + (y - a[1]) * aby) / l2).clamp(0.0, 1.0);
            let dx = x - (a[0] + t * abx);
            let dy = y - (a[1] + t * aby);
            d2 = d2.min(dx * dx + dy * dy);
        }
        for &p in &self.points {
            let dx = x - p[0];
            let dy = y - p[1];
            d2 = d2.min(dx * dx + dy * dy);
        }
        d2.sqrt()
    }
}

impl SizeField for DistanceSize {
    fn size_at(&self, x: f64, y: f64) -> f64 {
        let d = self.distance(x, y);
        (self.h_min + (self.growth - 1.0) * d).min(self.h_max)
    }
    fn min_size(&self) -> f64 {
        self.h_min
    }
    fn max_size(&self) -> f64 {
        self.h_max
    }
}

/// Circular local mesh refinement zone used in CAD and graded meshing.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RefinementZone {
    pub name: String,
    pub center: [f64; 2],
    pub radius: f64,
    pub h_local: f64,
}

impl RefinementZone {
    pub fn size_at(&self, x: f64, y: f64, h_bg: f64) -> f64 {
        if !self.center[0].is_finite()
            || !self.center[1].is_finite()
            || !self.radius.is_finite()
            || !(self.radius >= 0.0)
            || !self.h_local.is_finite()
            || !(self.h_local > 0.0)
        {
            return h_bg;
        }
        let d = (x - self.center[0]).hypot(y - self.center[1]);
        if d <= self.radius {
            self.h_local.min(h_bg)
        } else {
            let excess = d - self.radius;
            (self.h_local + 0.35 * excess).min(h_bg)
        }
    }
}

/// Pointwise minimum of a base size field and any number of circular refinement zones.
pub struct CompositeSize {
    pub base: Box<dyn SizeField>,
    pub zones: Vec<RefinementZone>,
}

impl SizeField for CompositeSize {
    fn size_at(&self, x: f64, y: f64) -> f64 {
        let mut h = self.base.size_at(x, y);
        for z in &self.zones {
            h = h.min(z.size_at(x, y, h));
        }
        h
    }
    fn min_size(&self) -> f64 {
        let mut m = self.base.min_size();
        for z in &self.zones {
            if z.h_local.is_finite()
                && z.h_local > 0.0
                && z.radius.is_finite()
                && z.radius >= 0.0
                && z.center[0].is_finite()
                && z.center[1].is_finite()
            {
                m = m.min(z.h_local);
            }
        }
        m
    }
    fn max_size(&self) -> f64 {
        self.base.max_size()
    }
}
