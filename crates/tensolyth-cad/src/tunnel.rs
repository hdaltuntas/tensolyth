//! NATM horseshoe / circular tunnel section designer and radial rock-bolt pattern generator.

use serde::{Deserialize, Serialize};
use tensolyth_core::{Result, TensoLythError};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TunnelShape {
    Natm,
    Circle,
}

/// Parametric NATM or circular tunnel section about springline center `(cx, cy)`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TunnelSection {
    pub name: String,
    pub shape: TunnelShape,
    pub center: [f64; 2],
    pub radius: f64,
    pub wall_radius: f64,
    pub wall_height: f64,
    pub invert_depth: f64,
    /// Number of excavation parts: 1 (full face), 2 (heading + bench), 3 (heading + bench + invert).
    pub parts: u8,
    pub heading_level: f64,
    pub invert_level: f64,
    pub segments: usize,
}

impl Default for TunnelSection {
    fn default() -> Self {
        Self {
            name: "NATM".into(),
            shape: TunnelShape::Natm,
            center: [0.0, -15.0],
            radius: 5.0,
            wall_radius: 9.0,
            wall_height: 2.0,
            invert_depth: 1.2,
            parts: 1,
            heading_level: 0.0,
            invert_level: -2.0,
            segments: 36,
        }
    }
}

impl TunnelSection {
    pub fn validate(&self) -> Result<()> {
        if !self.radius.is_finite()
            || self.radius <= 0.0
            || !(1..=3).contains(&self.parts)
            || !(12..=400).contains(&self.segments)
        {
            return Err(TensoLythError::Cad(
                "TunnelSection: radius > 0, parts in 1..=3, segments in 12..=400 required".into(),
            ));
        }
        if self.shape == TunnelShape::Natm {
            if self.wall_radius < self.radius
                || !(0.0 <= self.wall_height && self.wall_height < self.wall_radius)
                || self.invert_depth < 0.0
            {
                return Err(TensoLythError::Cad(
                    "TunnelSection: invalid NATM wall_radius / wall_height / invert_depth".into(),
                ));
            }
            let xb = (self.radius - self.wall_radius)
                + (self.wall_radius * self.wall_radius - self.wall_height * self.wall_height).sqrt();
            if xb <= 1e-9 {
                return Err(TensoLythError::Cad(
                    "TunnelSection: side walls meet or cross".into(),
                ));
            }
        }
        Ok(())
    }

    /// Generate closed CCW polygon vertices in world coordinates.
    pub fn outline(&self) -> Result<Vec<[f64; 2]>> {
        self.validate()?;
        let [ox, oy] = self.center;
        let r = self.radius;
        if self.shape == TunnelShape::Circle {
            let n = self.segments;
            return Ok((0..n)
                .map(|i| {
                    let a = 2.0 * std::f64::consts::PI * (i as f64) / (n as f64);
                    [ox + r * a.cos(), oy + r * a.sin()]
                })
                .collect());
        }

        let r2 = self.wall_radius;
        let h = self.wall_height;
        let d = self.invert_depth;
        let cx = r - r2;
        let t_end = if h > 0.0 { -(h / r2).asin() } else { 0.0 };
        let xb = cx + r2 * t_end.cos();

        let n_crown = (self.segments / 2).max(8);
        let ds = (std::f64::consts::PI * r) / (n_crown as f64);
        let count = |len: f64| ((len / ds).ceil() as usize).max(1);

        let mut pts = Vec::new();
        // 1. Crown arc: right springline (0) -> left springline (pi).
        for i in 0..n_crown {
            let a = std::f64::consts::PI * (i as f64) / (n_crown as f64);
            pts.push([ox + r * a.cos(), oy + r * a.sin()]);
        }
        // 2. Left wall: springline -> left foot.
        if h > 0.0 {
            let nw = count(r2 * t_end.abs());
            for i in 0..nw {
                let t = t_end * (i as f64) / (nw as f64);
                pts.push([ox - (cx + r2 * t.cos()), oy + r2 * t.sin()]);
            }
        }
        // 3. Invert arc: left foot -> right foot.
        if d > 1e-9 {
            let ri = (xb * xb + d * d) / (2.0 * d);
            let yc = -h - d + ri;
            let a0 = (-h - yc).atan2(-xb);
            let mut a1 = (-h - yc).atan2(xb);
            if a1 <= a0 {
                a1 += 2.0 * std::f64::consts::PI;
            }
            let ni = count(ri * (a1 - a0));
            for i in 0..ni {
                let a = a0 + (a1 - a0) * (i as f64) / (ni as f64);
                pts.push([ox + ri * a.cos(), oy + yc + ri * a.sin()]);
            }
        } else {
            pts.push([ox - xb, oy - h]);
        }
        // 4. Right wall: right foot -> right springline.
        if h > 0.0 {
            let nw = count(r2 * t_end.abs());
            for i in 0..nw {
                let t = t_end * (1.0 - (i as f64) / (nw as f64));
                pts.push([ox + (cx + r2 * t.cos()), oy + r2 * t.sin()]);
            }
        }
        Ok(pts)
    }

    /// Generate radial rock bolts around the crown/walls of the tunnel outline.
    pub fn radial_bolts(
        &self,
        length: f64,
        spacing: f64,
        min_y_rel: f64,
    ) -> Result<Vec<([f64; 2], [f64; 2])>> {
        let outline = self.outline()?;
        let [ox, oy] = self.center;
        let mut bolts = Vec::new();
        let mut acc = 0.0_f64;
        let mut next_s = 0.5 * spacing;

        for i in 0..outline.len() {
            let a = outline[i];
            let b = outline[(i + 1) % outline.len()];
            let dx = b[0] - a[0];
            let dy = b[1] - a[1];
            let l = dx.hypot(dy);
            if l < 1e-12 {
                continue;
            }
            // Outward normal from CCW tunnel outline (points INTO the rock mass).
            // Wait: for a CCW loop, right-hand normal `[dy, -dx] / l` points outward from the tunnel interior!
            let nx = dy / l;
            let ny = -dx / l;
            while next_s <= acc + l {
                let t = (next_s - acc) / l;
                let head = [a[0] + t * dx, a[1] + t * dy];
                if head[1] - oy >= min_y_rel {
                    let anchor = [head[0] + length * nx, head[1] + length * ny];
                    bolts.push((head, anchor));
                }
                next_s += spacing;
            }
            acc += l;
        }
        let _ = ox;
        Ok(bolts)
    }
}
