//! NATM horseshoe / circular tunnel section designer and radial rock-bolt pattern generator.

use serde::{Deserialize, Serialize};
use tensolyth_core::{Result, TensoLythError};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TunnelShape {
    Natm,
    Circle,
}

/// One step of a tunnel excavated in parts.
#[derive(Debug, Clone, PartialEq)]
pub struct TunnelPart {
    /// `heading`, `bench`, or `invert`; empty if the tunnel is excavated at once.
    pub name: &'static str,
    /// Counterclockwise outline of the part.
    pub outline: Vec<[f64; 2]>,
    /// Where the part borders on the ground around the tunnel, counterclockwise along the tunnel.
    /// Closed if the first and last points are equal.
    pub perimeter: Vec<Vec<[f64; 2]>>,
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
    /// Floor of the heading relative to the center [m], used with 2 or 3 parts.
    pub heading_level: f64,
    /// Floor of the bench relative to the center [m], used with 3 parts.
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
                + (self.wall_radius * self.wall_radius - self.wall_height * self.wall_height)
                    .sqrt();
            if xb <= 1e-9 {
                return Err(TensoLythError::Cad("TunnelSection: side walls meet or cross".into()));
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

    /// Excavation parts from top to bottom.
    pub fn excavation_parts(&self) -> Result<Vec<TunnelPart>> {
        let mut outline = self.outline()?;
        let height_range = |pts: &[[f64; 2]]| {
            pts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p[1]), hi.max(p[1]))
            })
        };
        let (floor, crown) = height_range(&outline);
        let (names, levels): (&[&'static str], Vec<f64>) = match self.parts {
            1 => (&[""], vec![]),
            2 => (&["heading", "bench"], vec![self.heading_level]),
            _ => (&["heading", "bench", "invert"], vec![self.heading_level, self.invert_level]),
        };
        // Floors between crown and invert, each part at least a sliver high.
        let mut limits = vec![crown];
        limits.extend(levels.iter().map(|l| self.center[1] + l));
        limits.push(floor);
        let least = 0.02 * (crown - floor);
        if !limits.windows(2).all(|w| w[0] - w[1] >= least) {
            return Err(TensoLythError::Cad(format!(
                "the part levels must go down from the crown ({:.2}) to the invert ({:.2})",
                crown - self.center[1],
                floor - self.center[1]
            )));
        }

        let tol = 1e-6 * self.radius;
        for &level in &limits[1..limits.len() - 1] {
            outline = cut_at_level(&outline, level, tol);
        }
        let n = outline.len();
        let last = names.len() - 1;
        let parts = names.iter().zip(limits.windows(2)).enumerate().map(|(k, (&name, w))| {
            let (hi, lo) = (w[0], w[1]);
            // Level edges at the crown and the floor belong to the first and the last part.
            let borders = |i: usize| {
                let mid = 0.5 * (outline[i % n][1] + outline[(i + 1) % n][1]);
                (k == last || lo < mid) && (k == 0 || mid < hi)
            };
            let start = (0..n).find(|&i| borders(i) && !borders(i + n - 1));
            let mut perimeter: Vec<Vec<[f64; 2]>> = Vec::new();
            // Without a start, the part takes the whole outline.
            let first = start.unwrap_or(0);
            for i in first..first + n {
                if !borders(i) && start.is_some() {
                    continue;
                }
                if i == first || (start.is_some() && !borders(i + n - 1)) {
                    perimeter.push(vec![outline[i % n]]);
                }
                if let Some(run) = perimeter.last_mut() {
                    run.push(outline[(i + 1) % n]);
                }
            }
            TunnelPart {
                name,
                outline: outline
                    .iter()
                    .copied()
                    .filter(|p| lo - tol <= p[1] && p[1] <= hi + tol)
                    .collect(),
                perimeter,
            }
        });
        Ok(parts.collect())
    }

    /// Generate radial rock bolts around the crown/walls of the tunnel outline.
    pub fn radial_bolts(
        &self,
        length: f64,
        spacing: f64,
        min_y_rel: f64,
    ) -> Result<Vec<([f64; 2], [f64; 2])>> {
        if !(spacing.is_finite() && spacing > 0.0 && length.is_finite() && length > 0.0) {
            return Err(TensoLythError::Cad("radial bolts need a length and a spacing".into()));
        }
        let outline = self.outline()?;
        let oy = self.center[1];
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
            // The outline runs counterclockwise, so the normal on its right points into the rock.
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
        Ok(bolts)
    }
}

/// Add vertices to a closed polygon where it crosses a level.
fn cut_at_level(outline: &[[f64; 2]], level: f64, tol: f64) -> Vec<[f64; 2]> {
    let mut out = Vec::with_capacity(outline.len() + 2);
    for (i, &a) in outline.iter().enumerate() {
        let b = outline[(i + 1) % outline.len()];
        out.push(a);
        let (da, db) = (a[1] - level, b[1] - level);
        if da.abs() > tol && db.abs() > tol && da * db < 0.0 {
            let t = da / (da - db);
            out.push([a[0] + t * (b[0] - a[0]), level]);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn radial_bolts_need_a_length_and_a_spacing() {
        let tunnel = TunnelSection::default();
        assert!(tunnel.radial_bolts(3.0, 1.5, 0.0).unwrap().len() > 5);
        for (length, spacing) in [(3.0, 0.0), (3.0, -1.0), (3.0, f64::NAN), (0.0, 1.5)] {
            assert!(tunnel.radial_bolts(length, spacing, 0.0).is_err());
        }
    }

    #[test]
    fn parts_leave_no_gap_whatever_the_segments() {
        let length = |line: &[[f64; 2]]| -> f64 {
            line.windows(2).map(|w| (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1])).sum()
        };
        let shapes =
            [(TunnelShape::Natm, 1.2), (TunnelShape::Natm, 0.0), (TunnelShape::Circle, 1.2)];
        for (shape, invert_depth) in shapes {
            for (parts, segments) in (1..=3).flat_map(|p| (12..=120).map(move |s| (p, s))) {
                let section = TunnelSection {
                    shape,
                    invert_depth,
                    parts,
                    segments,
                    heading_level: 0.5,
                    invert_level: -1.0,
                    ..TunnelSection::default()
                };
                let mut outline = section.outline().unwrap();
                outline.push(outline[0]);
                let pieces = section.excavation_parts().unwrap();
                let covered: f64 =
                    pieces.iter().flat_map(|p| &p.perimeter).map(|l| length(l)).sum();
                let whole = length(&outline);
                assert!(
                    (covered - whole).abs() < 1e-9 * whole,
                    "{shape:?}, {parts} parts, {segments} segments: {covered} of {whole} m"
                );
                let runs: Vec<usize> = pieces.iter().map(|p| p.perimeter.len()).collect();
                let expected: &[usize] = [&[1][..], &[1, 1], &[1, 2, 1]][usize::from(parts) - 1];
                assert_eq!(runs, expected);
            }
        }
    }
}
