//! Object snaps: places of the drawing that a click near them should hit exactly.

use crate::geom::{closest, crossing, dist, off, Segment};
use crate::Drawing;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SnapKind {
    Endpoint,
    Intersection,
    Midpoint,
    Perpendicular,
    Nearest,
}

impl SnapKind {
    pub const ALL: [Self; 5] = [
        Self::Endpoint,
        Self::Intersection,
        Self::Midpoint,
        Self::Perpendicular,
        Self::Nearest,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Endpoint => "Endpoint",
            Self::Intersection => "Intersection",
            Self::Midpoint => "Midpoint",
            Self::Perpendicular => "Perpendicular",
            Self::Nearest => "Nearest on edge",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SnapPoint {
    pub at: [f64; 2],
    pub kind: SnapKind,
}

/// What to snap to around the cursor.
#[derive(Debug, Clone, Copy)]
pub struct SnapQuery<'a> {
    pub at: [f64; 2],
    pub tolerance: f64,
    pub modes: &'a [SnapKind],
    /// Start of the line being drawn, for perpendiculars.
    pub from: Option<[f64; 2]>,
    /// Further endpoint: where the polygon being drawn began.
    pub start: Option<[f64; 2]>,
    /// Point being dragged. Edges ending there move along, so they are no targets.
    pub dragged: Option<[f64; 2]>,
}

impl Drawing {
    /// Straight pieces of all visible regions, lines, and bolts.
    fn visible_segments(&self) -> Vec<Segment> {
        let mut out = Vec::new();
        for r in self.regions.iter().filter(|r| r.visible) {
            let next = r.vertices.iter().cycle().skip(1);
            out.extend(r.vertices.iter().zip(next).map(|(&a, &b)| [a, b]));
        }
        for l in self.lines.iter().filter(|l| l.visible) {
            out.extend(l.vertices.windows(2).map(|w| [w[0], w[1]]));
        }
        out.extend(self.bolts.iter().filter(|b| b.visible).map(|b| [b.head, b.anchor]));
        out
    }

    fn segments_near(&self, q: &SnapQuery) -> Vec<Segment> {
        let mut near = self.visible_segments();
        near.retain(|s| off(*s, q.at) <= q.tolerance && !q.dragged.is_some_and(|d| s.contains(&d)));
        near
    }

    /// Closest distinct point of the drawing within the tolerance.
    pub fn snap_to_point(&self, q: &SnapQuery) -> Option<SnapPoint> {
        let near = self.segments_near(q);
        let mut found: Vec<SnapPoint> = Vec::new();
        let mut add = |at: [f64; 2], kind: SnapKind| {
            if q.modes.contains(&kind) && dist(at, q.at) <= q.tolerance {
                found.push(SnapPoint { at, kind });
            }
        };
        if let Some(start) = q.start {
            add(start, SnapKind::Endpoint);
        }
        for (i, &s) in near.iter().enumerate() {
            let [a, b] = s;
            add(a, SnapKind::Endpoint);
            add(b, SnapKind::Endpoint);
            add([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])], SnapKind::Midpoint);
            for &other in &near[i + 1..] {
                if let Some(p) = crossing(s, other) {
                    add(p, SnapKind::Intersection);
                }
            }
            if let Some(from) = q.from {
                let foot = closest(s, from);
                // Clamped to an end, the closest point is not a perpendicular one.
                if dist(foot, from) > q.tolerance && foot != a && foot != b {
                    add(foot, SnapKind::Perpendicular);
                }
            }
        }
        // At the same place the simpler kind wins: a corner is also an intersection.
        let rank = |s: &SnapPoint| dist(s.at, q.at) + 1e-6 * q.tolerance * f64::from(s.kind as u8);
        found.into_iter().min_by(|a, b| rank(a).total_cmp(&rank(b)))
    }

    /// Point on the closest edge within the tolerance. With a grid it is where the edge crosses a
    /// grid line, and with `fixed`, an axis and its coordinate, where it has that coordinate.
    pub fn snap_to_edge(
        &self,
        q: &SnapQuery,
        grid: Option<f64>,
        fixed: Option<(usize, f64)>,
    ) -> Option<SnapPoint> {
        if !q.modes.contains(&SnapKind::Nearest) {
            return None;
        }
        let near = self.segments_near(q);
        let s = near.into_iter().min_by(|&a, &b| off(a, q.at).total_cmp(&off(b, q.at)))?;
        let [a, b] = s;
        // Point of the edge where coordinate `k` is `c`.
        let where_is = |k: usize, c: f64| {
            let t = (c - a[k]) / (b[k] - a[k]);
            (0.0..=1.0).contains(&t).then(|| {
                let mut p = [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
                p[k] = c;
                p
            })
        };
        let on_edge = closest(s, q.at);
        let along = usize::from((b[1] - a[1]).abs() > (b[0] - a[0]).abs());
        let on_grid = || {
            let step = grid.filter(|&g| g > 0.0)?;
            where_is(along, (on_edge[along] / step).round() * step)
        };
        let at = match fixed {
            Some((k, c)) if a[k] != b[k] => {
                where_is(k, c).filter(|&p| dist(p, q.at) <= q.tolerance)?
            }
            Some((k, c)) if a[k] != c => return None,
            _ => on_grid().unwrap_or(on_edge),
        };
        Some(SnapPoint {
            at,
            kind: SnapKind::Nearest,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::CadLineKind;

    /// 20 x 10 m block with a wall from (8, 10) to (8, 3) crossed by a sloping layer.
    fn block() -> Drawing {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        d.add_line("wall", vec![[8.0, 10.0], [8.0, 3.0]], CadLineKind::Pile);
        d.add_line("layer", vec![[0.0, 4.0], [20.0, 6.0]], CadLineKind::Split);
        d.add_bolt("bolt", [8.0, 9.0], [14.0, 8.0]);
        d
    }

    fn query(at: [f64; 2]) -> SnapQuery<'static> {
        SnapQuery {
            at,
            tolerance: 0.4,
            modes: &SnapKind::ALL,
            from: None,
            start: None,
            dragged: None,
        }
    }

    fn snap(d: &Drawing, q: SnapQuery) -> Option<([f64; 2], SnapKind)> {
        let round = |v: f64| (v * 1e9).round() / 1e9;
        d.snap_to_point(&q).map(|s| (s.at.map(round), s.kind))
    }

    #[test]
    fn each_kind_is_found() {
        let d = block();
        assert_eq!(snap(&d, query([0.2, 0.1])), Some(([0.0, 0.0], SnapKind::Endpoint)));
        assert_eq!(snap(&d, query([8.1, 9.9])), Some(([8.0, 10.0], SnapKind::Endpoint)));
        assert_eq!(snap(&d, query([13.9, 8.2])), Some(([14.0, 8.0], SnapKind::Endpoint)), "bolt");
        assert_eq!(snap(&d, query([10.1, 0.2])), Some(([10.0, 0.0], SnapKind::Midpoint)));
        assert_eq!(snap(&d, query([8.2, 4.9])), Some(([8.0, 4.8], SnapKind::Intersection)));
        assert_eq!(snap(&d, query([15.0, 9.8])), None);

        let q = query([15.1, 9.8]);
        let from = |p| SnapQuery { from: Some(p), ..q };
        assert_eq!(snap(&d, from([15.0, 8.5])), Some(([15.0, 10.0], SnapKind::Perpendicular)));
        assert_eq!(snap(&d, from([15.0, 10.0])), None, "already on the edge");
        let start = SnapQuery { start: Some([15.0, 9.7]), ..q };
        assert_eq!(snap(&d, start), Some(([15.0, 9.7], SnapKind::Endpoint)));
    }

    #[test]
    fn hidden_dragged_and_disabled_targets_are_ignored() {
        let mut d = block();
        let corner = SnapQuery { dragged: Some([0.0, 0.0]), ..query([0.2, 0.1]) };
        assert_eq!(snap(&d, corner), None);
        let middle_only = SnapQuery { modes: &[SnapKind::Midpoint], ..query([0.2, 0.1]) };
        assert_eq!(snap(&d, middle_only), None);
        assert!(d.snap_to_edge(&middle_only, None, None).is_none());
        d.regions[0].visible = false;
        assert_eq!(snap(&d, query([0.2, 0.1])), None);
    }

    #[test]
    fn edge_points_respect_grid_and_ortho() {
        let d = block();
        let at = |p, grid, fixed| d.snap_to_edge(&query(p), grid, fixed).map(|s| s.at);
        assert_eq!(at([15.3, 9.8], None, None), Some([15.3, 10.0]));
        assert_eq!(at([15.3, 9.8], Some(1.0), None), Some([15.0, 10.0]));
        assert_eq!(at([15.3, 9.8], Some(1.0), Some((0, 15.3))), Some([15.3, 10.0]));
        assert_eq!(at([15.3, 9.8], None, Some((1, 9.8))), None, "parallel to the edge");
        let on_slope = at([15.2, 5.4], Some(1.0), None).unwrap();
        assert!(on_slope[0] == 15.0 && (on_slope[1] - 5.5).abs() < 1e-12);
        assert_eq!(at([15.0, 8.8], None, None), None);
    }
}
