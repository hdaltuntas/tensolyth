//! Pore pressures given by material: own piezometric lines, `Ru`, and values at points.

use crate::elements::BlockGeometry;
use crate::overburden::Overburden;
use crate::pore::pore_pressure;
use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::GAMMA_W;
use tensolyth_model::{interpolate, MaterialSpec, Mesh, PoreRule};

/// Points of a grid that the pressure at a place is fitted to.
const NEIGHBORS: usize = 9;

/// Pressure at a place among scattered points: the plane that fits the nearest ones best, with
/// closer ones counting more. It is exact at the points and wherever the pressure is linear.
fn from_grid(points: &[[f64; 3]], at: [f64; 2]) -> f64 {
    let square = |p: &[f64; 3]| (p[0] - at[0]).powi(2) + (p[1] - at[1]).powi(2);
    let mut near: Vec<(f64, &[f64; 3])> = points.iter().map(|p| (square(p), p)).collect();
    if near.len() > NEIGHBORS {
        near.select_nth_unstable_by(NEIGHBORS - 1, |a, b| a.0.total_cmp(&b.0));
        near.truncate(NEIGHBORS);
    }
    let least = near.iter().map(|n| n.0).fold(f64::INFINITY, f64::min);
    let reach = near.iter().map(|n| n.0).fold(0.0, f64::max).max(1e-30);
    if let Some((_, p)) = near.iter().find(|n| n.0 <= 1e-16 * reach) {
        return p[2];
    }
    // Normal equations for the pressure and its slopes at the place, in units of the reach.
    let scale = reach.sqrt();
    let mut m = [[0.0; 4]; 3];
    let (mut sum, mut weights) = (0.0, 0.0);
    for (d2, p) in &near {
        let w = least / d2;
        let row = [1.0, (p[0] - at[0]) / scale, (p[1] - at[1]) / scale, p[2]];
        for i in 0..3 {
            for j in 0..4 {
                m[i][j] += w * row[i] * row[j];
            }
        }
        sum += w * p[2];
        weights += w;
    }
    let mean = sum / weights;
    // Points along a line do not tell the slope across it.
    for i in 0..3 {
        let pivot = (i..3).max_by(|&a, &b| m[a][i].abs().total_cmp(&m[b][i].abs())).unwrap_or(i);
        m.swap(i, pivot);
        if m[i][i].abs() < 1e-9 * weights {
            return mean;
        }
        for r in 0..3 {
            if r != i {
                let f = m[r][i] / m[i][i];
                for c in i..4 {
                    m[r][c] -= f * m[i][c];
                }
            }
        }
    }
    m[0][3] / m[0][0]
}

/// Slope of a line through points at `x`.
fn slope_at(line: &[[f64; 2]], x: f64) -> f64 {
    let part = line.windows(2).find(|w| w[0][0] <= x && x <= w[1][0]);
    part.map_or(0.0, |w| (w[1][1] - w[0][1]) / (w[1][0] - w[0][0]))
}

/// Whether the ground at a place lies below the water that a rule stands for.
pub(crate) fn is_wet(rule: &PoreRule, at: [f64; 2]) -> bool {
    match rule {
        PoreRule::Dry => false,
        PoreRule::Line { polyline, .. } => interpolate(polyline, at[0]).is_some_and(|y| y > at[1]),
        PoreRule::Overburden { ru } => *ru > 0.0,
        PoreRule::Grid { points } => from_grid(points, at) > 0.0,
    }
}

struct Rules<'a> {
    rules: &'a BTreeMap<i32, &'a PoreRule>,
    materials: &'a BTreeMap<i32, &'a MaterialSpec>,
    above: Option<Overburden>,
}

impl<'a> Rules<'a> {
    fn new(
        mesh: &Mesh,
        rules: &'a BTreeMap<i32, &'a PoreRule>,
        active: &BTreeSet<i32>,
        materials: &'a BTreeMap<i32, &'a MaterialSpec>,
    ) -> Self {
        let weighed = rules.values().any(|r| matches!(r, PoreRule::Overburden { .. }));
        let above = weighed.then(|| Overburden::new(mesh, active, None, None));
        Self { rules, materials, above }
    }

    fn pressure(&self, rule: &PoreRule, material: &MaterialSpec, at: [f64; 2]) -> f64 {
        match rule {
            PoreRule::Dry => 0.0,
            PoreRule::Line { polyline, hu } => {
                let hu = hu.unwrap_or_else(|| 1.0 / (1.0 + slope_at(polyline, at[0]).powi(2)));
                let above = interpolate(polyline, at[0]).unwrap_or(f64::NEG_INFINITY) - at[1];
                pore_pressure(material, if above > 0.0 { hu * above } else { above })
            }
            PoreRule::Overburden { ru } => {
                let wet = |m: &MaterialSpec| {
                    if m.gamma_sat > 0.0 {
                        m.gamma_sat
                    } else {
                        m.gamma_unsat
                    }
                };
                let weight =
                    |region: Option<i32>| wet(region.map_or(material, |r| self.materials[&r]));
                self.above.as_ref().map_or(0.0, |a| ru * a.stress_at(at, |s| weight(s.region)))
            }
            PoreRule::Grid { points } => pore_pressure(material, from_grid(points, at) / GAMMA_W),
        }
    }
}

/// Replace the pressures at the Gauss points of regions that have a rule.
pub(crate) fn apply_at_points(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    rules: &BTreeMap<i32, &PoreRule>,
    active: &BTreeSet<i32>,
    materials: &BTreeMap<i32, &MaterialSpec>,
    pore: &mut [Vec<f64>],
) {
    if rules.is_empty() {
        return;
    }
    let own = Rules::new(mesh, rules, active, materials);
    for (bi, b) in mesh.continuum_blocks() {
        let Some(region) = b.region.filter(|r| active.contains(r)) else { continue };
        let (Some(rule), Some(geom)) = (own.rules.get(&region), &geoms[bi]) else { continue };
        for (p, &at) in pore[bi].iter_mut().zip(&geom.gp_xy) {
            *p = own.pressure(rule, materials[&region], at);
        }
    }
}

/// Replace the pressures at the nodes of regions that have a rule, by the mean where such regions
/// meet.
pub(crate) fn apply_at_nodes(
    mesh: &Mesh,
    rules: &BTreeMap<i32, &PoreRule>,
    active: &BTreeSet<i32>,
    materials: &BTreeMap<i32, &MaterialSpec>,
    pore: &mut [f64],
) {
    if rules.is_empty() {
        return;
    }
    let own = Rules::new(mesh, rules, active, materials);
    let mut sums: BTreeMap<usize, (f64, f64)> = BTreeMap::new();
    for (_, b) in mesh.continuum_blocks() {
        let Some(region) = b.region.filter(|r| active.contains(r)) else { continue };
        let Some(rule) = own.rules.get(&region) else { continue };
        let nodes: BTreeSet<usize> = b.conn.iter().copied().collect();
        for n in nodes {
            let p = own.pressure(rule, materials[&region], mesh.coords[n]).max(0.0);
            let sum = sums.entry(n).or_default();
            *sum = (sum.0 + p, sum.1 + 1.0);
        }
    }
    for (n, (sum, count)) in sums {
        pore[n] = sum / count;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_gives_linear_pressures_exactly() {
        let field = |x: f64, y: f64| 100.0 - 3.0 * x - 9.81 * y;
        let points: Vec<[f64; 3]> = (0..30)
            .map(|i| {
                let (x, y) = (f64::from(i * 7 % 11), f64::from(i * 5 % 13) * 0.7);
                [x, y, field(x, y)]
            })
            .collect();
        for at in [[1.3, 2.2], [5.0, 3.5], [9.9, 7.1]] {
            assert!((from_grid(&points, at) - field(at[0], at[1])).abs() < 1e-8);
        }
        assert_eq!(from_grid(&points, [points[4][0], points[4][1]]), points[4][2]);
        // One point, and points along a line.
        assert_eq!(from_grid(&points[..1], [50.0, 50.0]), points[0][2]);
        let line = [[0.0, 0.0, 10.0], [1.0, 0.0, 20.0]];
        assert!((from_grid(&line, [0.5, 3.0]) - 15.0).abs() < 1e-9);
    }
}
