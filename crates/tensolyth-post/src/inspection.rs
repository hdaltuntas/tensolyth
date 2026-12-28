//! Query line sampling across continuum elements.
//!
//! Fixes audited bugs:
//! - Post Finding #3: Samples the exact same canonical recovered nodal field as Canvas/Exports.
//! - Post Finding #4: Adds a 5% AABB padding margin before point-in-element testing so curved
//!   quadratic (`T6`/`Q8`) edges do not produce false-negative `NaN` samples.

use crate::recovery::{nodal_scalar_field, ScalarField};
use serde::{Deserialize, Serialize};
use tensolyth_core::ElemType;
use tensolyth_fem::StageResult;
use tensolyth_model::Mesh;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LineProfile {
    pub s: Vec<f64>,
    pub coords: Vec<[f64; 2]>,
    pub values: Vec<f64>,
}

/// Sample `field` along the straight line segment `start -> end` at `n_samples` points.
pub fn line_profile(
    mesh: &Mesh,
    stage: &StageResult,
    field: ScalarField,
    start: [f64; 2],
    end: [f64; 2],
    n_samples: usize,
) -> LineProfile {
    let nodal = nodal_scalar_field(mesh, stage, field);
    polyline_profile(mesh, stage, &nodal, &[start, end], n_samples)
}

/// Points spread evenly along a line of straight parts, and at each of its corners, with their
/// distance from the start.
fn spread(line: &[[f64; 2]], n: usize) -> Vec<(f64, [f64; 2])> {
    let length = |w: &[[f64; 2]]| (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]);
    let total: f64 = line.windows(2).map(length).sum();
    let mut out: Vec<_> = line.first().map(|&p| (0.0, p)).into_iter().collect();
    let mut before = 0.0;
    for w in line.windows(2).filter(|w| length(w) > 0.0) {
        let steps = ((length(w) / total * (n - 1) as f64).ceil() as usize).max(1);
        for k in 1..=steps {
            let t = k as f64 / steps as f64;
            let at = [0, 1].map(|i| w[0][i] + t * (w[1][i] - w[0][i]));
            out.push((before + t * length(w), at));
        }
        before += length(w);
    }
    out
}

/// Sample nodal values along a line of straight parts at about `n_samples` points, including its
/// corners. Points outside the active ground get `NaN`.
pub fn polyline_profile(
    mesh: &Mesh,
    stage: &StageResult,
    nodal: &[f64],
    line: &[[f64; 2]],
    n_samples: usize,
) -> LineProfile {
    // Precompute padded bounding boxes for active continuum elements (5% margin for curved T6/Q8).
    let mut elem_boxes: Vec<(usize, usize, [f64; 4])> = Vec::new();
    for (bi, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !stage.active_regions.contains(&reg) {
            continue;
        }
        for e in 0..b.ne() {
            let el = b.elem(e);
            let mut xmin = f64::INFINITY;
            let mut xmax = f64::NEG_INFINITY;
            let mut ymin = f64::INFINITY;
            let mut ymax = f64::NEG_INFINITY;
            for &nid in el {
                let c = mesh.coords[nid];
                xmin = xmin.min(c[0]);
                xmax = xmax.max(c[0]);
                ymin = ymin.min(c[1]);
                ymax = ymax.max(c[1]);
            }
            let pad_x = 0.05 * (xmax - xmin).max(1e-6);
            let pad_y = 0.05 * (ymax - ymin).max(1e-6);
            elem_boxes.push((bi, e, [xmin - pad_x, xmax + pad_x, ymin - pad_y, ymax + pad_y]));
        }
    }

    let points = spread(line, n_samples.max(2));
    let mut values = Vec::with_capacity(points.len());

    for &(_, pt) in &points {
        let mut val = f64::NAN;
        for &(bi, e, bb) in &elem_boxes {
            if pt[0] < bb[0] || pt[0] > bb[1] || pt[1] < bb[2] || pt[1] > bb[3] {
                continue;
            }
            let b = &mesh.blocks[bi];
            let el = b.elem(e);
            if let Some(v) = interpolate_in_elem(mesh, b.etype, el, nodal, pt) {
                val = v;
                break;
            }
        }
        values.push(val);
    }

    let (s, coords) = points.into_iter().unzip();
    LineProfile { s, coords, values }
}

fn interpolate_in_elem(
    mesh: &Mesh,
    etype: ElemType,
    el: &[usize],
    nodal: &[f64],
    pt: [f64; 2],
) -> Option<f64> {
    let (xi, eta) = local_coords(mesh, etype, el, pt)?;
    let (n, _, _) = tensolyth_fem::shape_functions(etype, xi, eta);
    Some(n.iter().zip(el).map(|(n, &node)| n * nodal[node]).sum())
}

/// Reference coordinates of a point, or `None` if it is outside the element.
pub(crate) fn local_coords(
    mesh: &Mesh,
    etype: ElemType,
    el: &[usize],
    pt: [f64; 2],
) -> Option<(f64, f64)> {
    let p0 = mesh.coords[el[0]];
    let p1 = mesh.coords[el[1]];
    let p2 = mesh.coords[el[2]];
    match etype {
        ElemType::T3 => {
            let det = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1]);
            if det.abs() < 1e-24 {
                return None;
            }
            let xi = ((pt[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (pt[1] - p0[1])) / det;
            let eta = ((p1[0] - p0[0]) * (pt[1] - p0[1]) - (pt[0] - p0[0]) * (p1[1] - p0[1])) / det;
            if xi >= -1e-6 && eta >= -1e-6 && xi + eta <= 1.0 + 1e-6 {
                return Some((xi, eta));
            }
            None
        }
        ElemType::T6 => {
            let det0 = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1]);
            let scale = (p1[0] - p0[0])
                .hypot(p1[1] - p0[1])
                .max((p2[0] - p0[0]).hypot(p2[1] - p0[1]))
                .max(1.0);
            let rel_pt = [pt[0] - p0[0], pt[1] - p0[1]];
            let (mut xi, mut eta) = if det0.abs() > 1e-24 {
                let x0 = (rel_pt[0] * (p2[1] - p0[1]) - (p2[0] - p0[0]) * rel_pt[1]) / det0;
                let y0 = ((p1[0] - p0[0]) * rel_pt[1] - rel_pt[0] * (p1[1] - p0[1])) / det0;
                (x0.clamp(0.0, 1.0), y0.clamp(0.0, 1.0))
            } else {
                (1.0 / 3.0, 1.0 / 3.0)
            };
            let mut converged = false;
            for _ in 0..10 {
                let (n, dxi, deta) = tensolyth_fem::shape_functions(etype, xi, eta);
                let (mut x, mut y) = (0.0, 0.0);
                let (mut j00, mut j01, mut j10, mut j11) = (0.0, 0.0, 0.0, 0.0);
                for a in 0..n.len() {
                    let c = [mesh.coords[el[a]][0] - p0[0], mesh.coords[el[a]][1] - p0[1]];
                    x += n[a] * c[0];
                    y += n[a] * c[1];
                    j00 += dxi[a] * c[0];
                    j01 += deta[a] * c[0];
                    j10 += dxi[a] * c[1];
                    j11 += deta[a] * c[1];
                }
                let (rx, ry) = (rel_pt[0] - x, rel_pt[1] - y);
                if rx.hypot(ry) <= 1e-10 * scale {
                    converged = true;
                    break;
                }
                let det = j00 * j11 - j01 * j10;
                if det.abs() <= 1e-24 {
                    return None;
                }
                xi += (j11 * rx - j01 * ry) / det;
                eta += (-j10 * rx + j00 * ry) / det;
                if !xi.is_finite() || !eta.is_finite() || xi.abs() > 2.5 || eta.abs() > 2.5 {
                    return None;
                }
            }
            if converged && xi >= -1e-5 && eta >= -1e-5 && xi + eta <= 1.0 + 1e-5 {
                let xi = xi.max(0.0);
                let eta = eta.max(0.0);
                let s = xi + eta;
                let (xi, eta) = if s > 1.0 { (xi / s, eta / s) } else { (xi, eta) };
                return Some((xi, eta));
            }
            None
        }
        ElemType::Q4 | ElemType::Q8 => {
            // Invert isoparametric `(xi, eta) in [-1, 1]^2` via 2x2 Newton-Raphson so Q4 bilinear
            // and Q8 serendipity quadratic midside nodes `el[4..8]` are interpolated exactly.
            let scale = (p1[0] - p0[0])
                .hypot(p1[1] - p0[1])
                .max((p2[0] - p0[0]).hypot(p2[1] - p0[1]))
                .max(1.0);
            let rel_pt = [pt[0] - p0[0], pt[1] - p0[1]];
            let mut xi = 0.0_f64;
            let mut eta = 0.0_f64;
            let mut converged = false;
            for _ in 0..10 {
                let (n, dxi, deta) = tensolyth_fem::shape_functions(etype, xi, eta);
                let mut x = 0.0;
                let mut y = 0.0;
                let mut j00 = 0.0;
                let mut j01 = 0.0;
                let mut j10 = 0.0;
                let mut j11 = 0.0;
                for a in 0..n.len() {
                    let c = [mesh.coords[el[a]][0] - p0[0], mesh.coords[el[a]][1] - p0[1]];
                    x += n[a] * c[0];
                    y += n[a] * c[1];
                    j00 += dxi[a] * c[0];
                    j01 += deta[a] * c[0];
                    j10 += dxi[a] * c[1];
                    j11 += deta[a] * c[1];
                }
                let rx = rel_pt[0] - x;
                let ry = rel_pt[1] - y;
                if rx.hypot(ry) <= 1e-10 * scale {
                    converged = true;
                    break;
                }
                let det = j00 * j11 - j01 * j10;
                if det.abs() <= 1e-24 {
                    return None;
                }
                xi += (j11 * rx - j01 * ry) / det;
                eta += (-j10 * rx + j00 * ry) / det;
                if !xi.is_finite() || !eta.is_finite() || xi.abs() > 2.5 || eta.abs() > 2.5 {
                    return None;
                }
            }
            if converged && xi.abs() <= 1.0 + 1e-5 && eta.abs() <= 1.0 + 1e-5 {
                return Some((xi.clamp(-1.0, 1.0), eta.clamp(-1.0, 1.0)));
            }
            None
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn corners_of_a_line_are_sampled() {
        let line = [[0.0, 0.0], [3.0, 0.0], [3.0, 1.0]];
        let points = spread(&line, 9);
        assert_eq!(points.len(), 9);
        assert!(points.contains(&(3.0, [3.0, 0.0])));
        assert_eq!(points[8], (4.0, [3.0, 1.0]));
        assert_eq!(spread(&line[..2], 5).len(), 5);
        // A point clicked twice adds nothing.
        assert_eq!(spread(&[[0.0; 2], [0.0; 2], [1.0, 0.0]], 3).len(), 3);
    }

    #[test]
    fn local_coords_handles_utm_quad() {
        let x0 = 500_000.0;
        let y0 = 4_500_000.0;
        let mesh = Mesh::new(
            vec![[x0, y0], [x0 + 2.0, y0], [x0 + 2.0, y0 + 2.0], [x0, y0 + 2.0]],
            vec![tensolyth_model::ElementBlock::new(ElemType::Q4, vec![0, 1, 2, 3], Some(1), None)
                .unwrap()],
            std::collections::BTreeMap::new(),
            std::collections::BTreeMap::new(),
        );
        let (xi, eta) =
            local_coords(&mesh, ElemType::Q4, &[0, 1, 2, 3], [x0 + 1.5, y0 + 0.5]).unwrap();
        assert!((xi - 0.5).abs() < 1e-9 && (eta + 0.5).abs() < 1e-9, "({xi}, {eta})");
    }
}
