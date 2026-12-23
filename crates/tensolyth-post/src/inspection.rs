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
    let n = n_samples.max(2);
    let nodal = nodal_scalar_field(mesh, stage, field);
    let len = (end[0] - start[0]).hypot(end[1] - start[1]);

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

    let mut s_vec = Vec::with_capacity(n);
    let mut coords = Vec::with_capacity(n);
    let mut values = Vec::with_capacity(n);

    for k in 0..n {
        let t = (k as f64) / ((n - 1) as f64);
        let pt = [
            start[0] + t * (end[0] - start[0]),
            start[1] + t * (end[1] - start[1]),
        ];
        s_vec.push(t * len);
        coords.push(pt);

        let mut val = f64::NAN;
        for &(bi, e, bb) in &elem_boxes {
            if pt[0] < bb[0] || pt[0] > bb[1] || pt[1] < bb[2] || pt[1] > bb[3] {
                continue;
            }
            let b = &mesh.blocks[bi];
            let el = b.elem(e);
            if let Some(v) = interpolate_in_elem(mesh, b.etype, el, &nodal, pt) {
                val = v;
                break;
            }
        }
        values.push(val);
    }

    LineProfile {
        s: s_vec,
        coords,
        values,
    }
}

fn interpolate_in_elem(
    mesh: &Mesh,
    etype: ElemType,
    el: &[usize],
    nodal: &[f64],
    pt: [f64; 2],
) -> Option<f64> {
    let p0 = mesh.coords[el[0]];
    let p1 = mesh.coords[el[1]];
    let p2 = mesh.coords[el[2]];
    match etype {
        ElemType::T3 | ElemType::T6 => {
            let det = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1]);
            if det.abs() < 1e-24 {
                return None;
            }
            let xi = ((pt[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (pt[1] - p0[1])) / det;
            let eta =
                ((p1[0] - p0[0]) * (pt[1] - p0[1]) - (pt[0] - p0[0]) * (p1[1] - p0[1])) / det;
            if xi >= -1e-6 && eta >= -1e-6 && xi + eta <= 1.0 + 1e-6 {
                let (n, _, _) = tensolyth_fem::shape_functions(etype, xi, eta);
                let mut v = 0.0;
                for (a, &na) in n.iter().enumerate() {
                    v += na * nodal[el[a]];
                }
                return Some(v);
            }
            None
        }
        ElemType::Q4 | ElemType::Q8 => {
            // Invert isoparametric `(xi, eta) in [-1, 1]^2` via 2x2 Newton-Raphson so Q4 bilinear
            // and Q8 serendipity quadratic midside nodes `el[4..8]` are interpolated exactly.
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
                    let c = mesh.coords[el[a]];
                    x += n[a] * c[0];
                    y += n[a] * c[1];
                    j00 += dxi[a] * c[0];
                    j01 += deta[a] * c[0];
                    j10 += dxi[a] * c[1];
                    j11 += deta[a] * c[1];
                }
                let rx = pt[0] - x;
                let ry = pt[1] - y;
                if rx.hypot(ry) <= 1e-10 {
                    converged = true;
                    break;
                }
                let det = j00 * j11 - j01 * j10;
                if det.abs() <= 1e-24 {
                    return None;
                }
                xi += (j11 * rx - j01 * ry) / det;
                eta += (-j10 * rx + j00 * ry) / det;
                if xi.abs() > 2.5 || eta.abs() > 2.5 {
                    return None;
                }
            }
            if converged && xi.abs() <= 1.0 + 1e-5 && eta.abs() <= 1.0 + 1e-5 {
                let (n, _, _) = tensolyth_fem::shape_functions(etype, xi.clamp(-1.0, 1.0), eta.clamp(-1.0, 1.0));
                let mut v = 0.0;
                for (a, &na) in n.iter().enumerate() {
                    v += na * nodal[el[a]];
                }
                return Some(v);
            }
            None
        }
        _ => None,
    }
}
