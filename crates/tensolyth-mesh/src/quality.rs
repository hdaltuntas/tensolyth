//! Mesh geometric quality diagnostics (angles, areas, aspect ratios).

use serde::{Deserialize, Serialize};
use tensolyth_core::ElemType;
use tensolyth_model::Mesh;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MeshQuality {
    pub num_nodes: usize,
    pub num_continuum_elements: usize,
    pub min_angle_deg: f64,
    pub max_angle_deg: f64,
    pub min_area: f64,
    pub max_aspect_ratio: f64,
    /// Smallest ratio of the least to the greatest Jacobian determinant at the Gauss points of an
    /// element; 1 for undistorted elements.
    pub min_jacobian_ratio: f64,
    pub invalid_elements: usize,
}

pub fn mesh_quality(mesh: &Mesh) -> MeshQuality {
    let mut min_angle = 180.0_f64;
    let mut max_angle = 0.0_f64;
    let mut min_area = f64::INFINITY;
    let mut max_aspect = 0.0_f64;
    let mut count = 0usize;
    let mut invalid = 0usize;
    let mut min_ratio = 1.0_f64;

    for (_, b) in mesh.continuum_blocks() {
        for (e, (least, most)) in mesh.jacobian_ranges(b).into_iter().enumerate() {
            count += 1;
            min_ratio = min_ratio.min(least / most.max(f64::MIN_POSITIVE));
            let el = b.elem(e);
            let corners: Vec<[f64; 2]> = match b.etype {
                ElemType::T3 | ElemType::T6 => {
                    vec![mesh.coords[el[0]], mesh.coords[el[1]], mesh.coords[el[2]]]
                }
                ElemType::Q4 | ElemType::Q8 => vec![
                    mesh.coords[el[0]],
                    mesh.coords[el[1]],
                    mesh.coords[el[2]],
                    mesh.coords[el[3]],
                ],
                _ => continue,
            };
            let nc = corners.len();
            let mut edges_len = Vec::with_capacity(nc);
            let mut area = 0.0;
            let p0 = corners[0];
            for i in 1..nc - 1 {
                let ax = corners[i][0] - p0[0];
                let ay = corners[i][1] - p0[1];
                let bx = corners[i + 1][0] - p0[0];
                let by = corners[i + 1][1] - p0[1];
                area += 0.5 * (ax * by - ay * bx);
            }
            let mut concave = false;
            for i in 0..nc {
                let prev = corners[(i + nc - 1) % nc];
                let curr = corners[i];
                let next = corners[(i + 1) % nc];
                let v1 = [prev[0] - curr[0], prev[1] - curr[1]];
                let v2 = [next[0] - curr[0], next[1] - curr[1]];
                let l1 = v1[0].hypot(v1[1]);
                let l2 = v2[0].hypot(v2[1]);
                edges_len.push(l2);
                if l1 > 0.0 && l2 > 0.0 {
                    let cos_a = ((v1[0] * v2[0] + v1[1] * v2[1]) / (l1 * l2)).clamp(-1.0, 1.0);
                    let mut deg = cos_a.acos().to_degrees();
                    // For a CCW polygon, (next - curr) x (prev - curr) > 0 at a convex corner.
                    let cross = v2[0] * v1[1] - v2[1] * v1[0];
                    if cross <= 0.0 {
                        concave = true;
                        if cross < 0.0 {
                            deg = 360.0 - deg;
                        }
                    }
                    min_angle = min_angle.min(deg);
                    max_angle = max_angle.max(deg);
                }
            }
            if area <= 0.0 || !(least > 0.0) || concave {
                invalid += 1;
            }
            min_area = min_area.min(area);
            let lmin = edges_len.iter().copied().fold(f64::INFINITY, f64::min);
            let lmax = edges_len.iter().copied().fold(0.0_f64, f64::max);
            if lmin > 0.0 {
                max_aspect = max_aspect.max(lmax / lmin);
            }
        }
    }

    if count == 0 {
        min_angle = 0.0;
        min_area = 0.0;
    }

    MeshQuality {
        num_nodes: mesh.nn(),
        num_continuum_elements: count,
        min_angle_deg: min_angle,
        max_angle_deg: max_angle,
        min_area,
        max_aspect_ratio: max_aspect,
        min_jacobian_ratio: min_ratio,
        invalid_elements: invalid,
    }
}
