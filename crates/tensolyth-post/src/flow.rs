//! Groundwater flow from the heads of a seepage analysis: Darcy velocities and the discharge
//! through a line.

use crate::inspection::local_coords;
use tensolyth_core::{Analysis, ElemType};
use tensolyth_fem::seepage::van_genuchten_kr;
use tensolyth_fem::{gauss_1d, shape_functions, StageResult};
use tensolyth_model::{MaterialSpec, Model};

/// Darcy velocity at the center of an element [m/s].
#[derive(Debug, Clone)]
pub struct FlowVector {
    /// Corners of the element, whose mean is where the velocity is.
    pub corners: Vec<usize>,
    pub q: [f64; 2],
}

struct Seeping<'a> {
    etype: ElemType,
    nodes: &'a [usize],
    material: &'a MaterialSpec,
}

/// Active elements with a head at every node. `stage` is the index of the stage in the model.
fn seeping<'a>(
    model: &'a Model,
    stage: usize,
    result: &StageResult,
    head: &[f64],
) -> Vec<Seeping<'a>> {
    let mut out = Vec::new();
    for (_, b) in model.mesh.continuum_blocks() {
        let Some(region) = b.region.filter(|r| result.active_regions.contains(r)) else { continue };
        let Some(material) = model.material_in_stage(region, stage) else { continue };
        let known = |el: &&[usize]| el.iter().all(|&n| head[n].is_finite());
        let elements = b.conn.chunks(b.nen()).filter(known);
        out.extend(elements.map(|nodes| Seeping { etype: b.etype, nodes, material }));
    }
    out
}

/// `q = -kr(h) K grad h` at a point of an element.
fn velocity(model: &Model, head: &[f64], el: &Seeping, (xi, eta): (f64, f64)) -> [f64; 2] {
    let (n, dxi, deta) = shape_functions(el.etype, xi, eta);
    let mut j = [[0.0; 2]; 2];
    let (mut h, mut y, mut h_xi, mut h_eta) = (0.0, 0.0, 0.0, 0.0);
    for (a, &node) in el.nodes.iter().enumerate() {
        let c = model.mesh.coords[node];
        for k in 0..2 {
            j[0][k] += dxi[a] * c[k];
            j[1][k] += deta[a] * c[k];
        }
        h += n[a] * head[node];
        y += n[a] * c[1];
        h_xi += dxi[a] * head[node];
        h_eta += deta[a] * head[node];
    }
    let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
    if det.abs() < 1e-24 {
        return [0.0; 2];
    }
    let gradient =
        [(j[1][1] * h_xi - j[0][1] * h_eta) / det, (j[0][0] * h_eta - j[1][0] * h_xi) / det];
    let [alpha, shape, least] = el.material.vg;
    let kr = van_genuchten_kr(h - y, alpha, shape, least);
    let [kxx, kxy, kyy] = el.material.permeability();
    let [gx, gy] = gradient;
    [-kr * (kxx * gx + kxy * gy), -kr * (kxy * gx + kyy * gy)]
}

fn corner_count(etype: ElemType) -> usize {
    if matches!(etype, ElemType::Q4 | ElemType::Q8) {
        4
    } else {
        3
    }
}

/// Darcy velocities of a stage; none without a seepage analysis.
pub fn flow_vectors(model: &Model, stage: usize, result: &StageResult) -> Vec<FlowVector> {
    let Some(head) = &result.head else { return Vec::new() };
    let at_center = |el: &Seeping| {
        let nc = corner_count(el.etype);
        let center = if nc == 4 { (0.0, 0.0) } else { (1.0 / 3.0, 1.0 / 3.0) };
        FlowVector { corners: el.nodes[..nc].to_vec(), q: velocity(model, head, el, center) }
    };
    seeping(model, stage, result, head).iter().map(at_center).collect()
}

/// Height of the water column at each node, below zero where the ground is not saturated [m].
pub fn pressure_head(model: &Model, result: &StageResult) -> Option<Vec<f64>> {
    // Solver tolerance would otherwise make the water table flicker along wet surfaces.
    let clean = |v: f64| if v.abs() < 1e-4 { 0.0 } else { v };
    let head = result.head.as_ref()?;
    Some(head.iter().zip(&model.mesh.coords).map(|(h, c)| clean(h - c[1])).collect())
}

/// Water crossing the line from `a` to `b`, positive towards its right-hand side: m3/s per metre
/// in plane strain, m3/s around the whole axis in axisymmetry. `None` without a seepage analysis
/// or where the line misses the ground.
pub fn discharge(
    model: &Model,
    stage: usize,
    result: &StageResult,
    [a, b]: [[f64; 2]; 2],
) -> Option<f64> {
    let head = result.head.as_ref()?;
    let d = [b[0] - a[0], b[1] - a[1]];
    let length = d[0].hypot(d[1]);
    if length <= 1e-12 {
        return None;
    }
    let elements = seeping(model, stage, result, head);
    let mut crossed: Vec<(&Seeping, [f64; 2])> = Vec::new();
    let mut cuts: Vec<f64> = Vec::new();
    let tight = model.watertight(&result.active_structures);
    let mut barrier_edges: Vec<([f64; 2], [f64; 2])> = Vec::new();
    for (_, b) in model.mesh.structural_blocks() {
        let Some(tag) = b.tag.as_deref() else { continue };
        if !tight.contains(tag) {
            continue;
        }
        if b.etype == ElemType::Beam2 {
            for el in b.conn.chunks(2) {
                barrier_edges.push((model.mesh.coords[el[0]], model.mesh.coords[el[1]]));
            }
        } else if b.is_interface() {
            let nf = if b.etype == ElemType::Iface6 { 3 } else { 2 };
            for el in b.conn.chunks(2 * nf) {
                barrier_edges.push((model.mesh.coords[el[0]], model.mesh.coords[el[1]]));
            }
        }
    }
    let on_barrier = |pt: [f64; 2]| -> bool {
        let tol = 1e-6 * length.max(1.0);
        barrier_edges.iter().any(|&(p, q)| {
            let ex = q[0] - p[0];
            let ey = q[1] - p[1];
            let l2 = ex * ex + ey * ey;
            if l2 <= 1e-24 {
                return false;
            }
            let t = ((pt[0] - p[0]) * ex + (pt[1] - p[1]) * ey) / l2;
            if !(-1e-6..=1.0 + 1e-6).contains(&t) {
                return false;
            }
            let proj = [p[0] + t * ex, p[1] + t * ey];
            let dist = (pt[0] - proj[0]).hypot(pt[1] - proj[1]);
            // Parallel to the barrier (normal to the section line is roughly normal to the barrier).
            let cross = (ex * d[1] - ey * d[0]).abs() / (l2.sqrt() * length);
            dist <= tol && cross <= 1e-4
        })
    };

    for el in &elements {
        // Keep the part of the line on the inner side of every edge.
        let (mut from, mut to) = (0.0_f64, 1.0_f64);
        let nc = corner_count(el.etype);
        for i in 0..nc {
            let p = model.mesh.coords[el.nodes[i]];
            let q = model.mesh.coords[el.nodes[(i + 1) % nc]];
            let edge = [q[0] - p[0], q[1] - p[1]];
            let size = edge[0].hypot(edge[1]);
            if size <= 1e-15 {
                continue;
            }
            let inside = (edge[0] * (a[1] - p[1]) - edge[1] * (a[0] - p[0])) / size;
            let change = (edge[0] * d[1] - edge[1] * d[0]) / size;
            if change.abs() < 1e-9 * length {
                if inside < -1e-9 * length {
                    to = -1.0;
                }
            } else if change > 0.0 {
                from = from.max(-inside / change);
            } else {
                to = to.min(-inside / change);
            }
        }
        if to - from > 1e-9 {
            crossed.push((el, [from, to]));
            cuts.extend([from, to]);
        }
    }
    if crossed.is_empty() {
        return None;
    }
    cuts.sort_by(f64::total_cmp);
    let right = [d[1] / length, -d[0] / length];
    let mut sum = 0.0;
    for w in cuts.windows(2).filter(|w| w[1] - w[0] > 1e-9) {
        let middle = 0.5 * (w[0] + w[1]);
        let mid_pt = [a[0] + middle * d[0], a[1] + middle * d[1]];
        if on_barrier(mid_pt) {
            continue;
        }
        // Along an edge there are elements on both sides, which share the line.
        let here = |t: &[f64; 2]| t[0] < middle && middle < t[1];
        let here: Vec<&Seeping> = crossed.iter().filter(|(_, t)| here(t)).map(|c| c.0).collect();
        for (s, weight) in gauss_1d(3) {
            let t = middle + 0.5 * s * (w[1] - w[0]);
            let at = [a[0] + t * d[0], a[1] + t * d[1]];
            let across = |el: &&Seeping| {
                let local = local_coords(&model.mesh, el.etype, el.nodes, at)?;
                let q = velocity(model, head, el, local);
                Some(q[0] * right[0] + q[1] * right[1])
            };
            let across: Vec<f64> = here.iter().filter_map(across).collect();
            if across.is_empty() {
                continue;
            }
            let around = match model.analysis {
                Analysis::Axisymmetric => std::f64::consts::TAU * at[0].max(0.0),
                _ => 1.0,
            };
            let mean = across.iter().sum::<f64>() / across.len() as f64;
            sum += mean * around * 0.5 * weight * (w[1] - w[0]) * length;
        }
    }
    Some(sum)
}
