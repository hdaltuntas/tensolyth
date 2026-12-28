//! Springs at nodes and Winkler beds.

use crate::assembly::{edge_key, DofMap};
use crate::elements::{edge_shape_1d, gauss_1d};
use crate::linsolve::SparseBuilder;
use std::collections::{BTreeMap, HashMap};
use tensolyth_core::Analysis;
use tensolyth_model::{Mesh, Spring, SpringPlace};

/// Outward normal, tangent, weight, and shape functions at the integration points of an edge.
pub(crate) struct EdgePoint {
    pub normal: [f64; 2],
    pub at: [f64; 2],
    pub weight: f64,
    pub shape: Vec<f64>,
}

/// Integration points of an edge. Without ground next to it, its right side counts as outside.
pub(crate) fn edge_points(
    mesh: &Mesh,
    analysis: Analysis,
    edge: &[usize],
    interior: &HashMap<(usize, usize), [f64; 2]>,
) -> Vec<EdgePoint> {
    let (a, b) = (mesh.coords[edge[0]], mesh.coords[edge[1]]);
    let inside = interior.get(&edge_key(edge[0], edge[1]));
    let turned = inside.is_some_and(|c| {
        (b[1] - a[1]) * (c[0] - 0.5 * (a[0] + b[0])) - (b[0] - a[0]) * (c[1] - 0.5 * (a[1] + b[1]))
            > 0.0
    });
    let sign = if turned { -1.0 } else { 1.0 };
    let point = |(s, w): (f64, f64)| {
        let (shape, slope) = edge_shape_1d(edge.len(), s);
        let sum = |f: &[f64], k: usize| -> f64 {
            edge.iter().zip(f).map(|(&n, v)| v * mesh.coords[n][k]).sum()
        };
        let (tx, ty) = (sum(&slope, 0), sum(&slope, 1));
        let length = tx.hypot(ty);
        let at = [sum(&shape, 0), sum(&shape, 1)];
        let around = if analysis == Analysis::Axisymmetric { at[0].max(0.0) } else { 1.0 };
        (length > 1e-15).then_some(EdgePoint {
            normal: [sign * ty / length, -sign * tx / length],
            at,
            weight: w * length * around,
            shape,
        })
    };
    gauss_1d(3).into_iter().filter_map(point).collect()
}

/// Add the forces of the springs, which hold back movement from `refs`, to the internal ones.
/// Returns the total force of each spring on the model.
#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_springs(
    mesh: &Mesh,
    analysis: Analysis,
    dm: &DofMap,
    springs: &[Spring],
    refs: &BTreeMap<String, Vec<[f64; 2]>>,
    interior: &HashMap<(usize, usize), [f64; 2]>,
    u: &[f64],
    mut k: Option<&mut SparseBuilder>,
    f_int: &mut [f64],
) -> BTreeMap<String, [f64; 2]> {
    let mut totals = BTreeMap::new();
    for spring in springs {
        let origin = refs.get(&spring.name);
        let moved = |n: usize| {
            let d = dm.u_dof[n];
            let from = origin.map_or([0.0; 2], |r| r[n]);
            (d[0] != usize::MAX).then(|| [u[d[0]] - from[0], u[d[1]] - from[1]])
        };
        let mut total = [0.0; 2];
        match &spring.place {
            SpringPlace::Nodes(set) => {
                let mut seen = std::collections::HashSet::new();
                for &n in mesh.node_sets.get(set).into_iter().flatten() {
                    // Tied nodes share their unknowns, and one spring holds them.
                    let Some(by) = moved(n) else { continue };
                    if !seen.insert(dm.u_dof[n][0]) {
                        continue;
                    }
                    let r_fac = if analysis == Analysis::Axisymmetric {
                        mesh.coords[n][0].max(0.0)
                    } else {
                        1.0
                    };
                    for i in 0..2 {
                        let d = dm.u_dof[n][i];
                        let k_eff = spring.stiffness[i] * r_fac;
                        f_int[d] += k_eff * by[i];
                        total[i] -= k_eff * by[i];
                        if let Some(k) = k.as_deref_mut() {
                            k.add(d, d, k_eff);
                        }
                    }
                }
            }
            SpringPlace::Bed(set) => {
                for edge in mesh.edge_sets.get(set).into_iter().flatten() {
                    let Some(by) = edge.iter().map(|&n| moved(n)).collect::<Option<Vec<_>>>()
                    else {
                        continue;
                    };
                    for p in edge_points(mesh, analysis, edge, interior) {
                        let sum =
                            |i: usize| by.iter().zip(&p.shape).map(|(b, n)| b[i] * n).sum::<f64>();
                        let by = [sum(0), sum(1)];
                        let n = p.normal;
                        // A bed that nothing has moved against yet still counts as touching.
                        if spring.compression_only && by[0] * n[0] + by[1] * n[1] < 0.0 {
                            continue;
                        }
                        let [across, along] = spring.stiffness;
                        let t = [-n[1], n[0]];
                        let c: [[f64; 2]; 2] = std::array::from_fn(|i| {
                            std::array::from_fn(|j| across * n[i] * n[j] + along * t[i] * t[j])
                        });
                        for i in 0..2 {
                            let q = (c[i][0] * by[0] + c[i][1] * by[1]) * p.weight;
                            total[i] -= q;
                            for (a, na) in edge.iter().zip(&p.shape) {
                                f_int[dm.u_dof[*a][i]] += na * q;
                            }
                        }
                        if let Some(k) = k.as_deref_mut() {
                            add_edge_matrix(k, dm, edge, &p, c);
                        }
                    }
                }
            }
        }
        totals.insert(spring.name.clone(), total);
    }
    totals
}

/// Add `weight * N^T c N` of an integration point of an edge.
pub(crate) fn add_edge_matrix(
    k: &mut SparseBuilder,
    dm: &DofMap,
    edge: &[usize],
    p: &EdgePoint,
    c: [[f64; 2]; 2],
) {
    for (a, na) in edge.iter().zip(&p.shape) {
        for (b, nb) in edge.iter().zip(&p.shape) {
            for i in 0..2 {
                for j in 0..2 {
                    let v = p.weight * na * nb * c[i][j];
                    k.add(dm.u_dof[*a][i], dm.u_dof[*b][j], v);
                }
            }
        }
    }
}
