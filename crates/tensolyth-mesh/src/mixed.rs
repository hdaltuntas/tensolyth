//! Conforming mixed-element mesh generation (`T3+Q4` linear and `T6+Q8` quadratic).

use crate::structured::{merge_meshes, rectangle_at};
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_model::Mesh;

/// Generate a conforming mixed rectangular mesh on `[0, lx] x [0, ly]` split vertically
/// at `x_split = lx * split_ratio`: left region uses quads (`Q4` or `Q8`), right region uses
/// triangles (`T3` or `T6`) of matching polynomial order so interface edges are 100% conforming.
pub fn rectangle_mixed(
    lx: f64,
    ly: f64,
    nx_quad: usize,
    nx_tri: usize,
    ny: usize,
    quadratic: bool,
) -> Result<Mesh> {
    if !lx.is_finite()
        || !ly.is_finite()
        || !(lx > 0.0 && ly > 0.0)
        || nx_quad == 0
        || nx_tri == 0
        || ny == 0
    {
        return Err(TensoLythError::Mesh(
            "rectangle_mixed requires positive dimensions and >= 1 divisions".into(),
        ));
    }
    let frac = (nx_quad as f64) / ((nx_quad + nx_tri) as f64);
    let x_split = lx * frac;
    let (q_type, t_type) =
        if quadratic { (ElemType::Q8, ElemType::T6) } else { (ElemType::Q4, ElemType::T3) };
    let left = rectangle_at(0.0, 0.0, x_split, ly, nx_quad, ny, q_type, 1)?;
    let right = rectangle_at(x_split, 0.0, lx - x_split, ly, nx_tri, ny, t_type, 2)?;
    let mut merged = merge_meshes(&[left, right], 1e-9)?;
    // Rebuild clean exterior boundary sets.
    merged.edge_sets.remove("right");
    merged.edge_sets.remove("left");
    let mut left_edges = Vec::new();
    let mut right_edges = Vec::new();
    for edge in crate::topology::boundary_edges(&merged) {
        let p0 = merged.coords[edge[0]];
        let p1 = merged.coords[edge[1]];
        if p0[0].abs() < 1e-7 && p1[0].abs() < 1e-7 {
            left_edges.push(edge);
        } else if (p0[0] - lx).abs() < 1e-7 && (p1[0] - lx).abs() < 1e-7 {
            right_edges.push(edge);
        }
    }
    merged.edge_sets.insert("left".into(), left_edges);
    merged.edge_sets.insert("right".into(), right_edges);
    merged.edge_sets.insert("boundary".into(), crate::topology::boundary_edges(&merged));
    merged.node_sets = crate::structured::node_sets_from_edges(&merged.edge_sets);
    merged.node_sets.insert("all".into(), (0..merged.nn()).collect());
    merged.validate()?;
    Ok(merged)
}
