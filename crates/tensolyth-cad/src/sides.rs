//! Model side sets (`bottom`, `top`, `left`, `right`) of a meshed `Drawing`.
//!
//! Polygons name their edges relative to their own shape, so the floor of an excavation polygon is
//! called `bottom` just like the base of the model. Fixities and loads refer to these sets by name,
//! so only edges on the outside of the whole model may enter them.

use crate::{auto_classify_polygon_edges, CadRegion, Drawing};
use std::collections::HashSet;
use tensolyth_mesh::Domain;
use tensolyth_model::Mesh;

/// Side names with their outward direction.
const SIDES: [(&str, [f64; 2]); 4] =
    [("bottom", [0.0, -1.0]), ("top", [0.0, 1.0]), ("left", [-1.0, 0.0]), ("right", [1.0, 0.0])];

fn own_edge_name(region: &str, edge: usize) -> String {
    format!("{region}_edge_{}", edge + 1)
}

/// Edge names as drawn, where side names are still relative to the polygon.
fn drawn_edge_names(region: &CadRegion) -> Vec<Option<String>> {
    if region.edge_names.is_empty() {
        auto_classify_polygon_edges(&region.name, &region.vertices, region.hole)
    } else {
        region.edge_names.clone()
    }
}

/// Edge names for meshing: side names are replaced by the edge's own name. `add_side_sets` adds
/// the side sets afterwards.
pub(crate) fn mesh_edge_names(region: &CadRegion) -> Vec<Option<String>> {
    let mut names = drawn_edge_names(region);
    for (k, name) in names.iter_mut().enumerate() {
        if name.as_deref().is_some_and(|n| SIDES.iter().any(|s| s.0 == n)) {
            *name = Some(own_edge_name(&region.name, k));
        }
    }
    names
}

/// Smallest and largest x of a set of vertices.
fn x_range<'a>(vertices: impl IntoIterator<Item = &'a [f64; 2]>) -> (f64, f64) {
    vertices
        .into_iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p[0]), hi.max(p[0])))
}

/// Collect the mesh edges on the outside of the model into the side sets.
///
/// `left` and `right` are the lateral limits of the model, where rollers belong. The free side of
/// a fill that is narrower than the ground below it is in neither, nor is an edge that was dragged
/// off the limit and slopes now. `bottom` and `top` may slope.
pub(crate) fn add_side_sets(drawing: &Drawing, domain: &Domain, mesh: &mut Mesh) {
    let solids = || drawing.regions.iter().filter(|r| !r.hole);
    let (model_lo, model_hi) = x_range(solids().flat_map(|r| &r.vertices));
    let tol = 1e-4 * (model_hi - model_lo);

    for (side, outward) in SIDES {
        let mut seen = HashSet::new();
        let mut edges = Vec::new();
        for region in solids() {
            let (lo, hi) = x_range(&region.vertices);
            if (side == "left" && lo > model_lo + tol) || (side == "right" && hi < model_hi - tol) {
                continue;
            }
            for (k, name) in drawn_edge_names(region).iter().enumerate() {
                if name.as_deref() != Some(side) {
                    continue;
                }
                let own = mesh.edge_sets.get(&own_edge_name(&region.name, k));
                for edge in own.into_iter().flatten() {
                    let (a, b) = (mesh.coords[edge[0]], mesh.coords[edge[1]]);
                    let limit = match side {
                        "left" => model_lo,
                        "right" => model_hi,
                        _ => f64::NAN,
                    };
                    if [a, b].iter().any(|p| (p[0] - limit).abs() > tol) {
                        continue;
                    }
                    let step = 1e-3 * (a[0] - b[0]).hypot(a[1] - b[1]);
                    let beyond = [
                        0.5 * (a[0] + b[0]) + step * outward[0],
                        0.5 * (a[1] + b[1]) + step * outward[1],
                    ];
                    let key = (edge[0].min(edge[1]), edge[0].max(edge[1]));
                    if domain.covering_polygon(beyond).is_none() && seen.insert(key) {
                        edges.push(edge.clone());
                    }
                }
            }
        }
        if edges.is_empty() {
            continue;
        }
        let nodes = mesh.node_sets.entry(side.into()).or_default();
        nodes.extend(edges.iter().flatten());
        nodes.sort_unstable();
        nodes.dedup();
        mesh.edge_sets.entry(side.into()).or_default().extend(edges);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{TunnelLayout, TunnelSection};
    use tensolyth_core::ElemType;

    fn ground() -> Drawing {
        let mut d = Drawing::new(2.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        d
    }

    fn mesh(d: &Drawing) -> Mesh {
        d.to_mesh(ElemType::T6).unwrap()
    }

    /// Total length of a side, after checking that its node set holds exactly its edge nodes.
    fn length(m: &Mesh, side: &str) -> f64 {
        let edges = &m.edge_sets[side];
        let mut nodes: Vec<usize> = edges.iter().flatten().copied().collect();
        nodes.sort_unstable();
        nodes.dedup();
        assert_eq!(m.node_sets[side], nodes);
        edges
            .iter()
            .map(|e| {
                let (a, b) = (m.coords[e[0]], m.coords[e[1]]);
                (a[0] - b[0]).hypot(a[1] - b[1])
            })
            .sum()
    }

    fn assert_sides(m: &Mesh, expected: [f64; 4]) {
        for ((side, _), expected) in SIDES.iter().zip(expected) {
            let got = length(m, side);
            assert!((got - expected).abs() < 1e-9, "{side}: {got} != {expected}");
        }
    }

    #[test]
    fn pit_polygon_floor_and_walls_are_not_model_sides() {
        let mut d = ground();
        d.add_rectangle("pit", 2, 6.0, 6.0, 6.0, 4.0);
        let m = mesh(&d);
        assert_sides(&m, [20.0, 20.0, 10.0, 10.0]);
        assert!((length(&m, "pit_edge_1") - 6.0).abs() < 1e-9, "floor stays selectable");
    }

    #[test]
    fn stacked_layers_share_only_the_outer_sides() {
        let mut d = ground();
        d.add_rectangle("fill", 2, 0.0, 10.0, 20.0, 3.0);
        assert_sides(&mesh(&d), [20.0, 20.0, 13.0, 13.0]);
    }

    #[test]
    fn a_side_dragged_into_a_slope_is_free() {
        let mut d = ground();
        d.regions[0].vertices[2] = [14.0, 10.0];
        let m = mesh(&d);
        assert!(!m.edge_sets.contains_key("right"));
        assert!((length(&m, "left") - 10.0).abs() < 1e-9);
        assert!((length(&m, "top") - 14.0).abs() < 1e-9);
        // A surface that slopes stays the top.
        let mut d = ground();
        d.regions[0].vertices[2] = [20.0, 14.0];
        let m = mesh(&d);
        assert!((length(&m, "top") - 20.0_f64.hypot(4.0)).abs() < 1e-9);
        assert!((length(&m, "right") - 14.0).abs() < 1e-9);
    }

    #[test]
    fn narrow_fill_has_free_sides_and_leaves_ground_surface_exposed() {
        let mut d = ground();
        d.add_rectangle("fill", 2, 5.0, 10.0, 8.0, 3.0);
        // Top: 8 m on the fill plus 12 m of uncovered ground.
        assert_sides(&mesh(&d), [20.0, 20.0, 10.0, 10.0]);
    }

    #[test]
    fn void_and_flat_tunnel_invert_are_not_model_sides() {
        let mut d = ground();
        // The upper layer spans a void, so its underside is free there.
        d.regions[0].vertices[2][1] = 6.0;
        d.regions[0].vertices[3][1] = 6.0;
        d.add_rectangle("roof", 2, 0.0, 6.0, 20.0, 4.0);
        let void = vec![[8.0, 4.0], [12.0, 4.0], [12.0, 6.0], [8.0, 6.0]];
        d.add_polygon("void", 0, void, true);
        assert_sides(&mesh(&d), [20.0, 20.0, 10.0, 10.0]);

        let mut d = ground();
        let section = TunnelSection {
            center: [10.0, 5.0],
            radius: 2.0,
            wall_radius: 4.0,
            wall_height: 1.0,
            invert_depth: 0.0,
            ..TunnelSection::default()
        };
        let layout = TunnelLayout::Excavation { lined: true, interface: true };
        d.add_natm_tunnel(&section, layout).unwrap();
        assert_sides(&mesh(&d), [20.0, 20.0, 10.0, 10.0]);
    }
}
