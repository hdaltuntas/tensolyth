//! Element type, grading, and hard points of the mesh of a `Drawing`.

use crate::{CadLineKind, Drawing, RegionFace};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_mesh::{
    arc_centers, point_in_polygon, CompositeSize, ConstantSize, DistanceSize, Domain, SizeField,
};
use tensolyth_model::{Mesh, Model, StageLoad};

/// Ground elements of the mesh.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum ElementShape {
    T3,
    #[default]
    T6,
    Q4,
    Q8,
}

impl From<ElementShape> for ElemType {
    fn from(shape: ElementShape) -> Self {
        match shape {
            ElementShape::T3 => Self::T3,
            ElementShape::T6 => Self::T6,
            ElementShape::Q4 => Self::Q4,
            ElementShape::Q8 => Self::Q8,
        }
    }
}

/// Finer elements near excavations, supports, and joints.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MeshGrading {
    /// Element size next to them [m].
    pub h_near: f64,
    /// Growth of the element size per metre of distance.
    pub growth: f64,
}

impl Default for MeshGrading {
    fn default() -> Self {
        Self { h_near: 0.5, growth: 0.25 }
    }
}

fn load_set(i: usize) -> String {
    format!("__load_{i}")
}

impl Drawing {
    pub(crate) fn add_load_points_to_domain(&self, dom: &mut Domain) {
        for (i, &p) in self.load_points.iter().enumerate() {
            dom.add_point(p, load_set(i));
        }
    }

    /// Every load point must have become a node, or its load would act somewhere else.
    pub(crate) fn check_load_points(&self, mesh: &Mesh) -> Result<()> {
        for (i, p) in self.load_points.iter().enumerate() {
            let node = mesh.node_sets.get(&load_set(i)).and_then(|n| n.first());
            let off = node.map_or(f64::INFINITY, |&n| {
                (mesh.coords[n][0] - p[0]).hypot(mesh.coords[n][1] - p[1])
            });
            if off > 1e-3 * self.mesh_size {
                return Err(TensoLythError::Cad(format!(
                    "the point load at ({:.2}, {:.2}) is outside the ground",
                    p[0], p[1]
                )));
            }
        }
        Ok(())
    }

    /// `p` if it is in the ground, moved onto a boundary that is so close that the elements between
    /// them would be tiny. `None` outside the ground.
    pub fn ground_point(&self, p: [f64; 2]) -> Option<[f64; 2]> {
        self.point_in(&self.region_faces(None).ok()?, p)
    }

    /// `ground_point` for known faces of the ground.
    pub(crate) fn point_in(&self, faces: &[RegionFace], p: [f64; 2]) -> Option<[f64; 2]> {
        let near = 0.05 * self.mesh_size;
        let off = |q: [f64; 2]| (q[0] - p[0]).hypot(q[1] - p[1]);
        let closest = |points: Vec<[f64; 2]>| {
            let best = points.into_iter().min_by(|&a, &b| off(a).total_cmp(&off(b)));
            best.filter(|&q| off(q) <= near)
        };
        let loops =
            faces.iter().flat_map(|f| std::iter::once(&f.face.outline).chain(&f.face.holes));
        let mut corners = Vec::new();
        let mut on_edges = Vec::new();
        for ring in loops {
            for (i, &a) in ring.iter().enumerate() {
                let b = ring[(i + 1) % ring.len()];
                let d = [b[0] - a[0], b[1] - a[1]];
                let len2 = (d[0] * d[0] + d[1] * d[1]).max(f64::MIN_POSITIVE);
                let t = ((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / len2;
                let t = t.clamp(0.0, 1.0);
                corners.push(a);
                on_edges.push([a[0] + t * d[0], a[1] + t * d[1]]);
            }
        }
        let inside = faces.iter().any(|f| f.face.contains(p));
        closest(corners).or_else(|| closest(on_edges)).or_else(|| inside.then_some(p))
    }

    /// Forget load points without a load.
    pub fn prune_load_points(&mut self, model: &Model) {
        let loads = model.stages.iter().flat_map(|s| &s.loads);
        let used: Vec<[f64; 2]> = loads
            .filter_map(|l| match l {
                StageLoad::Point(p) => p.at,
                StageLoad::Edge(_) => None,
            })
            .collect();
        self.load_points.retain(|p| used.contains(p));
    }

    pub(crate) fn size_field(&self, faces: &[RegionFace]) -> Result<CompositeSize> {
        let h = self.mesh_size.max(0.05);
        let mut base: Box<dyn SizeField> = Box::new(ConstantSize(h));
        if let Some(grading) = self.grading {
            let outlines = self.excavation_outlines(faces);
            let bolts: Vec<[[f64; 2]; 2]> = self.bolts.iter().map(|b| [b.head, b.anchor]).collect();
            let mut lines: Vec<(&[[f64; 2]], bool)> = Vec::new();
            lines.extend(outlines.iter().map(|&i| (&self.regions[i].vertices[..], true)));
            lines.extend(bolts.iter().map(|b| (&b[..], false)));
            for line in &self.lines {
                let is_object = matches!(
                    line.kind,
                    CadLineKind::Liner
                        | CadLineKind::Pile
                        | CadLineKind::Joint
                        | CadLineKind::Geogrid
                );
                if is_object {
                    lines.push((&line.vertices, false));
                }
            }
            if !lines.is_empty() {
                let near = grading.h_near.max(0.02).min(h);
                base = Box::new(DistanceSize::new(near, h, 1.0 + grading.growth, &lines, vec![])?);
            }
        }
        Ok(CompositeSize { base, zones: self.refinement_zones.clone() })
    }

    /// Round openings that get rings of radial elements.
    pub(crate) fn rings(&self, faces: &[RegionFace]) -> Vec<(usize, usize)> {
        if self.radial_layers == 0 {
            return Vec::new();
        }
        let is_round =
            |i: &usize| arc_centers(&self.regions[*i].vertices, true).iter().any(Option::is_some);
        let round = self.excavation_outlines(faces).into_iter().filter(is_round);
        round.map(|i| (i, self.radial_layers)).collect()
    }

    /// Voids and polygons drawn inside other ones, such as pits and tunnels.
    pub(crate) fn excavation_outlines(&self, faces: &[RegionFace]) -> BTreeSet<usize> {
        let voids = (0..self.regions.len()).filter(|&i| self.regions[i].hole);
        let nested = faces.iter().filter(|f| {
            let mut others = self.regions.iter().enumerate().filter(|&(i, _)| i != f.source);
            others.any(|(_, r)| !r.hole && point_in_polygon(f.face.seed, &r.vertices))
        });
        voids.chain(nested.map(|f| f.source)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::transfer_model;
    use tensolyth_mesh::polygon_signed_area;
    use tensolyth_model::PointLoad;

    fn walled_pit() -> Drawing {
        let mut d = Drawing::new(2.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 40.0, 20.0);
        d.add_rectangle("pit", 2, 0.0, 15.0, 8.0, 5.0);
        d.add_line("wall", vec![[8.0, 20.0], [8.0, 11.0]], CadLineKind::Pile);
        d
    }

    fn elements(mesh: &Mesh) -> Vec<([f64; 2], f64)> {
        let mut out = Vec::new();
        for (_, b) in mesh.continuum_blocks() {
            let corners = if b.nen() % 4 == 0 { 4 } else { 3 };
            for el in b.conn.chunks(b.nen()) {
                let pts: Vec<[f64; 2]> = el[..corners].iter().map(|&n| mesh.coords[n]).collect();
                let mean = [0, 1].map(|k| pts.iter().map(|p| p[k]).sum::<f64>() / corners as f64);
                out.push((mean, polygon_signed_area(&pts)));
            }
        }
        out
    }

    #[test]
    fn every_element_shape_fills_the_drawing() {
        let d = walled_pit();
        for shape in [ElementShape::T3, ElementShape::T6, ElementShape::Q4, ElementShape::Q8] {
            let mesh = d.to_mesh(shape.into()).unwrap();
            mesh.validate().unwrap();
            let elements = elements(&mesh);
            assert!(elements.iter().all(|(_, area)| *area > 0.0));
            let area: f64 = elements.iter().map(|(_, area)| area).sum();
            assert!((area - 800.0).abs() < 1e-6);
            assert_eq!(mesh.regions(), [1, 2]);
            for set in ["top", "bottom", "wall", "wall_ifL:face2"] {
                assert!(mesh.edge_sets.contains_key(set), "{shape:?} has no {set}");
            }
        }
    }

    #[test]
    fn grading_refines_around_pit_and_wall_only() {
        let mut d = walled_pit();
        let uniform = elements(&d.to_mesh(ElemType::T3).unwrap()).len();
        d.grading = Some(MeshGrading::default());
        let graded = elements(&d.to_mesh(ElemType::T3).unwrap());
        assert!(2 * graded.len() > 3 * uniform, "{} from {uniform}", graded.len());
        let largest = |near: bool| {
            let selected = graded.iter().filter(|(c, _)| {
                let off = (c[0] - 8.0).abs();
                if near {
                    off < 0.5 && c[1] > 11.0
                } else {
                    off > 20.0
                }
            });
            selected.map(|(_, area)| *area).fold(0.0, f64::max)
        };
        assert!(largest(true) < 0.4, "{}", largest(true));
        assert!(largest(false) > 1.0);
    }

    #[test]
    fn lined_tunnels_get_true_arcs_and_rings() {
        use crate::{TunnelLayout, TunnelSection};
        let section = TunnelSection { center: [0.0, 0.0], parts: 3, ..TunnelSection::default() };
        let layout = TunnelLayout::Excavation { lined: true, interface: true };
        let build = |layers: usize, straight: bool, shape: ElementShape| {
            let mut d = Drawing::new(3.0);
            d.add_rectangle("rock", 1, -30.0, -30.0, 60.0, 60.0);
            d.add_natm_tunnel(&section, layout).unwrap();
            d.radial_layers = layers;
            d.straight_arcs = straight;
            let mesh = d.to_mesh(shape.into()).unwrap();
            mesh.validate().unwrap();
            mesh
        };
        // The crown is an arc around the center of the section.
        let off_arc = |mesh: &Mesh| {
            let crown = mesh.node_sets.iter().filter(|(k, _)| k.contains("heading_lining"));
            let nodes = crown.flat_map(|(_, n)| n).map(|&n| mesh.coords[n]);
            let above = nodes.filter(|p| p[1] > 0.6 * section.radius);
            above.map(|p| (p[0].hypot(p[1]) - section.radius).abs()).fold(0.0, f64::max)
        };
        for shape in [ElementShape::T6, ElementShape::Q8] {
            let plain = build(0, true, shape);
            let radial = build(4, false, shape);
            assert!(off_arc(&plain) > 1e-3, "{}", off_arc(&plain));
            assert!(off_arc(&radial) < 1e-9, "{}", off_arc(&radial));
            assert_eq!(plain.regions(), radial.regions());
            assert_ne!(plain.nn(), radial.nn());
            let angle = tensolyth_mesh::mesh_quality(&radial).min_angle_deg;
            assert!(angle > 20.0, "{shape:?}: {angle}");
        }
    }

    #[test]
    fn point_load_keeps_its_place_across_meshes() {
        let mut d = walled_pit();
        let at = [17.3, 20.0];
        d.load_points.push(at);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mut model = transfer_model(&base, d.to_mesh(ElemType::T6).unwrap());
        let node = crate::nearest_node(&model.mesh, at).unwrap();
        let load = PointLoad { node, at: Some(at), fx: 0.0, fy: -100.0 };
        model.stages[0].loads = vec![StageLoad::Point(load)];
        for size in [3.0, 0.9, 1.7] {
            d.mesh_size = size;
            let mesh = d.remesh(ElemType::T6, Some(&model.mesh)).unwrap();
            model = transfer_model(&model, mesh);
            let StageLoad::Point(p) = &model.stages[0].loads[0] else { panic!() };
            assert_eq!(model.mesh.coords[p.node], at);
        }
        // Moved out of the ground by an edit: reported, not shifted to some other node.
        d.regions[0].vertices[2][1] = 25.0;
        d.regions[0].vertices[3][1] = 25.0;
        assert!(d.to_mesh(ElemType::T6).is_ok(), "now inside the ground");
        d.regions[0].vertices[2][1] = 18.0;
        d.regions[0].vertices[3][1] = 18.0;
        assert!(d.to_mesh(ElemType::T6).is_err());
        model.stages[0].loads.clear();
        d.prune_load_points(&model);
        assert!(d.to_mesh(ElemType::T6).is_ok());
    }
}
