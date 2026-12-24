//! Placing a tunnel in a `Drawing` and generating its construction stages.

use crate::transfer::supported_by;
use crate::{CadLineKind, CadRegion, Drawing, TunnelSection};
use std::collections::BTreeSet;
use tensolyth_core::{Result, TensoLythError};
use tensolyth_model::{Model, Stage};

/// What to draw for a `TunnelSection`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TunnelLayout {
    /// Outline of a void that is open from the start.
    Void { lined: bool },
    /// Ground to excavate, divided into the parts of the section.
    Excavation { lined: bool, interface: bool },
}

/// Part of a tunnel in the drawing, to be excavated and supported in one step.
#[derive(Debug, Clone, PartialEq)]
pub struct PlacedPart {
    /// `heading`, `bench`, or `invert`; empty if the tunnel is excavated at once.
    pub name: &'static str,
    pub outline: Vec<[f64; 2]>,
    /// Names of the lining lines and tags of the bolts to install after excavating the part.
    pub supports: Vec<String>,
}

/// Tunnel in the drawing with its parts from top to bottom.
#[derive(Debug, Clone, PartialEq)]
pub struct PlacedTunnel {
    pub name: String,
    pub parts: Vec<PlacedPart>,
}

impl Drawing {
    /// Draw a tunnel. Each lining piece is a separate line, so that it can be installed with its
    /// part; an interface runs along all of them without a break.
    pub fn add_natm_tunnel(
        &mut self,
        section: &TunnelSection,
        layout: TunnelLayout,
    ) -> Result<PlacedTunnel> {
        let (hole, lined, interface) = match layout {
            TunnelLayout::Void { lined } => (true, lined, false),
            TunnelLayout::Excavation { lined, interface } => (false, lined, interface),
        };
        let parts = if hole {
            let whole = TunnelSection {
                parts: 1,
                ..section.clone()
            };
            whole.excavation_parts()?
        } else {
            section.excavation_parts()?
        };

        let name = self.unused_name(&section.name);
        self.regions.push(CadRegion {
            id: if hole { 0 } else { self.next_region_id() },
            name: name.clone(),
            vertices: section.outline()?,
            hole,
            visible: true,
            edge_names: Vec::new(),
        });
        let mut placed = Vec::with_capacity(parts.len());
        for (i, part) in parts.iter().enumerate() {
            let prefix = [name.as_str(), part.name].join(if part.name.is_empty() { "" } else { "_" });
            if i + 1 < parts.len() {
                // The floor is the lowest edge of the part, between its two lowest points.
                let mut ends = part.outline.clone();
                ends.sort_by(|a, b| a[1].total_cmp(&b[1]));
                let floor = ends[..2].to_vec();
                self.add_line(format!("{prefix}_floor"), floor, CadLineKind::Split);
            }
            let mut supports = Vec::new();
            if lined {
                let sides: &[&str] = match part.perimeter.len() {
                    2 => &["_left", "_right"],
                    _ => &[""],
                };
                for (piece, side) in part.perimeter.iter().zip(sides) {
                    let line = format!("{prefix}_lining{side}");
                    self.add_line(line, piece.clone(), CadLineKind::Liner);
                    if let Some(line) = self.lines.last_mut() {
                        line.ring = interface.then(|| name.clone());
                        supports.push(line.name.clone());
                    }
                }
            }
            placed.push(PlacedPart {
                name: part.name,
                outline: part.outline.clone(),
                supports,
            });
        }
        Ok(PlacedTunnel {
            name,
            parts: placed,
        })
    }
}

/// Append the stages that excavate and support a tunnel part by part. `model` must have been meshed
/// from the drawing with the tunnel.
///
/// Each part takes two stages: excavation, which releases the share `relaxation` of the forces the
/// ground had there, and installation of the supports, which take part in carrying the rest. Without
/// supports or relaxation, one stage does it all. Earlier stages keep the ground in place.
pub fn append_tunnel_stages(
    model: &mut Model,
    tunnel: &PlacedTunnel,
    relaxation: f64,
) -> Result<()> {
    if !(0.0..1.0).contains(&relaxation) {
        return Err(TensoLythError::Cad(
            "the released share must be at least 0 and less than 1".into(),
        ));
    }
    let mut stage = match model.stages.last() {
        Some(last) => last.clone(),
        None => Stage::new(""),
    };
    let mut active = match &stage.active_regions {
        Some(active) => active.clone(),
        None => model.mesh.regions().into_iter().collect(),
    };
    let mut steps: Vec<(BTreeSet<i32>, BTreeSet<String>)> = Vec::new();
    for part in &tunnel.parts {
        let regions = crate::regions::regions_inside(&model.mesh, &part.outline);
        if regions.is_empty() {
            return Err(TensoLythError::Cad(format!(
                "tunnel '{}' has no ground to excavate",
                tunnel.name
            )));
        }
        active.retain(|r| !regions.contains(r));
        let tags = model.mesh.structural_blocks().filter_map(|(_, b)| b.tag.as_ref());
        let supports = tags
            .filter(|tag| part.supports.iter().any(|s| supported_by(tag, s)))
            .cloned()
            .collect();
        steps.push((active.clone(), supports));
    }
    if active.is_empty() {
        return Err(TensoLythError::Cad(
            "draw the ground around the tunnel before generating its stages".into(),
        ));
    }

    // Meshing has put the new supports into the last stage.
    let is_new = |tag: &String| steps.iter().any(|(_, supports)| supports.contains(tag));
    for earlier in &mut model.stages {
        earlier.active_structures.retain(|t| !is_new(t));
    }
    stage.active_structures.retain(|t| !is_new(t));

    for (part, (active, supports)) in tunnel.parts.iter().zip(steps) {
        let name = [tunnel.name.as_str(), part.name].join(" ");
        let name = name.trim_end();
        let split = relaxation > 0.0 && !supports.is_empty();
        stage = stage.following(format!("{name} excavation"));
        stage.active_regions = Some(active);
        if split {
            stage.load_split = relaxation;
            model.stages.push(stage.clone());
            stage = stage.following(format!("{name} support"));
        }
        stage.active_structures.extend(supports);
        model.stages.push(stage.clone());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{transfer_model, BoltKind, TunnelShape};
    use tensolyth_core::ElemType;
    use tensolyth_mesh::polygon_signed_area;

    fn section(parts: u8) -> TunnelSection {
        TunnelSection {
            parts,
            heading_level: -0.5,
            ..TunnelSection::default()
        }
    }

    fn length(line: &[[f64; 2]]) -> f64 {
        let piece = |w: &[[f64; 2]]| (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]);
        line.windows(2).map(piece).sum()
    }

    #[test]
    fn parts_make_up_the_whole_section() {
        let shapes = [TunnelShape::Natm, TunnelShape::Circle];
        for (shape, count) in shapes.into_iter().flat_map(|s| [(s, 1), (s, 2), (s, 3)]) {
            // -2.0 is exactly at the wall feet of the default section, -0.5 is not at a vertex.
            let s = TunnelSection {
                shape,
                ..section(count)
            };
            let outline = s.outline().unwrap();
            let parts = s.excavation_parts().unwrap();
            assert_eq!(parts.len(), count as usize);
            let area: f64 = parts.iter().map(|p| polygon_signed_area(&p.outline)).sum();
            assert!((area - polygon_signed_area(&outline)).abs() < 1e-3);
            let mut closed = outline.clone();
            closed.push(outline[0]);
            let along: f64 = parts.iter().flat_map(|p| &p.perimeter).map(|l| length(l)).sum();
            assert!((along - length(&closed)).abs() < 1e-3);
            let pieces: Vec<usize> = parts.iter().map(|p| p.perimeter.len()).collect();
            assert_eq!(pieces, [vec![1], vec![1, 1], vec![1, 2, 1]][count as usize - 1]);
        }
    }

    #[test]
    fn levels_outside_the_section_are_refused() {
        let refused = |heading_level: f64, invert_level: f64| {
            let s = TunnelSection {
                heading_level,
                invert_level,
                ..section(3)
            };
            s.excavation_parts().is_err()
        };
        assert!(!refused(0.0, -2.0));
        assert!(refused(5.5, -2.0));
        assert!(refused(0.0, -3.2));
        assert!(refused(-2.0, 0.0));
        assert!(refused(-1.0, -1.0));
    }

    /// Tunnel below a layer contact that crosses its heading, with bolts in the heading.
    fn staged(interface: bool, relaxation: f64) -> (Model, PlacedTunnel) {
        let mut d = Drawing::new(2.0);
        d.add_rectangle("lower", 1, -25.0, -35.0, 50.0, 23.0);
        d.add_rectangle("upper", 2, -25.0, -12.0, 50.0, 12.0);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let model = transfer_model(&base, d.to_mesh(ElemType::T6).unwrap());
        let layout = TunnelLayout::Excavation {
            lined: true,
            interface,
        };
        let mut tunnel = d.add_natm_tunnel(&section(3), layout).unwrap();
        let axes = [([0.0, -10.0], [0.0, -6.0])];
        let tag = d.add_bolts("roof", BoltKind::FullyBonded, 0.0, &axes).unwrap();
        tunnel.parts[0].supports.push(tag);
        let mesh = d.remesh(ElemType::T6, Some(&model.mesh)).unwrap();
        let mut model = transfer_model(&model, mesh);
        append_tunnel_stages(&mut model, &tunnel, relaxation).unwrap();
        (model, tunnel)
    }

    #[test]
    fn stages_follow_the_parts() {
        let (model, _) = staged(true, 0.4);
        model.validate().unwrap();
        let first = model.stages.len() - 6;
        let names: Vec<&str> = model.stages[first..].iter().map(|s| s.name.as_str()).collect();
        assert_eq!(
            names,
            [
                "NATM heading excavation",
                "NATM heading support",
                "NATM bench excavation",
                "NATM bench support",
                "NATM invert excavation",
                "NATM invert support",
            ]
        );
        assert!(model.stages[..first].iter().all(|s| s.active_structures.is_empty()));
        let splits: Vec<f64> = model.stages[first..].iter().map(|s| s.load_split).collect();
        assert_eq!(splits, [0.4, 1.0, 0.4, 1.0, 0.4, 1.0]);

        // The heading consists of two layers; both go at once.
        let regions = |i: usize| model.stages[first + i].active_regions.clone().unwrap().len();
        let all = model.mesh.regions().len();
        assert_eq!([0, 2, 4].map(|i| all - regions(i)), [2, 3, 4]);
        assert_eq!([1, 3, 5].map(|i| all - regions(i)), [2, 3, 4]);

        let supports = |i: usize| -> Vec<&str> {
            let stage = &model.stages[first + i].active_structures;
            stage.iter().map(String::as_str).collect()
        };
        assert!(supports(0).is_empty());
        let heading = ["NATM_heading_lining", "NATM_heading_lining_ifR", "roof"];
        assert_eq!(supports(1), heading);
        assert_eq!(supports(2), heading);
        assert_eq!(supports(5).len(), 9);
    }

    #[test]
    fn one_stage_per_part_without_relaxation() {
        let (model, tunnel) = staged(false, 0.0);
        let last = &model.stages[model.stages.len() - 3..];
        let names: Vec<&str> = last.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names[0], "NATM heading excavation");
        assert!(last.iter().all(|s| s.load_split == 1.0 && !s.active_structures.is_empty()));
        assert!(append_tunnel_stages(&mut model.clone(), &tunnel, 1.0).is_err());
    }

    #[test]
    fn interface_runs_around_the_lining_without_a_break() {
        let (model, _) = staged(true, 0.4);
        let mut faces: [Vec<usize>; 2] = Default::default();
        for (_, b) in model.mesh.structural_blocks().filter(|(_, b)| b.is_interface()) {
            for el in b.conn.chunks(6) {
                faces[0].extend(&el[..3]);
                faces[1].extend(&el[3..]);
                // The first face belongs to the lining, the second to the ground outside.
                let lining = b.tag.as_deref().unwrap().strip_suffix("_ifR").unwrap();
                assert!(model.mesh.node_sets[lining].contains(&el[0]));
            }
        }
        let [inner, outer] = faces.map(BTreeSet::from_iter);
        assert!(!inner.is_empty() && inner.is_disjoint(&outer));
        assert_eq!(inner.len(), outer.len());
    }
}
