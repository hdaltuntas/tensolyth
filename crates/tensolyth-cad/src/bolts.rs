//! Rock bolts and anchors of a `Drawing`.
//!
//! Bolts with the same tag share one property set (`BoltSpec`) and are installed together. A tieback
//! uses two: its tag for the free length and `{tag}_bond` for the grouted part.

use crate::{default_true, Drawing, RegionFace};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use tensolyth_core::{Result, TensoLythError};
use tensolyth_mesh::{
    add_bar, add_crossing_bolt, add_embedded_bonded_bar, add_unbonded_tendon, merge_bolt_blocks,
    CrossingKind, Domain,
};
use tensolyth_model::Mesh;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoltKind {
    /// Held at both ends only.
    #[default]
    EndAnchored,
    /// Grouted over its whole length, without a face plate.
    FullyBonded,
    /// Free length from the head to a grouted part of `bonded_length`.
    Tieback,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CadBolt {
    pub name: String,
    pub head: [f64; 2],
    pub anchor: [f64; 2],
    #[serde(default = "default_true")]
    pub visible: bool,
    #[serde(default)]
    pub kind: BoltKind,
    /// Grouted length at the anchor end of a `Tieback`.
    #[serde(default)]
    pub bonded_length: f64,
    /// Tag shared with other bolts; `None` uses the name.
    #[serde(default)]
    pub group: Option<String>,
    /// Crosses the ground elements where it lies instead of making the mesh follow it. It may pass
    /// through joints then.
    #[serde(default)]
    pub across: bool,
}

/// Tag of the grouted part of a tieback.
pub fn bond_tag(tag: &str) -> String {
    format!("{tag}_bond")
}

impl CadBolt {
    pub fn tag(&self) -> &str {
        self.group.as_deref().unwrap_or(&self.name)
    }

    pub fn length(&self) -> f64 {
        (self.anchor[0] - self.head[0]).hypot(self.anchor[1] - self.head[1])
    }

    /// Start and end of the grouted part.
    pub fn bonded_part(&self) -> Option<[[f64; 2]; 2]> {
        match self.kind {
            BoltKind::EndAnchored => None,
            BoltKind::FullyBonded => Some([self.head, self.anchor]),
            BoltKind::Tieback => {
                let t = 1.0 - self.bonded_length / self.length();
                let start = [0, 1].map(|k| self.head[k] + t * (self.anchor[k] - self.head[k]));
                Some([start, self.anchor])
            }
        }
    }

    pub(crate) fn validate(&self) -> Result<()> {
        let bonded = self.bonded_length;
        if self.kind == BoltKind::Tieback && !(0.0 < bonded && bonded < self.length()) {
            return Err(TensoLythError::Cad(format!(
                "anchor '{}': the bonded length must be shorter than the anchor",
                self.name
            )));
        }
        Ok(())
    }
}

fn head_set(i: usize) -> String {
    format!("__bolt_h_{i}")
}

fn anchor_set(i: usize) -> String {
    format!("__bolt_a_{i}")
}

fn bond_set(i: usize) -> String {
    format!("__bond_{i}")
}

impl Drawing {
    /// Name `{prefix}_1`, `{prefix}_2`, ... that no bolt or anything else uses yet.
    pub fn new_bolt_tag(&self, prefix: &str) -> String {
        let mut k = 1;
        loop {
            let tag = format!("{prefix}_{k}");
            if self.is_unused(&tag) && self.is_unused(&bond_tag(&tag)) {
                return tag;
            }
            k += 1;
        }
    }

    /// Add bolts from head to anchor under a common tag. They join existing bolts of that tag and
    /// kind; if the tag is taken by anything else, a new one is made from it. Returns the tag.
    pub fn add_bolts(
        &mut self,
        tag: &str,
        kind: BoltKind,
        bonded_length: f64,
        axes: &[([f64; 2], [f64; 2])],
    ) -> Result<String> {
        let same_tag: Vec<&CadBolt> = self.bolts.iter().filter(|b| b.tag() == tag).collect();
        let joins = !same_tag.is_empty() && same_tag.iter().all(|b| b.kind == kind);
        let is_free = self.is_unused(tag) && self.is_unused(&bond_tag(tag));
        let tag = if joins || is_free { tag.to_string() } else { self.new_bolt_tag(tag) };
        let mut added = Vec::with_capacity(axes.len());
        for &(head, anchor) in axes {
            let alone = axes.len() == 1 && !joins;
            let bolt = CadBolt {
                name: tag.clone(),
                head,
                anchor,
                visible: true,
                kind,
                bonded_length,
                group: (!alone).then(|| tag.clone()),
                across: false,
            };
            bolt.validate()?;
            added.push(bolt);
        }
        for mut bolt in added {
            if bolt.group.is_some() {
                bolt.name = self.new_bolt_tag(&tag);
            }
            self.bolts.push(bolt);
        }
        Ok(tag)
    }

    pub(crate) fn add_bolts_to_domain(&self, dom: &mut Domain) {
        for (i, bolt) in self.bolts.iter().enumerate() {
            dom.add_point(bolt.head, head_set(i));
            if bolt.across {
                continue;
            }
            match bolt.bonded_part() {
                Some(part) => dom.add_embedded_line(part.to_vec(), bond_set(i)),
                None => dom.add_point(bolt.anchor, anchor_set(i)),
            };
        }
    }

    pub(crate) fn validate_bolts(&self) -> Result<()> {
        let mut kinds: BTreeMap<&str, BoltKind> = BTreeMap::new();
        for bolt in &self.bolts {
            bolt.validate()?;
            if *kinds.entry(bolt.tag()).or_insert(bolt.kind) != bolt.kind {
                return Err(TensoLythError::Cad(format!(
                    "bolts of group '{}' must all be of the same type",
                    bolt.tag()
                )));
            }
        }
        Ok(())
    }

    /// The head of every bolt and the far end of an end-anchored one must lie in the ground, or they
    /// would hold on to the nearest node, wherever that is. `check_bond` looks after grouted parts.
    pub(crate) fn check_bolt_ends(&self, faces: &[RegionFace]) -> Result<()> {
        for bolt in &self.bolts {
            let anchored = bolt.kind == BoltKind::EndAnchored && !bolt.across;
            let ends = [("head", bolt.head)].into_iter();
            for (what, p) in ends.chain(anchored.then_some(("anchor", bolt.anchor))) {
                if self.point_in(faces, p).is_none() {
                    return Err(TensoLythError::Cad(format!(
                        "the {what} of bolt '{}' at ({:.2}, {:.2}) is outside the ground",
                        bolt.name, p[0], p[1]
                    )));
                }
            }
        }
        Ok(())
    }

    /// Add the bolt elements to a mesh of `add_bolts_to_domain`, after all interfaces.
    pub(crate) fn add_bolt_elements(&self, mut mesh: Mesh) -> Result<Mesh> {
        for (i, bolt) in self.bolts.iter().enumerate() {
            let node = |mesh: &Mesh, set: String| {
                let nodes = mesh.node_sets.get(&set);
                nodes.and_then(|n| n.first().copied()).ok_or_else(|| {
                    TensoLythError::Cad(format!("bolt '{}' has no mesh node", bolt.name))
                })
            };
            let head = node(&mesh, head_set(i))?;
            if bolt.across {
                let bond_tag = bond_tag(bolt.tag());
                let kind = match bolt.kind {
                    BoltKind::EndAnchored => CrossingKind::Ends,
                    BoltKind::FullyBonded => CrossingKind::Bonded,
                    BoltKind::Tieback => {
                        CrossingKind::Tieback { bonded: bolt.bonded_length, bond_tag: &bond_tag }
                    }
                };
                mesh =
                    add_crossing_bolt(&mesh, bolt.head, bolt.anchor, Some(head), kind, bolt.tag())?;
                continue;
            }
            let Some(part) = bolt.bonded_part() else {
                let anchor = node(&mesh, anchor_set(i))?;
                if head != anchor {
                    mesh = add_bar(&mesh, head, anchor, bolt.tag())?;
                }
                continue;
            };

            check_bond(&mesh, bolt, &bond_set(i), part)?;
            if bolt.kind == BoltKind::FullyBonded {
                mesh = add_embedded_bonded_bar(&mesh, &bond_set(i), bolt.tag())?;
                continue;
            }
            mesh = add_embedded_bonded_bar(&mesh, &bond_set(i), &bond_tag(bolt.tag()))?;
            // BOND4 is [host, host, slip, slip], starting where the free length ends.
            let tail = mesh.blocks.last().map(|b| [b.conn[0], b.conn[2]]);
            if let Some([host, slip]) = tail {
                mesh = add_unbonded_tendon(&mesh, head, host, slip, bolt.tag())?;
            }
        }
        merge_bolt_blocks(&mut mesh);
        mesh.node_sets.retain(|name, _| !name.starts_with("__"));
        mesh.edge_sets.retain(|name, _| !name.starts_with("__"));
        Ok(mesh)
    }
}

/// The grout must hold on to one unbroken line of ground nodes.
fn check_bond(mesh: &Mesh, bolt: &CadBolt, set: &str, part: [[f64; 2]; 2]) -> Result<()> {
    let edges = mesh.edge_sets.get(set).map(Vec::as_slice).unwrap_or(&[]);
    let length = |a: [f64; 2], b: [f64; 2]| (b[0] - a[0]).hypot(b[1] - a[1]);
    let meshed: f64 = edges.iter().map(|e| length(mesh.coords[e[0]], mesh.coords[e[1]])).sum();
    let whole = length(part[0], part[1]);
    let unbroken = edges.windows(2).all(|w| w[0][1] == w[1][0]);
    if unbroken && (meshed - whole).abs() <= 1e-3 * whole {
        return Ok(());
    }
    Err(TensoLythError::Cad(format!(
        "the bonded part of '{}' must lie in the ground, without passing through a void, a joint, \
         or a wall with interfaces",
        bolt.name
    )))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{transfer_model, CadLineKind};
    use tensolyth_core::ElemType;
    use tensolyth_model::Model;

    fn walled_pit() -> Drawing {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 12.0);
        d.add_line("wall", vec![[8.0, 12.0], [8.0, 3.0]], CadLineKind::Pile);
        d.add_line("layer", vec![[0.0, 7.0], [20.0, 7.0]], CadLineKind::Split);
        d
    }

    fn elements(mesh: &Mesh, tag: &str) -> (ElemType, usize) {
        let mut blocks = mesh.blocks.iter().filter(|b| b.tag.as_deref() == Some(tag));
        let block = blocks.next().unwrap();
        assert!(blocks.next().is_none(), "one block per tag");
        (block.etype, block.ne())
    }

    #[test]
    fn tieback_row_shares_properties_and_does_not_split_the_ground() {
        let mut d = walled_pit();
        let regions = d.region_faces(None).unwrap().len();
        let axes = [([8.0, 10.0], [16.0, 6.0]), ([8.0, 8.5], [16.0, 4.5])];
        let tag = d.add_bolts("row", BoltKind::Tieback, 4.0, &axes).unwrap();
        assert_eq!(tag, "row");
        assert_eq!(d.region_faces(None).unwrap().len(), regions);

        let mesh = d.to_mesh(ElemType::T6).unwrap();
        assert_eq!(elements(&mesh, "row"), (ElemType::Tendon3, 2));
        let (kind, n) = elements(&mesh, "row_bond");
        assert!(kind == ElemType::Bond4 && n >= 8);
        assert!(mesh.edge_sets.keys().all(|k| !k.starts_with("__")));

        // The tendon pulls on the wall itself, not on the ground behind its interface.
        let wall = mesh.blocks.iter().find(|b| b.tag.as_deref() == Some("wall")).unwrap();
        let row = mesh.blocks.iter().find(|b| b.tag.as_deref() == Some("row")).unwrap();
        for tendon in row.conn.chunks(3) {
            assert!(wall.conn.contains(&tendon[0]));
        }
    }

    #[test]
    fn bolts_join_only_their_own_kind() {
        let mut d = walled_pit();
        let axis = |y: f64| [([10.0, y], [13.0, y])];
        let bonded = BoltKind::FullyBonded;
        assert_eq!(d.add_bolts("nail", bonded, 0.0, &axis(10.0)).unwrap(), "nail");
        assert_eq!(d.add_bolts("nail", bonded, 0.0, &axis(9.0)).unwrap(), "nail");
        let other = BoltKind::EndAnchored;
        assert_eq!(d.add_bolts("nail", other, 0.0, &axis(8.0)).unwrap(), "nail_2");
        assert_ne!(d.add_bolts("wall", other, 0.0, &axis(5.0)).unwrap(), "wall");
        let mut names: Vec<&str> = d.bolts.iter().map(|b| b.name.as_str()).collect();
        names.sort_unstable();
        names.dedup();
        assert_eq!(names.len(), 4);
        let mesh = d.to_mesh(ElemType::T6).unwrap();
        assert_eq!(elements(&mesh, "nail").0, ElemType::Bond4);
        assert_eq!(elements(&mesh, "nail_2"), (ElemType::Bar2, 1));
    }

    #[test]
    fn impossible_bonds_are_refused() {
        let mut d = walled_pit();
        let axis = [([8.0, 10.0], [16.0, 6.0])];
        assert!(d.add_bolts("a", BoltKind::Tieback, 9.0, &axis).is_err());
        assert!(d.bolts.is_empty());
        let through_wall = [([6.0, 9.0], [12.0, 9.0])];
        d.add_bolts("a", BoltKind::FullyBonded, 0.0, &through_wall).unwrap();
        assert!(d.to_mesh(ElemType::T6).is_err());
    }

    #[test]
    fn ends_outside_the_ground_are_refused() {
        let mesh_with = |kind: BoltKind, axis: ([f64; 2], [f64; 2])| {
            let mut d = walled_pit();
            d.add_circular_tunnel("void", 15.0, 6.0, 1.5, 24);
            d.add_bolts("a", kind, 2.0, &[axis]).unwrap();
            d.to_mesh(ElemType::T6)
        };
        let ends = BoltKind::EndAnchored;
        assert!(mesh_with(ends, ([15.0, 7.5], [15.0, 10.0])).is_ok(), "from the crown up");
        assert!(mesh_with(ends, ([8.0, 12.0], [10.0, 10.0])).is_ok(), "from the surface down");
        assert!(mesh_with(ends, ([15.0, 6.0], [15.0, 10.0])).is_err(), "head in the void");
        assert!(mesh_with(ends, ([10.0, 13.0], [10.0, 9.0])).is_err(), "head above the ground");
        assert!(mesh_with(ends, ([10.0, 9.0], [22.0, 9.0])).is_err(), "anchor beside the ground");
        assert!(mesh_with(BoltKind::Tieback, ([15.0, 6.0], [10.0, 9.0])).is_err());
    }

    #[test]
    fn bolts_across_the_mesh_leave_it_as_it_is() {
        let mut d = walled_pit();
        d.add_line("fault", vec![[10.0, 0.0], [14.0, 12.0]], CadLineKind::Joint);
        let nodes = |d: &Drawing| {
            let mesh = d.to_mesh(ElemType::T6).unwrap();
            let ground: std::collections::BTreeSet<usize> =
                mesh.continuum_blocks().flat_map(|(_, b)| b.conn.clone()).collect();
            (ground.len(), mesh)
        };
        // Heads on the wall get a node, and nothing else of the bolts does.
        let axes = [([8.0, 10.0], [16.0, 6.0]), ([8.0, 8.5], [16.0, 4.5])];
        d.load_points = axes.iter().map(|a| a.0).collect();
        let (before, _) = nodes(&d);
        d.load_points.clear();
        d.add_bolts("row", BoltKind::Tieback, 6.0, &axes).unwrap();
        d.bolts.iter_mut().for_each(|b| b.across = true);
        let (after, mesh) = nodes(&d);
        assert_eq!(before, after);
        mesh.validate().unwrap();
        assert_eq!(elements(&mesh, "row"), (ElemType::Tendon3, 2));
        assert!(elements(&mesh, "row_bond").1 >= 10 && mesh.hanging.len() >= 12);
        let wall = mesh.blocks.iter().find(|b| b.tag.as_deref() == Some("wall")).unwrap();
        let row = mesh.blocks.iter().find(|b| b.tag.as_deref() == Some("row")).unwrap();
        assert!(row.conn.chunks(3).all(|t| wall.conn.contains(&t[0])));
    }

    #[test]
    fn new_anchor_is_activated_even_if_its_properties_exist() {
        let mut d = walled_pit();
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let remesh = |d: &Drawing, m: &Model| {
            transfer_model(m, d.remesh(ElemType::T6, Some(&m.mesh)).unwrap())
        };
        let mut model = remesh(&d, &base);
        let mut spec = crate::default_bolt_spec("row", false);
        spec.pretension = 80.0;
        model.bolts.insert("row".into(), spec);
        let axis = [([8.0, 10.0], [16.0, 6.0])];
        d.add_bolts("row", BoltKind::Tieback, 4.0, &axis).unwrap();
        let mut model = remesh(&d, &model);
        assert_eq!(model.bolts["row"].pretension, 80.0);
        assert!(model.bolts["row_bond"].bond.is_some());
        for tag in ["row", "row_bond"] {
            assert!(model.stages.last().unwrap().active_structures.contains(tag));
        }
        // Taken out of every stage, it stays out on the next mesh.
        for stage in &mut model.stages {
            stage.active_structures.retain(|t| !t.starts_with("row"));
        }
        let model = remesh(&d, &model);
        assert!(model.stages.iter().all(|s| !s.active_structures.contains("row")));
    }
}
