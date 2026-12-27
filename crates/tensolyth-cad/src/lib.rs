//! TensoLyth 2D parametric CAD modeler, NATM tunnel & composite lining designers,
//! remesh transfer, and DXF exchange.
//!
//! Fixes audited bugs (CAD Finding #8):
//! - `Drawing::rename_region` updates `material_assignments` AND `disturbance_regions`.
//! - `LiningSystem::validate()` validates all geometric/material properties upfront.

pub mod bolts;
pub mod boundary;
pub mod dxf_exchange;
pub mod edit;
mod geom;
pub mod meshing;
pub mod natm;
pub mod network;
pub mod regions;
mod sides;
pub mod snap;
pub mod transfer;
pub mod tunnel;

pub use bolts::*;
pub use boundary::*;
pub use dxf_exchange::*;
pub use edit::*;
pub use geom::is_simple_polygon;
pub use meshing::*;
pub use natm::*;
pub use network::*;
pub use regions::*;
pub use snap::*;
pub use transfer::*;
pub use tunnel::*;

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_mesh::{
    add_bars_along, add_beams, circle, hold_interface, insert_interface, insert_joined_interface,
    insert_joints, unstructured_mesh_sized, Domain, InterfaceSide, RefinementZone,
};
use tensolyth_model::{ConcreteSection, LinerSection, LinerSpec, Mesh, SteelSection};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CadRegion {
    pub id: i32,
    pub name: String,
    pub vertices: Vec<[f64; 2]>,
    #[serde(default)]
    pub hole: bool,
    #[serde(default = "default_true")]
    pub visible: bool,
    #[serde(default)]
    pub edge_names: Vec<Option<String>>,
}

fn default_true() -> bool {
    true
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[derive(Default)]
pub enum CadLineKind {
    #[default]
    Constraint,
    Split,
    Liner,
    Pile,
    /// Rock joint, fault, or other contact between ground and ground.
    Joint,
    /// Geotextile or geogrid, which takes tension only.
    Geogrid,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CadLine {
    pub name: String,
    pub vertices: Vec<[f64; 2]>,
    #[serde(default)]
    pub kind: CadLineKind,
    #[serde(default)]
    pub add_interfaces: bool,
    /// Lines of a common ring share one unbroken interface on their right side, which is the outside
    /// of a ring drawn counterclockwise.
    #[serde(default)]
    pub ring: Option<String>,
    #[serde(default = "default_true")]
    pub visible: bool,
}

/// Parametric 2D geotechnical CAD drawing with undo-friendly value semantics.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Drawing {
    pub regions: Vec<CadRegion>,
    pub lines: Vec<CadLine>,
    pub bolts: Vec<CadBolt>,
    pub refinement_zones: Vec<RefinementZone>,
    pub material_assignments: BTreeMap<String, String>,
    pub disturbance_regions: Vec<String>,
    pub mesh_size: f64,
    /// Picked boundary pieces that restraints, loads, and seepage conditions refer to by name.
    #[serde(default)]
    pub boundary_groups: Vec<BoundaryGroup>,
    #[serde(default)]
    pub element: ElementShape,
    #[serde(default)]
    pub grading: Option<MeshGrading>,
    /// Leave mesh nodes on the straight pieces of circles and vaults instead of the true arc.
    #[serde(default)]
    pub straight_arcs: bool,
    /// Largest number of rings of radial elements around tunnels and shafts.
    #[serde(default)]
    pub radial_layers: usize,
    /// Positions of point loads, where the mesh gets nodes.
    #[serde(default)]
    pub load_points: Vec<[f64; 2]>,
    #[serde(default)]
    pub networks: Vec<JointNetwork>,
}

impl Drawing {
    /// `wanted`, or a numbered variant if something in the drawing already has that name. Names
    /// become mesh sets, so equal names would merge.
    fn unused_name(&self, wanted: &str) -> String {
        let mut name = wanted.to_string();
        let mut k = 2;
        while !self.is_unused(&name) {
            name = format!("{wanted}_{k}");
            k += 1;
        }
        name
    }

    fn is_unused(&self, n: &str) -> bool {
        let is_bolt = |b: &CadBolt| b.name == n || b.tag() == n || bond_tag(b.tag()) == n;
        !self.regions.iter().any(|r| r.name == n)
            && !self.lines.iter().any(|l| l.name == n)
            && !self.bolts.iter().any(is_bolt)
            && !self.boundary_groups.iter().any(|g| g.name == n)
            && !self.networks.iter().any(|j| j.name == n)
    }

    /// Whether both drawings give the same mesh, whatever is hidden.
    pub fn same_geometry(&self, other: &Self) -> bool {
        let shown = |d: &Self| {
            let mut d = d.clone();
            d.regions.iter_mut().for_each(|r| r.visible = true);
            d.lines.iter_mut().for_each(|l| l.visible = true);
            d.bolts.iter_mut().for_each(|b| b.visible = true);
            d.networks.iter_mut().for_each(|n| n.visible = true);
            d
        };
        shown(self) == shown(other)
    }

    pub fn new(mesh_size: f64) -> Self {
        Self { mesh_size: mesh_size.max(0.05), ..Self::default() }
    }

    pub fn add_rectangle(
        &mut self,
        name: impl Into<String>,
        id: i32,
        x0: f64,
        y0: f64,
        w: f64,
        h: f64,
    ) {
        let name = self.unused_name(&name.into());
        self.regions.push(CadRegion {
            id,
            name,
            vertices: vec![[x0, y0], [x0 + w, y0], [x0 + w, y0 + h], [x0, y0 + h]],
            hole: false,
            visible: true,
            edge_names: vec![
                Some("bottom".into()),
                Some("right".into()),
                Some("top".into()),
                Some("left".into()),
            ],
        });
    }

    pub fn add_polygon(
        &mut self,
        name: impl Into<String>,
        id: i32,
        vertices: Vec<[f64; 2]>,
        hole: bool,
    ) {
        let name_s = self.unused_name(&name.into());
        let edge_names = auto_classify_polygon_edges(&name_s, &vertices, hole);
        self.regions.push(CadRegion {
            id,
            name: name_s,
            vertices,
            hole,
            visible: true,
            edge_names,
        });
    }

    pub fn add_circular_tunnel(
        &mut self,
        name: impl Into<String>,
        cx: f64,
        cy: f64,
        r: f64,
        n: usize,
    ) {
        let name = self.unused_name(&name.into());
        self.regions.push(CadRegion {
            id: 0,
            name,
            vertices: circle(cx, cy, r, n),
            hole: true,
            visible: true,
            edge_names: Vec::new(),
        });
    }

    pub fn add_line(
        &mut self,
        name: impl Into<String>,
        vertices: Vec<[f64; 2]>,
        kind: CadLineKind,
    ) {
        let name = self.unused_name(&name.into());
        self.lines.push(CadLine {
            name,
            vertices,
            kind,
            add_interfaces: kind == CadLineKind::Pile,
            ring: None,
            visible: true,
        });
    }

    /// Add a single end-anchored bolt; see `add_bolts` for the other types and for groups.
    pub fn add_bolt(&mut self, name: impl Into<String>, head: [f64; 2], anchor: [f64; 2]) {
        let name = self.unused_name(&name.into());
        self.bolts.push(CadBolt {
            name,
            head,
            anchor,
            visible: true,
            kind: BoltKind::EndAnchored,
            bonded_length: 0.0,
            group: None,
            across: false,
        });
    }

    pub fn add_refinement_zone(
        &mut self,
        name: impl Into<String>,
        center: [f64; 2],
        radius: f64,
        h_local: f64,
    ) {
        self.refinement_zones.push(RefinementZone {
            name: name.into(),
            center,
            radius: radius.max(0.1),
            h_local: h_local.max(0.05),
        });
    }

    /// Rename a region while keeping `material_assignments`, `disturbance_regions`,
    /// `edge_names`, and `boundary_groups` in sync.
    pub fn rename_region(&mut self, old: &str, new: &str) {
        if old == new || new.trim().is_empty() || self.regions.iter().any(|r| r.name == new) {
            return;
        }
        let old_prefix = format!("{old}_edge_");
        let new_prefix = format!("{new}_edge_");
        let rename_edge = |name: &mut String| {
            if let Some(rest) = name.strip_prefix(&old_prefix) {
                *name = format!("{new_prefix}{rest}");
            }
        };
        for r in &mut self.regions {
            if r.name == old {
                r.name = new.to_string();
                for edge in r.edge_names.iter_mut().flatten() {
                    rename_edge(edge);
                }
            }
        }
        if let Some(mat) = self.material_assignments.remove(old) {
            self.material_assignments.insert(new.to_string(), mat);
        }
        for d in &mut self.disturbance_regions {
            if d == old {
                *d = new.to_string();
            }
        }
        for group in &mut self.boundary_groups {
            for span in &mut group.spans {
                rename_edge(&mut span.edge);
            }
        }
    }

    /// Boundary geometry of the drawing. `Domain::polygons` has the same order as `regions`.
    pub(crate) fn domain(&self) -> Domain {
        let mut dom = Domain::new();
        for r in &self.regions {
            dom.add_polygon(
                r.vertices.clone(),
                r.id,
                r.hole,
                Some(r.name.clone()),
                sides::mesh_edge_names(r),
            );
        }
        for line in &self.lines {
            dom.add_line(line.vertices.clone(), line.name.clone());
        }
        self.add_bolts_to_domain(&mut dom);
        self.add_load_points_to_domain(&mut dom);
        dom
    }

    /// Compile this CAD drawing into a conforming T6/T3 finite element `Mesh` (including
    /// local circular refinement zones, liners, piles with optional double-sided interfaces, and bolts).
    ///
    /// Every minimal closed face becomes its own region; see `region_faces`.
    pub fn to_mesh(&self, etype: ElemType) -> Result<Mesh> {
        self.remesh(etype, None)
    }

    /// Like `to_mesh`, but keeps the region IDs of `previous`, the mesh of this drawing before the
    /// latest edits, so `transfer_model` can carry region assignments over.
    pub fn remesh(&self, etype: ElemType, previous: Option<&Mesh>) -> Result<Mesh> {
        self.validate_bolts()?;
        let mut dom = self.domain();
        let faces = self.number_faces(&dom, previous)?;
        self.check_bolt_ends(&faces)?;
        for f in &faces {
            dom.add_seed(f.face.seed, f.region);
        }
        dom.curved = !self.straight_arcs;
        dom.rings = self.rings(&faces);

        let sz = self.size_field(&faces)?;
        let mut jointed = dom.clone();
        self.add_networks_to_domain(&mut jointed)?;
        let mut mesh = unstructured_mesh_sized(&jointed, &sz, etype)?;
        self.check_load_points(&mesh)?;
        sides::add_side_sets(self, &dom, &mut mesh);
        boundary::add_group_sets(self, &dom, &mut mesh);

        // Supports lie on the nodes the lines were meshed with, so that they hold on to each other
        // where they meet, whichever was drawn first. Interfaces give the ground beside them nodes
        // of its own, and the interfaces of later lines have to join that ground.
        let is_support = |l: &&CadLine| {
            matches!(l.kind, CadLineKind::Liner | CadLineKind::Pile | CadLineKind::Geogrid)
                && mesh.edge_sets.contains_key(&l.name)
        };
        let supports: Vec<&CadLine> = self.lines.iter().filter(is_support).collect();
        let ground_set = |name: &str| format!("__ground_{name}");
        let mut meshed: BTreeMap<&str, (Vec<Vec<usize>>, Vec<usize>)> = BTreeMap::new();
        for line in &supports {
            let edges = mesh.edge_sets[&line.name].clone();
            let nodes = mesh.node_sets.get(&line.name).cloned().unwrap_or_default();
            mesh.edge_sets.insert(ground_set(&line.name), edges.clone());
            meshed.insert(&line.name, (edges, nodes));
        }

        let mut rings: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
        for line in supports {
            let (edges, nodes) = &meshed[line.name.as_str()];
            mesh.edge_sets.insert(line.name.clone(), edges.clone());
            mesh.node_sets.insert(line.name.clone(), nodes.clone());
            mesh = match line.kind {
                CadLineKind::Geogrid => add_bars_along(&mesh, &line.name, &line.name)?,
                _ => add_beams(&mesh, &line.name, &line.name)?,
            };
            if let Some(ring) = &line.ring {
                rings.entry(ring).or_default().push(&line.name);
            }
            if !line.add_interfaces {
                continue;
            }
            let along = ground_set(&line.name);
            let mut sides = vec![("ifL", InterfaceSide::Left)];
            if line.ring.is_none() {
                sides.push(("ifR", InterfaceSide::Right));
            }
            for (suffix, side) in sides {
                let tag = format!("{}_{suffix}", line.name);
                mesh = insert_interface(&mesh, &along, &tag, side)?;
                let ground = mesh.edge_sets[&along].clone();
                hold_interface(&mut mesh, &tag, &ground, edges);
            }
        }

        for lines in rings.values() {
            let parts: Vec<(String, String)> =
                lines.iter().map(|l| (ground_set(l), format!("{l}_ifR"))).collect();
            let parts: Vec<(&str, &str)> =
                parts.iter().map(|(set, tag)| (set.as_str(), tag.as_str())).collect();
            mesh = insert_joined_interface(&mesh, &parts, InterfaceSide::Right)?;
            for (line, (set, tag)) in lines.iter().zip(&parts) {
                let ground = mesh.edge_sets[*set].clone();
                hold_interface(&mut mesh, tag, &ground, &meshed[line].0);
            }
        }

        let drawn = self.lines.iter().filter(|l| l.kind == CadLineKind::Joint).map(|l| &l.name);
        if let Some(name) = drawn.clone().find(|n| !mesh.edge_sets.contains_key(*n)) {
            return Err(TensoLythError::Cad(format!("joint '{name}' lies outside the ground")));
        }
        let networks = self.networks.iter().map(|n| &n.name);
        // A small area may have no joints.
        let networks = networks.filter(|n| mesh.edge_sets.contains_key(*n));
        let joints: Vec<(&str, &str)> =
            drawn.chain(networks).map(|n| (n.as_str(), n.as_str())).collect();
        if !joints.is_empty() {
            mesh = insert_joints(&mesh, &joints)?;
        }

        self.add_bolt_elements(mesh)
    }
}

/// Composite NATM tunnel lining designer (shotcrete + steel ribs).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LiningSystem {
    pub name: String,
    pub thickness: f64,
    pub e_shotcrete: f64,
    pub nu: f64,
    pub unit_weight: f64,
    pub e_steel: f64,
    /// Shotcrete between the ribs and the face they are closer to [m].
    pub cover: f64,
    /// Height of the rib section [m].
    #[serde(default = "default_rib_height")]
    pub rib_height: f64,
    pub rib_area: f64,
    pub rib_inertia: f64,
    pub rib_spacing: f64,
    /// Compressive and tensile strength of the shotcrete [kPa].
    #[serde(default = "default_shotcrete_strength")]
    pub shotcrete_strength: [f64; 2],
    #[serde(default = "default_steel_yield")]
    pub steel_yield: f64,
    /// Area of the rib web that carries shear [m2].
    #[serde(default = "default_rib_shear_area")]
    pub rib_shear_area: f64,
}

/// HEB 140, like the default area and inertia.
fn default_rib_height() -> f64 {
    0.14
}
fn default_rib_shear_area() -> f64 {
    0.0013
}
fn default_shotcrete_strength() -> [f64; 2] {
    [25e3, 2.5e3]
}
fn default_steel_yield() -> f64 {
    275e3
}

impl Default for LiningSystem {
    fn default() -> Self {
        Self {
            name: "shotcrete_rib".into(),
            thickness: 0.25,
            e_shotcrete: 2.5e7,
            nu: 0.2,
            unit_weight: 24.0,
            e_steel: 2.1e8,
            cover: 0.05,
            rib_height: default_rib_height(),
            rib_area: 0.004,
            rib_inertia: 1.5e-5,
            rib_spacing: 1.5,
            shotcrete_strength: default_shotcrete_strength(),
            steel_yield: default_steel_yield(),
            rib_shear_area: default_rib_shear_area(),
        }
    }
}

impl LiningSystem {
    /// Strict validation of all lining parameters (Audit #8).
    pub fn validate(&self) -> Result<()> {
        if self.thickness <= 0.0
            || self.e_shotcrete <= 0.0
            || !(-1.0 < self.nu && self.nu < 0.5)
            || !self.unit_weight.is_finite()
            || self.unit_weight < 0.0
            || !self.e_steel.is_finite()
            || self.e_steel <= 0.0
            || !self.cover.is_finite()
            || self.cover < 0.0
            || !self.rib_area.is_finite()
            || self.rib_area < 0.0
            || !self.rib_inertia.is_finite()
            || self.rib_inertia < 0.0
            || !self.rib_spacing.is_finite()
            || self.rib_spacing <= 0.0
        {
            return Err(TensoLythError::Cad(format!(
                "lining '{}': invalid geometric or material parameters",
                self.name
            )));
        }
        if !self.rib_height.is_finite() || self.rib_height < 0.0 {
            return Err(TensoLythError::Cad(format!(
                "lining '{}': the rib height must not be negative",
                self.name
            )));
        }
        if self.rib_area > 0.0 && self.cover + self.rib_height > self.thickness * (1.0 + 1e-9) {
            return Err(TensoLythError::Cad(format!(
                "lining '{}': ribs {:.2} m high with {:.2} m cover do not fit into {:.2} m of shotcrete",
                self.name, self.rib_height, self.cover, self.thickness
            )));
        }
        Ok(())
    }

    pub fn to_liner_spec(&self) -> Result<LinerSpec> {
        self.validate()?;
        let t = self.thickness;
        let ea_sc = self.e_shotcrete * t;
        let ei_sc = self.e_shotcrete * (t * t * t / 12.0);
        let ea_st = self.e_steel * (self.rib_area / self.rib_spacing);
        let ei_st = self.e_steel * (self.rib_inertia / self.rib_spacing);
        let ea_tot = ea_sc + ea_st;
        // Parallel axis theorem for ribs off the middle of the shotcrete.
        let offset = 0.5 * (t - self.rib_height) - self.cover;
        let ei_tot = ei_sc + ei_st + ea_sc * ea_st / ea_tot * offset * offset;
        let a_eq = ea_tot / self.e_shotcrete;
        let i_eq = ei_tot / self.e_shotcrete;
        let steel = SteelSection {
            e: self.e_steel,
            area: self.rib_area,
            inertia: self.rib_inertia,
            height: self.rib_height,
            shear_area: self.rib_shear_area,
            yield_strength: self.steel_yield,
            spacing: self.rib_spacing,
            offset,
        };
        let section = LinerSection {
            concrete: Some(ConcreteSection {
                thickness: t,
                e: self.e_shotcrete,
                compressive: self.shotcrete_strength[0],
                tensile: self.shotcrete_strength[1],
            }),
            // Ribs without inertia or height cannot be checked in bending.
            steel: [steel.area, steel.inertia, steel.height]
                .iter()
                .all(|&v| v > 0.0)
                .then_some(steel),
        };
        const STEEL_UNIT_WEIGHT: f64 = 78.5;
        let eq_unit_weight = if self.unit_weight > 0.0 && a_eq > 0.0 {
            (self.unit_weight * t + STEEL_UNIT_WEIGHT * (self.rib_area / self.rib_spacing)) / a_eq
        } else {
            0.0
        };
        let spec = LinerSpec {
            name: self.name.clone(),
            e: self.e_shotcrete,
            nu: self.nu,
            a: a_eq,
            i: i_eq,
            a_s: (5.0 / 6.0) * t,
            unit_weight: eq_unit_weight,
            shotcrete_ea: ea_sc,
            shotcrete_ei: ei_sc,
            initial_capacity_percent: 100.0,
            section: Some(section),
            permeable: false,
            yields_at: None,
            offset: 0.0,
            layer_of: None,
        };
        spec.validate()?;
        Ok(spec)
    }
}

fn number(text: &str, what: &str) -> Result<f64> {
    let value = text.trim().parse::<f64>().ok().filter(|v| v.is_finite());
    value.ok_or_else(|| TensoLythError::Cad(format!("invalid {what} '{text}'")))
}

/// Parse CAD CLI coordinate string: `"x,y"`, `"@dx,dy"`, or `"@L<angle_deg"`.
pub fn parse_cli_coord(input: &str, last_pt: Option<[f64; 2]>) -> Result<[f64; 2]> {
    let s = input.trim();
    if let Some(rest) = s.strip_prefix('@') {
        let base = last_pt.unwrap_or([0.0, 0.0]);
        if let Some((l_str, a_str)) = rest.split_once('<') {
            let len = number(l_str, "polar length")?;
            let ang = number(a_str, "polar angle")?;
            let rad = ang.to_radians();
            return Ok([base[0] + len * rad.cos(), base[1] + len * rad.sin()]);
        }
        if let Some((dx_s, dy_s)) = rest.split_once(',') {
            let dx = number(dx_s, "dx")?;
            let dy = number(dy_s, "dy")?;
            return Ok([base[0] + dx, base[1] + dy]);
        }
        return Err(TensoLythError::Cad(format!(
            "invalid relative coordinate '{s}' (use @dx,dy or @L<angle)"
        )));
    }
    let (x_s, y_s) = s
        .split_once(',')
        .ok_or_else(|| TensoLythError::Cad(format!("invalid coordinate '{s}' (use x,y)")))?;
    let x = number(x_s, "x")?;
    let y = number(y_s, "y")?;
    Ok([x, y])
}

/// Auto-assign selectable per-edge boundary names (`bottom`, `left`, `right`, `top`, or
/// `{name}_edge_{k}`) for solid CAD polygons so custom slopes/excavations can apply edge-specific
/// fixities, surcharges, and seepage BCs without lumping all edges into one set.
///
/// Side names are relative to this polygon. Meshing keeps them only for edges on the outside of the
/// whole model; every edge is also available as `{name}_edge_{k}`.
pub fn auto_classify_polygon_edges(
    name: &str,
    vertices: &[[f64; 2]],
    hole: bool,
) -> Vec<Option<String>> {
    let n = vertices.len();
    if hole || n < 3 {
        return Vec::new();
    }
    let mut xmin = f64::INFINITY;
    let mut xmax = f64::NEG_INFINITY;
    let mut ymin = f64::INFINITY;
    let mut ymax = f64::NEG_INFINITY;
    for p in vertices {
        xmin = xmin.min(p[0]);
        xmax = xmax.max(p[0]);
        ymin = ymin.min(p[1]);
        ymax = ymax.max(p[1]);
    }
    let w = (xmax - xmin).max(1e-9);
    let h = (ymax - ymin).max(1e-9);
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let a = vertices[i];
        let b = vertices[(i + 1) % n];
        let ename = if (a[1] - ymin).abs() <= 1e-4 * h
            && (b[1] - ymin).abs() <= 1e-4 * h
            && (a[0] - b[0]).abs() > 1e-6 * w
        {
            "bottom".to_string()
        } else if (a[0] - xmin).abs() <= 1e-4 * w
            && (b[0] - xmin).abs() <= 1e-4 * w
            && (a[1] - b[1]).abs() > 1e-6 * h
        {
            "left".to_string()
        } else if (a[0] - xmax).abs() <= 1e-4 * w
            && (b[0] - xmax).abs() <= 1e-4 * w
            && (a[1] - b[1]).abs() > 1e-6 * h
        {
            "right".to_string()
        } else if n == 4
            && (a[1] - ymax).abs() <= 1e-4 * h
            && (b[1] - ymax).abs() <= 1e-4 * h
            && (a[0] - b[0]).abs() > 1e-6 * w
        {
            "top".to_string()
        } else {
            format!("{name}_edge_{}", i + 1)
        };
        out.push(Some(ename));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    /// Nodes of the elements with a tag.
    fn nodes_of(mesh: &Mesh, tag: &str) -> HashSet<usize> {
        let own = mesh.blocks.iter().filter(|b| b.tag.as_deref() == Some(tag));
        own.flat_map(|b| b.conn.iter().copied()).collect()
    }

    #[test]
    fn a_joint_outside_the_ground_is_named() {
        let mut d = Drawing::new(2.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 12.0);
        d.add_line("fault", vec![[30.0, 0.0], [30.0, 5.0]], CadLineKind::Joint);
        let error = d.to_mesh(ElemType::T3).unwrap_err().to_string();
        assert!(error.contains("'fault' lies outside the ground"), "{error}");
    }

    #[test]
    fn supports_hold_on_to_each_other_in_any_drawing_order() {
        type Line = (&'static str, [[f64; 2]; 2], CadLineKind);
        let wall: Line = ("wall", [[8.0, 12.0], [8.0, 3.0]], CadLineKind::Pile);
        let others: [Line; 5] = [
            ("strut", [[8.0, 9.0], [14.0, 9.0]], CadLineKind::Liner),
            ("slab", [[4.0, 9.0], [14.0, 9.0]], CadLineKind::Liner),
            ("grid", [[8.0, 9.0], [14.0, 9.0]], CadLineKind::Geogrid),
            ("pile", [[8.0, 9.0], [14.0, 7.0]], CadLineKind::Pile),
            ("cross", [[4.0, 9.0], [14.0, 9.0]], CadLineKind::Pile),
        ];
        for (other, etype) in
            others.into_iter().flat_map(|o| [(o, ElemType::T3), (o, ElemType::T6)])
        {
            for lines in [[wall, other], [other, wall]] {
                let mut d = Drawing::new(1.0);
                d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 12.0);
                for (name, ends, kind) in lines {
                    d.add_line(name, ends.to_vec(), kind);
                }
                let mesh = d.to_mesh(etype).unwrap();
                mesh.validate().unwrap();
                let (own, ends) = (nodes_of(&mesh, "wall"), nodes_of(&mesh, other.0));
                let shared: Vec<&usize> = own.intersection(&ends).collect();
                assert_eq!(shared.len(), 1, "{} on the wall", other.0);
                assert!((mesh.coords[*shared[0]][1] - 9.0).abs() < 1e-9);

                // Every interface lies between a structure and an edge of the ground.
                let mut ground: HashSet<(usize, usize)> = HashSet::new();
                for (_, b) in mesh.continuum_blocks() {
                    for el in b.conn.chunks(b.nen()) {
                        let sides = [(el[0], el[1]), (el[1], el[2]), (el[2], el[0])];
                        ground.extend(sides.map(|(a, b)| (a.min(b), a.max(b))));
                    }
                }
                let held: HashSet<usize> = own.union(&ends).copied().collect();
                let mut elements = 0;
                for (_, b) in mesh.structural_blocks().filter(|(_, b)| b.is_interface()) {
                    let half = b.nen() / 2;
                    for el in b.conn.chunks(b.nen()) {
                        assert!(el[..half].iter().all(|n| held.contains(n)));
                        let (p, q) = (el[half], el[half + 1]);
                        assert!(ground.contains(&(p.min(q), p.max(q))), "{} {etype:?}", other.0);
                        elements += 1;
                    }
                    let face = format!("{}:face2", b.tag.as_deref().unwrap());
                    let nodes: HashSet<usize> =
                        b.conn.chunks(b.nen()).flat_map(|el| el[half..].to_vec()).collect();
                    assert_eq!(nodes, mesh.node_sets[&face].iter().copied().collect());
                }
                assert!(mesh.edge_sets.keys().all(|k| !k.starts_with("__")));
                assert!(elements >= 18);
            }
        }
    }

    #[test]
    fn ribs_off_the_middle_stiffen_the_lining() {
        let bending = |cover: f64| {
            let lining = LiningSystem { cover, ..LiningSystem::default() };
            lining.to_liner_spec().map(|s| s.e * s.i)
        };
        let l = LiningSystem::default();
        let shotcrete = l.e_shotcrete * l.thickness;
        let steel = l.e_steel * l.rib_area / l.rib_spacing;
        let centered =
            l.e_shotcrete * l.thickness.powi(3) / 12.0 + l.e_steel * l.rib_inertia / l.rib_spacing;
        let middle = 0.5 * (l.thickness - l.rib_height);
        assert!((bending(middle).unwrap() / centered - 1.0).abs() < 1e-12);
        // Two bars 0.04 m apart act about their common centroid.
        let to_steel = 0.04 * shotcrete / (shotcrete + steel);
        let expected = centered + steel * to_steel.powi(2) + shotcrete * (0.04 - to_steel).powi(2);
        assert!((bending(middle - 0.04).unwrap() / expected - 1.0).abs() < 1e-12);
        assert!(bending(0.12).is_err(), "ribs would stick out");
    }
}
