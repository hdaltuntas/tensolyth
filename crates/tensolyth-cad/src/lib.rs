//! TensoLyth 2D parametric CAD modeler, NATM tunnel & composite lining designers,
//! remesh transfer, and DXF exchange.
//!
//! Fixes audited bugs (CAD Finding #8):
//! - `Drawing::rename_region` updates `material_assignments` AND `disturbance_regions`.
//! - `LiningSystem::validate()` validates all geometric/material properties upfront.

pub mod boundary;
pub mod regions;
mod sides;
pub mod transfer;
pub mod tunnel;

pub use boundary::*;
pub use regions::*;
pub use transfer::*;
pub use tunnel::*;

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::Path;
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_mesh::{
    add_bar, add_beams, circle, insert_interface, unstructured_mesh_sized, CompositeSize,
    ConstantSize, Domain, InterfaceSide, RefinementZone,
};
use tensolyth_model::{LinerSpec, Mesh};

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
pub enum CadLineKind {
    Constraint,
    Split,
    Liner,
    Pile,
}

impl Default for CadLineKind {
    fn default() -> Self {
        Self::Constraint
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CadLine {
    pub name: String,
    pub vertices: Vec<[f64; 2]>,
    #[serde(default)]
    pub kind: CadLineKind,
    #[serde(default)]
    pub add_interfaces: bool,
    #[serde(default = "default_true")]
    pub visible: bool,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CadBolt {
    pub name: String,
    pub head: [f64; 2],
    pub anchor: [f64; 2],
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
}

impl Drawing {
    /// `wanted`, or a numbered variant if something in the drawing already has that name. Names
    /// become mesh sets, so equal names would merge.
    fn unused_name(&self, wanted: &str) -> String {
        let taken = |n: &str| {
            self.regions.iter().any(|r| r.name == n)
                || self.lines.iter().any(|l| l.name == n)
                || self.bolts.iter().any(|b| b.name == n)
                || self.boundary_groups.iter().any(|g| g.name == n)
        };
        let mut name = wanted.to_string();
        let mut k = 2;
        while taken(&name) {
            name = format!("{wanted}_{k}");
            k += 1;
        }
        name
    }

    /// Whether both drawings give the same mesh, whatever is hidden.
    pub fn same_geometry(&self, other: &Self) -> bool {
        let shown = |d: &Self| {
            let mut d = d.clone();
            d.regions.iter_mut().for_each(|r| r.visible = true);
            d.lines.iter_mut().for_each(|l| l.visible = true);
            d.bolts.iter_mut().for_each(|b| b.visible = true);
            d
        };
        shown(self) == shown(other)
    }

    pub fn new(mesh_size: f64) -> Self {
        Self {
            mesh_size: mesh_size.max(0.05),
            ..Self::default()
        }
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

    pub fn add_natm_tunnel(&mut self, section: &TunnelSection, as_excavation_region: bool) -> Result<()> {
        let pts = section.outline()?;
        let id = if as_excavation_region {
            self.next_region_id()
        } else {
            0
        };
        let name = self.unused_name(&section.name);
        self.regions.push(CadRegion {
            id,
            name,
            vertices: pts,
            hole: !as_excavation_region,
            visible: true,
            edge_names: Vec::new(),
        });
        Ok(())
    }

    pub fn add_line(&mut self, name: impl Into<String>, vertices: Vec<[f64; 2]>, kind: CadLineKind) {
        let name = self.unused_name(&name.into());
        self.lines.push(CadLine {
            name,
            vertices,
            kind,
            add_interfaces: kind == CadLineKind::Pile,
            visible: true,
        });
    }

    pub fn add_bolt(&mut self, name: impl Into<String>, head: [f64; 2], anchor: [f64; 2]) {
        let name = self.unused_name(&name.into());
        self.bolts.push(CadBolt {
            name,
            head,
            anchor,
            visible: true,
        });
    }

    pub fn add_refinement_zone(&mut self, name: impl Into<String>, center: [f64; 2], radius: f64, h_local: f64) {
        self.refinement_zones.push(RefinementZone {
            name: name.into(),
            center,
            radius: radius.max(0.1),
            h_local: h_local.max(0.05),
        });
    }

    /// Rename a region while keeping `material_assignments` and `disturbance_regions` in sync (Audit #8).
    pub fn rename_region(&mut self, old: &str, new: &str) {
        for r in &mut self.regions {
            if r.name == old {
                r.name = new.to_string();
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
        for (bi, bolt) in self.bolts.iter().enumerate() {
            dom.add_point(bolt.head, format!("__bolt_h_{bi}"));
            dom.add_point(bolt.anchor, format!("__bolt_a_{bi}"));
        }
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
        let mut dom = self.domain();
        for f in self.number_faces(&dom, previous)? {
            dom.add_seed(f.face.seed, f.region);
        }

        let sz = CompositeSize {
            base: Box::new(ConstantSize(self.mesh_size.max(0.05))),
            zones: self.refinement_zones.clone(),
        };
        let mut mesh = unstructured_mesh_sized(&dom, &sz, etype)?;
        sides::add_side_sets(self, &dom, &mut mesh);
        boundary::add_group_sets(self, &dom, &mut mesh);

        for line in &self.lines {
            if matches!(line.kind, CadLineKind::Liner | CadLineKind::Pile)
                && mesh.edge_sets.contains_key(&line.name)
            {
                mesh = add_beams(&mesh, &line.name, &line.name)?;
                if line.add_interfaces {
                    mesh = insert_interface(
                        &mesh,
                        &line.name,
                        &format!("{}_ifL", line.name),
                        InterfaceSide::Left,
                    )?;
                    mesh = insert_interface(
                        &mesh,
                        &line.name,
                        &format!("{}_ifR", line.name),
                        InterfaceSide::Right,
                    )?;
                }
            }
        }

        for (bi, bolt) in self.bolts.iter().enumerate() {
            let hn = mesh
                .node_sets
                .get(&format!("__bolt_h_{bi}"))
                .and_then(|v| v.first().copied());
            let an = mesh
                .node_sets
                .get(&format!("__bolt_a_{bi}"))
                .and_then(|v| v.first().copied());
            if let (Some(h), Some(a)) = (hn, an) {
                if h != a {
                    mesh = add_bar(&mesh, h, a, &bolt.name)?;
                }
            }
        }
        Ok(mesh)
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
    pub cover: f64,
    pub rib_area: f64,
    pub rib_inertia: f64,
    pub rib_spacing: f64,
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
            rib_area: 0.004,
            rib_inertia: 1.5e-5,
            rib_spacing: 1.5,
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
        let ei_tot = ei_sc + ei_st;
        let a_eq = ea_tot / self.e_shotcrete;
        let i_eq = ei_tot / self.e_shotcrete;
        let spec = LinerSpec {
            name: self.name.clone(),
            e: self.e_shotcrete,
            nu: self.nu,
            a: a_eq,
            i: i_eq,
            a_s: (5.0 / 6.0) * t,
            unit_weight: self.unit_weight,
            shotcrete_ea: ea_sc,
            shotcrete_ei: ei_sc,
            initial_capacity_percent: 100.0,
        };
        spec.validate()?;
        Ok(spec)
    }
}

/// Parse CAD CLI coordinate string: `"x,y"`, `"@dx,dy"`, or `"@L<angle_deg"`.
pub fn parse_cli_coord(input: &str, last_pt: Option<[f64; 2]>) -> Result<[f64; 2]> {
    let s = input.trim();
    if let Some(rest) = s.strip_prefix('@') {
        let base = last_pt.unwrap_or([0.0, 0.0]);
        if let Some((l_str, a_str)) = rest.split_once('<') {
            let len: f64 = l_str
                .trim()
                .parse()
                .map_err(|_| TensoLythError::Cad(format!("invalid polar length '{l_str}'")))?;
            let ang: f64 = a_str
                .trim()
                .parse()
                .map_err(|_| TensoLythError::Cad(format!("invalid polar angle '{a_str}'")))?;
            let rad = ang.to_radians();
            return Ok([base[0] + len * rad.cos(), base[1] + len * rad.sin()]);
        }
        if let Some((dx_s, dy_s)) = rest.split_once(',') {
            let dx: f64 = dx_s
                .trim()
                .parse()
                .map_err(|_| TensoLythError::Cad(format!("invalid dx '{dx_s}'")))?;
            let dy: f64 = dy_s
                .trim()
                .parse()
                .map_err(|_| TensoLythError::Cad(format!("invalid dy '{dy_s}'")))?;
            return Ok([base[0] + dx, base[1] + dy]);
        }
        return Err(TensoLythError::Cad(format!(
            "invalid relative coordinate '{s}' (use @dx,dy or @L<angle)"
        )));
    }
    let (x_s, y_s) = s
        .split_once(',')
        .ok_or_else(|| TensoLythError::Cad(format!("invalid coordinate '{s}' (use x,y)")))?;
    let x: f64 = x_s
        .trim()
        .parse()
        .map_err(|_| TensoLythError::Cad(format!("invalid x '{x_s}'")))?;
    let y: f64 = y_s
        .trim()
        .parse()
        .map_err(|_| TensoLythError::Cad(format!("invalid y '{y_s}'")))?;
    Ok([x, y])
}

/// Import 2D polylines and lines from a DXF file into a `Drawing`.
pub fn import_dxf(path: &Path, scale: f64) -> Result<Drawing> {
    let dxf_draw = dxf::Drawing::load_file(path)
        .map_err(|e| TensoLythError::Cad(format!("DXF load failed: {e}")))?;
    let mut out = Drawing::new(1.0);
    let mut reg_id = 1i32;

    for (idx, ent) in dxf_draw.entities().enumerate() {
        match &ent.specific {
            dxf::entities::EntityType::LwPolyline(poly) => {
                let pts: Vec<[f64; 2]> = poly
                    .vertices
                    .iter()
                    .map(|v| [v.x * scale, v.y * scale])
                    .collect();
                if pts.len() >= 3 && poly.is_closed() {
                    let rname = format!("dxf_region_{reg_id}");
                    let edge_names = auto_classify_polygon_edges(&rname, &pts, false);
                    out.regions.push(CadRegion {
                        id: reg_id,
                        name: rname,
                        vertices: pts,
                        hole: false,
                        visible: true,
                        edge_names,
                    });
                    reg_id += 1;
                } else if pts.len() >= 2 {
                    out.lines.push(CadLine {
                        name: format!("dxf_line_{idx}"),
                        vertices: pts,
                        kind: CadLineKind::Constraint,
                        add_interfaces: false,
                        visible: true,
                    });
                }
            }
            dxf::entities::EntityType::Line(line) => {
                out.lines.push(CadLine {
                    name: format!("dxf_line_{idx}"),
                    vertices: vec![
                        [line.p1.x * scale, line.p1.y * scale],
                        [line.p2.x * scale, line.p2.y * scale],
                    ],
                    kind: CadLineKind::Constraint,
                    add_interfaces: false,
                    visible: true,
                });
            }
            _ => {}
        }
    }
    Ok(out)
}

/// Export a `Drawing` to a 2D DXF file.
pub fn export_dxf(path: &Path, drawing: &Drawing) -> Result<()> {
    let mut d = dxf::Drawing::new();
    for r in &drawing.regions {
        let mut lw = dxf::entities::LwPolyline::default();
        for p in &r.vertices {
            lw.vertices.push(dxf::LwPolylineVertex {
                x: p[0],
                y: p[1],
                ..Default::default()
            });
        }
        lw.set_is_closed(true);
        d.add_entity(dxf::entities::Entity::new(
            dxf::entities::EntityType::LwPolyline(lw),
        ));
    }
    for l in &drawing.lines {
        for w in l.vertices.windows(2) {
            let line = dxf::entities::Line::new(
                dxf::Point::new(w[0][0], w[0][1], 0.0),
                dxf::Point::new(w[1][0], w[1][1], 0.0),
            );
            d.add_entity(dxf::entities::Entity::new(
                dxf::entities::EntityType::Line(line),
            ));
        }
    }
    d.save_file(path)
        .map_err(|e| TensoLythError::Cad(format!("DXF save failed: {e}")))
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
