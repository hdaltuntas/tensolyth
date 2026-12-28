//! Interactive 2D CAD drafting tools (GRID/SNAP/ORTHO/OSNAP, CLI coordinate input,
//! mouse-click polygon/line/pile/bolt/refinement-zone drawing, vertex dragging,
//! NATM Tunnel Designer, and Composite Lining Designer).

use crate::canvas_edit::{Drag, Selection};
use crate::network_window::NetworkDesign;
use tensolyth_cad::{
    bond_tag, default_bolt_spec, is_simple_polygon, parse_cli_coord, BoltKind, CadLineKind,
    Drawing, LiningSystem, PlacedTunnel, SnapKind, SnapQuery, TunnelLayout, TunnelSection,
    TunnelShape,
};
use tensolyth_core::Result;
use tensolyth_model::{BoltSpec, LinerSpec};

/// Type and properties of the bolts to draw next.
pub struct BoltOptions {
    pub kind: BoltKind,
    pub bonded_length: f64,
    /// Tag to use or join; empty for a new one.
    pub tag: String,
    pub ea: f64,
    pub t_yield: f64,
    pub pretension: f64,
    pub spacing: f64,
    /// Crosses the mesh instead of shaping it.
    pub across: bool,
    pub tension_only: bool,
}

impl Default for BoltOptions {
    fn default() -> Self {
        let spec = default_bolt_spec("", false);
        Self {
            kind: BoltKind::EndAnchored,
            bonded_length: 4.0,
            tag: String::new(),
            ea: spec.ea,
            t_yield: spec.t_yield,
            pretension: spec.pretension,
            spacing: spec.spacing_out_of_plane,
            across: false,
            tension_only: false,
        }
    }
}

impl BoltOptions {
    /// Property sets of a new tag. A tieback has one for the free length and one for the grout.
    fn specs(&self, tag: &str) -> Vec<BoltSpec> {
        let spec = |tag: &str, bonded: bool| BoltSpec {
            ea: self.ea,
            t_yield: self.t_yield,
            pretension: if bonded { 0.0 } else { self.pretension },
            spacing_out_of_plane: self.spacing,
            tension_only: self.tension_only,
            ..default_bolt_spec(tag, bonded)
        };
        match self.kind {
            BoltKind::EndAnchored => vec![spec(tag, false)],
            BoltKind::FullyBonded => vec![spec(tag, true)],
            BoltKind::Tieback => vec![spec(tag, false), spec(&bond_tag(tag), true)],
        }
    }

    pub fn show(&mut self, ui: &mut egui::Ui, drawing: &Drawing) {
        let label = |k: BoltKind| match k {
            BoltKind::EndAnchored => "End-anchored bolt",
            BoltKind::FullyBonded => "Fully bonded bolt (no plate)",
            BoltKind::Tieback => "Tieback anchor",
        };
        egui::ComboBox::from_id_salt("bolt_kind").selected_text(label(self.kind)).show_ui(
            ui,
            |ui| {
                for k in [BoltKind::EndAnchored, BoltKind::FullyBonded, BoltKind::Tieback] {
                    ui.selectable_value(&mut self.kind, k, label(k));
                }
            },
        );
        if self.kind == BoltKind::Tieback {
            ui.add(
                egui::DragValue::new(&mut self.bonded_length)
                    .prefix("Bonded length [m]: ")
                    .speed(0.1)
                    .range(0.1..=100.0),
            );
        }
        ui.checkbox(&mut self.across, "Crosses the mesh")
            .on_hover_text("The mesh does not follow the bolt, which may pass through joints");
        ui.horizontal(|ui| {
            ui.label("Group:");
            let edit = egui::TextEdit::singleline(&mut self.tag).hint_text("new");
            ui.add(edit.desired_width(110.0));
        });
        let tag = self.tag.trim();
        if drawing.bolts.iter().any(|b| b.tag() == tag && b.kind == self.kind) {
            ui.weak("Joins this group and uses its properties.");
            return;
        }
        ui.horizontal(|ui| {
            ui.add(egui::DragValue::new(&mut self.ea).prefix("EA: ").speed(1e3).range(1.0..=1e9));
            ui.add(egui::DragValue::new(&mut self.t_yield).prefix("Ty: ").range(1.0..=1e6));
        });
        ui.horizontal(|ui| {
            let spacing = egui::DragValue::new(&mut self.spacing).prefix("Out-of-plane: ");
            ui.add(spacing.speed(0.1).range(0.1..=20.0));
            if self.kind != BoltKind::FullyBonded {
                let pre = egui::DragValue::new(&mut self.pretension).prefix("Pre: ");
                ui.add(pre.range(0.0..=self.t_yield));
            }
        });
        ui.checkbox(&mut self.tension_only, "Tension only (cable)");
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CadTool {
    SelectDrag,
    DrawPolygon,
    DrawVoid,
    DrawLiner,
    DrawPile,
    DrawJoint,
    DrawGeogrid,
    DrawSplitLine,
    DrawBolt,
    DrawBoltPattern,
    PlaceRefinementZone,
    DrawPiezoLine,
    PlacePointLoad,
}

/// Sides of a wall that get an interface, seen from its first point to its last.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WallSides {
    Both,
    Left,
    Right,
}

/// Where a click acts, and the object snap that moved it there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Snapped {
    pub at: [f64; 2],
    pub kind: Option<SnapKind>,
}

impl CadTool {
    pub fn label(self) -> &'static str {
        match self {
            Self::SelectDrag => "Select / Edit",
            Self::DrawPolygon => "Polygon Region",
            Self::DrawVoid => "Void / Hole",
            Self::DrawLiner => "Liner / Beam",
            Self::DrawPile => "Pile (+Interfaces)",
            Self::DrawJoint => "Rock Joint / Contact",
            Self::DrawGeogrid => "Geogrid / Geotextile",
            Self::DrawSplitLine => "Split / Constraint Line",
            Self::DrawBolt => "Single Bolt / Anchor",
            Self::DrawBoltPattern => "Bolt Pattern Along Edge",
            Self::PlaceRefinementZone => "Refinement Zone",
            Self::DrawPiezoLine => "Piezometric Line (stage)",
            Self::PlacePointLoad => "Point Load (stage)",
        }
    }
}

pub struct CadState {
    pub tool: CadTool,
    pub grid: bool,
    pub snap: bool,
    pub ortho: bool,
    pub osnap: bool,
    pub snap_modes: Vec<SnapKind>,
    pub grid_step: f64,
    pub draft_pts: Vec<[f64; 2]>,
    pub cli_input: String,
    pub cli_error: String,
    pub selected: Option<Selection>,
    pub drag: Option<Drag>,

    // Tunnel & Lining Designer dialogs.
    pub show_tunnel_designer: bool,
    pub tunnel_cfg: TunnelSection,
    pub tunnel_as_excavation: bool,
    pub tunnel_add_bolts: bool,
    pub tunnel_bolt_len: f64,
    pub tunnel_bolt_spacing: f64,
    pub tunnel_lining: bool,
    pub tunnel_interface: bool,
    /// Stiffness of the shotcrete in the stage it is installed in [%].
    pub tunnel_fresh_percent: f64,
    /// Generate a stage sequence; only for excavations.
    pub tunnel_stages: bool,
    /// Share of the ground forces released before the supports are installed [%].
    pub tunnel_released_percent: f64,
    pub tunnel_error: String,

    pub network: NetworkDesign,

    pub show_lining_designer: bool,
    pub lining_cfg: LiningSystem,

    pub ref_zone_radius: f64,
    pub ref_zone_h: f64,
    pub pattern_bolt_len: f64,
    pub pattern_bolt_spacing: f64,
    pub pattern_flip_side: bool,
    pub wall_sides: WallSides,
    /// Put interfaces on both sides of the next geogrid.
    pub geogrid_slips: bool,
    /// Force of the next point load [kN/m].
    pub point_force: [f64; 2],
    /// Position picked for a point load, for the model to take over.
    pub new_point_load: Option<[f64; 2]>,
    pub bolt: BoltOptions,
    /// Properties of newly drawn bolts, for the model to take over.
    pub new_bolt_specs: Vec<BoltSpec>,
    /// Same for newly drawn tunnel linings.
    pub new_liner_specs: Vec<LinerSpec>,
}

impl Default for CadState {
    fn default() -> Self {
        Self {
            tool: CadTool::SelectDrag,
            grid: true,
            snap: true,
            ortho: false,
            osnap: true,
            snap_modes: SnapKind::ALL.to_vec(),
            grid_step: 1.0,
            draft_pts: Vec::new(),
            cli_input: String::new(),
            cli_error: String::new(),
            selected: None,
            drag: None,
            show_tunnel_designer: false,
            tunnel_cfg: TunnelSection::default(),
            tunnel_as_excavation: true,
            tunnel_add_bolts: false,
            tunnel_bolt_len: 3.0,
            tunnel_bolt_spacing: 1.5,
            tunnel_lining: false,
            tunnel_interface: true,
            tunnel_fresh_percent: 40.0,
            tunnel_stages: false,
            tunnel_released_percent: 40.0,
            tunnel_error: String::new(),
            network: NetworkDesign::default(),
            show_lining_designer: false,
            lining_cfg: LiningSystem::default(),
            ref_zone_radius: 4.0,
            ref_zone_h: 0.4,
            pattern_bolt_len: 3.0,
            pattern_bolt_spacing: 1.5,
            pattern_flip_side: false,
            wall_sides: WallSides::Both,
            geogrid_slips: false,
            point_force: [0.0, -100.0],
            new_point_load: None,
            bolt: BoltOptions::default(),
            new_bolt_specs: Vec::new(),
            new_liner_specs: Vec::new(),
        }
    }
}

impl CadState {
    /// Apply OSNAP, ORTHO, and GRID SNAP to the next point of what is being drawn.
    pub fn snap(&self, raw: [f64; 2], drawing: &Drawing, view_scale: f64) -> Snapped {
        let is_polygon = matches!(self.tool, CadTool::DrawPolygon | CadTool::DrawVoid);
        let start = self.draft_pts.first().filter(|_| is_polygon && self.draft_pts.len() >= 3);
        self.snap_with(raw, drawing, view_scale, |q| SnapQuery {
            from: self.draft_pts.last().copied(),
            start: start.copied(),
            ..q
        })
    }

    /// The same for a point being dragged away from `from`.
    pub fn snap_dragged(
        &self,
        raw: [f64; 2],
        drawing: &Drawing,
        view_scale: f64,
        from: Option<[f64; 2]>,
    ) -> Snapped {
        self.snap_with(raw, drawing, view_scale, |q| SnapQuery { dragged: from, ..q })
    }

    fn snap_with<'a>(
        &'a self,
        raw: [f64; 2],
        drawing: &Drawing,
        view_scale: f64,
        complete: impl FnOnce(SnapQuery<'a>) -> SnapQuery<'a>,
    ) -> Snapped {
        let query = complete(SnapQuery {
            at: raw,
            tolerance: 12.0 / view_scale.max(1e-3),
            modes: if self.osnap { &self.snap_modes } else { &[] },
            from: None,
            start: None,
            dragged: None,
        });
        if let Some(s) = drawing.snap_to_point(&query) {
            return Snapped { at: s.at, kind: Some(s.kind) };
        }
        let mut at = raw;
        let mut fixed = None;
        if let Some(base) = query.from.or(query.dragged).filter(|_| self.ortho) {
            let level = (at[0] - base[0]).abs() >= (at[1] - base[1]).abs();
            let k = usize::from(level);
            at[k] = base[k];
            fixed = Some((k, base[k]));
        }
        let grid = Some(self.grid_step).filter(|&step| self.snap && step > 0.0);
        if let Some(s) = drawing.snap_to_edge(&SnapQuery { at, ..query }, grid, fixed) {
            return Snapped { at: s.at, kind: Some(s.kind) };
        }
        if let Some(step) = grid {
            for k in 0..2 {
                if fixed.is_none_or(|(axis, _)| axis != k) {
                    at[k] = (at[k] / step).round() * step;
                }
            }
        }
        Snapped { at, kind: None }
    }

    /// Add bolts of the chosen type to the drawing. Returns `false` and reports why if they are not
    /// possible.
    fn place_bolts(
        &mut self,
        drawing: &mut Drawing,
        prefix: &str,
        axes: &[([f64; 2], [f64; 2])],
    ) -> bool {
        let tag = match self.bolt.tag.trim() {
            "" => drawing.new_bolt_tag(prefix),
            tag => tag.to_string(),
        };
        match self.add_bolts(drawing, &tag, axes) {
            Ok(_) => {
                self.cli_error.clear();
                true
            }
            Err(e) => {
                self.cli_error = e.to_string();
                false
            }
        }
    }

    fn add_bolts(
        &mut self,
        drawing: &mut Drawing,
        tag: &str,
        axes: &[([f64; 2], [f64; 2])],
    ) -> Result<String> {
        let before: Vec<String> = drawing.bolts.iter().map(|b| b.tag().to_string()).collect();
        let count = drawing.bolts.len();
        let tag = drawing.add_bolts(tag, self.bolt.kind, self.bolt.bonded_length, axes)?;
        drawing.bolts[count..].iter_mut().for_each(|b| b.across = self.bolt.across);
        if !before.contains(&tag) {
            self.new_bolt_specs.extend(self.bolt.specs(&tag));
        }
        Ok(tag)
    }

    /// Whether the tunnel of the designer comes with a stage sequence.
    pub fn stages_tunnel(&self) -> bool {
        self.tunnel_as_excavation && self.tunnel_stages
    }

    /// Draw the tunnel of the designer with its supports. On failure nothing is drawn.
    pub fn insert_tunnel(&mut self, drawing: &mut Drawing) -> Result<PlacedTunnel> {
        let mut edited = drawing.clone();
        let specs = (self.new_bolt_specs.len(), self.new_liner_specs.len());
        let placed = self.draw_tunnel(&mut edited);
        if placed.is_ok() {
            *drawing = edited;
        } else {
            self.new_bolt_specs.truncate(specs.0);
            self.new_liner_specs.truncate(specs.1);
        }
        placed
    }

    fn draw_tunnel(&mut self, drawing: &mut Drawing) -> Result<PlacedTunnel> {
        let lined = self.tunnel_lining;
        let layout = if self.tunnel_as_excavation {
            TunnelLayout::Excavation { lined, interface: self.tunnel_interface }
        } else {
            TunnelLayout::Void { lined }
        };
        let mut tunnel = drawing.add_natm_tunnel(&self.tunnel_cfg, layout)?;
        if lined {
            let spec = self.lining_cfg.to_liner_spec()?;
            for line in tunnel.parts.iter().flat_map(|p| &p.supports) {
                self.new_liner_specs.push(LinerSpec {
                    name: line.clone(),
                    initial_capacity_percent: self.tunnel_fresh_percent,
                    ..spec.clone()
                });
            }
        }
        if !self.tunnel_add_bolts {
            return Ok(tunnel);
        }

        let mut bolts = self.tunnel_cfg.radial_bolts(
            self.tunnel_bolt_len,
            self.tunnel_bolt_spacing,
            -self.tunnel_cfg.wall_height * 0.5,
        )?;
        let group = self.bolt.tag.trim().to_string();
        if !self.stages_tunnel() {
            let tag = match group.as_str() {
                "" => drawing.new_bolt_tag(&format!("{}_bolts", tunnel.name)),
                group => group.to_string(),
            };
            self.add_bolts(drawing, &tag, &bolts)?;
            return Ok(tunnel);
        }
        // Each part installs its own bolts, so they need a group of their own.
        let group = match group.as_str() {
            "" => format!("{}_bolts", tunnel.name),
            group => group.to_string(),
        };
        for part in &mut tunnel.parts {
            let floor = part.outline.iter().fold(f64::INFINITY, |lo, p| lo.min(p[1]));
            let (own, below): (Vec<_>, Vec<_>) =
                bolts.into_iter().partition(|(head, _)| head[1] >= floor);
            bolts = below;
            if !own.is_empty() {
                let prefix = [group.as_str(), part.name].join("_");
                let tag = drawing.new_bolt_tag(prefix.trim_end_matches('_'));
                part.supports.push(self.add_bolts(drawing, &tag, &own)?);
            }
        }
        Ok(tunnel)
    }

    /// Push a drafted point; returns `true` if a complete entity was committed to `drawing`.
    pub fn push_point(&mut self, pt: [f64; 2], drawing: &mut Drawing) -> bool {
        match self.tool {
            CadTool::SelectDrag => false,
            CadTool::PlacePointLoad => {
                self.new_point_load = Some(pt);
                false
            }
            CadTool::PlaceRefinementZone => {
                let idx = drawing.refinement_zones.len() + 1;
                drawing.add_refinement_zone(
                    format!("refine_{idx}"),
                    pt,
                    self.ref_zone_radius,
                    self.ref_zone_h,
                );
                true
            }
            CadTool::DrawBolt => {
                self.draft_pts.push(pt);
                if self.draft_pts.len() == 2 {
                    let axis = (self.draft_pts[0], self.draft_pts[1]);
                    self.draft_pts.clear();
                    return self.place_bolts(drawing, "bolt", &[axis]);
                }
                false
            }
            CadTool::DrawBoltPattern => {
                self.draft_pts.push(pt);
                if self.draft_pts.len() == 2 {
                    let a = self.draft_pts[0];
                    let b = self.draft_pts[1];
                    let dx = b[0] - a[0];
                    let dy = b[1] - a[1];
                    let len = dx.hypot(dy);
                    let mut placed = false;
                    if len.is_finite() && len > 1e-6 && self.pattern_bolt_len > 1e-6 {
                        let sign = if self.pattern_flip_side { -1.0 } else { 1.0 };
                        let nx = sign * (-dy / len);
                        let ny = sign * (dx / len);
                        let spacing = self.pattern_bolt_spacing.max(0.2);
                        let n = ((len / spacing).floor().clamp(1.0, 500.0)) as usize;
                        let mut axes = Vec::with_capacity(n + 1);
                        for k in 0..=n {
                            let t = (k as f64) / (n as f64);
                            let head = [a[0] + t * dx, a[1] + t * dy];
                            let anchor = [
                                head[0] + self.pattern_bolt_len * nx,
                                head[1] + self.pattern_bolt_len * ny,
                            ];
                            axes.push((head, anchor));
                        }
                        placed = self.place_bolts(drawing, "bolts", &axes);
                    }
                    self.draft_pts.clear();
                    return placed;
                }
                false
            }
            CadTool::DrawPolygon | CadTool::DrawVoid
                if self.draft_pts.len() >= 3 && self.draft_pts[0] == pt =>
            {
                self.finish_draft(drawing)
            }
            _ => {
                if self.draft_pts.last() != Some(&pt) {
                    self.draft_pts.push(pt);
                }
                false
            }
        }
    }

    /// Lead the draft back to where it began, for finishing it. Says why if that is not possible.
    pub fn close_draft(&mut self) -> std::result::Result<(), &'static str> {
        if self.tool == CadTool::DrawPiezoLine {
            return Err("A piezometric line cannot be closed.");
        }
        if self.draft_pts.len() < 3 {
            return Err("Closing a shape takes at least three points.");
        }
        if !matches!(self.tool, CadTool::DrawPolygon | CadTool::DrawVoid) {
            self.draft_pts.push(self.draft_pts[0]);
        }
        Ok(())
    }

    /// Finalize multi-point polygon or polyline entity. Returns `true` if committed.
    pub fn finish_draft(&mut self, drawing: &mut Drawing) -> bool {
        let pts = std::mem::take(&mut self.draft_pts);
        let is_polygon = matches!(self.tool, CadTool::DrawPolygon | CadTool::DrawVoid);
        if is_polygon && pts.len() >= 3 && !is_simple_polygon(&pts) {
            self.draft_pts = pts;
            self.cli_error = "The edges of a polygon must not cross or touch each other. Take \
                              points back with u."
                .into();
            return false;
        }
        self.cli_error.clear();
        match self.tool {
            CadTool::DrawPolygon if pts.len() >= 3 => {
                let id = drawing.next_region_id();
                drawing.add_polygon(format!("region_{id}"), id, pts, false);
                true
            }
            CadTool::DrawVoid if pts.len() >= 3 => {
                let idx = drawing.regions.len() + 1;
                drawing.add_polygon(format!("void_{idx}"), 0, pts, true);
                true
            }
            CadTool::DrawLiner if pts.len() >= 2 => {
                let idx = drawing.lines.len() + 1;
                drawing.add_line(format!("liner_{idx}"), pts, CadLineKind::Liner);
                true
            }
            CadTool::DrawPile if pts.len() >= 2 => {
                let idx = drawing.lines.len() + 1;
                let mut pts = pts;
                if self.wall_sides == WallSides::Both {
                    drawing.add_line(format!("pile_{idx}"), pts, CadLineKind::Pile);
                    return true;
                }
                // A ring has its interface on the right side.
                if self.wall_sides == WallSides::Left {
                    pts.reverse();
                }
                drawing.add_line(format!("pile_{idx}"), pts, CadLineKind::Liner);
                if let Some(line) = drawing.lines.last_mut() {
                    line.ring = Some(line.name.clone());
                }
                true
            }
            CadTool::DrawJoint if pts.len() >= 2 => {
                let idx = drawing.lines.len() + 1;
                drawing.add_line(format!("joint_{idx}"), pts, CadLineKind::Joint);
                true
            }
            CadTool::DrawGeogrid if pts.len() >= 2 => {
                let idx = drawing.lines.len() + 1;
                drawing.add_line(format!("geogrid_{idx}"), pts, CadLineKind::Geogrid);
                if let Some(line) = drawing.lines.last_mut() {
                    line.add_interfaces = self.geogrid_slips;
                }
                true
            }
            CadTool::DrawSplitLine if pts.len() >= 2 => {
                let idx = drawing.lines.len() + 1;
                drawing.add_line(format!("split_{idx}"), pts, CadLineKind::Split);
                true
            }
            _ => false,
        }
    }

    /// Handle CLI coordinate input (`x,y`, `@dx,dy`, `@L<angle`). Returns `true` if drawing changed.
    pub fn submit_cli(&mut self, drawing: &mut Drawing) -> bool {
        if self.tool == CadTool::SelectDrag {
            self.cli_error = "Choose a drafting tool to enter points.".into();
            return false;
        }
        let last = self.draft_pts.last().copied();
        match parse_cli_coord(&self.cli_input, last) {
            Ok(pt) => {
                self.cli_error.clear();
                self.cli_input.clear();
                self.push_point(pt, drawing)
            }
            Err(e) => {
                self.cli_error = e.to_string();
                false
            }
        }
    }
}

/// Show NATM Tunnel Designer floating window; returns the tunnel if one was placed.
pub fn show_tunnel_designer_window(
    ctx: &egui::Context,
    cad: &mut CadState,
    drawing: &mut Drawing,
) -> Option<PlacedTunnel> {
    if !cad.show_tunnel_designer {
        return None;
    }
    let mut placed = None;
    let mut open = cad.show_tunnel_designer;
    egui::Window::new("NATM / Circular Tunnel Designer").open(&mut open).default_width(340.0).show(
        ctx,
        |ui| {
            ui.horizontal(|ui| {
                ui.label("Name:");
                ui.text_edit_singleline(&mut cad.tunnel_cfg.name);
            });
            ui.horizontal(|ui| {
                ui.selectable_value(&mut cad.tunnel_cfg.shape, TunnelShape::Natm, "NATM Arch");
                ui.selectable_value(&mut cad.tunnel_cfg.shape, TunnelShape::Circle, "Circle");
            });
            ui.horizontal(|ui| {
                ui.add(egui::DragValue::new(&mut cad.tunnel_cfg.center[0]).prefix("cx: "));
                ui.add(egui::DragValue::new(&mut cad.tunnel_cfg.center[1]).prefix("cy: "));
            });
            ui.add(
                egui::DragValue::new(&mut cad.tunnel_cfg.radius)
                    .prefix("Crown R [m]: ")
                    .range(0.5..=50.0),
            );
            if cad.tunnel_cfg.shape == TunnelShape::Natm {
                ui.add(
                    egui::DragValue::new(&mut cad.tunnel_cfg.wall_radius)
                        .prefix("Wall R2 [m]: ")
                        .range(0.5..=100.0),
                );
                ui.add(
                    egui::DragValue::new(&mut cad.tunnel_cfg.wall_height)
                        .prefix("Wall h [m]: ")
                        .range(0.0..=30.0),
                );
                ui.add(
                    egui::DragValue::new(&mut cad.tunnel_cfg.invert_depth)
                        .prefix("Invert sag [m]: ")
                        .range(0.0..=15.0),
                );
            }
            ui.add(
                egui::DragValue::new(&mut cad.tunnel_cfg.segments)
                    .prefix("Segments: ")
                    .range(12..=120),
            );
            ui.checkbox(&mut cad.tunnel_as_excavation, "Add as excavation region (staged)");
            if cad.tunnel_as_excavation {
                let cfg = &mut cad.tunnel_cfg;
                ui.horizontal(|ui| {
                    ui.label("Excavate:");
                    ui.selectable_value(&mut cfg.parts, 1, "Full face");
                    ui.selectable_value(&mut cfg.parts, 2, "Heading + bench");
                    ui.selectable_value(&mut cfg.parts, 3, "+ invert");
                });
                if cfg.parts > 1 {
                    ui.horizontal(|ui| {
                        let level = |v| egui::DragValue::new(v).speed(0.05);
                        ui.add(level(&mut cfg.heading_level).prefix("Heading floor [m]: "));
                        if cfg.parts > 2 {
                            ui.add(level(&mut cfg.invert_level).prefix("Bench floor [m]: "));
                        }
                    });
                    ui.weak("Levels are relative to the center.");
                }
            }
            ui.checkbox(&mut cad.tunnel_lining, "Line the perimeter");
            if cad.tunnel_lining {
                ui.horizontal(|ui| {
                    let l = &cad.lining_cfg;
                    ui.label(format!(
                        "{:.2} m shotcrete, ribs every {:.2} m",
                        l.thickness, l.rib_spacing
                    ));
                    if ui.button("Edit...").clicked() {
                        cad.show_lining_designer = true;
                    }
                });
                ui.add(
                    egui::DragValue::new(&mut cad.tunnel_fresh_percent)
                        .prefix("Stiffness of fresh shotcrete [%]: ")
                        .range(1.0..=100.0),
                )
                .on_hover_text("For the stage that installs it; it has cured in the next one.");
                if cad.tunnel_as_excavation {
                    ui.checkbox(&mut cad.tunnel_interface, "Interface between lining and ground");
                }
            }
            ui.checkbox(&mut cad.tunnel_add_bolts, "Add radial rock bolts around crown");
            if cad.tunnel_add_bolts {
                ui.horizontal(|ui| {
                    ui.add(
                        egui::DragValue::new(&mut cad.tunnel_bolt_len)
                            .prefix("L [m]: ")
                            .range(0.5..=20.0),
                    );
                    ui.add(
                        egui::DragValue::new(&mut cad.tunnel_bolt_spacing)
                            .prefix("Spacing [m]: ")
                            .range(0.3..=10.0),
                    );
                });
                cad.bolt.show(ui, drawing);
            }
            if cad.tunnel_as_excavation {
                ui.checkbox(&mut cad.tunnel_stages, "Generate the excavation stages")
                    .on_hover_text(
                        "Meshes the drawing and appends, for each part, one stage that excavates \
                         it and one that installs its lining and bolts.",
                    );
                if cad.tunnel_stages {
                    ui.add(
                        egui::DragValue::new(&mut cad.tunnel_released_percent)
                            .prefix("Released before support [%]: ")
                            .range(0.0..=95.0),
                    );
                }
            }
            let problem = if cad.tunnel_as_excavation {
                cad.tunnel_cfg.excavation_parts().err()
            } else {
                cad.tunnel_cfg.validate().err()
            }
            .or_else(|| cad.lining_cfg.validate().err().filter(|_| cad.tunnel_lining));
            if let Some(e) = problem {
                ui.colored_label(egui::Color32::LIGHT_RED, e.to_string());
            } else if ui.button("Insert Tunnel into CAD").clicked() {
                match cad.insert_tunnel(drawing) {
                    Ok(tunnel) => {
                        cad.tunnel_error.clear();
                        placed = Some(tunnel);
                    }
                    Err(e) => cad.tunnel_error = e.to_string(),
                }
            }
            if !cad.tunnel_error.is_empty() {
                ui.colored_label(egui::Color32::LIGHT_RED, &cad.tunnel_error);
            }
        },
    );
    cad.show_tunnel_designer = open;
    placed
}

/// Show Composite NATM Lining Designer; returns `Some(LinerSpec)` when added to the model.
pub fn show_lining_designer_window(ctx: &egui::Context, cad: &mut CadState) -> Option<LinerSpec> {
    if !cad.show_lining_designer {
        return None;
    }
    let mut created = None;
    let mut open = cad.show_lining_designer;
    egui::Window::new("Composite Lining Designer (Shotcrete + Steel Ribs)")
        .open(&mut open)
        .default_width(340.0)
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label("Name:");
                ui.text_edit_singleline(&mut cad.lining_cfg.name);
            });
            ui.add(
                egui::DragValue::new(&mut cad.lining_cfg.thickness)
                    .prefix("Thickness [m]: ")
                    .speed(0.01)
                    .range(0.02..=2.0),
            );
            ui.add(
                egui::DragValue::new(&mut cad.lining_cfg.e_shotcrete)
                    .prefix("E shotcrete [kPa]: ")
                    .speed(1e5),
            );
            ui.add(
                egui::DragValue::new(&mut cad.lining_cfg.rib_area)
                    .prefix("Rib area [m2]: ")
                    .speed(0.0005)
                    .range(0.0..=0.2),
            );
            ui.add(
                egui::DragValue::new(&mut cad.lining_cfg.rib_inertia)
                    .prefix("Rib I [m4]: ")
                    .speed(1e-6)
                    .range(0.0..=0.01),
            );
            ui.horizontal(|ui| {
                let size = |v| egui::DragValue::new(v).speed(0.005).range(0.0..=1.0);
                ui.add(size(&mut cad.lining_cfg.rib_height).prefix("Rib height [m]: "));
                ui.add(size(&mut cad.lining_cfg.cover).prefix("Cover [m]: "));
            });
            ui.add(
                egui::DragValue::new(&mut cad.lining_cfg.rib_spacing)
                    .prefix("Rib spacing [m]: ")
                    .speed(0.1)
                    .range(0.2..=5.0),
            );
            ui.horizontal(|ui| {
                let strength = |v| egui::DragValue::new(v).speed(100.0).range(0.0..=1e6);
                let [fc, ft] = &mut cad.lining_cfg.shotcrete_strength;
                ui.add(strength(fc).prefix("fc [kPa]: ")).on_hover_text("Compressive strength");
                ui.add(strength(ft).prefix("ft [kPa]: ")).on_hover_text("Tensile strength");
            });
            ui.horizontal(|ui| {
                let yields = egui::DragValue::new(&mut cad.lining_cfg.steel_yield).speed(1000.0);
                ui.add(yields.range(0.0..=1e7).prefix("Rib fy [kPa]: "));
                let web = egui::DragValue::new(&mut cad.lining_cfg.rib_shear_area).speed(1e-4);
                ui.add(web.range(0.0..=0.2).prefix("Rib web [m2]: "))
                    .on_hover_text("Area that carries shear");
            });
            match cad.lining_cfg.to_liner_spec() {
                Ok(spec) => {
                    ui.label(format!(
                        "Equivalent: EA = {:.2e} kN/m, EI = {:.2e} kNm2/m",
                        spec.e * spec.a,
                        spec.e * spec.i
                    ));
                    if ui.button("Add Liner to Model").clicked() {
                        created = Some(spec);
                    }
                }
                Err(e) => {
                    ui.colored_label(egui::Color32::LIGHT_RED, e.to_string());
                }
            }
        });
    cad.show_lining_designer = open;
    created
}
