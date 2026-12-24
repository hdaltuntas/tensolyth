//! Interactive 2D CAD drafting tools (GRID/SNAP/ORTHO/OSNAP, CLI coordinate input,
//! mouse-click polygon/line/pile/bolt/refinement-zone drawing, vertex dragging,
//! NATM Tunnel Designer, and Composite Lining Designer).

use tensolyth_cad::{
    bond_tag, default_bolt_spec, parse_cli_coord, BoltKind, CadLineKind, Drawing, LiningSystem, TunnelSection, TunnelShape,
};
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
        egui::ComboBox::from_id_salt("bolt_kind")
            .selected_text(label(self.kind))
            .show_ui(ui, |ui| {
                for k in [BoltKind::EndAnchored, BoltKind::FullyBonded, BoltKind::Tieback] {
                    ui.selectable_value(&mut self.kind, k, label(k));
                }
            });
        if self.kind == BoltKind::Tieback {
            ui.add(
                egui::DragValue::new(&mut self.bonded_length)
                    .prefix("Bonded length [m]: ")
                    .speed(0.1)
                    .range(0.1..=100.0),
            );
        }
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
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CadTool {
    SelectDrag,
    DrawPolygon,
    DrawVoid,
    DrawLiner,
    DrawPile,
    DrawSplitLine,
    DrawBolt,
    DrawBoltPattern,
    PlaceRefinementZone,
    DrawPiezoLine,
}

/// Vertex being dragged with the select tool.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DraggedVertex {
    Region { region: usize, vertex: usize },
    /// Vertex of the selected stage's piezometric line.
    Piezo(usize),
}

impl CadTool {
    pub fn label(self) -> &'static str {
        match self {
            Self::SelectDrag => "Select / Drag Vertex",
            Self::DrawPolygon => "Polygon Region",
            Self::DrawVoid => "Void / Hole",
            Self::DrawLiner => "Liner / Beam",
            Self::DrawPile => "Pile (+Interfaces)",
            Self::DrawSplitLine => "Split / Constraint Line",
            Self::DrawBolt => "Single Bolt / Anchor",
            Self::DrawBoltPattern => "Bolt Pattern Along Edge",
            Self::PlaceRefinementZone => "Refinement Zone",
            Self::DrawPiezoLine => "Piezometric Line (stage)",
        }
    }
}

pub struct CadState {
    pub tool: CadTool,
    pub grid: bool,
    pub snap: bool,
    pub ortho: bool,
    pub osnap: bool,
    pub grid_step: f64,
    pub draft_pts: Vec<[f64; 2]>,
    pub cli_input: String,
    pub cli_error: String,
    pub dragging_vertex: Option<DraggedVertex>,

    // Tunnel & Lining Designer dialogs.
    pub show_tunnel_designer: bool,
    pub tunnel_cfg: TunnelSection,
    pub tunnel_as_excavation: bool,
    pub tunnel_add_bolts: bool,
    pub tunnel_bolt_len: f64,
    pub tunnel_bolt_spacing: f64,

    pub show_lining_designer: bool,
    pub lining_cfg: LiningSystem,

    pub ref_zone_radius: f64,
    pub ref_zone_h: f64,
    pub pattern_bolt_len: f64,
    pub pattern_bolt_spacing: f64,
    pub pattern_flip_side: bool,
    pub bolt: BoltOptions,
    /// Properties of newly drawn bolts, for the model to take over.
    pub new_bolt_specs: Vec<BoltSpec>,
}

impl Default for CadState {
    fn default() -> Self {
        Self {
            tool: CadTool::SelectDrag,
            grid: true,
            snap: true,
            ortho: false,
            osnap: true,
            grid_step: 1.0,
            draft_pts: Vec::new(),
            cli_input: String::new(),
            cli_error: String::new(),
            dragging_vertex: None,
            show_tunnel_designer: false,
            tunnel_cfg: TunnelSection::default(),
            tunnel_as_excavation: true,
            tunnel_add_bolts: false,
            tunnel_bolt_len: 3.0,
            tunnel_bolt_spacing: 1.5,
            show_lining_designer: false,
            lining_cfg: LiningSystem::default(),
            ref_zone_radius: 4.0,
            ref_zone_h: 0.4,
            pattern_bolt_len: 3.0,
            pattern_bolt_spacing: 1.5,
            pattern_flip_side: false,
            bolt: BoltOptions::default(),
            new_bolt_specs: Vec::new(),
        }
    }
}

impl CadState {
    /// Apply OSNAP (existing vertices), ORTHO, and GRID SNAP to a raw world point.
    pub fn snap_point(&self, raw: [f64; 2], drawing: &Drawing, view_scale: f64) -> [f64; 2] {
        let mut p = raw;
        if self.osnap {
            let tol = 12.0 / view_scale.max(1e-3);
            let mut best = tol * tol;
            for r in &drawing.regions {
                for &v in &r.vertices {
                    let d2 = (v[0] - raw[0]).powi(2) + (v[1] - raw[1]).powi(2);
                    if d2 < best {
                        best = d2;
                        p = v;
                    }
                }
            }
            for l in &drawing.lines {
                for &v in &l.vertices {
                    let d2 = (v[0] - raw[0]).powi(2) + (v[1] - raw[1]).powi(2);
                    if d2 < best {
                        best = d2;
                        p = v;
                    }
                }
            }
            if best < tol * tol {
                return p;
            }
        }
        if self.ortho {
            if let Some(&last) = self.draft_pts.last() {
                if (p[0] - last[0]).abs() >= (p[1] - last[1]).abs() {
                    p[1] = last[1];
                } else {
                    p[0] = last[0];
                }
            }
        }
        if self.snap && self.grid_step > 0.0 {
            p[0] = (p[0] / self.grid_step).round() * self.grid_step;
            p[1] = (p[1] / self.grid_step).round() * self.grid_step;
        }
        p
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
        let before: Vec<String> = drawing.bolts.iter().map(|b| b.tag().to_string()).collect();
        match drawing.add_bolts(&tag, self.bolt.kind, self.bolt.bonded_length, axes) {
            Ok(tag) => {
                if !before.contains(&tag) {
                    self.new_bolt_specs.extend(self.bolt.specs(&tag));
                }
                self.cli_error.clear();
                true
            }
            Err(e) => {
                self.cli_error = e.to_string();
                false
            }
        }
    }

    /// Push a drafted point; returns `true` if a complete entity was committed to `drawing`.
    pub fn push_point(&mut self, pt: [f64; 2], drawing: &mut Drawing) -> bool {
        match self.tool {
            CadTool::SelectDrag => false,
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
                    if len > 1e-6 {
                        let sign = if self.pattern_flip_side { -1.0 } else { 1.0 };
                        let nx = sign * (-dy / len);
                        let ny = sign * (dx / len);
                        let spacing = self.pattern_bolt_spacing.max(0.2);
                        let n = ((len / spacing).floor() as usize).max(1);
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
                        self.place_bolts(drawing, "bolts", &axes);
                    }
                    self.draft_pts.clear();
                    return true;
                }
                false
            }
            _ => {
                self.draft_pts.push(pt);
                false
            }
        }
    }

    /// Finalize multi-point polygon or polyline entity. Returns `true` if committed.
    pub fn finish_draft(&mut self, drawing: &mut Drawing) -> bool {
        let pts = std::mem::take(&mut self.draft_pts);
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
                drawing.add_line(format!("pile_{idx}"), pts, CadLineKind::Pile);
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

/// Show NATM Tunnel Designer floating window; returns `true` if a tunnel was placed.
pub fn show_tunnel_designer_window(
    ctx: &egui::Context,
    cad: &mut CadState,
    drawing: &mut Drawing,
) -> bool {
    if !cad.show_tunnel_designer {
        return false;
    }
    let mut placed = false;
    let mut open = cad.show_tunnel_designer;
    egui::Window::new("NATM / Circular Tunnel Designer")
        .open(&mut open)
        .default_width(340.0)
        .show(ctx, |ui| {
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
            ui.checkbox(
                &mut cad.tunnel_as_excavation,
                "Add as excavation region (staged)",
            );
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
            if let Err(e) = cad.tunnel_cfg.validate() {
                ui.colored_label(egui::Color32::LIGHT_RED, e.to_string());
            } else if ui.button("Insert Tunnel into CAD").clicked() {
                if drawing
                    .add_natm_tunnel(&cad.tunnel_cfg, cad.tunnel_as_excavation)
                    .is_ok()
                {
                    if cad.tunnel_add_bolts {
                        if let Ok(bolts) = cad.tunnel_cfg.radial_bolts(
                            cad.tunnel_bolt_len,
                            cad.tunnel_bolt_spacing,
                            -cad.tunnel_cfg.wall_height * 0.5,
                        ) {
                            let prefix = format!("{}_bolts", cad.tunnel_cfg.name);
                            cad.place_bolts(drawing, &prefix, &bolts);
                        }
                    }
                    placed = true;
                }
            }
        });
    cad.show_tunnel_designer = open;
    placed
}

/// Show Composite NATM Lining Designer; returns `Some(LinerSpec)` when added to the model.
pub fn show_lining_designer_window(
    ctx: &egui::Context,
    cad: &mut CadState,
) -> Option<LinerSpec> {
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
            ui.add(
                egui::DragValue::new(&mut cad.lining_cfg.rib_spacing)
                    .prefix("Rib spacing [m]: ")
                    .speed(0.1)
                    .range(0.2..=5.0),
            );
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
