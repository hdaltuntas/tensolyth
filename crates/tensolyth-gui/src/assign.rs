//! Assigning materials, excavation, restraints, loads, and seepage conditions by picking on the
//! canvas.

use std::collections::BTreeSet;
use std::ops::Range;
use tensolyth_cad::{BoundarySegment, EdgeSpan};
use tensolyth_core::Result;
use tensolyth_model::{
    EdgeLoad, Fixity, FluxBC, HeadBC, Model, PointLoad, Roller, Spring, SpringPlace, Stage,
    StageLoad, WaterCondition,
};

/// Stages an assignment applies to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scope {
    ThisStage,
    /// The selected stage and all later ones.
    Onward,
    /// The ground as found: every stage and the initial stresses.
    AllStages,
}

impl Scope {
    pub fn label(self) -> &'static str {
        match self {
            Self::ThisStage => "This stage only",
            Self::Onward => "This and later stages",
            Self::AllStages => "All stages",
        }
    }

    fn stages(self, selected: usize, count: usize) -> Range<usize> {
        let selected = selected.min(count);
        match self {
            Self::ThisStage => selected..(selected + 1).min(count),
            Self::Onward => selected..count,
            Self::AllStages => 0..count,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum RegionCommand {
    Material(String, Scope),
    Excavate(Scope),
    Restore(Scope),
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BoundaryCommand {
    /// Fix `ux` and `uy`; neither frees the boundary.
    Restrain(bool, bool),
    /// Pressure into the soil and shear.
    Load(f64, f64),
    /// Hold the surface across it in some stages.
    Slide,
    /// Winkler bed with this stiffness across the surface.
    Bed(f64),
    Head(f64),
    Flux(f64),
    SeepageFace,
}

#[derive(Debug, Clone, PartialEq)]
pub enum AssignTool {
    Material(String),
    Excavate,
    Restore,
    Boundary,
}

pub struct AssignState {
    pub tool: Option<AssignTool>,
    pub material_scope: Scope,
    /// Scope of excavation, loads, and water.
    pub scope: Scope,
    pub picked: Vec<EdgeSpan>,
    /// Pick end points instead of edges.
    pub corners: bool,
    /// Corner of the selection window being dragged, in world coordinates.
    pub window_from: Option<[f64; 2]>,
    /// Region the context menu was opened on.
    pub menu_region: Option<i32>,
    qn: f64,
    qt: f64,
    factor: f64,
    head: f64,
    flux: f64,
    bed: f64,
}

impl Default for AssignState {
    fn default() -> Self {
        Self {
            tool: None,
            material_scope: Scope::AllStages,
            scope: Scope::Onward,
            picked: Vec::new(),
            corners: false,
            window_from: None,
            menu_region: None,
            qn: 50.0,
            qt: 0.0,
            factor: 1.0,
            head: 8.0,
            flux: 0.0,
            bed: 1e4,
        }
    }
}

impl AssignState {
    pub fn stop(&mut self) {
        self.tool = None;
        self.picked.clear();
        self.window_from = None;
        self.menu_region = None;
    }

    /// What the active brush does to a region.
    pub fn region_command(&self) -> Option<RegionCommand> {
        match self.tool.as_ref()? {
            AssignTool::Material(name) => {
                Some(RegionCommand::Material(name.clone(), self.material_scope))
            }
            AssignTool::Excavate => Some(RegionCommand::Excavate(self.scope)),
            AssignTool::Restore => Some(RegionCommand::Restore(self.scope)),
            AssignTool::Boundary => None,
        }
    }

    pub fn toggle(&mut self, span: EdgeSpan) {
        match self.picked.iter().position(|s| *s == span) {
            Some(i) => {
                self.picked.remove(i);
            }
            None => self.picked.push(span),
        }
    }

    pub fn add(&mut self, spans: impl IntoIterator<Item = EdgeSpan>) {
        for span in spans {
            if !self.picked.contains(&span) {
                self.picked.push(span);
            }
        }
    }

    /// Forget picks that no longer exist after the drawing changed.
    pub fn keep_existing(&mut self, segments: &[BoundarySegment]) {
        self.picked.retain(|p| {
            segments.iter().any(|s| s.span == *p || s.end_span(0) == *p || s.end_span(1) == *p)
        });
    }
}

/// Tool panel. Boundaries can only be picked on the drawing, so they are offered in CAD mode.
pub fn show_assign_panel(
    ui: &mut egui::Ui,
    state: &mut AssignState,
    model: &Model,
    cad: bool,
) -> Option<BoundaryCommand> {
    let mut command = None;
    ui.strong("Assign on Canvas");
    ui.horizontal(|ui| {
        let brush = match &state.tool {
            Some(AssignTool::Material(name)) => Some(name.clone()),
            _ => None,
        };
        egui::ComboBox::from_id_salt("material_brush")
            .selected_text(brush.as_deref().unwrap_or("Material..."))
            .show_ui(ui, |ui| {
                for name in model.materials.keys() {
                    let tool = Some(AssignTool::Material(name.clone()));
                    ui.selectable_value(&mut state.tool, tool, name);
                }
            });
        for (tool, label) in [(AssignTool::Excavate, "Excavate"), (AssignTool::Restore, "Restore")]
        {
            ui.selectable_value(&mut state.tool, Some(tool), label);
        }
    });
    if cad {
        let edges = "Edges: restraint / load / seepage";
        ui.selectable_value(&mut state.tool, Some(AssignTool::Boundary), edges);
    } else if state.tool == Some(AssignTool::Boundary) {
        state.stop();
    }

    let choose = |ui: &mut egui::Ui, scope: &mut Scope, options: &[Scope]| {
        egui::ComboBox::from_id_salt("assign_scope").selected_text(scope.label()).show_ui(
            ui,
            |ui| {
                for &s in options {
                    ui.selectable_value(scope, s, s.label());
                }
            },
        );
    };
    let staged = [Scope::Onward, Scope::ThisStage];
    match state.tool {
        None => {}
        Some(AssignTool::Material(_)) => {
            let all = [Scope::AllStages, Scope::Onward, Scope::ThisStage];
            choose(ui, &mut state.material_scope, &all);
            ui.weak("Click regions, or drag a window around them.");
        }
        Some(AssignTool::Excavate | AssignTool::Restore) => {
            choose(ui, &mut state.scope, &staged);
            ui.weak("Click regions, or drag a window around them.");
        }
        Some(AssignTool::Boundary) => {
            ui.horizontal(|ui| {
                let before = state.corners;
                ui.selectable_value(&mut state.corners, false, "Edges");
                ui.selectable_value(&mut state.corners, true, "Corners");
                if state.corners != before {
                    state.picked.clear();
                }
                ui.label(format!("{} picked", state.picked.len()));
                if ui.small_button("Clear").clicked() {
                    state.picked.clear();
                }
            });
            ui.weak("Click to pick, double-click for a chain, drag for a window.");
            let any = !state.picked.is_empty();
            ui.add_enabled_ui(any, |ui| {
                ui.horizontal(|ui| {
                    for (label, ux, uy) in [
                        ("Free", false, false),
                        ("Fix X", true, false),
                        ("Fix Y", false, true),
                        ("Fix XY", true, true),
                    ] {
                        if ui.button(label).clicked() {
                            command = Some(BoundaryCommand::Restrain(ux, uy));
                        }
                    }
                });
                ui.weak("Restraints hold in every stage.");
            });
            ui.add_enabled_ui(any && !state.corners, |ui| {
                choose(ui, &mut state.scope, &staged);
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut state.qn).prefix("qn: "));
                    ui.add(egui::DragValue::new(&mut state.qt).prefix("qt: "));
                    ui.add(egui::DragValue::new(&mut state.factor).prefix("x ").speed(0.05));
                    if ui.button("Load").clicked() {
                        let f = state.factor;
                        command = Some(BoundaryCommand::Load(f * state.qn, f * state.qt));
                    }
                });
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut state.head).prefix("h: ").speed(0.1));
                    if ui.button("Head").clicked() {
                        command = Some(BoundaryCommand::Head(state.head));
                    }
                    ui.add(egui::DragValue::new(&mut state.flux).prefix("q: ").speed(1e-6));
                    if ui.button("Flux").clicked() {
                        command = Some(BoundaryCommand::Flux(state.flux));
                    }
                });
                if ui.button("Seepage face").clicked() {
                    command = Some(BoundaryCommand::SeepageFace);
                }
                ui.horizontal(|ui| {
                    let hint = "Holds the surface across it, whichever way it faces";
                    if ui.button("Slide").on_hover_text(hint).clicked() {
                        command = Some(BoundaryCommand::Slide);
                    }
                    let drag = egui::DragValue::new(&mut state.bed).prefix("kn: ").speed(100.0);
                    ui.add(drag.range(1.0..=1e12));
                    if ui.button("Bed").on_hover_text("Winkler springs [kPa/m]").clicked() {
                        command = Some(BoundaryCommand::Bed(state.bed));
                    }
                });
            });
        }
    }
    if state.tool.is_some() && ui.button("Done (Esc)").clicked() {
        state.stop();
    }
    command
}

/// Entries of a region's context menu.
pub fn region_menu(
    ui: &mut egui::Ui,
    model: &Model,
    region: i32,
    selected: usize,
) -> Option<RegionCommand> {
    let mut command = None;
    let n = selected + 1;
    ui.strong(format!("Region R{region}"));
    for (title, scope) in [
        ("Assign material".to_string(), Scope::AllStages),
        (format!("Material from stage {n} on"), Scope::Onward),
    ] {
        ui.menu_button(title, |ui| {
            for name in model.materials.keys() {
                if ui.button(name).clicked() {
                    command = Some(RegionCommand::Material(name.clone(), scope));
                    ui.close_menu();
                }
            }
        });
    }
    ui.separator();
    for (label, c) in [
        (format!("Excavate in stage {n} and later"), RegionCommand::Excavate(Scope::Onward)),
        (format!("Excavate in stage {n} only"), RegionCommand::Excavate(Scope::ThisStage)),
        (format!("Restore in stage {n} and later"), RegionCommand::Restore(Scope::Onward)),
    ] {
        if ui.button(label).clicked() {
            command = Some(c);
            ui.close_menu();
        }
    }
    command
}

pub fn apply_to_regions(
    model: &mut Model,
    regions: &[i32],
    selected: usize,
    command: &RegionCommand,
) {
    let count = model.stages.len();
    match command {
        RegionCommand::Material(name, scope) => {
            for &r in regions {
                if *scope == Scope::AllStages {
                    model.region_material.insert(r, name.clone());
                }
                let base = model.region_material.get(&r) == Some(name);
                for stage in &mut model.stages[scope.stages(selected, count)] {
                    if base {
                        stage.material_override.remove(&r);
                    } else {
                        stage.material_override.insert(r, name.clone());
                    }
                }
            }
        }
        RegionCommand::Excavate(scope) | RegionCommand::Restore(scope) => {
            let all: BTreeSet<i32> = model.mesh.regions().into_iter().collect();
            let restore = matches!(command, RegionCommand::Restore(_));
            for stage in &mut model.stages[scope.stages(selected, count)] {
                let mut active = stage.active_regions.take().unwrap_or_else(|| all.clone());
                for &r in regions {
                    if restore {
                        active.insert(r);
                        stage.core_support.remove(&r);
                    } else {
                        active.remove(&r);
                        stage.core_softening.remove(&r);
                    }
                }
                stage.active_regions = (active != all).then_some(active);
            }
        }
    }
}

/// Apply a staged boundary condition to the set `name`. Restraints are not staged; see
/// `Drawing::restrain`.
pub fn apply_to_boundary(
    stages: &mut [Stage],
    name: &str,
    selected: usize,
    scope: Scope,
    command: BoundaryCommand,
) {
    let range = scope.stages(selected, stages.len());
    for stage in &mut stages[range] {
        if let BoundaryCommand::Load(qn, qt) = command {
            stage.loads.push(StageLoad::Edge(EdgeLoad {
                edge_set: name.into(),
                qn,
                qt,
                ..EdgeLoad::default()
            }));
            continue;
        }
        if command == BoundaryCommand::Slide {
            stage.fixities.push(Fixity::sliding(name, Roller::Normal));
            continue;
        }
        if let BoundaryCommand::Bed(kn) = command {
            stage.springs.retain(|s| s.name != name);
            stage.springs.push(Spring {
                name: name.into(),
                place: SpringPlace::Bed(name.into()),
                stiffness: [kn, 0.0],
                compression_only: false,
            });
            continue;
        }
        if !matches!(stage.water, WaterCondition::Seepage { .. }) {
            stage.water = WaterCondition::Seepage {
                head_bcs: Vec::new(),
                flux_bcs: Vec::new(),
                seepage_faces: Vec::new(),
            };
        }
        if let WaterCondition::Seepage { head_bcs, flux_bcs, seepage_faces } = &mut stage.water {
            match command {
                BoundaryCommand::Head(head) => {
                    head_bcs.push(HeadBC { node_set: name.into(), head })
                }
                BoundaryCommand::Flux(q) => flux_bcs.push(FluxBC { edge_set: name.into(), q }),
                BoundaryCommand::SeepageFace => seepage_faces.push(name.into()),
                BoundaryCommand::Restrain(..)
                | BoundaryCommand::Load(..)
                | BoundaryCommand::Slide
                | BoundaryCommand::Bed(_) => {}
            }
        }
    }
}

/// Add a point load to the selected stage, and to later ones with `Scope::Onward`.
pub fn add_point_load(stages: &mut [Stage], load: &PointLoad, selected: usize, scope: Scope) {
    let range = scope.stages(selected, stages.len());
    for stage in &mut stages[range] {
        stage.loads.push(StageLoad::Point(load.clone()));
    }
}

/// Set the piezometric line of the selected stage, and of later ones with `Scope::Onward`.
pub fn set_piezo_line(
    stages: &mut [Stage],
    points: Vec<[f64; 2]>,
    selected: usize,
    scope: Scope,
) -> Result<()> {
    let water = WaterCondition::piezo(points)?;
    let range = scope.stages(selected, stages.len());
    for stage in &mut stages[range] {
        stage.water = water.clone();
        if let Some(time) = &mut stage.time {
            time.transient_seepage = false;
        }
    }
    Ok(())
}

/// Move a vertex of the selected stage's piezometric line, keeping it between its neighbours. Later
/// stages that share the line follow.
pub fn move_piezo_vertex(stages: &mut [Stage], selected: usize, vertex: usize, to: [f64; 2]) {
    let Some(old) = stages.get(selected).map(|s| s.water.clone()) else {
        return;
    };
    let mut new = old.clone();
    let WaterCondition::PiezoLine { polyline } = &mut new else {
        return;
    };
    if vertex >= polyline.len() {
        return;
    }
    const GAP: f64 = 1e-3;
    let left = vertex.checked_sub(1).map(|i| polyline[i][0] + GAP);
    let right = polyline.get(vertex + 1).map(|p| p[0] - GAP);
    let x = to[0].max(left.unwrap_or(f64::NEG_INFINITY)).min(right.unwrap_or(f64::INFINITY));
    polyline[vertex] = [x, to[1]];
    for stage in stages[selected..].iter_mut().take_while(|s| s.water == old) {
        stage.water = new.clone();
    }
}

/// The segments reached from `start` without a junction of more than two segments or a turn sharper
/// than 30 degrees.
pub fn chain(segments: &[BoundarySegment], start: usize) -> Vec<usize> {
    let mut out = vec![start];
    for first_end in [0, 1] {
        let (mut at, mut end) = (start, first_end);
        loop {
            let node = segments[at].junctions[end];
            let mut next =
                (0..segments.len()).filter(|&i| i != at && segments[i].junctions.contains(&node));
            let (Some(i), None) = (next.next(), next.next()) else {
                break;
            };
            let enter = usize::from(segments[i].junctions[1] == node);
            let direction = |s: &BoundarySegment, from: usize| {
                let (a, b) = (s.ends[from], s.ends[1 - from]);
                let len = (b[0] - a[0]).hypot(b[1] - a[1]);
                [(b[0] - a[0]) / len, (b[1] - a[1]) / len]
            };
            let u = direction(&segments[at], 1 - end);
            let v = direction(&segments[i], enter);
            if u[0] * v[0] + u[1] * v[1] < 30.0_f64.to_radians().cos() || out.contains(&i) {
                break;
            }
            out.push(i);
            (at, end) = (i, 1 - enter);
        }
    }
    out
}

/// Distance from `p` to a segment.
pub fn distance_to(segment: &BoundarySegment, p: [f64; 2]) -> f64 {
    let [a, b] = segment.ends;
    let d = [b[0] - a[0], b[1] - a[1]];
    let len2 = (d[0] * d[0] + d[1] * d[1]).max(f64::MIN_POSITIVE);
    let t = (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / len2).clamp(0.0, 1.0);
    (a[0] + t * d[0] - p[0]).hypot(a[1] + t * d[1] - p[1])
}

#[cfg(test)]
mod tests {
    use super::*;
    use tensolyth_cad::{transfer_model, Drawing};
    use tensolyth_core::ElemType;
    use tensolyth_model::MaterialSpec;

    fn model() -> Model {
        let mut d = Drawing::new(2.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        d.add_rectangle("pit", 2, 6.0, 6.0, 6.0, 4.0);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mut m = transfer_model(&base, d.remesh(ElemType::T3, Some(&base.mesh)).unwrap());
        m.materials.insert("rock".into(), MaterialSpec::elastic("rock", 1e6, 0.2, 25.0));
        m.stages = vec![Stage::new("a"), Stage::new("b"), Stage::new("c")];
        m
    }

    fn overrides(m: &Model) -> Vec<Option<&str>> {
        let of = |s: &'_ Stage| s.material_override.contains_key(&2);
        m.stages.iter().map(|s| of(s).then(|| s.material_override[&2].as_str())).collect()
    }

    #[test]
    fn material_scope() {
        let mut m = model();
        let base = m.region_material[&2].clone();
        let rock = |scope| RegionCommand::Material("rock".into(), scope);
        apply_to_regions(&mut m, &[2], 1, &rock(Scope::Onward));
        assert_eq!(overrides(&m), [None, Some("rock"), Some("rock")]);
        apply_to_regions(&mut m, &[2], 2, &RegionCommand::Material(base.clone(), Scope::ThisStage));
        assert_eq!(overrides(&m), [None, Some("rock"), None]);
        assert_eq!(m.region_material[&2], base);
        apply_to_regions(&mut m, &[2], 0, &rock(Scope::AllStages));
        assert_eq!(overrides(&m), [None, None, None]);
        assert_eq!(m.region_material[&2], "rock");
        assert_eq!(m.region_material[&1], base);
    }

    #[test]
    fn excavation_scope() {
        let mut m = model();
        apply_to_regions(&mut m, &[2], 1, &RegionCommand::Excavate(Scope::Onward));
        let only_soil = Some(BTreeSet::from([1]));
        let active =
            |m: &Model| -> Vec<_> { m.stages.iter().map(|s| s.active_regions.clone()).collect() };
        assert_eq!(active(&m), [None, only_soil.clone(), only_soil.clone()]);
        apply_to_regions(&mut m, &[2], 2, &RegionCommand::Restore(Scope::ThisStage));
        assert_eq!(active(&m), [None, only_soil, None]);
    }

    #[test]
    fn loads_and_seepage_apply_from_the_selected_stage() {
        let mut m = model();
        apply_to_boundary(&mut m.stages, "s", 1, Scope::Onward, BoundaryCommand::Load(5.0, 0.0));
        assert_eq!(m.stages.iter().map(|s| s.loads.len()).collect::<Vec<_>>(), [0, 1, 1]);
        for c in [BoundaryCommand::Head(3.0), BoundaryCommand::SeepageFace] {
            apply_to_boundary(&mut m.stages, "s", 2, Scope::ThisStage, c);
        }
        assert_eq!(m.stages[1].water, WaterCondition::None);
        let WaterCondition::Seepage { head_bcs, seepage_faces, .. } = &m.stages[2].water else {
            panic!("no seepage");
        };
        assert_eq!((head_bcs[0].head, seepage_faces.len()), (3.0, 1));
    }

    #[test]
    fn piezo_vertices_stay_in_order_and_later_stages_follow() {
        let mut m = model();
        let line = vec![[0.0, 6.0], [10.0, 5.0], [20.0, 4.0]];
        set_piezo_line(&mut m.stages, line, 0, Scope::Onward).unwrap();
        set_piezo_line(&mut m.stages, vec![[0.0, 2.0]], 2, Scope::ThisStage).unwrap();
        move_piezo_vertex(&mut m.stages, 0, 1, [25.0, 7.0]);
        m.stages.iter().for_each(|s| s.water.validate().unwrap());
        assert_eq!(m.stages[0].water, m.stages[1].water);
        assert_eq!(m.stages[1].water.head_at(20.0 - 1e-3), 7.0);
        assert_eq!(m.stages[2].water.head_at(10.0), 2.0);
    }

    #[test]
    fn chain_follows_a_curve_and_stops_at_corners_and_junctions() {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        d.add_circular_tunnel("void", 10.0, 5.0, 2.0, 24);
        let cut = vec![[15.0, 10.0], [15.0, 0.0]];
        d.add_line("cut", cut, tensolyth_cad::CadLineKind::Split);
        let segments = d.boundary_segments().unwrap();
        let on = |edge: &str| segments.iter().position(|s| s.span.edge == edge).unwrap();
        assert_eq!(chain(&segments, on("void")).len(), 24);
        assert_eq!(chain(&segments, on("soil_edge_1")).len(), 1);
    }
}
