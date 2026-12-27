//! TensoLyth — Native Rust Desktop Geotechnical FEA Workbench (`eframe` / `egui`).

mod assign;
mod branding;
mod cad_tools;
mod canvas_edit;
mod capacity_window;
mod conditions;
mod contour;
mod data_tips;
mod editors;
mod history;
mod law_editor;
mod network_window;
mod project_file;
mod result_layers;
mod results_tools;
mod snapshot;
mod srf_window;
mod stage_bar;
mod stage_canvas;
mod workflow;

use assign::{
    add_point_load, apply_to_boundary, apply_to_regions, chain, distance_to, move_piezo_vertex,
    region_menu, set_piezo_line, show_assign_panel, AssignState, BoundaryCommand, RegionCommand,
    Scope,
};
use cad_tools::{
    show_lining_designer_window, show_tunnel_designer_window, CadState, CadTool, WallSides,
};
use capacity_window::CapacityWindow;
use contour::{ContourSettings, Faces, Range};
use editors::{
    show_boundary_editor, show_material_editor, show_project_properties, show_stage_manager,
    show_structure_editor, EditorWindows,
};
use eframe::egui;
use egui_plot::{Line, Plot, PlotPoints};
use history::{share_results, Document, History};
use network_window::show_network_window;
use project_file::{Leave, ProjectFile};
use result_layers::{
    bolt_at, paint_bolts, paint_equipotentials, paint_flow, paint_interfaces, paint_section,
    paint_water_table, InterfaceDiagram,
};
use results_tools::{
    field_label, paint_bcs_and_loads, paint_beam_diagrams, paint_principal_arrows, paint_rulers,
    show_balance_audit_window, show_contact_window, show_interpret_window,
    show_mesh_quality_window, show_motion_window, show_query_window, show_structures_window,
    DiagramKind, QueryPick, ResultsWindows,
};
use srf_window::SrfState;
use stage_bar::{apply_stage_action, show_stage_tabs};
use stage_canvas::{
    in_window, is_active, mesh_region_at, paint_cad_labels, paint_cad_regions, paint_cad_supports,
    paint_mesh_ghosts, paint_mesh_labels, paint_mesh_supports, paint_picks, paint_piezo_handles,
    paint_piezo_line, paint_undeformed, paint_window, region_color, x_range, CadGeometry,
    MeshOutlines,
};
use std::collections::{BTreeMap, HashMap};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, TryRecvError};
use std::sync::Arc;
use tensolyth_cad::{
    append_tunnel_stages, export_dxf, import_dxf, nearest_node, populate_missing_structure_specs,
    transfer_model_with_notes, Drawing, ElementShape, MeshGrading, PlacedTunnel, SnapKind,
};
use tensolyth_core::{Analysis, ElemType, PlasticFlag, Stress4};
use tensolyth_fem::nonlinear::SolveProgress;
use tensolyth_fem::{
    run_consolidation, run_model_with_callbacks, strength_reduction_with_progress,
    ConsolidationInput, ConsolidationResult, DrainageBoundary, SolveResult, SrfProgress, SrfResult,
    StageResult,
};
use tensolyth_io::{
    export_beams_csv, export_bolts_csv, export_contour_dxf, export_html_report, export_nodes_csv,
    export_pvd, export_svg, export_vtu, load_model_json, load_project_bundle, save_project_bundle,
    Figure, ProjectBundle, TLPROJ_SCHEMA_VERSION,
};
use tensolyth_mesh::{mesh_quality, MeshQuality};
use tensolyth_model::{
    Fixity, InitialStress, LinerSpec, MaterialSpec, Mesh, Model, PointLoad, SolverSettings, Stage,
    WaterCondition,
};
use tensolyth_post::{
    bolt_profiles, discharge, excavation_outlines, flow_vectors, gravity_equilibrium_budget,
    interface_profiles, nodal_scalar_field, polyline_profile, pressure_head, spr_stress,
    spr_total_stress, BoltProfile, EquilibriumBudget, FlowVector, InterfaceProfile, LineProfile,
    ScalarField, StressSign, Surface,
};
use workflow::{show_workflow_bar, WorkflowStatus, WorkflowStep};

/// A field of one stage at the nodes, with its range over the active ground.
struct NodalField {
    values: Vec<f64>,
    range: Option<Range>,
}

type ProfileKey = (Vec<[f64; 2]>, Vec<usize>, ScalarField);

/// Frame-level post-processing cache eliminating 60 Hz redundant SPR least-squares,
/// mesh quality scans, and multi-stage equilibrium budget integrations.
#[derive(Default)]
struct PostCache {
    fields: HashMap<(usize, ScalarField), NodalField>,
    spr_by_stage: BTreeMap<usize, Vec<Stress4>>,
    total_spr_by_stage: BTreeMap<usize, Vec<Stress4>>,
    quality: Option<MeshQuality>,
    budgets: Option<Vec<tensolyth_core::Result<EquilibriumBudget>>>,
    flow: BTreeMap<usize, Vec<FlowVector>>,
    bolts: BTreeMap<usize, Vec<BoltProfile>>,
    interfaces: BTreeMap<usize, Vec<InterfaceProfile>>,
    /// Discharge through a line in a stage.
    discharge: Option<(usize, [[f64; 2]; 2], Option<f64>)>,
    /// Values along a line in some stages, with what they are of.
    profiles: Option<(ProfileKey, Vec<LineProfile>)>,
    outlines: Option<MeshOutlines>,
    faces: Option<Faces>,
    cad_geometry: Option<CadGeometry>,
    /// Whether the fields are of the critical SRF state.
    critical: bool,
}

impl PostCache {
    fn clear_results(&mut self) {
        self.fields.clear();
        self.spr_by_stage.clear();
        self.total_spr_by_stage.clear();
        self.budgets = None;
        self.flow.clear();
        self.bolts.clear();
        self.interfaces.clear();
        self.discharge = None;
        self.profiles = None;
    }

    fn clear_all(&mut self) {
        self.clear_results();
        self.quality = None;
        self.outlines = None;
        self.faces = None;
        self.cad_geometry = None;
    }

    fn field(
        &mut self,
        mesh: &Mesh,
        stages: &[StageResult],
        stage: usize,
        field: ScalarField,
    ) -> &NodalField {
        self.fields.entry((stage, field)).or_insert_with(|| {
            let st = &stages[stage];
            let values = if field.of_stress(&[0.0; 4]).is_some() {
                let stress = if field.is_total_stress() {
                    let stages = &mut self.total_spr_by_stage;
                    stages.entry(stage).or_insert_with(|| spr_total_stress(mesh, st))
                } else {
                    self.spr_by_stage.entry(stage).or_insert_with(|| spr_stress(mesh, st))
                };
                stress.iter().map(|s| field.of_stress(s).unwrap_or(f64::NAN)).collect()
            } else {
                nodal_scalar_field(mesh, st, field)
            };
            let blocks = mesh.continuum_blocks().map(|(_, b)| b);
            let range = blocks
                .filter(|b| b.region.is_some_and(|r| st.active_regions.contains(&r)))
                .flat_map(|b| b.conn.iter().map(|&n| values[n]))
                .filter(|v| v.is_finite())
                .fold(None, |r: Option<Range>, v| {
                    Some(r.map_or((v, v), |(lo, hi)| (lo.min(v), hi.max(v))))
                });
            NodalField { values, range }
        })
    }
}

impl PostCache {
    /// Values of a field along a line in each of the given stages.
    fn profiles(
        &mut self,
        mesh: &Mesh,
        stages: &[StageResult],
        shown: &[usize],
        field: ScalarField,
        line: &[[f64; 2]],
    ) -> &[LineProfile] {
        let key: ProfileKey = (line.to_vec(), shown.to_vec(), field);
        if self.profiles.as_ref().is_none_or(|(k, _)| *k != key) {
            let of_stage = |&i: &usize| {
                let nodal = &self.field(mesh, stages, i, field).values;
                polyline_profile(mesh, &stages[i], nodal, line, 200)
            };
            let profiles = shown.iter().map(of_stage).collect();
            self.profiles = Some((key, profiles));
        }
        self.profiles.as_ref().map_or(&[], |(_, p)| p)
    }
}

enum WorkerMsg {
    Progress(SolveProgress),
    Done(tensolyth_core::Result<SolveResult>),
    Srf(SrfProgress),
    SrfDone(tensolyth_core::Result<SrfResult>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum WorkspaceMode {
    Cad,
    MeshAndResults,
}

struct TensoLythApp {
    mode: WorkspaceMode,
    active_step: WorkflowStep,
    drawing: Drawing,
    cad: CadState,
    assign: AssignState,
    history: History,
    project: ProjectFile,
    splash: branding::SplashScreen,
    /// The drawing as of the last frame, for noticing edits.
    seen_drawing: Drawing,
    mesh_outdated: bool,
    /// Whether `drawing` describes the geometry of `model`, unlike after opening an example.
    mesh_from_drawing: bool,

    model: Option<Model>,
    result: Option<SolveResult>,
    srf_result: Option<SrfResult>,
    srf: SrfState,
    selected_stage: usize,
    selected_field: ScalarField,
    /// Range of the colour scale on the canvas.
    shown_range: Option<Range>,
    contour: ContourSettings,
    deform_scale: f32,
    show_mesh_edges: bool,
    show_plastic_pts: bool,

    view_center: [f64; 2],
    view_scale: f64,
    /// Where the canvas is on the screen.
    canvas: egui::Rect,
    need_fit: bool,

    solving: bool,
    cancel_flag: Arc<AtomicBool>,
    rx: Option<mpsc::Receiver<WorkerMsg>>,
    solve_log: Vec<String>,
    status_text: String,

    editors: EditorWindows,
    results_win: ResultsWindows,
    capacity: CapacityWindow,
    post_cache: PostCache,
    show_consolidation_win: bool,
    consol_input: ConsolidationInput,
    consol_res: Option<Result<ConsolidationResult, String>>,
}

impl Default for TensoLythApp {
    fn default() -> Self {
        let mut drawing = Drawing::new(1.5);
        drawing.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        let default_model = tensolyth_examples::surcharge_elastic().ok();
        // The default drawing is the outline of the default model.
        let history = History::new(&drawing, default_model.as_ref(), false, true);
        Self {
            mode: WorkspaceMode::MeshAndResults,
            active_step: WorkflowStep::Mesh,
            cad: CadState::default(),
            assign: AssignState::default(),
            history,
            project: ProjectFile::default(),
            splash: branding::SplashScreen::default(),
            seen_drawing: drawing.clone(),
            mesh_outdated: false,
            mesh_from_drawing: true,
            drawing,
            model: default_model,
            result: None,
            srf_result: None,
            srf: SrfState::default(),
            selected_stage: 0,
            selected_field: ScalarField::DispMag,
            shown_range: None,
            contour: ContourSettings::default(),
            deform_scale: 10.0,
            show_mesh_edges: true,
            show_plastic_pts: true,
            view_center: [10.0, 5.0],
            view_scale: 25.0,
            canvas: egui::Rect::ZERO,
            need_fit: true,
            solving: false,
            cancel_flag: Arc::new(AtomicBool::new(false)),
            rx: None,
            solve_log: vec![
                "TensoLyth ready. Use the 8-step workflow bar, CAD tools, or Examples menu.".into(),
            ],
            status_text: "Ready".into(),
            editors: EditorWindows::default(),
            results_win: ResultsWindows::default(),
            capacity: CapacityWindow::default(),
            post_cache: PostCache::default(),
            show_consolidation_win: false,
            consol_input: ConsolidationInput {
                thickness: 6.0,
                cv: 1e-6,
                delta_sigma: 100.0,
                drainage: DrainageBoundary::Double,
                mv: Some(2e-4),
                cc: None,
                e0: None,
                sigma0: None,
            },
            consol_res: None,
        }
    }
}

impl TensoLythApp {
    /// Mark mesh and results outdated if the drawing was edited in any way that affects them.
    fn notice_drawing_edits(&mut self) {
        if self.drawing == self.seen_drawing {
            return;
        }
        // The open model may have a geometry of its own, which the drawing does not touch.
        let concerns_mesh = self.mesh_from_drawing || self.model.is_none();
        if concerns_mesh && !self.drawing.same_geometry(&self.seen_drawing) {
            self.mesh_outdated = true;
            self.invalidate_results();
        }
        self.seen_drawing = self.drawing.clone();
    }

    /// Make the edits since the last step undoable.
    fn track_history(&mut self) {
        self.notice_drawing_edits();
        self.history.track(
            &self.drawing,
            self.model.as_ref(),
            self.mesh_outdated,
            self.mesh_from_drawing,
        );
    }

    /// Forget the undo steps, as after opening another model.
    fn restart_history(&mut self) {
        self.seen_drawing = self.drawing.clone();
        self.history = History::new(
            &self.drawing,
            self.model.as_ref(),
            self.mesh_outdated,
            self.mesh_from_drawing,
        );
        self.assign.stop();
        self.cad.draft_pts.clear();
        self.cad.drag = None;
        self.cad.selected = None;
    }

    fn undo(&mut self) {
        self.track_history();
        let document = self.history.undo();
        self.restore(document);
    }

    fn redo(&mut self) {
        self.track_history();
        let document = self.history.redo();
        self.restore(document);
    }

    fn restore(&mut self, document: Option<Document>) {
        let Some(document) = document else { return };
        // Edits that leave the results alone do so when they are taken back, too.
        let same_ground = self.mesh_outdated == document.mesh_outdated
            && self.mesh_from_drawing == document.mesh_from_drawing
            && (!self.mesh_from_drawing || self.drawing.same_geometry(&document.drawing));
        let keeps_results = match (&self.model, &document.model) {
            (Some(now), Some(then)) => same_ground && share_results(now, then),
            _ => false,
        };
        self.seen_drawing = document.drawing.clone();
        self.drawing = document.drawing;
        self.model = document.model;
        self.mesh_outdated = document.mesh_outdated;
        self.mesh_from_drawing = document.mesh_from_drawing;
        let stages = self.model.as_ref().map_or(0, |m| m.stages.len());
        self.selected_stage = self.selected_stage.min(stages.saturating_sub(1));
        self.cad.drag = None;
        self.cad.selected = None;
        if keeps_results {
            self.post_cache.cad_geometry = None;
            self.sync_stage_names();
        } else {
            self.post_cache.clear_all();
            self.invalidate_results();
        }
    }

    /// Prepare for assigning to regions or boundaries of what the canvas shows.
    fn ready_to_assign(&mut self) -> bool {
        if self.solving || self.model.is_none() {
            return false;
        }
        if self.mode != WorkspaceMode::Cad || (self.mesh_from_drawing && !self.mesh_outdated) {
            return true;
        }
        if !self.mesh_outdated {
            self.status_text = "This drawing is not the geometry of the open model. Assign in \
                                Mesh & Results, or mesh the drawing first."
                .into();
            return false;
        }
        self.remesh()
    }

    fn assign_to_regions(&mut self, regions: &[i32], command: &RegionCommand) {
        if regions.is_empty() || !self.ready_to_assign() {
            return;
        }
        if let Some(ref mut model) = self.model {
            apply_to_regions(model, regions, self.selected_stage, command);
            self.invalidate_results();
        }
    }

    fn assign_to_boundary(&mut self, command: BoundaryCommand) {
        if self.assign.picked.is_empty() || !self.ready_to_assign() {
            return;
        }
        self.track_history();
        let Some(ref mut model) = self.model else { return };
        let picked = std::mem::take(&mut self.assign.picked);
        if let BoundaryCommand::Restrain(ux, uy) = command {
            if let Err(e) = self.drawing.restrain(model, &picked, ux, uy) {
                self.status_text = e.to_string();
                return;
            }
        } else {
            let prefix = match command {
                BoundaryCommand::Load(..) => "load",
                BoundaryCommand::Slide => "support",
                BoundaryCommand::Bed(_) => "bed",
                _ => "seepage",
            };
            let name = self.drawing.add_boundary_group(prefix, picked);
            let scope = self.assign.scope;
            apply_to_boundary(&mut model.stages, &name, self.selected_stage, scope, command);
            self.drawing.prune_boundary_groups(model);
        }
        self.track_history();
        // The mesh needs the new sets.
        self.remesh();
    }

    /// Give the model the properties of newly drawn supports.
    fn take_new_specs(&mut self) {
        let Some(ref mut model) = self.model else { return };
        for spec in self.cad.new_bolt_specs.drain(..) {
            model.bolts.insert(spec.name.clone(), spec);
        }
        for spec in self.cad.new_liner_specs.drain(..) {
            model.liners.insert(spec.name.clone(), spec);
        }
    }

    /// Add a point load of the chosen force to the stages in scope, and a mesh node to carry it.
    fn place_point_load(&mut self, at: [f64; 2]) {
        if self.model.is_none() {
            self.status_text = "Generate a mesh before placing a point load.".into();
            return;
        }
        let Some(at) = self.drawing.ground_point(at) else {
            self.status_text = "A point load must act on the ground.".into();
            return;
        };
        if !self.ready_to_assign() {
            return;
        }
        self.track_history();
        let Some(ref mut model) = self.model else { return };
        let Some(node) = nearest_node(&model.mesh, at) else { return };
        let [fx, fy] = self.cad.point_force;
        let load = PointLoad { node, at: Some(at), fx, fy };
        add_point_load(&mut model.stages, &load, self.selected_stage, self.assign.scope);
        if !self.drawing.load_points.contains(&at) {
            self.drawing.load_points.push(at);
        }
        self.track_history();
        if self.remesh() {
            self.status_text = format!("Point load at ({:.2}, {:.2}).", at[0], at[1]);
        }
    }

    /// Show a tunnel just drawn and generate its stages if asked for.
    fn tunnel_placed(&mut self, tunnel: &PlacedTunnel) {
        self.mode = WorkspaceMode::Cad;
        self.need_fit = true;
        self.status_text = format!("Inserted tunnel '{}' into CAD.", tunnel.name);
        self.take_new_specs();
        if !self.cad.stages_tunnel() || !self.remesh() {
            return;
        }
        let Some(ref mut model) = self.model else { return };
        let first = model.stages.len();
        let released = self.cad.tunnel_released_percent / 100.0;
        self.status_text = match append_tunnel_stages(model, tunnel, released) {
            Ok(()) => {
                self.selected_stage = first;
                format!("Added {} stages for '{}'.", model.stages.len() - first, tunnel.name)
            }
            Err(e) => format!("No stages for '{}': {e}", tunnel.name),
        };
        self.invalidate_results();
    }

    fn import_dxf_from(&mut self, path: &std::path::Path) {
        let import = match import_dxf(path, 1.0) {
            Ok(import) => import,
            Err(e) => {
                self.status_text = format!("DXF import failed: {e}");
                return;
            }
        };
        self.drawing = import.drawing;
        self.cad.draft_pts.clear();
        self.cad.drag = None;
        self.cad.selected = None;
        self.mode = WorkspaceMode::Cad;
        self.need_fit = true;
        let mut notes = import.notes;
        if !import.water.is_empty() {
            let set = match self.model {
                Some(ref mut m) => set_piezo_line(&mut m.stages, import.water, 0, Scope::Onward)
                    .map_err(|e| e.to_string()),
                None => Err("there is no model for it yet".into()),
            };
            match set {
                Ok(()) => self.invalidate_results(),
                Err(e) => notes.push(format!("piezometric line left out: {e}")),
            }
        }
        self.status_text = format!("Imported DXF {}", path.display());
        if !notes.is_empty() {
            self.status_text += &format!(" ({} notes below)", notes.len());
        }
        self.solve_log.extend(notes.into_iter().map(|n| format!("DXF: {n}")));
    }

    /// Finish the polygon or line being drawn.
    fn finish_draft(&mut self) {
        if self.cad.tool != CadTool::DrawPiezoLine {
            self.cad.finish_draft(&mut self.drawing);
            return;
        }
        let points = std::mem::take(&mut self.cad.draft_pts);
        let Some(ref mut model) = self.model else {
            self.status_text = "Generate a mesh before drawing a piezometric line.".into();
            return;
        };
        let scope = self.assign.scope;
        match set_piezo_line(&mut model.stages, points, self.selected_stage, scope) {
            Ok(()) => self.invalidate_results(),
            Err(e) => self.status_text = e.to_string(),
        }
    }

    fn region_at(&self, p: [f64; 2]) -> Option<i32> {
        if self.mode == WorkspaceMode::Cad {
            self.post_cache.cad_geometry.as_ref()?.region_at(p)
        } else {
            mesh_region_at(&self.model.as_ref()?.mesh, p)
        }
    }

    /// Mouse input while an assignment tool is active: click to pick, drag for a window.
    fn assign_on_canvas(&mut self, rect: egui::Rect, response: &egui::Response) {
        let Some(pos) = response.interact_pointer_pos() else {
            return;
        };
        let at = self.screen_to_world(rect, pos);
        if response.drag_started_by(egui::PointerButton::Primary) {
            let start = response.ctx.input(|i| i.pointer.press_origin()).unwrap_or(pos);
            self.assign.window_from = Some(self.screen_to_world(rect, start));
        }
        let window = if response.drag_stopped() {
            self.assign.window_from.take().map(|from| [from, at])
        } else {
            None
        };
        let clicked = response.clicked_by(egui::PointerButton::Primary);
        if window.is_none() && !clicked {
            return;
        }

        if let Some(command) = self.assign.region_command() {
            let regions: Vec<i32> = match (window, &self.post_cache.cad_geometry) {
                (None, _) => self.region_at(at).into_iter().collect(),
                (Some(w), Some(g)) if self.mode == WorkspaceMode::Cad => g.regions_in(w),
                (Some(w), _) => match (&self.model, &self.post_cache.outlines) {
                    (Some(m), Some(o)) => o.regions_in(&m.mesh, w),
                    _ => Vec::new(),
                },
            };
            self.assign_to_regions(&regions, &command);
            return;
        }

        let Some(ref geometry) = self.post_cache.cad_geometry else {
            return;
        };
        let segments = &geometry.segments;
        let ends = || (0..segments.len()).flat_map(|i| [(i, 0), (i, 1)]);
        let tolerance = 8.0 / self.view_scale;
        if let Some(w) = window {
            if self.assign.corners {
                let mut seen = std::collections::BTreeSet::new();
                let inside = ends().filter(|&(i, e)| {
                    in_window(w, segments[i].ends[e]) && seen.insert(segments[i].junctions[e])
                });
                self.assign.add(inside.map(|(i, e)| segments[i].end_span(e)));
            } else {
                let inside = segments.iter().filter(|s| s.ends.iter().all(|&p| in_window(w, p)));
                self.assign.add(inside.map(|s| s.span.clone()));
            }
        } else if self.assign.corners {
            let off = |(i, e): (usize, usize)| {
                let p = segments[i].ends[e];
                (p[0] - at[0]).hypot(p[1] - at[1])
            };
            let nearest = ends().min_by(|&a, &b| off(a).total_cmp(&off(b)));
            if let Some((i, e)) = nearest.filter(|&n| off(n) <= tolerance) {
                self.assign.toggle(segments[i].end_span(e));
            }
        } else {
            let off = |i: usize| distance_to(&segments[i], at);
            let nearest = (0..segments.len()).min_by(|&a, &b| off(a).total_cmp(&off(b)));
            if let Some(i) = nearest.filter(|&i| off(i) <= tolerance) {
                if response.double_clicked() {
                    let along = chain(segments, i);
                    self.assign.add(along.into_iter().map(|k| segments[k].span.clone()));
                } else {
                    self.assign.toggle(segments[i].span.clone());
                }
            }
        }
    }

    fn invalidate_results(&mut self) {
        self.result = None;
        self.srf_result = None;
        self.srf.trials.clear();
        self.srf.show_critical = false;
        self.project.unsaved_results = false;
        self.results_win.queried_node = None;
        self.post_cache.clear_results();
    }

    /// Mesh the drawing and show the mesh.
    fn generate_mesh_from_cad(&mut self) {
        if self.remesh() {
            self.mode = WorkspaceMode::MeshAndResults;
            self.active_step = WorkflowStep::Mesh;
            self.need_fit = true;
        }
    }

    /// Mesh the drawing and carry the model over. Returns `false` if meshing failed.
    fn remesh(&mut self) -> bool {
        if self.solving {
            // The results on their way belong to the mesh that is there.
            self.status_text = "The mesh cannot change while the solver runs.".into();
            return false;
        }
        if let Some(ref model) = self.model {
            self.drawing.prune_load_points(model);
        }
        self.track_history();
        let previous = self.model.as_ref().map(|m| &m.mesh);
        match self.drawing.remesh(self.drawing.element.into(), previous) {
            Ok(mesh) => {
                let q = mesh_quality(&mesh);
                let mut lost = Vec::new();
                let mut new_model = if let Some(ref old) = self.model {
                    let (model, notes) = transfer_model_with_notes(old, mesh);
                    lost = notes;
                    model
                } else {
                    let mut materials = BTreeMap::new();
                    materials.insert(
                        "soil".into(),
                        MaterialSpec::mohr_coulomb("soil", 5e4, 0.3, 15.0, 28.0, 0.0, 19.0)
                            .with_rankine_apex(true),
                    );
                    let mut region_material = BTreeMap::new();
                    for r in mesh.regions() {
                        region_material.insert(r, "soil".into());
                    }
                    let mut fixities = Vec::new();
                    if mesh.node_sets.contains_key("bottom") {
                        fixities.push(Fixity::new("bottom", true, true));
                    }
                    if mesh.node_sets.contains_key("left") {
                        fixities.push(Fixity::new("left", true, false));
                    }
                    if mesh.node_sets.contains_key("right") {
                        fixities.push(Fixity::new("right", true, false));
                    }
                    let mut m = Model {
                        analysis: Analysis::PlaneStrain,
                        mesh,
                        materials,
                        region_material,
                        fixities,
                        displacements: Vec::new(),
                        stages: vec![Stage::new("stage_1")],
                        initial: InitialStress::gravity(),
                        settings: SolverSettings::default(),
                        liners: BTreeMap::new(),
                        bolts: BTreeMap::new(),
                        interfaces: BTreeMap::new(),
                    };
                    populate_missing_structure_specs(&mut m);
                    m
                };
                populate_missing_structure_specs(&mut new_model);
                self.status_text = format!(
                    "Meshed: {} nodes, {} elements (min angle {:.1} deg)",
                    q.num_nodes, q.num_continuum_elements, q.min_angle_deg
                );
                self.post_cache.clear_all();
                self.post_cache.quality = Some(q);
                self.history.meshed(&self.drawing, &new_model);
                self.model = Some(new_model);
                self.mesh_outdated = false;
                self.mesh_from_drawing = true;
                self.invalidate_results();
                self.solve_log.push(self.status_text.clone());
                if !lost.is_empty() {
                    self.status_text +=
                        &format!(" {} change(s) to check, see the log.", lost.len());
                    self.solve_log.extend(lost.into_iter().map(|n| format!("  Check: {n}")));
                }
                true
            }
            Err(e) => {
                self.status_text = format!("Mesh failed: {e}");
                self.solve_log.push(self.status_text.clone());
                false
            }
        }
    }

    /// Bring the mesh up to date with the drawing before solving. Returns `false` if that failed.
    fn mesh_is_ready(&mut self) -> bool {
        if self.model.is_some() && !self.mesh_from_drawing {
            // Solving must not replace the geometry of the open model.
            if !self.drawing.regions.is_empty() {
                self.solve_log.push(
                    "Solving the open model. The drawing is not its geometry; press Mesh to use \
                     the drawing instead."
                        .into(),
                );
            }
            return true;
        }
        if self.mesh_outdated && !self.drawing.regions.is_empty() {
            self.generate_mesh_from_cad();
            return !self.mesh_outdated;
        }
        true
    }

    fn start_solve(&mut self, ctx: &egui::Context) {
        if self.solving {
            return;
        }
        if !self.mesh_is_ready() {
            return;
        }
        let Some(model) = self.model.clone() else {
            return;
        };
        self.solving = true;
        // The model is the same, so a strength reduction result stays valid.
        self.result = None;
        self.srf.show_critical = false;
        self.post_cache.clear_results();
        self.cancel_flag = Arc::new(AtomicBool::new(false));
        let cancel = self.cancel_flag.clone();
        let (tx, rx) = mpsc::channel();
        self.rx = Some(rx);
        self.solve_log.push("--- Starting TensoLyth Solve ---".into());
        self.status_text = "Solving...".into();
        let ctx_done = ctx.clone();
        let ctx_prog = ctx.clone();

        std::thread::spawn(move || {
            let tx_p = tx.clone();
            let res = run_model_with_callbacks(&model, Some(&cancel), move |p| {
                let _ = tx_p.send(WorkerMsg::Progress(p));
                ctx_prog.request_repaint();
            });
            let _ = tx.send(WorkerMsg::Done(res));
            ctx_done.request_repaint();
        });
    }

    fn start_srf(&mut self, ctx: &egui::Context) {
        if self.solving {
            return;
        }
        if !self.mesh_is_ready() {
            return;
        }
        let Some(model) = self.model.clone() else {
            return;
        };
        self.solving = true;
        self.srf_result = None;
        self.srf.trials.clear();
        self.srf.show_critical = false;
        self.srf.open = true;
        let options = self.srf.options.clone();
        self.cancel_flag = Arc::new(AtomicBool::new(false));
        let cancel = self.cancel_flag.clone();
        let (tx, rx) = mpsc::channel();
        self.rx = Some(rx);
        self.solve_log.push("--- Starting TensoLyth SRF ---".into());
        self.status_text = "Running SRF...".into();
        let ctx_done = ctx.clone();

        std::thread::spawn(move || {
            let tx_p = tx.clone();
            let ctx_prog = ctx_done.clone();
            let res = strength_reduction_with_progress(&model, &options, Some(&cancel), move |p| {
                let _ = tx_p.send(WorkerMsg::Srf(p));
                ctx_prog.request_repaint();
            });
            let _ = tx.send(WorkerMsg::SrfDone(res));
            ctx_done.request_repaint();
        });
    }

    fn poll_worker(&mut self) {
        let mut finished = false;
        let mut srf_finished = false;
        if let Some(ref rx) = self.rx {
            loop {
                let msg = match rx.try_recv() {
                    Ok(msg) => msg,
                    Err(TryRecvError::Empty) => break,
                    Err(TryRecvError::Disconnected) => {
                        // Without a last message, the solver ended in a panic.
                        if !finished {
                            finished = true;
                            self.status_text =
                                "The solver stopped unexpectedly. Please check the model.".into();
                            self.solve_log.push(self.status_text.clone());
                        }
                        break;
                    }
                };
                match msg {
                    WorkerMsg::Progress(p) => {
                        self.status_text = format!(
                            "Stage {} '{}': lam={:.3} iter={} rel={:.2e}",
                            p.stage_index, p.stage_name, p.lam, p.iter, p.rel_force
                        );
                    }
                    WorkerMsg::Done(res) => {
                        finished = true;
                        match res {
                            Ok(r) => {
                                self.post_cache.clear_results();
                                self.selected_stage = r.stages.len().saturating_sub(1);
                                self.status_text = format!("Solved {} stage(s).", r.stages.len());
                                self.solve_log.push(self.status_text.clone());
                                self.result = Some(r);
                                self.project.unsaved_results = true;
                                self.mode = WorkspaceMode::MeshAndResults;
                                self.active_step = WorkflowStep::Results;
                            }
                            Err(e) => {
                                self.status_text = format!("Solve error: {e}");
                                self.solve_log.push(self.status_text.clone());
                            }
                        }
                    }
                    WorkerMsg::Srf(SrfProgress::Step { number, factor, solve: p }) => {
                        self.status_text = format!(
                            "SRF trial {number}, F = {factor:.3}: stage {} '{}', lam={:.3} iter={}",
                            p.stage_index, p.stage_name, p.lam, p.iter
                        );
                    }
                    WorkerMsg::Srf(SrfProgress::Trial(t)) => {
                        let outcome = if t.converged {
                            format!("stable, max |u| = {:.3e} m", t.max_disp)
                        } else {
                            "no equilibrium".into()
                        };
                        self.solve_log.push(format!("SRF F = {:.4}: {outcome}", t.factor));
                        self.srf.trials.push(t);
                    }
                    WorkerMsg::SrfDone(res) => {
                        finished = true;
                        match res {
                            Ok(srf) => {
                                self.status_text = format!(
                                    "SRF = {:.4} (bracket [{:.4}, {:.4}])",
                                    srf.factor, srf.bracket.0, srf.bracket.1
                                );
                                self.solve_log.push(self.status_text.clone());
                                self.srf_result = Some(srf);
                                self.mode = WorkspaceMode::MeshAndResults;
                                self.active_step = WorkflowStep::Results;
                                srf_finished = true;
                                self.project.unsaved_results = true;
                            }
                            Err(e) => {
                                self.status_text = format!("SRF error: {e}");
                                self.solve_log.push(self.status_text.clone());
                            }
                        }
                    }
                }
            }
        }
        if finished {
            self.solving = false;
            self.rx = None;
        }
        if srf_finished {
            self.show_critical();
        }
    }

    fn show_critical(&mut self) {
        let has_state = self.srf_result.as_ref().is_some_and(|s| s.critical.is_some());
        if let (true, Some(m)) = (has_state, &self.model) {
            self.srf.show_critical = true;
            // The state belongs to the last stage, so its supports and loads are shown with it.
            self.selected_stage = m.stages.len().saturating_sub(1);
        }
    }

    /// The results on display and the stage among them: the critical SRF state or a solved stage.
    fn shown_results(&self) -> (Option<&SolveResult>, usize) {
        let last = self.model.as_ref().is_some_and(|m| self.selected_stage + 1 == m.stages.len());
        let critical = self.srf_result.as_ref().and_then(|s| s.critical.as_ref());
        match critical {
            Some(c) if self.srf.show_critical && last => (Some(c), 0),
            _ => (self.result.as_ref(), self.selected_stage),
        }
    }

    /// Take over a section from the lining designer.
    fn add_liner(&mut self, spec: LinerSpec) {
        let Some(ref mut m) = self.model else {
            self.status_text = "Generate a mesh before adding a liner to the model.".into();
            return;
        };
        let name = spec.name.clone();
        self.status_text = match m.liners.insert(name.clone(), spec) {
            Some(_) => format!("Replaced the section of liner '{name}'. Undo brings it back."),
            None => format!("Added liner '{name}' to the model."),
        };
        self.invalidate_results();
    }

    /// Drop cached fields when switching between the critical state and the solved stages.
    fn sync_result_cache(&mut self) {
        // The critical state stands for the last stage. Whoever leaves that one is done with it.
        let last = self.model.as_ref().is_some_and(|m| self.selected_stage + 1 == m.stages.len());
        self.srf.show_critical &= last;
        let critical = self.srf_result.as_ref().and_then(|s| s.critical.as_ref());
        let shown = self.shown_results().0;
        let shows_critical = shown.zip(critical).is_some_and(|(a, b)| std::ptr::eq(a, b));
        if self.post_cache.critical != shows_critical {
            self.post_cache.clear_results();
            self.post_cache.critical = shows_critical;
        }
    }

    fn show_stage_tabs(&mut self, ui: &mut egui::Ui) {
        let Some(ref model) = self.model else {
            ui.weak("Stages: generate a mesh first.");
            return;
        };
        self.selected_stage = self.selected_stage.min(model.stages.len().saturating_sub(1));
        let critical = self.srf_result.as_ref().filter(|s| s.critical.is_some());
        let critical = critical.map(|s| s.factor);
        let shown = self.srf.show_critical && self.selected_stage + 1 == model.stages.len();
        let mut open_critical = false;
        let action = ui
            .horizontal_wrapped(|ui| {
                let selected = if shown { usize::MAX } else { self.selected_stage };
                let action = show_stage_tabs(ui, &model.stages, selected, !self.solving);
                if let Some(factor) = critical {
                    let text = format!("Critical SRF State ({factor:.3})");
                    let tab = ui.selectable_label(shown, text);
                    open_critical =
                        tab.on_hover_text("Last stage on the verge of failure").clicked();
                }
                action
            })
            .inner;
        if open_critical {
            self.show_critical();
            return;
        }
        let Some(action) = action else { return };
        self.srf.show_critical = false;
        let Some(ref mut model) = self.model else { return };
        if apply_stage_action(&mut model.stages, &mut self.selected_stage, action) {
            self.invalidate_results();
        }
        self.sync_stage_names();
    }

    fn save_cad(&mut self, path: &Path) {
        let text = serde_json::to_string_pretty(&self.drawing).map_err(|e| e.to_string());
        let saved = text.and_then(|t| std::fs::write(path, t).map_err(|e| e.to_string()));
        self.status_text = match saved {
            Ok(()) => format!("Saved CAD {}", path.display()),
            Err(e) => format!("CAD was not saved: {e}"),
        };
    }

    fn load_cad(&mut self, path: &Path) {
        let text = std::fs::read_to_string(path).map_err(|e| e.to_string());
        match text.and_then(|t| serde_json::from_str(&t).map_err(|e| e.to_string())) {
            Ok(drawing) => {
                self.drawing = drawing;
                self.cad.draft_pts.clear();
                self.cad.selected = None;
                self.need_fit = true;
                self.status_text = format!("Loaded CAD {}", path.display());
            }
            Err(e) => self.status_text = format!("CAD was not loaded: {e}"),
        }
    }

    /// Give solved stages the names that the model has now. Renaming keeps results.
    fn sync_stage_names(&mut self) {
        let (Some(model), Some(result)) = (&self.model, &mut self.result) else { return };
        if model.stages.len() == result.stages.len() {
            for (from, to) in model.stages.iter().zip(&mut result.stages) {
                if from.name != to.name {
                    to.name.clone_from(&from.name);
                }
            }
        }
    }

    /// Rebuild the cached region geometry the canvas is about to draw, if it changed.
    fn refresh_canvas_cache(&mut self) {
        let mesh = self.model.as_ref().map(|m| &m.mesh);
        if self.post_cache.outlines.is_none() {
            self.post_cache.outlines = mesh.map(MeshOutlines::new);
        }
        let cached = self.post_cache.cad_geometry.as_ref();
        let current = cached.is_some_and(|g| g.drawing == self.drawing);
        if self.mode == WorkspaceMode::Cad && !current {
            let geometry = CadGeometry::new(&self.drawing, mesh);
            self.assign.keep_existing(&geometry.segments);
            self.post_cache.cad_geometry = Some(geometry);
        }
    }

    fn workflow_status(&self) -> WorkflowStatus {
        WorkflowStatus {
            has_geometry: !self.drawing.regions.is_empty() || self.model.is_some(),
            has_supports: !self.drawing.lines.is_empty()
                || !self.drawing.bolts.is_empty()
                || self.model.as_ref().is_some_and(|m| {
                    !m.liners.is_empty() || !m.bolts.is_empty() || !m.interfaces.is_empty()
                }),
            has_fixity_or_load: self.model.as_ref().is_some_and(|m| !m.fixities.is_empty()),
            has_fresh_mesh: self.model.is_some() && !self.mesh_outdated,
            has_materials: self.model.as_ref().is_some_and(|m| !m.materials.is_empty()),
            has_stages: self.model.as_ref().is_some_and(|m| !m.stages.is_empty()),
            has_solved: self.result.is_some() && !self.mesh_outdated,
        }
    }

    fn fit_bounds(&mut self, rect: egui::Rect) {
        let (mut xmin, mut xmax, mut ymin, mut ymax) =
            (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
        if self.mode == WorkspaceMode::Cad {
            for r in &self.drawing.regions {
                for p in &r.vertices {
                    xmin = xmin.min(p[0]);
                    xmax = xmax.max(p[0]);
                    ymin = ymin.min(p[1]);
                    ymax = ymax.max(p[1]);
                }
            }
        } else if let Some(ref m) = self.model {
            for c in &m.mesh.coords {
                xmin = xmin.min(c[0]);
                xmax = xmax.max(c[0]);
                ymin = ymin.min(c[1]);
                ymax = ymax.max(c[1]);
            }
        }
        if xmin.is_finite() && xmax > xmin && ymax > ymin {
            self.view_center = [0.5 * (xmin + xmax), 0.5 * (ymin + ymax)];
            let sx = (rect.width() as f64 * 0.85) / (xmax - xmin);
            let sy = (rect.height() as f64 * 0.85) / (ymax - ymin);
            self.view_scale = sx.min(sy).max(1e-3);
        }
        self.need_fit = false;
    }

    fn world_to_screen(&self, rect: egui::Rect, p: [f64; 2]) -> egui::Pos2 {
        let cx = rect.center().x as f64;
        let cy = rect.center().y as f64;
        let sx = cx + (p[0] - self.view_center[0]) * self.view_scale;
        let sy = cy - (p[1] - self.view_center[1]) * self.view_scale;
        egui::pos2(sx as f32, sy as f32)
    }

    fn screen_to_world(&self, rect: egui::Rect, pos: egui::Pos2) -> [f64; 2] {
        let cx = rect.center().x as f64;
        let cy = rect.center().y as f64;
        let wx = self.view_center[0] + (pos.x as f64 - cx) / self.view_scale;
        let wy = self.view_center[1] - (pos.y as f64 - cy) / self.view_scale;
        [wx, wy]
    }
}

impl eframe::App for TensoLythApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.show(ctx);
    }
}

/// Files with results.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Export {
    Vtu,
    Pvd,
    Nodes,
    Beams,
    Bolts,
    Png,
    Svg,
    Dxf,
    Html,
}

impl Export {
    const ALL: [Self; 9] = [
        Self::Vtu,
        Self::Pvd,
        Self::Nodes,
        Self::Beams,
        Self::Bolts,
        Self::Png,
        Self::Svg,
        Self::Dxf,
        Self::Html,
    ];

    fn label(self) -> &'static str {
        match self {
            Self::Vtu => "Export VTU (ParaView)...",
            Self::Pvd => "Export All Stages (ParaView PVD)...",
            Self::Nodes => "Export Nodes CSV...",
            Self::Beams => "Export Beams CSV...",
            Self::Bolts => "Export Bolts CSV...",
            Self::Png => "Export Picture (PNG)...",
            Self::Svg => "Export Contour Drawing (SVG)...",
            Self::Dxf => "Export Contour Lines (DXF)...",
            Self::Html => "Export HTML Report...",
        }
    }

    /// Name and extension of the file type.
    fn file(self) -> (&'static str, &'static str) {
        match self {
            Self::Vtu => ("VTU", "vtu"),
            Self::Pvd => ("ParaView collection", "pvd"),
            Self::Nodes | Self::Beams | Self::Bolts => ("CSV", "csv"),
            Self::Png => ("PNG", "png"),
            Self::Svg => ("SVG", "svg"),
            Self::Dxf => ("DXF", "dxf"),
            Self::Html => ("HTML", "html"),
        }
    }
}

const QUERY: egui::Color32 = egui::Color32::from_rgb(255, 80, 220);

/// Pixels of an exported picture for each point of the canvas.
const PICTURE_SCALE: f32 = 3.0;
/// Height of the title block below an exported picture, in points.
const TITLE_BLOCK: f32 = 46.0;

impl TensoLythApp {
    /// Write results to a file and tell how it went.
    fn export(&mut self, kind: Export, path: &std::path::Path) {
        self.status_text = match self.write_export(kind, path) {
            Ok(()) => format!("Exported {}", path.display()),
            Err(e) => format!("Export failed: {e}"),
        };
        self.solve_log.push(self.status_text.clone());
    }

    fn write_export(&mut self, kind: Export, path: &std::path::Path) -> tensolyth_core::Result<()> {
        if kind == Export::Png {
            return self.picture(PICTURE_SCALE).save_png(path);
        }
        let missing =
            || tensolyth_core::TensoLythError::Model("there are no results to export".into());
        let figure = self.figure();
        let model = self.model.as_ref().ok_or_else(missing)?;
        let (shown, stage) = self.shown_results();
        let result = shown.ok_or_else(missing)?;
        let st = result.stages.get(stage).ok_or_else(missing)?;
        match kind {
            Export::Vtu => export_vtu(path, &model.mesh, st),
            Export::Pvd => export_pvd(path, &model.mesh, result).map(|_| ()),
            Export::Nodes => export_nodes_csv(path, &model.mesh, st),
            Export::Beams => export_beams_csv(path, st),
            Export::Bolts => export_bolts_csv(path, model, st),
            Export::Svg => export_svg(path, model, st, &figure),
            Export::Dxf => export_contour_dxf(path, model, st, &figure),
            Export::Html => {
                // The report is about the stages as they were solved, if they were.
                let result = self.result.as_ref().unwrap_or(result);
                export_html_report(path, model, result, self.srf_result.as_ref())
            }
            Export::Png => Ok(()),
        }
    }

    /// The contour on the canvas as a drawing.
    fn figure(&self) -> Figure {
        let (field, sign) = (self.selected_field, self.results_win.stress_sign);
        let palette = match field {
            ScalarField::Pore | ScalarField::ExcessPore | ScalarField::Head => {
                self.contour.water_palette
            }
            _ => self.contour.palette,
        };
        let smooth = self.contour.fill == contour::Fill::Smooth && !self.contour.lines;
        Figure {
            sign,
            palette,
            levels: if smooth { 20 } else { self.contour.levels },
            range: self.shown_range,
            ..Figure::new(self.project_name(), field)
        }
    }

    /// The canvas as it is, with a title block, drawn with `scale` pixels to a point.
    fn picture(&mut self, scale: f32) -> snapshot::Picture {
        let canvas = self.canvas;
        let size = canvas.size() + egui::vec2(0.0, TITLE_BLOCK);
        self.contour.drop_texture();
        let picture = snapshot::render(size, scale, |ctx| {
            egui::TopBottomPanel::bottom("title_block")
                .exact_height(TITLE_BLOCK)
                .frame(egui::Frame::NONE)
                .show(ctx, |ui| self.paint_title_block(ui));
            egui::CentralPanel::default()
                .frame(egui::Frame::NONE)
                .show(ctx, |ui| self.show_canvas(ctx, ui));
        });
        self.contour.drop_texture();
        self.canvas = canvas;
        picture
    }

    fn paint_title_block(&self, ui: &mut egui::Ui) {
        let rect = ui.max_rect();
        let painter = ui.painter();
        painter.rect_filled(rect, 0.0, egui::Color32::WHITE);
        let ink = egui::Color32::from_rgb(15, 23, 42);
        let text = |at: egui::Pos2, align, text: String, size: f32| {
            painter.text(at, align, text, egui::FontId::proportional(size), ink);
        };
        let (shown, stage) = self.shown_results();
        let name = shown.and_then(|r| r.stages.get(stage)).map_or("", |s| s.name.as_str());
        let left = rect.left_center() + egui::vec2(12.0, 0.0);
        text(left, egui::Align2::LEFT_BOTTOM, self.project_name(), 15.0);
        let label = field_label(self.selected_field, self.results_win.stress_sign);
        let mut below = format!("{name} | {label}");
        if self.deform_scale > 0.0 {
            below += &format!(" | displacements x{:.0}", self.deform_scale);
        }
        text(left + egui::vec2(0.0, 3.0), egui::Align2::LEFT_TOP, below, 11.0);

        let length = tensolyth_io::round_length(160.0 / self.view_scale);
        let end = rect.right_center() + egui::vec2(-14.0, 8.0);
        let start = end - egui::vec2((length * self.view_scale) as f32, 0.0);
        let stroke = egui::Stroke::new(1.5_f32, ink);
        painter.line_segment([start, end], stroke);
        for p in [start, end] {
            painter.line_segment([p, p - egui::vec2(0.0, 6.0)], stroke);
        }
        let middle = start.lerp(end, 0.5) - egui::vec2(0.0, 4.0);
        text(middle, egui::Align2::CENTER_BOTTOM, format!("{length} m"), 11.0);
    }

    /// The canvas in the middle: the drawing or the results.
    fn show_canvas(&mut self, ctx: &egui::Context, ui: &mut egui::Ui) {
        let (rect, response) =
            ui.allocate_exact_size(ui.available_size(), egui::Sense::click_and_drag());
        self.canvas = rect;
        if self.need_fit {
            self.fit_bounds(rect);
        }

        let assigning = self.assign.tool.is_some() && !self.solving;
        let drafting = !self.cad.draft_pts.is_empty();
        if assigning {
            self.assign_on_canvas(rect, &response);
        }
        self.edit_on_canvas(rect, &response);
        if response.secondary_clicked() {
            let at = response.interact_pointer_pos();
            let at = at.filter(|_| !drafting && !self.solving);
            let region = at.and_then(|p| self.region_at(self.screen_to_world(rect, p)));
            self.assign.menu_region = region;
        }
        if let Some(region) = self.assign.menu_region {
            let mut command = None;
            if let Some(ref model) = self.model {
                response.context_menu(|ui| {
                    command = region_menu(ui, model, region, self.selected_stage);
                });
            }
            if let Some(command) = command {
                self.assign_to_regions(&[region], &command);
            }
        }

        // Middle-button or Shift+Drag or Select-mode background drag pans the camera.
        let pan_drag = response.dragged_by(egui::PointerButton::Middle)
            || (response.dragged_by(egui::PointerButton::Primary)
                && !assigning
                && (self.mode == WorkspaceMode::MeshAndResults
                    || (self.cad.tool == CadTool::SelectDrag && self.cad.drag.is_none())));
        if pan_drag {
            let delta = response.drag_delta();
            self.view_center[0] -= (delta.x as f64) / self.view_scale;
            self.view_center[1] += (delta.y as f64) / self.view_scale;
        }
        let scroll = ui.input(|i| i.smooth_scroll_delta.y);
        if scroll.abs() > 0.0 && response.hovered() {
            let anchor_pos = response.hover_pos().unwrap_or_else(|| rect.center());
            let w_before = self.screen_to_world(rect, anchor_pos);
            let factor = (1.0 + scroll as f64 * 0.002).clamp(0.5, 2.0);
            self.view_scale = (self.view_scale * factor).clamp(1e-3, 1e6);
            let w_after = self.screen_to_world(rect, anchor_pos);
            self.view_center[0] += w_before[0] - w_after[0];
            self.view_center[1] += w_before[1] - w_after[1];
        }

        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, 0.0, egui::Color32::from_rgb(18, 22, 28));

        // Background grid in CAD mode.
        if self.mode == WorkspaceMode::Cad && self.cad.grid && self.cad.grid_step > 0.0 {
            let w_min = self.screen_to_world(rect, rect.left_bottom());
            let w_max = self.screen_to_world(rect, rect.right_top());
            let step = self.cad.grid_step;
            let gx0 = (w_min[0] / step).floor() as i64;
            let gx1 = (w_max[0] / step).ceil() as i64;
            let gy0 = (w_min[1] / step).floor() as i64;
            let gy1 = (w_max[1] / step).ceil() as i64;
            if (gx1 - gx0) < 120 && (gy1 - gy0) < 120 {
                let gcol = egui::Color32::from_rgba_unmultiplied(60, 72, 90, 80);
                for gx in gx0..=gx1 {
                    let x = gx as f64 * step;
                    painter.line_segment(
                        [
                            self.world_to_screen(rect, [x, w_min[1]]),
                            self.world_to_screen(rect, [x, w_max[1]]),
                        ],
                        egui::Stroke::new(0.5_f32, gcol),
                    );
                }
                for gy in gy0..=gy1 {
                    let y = gy as f64 * step;
                    painter.line_segment(
                        [
                            self.world_to_screen(rect, [w_min[0], y]),
                            self.world_to_screen(rect, [w_max[0], y]),
                        ],
                        egui::Stroke::new(0.5_f32, gcol),
                    );
                }
            }
        }

        if self.mode == WorkspaceMode::Cad {
            // Interactive CAD mouse actions.
            let pointer = response.interact_pointer_pos();
            let drafts = self.cad.tool != CadTool::SelectDrag && !assigning && !self.solving;
            if let Some(pos) = pointer.filter(|_| drafts) {
                let raw = self.screen_to_world(rect, pos);
                if response.clicked_by(egui::PointerButton::Primary) {
                    let to = self.cad.snap(raw, &self.drawing, self.view_scale).at;
                    self.cad.push_point(to, &mut self.drawing);
                } else if response.clicked_by(egui::PointerButton::Secondary) && drafting {
                    self.finish_draft();
                }
            }

            // Render CAD regions, lines, bolts, refinement zones, and live draft preview, as
            // they are in the selected stage.
            let model = self.model.as_ref();
            let stage = model.and_then(|m| m.stages.get(self.selected_stage));
            let to_screen = |p: [f64; 2]| self.world_to_screen(rect, p);
            let geometry = self.post_cache.cad_geometry.as_ref();
            if let Some(g) = geometry {
                paint_cad_regions(&painter, &g.drawing, &g.faces, model, stage, to_screen);
            }
            for r in &self.drawing.regions {
                if !r.visible || r.vertices.len() < 3 {
                    continue;
                }
                let pts: Vec<egui::Pos2> =
                    r.vertices.iter().map(|&p| self.world_to_screen(rect, p)).collect();
                let stroke_col =
                    if r.hole { egui::Color32::LIGHT_RED } else { egui::Color32::LIGHT_BLUE };
                painter.add(egui::Shape::closed_line(
                    pts.clone(),
                    egui::Stroke::new(2.0_f32, stroke_col),
                ));
                for pt in pts {
                    painter.circle_filled(pt, 3.0_f32, egui::Color32::WHITE);
                }
            }
            let geometry = self.post_cache.cad_geometry.as_ref();
            paint_cad_supports(&painter, &self.drawing, geometry, model, stage, to_screen);
            // Restraints and loads belong to mesh nodes, so they are only known while the mesh
            // matches the drawing.
            let show_bcs =
                self.results_win.show_bc_overlays && self.mesh_from_drawing && !self.mesh_outdated;
            if let (Some(model), Some(outlines), true) =
                (model, &self.post_cache.outlines, show_bcs)
            {
                paint_bcs_and_loads(
                    &painter,
                    model,
                    outlines,
                    self.selected_stage,
                    None,
                    0.0,
                    to_screen,
                );
            }
            let extent = x_range(self.drawing.regions.iter().flat_map(|r| &r.vertices));
            if let (Some(stage), Some(extent)) = (stage, extent) {
                paint_piezo_line(&painter, &stage.water, extent, to_screen);
            }
            if let (Some(stage), CadTool::SelectDrag, false) = (stage, self.cad.tool, assigning) {
                paint_piezo_handles(&painter, &stage.water, to_screen);
            }
            if let Some(g) = geometry {
                paint_cad_labels(&painter, &g.drawing, &g.faces, model, stage, to_screen);
                paint_picks(&painter, &g.segments, &self.assign.picked, to_screen);
            }
            for z in &self.drawing.refinement_zones {
                let c = self.world_to_screen(rect, z.center);
                let r_px = (z.radius * self.view_scale) as f32;
                painter.circle_stroke(
                    c,
                    r_px,
                    egui::Stroke::new(1.2_f32, egui::Color32::from_rgb(200, 130, 255)),
                );
            }
            if !self.cad.draft_pts.is_empty() {
                let mut pts: Vec<egui::Pos2> =
                    self.cad.draft_pts.iter().map(|&p| self.world_to_screen(rect, p)).collect();
                if let Some(hp) = response.hover_pos() {
                    let raw = self.screen_to_world(rect, hp);
                    let s = self.cad.snap(raw, &self.drawing, self.view_scale);
                    pts.push(self.world_to_screen(rect, s.at));
                }
                painter.add(egui::Shape::line(
                    pts,
                    egui::Stroke::new(1.8_f32, egui::Color32::from_rgb(255, 190, 80)),
                ));
            }
            self.paint_editing(&painter, rect, response.hover_pos());
        } else if let Some(ref model) = self.model {
            // A click that ends a tool does not select a bolt as well.
            let mouse_taken = assigning
                || self.srf.picking_area
                || self.results_win.query_pick != QueryPick::Off
                || self.results_win.layers.picking_section;
            // Interactive Query Line picking on the Results canvas.
            if assigning {
                // The assignment tool has the mouse.
            } else if self.srf.picking_area {
                if response.clicked_by(egui::PointerButton::Primary) {
                    if let Some(pos) = response.interact_pointer_pos() {
                        let at = self.screen_to_world(rect, pos);
                        self.srf.pick_area_corner(at);
                    }
                }
            } else if self.results_win.query_pick != QueryPick::Off {
                let at = response.interact_pointer_pos();
                let clicked = response.clicked_by(egui::PointerButton::Primary);
                if response.double_clicked() && !self.results_win.query_draft.is_empty() {
                    // The first of the two clicks has set the last corner.
                    self.results_win.finish_query();
                } else if let Some(at) = at.filter(|_| clicked) {
                    let at = self.screen_to_world(rect, at);
                    if self.results_win.query_pick == QueryPick::Line {
                        self.results_win.query_draft.push(at);
                    } else {
                        let regions = model.mesh.regions();
                        let stage = model.stages.get(self.selected_stage);
                        let active = regions.into_iter().filter(|&r| is_active(stage, r)).collect();
                        let outlines = excavation_outlines(&model.mesh, &active);
                        self.results_win.pick_outline(outlines, at);
                    }
                }
            } else if self.results_win.layers.picking_section {
                let at = response.interact_pointer_pos();
                if let Some(at) = at.filter(|_| response.clicked_by(egui::PointerButton::Primary)) {
                    let at = self.screen_to_world(rect, at);
                    self.results_win.layers.pick_section(at);
                }
            } else if response.double_clicked() {
                if let Some(pos) = response.interact_pointer_pos() {
                    let w = self.screen_to_world(rect, pos);
                    if let Some((nid, _)) =
                        model.mesh.coords.iter().enumerate().min_by(|(_, a), (_, b)| {
                            (a[0] - w[0])
                                .hypot(a[1] - w[1])
                                .total_cmp(&(b[0] - w[0]).hypot(b[1] - w[1]))
                        })
                    {
                        self.results_win.queried_node = Some(nid);
                        self.results_win.show_interpret = true;
                    }
                }
            }

            let mut picked_bolt = None;
            // As in `shown_results`, which would borrow all of `self`.
            let critical = self.srf_result.as_ref().and_then(|s| s.critical.as_ref());
            let (shown, shown_stage) = if self.post_cache.critical {
                (critical, 0)
            } else {
                (self.result.as_ref(), self.selected_stage)
            };
            let stage_opt = shown.and_then(|r| r.stages.get(shown_stage));

            let contour = shown.filter(|_| stage_opt.is_some()).and_then(|r| {
                self.contour.prepare(
                    ui.ctx(),
                    &mut self.post_cache,
                    &model.mesh,
                    &r.stages,
                    shown_stage,
                    (self.selected_field, self.results_win.stress_sign),
                )
            });

            let stage_cfg = model.stages.get(self.selected_stage);
            let active = Surface::active(&model.mesh, |reg| match stage_opt {
                Some(st) => st.active_regions.contains(&reg),
                None => is_active(stage_cfg, reg),
            });
            if self.post_cache.faces.as_ref().is_none_or(|f| f.regions != active) {
                self.post_cache.faces = Some(Faces::new(&model.mesh, active));
            }

            if let Some(st) = stage_opt.filter(|st| st.head.is_some()) {
                // The critical state belongs to the selected stage of the model too.
                let (cache, stage) = (&mut self.post_cache, self.selected_stage);
                if self.results_win.layers.vectors {
                    cache.flow.entry(stage).or_insert_with(|| flow_vectors(model, stage, st));
                }
                if let Some(line) = self.results_win.layers.section {
                    if cache.discharge.is_none_or(|(s, l, _)| (s, l) != (stage, line)) {
                        cache.discharge = Some((stage, line, discharge(model, stage, st, line)));
                    }
                }
            }

            if let Some(st) = stage_opt {
                let (cache, stage) = (&mut self.post_cache, self.selected_stage);
                cache.bolts.entry(stage).or_insert_with(|| bolt_profiles(model, st));
                if self.results_win.layers.interfaces != InterfaceDiagram::Off {
                    let profiles = || interface_profiles(&model.mesh, st);
                    cache.interfaces.entry(stage).or_insert_with(profiles);
                }
            }

            let node_pos = |nid: usize| -> egui::Pos2 {
                let mut p = model.mesh.coords[nid];
                if let Some(st) = stage_opt {
                    let u = st.u[nid];
                    if u[0].is_finite() && u[1].is_finite() {
                        p[0] += u[0] * (self.deform_scale as f64);
                        p[1] += u[1] * (self.deform_scale as f64);
                    }
                }
                self.world_to_screen(rect, p)
            };

            let nodes: Vec<egui::Pos2> = (0..model.mesh.nn()).map(node_pos).collect();
            if let Some(faces) = &self.post_cache.faces {
                let color = |reg| region_color(model, stage_cfg, reg);
                faces.paint(&painter, &nodes, contour.as_ref(), color, self.show_mesh_edges);
            }

            let ground = self.post_cache.outlines.as_ref();
            if let (Some(st), Some(outlines), true) = (stage_opt, ground, self.deform_scale > 0.0) {
                let to_screen = |p: [f64; 2]| self.world_to_screen(rect, p);
                paint_undeformed(&painter, outlines, &st.active_regions, to_screen);
            }

            // Without results, show how the stage is set up.
            let setup = match stage_opt {
                Some(_) => None,
                None => self.post_cache.outlines.as_ref(),
            };
            let to_screen = |p: [f64; 2]| self.world_to_screen(rect, p);
            if let Some(outlines) = setup {
                paint_mesh_ghosts(&painter, &model.mesh, outlines, stage_cfg, to_screen);
            }
            paint_mesh_supports(&painter, &model.mesh, stage_cfg, node_pos);
            if let (Some(stage), Some(extent)) = (stage_cfg, x_range(&model.mesh.coords)) {
                paint_piezo_line(&painter, &stage.water, extent, to_screen);
            }
            if let Some(outlines) = setup {
                paint_mesh_labels(&painter, model, outlines, stage_cfg, to_screen);
            }

            let water = self.post_cache.faces.as_ref().zip(stage_opt);
            if let Some((faces, st)) = water.filter(|(_, st)| st.head.is_some()) {
                let layers = &self.results_win.layers;
                if let Some(head) = st.head.as_ref().filter(|_| layers.equipotentials) {
                    paint_equipotentials(&painter, faces, head, &nodes, layers.levels);
                }
                if let Some(vectors) = self.post_cache.flow.get(&self.selected_stage) {
                    if layers.vectors {
                        paint_flow(&painter, rect, vectors, node_pos);
                    }
                }
                if let Some(water) = pressure_head(model, st).filter(|_| layers.water_table) {
                    paint_water_table(&painter, faces, &water, &nodes);
                }
                let q = self.post_cache.discharge;
                if let Some((_, line, q)) = q.filter(|q| layers.section == Some(q.1)) {
                    paint_section(&painter, line.map(to_screen), q, model.analysis);
                }
            }
            let start = self.results_win.layers.section_start.zip(response.hover_pos());
            if let Some((from, to)) = start.filter(|_| self.results_win.layers.picking_section) {
                let stroke = egui::Stroke::new(2.0_f32, result_layers::SECTION);
                painter.line_segment([to_screen(from), to], stroke);
            }

            if let Some(st) = stage_opt {
                let none = Vec::new();
                let bolts = self.post_cache.bolts.get(&self.selected_stage).unwrap_or(&none);
                paint_bolts(&painter, bolts, &self.results_win.layers, node_pos);
                if let Some(profiles) = self.post_cache.interfaces.get(&self.selected_stage) {
                    paint_interfaces(&painter, profiles, &self.results_win.layers, node_pos);
                }
                let at = response.interact_pointer_pos();
                let at = at
                    .filter(|_| !mouse_taken && response.clicked_by(egui::PointerButton::Primary));
                if let Some(bolt) = at.and_then(|p| bolt_at(bolts, p, node_pos)) {
                    picked_bolt = Some(bolt);
                }
                // Filled N-V-M structural diagrams on deformed mesh.
                paint_beam_diagrams(
                    &painter,
                    model,
                    st,
                    self.results_win.diagram_kind,
                    self.results_win.diagram_scale as f64,
                    self.deform_scale as f64,
                    |p| self.world_to_screen(rect, p),
                );
                // In-plane principal stress arrows (on deformed mesh).
                if self.results_win.show_principal_arrows {
                    paint_principal_arrows(&painter, model, st, self.deform_scale as f64, |p| {
                        self.world_to_screen(rect, p)
                    });
                }
                // RS2-style plastic markers on deformed mesh: `X` for Shear yield, `O` for Tension/Apex yield.
                if self.show_plastic_pts {
                    for (bi, b) in model.mesh.continuum_blocks() {
                        if let Some(reg) = b.region {
                            if !st.active_regions.contains(&reg) {
                                continue;
                            }
                        }
                        let flags = &st.plastic[bi];
                        if b.ne() == 0 || flags.is_empty() {
                            continue;
                        }
                        let ngp = flags.len() / b.ne();
                        let nc = if matches!(b.etype, ElemType::Q4 | ElemType::Q8) { 4 } else { 3 };
                        for e in 0..b.ne() {
                            let mut has_shear = false;
                            let mut has_tension = false;
                            for g in 0..ngp {
                                match flags[e * ngp + g] {
                                    PlasticFlag::Elastic => {}
                                    PlasticFlag::Shear => has_shear = true,
                                    PlasticFlag::Tension | PlasticFlag::Apex => has_tension = true,
                                }
                            }
                            if has_shear || has_tension {
                                let el = b.elem(e);
                                let mut sx = 0.0_f32;
                                let mut sy = 0.0_f32;
                                for &n in &el[..nc] {
                                    let sp = node_pos(n);
                                    sx += sp.x;
                                    sy += sp.y;
                                }
                                let pt = egui::pos2(sx / (nc as f32), sy / (nc as f32));
                                if has_shear {
                                    let d = 3.2_f32;
                                    let st_x = egui::Stroke::new(
                                        1.4_f32,
                                        egui::Color32::from_rgb(255, 75, 65),
                                    );
                                    painter.line_segment(
                                        [pt + egui::vec2(-d, -d), pt + egui::vec2(d, d)],
                                        st_x,
                                    );
                                    painter.line_segment(
                                        [pt + egui::vec2(-d, d), pt + egui::vec2(d, -d)],
                                        st_x,
                                    );
                                }
                                if has_tension {
                                    painter.circle_stroke(
                                        pt,
                                        3.6_f32,
                                        egui::Stroke::new(
                                            1.3_f32,
                                            egui::Color32::from_rgb(255, 120, 245),
                                        ),
                                    );
                                }
                            }
                        }
                    }
                }
                // The query line while its window is open, and the one being picked.
                let stroke = egui::Stroke::new(2.0_f32, QUERY);
                let line =
                    |points: &[[f64; 2]]| points.iter().map(|&p| to_screen(p)).collect::<Vec<_>>();
                if self.results_win.show_query {
                    painter.add(egui::Shape::line(line(&self.results_win.query), stroke));
                }
                let mut draft = line(&self.results_win.query_draft);
                if !draft.is_empty() {
                    draft.extend(response.hover_pos());
                    painter.add(egui::Shape::line(draft, stroke));
                }
            }

            // Visual fixities & stage loads overlay (visible BOTH before and after solving!).
            if let (Some(outlines), true) =
                (&self.post_cache.outlines, self.results_win.show_bc_overlays)
            {
                paint_bcs_and_loads(
                    &painter,
                    model,
                    outlines,
                    self.selected_stage,
                    stage_opt,
                    self.deform_scale as f64,
                    |p| self.world_to_screen(rect, p),
                );
            }

            let picked = self.srf.first_corner.zip(response.hover_pos());
            if let Some((from, to)) = picked.filter(|_| self.srf.picking_area) {
                paint_window(&painter, self.world_to_screen(rect, from), to);
            } else if let Some([a, b]) = self.srf.options.search_area.filter(|_| self.srf.open) {
                let corner = |p| self.world_to_screen(rect, p);
                paint_window(&painter, corner(a), corner(b));
            }

            if let Some(contour) = &contour {
                let field = self.selected_field;
                let note = self.results_win.stress_sign.note(field);
                contour.paint_legend(&painter, rect, field.label(), note);
            } else if stage_opt.is_some() {
                painter.text(
                    rect.right_top() + egui::vec2(-12.0, 28.0),
                    egui::Align2::RIGHT_TOP,
                    format!("No values: {}", self.selected_field.label()),
                    egui::FontId::proportional(11.0),
                    egui::Color32::LIGHT_GRAY,
                );
            }
            self.shown_range = contour.as_ref().map(|c| c.range);
            let rests = ctx.input(|i| i.pointer.time_since_last_movement()) >= data_tips::REST;
            let tips = self.results_win.data_tips && !mouse_taken && !response.dragged();
            if let Some(p) = response.hover_pos().filter(|_| tips) {
                if let Some(faces) = self.post_cache.faces.as_ref().filter(|_| rests) {
                    let label = field_label(self.selected_field, self.results_win.stress_sign);
                    let field = contour.as_ref().map(|c| (label.as_str(), c.values.as_slice()));
                    let stage = (self.selected_stage, stage_opt);
                    let lines = data_tips::describe(model, stage, faces, &nodes, field, p);
                    if !lines.is_empty() {
                        data_tips::show(ctx, response.layer_id, &lines);
                    }
                } else {
                    ctx.request_repaint_after(std::time::Duration::from_secs_f32(data_tips::REST));
                }
            }
            if picked_bolt.is_some() {
                self.results_win.layers.bolt = picked_bolt;
                self.results_win.show_structures = true;
            }
        }

        if let (Some(from), Some(to)) = (self.assign.window_from, response.interact_pointer_pos()) {
            paint_window(&painter, self.world_to_screen(rect, from), to);
        }

        // World coordinate rulers along top & left viewport edges.
        paint_rulers(
            &painter,
            rect,
            |pos| self.screen_to_world(rect, pos),
            |pt| self.world_to_screen(rect, pt),
        );

        if let Some(pos) = response.hover_pos() {
            let w = self.screen_to_world(rect, pos);
            painter.text(
                rect.left_bottom() + egui::vec2(8.0, -8.0),
                egui::Align2::LEFT_BOTTOM,
                format!("x = {:.3} m, y = {:.3} m", w[0], w[1]),
                egui::FontId::monospace(11.0),
                egui::Color32::LIGHT_GRAY,
            );
        }
    }

    fn show(&mut self, ctx: &egui::Context) {
        self.poll_worker();

        self.watch_closing(ctx);
        let asking = self.project.asking.is_some();
        if !asking {
            let (save, save_as) = ctx.input(|i| {
                let save = i.modifiers.command && i.key_pressed(egui::Key::S);
                (save && !i.modifiers.shift, save && i.modifiers.shift)
            });
            if save {
                self.save();
            } else if save_as {
                self.save_as();
            }
            self.catch_typing(ctx);
        }

        // Keyboard shortcuts (Ctrl+Z Undo, Ctrl+Y Redo, Esc cancel, Enter finish, Delete).
        if !self.solving && !asking && !ctx.wants_keyboard_input() {
            let (finish, delete) =
                ctx.input(|i| (i.key_pressed(egui::Key::Enter), i.key_pressed(egui::Key::Delete)));
            if finish && !self.cad.draft_pts.is_empty() {
                self.finish_draft();
            } else if finish && !self.results_win.query_draft.is_empty() {
                self.results_win.finish_query();
            } else if delete {
                self.delete_selected();
            }
            let (do_undo, do_redo, do_esc) = ctx.input(|i| {
                (
                    i.modifiers.command && i.key_pressed(egui::Key::Z) && !i.modifiers.shift,
                    (i.modifiers.command && i.key_pressed(egui::Key::Y))
                        || (i.modifiers.command
                            && i.modifiers.shift
                            && i.key_pressed(egui::Key::Z)),
                    i.key_pressed(egui::Key::Escape),
                )
            });
            if do_undo {
                self.undo();
            } else if do_redo {
                self.redo();
            } else if do_esc && !self.cad.cli_input.is_empty() {
                // The first Esc only drops the command being typed.
                self.cad.cli_input.clear();
                self.cad.cli_error.clear();
            } else if do_esc {
                self.cad.draft_pts.clear();
                self.cad.cli_error.clear();
                self.stop_editing();
                self.assign.stop();
                self.results_win.stop_query_pick();
                self.results_win.layers.stop_picking();
                self.srf.stop_picking();
            }
        }

        // Top Menu + 8-Step Guided Workflow Bar.
        egui::TopBottomPanel::top("top_bar").show(ctx, |ui| {
            egui::menu::bar(ui, |ui| {
                ui.menu_button("File", |ui| {
                    if ui
                        .add_enabled(
                            !self.solving,
                            egui::Button::new("Open Project (.tlproj / .json)..."),
                        )
                        .clicked()
                    {
                        ui.close_menu();
                        self.leave(ctx, Leave::Open);
                    }
                    let can_save = !self.drawing.regions.is_empty() || self.model.is_some();
                    let save = egui::Button::new("Save").shortcut_text("Ctrl+S");
                    if ui.add_enabled(can_save, save).clicked() {
                        ui.close_menu();
                        self.save();
                    }
                    let save_as = egui::Button::new("Save As...").shortcut_text("Ctrl+Shift+S");
                    if ui.add_enabled(can_save, save_as).clicked() {
                        ui.close_menu();
                        self.save_as();
                    }
                    ui.separator();
                    if ui.add_enabled(!self.solving, egui::Button::new("Import DXF...")).clicked() {
                        ui.close_menu();
                        let dialog = rfd::FileDialog::new().add_filter("DXF", &["dxf"]);
                        if let Some(path) = dialog.pick_file() {
                            self.import_dxf_from(&path);
                        }
                    }
                    if ui.button("Export DXF...").clicked() {
                        ui.close_menu();
                        if let Some(path) =
                            rfd::FileDialog::new().add_filter("DXF", &["dxf"]).save_file()
                        {
                            let model = self.model.as_ref().filter(|_| self.mesh_from_drawing);
                            let model = model.map(|m| (m, self.selected_stage));
                            match export_dxf(&path, &self.drawing, model) {
                                Ok(()) => {
                                    self.status_text = format!("Exported DXF {}", path.display())
                                }
                                Err(e) => self.status_text = format!("DXF export failed: {e}"),
                            }
                        }
                    }
                    ui.separator();
                    let can_export = self.model.is_some()
                        && self.shown_results().0.is_some()
                        && !self.mesh_outdated;
                    ui.add_enabled_ui(can_export, |ui| {
                        for kind in Export::ALL {
                            if ui.button(kind.label()).clicked() {
                                ui.close_menu();
                                let (filter, ext) = kind.file();
                                let dialog = rfd::FileDialog::new().add_filter(filter, &[ext]);
                                if let Some(path) = dialog.save_file() {
                                    self.export(kind, &path);
                                }
                            }
                        }
                    });
                });

                ui.menu_button("Examples", |ui| {
                    for (i, ex) in tensolyth_examples::EXAMPLES.iter().enumerate() {
                        if ui
                            .add_enabled(!self.solving, egui::Button::new(ex.title))
                            .on_hover_text(ex.description)
                            .clicked()
                        {
                            ui.close_menu();
                            self.leave(ctx, Leave::Example(i));
                        }
                    }
                });

                ui.menu_button("Model", |ui| {
                    if ui.button("NATM / Circular Tunnel Designer").clicked() {
                        self.cad.show_tunnel_designer = true;
                        ui.close_menu();
                    }
                    if ui.button("Joint Network").clicked() {
                        self.cad.network.open = true;
                        ui.close_menu();
                    }
                    if ui.button("Composite Lining Designer").clicked() {
                        self.cad.show_lining_designer = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Material Library & Regions").clicked() {
                        self.editors.show_materials = true;
                        ui.close_menu();
                    }
                    if ui.button("Stage Manager & Solver Settings").clicked() {
                        self.editors.show_stages = true;
                        ui.close_menu();
                    }
                    if ui.button("Boundary Fixities").clicked() {
                        self.editors.show_boundaries = true;
                        ui.close_menu();
                    }
                    if ui.button("Structure & Interface Properties").clicked() {
                        self.editors.show_structures = true;
                        ui.close_menu();
                    }
                    if ui.button("Project Properties...").clicked() {
                        self.editors.show_project_props = true;
                        ui.close_menu();
                    }
                    if ui.button("Mesh Quality Diagnostics").clicked() {
                        self.results_win.show_mesh_quality = true;
                        ui.close_menu();
                    }
                });

                ui.menu_button("Results", |ui| {
                    if ui.button("Interpret Window (Stage Playback & Node Query)").clicked() {
                        self.results_win.show_interpret = true;
                        ui.close_menu();
                    }
                    if ui.button("Query Line Profile (Multi-Stage)").clicked() {
                        self.results_win.show_query = true;
                        ui.close_menu();
                    }
                    if ui.button("Structural Forces (Liners & Bolts)").clicked() {
                        self.results_win.show_structures = true;
                        ui.close_menu();
                    }
                    if ui.button("Motion of a Dynamic Stage").clicked() {
                        self.results_win.show_motion = true;
                        ui.close_menu();
                    }
                    if ui.button("Support Capacity (M-N, V-N)").clicked() {
                        self.capacity.open = true;
                        ui.close_menu();
                    }
                    if ui.button("Contact Results, Resultants & History").clicked() {
                        self.results_win.show_contact = true;
                        ui.close_menu();
                    }
                    if ui.button("SRF Stability (Options & Curve)").clicked() {
                        self.srf.open = true;
                        ui.close_menu();
                    }
                    if ui.button("Force Balance & Equilibrium Audit").clicked() {
                        self.results_win.show_balance_audit = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("1D Terzaghi Consolidation").clicked() {
                        self.show_consolidation_win = true;
                        ui.close_menu();
                    }
                });
            });

            ui.separator();
            let wf_status = self.workflow_status();
            if let Some(clicked) = show_workflow_bar(ui, self.active_step, &wf_status, self.solving)
            {
                self.active_step = clicked;
                match clicked {
                    WorkflowStep::Geometry => {
                        self.mode = WorkspaceMode::Cad;
                        self.cad.tool = CadTool::DrawPolygon;
                        self.need_fit = true;
                    }
                    WorkflowStep::Supports => {
                        self.mode = WorkspaceMode::Cad;
                        self.cad.tool = CadTool::DrawLiner;
                    }
                    WorkflowStep::FixityLoad => {
                        self.editors.show_boundaries = true;
                    }
                    WorkflowStep::Mesh => {
                        self.generate_mesh_from_cad();
                    }
                    WorkflowStep::Materials => {
                        self.editors.show_materials = true;
                    }
                    WorkflowStep::Stages => {
                        self.editors.show_stages = true;
                    }
                    WorkflowStep::Solve => {
                        self.start_solve(ctx);
                    }
                    WorkflowStep::Results => {
                        self.mode = WorkspaceMode::MeshAndResults;
                    }
                }
            }
            ui.horizontal(|ui| {
                ui.weak(wf_status.next_hint());
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.button("Fit View").clicked() {
                        self.need_fit = true;
                    }
                    if self.solving {
                        if ui.button("Cancel Solve").clicked() {
                            self.cancel_flag.store(true, Ordering::Relaxed);
                        }
                    } else {
                        let can_solve = self.model.is_some() || !self.drawing.regions.is_empty();
                        if ui.add_enabled(can_solve, egui::Button::new("Run SRF")).clicked() {
                            self.start_srf(ctx);
                        }
                        if ui.button("SRF Options").clicked() {
                            self.srf.open = !self.srf.open;
                        }
                        if ui.add_enabled(can_solve, egui::Button::new("Solve")).clicked() {
                            self.start_solve(ctx);
                        }
                    }
                    if ui.add_enabled(!self.solving, egui::Button::new("Mesh")).clicked() {
                        self.generate_mesh_from_cad();
                    }
                });
            });
        });

        // Left Project & Display / CAD Explorer Dock.
        egui::SidePanel::left("project_panel").default_width(265.0).show(ctx, |ui| {
            ui.horizontal(|ui| {
                if ui.selectable_label(self.mode == WorkspaceMode::Cad, "CAD Modeler").clicked() {
                    self.mode = WorkspaceMode::Cad;
                    self.need_fit = true;
                }
                if ui
                    .selectable_label(self.mode == WorkspaceMode::MeshAndResults, "Mesh & Results")
                    .clicked()
                {
                    self.mode = WorkspaceMode::MeshAndResults;
                    self.need_fit = true;
                }
            });
            ui.separator();

            let cad = self.mode == WorkspaceMode::Cad;
            ui.horizontal(|ui| {
                let can_undo = !self.solving && self.history.can_undo();
                if ui.add_enabled(can_undo, egui::Button::new("Undo")).clicked() {
                    self.undo();
                }
                let can_redo = !self.solving && self.history.can_redo();
                if ui.add_enabled(can_redo, egui::Button::new("Redo")).clicked() {
                    self.redo();
                }
                let finish = egui::Button::new("Finish");
                if !self.cad.draft_pts.is_empty() && ui.add_enabled(!self.solving, finish).clicked()
                {
                    self.finish_draft();
                }
            });
            ui.separator();
            let command = match self.model {
                Some(ref model) => {
                    ui.add_enabled_ui(!self.solving, |ui| {
                        show_assign_panel(ui, &mut self.assign, model, cad)
                    })
                    .inner
                }
                None => None,
            };
            if let Some(command) = command {
                self.assign_to_boundary(command);
            }
            if self.assign.tool.is_some() {
                self.cad.draft_pts.clear();
            }
            ui.separator();

            if cad {
                ui.strong("Drafting Tool");
                for tool in [
                    CadTool::SelectDrag,
                    CadTool::DrawPolygon,
                    CadTool::DrawVoid,
                    CadTool::DrawLiner,
                    CadTool::DrawPile,
                    CadTool::DrawJoint,
                    CadTool::DrawGeogrid,
                    CadTool::DrawSplitLine,
                    CadTool::DrawBolt,
                    CadTool::DrawBoltPattern,
                    CadTool::PlaceRefinementZone,
                    CadTool::DrawPiezoLine,
                    CadTool::PlacePointLoad,
                ] {
                    let active = self.cad.tool == tool && self.assign.tool.is_none();
                    if ui.selectable_label(active, tool.label()).clicked() {
                        self.cad.tool = tool;
                        self.cad.draft_pts.clear();
                        self.cad.cli_error.clear();
                        self.assign.stop();
                    }
                }
                if matches!(self.cad.tool, CadTool::DrawPiezoLine | CadTool::PlacePointLoad) {
                    ui.horizontal(|ui| {
                        for scope in [Scope::Onward, Scope::ThisStage] {
                            ui.selectable_value(&mut self.assign.scope, scope, scope.label());
                        }
                    });
                }
                if self.cad.tool == CadTool::PlacePointLoad {
                    ui.horizontal(|ui| {
                        let [fx, fy] = &mut self.cad.point_force;
                        ui.add(egui::DragValue::new(fx).prefix("Fx [kN/m]: "));
                        ui.add(egui::DragValue::new(fy).prefix("Fy [kN/m]: "));
                    });
                    ui.weak("Click, or enter coordinates below. Fy is positive upward.");
                }
                if self.cad.tool == CadTool::DrawPile {
                    ui.horizontal(|ui| {
                        ui.label("Interface:");
                        for (sides, label) in [
                            (WallSides::Both, "Both sides"),
                            (WallSides::Left, "Left"),
                            (WallSides::Right, "Right"),
                        ] {
                            ui.selectable_value(&mut self.cad.wall_sides, sides, label);
                        }
                    });
                    if self.cad.wall_sides != WallSides::Both {
                        ui.weak("Seen from the first point to the last.");
                    }
                }
                if self.cad.tool == CadTool::DrawGeogrid {
                    ui.checkbox(&mut self.cad.geogrid_slips, "Slips in the ground")
                        .on_hover_text("Interfaces on both sides");
                }
                if matches!(self.cad.tool, CadTool::DrawBolt | CadTool::DrawBoltPattern) {
                    self.cad.bolt.show(ui, &self.drawing);
                }
                if self.cad.tool == CadTool::DrawBoltPattern {
                    ui.horizontal(|ui| {
                        ui.add(egui::DragValue::new(&mut self.cad.pattern_bolt_len).prefix("L: "));
                        ui.add(
                            egui::DragValue::new(&mut self.cad.pattern_bolt_spacing).prefix("s: "),
                        );
                    });
                    ui.checkbox(&mut self.cad.pattern_flip_side, "Flip bolt normal side");
                }
                if self.cad.tool == CadTool::PlaceRefinementZone {
                    ui.horizontal(|ui| {
                        ui.add(egui::DragValue::new(&mut self.cad.ref_zone_radius).prefix("R: "));
                        ui.add(egui::DragValue::new(&mut self.cad.ref_zone_h).prefix("h: "));
                    });
                }
                ui.separator();
                ui.add_enabled_ui(!self.solving, |ui| {
                    ui.add(
                        egui::DragValue::new(&mut self.drawing.mesh_size)
                            .prefix("Global Mesh h [m]: ")
                            .speed(0.1)
                            .range(0.05..=20.0),
                    );
                    ui.horizontal(|ui| {
                        ui.label("Elements:");
                        for (shape, label) in [
                            (ElementShape::T6, "T6"),
                            (ElementShape::T3, "T3"),
                            (ElementShape::Q8, "Q8"),
                            (ElementShape::Q4, "Q4"),
                        ] {
                            ui.selectable_value(&mut self.drawing.element, shape, label);
                        }
                    });
                    let mut graded = self.drawing.grading.is_some();
                    let near = "Finer near excavations, supports, and joints";
                    if ui.checkbox(&mut graded, near).changed() {
                        self.drawing.grading = graded.then(MeshGrading::default);
                    }
                    if let Some(grading) = &mut self.drawing.grading {
                        ui.horizontal(|ui| {
                            ui.add(
                                egui::DragValue::new(&mut grading.h_near)
                                    .prefix("h near [m]: ")
                                    .speed(0.02)
                                    .range(0.05..=20.0),
                            );
                            ui.add(
                                egui::DragValue::new(&mut grading.growth)
                                    .prefix("Growth per m: ")
                                    .speed(0.01)
                                    .range(0.01..=2.0),
                            );
                        });
                    }
                    let mut on_arcs = !self.drawing.straight_arcs;
                    ui.checkbox(&mut on_arcs, "Nodes on true arcs").on_hover_text(
                        "Circles and vaults drawn with many points get curved edges",
                    );
                    self.drawing.straight_arcs = !on_arcs;
                    ui.add(
                        egui::DragValue::new(&mut self.drawing.radial_layers)
                            .prefix("Radial rings: ")
                            .range(0..=40),
                    )
                    .on_hover_text("Largest number of rings of elements around round openings");
                    ui.horizontal(|ui| {
                        if ui.button("NATM Tunnel...").clicked() {
                            self.cad.show_tunnel_designer = true;
                        }
                        if ui.button("Lining...").clicked() {
                            self.cad.show_lining_designer = true;
                        }
                        if ui.button("Joints...").on_hover_text("Joint network").clicked() {
                            self.cad.network.open = true;
                        }
                    });
                    ui.horizontal(|ui| {
                        if ui.button("+ Quick Slope").clicked() {
                            let id = self.drawing.next_region_id();
                            self.drawing.add_polygon(
                                format!("slope_{id}"),
                                id,
                                vec![
                                    [0.0, 0.0],
                                    [40.0, 0.0],
                                    [40.0, 14.0],
                                    [26.0, 14.0],
                                    [10.0, 5.0],
                                    [0.0, 5.0],
                                ],
                                false,
                            );
                            self.need_fit = true;
                        }
                        if ui.button("Save CAD...").clicked() {
                            if let Some(path) = rfd::FileDialog::new()
                                .add_filter("TensoLyth CAD", &["tlcad.json", "json"])
                                .save_file()
                            {
                                self.save_cad(&path);
                            }
                        }
                        if ui.button("Load CAD...").clicked() {
                            if let Some(path) = rfd::FileDialog::new()
                                .add_filter("TensoLyth CAD", &["tlcad.json", "json"])
                                .pick_file()
                            {
                                self.load_cad(&path);
                            }
                        }
                    });
                    ui.separator();
                    ui.strong("Model Explorer");
                    egui::ScrollArea::vertical().show(ui, |ui| {
                        let count = |d: &Drawing| {
                            [
                                d.regions.len(),
                                d.lines.len(),
                                d.bolts.len(),
                                d.refinement_zones.len(),
                            ]
                        };
                        let before = count(&self.drawing);
                        let mut del_r = None;
                        for (i, r) in self.drawing.regions.iter_mut().enumerate() {
                            ui.horizontal(|ui| {
                                ui.checkbox(&mut r.visible, "");
                                ui.label(format!(
                                    "{} (R{}, {})",
                                    r.name,
                                    r.id,
                                    if r.hole { "void" } else { "solid" }
                                ));
                                if ui.small_button("x").clicked() {
                                    del_r = Some(i);
                                }
                            });
                        }
                        if let Some(i) = del_r {
                            self.drawing.regions.remove(i);
                        }
                        let mut del_l = None;
                        for (i, l) in self.drawing.lines.iter_mut().enumerate() {
                            ui.horizontal(|ui| {
                                ui.checkbox(&mut l.visible, "");
                                ui.label(format!("{} ({:?})", l.name, l.kind));
                                if ui.small_button("x").clicked() {
                                    del_l = Some(i);
                                }
                            });
                        }
                        if let Some(i) = del_l {
                            self.drawing.lines.remove(i);
                        }
                        let mut del_n = None;
                        for (i, n) in self.drawing.networks.iter_mut().enumerate() {
                            ui.horizontal(|ui| {
                                ui.checkbox(&mut n.visible, "");
                                ui.label(format!("{} (joint network)", n.name));
                                if ui.small_button("Edit").clicked() {
                                    self.cad.network.open = true;
                                    self.cad.network.network = n.clone();
                                }
                                if ui.small_button("x").clicked() {
                                    del_n = Some(i);
                                }
                            });
                        }
                        if let Some(i) = del_n {
                            self.drawing.networks.remove(i);
                        }
                        let mut del_b = None;
                        for (i, b) in self.drawing.bolts.iter_mut().enumerate() {
                            ui.horizontal(|ui| {
                                ui.checkbox(&mut b.visible, "");
                                ui.label(match &b.group {
                                    Some(group) => format!("Bolt {} ({group})", b.name),
                                    None => format!("Bolt {}", b.name),
                                });
                                if ui.small_button("x").clicked() {
                                    del_b = Some(i);
                                }
                            });
                        }
                        if let Some(i) = del_b {
                            self.drawing.bolts.remove(i);
                        }
                        let mut del_z = None;
                        for (i, z) in self.drawing.refinement_zones.iter().enumerate() {
                            ui.horizontal(|ui| {
                                ui.label(format!(
                                    "Refine {} (R={:.1}, h={:.2})",
                                    z.name, z.radius, z.h_local
                                ));
                                if ui.small_button("x").clicked() {
                                    del_z = Some(i);
                                }
                            });
                        }
                        if let Some(i) = del_z {
                            self.drawing.refinement_zones.remove(i);
                        }
                        // The selection goes by index.
                        if count(&self.drawing) != before {
                            self.cad.selected = None;
                        }
                    });
                });
            } else {
                if let Some(ref m) = self.model {
                    ui.label(format!("Analysis: {:?}", m.analysis));
                    ui.label(format!("Nodes: {} | Stages: {}", m.mesh.nn(), m.stages.len()));
                }
                if let Some(ref srf) = self.srf_result {
                    ui.colored_label(
                        egui::Color32::LIGHT_GREEN,
                        format!("Accepted SRF = {:.4}", srf.factor),
                    );
                }
                ui.separator();
                ui.strong("Display Options");
                let fields = [
                    ScalarField::DispMag,
                    ScalarField::Ux,
                    ScalarField::Uy,
                    ScalarField::Sxx,
                    ScalarField::Syy,
                    ScalarField::Szz,
                    ScalarField::Txy,
                    ScalarField::S1,
                    ScalarField::S3,
                    ScalarField::VonMises,
                    ScalarField::SxxTotal,
                    ScalarField::SyyTotal,
                    ScalarField::S1Total,
                    ScalarField::S3Total,
                    ScalarField::StrengthFactor,
                    ScalarField::EpsP,
                    ScalarField::Exx,
                    ScalarField::Eyy,
                    ScalarField::Ev,
                    ScalarField::GammaMax,
                    ScalarField::Pore,
                    ScalarField::ExcessPore,
                    ScalarField::Head,
                ];
                egui::ComboBox::from_id_salt("field_combo")
                    .selected_text(self.selected_field.label())
                    .show_ui(ui, |ui| {
                        for f in fields {
                            ui.selectable_value(&mut self.selected_field, f, f.label());
                        }
                    });
                let (shown, stage) = self.shown_results();
                let shown = shown.and_then(|r| r.stages.get(stage));
                let seepage = shown.is_some_and(|st| st.head.is_some());
                let old = shown.is_some_and(|st| match self.selected_field {
                    ScalarField::StrengthFactor => st.strength_factor.is_empty(),
                    ScalarField::Exx
                    | ScalarField::Eyy
                    | ScalarField::Ev
                    | ScalarField::GammaMax => st.strain.is_empty(),
                    f => f.is_total_stress() && st.total_stress_regions.is_none(),
                });
                if old {
                    ui.weak("This file is from an older version. Solve again to see this field.");
                }
                self.contour.show(ui, self.selected_field, self.results_win.stress_sign);
                ui.horizontal(|ui| {
                    ui.label("Stress and strain:");
                    let sign = &mut self.results_win.stress_sign;
                    ui.selectable_value(sign, StressSign::TensionPositive, "Tension +");
                    ui.selectable_value(sign, StressSign::CompressionPositive, "Compression +");
                });
                ui.add(egui::Slider::new(&mut self.deform_scale, 0.0..=500.0).text("Deform x"));
                ui.horizontal(|ui| {
                    ui.label("Diagram:");
                    egui::ComboBox::from_id_salt("diag_combo")
                        .selected_text(self.results_win.diagram_kind.label())
                        .show_ui(ui, |ui| {
                            for d in [
                                DiagramKind::None,
                                DiagramKind::AxialN,
                                DiagramKind::ShearV,
                                DiagramKind::MomentM,
                            ] {
                                ui.selectable_value(
                                    &mut self.results_win.diagram_kind,
                                    d,
                                    d.label(),
                                );
                            }
                        });
                });
                if self.results_win.diagram_kind != DiagramKind::None {
                    ui.add(
                        egui::Slider::new(&mut self.results_win.diagram_scale, 0.0001..=0.2)
                            .logarithmic(true)
                            .text("Diag x"),
                    );
                }
                self.results_win.layers.show(ui, seepage);
                ui.checkbox(&mut self.results_win.data_tips, "Data tips")
                    .on_hover_text("Rest the pointer on the ground or a support to see its values");
                ui.checkbox(&mut self.show_mesh_edges, "Show mesh edges");
                ui.checkbox(&mut self.show_plastic_pts, "Show plastic GPs");
                ui.checkbox(&mut self.results_win.show_bc_overlays, "Show fixities & loads");
                ui.checkbox(&mut self.results_win.show_principal_arrows, "Principal stress arrows");
            }
        });

        // Status Bar + Drafting Aids + Log.
        egui::TopBottomPanel::bottom("status_bar").resizable(true).default_height(108.0).show(
            ctx,
            |ui| {
                ui.horizontal(|ui| {
                    ui.strong(&self.status_text);
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.menu_button("...", |ui| {
                            for kind in SnapKind::ALL {
                                let modes = &mut self.cad.snap_modes;
                                let mut on = modes.contains(&kind);
                                if ui.checkbox(&mut on, kind.label()).changed() {
                                    if on {
                                        modes.push(kind);
                                    } else {
                                        modes.retain(|&k| k != kind);
                                    }
                                }
                            }
                        })
                        .response
                        .on_hover_text("What OSNAP snaps to");
                        ui.toggle_value(&mut self.cad.osnap, "OSNAP");
                        ui.toggle_value(&mut self.cad.ortho, "ORTHO");
                        ui.toggle_value(&mut self.cad.snap, "SNAP");
                        ui.toggle_value(&mut self.cad.grid, "GRID");
                        ui.add(
                            egui::DragValue::new(&mut self.cad.grid_step)
                                .prefix("Grid: ")
                                .speed(0.1)
                                .range(0.1..=10.0),
                        );
                    });
                });
                if self.mode == WorkspaceMode::Cad {
                    ui.horizontal(|ui| self.show_command_line(ui));
                }
                egui::ScrollArea::vertical().stick_to_bottom(true).show(ui, |ui| {
                    for line in &self.solve_log {
                        ui.monospace(line);
                    }
                });
            },
        );

        // Stage tabs between the canvas and the status bar, in every mode.
        egui::TopBottomPanel::bottom("stage_tabs").show(ctx, |ui| self.show_stage_tabs(ui));
        self.refresh_canvas_cache();
        self.sync_result_cache();

        // Central Interactive Canvas.
        egui::CentralPanel::default().show(ctx, |ui| self.show_canvas(ctx, ui));

        // Floating Designer & Editor Windows (locked while solving; pre-mutation CAD undo preserved!).
        if !self.solving {
            if let Some(tunnel) = show_tunnel_designer_window(ctx, &mut self.cad, &mut self.drawing)
            {
                self.tunnel_placed(&tunnel);
            }
            show_network_window(ctx, &mut self.cad, &mut self.drawing);
            if let Some(spec) = show_lining_designer_window(ctx, &mut self.cad) {
                self.add_liner(spec);
            }
            if let Some(ref mut m) = self.model {
                let mut changed = false;
                changed |= show_material_editor(ctx, &mut self.editors, m);
                changed |= show_stage_manager(ctx, &mut self.editors, m, &mut self.selected_stage);
                changed |= show_boundary_editor(ctx, &mut self.editors, m);
                changed |= show_structure_editor(ctx, &mut self.editors, m);
                changed |= show_project_properties(ctx, &mut self.editors, m);
                if changed {
                    self.invalidate_results();
                }
                self.sync_stage_names();
            }
        }

        if self.srf.show(ctx, self.model.as_ref(), self.srf_result.as_ref(), self.solving) {
            self.start_srf(ctx);
        }

        self.take_new_specs();
        if let Some(at) = self.cad.new_point_load.take() {
            self.place_point_load(at);
        }

        // An edit is one undo step once the mouse button is up and no text is being typed.
        self.notice_drawing_edits();
        if !ctx.input(|i| i.pointer.any_down()) && !ctx.wants_keyboard_input() {
            self.track_history();
        }

        self.show_unsaved_dialog(ctx);
        self.update_title(ctx);

        // Populate lazy diagnostic caches only when the respective diagnostic windows are open.
        if self.results_win.show_mesh_quality && self.post_cache.quality.is_none() {
            if let Some(ref m) = self.model {
                self.post_cache.quality = Some(mesh_quality(&m.mesh));
            }
        }
        if self.results_win.show_balance_audit && self.post_cache.budgets.is_none() {
            if let (Some(ref m), Some(ref r)) = (&self.model, &self.result) {
                self.post_cache.budgets = Some(
                    r.stages
                        .iter()
                        .enumerate()
                        .map(|(si, st)| gravity_equilibrium_budget(m, st, si))
                        .collect(),
                );
            }
        }
        self.sync_result_cache();
        if self.results_win.show_interpret && self.results_win.queried_node.is_some() {
            let (shown, stage) = self.shown_results();
            let st = shown.and_then(|r| r.stages.get(stage));
            if let (Some(m), Some(st), false) =
                (&self.model, st, self.post_cache.spr_by_stage.contains_key(&stage))
            {
                let stress = spr_stress(&m.mesh, st);
                self.post_cache.spr_by_stage.insert(stage, stress);
            }
        }

        // Results & Diagnostics Windows.
        let critical = self.srf_result.as_ref().and_then(|s| s.critical.as_ref());
        let critical = critical.filter(|_| self.post_cache.critical);
        let (shown, shown_stage) = match critical {
            Some(c) => (Some(c), 0),
            None => (self.result.as_ref(), self.selected_stage),
        };
        show_query_window(
            ctx,
            &mut self.results_win,
            &mut self.post_cache,
            self.model.as_ref(),
            shown,
            shown_stage,
            self.selected_field,
        );
        let cur_stage = shown.and_then(|r| r.stages.get(shown_stage));
        show_structures_window(ctx, &mut self.results_win, self.model.as_ref(), cur_stage);
        show_motion_window(ctx, &mut self.results_win, cur_stage);
        show_contact_window(ctx, &mut self.results_win, self.model.as_ref(), shown, shown_stage);
        let up_to_shown: Vec<(usize, &StageResult)> = match (critical, shown) {
            (Some(_), _) => cur_stage.map(|st| (self.selected_stage, st)).into_iter().collect(),
            (None, Some(r)) => r.stages.iter().enumerate().take(shown_stage + 1).collect(),
            _ => Vec::new(),
        };
        let capacity_invalidated =
            self.capacity.show(ctx, self.model.as_mut(), &up_to_shown, self.solving);
        // The value on the canvas at the queried node in every stage.
        let queried = self.results_win.queried_node.filter(|_| self.results_win.show_interpret);
        let (source, factor) = self.results_win.stress_sign.source(self.selected_field);
        let history: Vec<f64> = match (&self.model, shown, queried) {
            (Some(m), Some(r), Some(node)) if node < m.mesh.nn() => (0..r.stages.len())
                .map(|i| factor * self.post_cache.field(&m.mesh, &r.stages, i, source).values[node])
                .collect(),
            _ => Vec::new(),
        };
        let label = field_label(self.selected_field, self.results_win.stress_sign);
        let cached_spr = self.post_cache.spr_by_stage.get(&shown_stage).map(Vec::as_slice);
        let mut only_stage = 0;
        let interpret_stage = match critical {
            Some(_) => &mut only_stage,
            None => &mut self.selected_stage,
        };
        show_interpret_window(
            ctx,
            &mut self.results_win,
            self.model.as_ref(),
            shown,
            interpret_stage,
            cached_spr,
            Some((&label, &history)),
        );
        if capacity_invalidated {
            self.invalidate_results();
        }
        show_mesh_quality_window(
            ctx,
            &mut self.results_win,
            self.model.as_ref(),
            self.post_cache.quality.as_ref(),
        );
        show_balance_audit_window(
            ctx,
            &mut self.results_win,
            self.model.as_ref(),
            self.result.as_ref(),
            self.post_cache.budgets.as_deref(),
        );

        if self.show_consolidation_win {
            egui::Window::new("1D Terzaghi Consolidation")
                .open(&mut self.show_consolidation_win)
                .show(ctx, |ui| {
                    ui.add(
                        egui::DragValue::new(&mut self.consol_input.thickness)
                            .prefix("H [m]: ")
                            .range(0.1..=200.0),
                    );
                    ui.add(
                        egui::DragValue::new(&mut self.consol_input.cv)
                            .prefix("Cv [m2/s]: ")
                            .speed(1e-7),
                    );
                    ui.add(
                        egui::DragValue::new(&mut self.consol_input.delta_sigma)
                            .prefix("dSigma [kPa]: "),
                    );
                    let mv = self.consol_input.mv.get_or_insert(2e-4);
                    ui.add(
                        egui::DragValue::new(mv)
                            .prefix("mv [1/kPa]: ")
                            .speed(1e-6)
                            .range(1e-9..=1.0)
                            .custom_formatter(|v, _| format!("{v:.3e}")),
                    )
                    .on_hover_text("Coefficient of volume compressibility, 1 / Eoed");
                    ui.horizontal(|ui| {
                        ui.label("Water leaves through");
                        let drainage = &mut self.consol_input.drainage;
                        ui.selectable_value(drainage, DrainageBoundary::Single, "one side");
                        ui.selectable_value(drainage, DrainageBoundary::Double, "both sides");
                    });
                    if ui.button("Compute Settlement Curve").clicked() {
                        let times: Vec<f64> =
                            (0..=40).map(|k| 10.0_f64.powf(2.0 + (k as f64) * 0.15)).collect();
                        let curve = run_consolidation(&self.consol_input, &times);
                        self.consol_res = Some(curve.map_err(|e| e.to_string()));
                    }
                    if let Some(Err(e)) = &self.consol_res {
                        ui.colored_label(egui::Color32::LIGHT_RED, e);
                    }
                    if let Some(Ok(cr)) = &self.consol_res {
                        ui.label(format!(
                            "S_ult = {:.4} m, t50 = {:.1} s, t90 = {:.1} s",
                            cr.ultimate_settlement, cr.t50, cr.t90
                        ));
                        let pts: PlotPoints = cr
                            .times
                            .iter()
                            .zip(&cr.settlements)
                            .map(|(&t, &s)| [t.log10(), s])
                            .collect();
                        Plot::new("consol_plot").height(160.0).show(ui, |plot_ui| {
                            plot_ui.line(Line::new(pts).name("Settlement [m] vs log10(t)"));
                        });
                    }
                });
        }
        self.splash.show(ctx);
    }
}

fn main() -> eframe::Result<()> {
    let mut viewport = egui::ViewportBuilder::default()
        .with_title("TensoLyth — 2D Geotechnical FEA")
        .with_inner_size([1340.0, 840.0]);
    if let Some(icon) = branding::app_icon() {
        viewport = viewport.with_icon(icon);
    }
    let options = eframe::NativeOptions { viewport, ..Default::default() };
    eframe::run_native(
        "TensoLyth",
        options,
        Box::new(|_cc| {
            let mut app = TensoLythApp::default();
            app.splash = branding::SplashScreen::active();
            Ok(Box::new(app))
        }),
    )
}

#[cfg(test)]
mod canvas_tests;
