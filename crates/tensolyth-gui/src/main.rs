//! TensoLyth — Native Rust Desktop Geotechnical FEA Workbench (`eframe` / `egui`).

mod assign;
mod cad_tools;
mod editors;
mod history;
mod results_tools;
mod stage_bar;
mod stage_canvas;
mod workflow;

use assign::{
    add_point_load, apply_to_boundary, apply_to_regions, chain, distance_to, move_piezo_vertex,
    region_menu, set_piezo_line, show_assign_panel, AssignState, BoundaryCommand, RegionCommand,
    Scope,
};
use cad_tools::{
    show_lining_designer_window, show_tunnel_designer_window, CadState, CadTool, DraggedVertex,
    WallSides,
};
use history::{Document, History};
use eframe::egui;
use editors::{
    show_boundary_editor, show_material_editor, show_project_properties, show_stage_manager,
    show_structure_editor, EditorWindows,
};
use egui_plot::{Line, Plot, PlotPoints};
use results_tools::{
    paint_bcs_and_loads, paint_beam_diagrams, paint_colorbar, paint_principal_arrows,
    paint_rulers, show_balance_audit_window, show_contact_window, show_interpret_window,
    show_mesh_quality_window, show_query_window, show_structures_window, DiagramKind,
    ResultsWindows,
};
use stage_bar::{apply_stage_action, show_stage_tabs, StageAction};
use stage_canvas::{
    corner_count, in_window, is_active, mesh_region_at, paint_cad_labels, paint_cad_regions,
    paint_cad_supports, paint_mesh_ghosts, paint_mesh_labels, paint_mesh_supports, paint_picks,
    paint_piezo_handles, paint_piezo_line, paint_window, region_color, x_range, CadGeometry,
    MeshOutlines,
};
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc};
use tensolyth_cad::{
    append_tunnel_stages, export_dxf, import_dxf, nearest_node, populate_missing_structure_specs,
    transfer_model, Drawing, ElementShape, MeshGrading, PlacedTunnel,
};
use tensolyth_core::{Analysis, ElemType, PlasticFlag, Stress4};
use tensolyth_fem::nonlinear::SolveProgress;
use tensolyth_fem::{
    run_consolidation, run_model_with_callbacks, strength_reduction, ConsolidationInput,
    ConsolidationResult, DrainageBoundary, SolveResult, SrfOptions, SrfResult,
};
use tensolyth_io::{
    export_beams_csv, export_html_report, export_nodes_csv, export_vtu, load_model_json,
    load_project_bundle, save_project_bundle, ProjectBundle, TLPROJ_SCHEMA_VERSION,
};
use tensolyth_mesh::{mesh_quality, MeshQuality};
use tensolyth_model::{
    Fixity, InitialStress, MaterialSpec, Model, PointLoad, SolverSettings, Stage, WaterCondition,
};
use tensolyth_post::{
    gravity_equilibrium_budget, nodal_scalar_field, principal_stresses, spr_stress,
    EquilibriumBudget, ScalarField,
};
use workflow::{show_workflow_bar, WorkflowStatus, WorkflowStep};

/// Frame-level post-processing cache eliminating 60 Hz redundant SPR least-squares,
/// mesh quality scans, and multi-stage equilibrium budget integrations.
#[derive(Default)]
struct PostCache {
    scalar_field: Option<(usize, ScalarField, Vec<f64>, (f64, f64))>,
    spr_by_stage: BTreeMap<usize, Vec<Stress4>>,
    quality: Option<MeshQuality>,
    budgets: Option<Vec<tensolyth_core::Result<EquilibriumBudget>>>,
    outlines: Option<MeshOutlines>,
    cad_geometry: Option<CadGeometry>,
}

impl PostCache {
    fn clear_results(&mut self) {
        self.scalar_field = None;
        self.spr_by_stage.clear();
        self.budgets = None;
    }

    fn clear_all(&mut self) {
        self.clear_results();
        self.quality = None;
        self.outlines = None;
        self.cad_geometry = None;
    }
}

enum WorkerMsg {
    Progress(SolveProgress),
    Done(tensolyth_core::Result<SolveResult>),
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
    /// The drawing as of the last frame, for noticing edits.
    seen_drawing: Drawing,
    mesh_outdated: bool,
    /// Whether `drawing` describes the geometry of `model`, unlike after opening an example.
    mesh_from_drawing: bool,

    model: Option<Model>,
    result: Option<SolveResult>,
    srf_result: Option<SrfResult>,
    selected_stage: usize,
    selected_field: ScalarField,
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
    post_cache: PostCache,
    show_consolidation_win: bool,
    consol_input: ConsolidationInput,
    consol_res: Option<ConsolidationResult>,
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
            seen_drawing: drawing.clone(),
            mesh_outdated: false,
            mesh_from_drawing: true,
            drawing,
            model: default_model,
            result: None,
            srf_result: None,
            selected_stage: 0,
            selected_field: ScalarField::DispMag,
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
        if !self.drawing.same_geometry(&self.seen_drawing) {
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
        self.seen_drawing = document.drawing.clone();
        self.drawing = document.drawing;
        self.model = document.model;
        self.mesh_outdated = document.mesh_outdated;
        self.mesh_from_drawing = document.mesh_from_drawing;
        self.post_cache.clear_all();
        self.invalidate_results();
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
                _ => "seepage",
            };
            let name = self.drawing.add_boundary_group(prefix, picked);
            let scope = self.assign.scope;
            apply_to_boundary(&mut model.stages, &name, self.selected_stage, scope, command);
            self.drawing.prune_boundary_groups(model);
        }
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
        let Some(ref mut model) = self.model else { return };
        let Some(node) = nearest_node(&model.mesh, at) else { return };
        let [fx, fy] = self.cad.point_force;
        let load = PointLoad {
            node,
            at: Some(at),
            fx,
            fy,
        };
        add_point_load(&mut model.stages, &load, self.selected_stage, self.assign.scope);
        if !self.drawing.load_points.contains(&at) {
            self.drawing.load_points.push(at);
        }
        if self.remesh() {
            self.status_text = format!("Point load at ({:.2}, {:.2}).", at[0], at[1]);
        }
    }

    /// Show a tunnel just drawn and generate its stages if asked for.
    fn tunnel_placed(&mut self, tunnel: &PlacedTunnel) {
        self.mode = WorkspaceMode::Cad;
        self.need_fit = true;
        self.status_text = format!("Inserted tunnel '{}' into CAD.", tunnel.name);
        if !self.cad.stages_tunnel() || !self.remesh() {
            return;
        }
        self.take_new_specs();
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
        if let Some(ref model) = self.model {
            self.drawing.prune_load_points(model);
        }
        self.track_history();
        let previous = self.model.as_ref().map(|m| &m.mesh);
        match self.drawing.remesh(self.drawing.element.into(), previous) {
            Ok(mesh) => {
                let q = mesh_quality(&mesh);
                let mut new_model = if let Some(ref old) = self.model {
                    transfer_model(old, mesh)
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
                true
            }
            Err(e) => {
                self.status_text = format!("Mesh failed: {e}");
                self.solve_log.push(self.status_text.clone());
                false
            }
        }
    }

    fn start_solve(&mut self, ctx: &egui::Context) {
        if self.solving {
            return;
        }
        if self.mesh_outdated && !self.drawing.regions.is_empty() {
            self.generate_mesh_from_cad();
            if self.mesh_outdated {
                return;
            }
        }
        let Some(model) = self.model.clone() else {
            return;
        };
        self.solving = true;
        self.invalidate_results();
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
        if self.mesh_outdated && !self.drawing.regions.is_empty() {
            self.generate_mesh_from_cad();
            if self.mesh_outdated {
                return;
            }
        }
        let Some(model) = self.model.clone() else {
            return;
        };
        self.solving = true;
        self.srf_result = None;
        self.cancel_flag = Arc::new(AtomicBool::new(false));
        let cancel = self.cancel_flag.clone();
        let (tx, rx) = mpsc::channel();
        self.rx = Some(rx);
        self.solve_log.push("--- Starting TensoLyth SRF ---".into());
        self.status_text = "Running SRF...".into();
        let ctx_done = ctx.clone();

        std::thread::spawn(move || {
            let res = strength_reduction(&model, &SrfOptions::default(), Some(&cancel));
            let _ = tx.send(WorkerMsg::SrfDone(res));
            ctx_done.request_repaint();
        });
    }

    fn poll_worker(&mut self) {
        let mut finished = false;
        if let Some(ref rx) = self.rx {
            while let Ok(msg) = rx.try_recv() {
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
                                self.mode = WorkspaceMode::MeshAndResults;
                                self.active_step = WorkflowStep::Results;
                            }
                            Err(e) => {
                                self.status_text = format!("Solve error: {e}");
                                self.solve_log.push(self.status_text.clone());
                            }
                        }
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
    }

    fn show_stage_tabs(&mut self, ui: &mut egui::Ui) {
        let Some(ref mut model) = self.model else {
            ui.weak("Stages: generate a mesh first.");
            return;
        };
        self.selected_stage = self
            .selected_stage
            .min(model.stages.len().saturating_sub(1));
        let action = show_stage_tabs(ui, &model.stages, self.selected_stage, !self.solving);
        let Some(action) = action else { return };
        if let (StageAction::Rename(i, name), Some(res)) = (&action, &mut self.result) {
            if let Some(st) = res.stages.get_mut(*i) {
                st.name = name.clone();
            }
        }
        if apply_stage_action(&mut model.stages, &mut self.selected_stage, action) {
            self.invalidate_results();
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

fn colormap_turbo(t: f64) -> egui::Color32 {
    let t = t.clamp(0.0, 1.0);
    let r = (255.0 * (1.5 - (4.0 * t - 3.0).abs()).clamp(0.0, 1.0)) as u8;
    let g = (255.0 * (1.5 - (4.0 * t - 2.0).abs()).clamp(0.0, 1.0)) as u8;
    let b = (255.0 * (1.5 - (4.0 * t - 1.0).abs()).clamp(0.0, 1.0)) as u8;
    egui::Color32::from_rgb(r, g, b)
}

impl eframe::App for TensoLythApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        self.show(ctx);
    }
}

impl TensoLythApp {
    fn show(&mut self, ctx: &egui::Context) {
        self.poll_worker();

        // Keyboard shortcuts (Ctrl+Z Undo, Ctrl+Y Redo, Esc cancel active CAD draft).
        if !self.solving && !ctx.wants_keyboard_input() {
            let (do_undo, do_redo, do_esc) = ctx.input(|i| {
                (
                    i.modifiers.command && i.key_pressed(egui::Key::Z) && !i.modifiers.shift,
                    (i.modifiers.command && i.key_pressed(egui::Key::Y))
                        || (i.modifiers.command && i.modifiers.shift && i.key_pressed(egui::Key::Z)),
                    i.key_pressed(egui::Key::Escape),
                )
            });
            if do_undo {
                self.undo();
            } else if do_redo {
                self.redo();
            } else if do_esc {
                self.cad.draft_pts.clear();
                self.assign.stop();
                self.results_win.picking_query_line = false;
                self.results_win.query_pick_first = None;
            }
        }

        // Top Menu + 8-Step Guided Workflow Bar.
        egui::TopBottomPanel::top("top_bar").show(ctx, |ui| {
            egui::menu::bar(ui, |ui| {
                ui.menu_button("File", |ui| {
                    if ui
                        .add_enabled(!self.solving, egui::Button::new("Open Project (.tlproj / .json)..."))
                        .clicked()
                    {
                        ui.close_menu();
                        if let Some(path) = rfd::FileDialog::new()
                            .add_filter("TensoLyth", &["tlproj", "json"])
                            .pick_file()
                        {
                            let loaded = if path.extension().and_then(|e| e.to_str()) == Some("tlproj") {
                                load_project_bundle(&path)
                            } else {
                                load_model_json(&path).map(|m| ProjectBundle {
                                    schema_version: TLPROJ_SCHEMA_VERSION,
                                    drawing: None,
                                    model: Some(m),
                                    result: None,
                                    srf_result: None,
                                })
                            };
                            match loaded {
                                Ok(bundle) => {
                                    self.post_cache.clear_all();
                                    self.mesh_from_drawing = bundle.drawing.is_some();
                                    if let Some(d) = bundle.drawing {
                                        self.drawing = d;
                                    }
                                    self.mesh_outdated = bundle.model.is_none();
                                    self.model = bundle.model;
                                    self.result = bundle.result;
                                    self.srf_result = bundle.srf_result;
                                    self.selected_stage = self
                                        .result
                                        .as_ref()
                                        .map(|x| x.stages.len().saturating_sub(1))
                                        .unwrap_or(0);
                                    self.mode = if self.model.is_some() {
                                        WorkspaceMode::MeshAndResults
                                    } else {
                                        WorkspaceMode::Cad
                                    };
                                    self.need_fit = true;
                                    self.restart_history();
                                    self.status_text = format!("Opened {}", path.display());
                                }
                                Err(e) => self.status_text = format!("Open failed: {e}"),
                            }
                        }
                    }
                    let can_save_proj = !self.solving
                        && (!self.drawing.regions.is_empty() || self.model.is_some());
                    if ui
                        .add_enabled(can_save_proj, egui::Button::new("Save Project (.tlproj)..."))
                        .clicked()
                    {
                        ui.close_menu();
                        if let Some(path) = rfd::FileDialog::new()
                            .add_filter("TensoLyth Project", &["tlproj"])
                            .save_file()
                        {
                            let bundle = ProjectBundle {
                                schema_version: TLPROJ_SCHEMA_VERSION,
                                drawing: Some(self.drawing.clone()),
                                model: self.model.clone(),
                                result: if self.mesh_outdated {
                                    None
                                } else {
                                    self.result.clone()
                                },
                                srf_result: if self.mesh_outdated {
                                    None
                                } else {
                                    self.srf_result.clone()
                                },
                            };
                            match save_project_bundle(&path, &bundle) {
                                Ok(()) => self.status_text = format!("Saved {}", path.display()),
                                Err(e) => self.status_text = format!("Save failed: {e}"),
                            }
                        }
                    }
                    ui.separator();
                    if ui.button("Import DXF...").clicked() {
                        ui.close_menu();
                        if let Some(path) = rfd::FileDialog::new()
                            .add_filter("DXF", &["dxf"])
                            .pick_file()
                        {
                            match import_dxf(&path, 1.0) {
                                Ok(d) => {
                                    self.drawing = d;
                                    self.mode = WorkspaceMode::Cad;
                                    self.need_fit = true;
                                    self.status_text = format!("Imported DXF {}", path.display());
                                }
                                Err(e) => self.status_text = format!("DXF import failed: {e}"),
                            }
                        }
                    }
                    if ui.button("Export DXF...").clicked() {
                        ui.close_menu();
                        if let Some(path) = rfd::FileDialog::new()
                            .add_filter("DXF", &["dxf"])
                            .save_file()
                        {
                            match export_dxf(&path, &self.drawing) {
                                Ok(()) => self.status_text = format!("Exported DXF {}", path.display()),
                                Err(e) => self.status_text = format!("DXF export failed: {e}"),
                            }
                        }
                    }
                    ui.separator();
                    let can_export =
                        self.model.is_some() && self.result.is_some() && !self.mesh_outdated;
                    if ui
                        .add_enabled(can_export, egui::Button::new("Export VTU (ParaView)..."))
                        .clicked()
                    {
                        ui.close_menu();
                        if let (Some(ref m), Some(ref r), Some(path)) = (
                            &self.model,
                            &self.result,
                            rfd::FileDialog::new().add_filter("VTU", &["vtu"]).save_file(),
                        ) {
                            if let Some(st) = r.stages.get(self.selected_stage) {
                                let _ = export_vtu(&path, &m.mesh, st);
                            }
                        }
                    }
                    if ui
                        .add_enabled(can_export, egui::Button::new("Export Nodes CSV..."))
                        .clicked()
                    {
                        ui.close_menu();
                        if let (Some(ref m), Some(ref r), Some(path)) = (
                            &self.model,
                            &self.result,
                            rfd::FileDialog::new().add_filter("CSV", &["csv"]).save_file(),
                        ) {
                            if let Some(st) = r.stages.get(self.selected_stage) {
                                let _ = export_nodes_csv(&path, &m.mesh, st);
                            }
                        }
                    }
                    if ui
                        .add_enabled(can_export, egui::Button::new("Export Beams CSV..."))
                        .clicked()
                    {
                        ui.close_menu();
                        if let (Some(ref r), Some(path)) = (
                            &self.result,
                            rfd::FileDialog::new().add_filter("CSV", &["csv"]).save_file(),
                        ) {
                            if let Some(st) = r.stages.get(self.selected_stage) {
                                let _ = export_beams_csv(&path, st);
                            }
                        }
                    }
                    if ui
                        .add_enabled(can_export, egui::Button::new("Export HTML Report..."))
                        .clicked()
                    {
                        ui.close_menu();
                        if let (Some(ref m), Some(ref r), Some(path)) = (
                            &self.model,
                            &self.result,
                            rfd::FileDialog::new().add_filter("HTML", &["html"]).save_file(),
                        ) {
                            let _ = export_html_report(&path, m, r);
                        }
                    }
                });

                ui.menu_button("Examples", |ui| {
                    for ex in tensolyth_examples::EXAMPLES {
                        if ui
                            .add_enabled(!self.solving, egui::Button::new(ex.title))
                            .on_hover_text(ex.description)
                            .clicked()
                        {
                            ui.close_menu();
                            match (ex.build)() {
                                Ok(m) => {
                                    self.post_cache.clear_all();
                                    self.model = Some(m);
                                    self.invalidate_results();
                                    self.mesh_outdated = false;
                                    self.mesh_from_drawing = false;
                                    self.selected_stage = 0;
                                    self.mode = WorkspaceMode::MeshAndResults;
                                    self.active_step = WorkflowStep::Solve;
                                    self.need_fit = true;
                                    self.restart_history();
                                    self.status_text = format!("Loaded: {}", ex.title);
                                    self.solve_log.push(self.status_text.clone());
                                }
                                Err(e) => self.status_text = format!("Example error: {e}"),
                            }
                        }
                    }
                });

                ui.menu_button("Model", |ui| {
                    if ui.button("NATM / Circular Tunnel Designer").clicked() {
                        self.cad.show_tunnel_designer = true;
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
                    if ui.button("Structural Forces (N-V-M Charts)").clicked() {
                        self.results_win.show_structures = true;
                        ui.close_menu();
                    }
                    if ui.button("Contact Results, Resultants & History").clicked() {
                        self.results_win.show_contact = true;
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
            if let Some(clicked) = show_workflow_bar(ui, self.active_step, &wf_status) {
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
                        let can_solve =
                            self.model.is_some() || !self.drawing.regions.is_empty();
                        if ui
                            .add_enabled(can_solve, egui::Button::new("Run SRF"))
                            .clicked()
                        {
                            self.start_srf(ctx);
                        }
                        if ui
                            .add_enabled(can_solve, egui::Button::new("Solve"))
                            .clicked()
                        {
                            self.start_solve(ctx);
                        }
                    }
                    if ui
                        .add_enabled(!self.solving, egui::Button::new("Mesh"))
                        .clicked()
                    {
                        self.generate_mesh_from_cad();
                    }
                });
            });
        });

        // Left Project & Display / CAD Explorer Dock.
        egui::SidePanel::left("project_panel")
            .default_width(265.0)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    if ui
                        .selectable_label(self.mode == WorkspaceMode::Cad, "CAD Modeler")
                        .clicked()
                    {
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
                    if !self.cad.draft_pts.is_empty() && ui.button("Finish").clicked() {
                        self.finish_draft();
                    }
                });
                ui.separator();
                let command = match self.model {
                    Some(ref model) => ui
                        .add_enabled_ui(!self.solving, |ui| {
                            show_assign_panel(ui, &mut self.assign, model, cad)
                        })
                        .inner,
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
                    if matches!(self.cad.tool, CadTool::DrawBolt | CadTool::DrawBoltPattern) {
                        self.cad.bolt.show(ui, &self.drawing);
                    }
                    if self.cad.tool == CadTool::DrawBoltPattern {
                        ui.horizontal(|ui| {
                            ui.add(egui::DragValue::new(&mut self.cad.pattern_bolt_len).prefix("L: "));
                            ui.add(egui::DragValue::new(&mut self.cad.pattern_bolt_spacing).prefix("s: "));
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
                    ui.label("CLI Coord (x,y | @dx,dy | @L<deg):");
                    ui.horizontal(|ui| {
                        let resp = ui.add(
                            egui::TextEdit::singleline(&mut self.cad.cli_input)
                                .desired_width(170.0),
                        );
                        if resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter))
                            || ui.button("Go").clicked()
                        {
                            self.cad.submit_cli(&mut self.drawing);
                        }
                    });
                    if !self.cad.cli_error.is_empty() {
                        ui.colored_label(egui::Color32::LIGHT_RED, &self.cad.cli_error);
                    }
                    ui.separator();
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
                    ui.horizontal(|ui| {
                        if ui.button("NATM Tunnel...").clicked() {
                            self.cad.show_tunnel_designer = true;
                        }
                        if ui.button("Lining...").clicked() {
                            self.cad.show_lining_designer = true;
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
                                if let Ok(txt) = serde_json::to_string_pretty(&self.drawing) {
                                    let _ = std::fs::write(&path, txt);
                                    self.status_text = format!("Saved CAD {}", path.display());
                                }
                            }
                        }
                        if ui.button("Load CAD...").clicked() {
                            if let Some(path) = rfd::FileDialog::new()
                                .add_filter("TensoLyth CAD", &["tlcad.json", "json"])
                                .pick_file()
                            {
                                if let Ok(txt) = std::fs::read_to_string(&path) {
                                    if let Ok(d) = serde_json::from_str::<Drawing>(&txt) {
                                        self.drawing = d;
                                        self.need_fit = true;
                                        self.status_text = format!("Loaded CAD {}", path.display());
                                    }
                                }
                            }
                        }
                    });
                    ui.separator();
                    ui.strong("Model Explorer");
                    egui::ScrollArea::vertical().show(ui, |ui| {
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
                        ScalarField::EpsP,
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
                                    ui.selectable_value(&mut self.results_win.diagram_kind, d, d.label());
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
                    ui.checkbox(&mut self.show_mesh_edges, "Show mesh edges");
                    ui.checkbox(&mut self.show_plastic_pts, "Show plastic GPs");
                    ui.checkbox(&mut self.results_win.show_bc_overlays, "Show fixities & loads");
                    ui.checkbox(
                        &mut self.results_win.show_principal_arrows,
                        "Principal stress arrows",
                    );
                }
            });

        // Status Bar + Drafting Aids + Log.
        egui::TopBottomPanel::bottom("status_bar")
            .resizable(true)
            .default_height(88.0)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.strong(&self.status_text);
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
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
                egui::ScrollArea::vertical().stick_to_bottom(true).show(ui, |ui| {
                    for line in &self.solve_log {
                        ui.monospace(line);
                    }
                });
            });

        // Stage tabs between the canvas and the status bar, in every mode.
        egui::TopBottomPanel::bottom("stage_tabs").show(ctx, |ui| self.show_stage_tabs(ui));
        self.refresh_canvas_cache();

        // Central Interactive Canvas.
        egui::CentralPanel::default().show(ctx, |ui| {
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
                        || (self.cad.tool == CadTool::SelectDrag
                            && self.cad.dragging_vertex.is_none())));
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
                if let Some(pos) = pointer.filter(|_| !assigning && !self.solving) {
                    let raw = self.screen_to_world(rect, pos);
                    let snapped = self.cad.snap_point(raw, &self.drawing, self.view_scale);
                    if self.cad.tool == CadTool::SelectDrag {
                        if response.drag_started_by(egui::PointerButton::Primary) {
                            let tol = 10.0 / self.view_scale.max(1e-3);
                            let near = |v: &[f64; 2]| (v[0] - raw[0]).hypot(v[1] - raw[1]) <= tol;
                            let mut hit = None;
                            for (region, r) in self.drawing.regions.iter().enumerate() {
                                if let Some(vertex) = r.vertices.iter().position(near) {
                                    hit = Some(DraggedVertex::Region { region, vertex });
                                    break;
                                }
                            }
                            let stages = self.model.as_ref().map(|m| &m.stages);
                            let stage = stages.and_then(|s| s.get(self.selected_stage));
                            if let Some(WaterCondition::PiezoLine { polyline }) =
                                stage.map(|s| &s.water)
                            {
                                let vertex = polyline.iter().position(near);
                                hit = hit.or(vertex.map(DraggedVertex::Piezo));
                            }
                            self.cad.dragging_vertex = hit;
                        } else if response.dragged_by(egui::PointerButton::Primary) {
                            match self.cad.dragging_vertex {
                                Some(DraggedVertex::Region { region, vertex }) => {
                                    let region = self.drawing.regions.get_mut(region);
                                    let vertices = region.map(|r| &mut r.vertices);
                                    if let Some(v) = vertices.and_then(|v| v.get_mut(vertex)) {
                                        *v = snapped;
                                    }
                                }
                                Some(DraggedVertex::Piezo(vertex)) => {
                                    if let Some(ref mut m) = self.model {
                                        let at = self.selected_stage;
                                        move_piezo_vertex(&mut m.stages, at, vertex, snapped);
                                        self.invalidate_results();
                                    }
                                }
                                None => {}
                            }
                        } else if response.drag_stopped() {
                            self.cad.dragging_vertex = None;
                        }
                    } else if response.clicked_by(egui::PointerButton::Primary) {
                        self.cad.push_point(snapped, &mut self.drawing);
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
                    let pts: Vec<egui::Pos2> = r
                        .vertices
                        .iter()
                        .map(|&p| self.world_to_screen(rect, p))
                        .collect();
                    let stroke_col = if r.hole {
                        egui::Color32::LIGHT_RED
                    } else {
                        egui::Color32::LIGHT_BLUE
                    };
                    painter.add(egui::Shape::closed_line(
                        pts.clone(),
                        egui::Stroke::new(2.0_f32, stroke_col),
                    ));
                    for pt in pts {
                        painter.circle_filled(pt, 3.0_f32, egui::Color32::WHITE);
                    }
                }
                paint_cad_supports(&painter, &self.drawing, model, stage, to_screen);
                // Restraints and loads belong to mesh nodes, so they are only known while the mesh
                // matches the drawing.
                let show_bcs = self.results_win.show_bc_overlays
                    && self.mesh_from_drawing
                    && !self.mesh_outdated;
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
                    let mut pts: Vec<egui::Pos2> = self
                        .cad
                        .draft_pts
                        .iter()
                        .map(|&p| self.world_to_screen(rect, p))
                        .collect();
                    if let Some(hp) = response.hover_pos() {
                        let s = self.cad.snap_point(
                            self.screen_to_world(rect, hp),
                            &self.drawing,
                            self.view_scale,
                        );
                        pts.push(self.world_to_screen(rect, s));
                    }
                    painter.add(egui::Shape::line(
                        pts,
                        egui::Stroke::new(1.8_f32, egui::Color32::from_rgb(255, 190, 80)),
                    ));
                }
            } else if let Some(ref model) = self.model {
                // Interactive Query Line picking on the Results canvas.
                if assigning {
                    // The assignment tool has the mouse.
                } else if self.results_win.picking_query_line && response.clicked_by(egui::PointerButton::Primary) {
                    if let Some(pos) = response.interact_pointer_pos() {
                        let w = self.screen_to_world(rect, pos);
                        if let Some(first) = self.results_win.query_pick_first.take() {
                            self.results_win.query_start = first;
                            self.results_win.query_end = w;
                            self.results_win.picking_query_line = false;
                            self.results_win.show_query = true;
                        } else {
                            self.results_win.query_pick_first = Some(w);
                        }
                    }
                } else if response.double_clicked() {
                    if let Some(pos) = response.interact_pointer_pos() {
                        let w = self.screen_to_world(rect, pos);
                        if let Some((nid, _)) = model.mesh.coords.iter().enumerate().min_by(|(_, a), (_, b)| {
                            (a[0] - w[0])
                                .hypot(a[1] - w[1])
                                .total_cmp(&(b[0] - w[0]).hypot(b[1] - w[1]))
                        }) {
                            self.results_win.queried_node = Some(nid);
                            self.results_win.show_interpret = true;
                        }
                    }
                }

                let stage_opt = self
                    .result
                    .as_ref()
                    .and_then(|r| r.stages.get(self.selected_stage));

                if let Some(st) = stage_opt {
                    let cache_hit = self
                        .post_cache
                        .scalar_field
                        .as_ref()
                        .is_some_and(|(si, f, _, _)| *si == self.selected_stage && *f == self.selected_field);
                    if !cache_hit {
                        let v = match self.selected_field {
                            ScalarField::Sxx
                            | ScalarField::Syy
                            | ScalarField::Szz
                            | ScalarField::Txy
                            | ScalarField::S1
                            | ScalarField::S3
                            | ScalarField::VonMises => {
                                let sigs = self
                                    .post_cache
                                    .spr_by_stage
                                    .entry(self.selected_stage)
                                    .or_insert_with(|| spr_stress(&model.mesh, st));
                                sigs.iter()
                                    .map(|s| {
                                        if !s[0].is_finite() {
                                            return f64::NAN;
                                        }
                                        match self.selected_field {
                                            ScalarField::Sxx => s[0],
                                            ScalarField::Syy => s[1],
                                            ScalarField::Szz => s[2],
                                            ScalarField::Txy => s[3],
                                            ScalarField::S1 => principal_stresses(s).s1,
                                            ScalarField::S3 => principal_stresses(s).s3,
                                            ScalarField::VonMises => principal_stresses(s).von_mises,
                                            _ => f64::NAN,
                                        }
                                    })
                                    .collect()
                            }
                            other => nodal_scalar_field(&model.mesh, st, other),
                        };
                        let mut lo = f64::INFINITY;
                        let mut hi = f64::NEG_INFINITY;
                        for &x in &v {
                            if x.is_finite() {
                                lo = lo.min(x);
                                hi = hi.max(x);
                            }
                        }
                        let range = if lo.is_finite() && hi > lo {
                            (lo, hi)
                        } else {
                            (0.0, 1.0)
                        };
                        self.post_cache.scalar_field =
                            Some((self.selected_stage, self.selected_field, v, range));
                    }
                } else {
                    self.post_cache.scalar_field = None;
                }

                let vals_ref = self
                    .post_cache
                    .scalar_field
                    .as_ref()
                    .map(|(_, _, v, _)| v.as_slice());
                let (vmin, vmax) = self
                    .post_cache
                    .scalar_field
                    .as_ref()
                    .map(|(_, _, _, r)| *r)
                    .unwrap_or((0.0, 1.0));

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

                let stage_cfg = model.stages.get(self.selected_stage);
                for (_, b) in model.mesh.continuum_blocks() {
                    let Some(reg) = b.region else { continue };
                    let active = match stage_opt {
                        Some(st) => st.active_regions.contains(&reg),
                        None => is_active(stage_cfg, reg),
                    };
                    if !active {
                        continue;
                    }
                    let n_corners = corner_count(b.etype);
                    let base_reg_col = region_color(model, stage_cfg, reg);
                    for e in 0..b.ne() {
                        let el = b.elem(e);
                        let pts: Vec<egui::Pos2> =
                            el[..n_corners].iter().map(|&n| node_pos(n)).collect();
                        let fill = if let Some(v) = vals_ref {
                            let mut sum = 0.0;
                            let mut cnt = 0usize;
                            for &n in &el[..n_corners] {
                                if v[n].is_finite() {
                                    sum += v[n];
                                    cnt += 1;
                                }
                            }
                            let avg = if cnt > 0 { sum / (cnt as f64) } else { vmin };
                            colormap_turbo((avg - vmin) / (vmax - vmin))
                        } else {
                            base_reg_col
                        };
                        let stroke = if self.show_mesh_edges {
                            egui::Stroke::new(
                                0.6_f32,
                                egui::Color32::from_rgba_unmultiplied(15, 20, 25, 160),
                            )
                        } else {
                            egui::Stroke::NONE
                        };
                        painter.add(egui::Shape::convex_polygon(pts, fill, stroke));
                    }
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

                if let Some(st) = stage_opt {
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
                        paint_principal_arrows(
                            &painter,
                            model,
                            st,
                            self.deform_scale as f64,
                            |p| self.world_to_screen(rect, p),
                        );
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
                            let nc = if matches!(b.etype, ElemType::Q4 | ElemType::Q8) {
                                4
                            } else {
                                3
                            };
                            for e in 0..b.ne() {
                                let mut has_shear = false;
                                let mut has_tension = false;
                                for g in 0..ngp {
                                    match flags[e * ngp + g] {
                                        PlasticFlag::Elastic => {}
                                        PlasticFlag::Shear => has_shear = true,
                                        PlasticFlag::Tension | PlasticFlag::Apex => {
                                            has_tension = true
                                        }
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
                    // Draw active Query Line overlay when Query window is open.
                    if self.results_win.show_query {
                        painter.line_segment(
                            [
                                self.world_to_screen(rect, self.results_win.query_start),
                                self.world_to_screen(rect, self.results_win.query_end),
                            ],
                            egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(255, 80, 220)),
                        );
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

                // Smooth vertical Turbo colorbar with numeric ticks.
                if vals_ref.is_some() {
                    paint_colorbar(
                        &painter,
                        rect,
                        self.selected_field.label(),
                        vmin,
                        vmax,
                        colormap_turbo,
                    );
                }
            }

            if let (Some(from), Some(to)) =
                (self.assign.window_from, response.interact_pointer_pos())
            {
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
        });

        // Floating Designer & Editor Windows (locked while solving; pre-mutation CAD undo preserved!).
        if !self.solving {
            if let Some(tunnel) =
                show_tunnel_designer_window(ctx, &mut self.cad, &mut self.drawing)
            {
                self.tunnel_placed(&tunnel);
            }
            if let Some(spec) = show_lining_designer_window(ctx, &mut self.cad) {
                if let Some(ref mut m) = self.model {
                    m.liners.insert(spec.name.clone(), spec);
                    self.invalidate_results();
                    self.status_text = "Added composite lining to model.".into();
                }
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
            }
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
        if self.results_win.show_interpret
            && self.results_win.queried_node.is_some()
            && !self.post_cache.spr_by_stage.contains_key(&self.selected_stage)
        {
            if let (Some(ref m), Some(ref r)) = (&self.model, &self.result) {
                if let Some(st) = r.stages.get(self.selected_stage) {
                    self.post_cache
                        .spr_by_stage
                        .insert(self.selected_stage, spr_stress(&m.mesh, st));
                }
            }
        }

        // Results & Diagnostics Windows.
        show_query_window(
            ctx,
            &mut self.results_win,
            self.model.as_ref(),
            self.result.as_ref(),
            self.selected_stage,
            self.selected_field,
        );
        let cur_stage = self
            .result
            .as_ref()
            .and_then(|r| r.stages.get(self.selected_stage));
        show_structures_window(ctx, &mut self.results_win, self.model.as_ref(), cur_stage);
        show_contact_window(
            ctx,
            &mut self.results_win,
            self.model.as_ref(),
            self.result.as_ref(),
            self.selected_stage,
        );
        let cached_spr = self
            .post_cache
            .spr_by_stage
            .get(&self.selected_stage)
            .map(Vec::as_slice);
        show_interpret_window(
            ctx,
            &mut self.results_win,
            self.model.as_ref(),
            self.result.as_ref(),
            &mut self.selected_stage,
            cached_spr,
        );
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
                    if ui.button("Compute Settlement Curve").clicked() {
                        let times: Vec<f64> = (0..=40)
                            .map(|k| 10.0_f64.powf(2.0 + (k as f64) * 0.15))
                            .collect();
                        self.consol_res = run_consolidation(&self.consol_input, &times).ok();
                    }
                    if let Some(ref cr) = self.consol_res {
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
    }
}

fn main() -> eframe::Result<()> {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_title("TensoLyth — 2D Geotechnical FEA")
            .with_inner_size([1340.0, 840.0]),
        ..Default::default()
    };
    eframe::run_native(
        "TensoLyth",
        options,
        Box::new(|_cc| Ok(Box::new(TensoLythApp::default()))),
    )
}

#[cfg(test)]
mod canvas_tests;
