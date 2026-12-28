//! Opening and saving projects, and asking before unsaved work is lost.

use super::*;
use std::path::{Path, PathBuf};

/// What would replace or end the open project.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Leave {
    Close,
    Open,
    Example(usize),
}

#[derive(Default)]
pub struct ProjectFile {
    /// Where `Save` writes to; `None` until the project was saved or opened as `.tlproj`.
    pub path: Option<PathBuf>,
    /// Revision of the history that is in the file.
    saved_revision: u64,
    /// Results solved since the last save.
    pub unsaved_results: bool,
    /// Waiting for the answer whether to save first.
    pub asking: Option<Leave>,
    /// The window may close without asking again.
    closing: bool,
    title: String,
    had_saved_results: bool,
}

impl TensoLythApp {
    pub fn has_unsaved_work(&self) -> bool {
        let results_dropped =
            self.project.had_saved_results && self.result.is_none() && self.srf_result.is_none();
        self.project.unsaved_results
            || results_dropped
            || self.history.revision() != self.project.saved_revision
    }

    /// The open project is now the one at `path`, without changes.
    pub fn mark_saved(&mut self, path: Option<PathBuf>) {
        self.project.path = path;
        self.project.saved_revision = self.history.revision();
        self.project.unsaved_results = false;
        self.project.had_saved_results = self.result.is_some() || self.srf_result.is_some();
    }

    pub(crate) fn project_name(&self) -> String {
        let name = self.project.path.as_ref().and_then(|p| p.file_stem());
        name.map_or("Untitled".into(), |n| n.to_string_lossy().into_owned())
    }

    /// Save to the file of the project, or ask for one. Returns `false` if nothing was saved.
    pub fn save(&mut self) -> bool {
        match self.project.path.clone() {
            Some(path) => self.save_to(&path),
            None => self.save_as(),
        }
    }

    pub fn save_as(&mut self) -> bool {
        let dialog = rfd::FileDialog::new()
            .add_filter("TensoLyth Project", &["tlproj"])
            .set_file_name(format!("{}.tlproj", self.project_name()));
        let Some(mut path) = dialog.save_file() else {
            return false;
        };
        if path.extension().is_none() {
            path.set_extension("tlproj");
        }
        self.save_to(&path)
    }

    pub fn save_to(&mut self, path: &Path) -> bool {
        self.track_history();
        let current = !self.mesh_outdated;
        let bundle = ProjectBundle {
            schema_version: TLPROJ_SCHEMA_VERSION,
            drawing: Some(self.drawing.clone()),
            model: self.model.clone(),
            result: self.result.clone().filter(|_| current),
            srf_result: self.srf_result.clone().filter(|_| current),
            mesh_outdated: self.mesh_outdated,
            drawing_unrelated: !self.mesh_from_drawing,
        };
        match save_project_bundle(path, &bundle) {
            Ok(()) => {
                self.mark_saved(Some(path.to_path_buf()));
                self.status_text = format!("Saved {}", path.display());
                true
            }
            Err(e) => {
                self.status_text = format!("Save failed: {e}");
                false
            }
        }
    }

    pub fn open_from(&mut self, path: &Path) {
        let is_project = path.extension().is_some_and(|e| e.eq_ignore_ascii_case("tlproj"));
        let loaded = if is_project {
            load_project_bundle(path)
        } else {
            load_model_json(path).map(|m| ProjectBundle { model: Some(m), ..Default::default() })
        };
        let bundle = match loaded {
            Ok(bundle) => bundle,
            Err(e) => {
                self.status_text = format!("Open failed: {e}");
                return;
            }
        };
        self.post_cache.clear_all();
        self.contour.custom.clear();
        self.results_win.queried_node = None;
        self.results_win.interpret_playing = false;
        self.results_win.stop_query_pick();
        self.results_win.layers.stop_picking();
        self.results_win.layers.section = None;
        self.results_win.layers.bolt = None;
        self.assign.stop();
        self.mesh_from_drawing = bundle.drawing.is_some() && !bundle.drawing_unrelated;
        self.drawing = bundle.drawing.unwrap_or_else(|| Drawing::new(1.0));
        self.mesh_outdated =
            bundle.model.is_none() || (bundle.mesh_outdated && !bundle.drawing_unrelated);
        self.model = bundle.model;
        self.result = bundle.result;
        self.srf_result = bundle.srf_result;
        self.srf = SrfState::of(self.srf_result.as_ref());
        let model_stages = self.model.as_ref().map_or(0, |m| m.stages.len());
        let res_stages = self.result.as_ref().map_or(model_stages, |r| r.stages.len());
        self.selected_stage = res_stages.min(model_stages).saturating_sub(1);
        self.mode =
            if self.model.is_some() { WorkspaceMode::MeshAndResults } else { WorkspaceMode::Cad };
        self.need_fit = true;
        self.restart_history();
        self.mark_saved(is_project.then(|| path.to_path_buf()));
        self.status_text = format!("Opened {}", path.display());
    }

    pub fn load_example(&mut self, index: usize) {
        let ex = &tensolyth_examples::EXAMPLES[index];
        match (ex.build)() {
            Ok(m) => {
                self.post_cache.clear_all();
                self.contour.custom.clear();
                self.model = Some(m);
                self.invalidate_results();
                self.srf = SrfState::default();
                self.mesh_outdated = false;
                self.mesh_from_drawing = false;
                self.selected_stage = 0;
                self.mode = WorkspaceMode::MeshAndResults;
                self.active_step = WorkflowStep::Solve;
                self.need_fit = true;
                self.restart_history();
                self.mark_saved(None);
                self.status_text = format!("Loaded: {}", ex.title);
                self.solve_log.push(self.status_text.clone());
            }
            Err(e) => self.status_text = format!("Example error: {e}"),
        }
    }

    /// Leave the open project, after asking if there is unsaved work.
    pub fn leave(&mut self, ctx: &egui::Context, to: Leave) {
        self.track_history();
        if self.has_unsaved_work() {
            self.project.asking = Some(to);
        } else {
            self.leave_now(ctx, to);
        }
    }

    fn leave_now(&mut self, ctx: &egui::Context, to: Leave) {
        match to {
            Leave::Close => {
                self.project.closing = true;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
            Leave::Open => {
                let dialog = rfd::FileDialog::new().add_filter("TensoLyth", &["tlproj", "json"]);
                if let Some(path) = dialog.pick_file() {
                    self.open_from(&path);
                }
            }
            Leave::Example(index) => self.load_example(index),
        }
    }

    /// Answer to the question whether to save: yes, no, or `None` to stay.
    pub fn answer_unsaved(&mut self, ctx: &egui::Context, save: Option<bool>) {
        let Some(to) = self.project.asking.take() else { return };
        match save {
            Some(true) if self.save() => self.leave_now(ctx, to),
            Some(false) => self.leave_now(ctx, to),
            _ => {}
        }
    }

    /// Hold back a request to close the window while there is unsaved work.
    pub fn watch_closing(&mut self, ctx: &egui::Context) {
        if self.project.closing || !ctx.input(|i| i.viewport().close_requested()) {
            return;
        }
        self.track_history();
        if self.has_unsaved_work() {
            ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            self.project.asking = Some(Leave::Close);
        }
    }

    pub fn show_unsaved_dialog(&mut self, ctx: &egui::Context) {
        if self.project.asking.is_none() {
            return;
        }
        let mut answer = None;
        let modal = egui::Modal::new(egui::Id::new("unsaved_work")).show(ctx, |ui| {
            ui.set_max_width(360.0);
            ui.heading(format!("Save changes to '{}'?", self.project_name()));
            ui.label("Changes since the last save will be lost otherwise.");
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                for (label, choice) in
                    [("Save", Some(true)), ("Don't save", Some(false)), ("Cancel", None)]
                {
                    if ui.button(label).clicked() {
                        answer = Some(choice);
                    }
                }
            });
        });
        if modal.should_close() {
            answer = answer.or(Some(None));
        }
        if let Some(choice) = answer {
            self.answer_unsaved(ctx, choice);
        }
    }

    /// Name the project in the title bar, with a star while it has unsaved work.
    pub fn update_title(&mut self, ctx: &egui::Context) {
        let star = if self.has_unsaved_work() { "*" } else { "" };
        let title = format!("{}{star} — TensoLyth", self.project_name());
        if title != self.project.title {
            ctx.send_viewport_cmd(egui::ViewportCommand::Title(title.clone()));
            self.project.title = title;
        }
    }
}
