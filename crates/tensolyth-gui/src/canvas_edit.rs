//! Editing the drawing on the canvas: selecting, dragging, and deleting objects, snap marks, and the
//! command line.

use super::*;
use crate::cad_tools::Snapped;
use egui::{Color32, Key, Painter, Pos2, Stroke};
use tensolyth_cad::{CadHandle, CadObject, SnapKind};
use tensolyth_model::StageLoad;

const SELECTED: Color32 = Color32::from_rgb(255, 170, 40);
const SNAP: Color32 = Color32::from_rgb(120, 255, 120);

/// Object picked with the select tool.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Selection {
    pub object: CadObject,
    /// Vertex of a line, which `Delete` takes out instead of the line.
    pub vertex: Option<usize>,
}

/// What is being dragged with the select tool.
pub enum Drag {
    Object {
        handle: CadHandle,
        /// The drawing before the drag. Every position is worked out from it, so that passing over
        /// other objects leaves no traces.
        start: Box<Drawing>,
        /// Point loads moved so far, from old to new positions.
        load_points: Vec<([f64; 2], [f64; 2])>,
    },
    /// Vertex of the selected stage's piezometric line.
    Piezo(usize),
}

pub fn command_line_id() -> egui::Id {
    egui::Id::new("command_line")
}

impl TensoLythApp {
    /// Whether the select tool has the mouse and the `Delete` key.
    fn selecting(&self) -> bool {
        self.mode == WorkspaceMode::Cad
            && self.cad.tool == CadTool::SelectDrag
            && self.assign.tool.is_none()
            && !self.solving
    }

    /// Mouse input of the select tool.
    pub fn edit_on_canvas(&mut self, rect: egui::Rect, response: &egui::Response) {
        if !self.selecting() {
            return;
        }
        if response.drag_stopped_by(egui::PointerButton::Primary) {
            self.drop_dragged();
            return;
        }
        let Some(pos) = response.interact_pointer_pos() else {
            return;
        };
        let at = self.screen_to_world(rect, pos);
        let tolerance = 10.0 / self.view_scale;
        if response.drag_started_by(egui::PointerButton::Primary) {
            let pressed = response.ctx.input(|i| i.pointer.press_origin()).unwrap_or(pos);
            self.start_drag(self.screen_to_world(rect, pressed), tolerance);
        } else if response.dragged_by(egui::PointerButton::Primary) {
            self.drag_to(at);
        } else if response.clicked_by(egui::PointerButton::Primary) {
            self.select_at(at, tolerance);
        }
    }

    fn start_drag(&mut self, at: [f64; 2], tolerance: f64) {
        let selected = self.cad.selected.map(|s| s.object);
        if let Some(handle) = self.drawing.handle_at(at, tolerance, selected) {
            let is_line = matches!(handle.object, CadObject::Line(_));
            self.cad.selected =
                Some(Selection { object: handle.object, vertex: is_line.then_some(handle.point) });
            self.cad.drag = Some(Drag::Object {
                handle,
                start: Box::new(self.drawing.clone()),
                load_points: Vec::new(),
            });
            return;
        }
        let stages = self.model.as_ref().map(|m| &m.stages);
        let stage = stages.and_then(|s| s.get(self.selected_stage));
        if let Some(WaterCondition::PiezoLine { polyline }) = stage.map(|s| &s.water) {
            let near = |v: &[f64; 2]| (v[0] - at[0]).hypot(v[1] - at[1]) <= tolerance;
            self.cad.drag = polyline.iter().position(near).map(Drag::Piezo);
        }
    }

    /// Target of the current drag for a mouse position.
    fn snap_dragged(&self, at: [f64; 2]) -> Option<Snapped> {
        Some(match self.cad.drag.as_ref()? {
            Drag::Object { handle, start, .. } => {
                let from = start.handle_points(handle.object).get(handle.point).copied();
                self.cad.snap_dragged(at, start, self.view_scale, from)
            }
            Drag::Piezo(_) => self.cad.snap_dragged(at, &self.drawing, self.view_scale, None),
        })
    }

    fn drag_to(&mut self, at: [f64; 2]) {
        let Some(to) = self.snap_dragged(at).map(|s| s.at) else {
            return;
        };
        match &mut self.cad.drag {
            Some(Drag::Object { handle, start, load_points }) => {
                match start.move_handle(*handle, to) {
                    Ok(moved) => {
                        self.drawing = moved.drawing;
                        *load_points = moved.load_points;
                    }
                    // It stays at the last possible place.
                    Err(e) => self.status_text = e.to_string(),
                }
            }
            Some(Drag::Piezo(vertex)) => {
                if let Some(ref mut m) = self.model {
                    move_piezo_vertex(&mut m.stages, self.selected_stage, *vertex, to);
                    self.invalidate_results();
                }
            }
            None => {}
        }
    }

    fn drop_dragged(&mut self) {
        let Some(Drag::Object { load_points, .. }) = self.cad.drag.take() else {
            return;
        };
        let Some(ref mut model) = self.model else { return };
        for load in model.stages.iter_mut().flat_map(|s| &mut s.loads) {
            if let StageLoad::Point(p) = load {
                if let Some((_, to)) = load_points.iter().find(|(from, _)| p.at == Some(*from)) {
                    p.at = Some(*to);
                }
            }
        }
    }

    /// Give up the current drag and forget the selection.
    pub fn stop_editing(&mut self) {
        if let Some(Drag::Object { start, .. }) = self.cad.drag.take() {
            self.drawing = *start;
        }
        self.cad.selected = None;
    }

    /// Select what is at a point; clicking there again goes on to the next object below.
    fn select_at(&mut self, at: [f64; 2], tolerance: f64) {
        let found = self.drawing.objects_at(at, tolerance);
        let current = self.cad.selected.and_then(|s| found.iter().position(|&o| o == s.object));
        let next = current.map_or(0, |i| (i + 1) % found.len());
        self.cad.selected = found.get(next).map(|&object| {
            let near = |v: &[f64; 2]| (v[0] - at[0]).hypot(v[1] - at[1]) <= tolerance;
            let is_line = matches!(object, CadObject::Line(_));
            let vertex = self.drawing.handle_points(object).iter().position(near);
            Selection { object, vertex: vertex.filter(|_| is_line) }
        });
        if let Some(s) = self.cad.selected {
            let name = self.drawing.object_name(s.object);
            let part = if s.vertex.is_some() { "a vertex of " } else { "" };
            self.status_text = format!("Selected {part}'{name}'. Delete removes it.");
        }
    }

    pub fn delete_selected(&mut self) {
        if !self.selecting() || self.cad.drag.is_some() {
            return;
        }
        let Some(s) = self.cad.selected.filter(|s| self.drawing.has_object(s.object)) else {
            return;
        };
        let name = self.drawing.object_name(s.object).to_string();
        if let (CadObject::Line(line), Some(vertex)) = (s.object, s.vertex) {
            if self.drawing.remove_line_vertex(line, vertex) {
                self.cad.selected = Some(Selection { vertex: None, ..s });
                self.status_text = format!("Removed a vertex of '{name}'.");
                return;
            }
        }
        self.drawing.remove_object(s.object);
        self.cad.selected = None;
        self.status_text = format!("Deleted '{name}'.");
    }

    /// Draw the selection and the snap mark at the mouse.
    pub fn paint_editing(&self, painter: &Painter, rect: egui::Rect, hover: Option<Pos2>) {
        let to_screen = |p: [f64; 2]| self.world_to_screen(rect, p);
        let selected = self.cad.selected.filter(|s| self.drawing.has_object(s.object));
        if let Some(s) = selected.filter(|_| self.selecting()) {
            let points = self.drawing.handle_points(s.object);
            let mut path: Vec<Pos2> = points.iter().map(|&p| to_screen(p)).collect();
            for (i, &p) in path.iter().enumerate() {
                let size = if s.vertex == Some(i) { 11.0 } else { 7.0 };
                let square = egui::Rect::from_center_size(p, egui::Vec2::splat(size));
                painter.rect_filled(square, 0.0, SELECTED);
            }
            let stroke = Stroke::new(2.5_f32, SELECTED);
            match s.object {
                CadObject::Zone(i) => {
                    let radius = self.drawing.refinement_zones[i].radius * self.view_scale;
                    painter.circle_stroke(path[0], radius as f32, stroke);
                }
                CadObject::Region(_) => {
                    path.extend(path.first().copied());
                    painter.line(path, stroke);
                }
                CadObject::Line(_) | CadObject::Bolt(_) => {
                    painter.line(path, stroke);
                }
            }
        }

        let Some(at) = hover.map(|p| self.screen_to_world(rect, p)) else {
            return;
        };
        let drawing = self.cad.tool != CadTool::SelectDrag && self.assign.tool.is_none();
        let snapped = if drawing && !self.solving {
            Some(self.cad.snap(at, &self.drawing, self.view_scale))
        } else {
            self.snap_dragged(at)
        };
        if let Some(Snapped { at, kind: Some(kind) }) = snapped {
            paint_snap_mark(painter, to_screen(at), kind);
        }
    }

    /// Start typing a command from anywhere: text that no other field takes goes to the command line.
    pub fn catch_typing(&mut self, ctx: &egui::Context) {
        if self.mode != WorkspaceMode::Cad || self.solving || ctx.wants_keyboard_input() {
            return;
        }
        let mut typed = String::new();
        ctx.input_mut(|i| {
            i.events.retain(|e| match e {
                egui::Event::Text(text) => {
                    typed.push_str(text);
                    false
                }
                _ => true,
            });
        });
        if typed.trim().is_empty() {
            return;
        }
        self.cad.cli_input = typed.trim_start().to_string();
        let id = command_line_id();
        let mut state = egui::text_edit::TextEditState::load(ctx, id).unwrap_or_default();
        let end = egui::text::CCursor::new(self.cad.cli_input.chars().count());
        state.cursor.set_char_range(Some(egui::text::CCursorRange::one(end)));
        state.store(ctx, id);
        ctx.memory_mut(|m| m.request_focus(id));
    }

    pub fn show_command_line(&mut self, ui: &mut egui::Ui) {
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            let edit = egui::TextEdit::singleline(&mut self.cad.cli_input)
                .id(command_line_id())
                .hint_text("x,y   @dx,dy   @L<deg   u   c")
                .desired_width(260.0);
            let response = ui.add_enabled(!self.solving, edit).on_hover_text(
                "Coordinates of the next point: absolute, relative, or length and angle.\n\
                 u takes back the last point, c closes the shape, Enter finishes it.\n\
                 Just start typing; there is no need to click here first.",
            );
            if response.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter)) {
                self.run_command();
                if !self.cad.cli_input.is_empty() {
                    // It was not understood; let it be corrected.
                    response.request_focus();
                }
            }
            ui.label("Command:");
            if !self.cad.cli_error.is_empty() {
                ui.colored_label(Color32::LIGHT_RED, &self.cad.cli_error);
            }
        });
    }

    pub fn run_command(&mut self) {
        let command = self.cad.cli_input.trim().to_lowercase();
        match command.as_str() {
            "" => self.finish_draft(),
            "u" | "undo" => {
                self.cad.cli_error = match self.cad.draft_pts.pop() {
                    Some(_) => String::new(),
                    None => "There is no point to take back.".into(),
                };
            }
            "c" | "close" => match self.cad.close_draft() {
                Ok(()) => {
                    self.cad.cli_error.clear();
                    self.finish_draft();
                }
                Err(reason) => self.cad.cli_error = reason.into(),
            },
            _ => {
                self.cad.submit_cli(&mut self.drawing);
                return;
            }
        }
        self.cad.cli_input.clear();
    }
}

/// Mark of an object snap: a square for ends, a triangle for middles, a cross for intersections, a
/// right angle for perpendiculars, and an hourglass for points on an edge.
fn paint_snap_mark(painter: &Painter, at: Pos2, kind: SnapKind) {
    const R: f32 = 6.0;
    let p = |x: f32, y: f32| at + egui::vec2(x * R, y * R);
    let paths: Vec<Vec<Pos2>> = match kind {
        SnapKind::Endpoint => {
            vec![vec![p(-1.0, -1.0), p(1.0, -1.0), p(1.0, 1.0), p(-1.0, 1.0), p(-1.0, -1.0)]]
        }
        SnapKind::Midpoint => vec![vec![p(-1.0, 0.8), p(1.0, 0.8), p(0.0, -1.0), p(-1.0, 0.8)]],
        SnapKind::Intersection => {
            vec![vec![p(-1.0, -1.0), p(1.0, 1.0)], vec![p(-1.0, 1.0), p(1.0, -1.0)]]
        }
        SnapKind::Perpendicular => vec![
            vec![p(-1.0, -1.0), p(-1.0, 1.0), p(1.0, 1.0)],
            vec![p(-1.0, 0.0), p(0.0, 0.0), p(0.0, 1.0)],
        ],
        SnapKind::Nearest => {
            vec![vec![p(-1.0, -1.0), p(1.0, -1.0), p(-1.0, 1.0), p(1.0, 1.0), p(-1.0, -1.0)]]
        }
    };
    for path in paths {
        painter.line(path, Stroke::new(2.0_f32, SNAP));
    }
    let label = at + egui::vec2(R + 4.0, R + 4.0);
    let font = egui::FontId::proportional(11.0);
    painter.text(label, egui::Align2::LEFT_TOP, kind.label(), font, SNAP);
}
