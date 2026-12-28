//! Advanced Post-Processing & Interpret UI:
//! - Filled N-V-M structural diagrams on deformed mesh
//! - In-plane principal stress arrows (s1/s3)
//! - Multi-stage Query Line comparison + CSV export
//! - Independent Interpret window with stage playback animation
//! - Liner N-V-M arc-length charts and the charts of single bolts
//! - Contact Point Results / Resultants / Stage History inspector
//! - Mesh Quality preflight diagnostic window

use crate::result_layers::{show_bolt_chart, show_interface_chart, Layers};
use crate::stage_canvas::{paint_loads, paint_springs, MeshOutlines};
use crate::PostCache;
use egui::Color32;
use egui_plot::{Legend, Line, Plot, PlotPoints, Points};
use tensolyth_core::{Analysis, ElemType, Stress4};
use tensolyth_fem::{SolveResult, StageResult, TimePoint};
use tensolyth_mesh::{mesh_quality, MeshQuality};
use tensolyth_model::{Fixity, Model, Roller};
use tensolyth_post::{
    beam_force_profile, bolt_profiles, compute_contact_resultants, extract_contact_history,
    extract_contact_results, gravity_equilibrium_budget, interface_profiles, principal_stresses,
    spr_stress, EquilibriumBudget, ScalarField, StressSign,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DiagramKind {
    None,
    AxialN,
    ShearV,
    MomentM,
}

impl DiagramKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::None => "Off",
            Self::AxialN => "Axial N",
            Self::ShearV => "Shear V",
            Self::MomentM => "Moment M",
        }
    }
}

/// Name of a field with the sign convention it is shown in.
pub fn field_label(field: ScalarField, sign: StressSign) -> String {
    match sign.note(field) {
        "" => field.label().to_string(),
        note => format!("{} ({note})", field.label()),
    }
}

/// What clicks on the results canvas do for the query line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QueryPick {
    Off,
    /// Each click adds a corner; a double click or Enter ends the line.
    Line,
    /// A click takes the outline of the nearest excavation.
    Outline,
}

pub struct ResultsWindows {
    pub show_query: bool,
    pub show_structures: bool,
    pub show_contact: bool,
    pub show_interpret: bool,
    pub show_mesh_quality: bool,
    pub show_balance_audit: bool,
    pub show_motion: bool,
    /// Watched point and which of its values is plotted.
    pub motion: (String, usize),

    pub diagram_kind: DiagramKind,
    pub diagram_scale: f32,
    pub show_principal_arrows: bool,
    pub layers: Layers,
    pub stress_sign: StressSign,

    /// Corners of the query line.
    pub query: Vec<[f64; 2]>,
    pub query_all_stages: bool,
    pub query_pick: QueryPick,
    /// Corners picked so far.
    pub query_draft: Vec<[f64; 2]>,
    pub query_error: String,
    /// Why the last export of contact results failed.
    pub export_error: Option<String>,
    pub data_tips: bool,

    pub show_bc_overlays: bool,
    pub interpret_playing: bool,
    pub interpret_timer: f64,

    pub queried_node: Option<usize>,
}

impl Default for ResultsWindows {
    fn default() -> Self {
        Self {
            show_query: false,
            show_structures: false,
            show_contact: false,
            show_interpret: false,
            show_mesh_quality: false,
            show_balance_audit: false,
            show_motion: false,
            motion: (String::new(), 0),
            diagram_kind: DiagramKind::MomentM,
            diagram_scale: 0.01,
            show_principal_arrows: false,
            layers: Layers::default(),
            stress_sign: StressSign::default(),
            query: vec![[0.0, 5.0], [20.0, 5.0]],
            query_all_stages: true,
            query_pick: QueryPick::Off,
            query_draft: Vec::new(),
            query_error: String::new(),
            export_error: None,
            data_tips: true,
            show_bc_overlays: true,
            interpret_playing: false,
            interpret_timer: 0.0,
            queried_node: None,
        }
    }
}

impl ResultsWindows {
    pub fn stop_query_pick(&mut self) {
        self.query_pick = QueryPick::Off;
        self.query_draft.clear();
    }

    /// Take the corners picked so far as the query line, if they make one.
    pub fn finish_query(&mut self) {
        let mut line = std::mem::take(&mut self.query_draft);
        line.dedup();
        if line.len() > 1 {
            self.query = line;
            self.show_query = true;
        }
        self.stop_query_pick();
    }

    /// Take the outline nearest to a place as the query line.
    pub fn pick_outline(&mut self, outlines: Vec<Vec<[f64; 2]>>, at: [f64; 2]) {
        let to_part = |w: &[[f64; 2]]| {
            let d = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
            let from = [at[0] - w[0][0], at[1] - w[0][1]];
            let t = (from[0] * d[0] + from[1] * d[1]) / (d[0] * d[0] + d[1] * d[1]).max(1e-30);
            let t = t.clamp(0.0, 1.0);
            (from[0] - t * d[0]).hypot(from[1] - t * d[1])
        };
        let distance = |l: &Vec<[f64; 2]>| l.windows(2).map(to_part).fold(f64::INFINITY, f64::min);
        let nearest = outlines.into_iter().min_by(|a, b| distance(a).total_cmp(&distance(b)));
        if let Some(line) = nearest {
            self.query = line;
            self.show_query = true;
            self.stop_query_pick();
        }
    }
}

/// Draw filled N-V-M structural diagrams directly onto the viewport painter.
pub fn paint_beam_diagrams(
    painter: &egui::Painter,
    model: &Model,
    stage: &StageResult,
    kind: DiagramKind,
    scale: f64,
    deform_scale: f64,
    world_to_screen: impl Fn([f64; 2]) -> egui::Pos2,
) {
    if kind == DiagramKind::None {
        return;
    }
    let comp = match kind {
        DiagramKind::AxialN => 0,
        DiagramKind::ShearV => 1,
        DiagramKind::MomentM => 2,
        DiagramKind::None => return,
    };
    let fill_col = match kind {
        DiagramKind::AxialN => Color32::from_rgba_unmultiplied(80, 180, 255, 110),
        DiagramKind::ShearV => Color32::from_rgba_unmultiplied(100, 230, 140, 110),
        DiagramKind::MomentM => Color32::from_rgba_unmultiplied(255, 150, 70, 120),
        DiagramKind::None => Color32::TRANSPARENT,
    };
    let stroke_col = Color32::from_rgb(255, 220, 120);

    for (_, b) in model.mesh.structural_blocks() {
        if b.etype != ElemType::Beam2 {
            continue;
        }
        let Some(ref tag) = b.tag else { continue };
        let Some(forces) = stage.beams.get(tag) else {
            continue;
        };
        for (e, f) in forces.iter().enumerate() {
            let el = b.elem(e);
            let mut p0 = model.mesh.coords[el[0]];
            let mut p1 = model.mesh.coords[el[1]];
            if stage.u[el[0]][0].is_finite() && stage.u[el[0]][1].is_finite() {
                p0[0] += stage.u[el[0]][0] * deform_scale;
                p0[1] += stage.u[el[0]][1] * deform_scale;
            }
            if stage.u[el[1]][0].is_finite() && stage.u[el[1]][1].is_finite() {
                p1[0] += stage.u[el[1]][0] * deform_scale;
                p1[1] += stage.u[el[1]][1] * deform_scale;
            }
            let dx = p1[0] - p0[0];
            let dy = p1[1] - p0[1];
            let l = dx.hypot(dy);
            if !l.is_finite() || l < 1e-12 {
                continue;
            }
            let nx = -dy / l;
            let ny = dx / l;
            let v0 = f[0][comp] * scale;
            let v1 = f[1][comp] * scale;
            if !v0.is_finite() || !v1.is_finite() {
                continue;
            }
            let q0 = [p0[0] + nx * v0, p0[1] + ny * v0];
            let q1 = [p1[0] + nx * v1, p1[1] + ny * v1];
            let stroke = egui::Stroke::new(1.2_f32, stroke_col);
            if v0 * v1 < 0.0 {
                let t = v0 / (v0 - v1);
                let zero = [p0[0] + t * dx, p0[1] + t * dy];
                let z = world_to_screen(zero);
                painter.add(egui::Shape::convex_polygon(
                    vec![world_to_screen(p0), z, world_to_screen(q0)],
                    fill_col,
                    stroke,
                ));
                painter.add(egui::Shape::convex_polygon(
                    vec![z, world_to_screen(p1), world_to_screen(q1)],
                    fill_col,
                    stroke,
                ));
            } else {
                let poly = vec![
                    world_to_screen(p0),
                    world_to_screen(p1),
                    world_to_screen(q1),
                    world_to_screen(q0),
                ];
                painter.add(egui::Shape::convex_polygon(poly, fill_col, stroke));
            }
        }
    }
}

/// Draw in-plane principal stress arrows (s1/s3) at deformed element centroids.
pub fn paint_principal_arrows(
    painter: &egui::Painter,
    model: &Model,
    stage: &StageResult,
    deform_scale: f64,
    world_to_screen: impl Fn([f64; 2]) -> egui::Pos2,
) {
    let mut max_s = 0.0_f64;
    for sig_b in &stage.stress {
        for s in sig_b {
            let pr = principal_stresses(s);
            max_s = max_s.max(pr.s1_inplane.abs()).max(pr.s3_inplane.abs());
        }
    }
    if max_s <= 1e-12 {
        return;
    }

    for (bi, b) in model.mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !stage.active_regions.contains(&reg) {
            continue;
        }
        let sig_b = &stage.stress[bi];
        if b.ne() == 0 || sig_b.is_empty() {
            continue;
        }
        let ngp = sig_b.len() / b.ne();
        let nc = if matches!(b.etype, ElemType::Q4 | ElemType::Q8) { 4 } else { 3 };
        let stride = (b.ne() / 400).max(1);

        for e in (0..b.ne()).step_by(stride) {
            let el = b.elem(e);
            let mut cx = 0.0;
            let mut cy = 0.0;
            for &n in &el[..nc] {
                let mut pt = model.mesh.coords[n];
                let u = stage.u[n];
                if u[0].is_finite() && u[1].is_finite() {
                    pt[0] += u[0] * deform_scale;
                    pt[1] += u[1] * deform_scale;
                }
                cx += pt[0];
                cy += pt[1];
            }
            let center = world_to_screen([cx / nc as f64, cy / nc as f64]);
            let mut mean = [0.0; 4];
            for g in 0..ngp {
                let s = sig_b[e * ngp + g];
                for k in 0..4 {
                    mean[k] += s[k];
                }
            }
            for v in &mut mean {
                *v /= ngp as f64;
            }
            let pr = principal_stresses(&mean);
            let ang = pr.angle_s1;
            let draw_pair = |val: f64, theta: f64| {
                if !val.is_finite() || val.abs() <= 1e-12 * max_s {
                    return;
                }
                let len = (14.0 * (val.abs() / max_s)).max(3.0) as f32;
                let dir = egui::vec2(theta.cos() as f32, -(theta.sin() as f32)) * len;
                let col = if val > 0.0 {
                    Color32::from_rgb(255, 90, 90) // tension = red
                } else {
                    Color32::from_rgb(90, 210, 255) // compression = cyan
                };
                painter.line_segment([center - dir, center + dir], egui::Stroke::new(1.3_f32, col));
            };
            draw_pair(pr.s1_inplane, ang);
            draw_pair(pr.s3_inplane, ang + std::f64::consts::FRAC_PI_2);
        }
    }
}

/// Multi-stage Query Line comparison window + CSV export.
pub fn show_query_window(
    ctx: &egui::Context,
    rw: &mut ResultsWindows,
    cache: &mut PostCache,
    model: Option<&Model>,
    result: Option<&SolveResult>,
    selected_stage: usize,
    field: ScalarField,
) {
    if !rw.show_query {
        return;
    }
    let mut open = rw.show_query;
    let (source, factor) = rw.stress_sign.source(field);
    let label = field_label(field, rw.stress_sign);
    egui::Window::new("Query Line Profile (Multi-Stage)")
        .open(&mut open)
        .default_size([480.0, 340.0])
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                let mut pick = |ui: &mut egui::Ui, mode, text: &str, hint: &str| {
                    let mut on = rw.query_pick == mode;
                    if ui.toggle_value(&mut on, text).on_hover_text(hint).clicked() {
                        rw.stop_query_pick();
                        rw.query_pick = if on { mode } else { QueryPick::Off };
                    }
                };
                pick(
                    ui,
                    QueryPick::Line,
                    "Pick Line",
                    "Click the corners; double-click or Enter ends the line",
                );
                pick(
                    ui,
                    QueryPick::Outline,
                    "Pick Excavation",
                    "Click near an excavation or tunnel to follow its outline",
                );
                ui.checkbox(&mut rw.query_all_stages, "Overlay all stages");
            });
            egui::CollapsingHeader::new(format!("Corners ({})", rw.query.len())).show(ui, |ui| {
                egui::ScrollArea::vertical().max_height(140.0).show(ui, |ui| {
                    let mut removed = None;
                    let several = rw.query.len() > 2;
                    for (i, p) in rw.query.iter_mut().enumerate() {
                        ui.horizontal(|ui| {
                            ui.add(egui::DragValue::new(&mut p[0]).speed(0.1).prefix("x: "));
                            ui.add(egui::DragValue::new(&mut p[1]).speed(0.1).prefix("y: "));
                            if several && ui.small_button("Remove").clicked() {
                                removed = Some(i);
                            }
                        });
                    }
                    removed.map(|i| rw.query.remove(i));
                });
                if ui.small_button("Add Corner").clicked() {
                    rw.query.extend(rw.query.last().copied().map(|p| [p[0] + 1.0, p[1]]));
                }
            });
            let (Some(m), Some(r)) = (model, result) else {
                ui.label("Solve a model to inspect Query Line profiles.");
                return;
            };
            if r.stages.is_empty() {
                return;
            }
            let selected = selected_stage.min(r.stages.len() - 1);
            let stages: Vec<usize> =
                if rw.query_all_stages { (0..r.stages.len()).collect() } else { vec![selected] };
            let profiles = cache.profiles(&m.mesh, &r.stages, &stages, source, &rw.query);
            if ui.button("Export CSV...").clicked() {
                let shown = stages.iter().position(|&i| i == selected);
                let dialog = rfd::FileDialog::new().add_filter("CSV", &["csv"]);
                if let (Some(k), Some(path)) = (shown, dialog.save_file()) {
                    let mut profile = profiles[k].clone();
                    profile.values.iter_mut().for_each(|v| *v *= factor);
                    if let Err(e) = tensolyth_io::export_query_profile_csv(&path, &profile, &label)
                    {
                        rw.query_error = e.to_string();
                    } else {
                        rw.query_error.clear();
                    }
                }
            }
            if !rw.query_error.is_empty() {
                ui.colored_label(Color32::LIGHT_RED, &rw.query_error);
            }
            Plot::new("multi_query_plot")
                .legend(Legend::default())
                .x_axis_label("Distance along the line [m]")
                .y_axis_label(label.as_str())
                .height(220.0)
                .show(ui, |plot_ui| {
                    for (&si, profile) in stages.iter().zip(profiles) {
                        let name = format!("{}. {}", si + 1, r.stages[si].name);
                        // Ground that is not there leaves a gap in the line.
                        let points: PlotPoints = profile
                            .s
                            .iter()
                            .zip(&profile.values)
                            .map(|(&s, &v)| [s, v * factor])
                            .collect();
                        plot_ui.line(Line::new(points).name(name));
                    }
                });
        });
    rw.show_query = open;
}

/// Liner N-V-M arc-length chart + Bolt axial force window.
pub fn show_structures_window(
    ctx: &egui::Context,
    rw: &mut ResultsWindows,
    model: Option<&Model>,
    stage: Option<&StageResult>,
) {
    if !rw.show_structures {
        return;
    }
    let mut open = rw.show_structures;
    egui::Window::new("Structural Forces (N-V-M Charts & Bolts)")
        .open(&mut open)
        .default_size([500.0, 380.0])
        .show(ctx, |ui| {
            let (Some(m), Some(st)) = (model, stage) else {
                ui.label("No solved results.");
                return;
            };
            if st.beams.is_empty() && st.bars.is_empty() && st.springs.is_empty() {
                ui.label("No active structural elements in this stage.");
                return;
            }
            for tag in st.beams.keys() {
                if let Some(prof) = beam_force_profile(&m.mesh, st, tag) {
                    ui.strong(format!("Liner '{tag}'"));
                    Plot::new(format!("beam_plot_{tag}"))
                        .legend(Legend::default())
                        .height(180.0)
                        .show(ui, |plot_ui| {
                            let n_pts: PlotPoints =
                                prof.s.iter().zip(&prof.axial_n).map(|(&s, &v)| [s, v]).collect();
                            let v_pts: PlotPoints =
                                prof.s.iter().zip(&prof.shear_v).map(|(&s, &v)| [s, v]).collect();
                            let m_pts: PlotPoints =
                                prof.s.iter().zip(&prof.moment_m).map(|(&s, &v)| [s, v]).collect();
                            plot_ui.line(Line::new(n_pts).name("N [kN/m]"));
                            plot_ui.line(Line::new(v_pts).name("V [kN/m]"));
                            plot_ui.line(Line::new(m_pts).name("M [kNm/m]"));
                        });
                }
            }
            for (tag, ends) in &st.beam_plastic {
                let largest = ends.iter().flatten().map(|r| r.abs()).fold(0.0, f64::max);
                if largest > 0.0 {
                    let text = format!(
                        "'{tag}' yields: largest hinge rotation {:.2} mrad",
                        1000.0 * largest
                    );
                    ui.colored_label(Color32::LIGHT_RED, text);
                }
            }
            let per =
                if m.analysis == tensolyth_core::Analysis::Axisymmetric { "rad" } else { "m" };
            for (name, [fx, fy]) in &st.springs {
                ui.label(format!(
                    "Spring '{name}' on the model: Fx = {fx:.1}, Fy = {fy:.1} kN/{per}"
                ));
            }
            show_bolt_chart(ui, &mut rw.layers, &bolt_profiles(m, st));
        });
    rw.show_structures = open;
}

/// Motion of the watched points in a dynamic stage.
pub fn show_motion_window(
    ctx: &egui::Context,
    rw: &mut ResultsWindows,
    stage: Option<&StageResult>,
) {
    const VALUES: [&str; 6] =
        ["ux [m]", "uy [m]", "vx [m/s]", "vy [m/s]", "ax [m/s2]", "ay [m/s2]"];
    if !rw.show_motion {
        return;
    }
    let mut open = rw.show_motion;
    egui::Window::new("Motion of a Dynamic Stage")
        .open(&mut open)
        .default_size([520.0, 300.0])
        .show(ctx, |ui| {
            let Some(motion) = stage.and_then(|s| s.dynamic.as_ref()) else {
                ui.label("The selected stage has no solved shaking.");
                return;
            };
            let peak = motion.peak_acceleration.iter().copied().fold(0.0, f64::max);
            ui.label(format!("Largest acceleration in the model: {peak:.2} m/s2"));
            let (picked, k) = &mut rw.motion;
            if !motion.points.contains_key(picked) {
                let Some(first) = motion.points.keys().next() else {
                    ui.label("Add watched points to the stage to see how they move.");
                    return;
                };
                picked.clone_from(first);
            }
            ui.horizontal(|ui| {
                egui::ComboBox::from_id_salt("watched").selected_text(picked.as_str()).show_ui(
                    ui,
                    |ui| {
                        for name in motion.points.keys() {
                            ui.selectable_value(picked, name.clone(), name);
                        }
                    },
                );
                for (i, name) in VALUES.iter().enumerate() {
                    ui.selectable_value(k, i, *name);
                }
            });
            Plot::new("motion")
                .x_axis_label("Time [s]")
                .y_axis_label(VALUES[*k])
                .height(220.0)
                .show(ui, |plot| {
                    let points: PlotPoints = motion
                        .time
                        .iter()
                        .zip(&motion.points[picked])
                        .map(|(&t, m)| [t, m[*k]])
                        .collect();
                    plot.line(Line::new(points).name(VALUES[*k]));
                });
            ui.weak("Accelerations are absolute, displacements relative to a rigid base.");
        });
    rw.show_motion = open;
}

/// Contact Point Results, Resultants, and Stage History Inspector.
pub fn show_contact_window(
    ctx: &egui::Context,
    rw: &mut ResultsWindows,
    model: Option<&Model>,
    result: Option<&SolveResult>,
    selected_stage: usize,
) {
    if !rw.show_contact {
        return;
    }
    let mut open = rw.show_contact;
    egui::Window::new("Contact Results, Resultants & History")
        .open(&mut open)
        .default_size([560.0, 380.0])
        .show(ctx, |ui| {
            let (Some(m), Some(r)) = (model, result) else {
                ui.label("No solved results.");
                return;
            };
            let Some(st) = r.stages.get(selected_stage) else {
                return;
            };
            let res = compute_contact_resultants(m, st);
            if res.is_empty() {
                ui.label("No active interfaces in this stage.");
                return;
            }
            ui.horizontal(|ui| {
                if ui.button("Export Points CSV...").clicked() {
                    if let Some(path) = rfd::FileDialog::new()
                        .add_filter("CSV", &["csv"])
                        .save_file()
                    {
                        rw.export_error = tensolyth_io::export_contact_points_csv(&path, &m.mesh, st).err().map(|e| e.to_string());
                    }
                }
                if ui.button("Export History CSV...").clicked() {
                    if let Some(path) = rfd::FileDialog::new()
                        .add_filter("CSV", &["csv"])
                        .save_file()
                    {
                        rw.export_error = tensolyth_io::export_contact_history_csv(&path, m, r).err().map(|e| e.to_string());
                    }
                }
                if ui.button("Export Audit JSON...").clicked() {
                    if let Some(path) = rfd::FileDialog::new()
                        .add_filter("JSON", &["json"])
                        .save_file()
                    {
                        rw.export_error = tensolyth_io::export_contact_audit_json(&path, m, st).err().map(|e| e.to_string());
                    }
                }
            });
            if let Some(e) = &rw.export_error {
                ui.colored_label(Color32::LIGHT_RED, format!("The file was not saved: {e}"));
            }
            show_interface_chart(ui, &mut rw.layers, &interface_profiles(&m.mesh, st));
            ui.separator();
            ui.strong("Interface Resultants (Current Stage)").on_hover_text(
                "Force of the effective tractions on face 1, without the water in the joint",
            );
            let per = if m.analysis == Analysis::Axisymmetric { "rad" } else { "m" };
            for cr in &res {
                ui.monospace(format!(
                    "{}: closed={} open={} slip={} | p_max={:.2} kPa, gap_max={:.3e} m | F=({:.2}, {:.2}) kN/{per}, M0={:.2}",
                    cr.tag,
                    cr.closed_count,
                    cr.open_count,
                    cr.slip_count,
                    cr.max_pressure,
                    cr.max_gap,
                    cr.force[0],
                    cr.force[1],
                    cr.moment_origin
                ));
            }
            ui.separator();
            ui.strong("Stage Contact History");
            for h in extract_contact_history(m, r) {
                ui.monospace(format!(
                    "S{} '{}' [{}]: closed={} open={} p_max={:.2} Fy={:.2}",
                    h.stage_index + 1,
                    h.stage_name,
                    h.tag,
                    h.closed_count,
                    h.open_count,
                    h.max_pressure,
                    h.fy_resultant
                ));
            }
            ui.separator();
            ui.strong("Contact Points (First 50)");
            egui::ScrollArea::vertical().max_height(150.0).show(ui, |ui| {
                for row in extract_contact_results(&m.mesh, st).iter().take(50) {
                    ui.monospace(format!(
                        "{} e{} p{} ({:.2},{:.2}): p={:.2} tau={:.2} gap={:.2e} [{}]",
                        row.tag,
                        row.elem,
                        row.point,
                        row.coord[0],
                        row.coord[1],
                        row.pressure,
                        row.shear,
                        row.gap,
                        row.status
                    ));
                }
            });
        });
    rw.show_contact = open;
}

/// A value at the queried node from stage to stage, with the selected one marked.
fn show_history(ui: &mut egui::Ui, label: &str, values: &[f64], selected: usize) {
    const LINE: Color32 = Color32::from_rgb(0x33, 0x8c, 0xed);
    let at = |i: usize| [(i + 1) as f64, values[i]];
    ui.separator();
    ui.strong("Stage history");
    Plot::new("stage_history")
        .height(170.0)
        .x_axis_label("Stage")
        .y_axis_label(label.to_owned())
        .x_grid_spacer(egui_plot::uniform_grid_spacer(|_| [1.0, 5.0, 10.0]))
        .show(ui, |plot| {
            let line: PlotPoints = (0..values.len()).map(at).collect();
            plot.line(Line::new(line).color(LINE).width(2.0_f32));
            let dots: Vec<_> = (0..values.len()).map(at).filter(|p| p[1].is_finite()).collect();
            plot.points(Points::new(PlotPoints::from(dots)).color(LINE).radius(3.5_f32));
            if values.get(selected).is_some_and(|v| v.is_finite()) {
                let mark = Points::new(PlotPoints::from(vec![at(selected)]));
                plot.points(mark.color(Color32::WHITE).radius(5.0_f32).filled(false));
            }
        });
    ui.weak("Choose the value under Display Options. Displacements start again where a stage resets them.");
}

/// Displacement and excess pore pressure during a stage that takes time.
fn show_course(ui: &mut egui::Ui, points: &[TimePoint]) {
    const LINE: Color32 = Color32::from_rgb(0x33, 0x8c, 0xed);
    ui.separator();
    ui.strong("Course of the stage");
    type Value = fn(&TimePoint) -> f64;
    let charts: [(&str, Value); 2] = [
        ("Largest |u| [mm]", |t| 1000.0 * t.max_disp),
        ("Largest excess pore pressure [kPa]", |t| t.max_excess),
    ];
    for (label, value) in charts {
        ui.label(label);
        Plot::new(label).height(120.0).x_axis_label("Time in the stage [days]").show(ui, |plot| {
            let line: PlotPoints = points.iter().map(|t| [t.time / 86_400.0, value(t)]).collect();
            plot.line(Line::new(line).color(LINE).width(2.0_f32));
        });
    }
}

/// Independent RS2-style Interpret playback & node query window (uses cached SPR stresses!).
pub fn show_interpret_window(
    ctx: &egui::Context,
    rw: &mut ResultsWindows,
    model: Option<&Model>,
    result: Option<&SolveResult>,
    selected_stage: &mut usize,
    cached_spr: Option<&[Stress4]>,
    history: Option<(&str, &[f64])>,
) {
    if !rw.show_interpret {
        return;
    }
    let mut open = rw.show_interpret;
    egui::Window::new("Interpret — Stage Playback & Node Inspector")
        .open(&mut open)
        .default_width(360.0)
        .show(ctx, |ui| {
            let (Some(m), Some(r)) = (model, result) else {
                ui.label("No solved results.");
                return;
            };
            if r.stages.is_empty() {
                return;
            }
            let stage_before = *selected_stage;
            ui.horizontal(|ui| {
                if ui.button(if rw.interpret_playing { "Pause" } else { "Play Stages" }).clicked() {
                    rw.interpret_playing = !rw.interpret_playing;
                }
                if ui.button("Prev").clicked() && *selected_stage > 0 {
                    *selected_stage -= 1;
                }
                if ui.button("Next").clicked() && *selected_stage + 1 < r.stages.len() {
                    *selected_stage += 1;
                }
            });
            if rw.interpret_playing && r.stages.len() > 1 {
                rw.interpret_timer += ui.input(|i| i.unstable_dt as f64);
                if rw.interpret_timer >= 0.8 {
                    rw.interpret_timer = 0.0;
                    *selected_stage = (*selected_stage + 1) % r.stages.len();
                }
                ctx.request_repaint();
            }
            if let Some(st) = r.stages.get(*selected_stage) {
                ui.strong(format!("Stage {}: {}", *selected_stage + 1, st.name));
                ui.label(format!("Steps: {}, Iterations: {}", st.steps, st.iterations));
                if !st.time_steps.is_empty() {
                    show_course(ui, &st.time_steps);
                }
                if let Some(nid) = rw.queried_node {
                    if nid < m.mesh.nn() {
                        let c = m.mesh.coords[nid];
                        let u = st.u[nid];
                        let fallback_sigs;
                        let sigs = match cached_spr.filter(|_| *selected_stage == stage_before) {
                            Some(cs) if cs.len() == m.mesh.nn() => cs,
                            _ => {
                                fallback_sigs = spr_stress(&m.mesh, st);
                                &fallback_sigs
                            }
                        };
                        let s = sigs[nid];
                        let shown = |field| {
                            let (source, factor) = rw.stress_sign.source(field);
                            source.of_stress(&s).map_or(f64::NAN, |v| v * factor)
                        };
                        ui.separator();
                        ui.strong(format!("Queried Node #{nid} ({:.3}, {:.3})", c[0], c[1]));
                        ui.monospace(format!("u = ({:.4e}, {:.4e}) m", u[0], u[1]));
                        ui.monospace(format!(
                            "sig = [{:.2}, {:.2}, {:.2}, {:.2}] kPa",
                            shown(ScalarField::Sxx),
                            shown(ScalarField::Syy),
                            shown(ScalarField::Szz),
                            shown(ScalarField::Txy)
                        ));
                        ui.monospace(format!(
                            "s1={:.2}, s3={:.2}, q={:.2} kPa",
                            shown(ScalarField::S1),
                            shown(ScalarField::S3),
                            shown(ScalarField::VonMises)
                        ));
                        ui.weak(format!("Stresses: {}", rw.stress_sign.note(ScalarField::S1)));
                        if let Some((label, values)) = history.filter(|h| h.1.len() > 1) {
                            show_history(ui, label, values, *selected_stage);
                        }
                    }
                } else {
                    ui.weak("Double-click any node on the mesh canvas to inspect it here.");
                }
            }
        });
    rw.show_interpret = open;
}

/// Mesh Quality preflight diagnostic window (uses cached quality report!).
pub fn show_mesh_quality_window(
    ctx: &egui::Context,
    rw: &mut ResultsWindows,
    model: Option<&Model>,
    cached_quality: Option<&MeshQuality>,
) {
    if !rw.show_mesh_quality {
        return;
    }
    let mut open = rw.show_mesh_quality;
    egui::Window::new("Mesh Quality Diagnostics").open(&mut open).show(ctx, |ui| {
        if let Some(m) = model {
            let fallback_q;
            let q = match cached_quality {
                Some(cq) => cq,
                None => {
                    fallback_q = mesh_quality(&m.mesh);
                    &fallback_q
                }
            };
            ui.monospace(format!("Nodes:              {}", q.num_nodes));
            ui.monospace(format!("Continuum Elements: {}", q.num_continuum_elements));
            ui.monospace(format!("Min Angle:          {:.2} deg", q.min_angle_deg));
            ui.monospace(format!("Max Angle:          {:.2} deg", q.max_angle_deg));
            ui.monospace(format!("Min Area:           {:.4e} m2", q.min_area));
            ui.monospace(format!("Max Aspect Ratio:   {:.2}", q.max_aspect_ratio));
            ui.monospace(format!("Min Jacobian Ratio: {:.2}", q.min_jacobian_ratio))
                .on_hover_text("Least over greatest Jacobian in an element; 1 is undistorted");
            ui.monospace(format!("Invalid Elements:   {}", q.invalid_elements));
        } else {
            ui.label("No active mesh.");
        }
    });
    rw.show_mesh_quality = open;
}

/// Draw fixity symbols (pinned triangles / rollers) and stage loads on the (deformed) mesh canvas,
/// leaving out those on excavated ground.
pub fn paint_bcs_and_loads(
    painter: &egui::Painter,
    model: &Model,
    outlines: &MeshOutlines,
    stage_idx: usize,
    stage_opt: Option<&StageResult>,
    deform_scale: f64,
    world_to_screen: impl Fn([f64; 2]) -> egui::Pos2,
) {
    let deformed_coord = |nid: usize| -> [f64; 2] {
        let mut p = model.mesh.coords[nid];
        if let Some(st) = stage_opt {
            if let Some(&u) = st.u.get(nid) {
                if u[0].is_finite() && u[1].is_finite() {
                    p[0] += u[0] * deform_scale;
                    p[1] += u[1] * deform_scale;
                }
            }
        }
        p
    };

    let stage_cfg = model.stages.get(stage_idx);
    let fix_col = Color32::from_rgb(130, 210, 255);
    let supports: Vec<&Fixity> = match stage_cfg {
        Some(stage) => model.supports(stage).collect(),
        None => model.fixities.iter().collect(),
    };
    for fx in supports {
        if let Some(nodes) = model.mesh.node_sets.get(&fx.node_set) {
            let stride = (nodes.len() / 24).max(1);
            for &nid in nodes.iter().step_by(stride) {
                if !outlines.node_is_active(nid, stage_cfg) {
                    continue;
                }
                let p = world_to_screen(deformed_coord(nid));
                if let Some(roller) = fx.roller {
                    // A roller below a bar across the held direction, or a square for a surface.
                    let stroke = egui::Stroke::new(1.2_f32, fix_col);
                    match roller {
                        Roller::Along(angle) => {
                            let (sin, cos) = (angle.to_radians() as f32).sin_cos();
                            let held = egui::vec2(cos, -sin);
                            painter.circle_stroke(p - 5.0 * held, 3.5_f32, stroke);
                            let bar = p - 9.5 * held;
                            painter.line_segment(
                                [bar - 5.0 * held.rot90(), bar + 5.0 * held.rot90()],
                                stroke,
                            );
                        }
                        Roller::Normal => {
                            let square = egui::Rect::from_center_size(p, egui::vec2(7.0, 7.0));
                            painter.rect_stroke(square, 0.0, stroke, egui::StrokeKind::Middle);
                        }
                    }
                } else if fx.ux && fx.uy {
                    let tri = vec![p, p + egui::vec2(-5.0, 8.0), p + egui::vec2(5.0, 8.0)];
                    painter.add(egui::Shape::closed_line(tri, egui::Stroke::new(1.2_f32, fix_col)));
                } else if fx.ux {
                    painter.circle_stroke(
                        p + egui::vec2(-5.0, 0.0),
                        3.5_f32,
                        egui::Stroke::new(1.2_f32, fix_col),
                    );
                } else if fx.uy {
                    painter.circle_stroke(
                        p + egui::vec2(0.0, 5.0),
                        3.5_f32,
                        egui::Stroke::new(1.2_f32, fix_col),
                    );
                }
            }
        }
    }

    if let Some(stage) = stage_cfg {
        let node_pos = |n| world_to_screen(deformed_coord(n));
        paint_loads(painter, model, outlines, stage, node_pos);
        paint_springs(painter, model, outlines, stage, node_pos);
    }
}

/// Draw lightweight top and left world coordinate rulers inside the viewport.
pub fn paint_rulers(
    painter: &egui::Painter,
    rect: egui::Rect,
    screen_to_world: impl Fn(egui::Pos2) -> [f64; 2],
    world_to_screen: impl Fn([f64; 2]) -> egui::Pos2,
) {
    let w0 = screen_to_world(rect.left_bottom());
    let w1 = screen_to_world(rect.right_top());
    let span = (w1[0] - w0[0]).abs().max((w1[1] - w0[1]).abs()).max(1e-3);
    let raw_step = span / 8.0;
    let mag = 10.0_f64.powf(raw_step.log10().floor());
    let step = if raw_step / mag < 2.0 {
        mag
    } else if raw_step / mag < 5.0 {
        2.0 * mag
    } else {
        5.0 * mag
    };
    let rcol = Color32::from_rgba_unmultiplied(150, 165, 185, 170);

    // Top X ruler.
    let x_start = (w0[0] / step).ceil() as i64;
    let x_end = (w1[0] / step).floor() as i64;
    for ix in x_start..=x_end {
        let x = ix as f64 * step;
        let sx = world_to_screen([x, 0.0]).x;
        if sx > rect.left() + 36.0 && sx < rect.right() - 12.0 {
            painter.line_segment(
                [egui::pos2(sx, rect.top()), egui::pos2(sx, rect.top() + 5.0)],
                egui::Stroke::new(1.0_f32, rcol),
            );
            painter.text(
                egui::pos2(sx, rect.top() + 7.0),
                egui::Align2::CENTER_TOP,
                format!("{x:.1}"),
                egui::FontId::monospace(9.0),
                rcol,
            );
        }
    }

    // Left Y ruler.
    let y_start = (w0[1] / step).ceil() as i64;
    let y_end = (w1[1] / step).floor() as i64;
    for iy in y_start..=y_end {
        let y = iy as f64 * step;
        let sy = world_to_screen([0.0, y]).y;
        if sy > rect.top() + 20.0 && sy < rect.bottom() - 20.0 {
            painter.line_segment(
                [egui::pos2(rect.left(), sy), egui::pos2(rect.left() + 5.0, sy)],
                egui::Stroke::new(1.0_f32, rcol),
            );
            painter.text(
                egui::pos2(rect.left() + 7.0, sy),
                egui::Align2::LEFT_CENTER,
                format!("{y:.1}"),
                egui::FontId::monospace(9.0),
                rcol,
            );
        }
    }
}

/// Global Force Balance & Gravity Equilibrium Audit window across all solved stages (uses cached budgets!).
pub fn show_balance_audit_window(
    ctx: &egui::Context,
    rw: &mut ResultsWindows,
    model: Option<&Model>,
    result: Option<&SolveResult>,
    cached_budgets: Option<&[tensolyth_core::Result<EquilibriumBudget>]>,
) {
    if !rw.show_balance_audit {
        return;
    }
    let mut open = rw.show_balance_audit;
    egui::Window::new("Force Balance & Equilibrium Audit")
        .open(&mut open)
        .default_width(540.0)
        .show(ctx, |ui| {
            let (Some(m), Some(r)) = (model, result) else {
                ui.label("Solve a model to inspect equilibrium budgets.");
                return;
            };
            for (si, st) in r.stages.iter().enumerate() {
                let fallback_b;
                let b_res = match cached_budgets.and_then(|cb| cb.get(si)) {
                    Some(res) => res,
                    None => {
                        fallback_b = gravity_equilibrium_budget(m, st, si);
                        &fallback_b
                    }
                };
                if let Ok(b) = b_res {
                    let per =
                        if m.analysis == tensolyth_core::Analysis::Axisymmetric { "rad" } else { "m" };
                    ui.monospace(format!(
                        "S{} '{}': R=({:+.2}, {:+.2}) kN/{per} | W={:.2} | dFy={:.3e} ({:.2e} rel){}",
                        si + 1,
                        st.name,
                        b.reaction_sum[0],
                        b.reaction_sum[1],
                        b.total_weight,
                        b.vertical_imbalance,
                        b.relative_imbalance,
                        if b.has_prior_pretension_or_curing { " [pretension/curing]" } else { "" }
                    ));
                }
            }
        });
    rw.show_balance_audit = open;
}
