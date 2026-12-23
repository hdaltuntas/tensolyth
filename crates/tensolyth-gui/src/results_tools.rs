//! Advanced Post-Processing & Interpret UI:
//! - Filled N-V-M structural diagrams on deformed mesh
//! - In-plane principal stress arrows (s1/s3)
//! - Multi-stage Query Line comparison + CSV export
//! - Independent Interpret window with stage playback animation
//! - Liner N-V-M arc-length charts
//! - Contact Point Results / Resultants / Stage History inspector
//! - Mesh Quality preflight diagnostic window

use egui::Color32;
use egui_plot::{Legend, Line, Plot, PlotPoints};
use tensolyth_core::{ElemType, Stress4};
use tensolyth_fem::{SolveResult, StageResult};
use tensolyth_mesh::{mesh_quality, MeshQuality};
use tensolyth_model::Model;
use tensolyth_post::{
    beam_force_profile, compute_contact_resultants, extract_contact_history,
    extract_contact_results, gravity_equilibrium_budget, line_profile, principal_stresses,
    spr_stress, EquilibriumBudget, ScalarField,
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

pub struct ResultsWindows {
    pub show_query: bool,
    pub show_structures: bool,
    pub show_contact: bool,
    pub show_interpret: bool,
    pub show_mesh_quality: bool,
    pub show_balance_audit: bool,

    pub diagram_kind: DiagramKind,
    pub diagram_scale: f32,
    pub show_principal_arrows: bool,

    pub query_start: [f64; 2],
    pub query_end: [f64; 2],
    pub query_all_stages: bool,
    pub picking_query_line: bool,
    pub query_pick_first: Option<[f64; 2]>,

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
            diagram_kind: DiagramKind::MomentM,
            diagram_scale: 0.01,
            show_principal_arrows: false,
            query_start: [0.0, 5.0],
            query_end: [20.0, 5.0],
            query_all_stages: true,
            picking_query_line: false,
            query_pick_first: None,
            show_bc_overlays: true,
            interpret_playing: false,
            interpret_timer: 0.0,
            queried_node: None,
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
            if stage.u[el[0]][0].is_finite() {
                p0[0] += stage.u[el[0]][0] * deform_scale;
                p0[1] += stage.u[el[0]][1] * deform_scale;
            }
            if stage.u[el[1]][0].is_finite() {
                p1[0] += stage.u[el[1]][0] * deform_scale;
                p1[1] += stage.u[el[1]][1] * deform_scale;
            }
            let dx = p1[0] - p0[0];
            let dy = p1[1] - p0[1];
            let l = dx.hypot(dy);
            if l < 1e-12 {
                continue;
            }
            let nx = -dy / l;
            let ny = dx / l;
            let v0 = f[0][comp] * scale;
            let v1 = f[1][comp] * scale;
            let q0 = [p0[0] + nx * v0, p0[1] + ny * v0];
            let q1 = [p1[0] + nx * v1, p1[1] + ny * v1];

            let poly = vec![
                world_to_screen(p0),
                world_to_screen(p1),
                world_to_screen(q1),
                world_to_screen(q0),
            ];
            painter.add(egui::Shape::convex_polygon(
                poly,
                fill_col,
                egui::Stroke::new(1.2_f32, stroke_col),
            ));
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
                let len = (14.0 * (val.abs() / max_s)).max(3.0) as f32;
                let dir = egui::vec2(theta.cos() as f32, -(theta.sin() as f32)) * len;
                let col = if val >= 0.0 {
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
    model: Option<&Model>,
    result: Option<&SolveResult>,
    selected_stage: usize,
    field: ScalarField,
) {
    if !rw.show_query {
        return;
    }
    let mut open = rw.show_query;
    egui::Window::new("Query Line Profile (Multi-Stage)")
        .open(&mut open)
        .default_size([480.0, 340.0])
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.add(egui::DragValue::new(&mut rw.query_start[0]).prefix("x0: "));
                ui.add(egui::DragValue::new(&mut rw.query_start[1]).prefix("y0: "));
                ui.add(egui::DragValue::new(&mut rw.query_end[0]).prefix("x1: "));
                ui.add(egui::DragValue::new(&mut rw.query_end[1]).prefix("y1: "));
            });
            ui.horizontal(|ui| {
                ui.checkbox(&mut rw.query_all_stages, "Overlay all stages");
                if ui
                    .toggle_value(&mut rw.picking_query_line, "Pick on Canvas")
                    .clicked()
                {
                    rw.query_pick_first = None;
                }
                if let (Some(m), Some(r)) = (model, result) {
                    if let Some(st) = r.stages.get(selected_stage) {
                        if ui.button("Export CSV...").clicked() {
                            if let Some(path) = rfd::FileDialog::new()
                                .add_filter("CSV", &["csv"])
                                .save_file()
                            {
                                let prof = line_profile(
                                    &m.mesh,
                                    st,
                                    field,
                                    rw.query_start,
                                    rw.query_end,
                                    80,
                                );
                                let _ = tensolyth_io::export_query_profile_csv(
                                    &path,
                                    &prof,
                                    field.label(),
                                );
                            }
                        }
                    }
                }
            });
            if let (Some(m), Some(r)) = (model, result) {
                Plot::new("multi_query_plot")
                    .legend(Legend::default())
                    .height(220.0)
                    .show(ui, |plot_ui| {
                        let indices: Vec<usize> = if rw.query_all_stages {
                            (0..r.stages.len()).collect()
                        } else {
                            vec![selected_stage.min(r.stages.len().saturating_sub(1))]
                        };
                        for si in indices {
                            let st = &r.stages[si];
                            let prof = line_profile(
                                &m.mesh,
                                st,
                                field,
                                rw.query_start,
                                rw.query_end,
                                80,
                            );
                            let pts: PlotPoints = prof
                                .s
                                .iter()
                                .zip(&prof.values)
                                .filter(|(_, v)| v.is_finite())
                                .map(|(&s, &v)| [s, v])
                                .collect();
                            plot_ui.line(Line::new(pts).name(format!("{}. {}", si + 1, st.name)));
                        }
                    });
            } else {
                ui.label("Solve a model to inspect Query Line profiles.");
            }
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
            if st.beams.is_empty() && st.bars.is_empty() {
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
            for (tag, ax) in &st.bars {
                let max_t = ax.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                ui.label(format!("Bolt/Tendon '{tag}': {} segs, max |T| = {max_t:.2} kN/m", ax.len()));
            }
        });
    rw.show_structures = open;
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
            let res = compute_contact_resultants(&m.mesh, st);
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
                        let _ = tensolyth_io::export_contact_points_csv(&path, &m.mesh, st);
                    }
                }
                if ui.button("Export History CSV...").clicked() {
                    if let Some(path) = rfd::FileDialog::new()
                        .add_filter("CSV", &["csv"])
                        .save_file()
                    {
                        let _ = tensolyth_io::export_contact_history_csv(&path, &m.mesh, r);
                    }
                }
                if ui.button("Export Audit JSON...").clicked() {
                    if let Some(path) = rfd::FileDialog::new()
                        .add_filter("JSON", &["json"])
                        .save_file()
                    {
                        let _ = tensolyth_io::export_contact_audit_json(&path, &m.mesh, st);
                    }
                }
            });
            ui.separator();
            ui.strong("Interface Resultants (Current Stage)");
            for cr in &res {
                ui.monospace(format!(
                    "{}: closed={} open={} slip={} | p_max={:.2} kPa, gap_max={:.3e} m | F=({:.2}, {:.2}) kN/m, M0={:.2}",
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
            for h in extract_contact_history(&m.mesh, r) {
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

/// Independent RS2-style Interpret playback & node query window (uses cached SPR stresses!).
pub fn show_interpret_window(
    ctx: &egui::Context,
    rw: &mut ResultsWindows,
    model: Option<&Model>,
    result: Option<&SolveResult>,
    selected_stage: &mut usize,
    cached_spr: Option<&[Stress4]>,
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
            ui.horizontal(|ui| {
                if ui
                    .button(if rw.interpret_playing { "Pause" } else { "Play Stages" })
                    .clicked()
                {
                    rw.interpret_playing = !rw.interpret_playing;
                }
                if ui.button("Prev").clicked() && *selected_stage > 0 {
                    *selected_stage -= 1;
                }
                if ui.button("Next").clicked() && *selected_stage + 1 < r.stages.len() {
                    *selected_stage += 1;
                }
            });
            if rw.interpret_playing {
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
                if let Some(nid) = rw.queried_node {
                    if nid < m.mesh.nn() {
                        let c = m.mesh.coords[nid];
                        let u = st.u[nid];
                        let fallback_sigs;
                        let sigs = match cached_spr {
                            Some(cs) if cs.len() == m.mesh.nn() => cs,
                            _ => {
                                fallback_sigs = spr_stress(&m.mesh, st);
                                &fallback_sigs
                            }
                        };
                        let s = sigs[nid];
                        let pr = principal_stresses(&s);
                        ui.separator();
                        ui.strong(format!("Queried Node #{nid} ({:.3}, {:.3})", c[0], c[1]));
                        ui.monospace(format!("u = ({:.4e}, {:.4e}) m", u[0], u[1]));
                        ui.monospace(format!(
                            "sig = [{:.2}, {:.2}, {:.2}, {:.2}] kPa",
                            s[0], s[1], s[2], s[3]
                        ));
                        ui.monospace(format!(
                            "s1={:.2}, s3={:.2}, q={:.2} kPa",
                            pr.s1, pr.s3, pr.von_mises
                        ));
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
    egui::Window::new("Mesh Quality Diagnostics")
        .open(&mut open)
        .show(ctx, |ui| {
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
                ui.monospace(format!("Invalid Elements:   {}", q.invalid_elements));
            } else {
                ui.label("No active mesh.");
            }
        });
    rw.show_mesh_quality = open;
}

/// Draw fixity symbols (pinned triangles / rollers) and stage edge-load arrows on the (deformed) mesh canvas.
pub fn paint_bcs_and_loads(
    painter: &egui::Painter,
    model: &Model,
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

    // 1. Fixity symbols.
    let fix_col = Color32::from_rgb(130, 210, 255);
    for fx in &model.fixities {
        if let Some(nodes) = model.mesh.node_sets.get(&fx.node_set) {
            let stride = (nodes.len() / 24).max(1);
            for &nid in nodes.iter().step_by(stride) {
                let p = world_to_screen(deformed_coord(nid));
                if fx.ux && fx.uy {
                    let tri = vec![
                        p,
                        p + egui::vec2(-5.0, 8.0),
                        p + egui::vec2(5.0, 8.0),
                    ];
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

    // 2. Stage edge-load arrows.
    let Some(st) = model.stages.get(stage_idx) else {
        return;
    };
    let load_col = Color32::from_rgb(255, 110, 110);
    for ld in &st.loads {
        if let tensolyth_model::StageLoad::Edge(el) = ld {
            if el.qn.abs() < 1e-12 {
                continue;
            }
            if let Some(edges) = model.mesh.edge_sets.get(&el.edge_set) {
                let stride = (edges.len() / 16).max(1);
                for edge in edges.iter().step_by(stride) {
                    let a = deformed_coord(edge[0]);
                    let b = deformed_coord(edge[1]);
                    let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                    let tip = world_to_screen(mid);
                    let dir = if el.qn > 0.0 {
                        egui::vec2(0.0, -18.0)
                    } else {
                        egui::vec2(0.0, 18.0)
                    };
                    let tail = tip + dir;
                    painter.line_segment([tail, tip], egui::Stroke::new(1.6_f32, load_col));
                    painter.circle_filled(tip, 2.5_f32, load_col);
                }
            }
        }
    }
}

/// Draw a smooth vertical Turbo colorbar with 5 numeric ticks.
pub fn paint_colorbar(
    painter: &egui::Painter,
    rect: egui::Rect,
    label: &str,
    vmin: f64,
    vmax: f64,
    colormap: impl Fn(f64) -> Color32,
) {
    let box_rect = egui::Rect::from_min_size(
        rect.right_top() + egui::vec2(-118.0, 28.0),
        egui::vec2(106.0, 190.0),
    );
    painter.rect_filled(
        box_rect,
        4.0,
        Color32::from_rgba_unmultiplied(15, 20, 28, 220),
    );
    painter.text(
        box_rect.left_top() + egui::vec2(8.0, 6.0),
        egui::Align2::LEFT_TOP,
        label,
        egui::FontId::proportional(11.0),
        Color32::WHITE,
    );
    let bar_x = box_rect.left() + 10.0;
    let bar_y0 = box_rect.top() + 26.0;
    let bar_h = 150.0_f32;
    let bar_w = 16.0_f32;
    let steps = 32usize;
    for i in 0..steps {
        let t = 1.0 - (i as f64) / ((steps - 1) as f64);
        let y0 = bar_y0 + (i as f32) * (bar_h / steps as f32);
        let y1 = y0 + (bar_h / steps as f32) + 0.5;
        let seg = egui::Rect::from_min_max(egui::pos2(bar_x, y0), egui::pos2(bar_x + bar_w, y1));
        painter.rect_filled(seg, 0.0, colormap(t));
    }
    for k in 0..=4 {
        let frac = (k as f64) / 4.0;
        let val = vmax - frac * (vmax - vmin);
        let y = bar_y0 + (frac as f32) * bar_h;
        painter.text(
            egui::pos2(bar_x + bar_w + 6.0, y),
            egui::Align2::LEFT_CENTER,
            format!("{val:.2e}"),
            egui::FontId::monospace(9.5),
            Color32::LIGHT_GRAY,
        );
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
                    ui.monospace(format!(
                        "S{} '{}': R=({:+.2}, {:+.2}) kN/m | W={:.2} | dFy={:.3e} ({:.2e} rel){}",
                        si + 1,
                        st.name,
                        b.reaction_sum[0],
                        b.reaction_sum[1],
                        b.total_weight,
                        b.vertical_imbalance,
                        b.relative_imbalance,
                        if b.has_prior_pretension_or_curing {
                            " [pretension/curing]"
                        } else {
                            ""
                        }
                    ));
                }
            }
        });
    rw.show_balance_audit = open;
}
