//! Layers over the solved mesh: forces along bolts and interfaces, and the groundwater flow, with
//! the charts of a single bolt or interface.

use crate::contour::Faces;
use eframe::egui;
use egui::{Color32, FontId, Painter, Pos2, Shape, Stroke, Vec2};
use egui_plot::{HLine, Legend, Line, LineStyle, Plot, PlotPoints};
use std::collections::HashSet;
use tensolyth_core::Analysis;
use tensolyth_post::{BoltProfile, FlowVector, InterfacePoint, InterfaceProfile};

const BLUE: Color32 = Color32::from_rgb(0x33, 0x8c, 0xed);
const ORANGE: Color32 = Color32::from_rgb(0xe7, 0x66, 0x24);
const AQUA: Color32 = Color32::from_rgb(0x00, 0xa8, 0x88);
/// Yielding bolts and slipping grout.
pub const YIELD: Color32 = Color32::from_rgb(235, 40, 40);
pub const WATER_TABLE: Color32 = Color32::from_rgb(40, 215, 255);
pub const EQUIPOTENTIAL: Color32 = Color32::from_rgb(225, 235, 250);
pub const FLOW: Color32 = Color32::from_rgb(250, 252, 255);
pub const SECTION: Color32 = Color32::from_rgb(255, 170, 60);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BoltDiagram {
    Off,
    Axial,
    Bond,
}

impl BoltDiagram {
    pub const ALL: [Self; 3] = [Self::Off, Self::Axial, Self::Bond];

    fn label(self) -> &'static str {
        match self {
            Self::Off => "Off",
            Self::Axial => "Axial force",
            Self::Bond => "Grout bond",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InterfaceDiagram {
    Off,
    Pressure,
    Shear,
    PlasticSlip,
    Gap,
}

impl InterfaceDiagram {
    pub const ALL: [Self; 5] =
        [Self::Off, Self::Pressure, Self::Shear, Self::PlasticSlip, Self::Gap];

    fn label(self) -> &'static str {
        match self {
            Self::Off => "Off",
            Self::Pressure => "Normal pressure",
            Self::Shear => "Shear stress",
            Self::PlasticSlip => "Plastic slip",
            Self::Gap => "Opening",
        }
    }

    fn value(self, p: &InterfacePoint) -> f64 {
        match self {
            Self::Off => f64::NAN,
            Self::Pressure => p.row.pressure,
            Self::Shear => p.row.shear,
            Self::PlasticSlip => p.row.plastic_slip,
            // Closed interfaces have a small negative gap, which is no opening.
            Self::Gap => p.row.gap.max(0.0),
        }
    }

    fn text(self, v: f64) -> String {
        match self {
            Self::PlasticSlip | Self::Gap => format!("{:.2} mm", 1000.0 * v),
            _ => format!("{v:.1} kPa"),
        }
    }
}

pub struct Layers {
    pub bolts: BoltDiagram,
    pub interfaces: InterfaceDiagram,
    /// Length of the largest value of a diagram on the screen [px].
    pub size: f32,
    pub water_table: bool,
    pub equipotentials: bool,
    pub levels: usize,
    pub vectors: bool,
    /// Line whose discharge is shown.
    pub section: Option<[[f64; 2]; 2]>,
    pub picking_section: bool,
    pub section_start: Option<[f64; 2]>,
    /// Group and number of the bolt in the chart.
    pub bolt: Option<(String, usize)>,
    /// Interface in the chart, by its place among those of the stage.
    pub interface: usize,
}

impl Default for Layers {
    fn default() -> Self {
        Self {
            bolts: BoltDiagram::Axial,
            interfaces: InterfaceDiagram::Off,
            size: 40.0,
            water_table: true,
            equipotentials: false,
            levels: 10,
            vectors: false,
            section: None,
            picking_section: false,
            section_start: None,
            bolt: None,
            interface: 0,
        }
    }
}

impl Layers {
    pub fn stop_picking(&mut self) {
        self.picking_section = false;
        self.section_start = None;
    }

    pub fn pick_section(&mut self, at: [f64; 2]) {
        match self.section_start {
            None => self.section_start = Some(at),
            Some(start) => {
                self.section = Some([start, at]);
                self.stop_picking();
            }
        }
    }

    /// Controls in the side panel. `seepage` tells whether the stage has a flow of water.
    pub fn show(&mut self, ui: &mut egui::Ui, seepage: bool) {
        ui.horizontal(|ui| {
            ui.label("Bolts:");
            egui::ComboBox::from_id_salt("bolt_diagram").selected_text(self.bolts.label()).show_ui(
                ui,
                |ui| {
                    for d in BoltDiagram::ALL {
                        ui.selectable_value(&mut self.bolts, d, d.label());
                    }
                },
            );
        })
        .response
        .on_hover_text(
            "Red: the bolt yields. Dashed red: the grout slips. Click a bolt for its chart.",
        );
        ui.horizontal(|ui| {
            ui.label("Interfaces:");
            egui::ComboBox::from_id_salt("interface_diagram")
                .selected_text(self.interfaces.label())
                .show_ui(ui, |ui| {
                    for d in InterfaceDiagram::ALL {
                        ui.selectable_value(&mut self.interfaces, d, d.label());
                    }
                });
        });
        if self.bolts != BoltDiagram::Off || self.interfaces != InterfaceDiagram::Off {
            ui.add(egui::Slider::new(&mut self.size, 10.0..=150.0).text("Size [px]"));
        }
        egui::CollapsingHeader::new("Groundwater").default_open(true).show(ui, |ui| {
            if !seepage {
                ui.weak("Flow needs a stage solved with seepage conditions.");
            }
            ui.add_enabled_ui(seepage, |ui| {
                ui.checkbox(&mut self.water_table, "Water table (p = 0)");
                ui.checkbox(&mut self.vectors, "Flow vectors");
                ui.horizontal(|ui| {
                    ui.checkbox(&mut self.equipotentials, "Equipotentials");
                    if self.equipotentials {
                        ui.add(egui::DragValue::new(&mut self.levels).range(2..=50));
                    }
                });
                ui.horizontal(|ui| {
                    let pick = ui.toggle_value(&mut self.picking_section, "Discharge section");
                    if pick.on_hover_text("Click both ends of a line through the ground").clicked()
                    {
                        self.section_start = None;
                    }
                    if self.section.is_some() && ui.button("Remove").clicked() {
                        self.section = None;
                    }
                });
            });
        });
    }
}

/// Piece of a diagram between two places of the structure, drawn towards the left of its direction
/// for positive values.
struct Piece {
    ends: [Pos2; 2],
    values: [f64; 2],
}

fn paint_pieces(
    painter: &Painter,
    pieces: &[Piece],
    size: f32,
    colors: [Color32; 2],
    text: impl Fn(f64) -> String,
) {
    let values = pieces.iter().flat_map(|p| p.values).filter(|v| v.is_finite());
    let largest = values.fold(0.0_f64, |m, v| m.max(v.abs()));
    if largest <= 0.0 {
        return;
    }
    let mut peak = None;
    for p in pieces.iter().filter(|p| p.values.iter().all(|v| v.is_finite())) {
        let [a, b] = p.ends;
        let [u, v] = p.values;
        let along = b - a;
        if along.length() < 1e-3 {
            continue;
        }
        let dir = along.normalized();
        let left = Vec2::new(dir.y, -dir.x) * size;
        let tip = |at: Pos2, value: f64| at + left * (value / largest) as f32;
        let part = |from: (Pos2, f64), to: (Pos2, f64)| {
            let color = colors[usize::from(from.1 + to.1 < 0.0)];
            let ends = [tip(from.0, from.1), tip(to.0, to.1)];
            let outline = vec![from.0, to.0, ends[1], ends[0]];
            painter.add(Shape::convex_polygon(outline, color.gamma_multiply(0.45), Stroke::NONE));
            painter.line_segment(ends, Stroke::new(1.5_f32, color));
        };
        if u * v < 0.0 {
            // Two triangles, as the outline would cross itself.
            let zero = (a + along * (u / (u - v)) as f32, 0.0);
            part((a, u), zero);
            part(zero, (b, v));
        } else {
            part((a, u), (b, v));
        }
        for (at, value) in [(a, u), (b, v)] {
            if value.abs() == largest {
                peak = Some((tip(at, value), value));
            }
        }
    }
    if let Some((at, value)) = peak {
        paint_note(painter, at + Vec2::new(4.0, -4.0), &text(value));
    }
}

/// Text with a dark back, so that it reads on contours.
fn paint_note(painter: &Painter, at: Pos2, text: &str) {
    let galley = painter.layout_no_wrap(text.into(), FontId::proportional(11.0), Color32::WHITE);
    let rect = egui::Align2::LEFT_BOTTOM.anchor_size(at, galley.size());
    painter.rect_filled(rect.expand(2.0), 2.0, Color32::from_rgba_unmultiplied(15, 20, 28, 200));
    painter.galley(rect.min, galley, Color32::WHITE);
}

pub fn paint_bolts(
    painter: &Painter,
    bolts: &[BoltProfile],
    layers: &Layers,
    node_pos: impl Fn(usize) -> Pos2,
) {
    let segments = || bolts.iter().flat_map(|b| &b.segments);
    let piece =
        |s: &tensolyth_post::BoltSegment, values| Piece { ends: s.nodes.map(&node_pos), values };
    match layers.bolts {
        BoltDiagram::Off => return,
        BoltDiagram::Axial => {
            let pieces: Vec<Piece> = segments().map(|s| piece(s, [s.axial; 2])).collect();
            paint_pieces(painter, &pieces, layers.size, [BLUE, ORANGE], |v| {
                format!("T = {v:.1} kN")
            });
        }
        BoltDiagram::Bond => {
            let pieces: Vec<Piece> = segments().filter_map(|s| Some(piece(s, s.bond?))).collect();
            paint_pieces(painter, &pieces, layers.size, [AQUA, AQUA], |v| format!("{v:.1} kN/m"));
        }
    }
    for s in segments() {
        let ends = s.nodes.map(&node_pos);
        if s.yields() {
            painter.line_segment(ends, Stroke::new(4.0_f32, YIELD));
        } else if s.slips() {
            painter.extend(Shape::dashed_line(&ends, Stroke::new(4.0_f32, YIELD), 5.0, 4.0));
        }
    }
    let chosen = |b: &&BoltProfile| {
        layers.bolt.as_ref().is_some_and(|(tag, number)| b.tag == *tag && b.number == *number)
    };
    if let Some(b) = bolts.iter().find(chosen) {
        painter.circle_stroke(
            node_pos(b.segments[0].nodes[0]),
            6.0,
            Stroke::new(2.0_f32, Color32::WHITE),
        );
    }
}

/// The bolt at a place on the screen.
pub fn bolt_at(
    bolts: &[BoltProfile],
    at: Pos2,
    node_pos: impl Fn(usize) -> Pos2,
) -> Option<(String, usize)> {
    let distance = |b: &BoltProfile| {
        let to = |s: &tensolyth_post::BoltSegment| {
            let [p, q] = s.nodes.map(&node_pos);
            let along = q - p;
            let t = ((at - p).dot(along) / along.length_sq().max(1e-6)).clamp(0.0, 1.0);
            at.distance(p + t * along)
        };
        b.segments.iter().map(to).fold(f32::INFINITY, f32::min)
    };
    let near = bolts.iter().map(|b| (distance(b), b)).filter(|(d, _)| *d < 8.0);
    near.min_by(|a, b| a.0.total_cmp(&b.0)).map(|(_, b)| (b.tag.clone(), b.number))
}

pub fn paint_interfaces(
    painter: &Painter,
    profiles: &[InterfaceProfile],
    layers: &Layers,
    node_pos: impl Fn(usize) -> Pos2,
) {
    let kind = layers.interfaces;
    if kind == InterfaceDiagram::Off {
        return;
    }
    let mut pieces = Vec::new();
    for p in profiles {
        for element in p.points.chunks(p.per_element) {
            pieces.extend(element.windows(2).map(|w| Piece {
                ends: [node_pos(w[0].node), node_pos(w[1].node)],
                values: [kind.value(&w[0]), kind.value(&w[1])],
            }));
        }
    }
    paint_pieces(painter, &pieces, layers.size, [BLUE, ORANGE], |v| kind.text(v));
}

/// Draw the water table, where the ground turns from saturated to unsaturated. `water` is the
/// height of the water above each node.
pub fn paint_water_table(painter: &Painter, faces: &Faces, water: &[f64], nodes: &[Pos2]) {
    let lines = faces.level_lines(water, nodes, &[0.0]);
    let ends = lines.iter().flat_map(|(_, l)| l.iter().map(|p| p.x));
    let (lo, hi) = ends.fold((f32::MAX, f32::MIN), |(lo, hi), x| (lo.min(x), hi.max(x)));
    let stroke = Stroke::new(2.2_f32, WATER_TABLE);
    for (_, line) in &lines {
        painter.line_segment(*line, stroke);
    }
    // The usual marker stands on the line, a quarter of the way along.
    let x = lo + 0.25 * (hi - lo);
    let middle = |l: &[Pos2; 2]| l[0].lerp(l[1], 0.5);
    let near = lines.iter().map(|(_, l)| middle(l));
    if let Some(at) = near.min_by(|a, b| (a.x - x).abs().total_cmp(&(b.x - x).abs())) {
        let corners = vec![at, at + Vec2::new(-6.0, -10.0), at + Vec2::new(6.0, -10.0)];
        painter.add(Shape::closed_line(corners, stroke));
    }
}

/// Lines of equal head at even steps between the lowest and the highest, labelled with the head.
pub fn paint_equipotentials(
    painter: &Painter,
    faces: &Faces,
    head: &[f64],
    nodes: &[Pos2],
    parts: usize,
) {
    let known = faces.nodes().map(|n| head[n]).filter(|h| h.is_finite());
    let (lo, hi) = known.fold((f64::MAX, f64::MIN), |(lo, hi), h| (lo.min(h), hi.max(h)));
    if hi - lo < 1e-9 {
        return;
    }
    let level = |k: usize| lo + (hi - lo) * k as f64 / parts as f64;
    let levels: Vec<f64> = (1..parts).map(level).collect();
    let mut labelled = HashSet::new();
    let lines = faces.level_lines(head, nodes, &levels);
    for (_, line) in &lines {
        painter.line_segment(*line, Stroke::new(1.0_f32, EQUIPOTENTIAL));
    }
    for (k, line) in &lines {
        if labelled.insert(*k) {
            paint_note(painter, line[0], &format!("{:.2} m", levels[*k]));
        }
    }
}

fn paint_arrow(painter: &Painter, from: Pos2, to: Pos2, color: Color32, width: f32) {
    let dir = (to - from).normalized();
    let barb = 5.0_f32.min(0.5 * from.distance(to));
    let dark = Color32::from_rgba_unmultiplied(10, 20, 40, 200);
    // A dark rim keeps arrows visible on light contours.
    for (color, width) in [(dark, width + 1.6), (color, width)] {
        let stroke = Stroke::new(width, color);
        painter.line_segment([from, to], stroke);
        for side in [0.6_f32, -0.6] {
            painter.line_segment([to - barb * (dir + side * dir.rot90()), to], stroke);
        }
    }
}

/// Draw flow vectors, one for each patch of the screen. Lengths go with the root of the velocity,
/// as it varies over orders of magnitude.
pub fn paint_flow(
    painter: &Painter,
    visible: egui::Rect,
    vectors: &[FlowVector],
    node_pos: impl Fn(usize) -> Pos2,
) {
    const PATCH: f32 = 26.0;
    let speed = |v: &FlowVector| v.q[0].hypot(v.q[1]);
    let fastest = vectors.iter().map(speed).fold(0.0, f64::max);
    if fastest <= 0.0 {
        return;
    }
    let mut taken = HashSet::new();
    for v in vectors {
        let sum = v.corners.iter().fold(Vec2::ZERO, |s, &n| s + node_pos(n).to_vec2());
        let at = (sum / v.corners.len() as f32).to_pos2();
        let length = 24.0 * (speed(v) / fastest).sqrt() as f32;
        let patch = ((at.x / PATCH).floor() as i32, (at.y / PATCH).floor() as i32);
        if length < 3.0 || !visible.contains(at) || !taken.insert(patch) {
            continue;
        }
        let dir = Vec2::new(v.q[0] as f32, -v.q[1] as f32) / speed(v) as f32;
        paint_arrow(painter, at - 0.5 * length * dir, at + 0.5 * length * dir, FLOW, 1.3);
    }
}

/// Draw the discharge section with an arrow in the direction of the flow.
pub fn paint_section(
    painter: &Painter,
    [a, b]: [Pos2; 2],
    discharge: Option<f64>,
    analysis: Analysis,
) {
    painter.line_segment([a, b], Stroke::new(2.4_f32, SECTION));
    let middle = a.lerp(b, 0.5);
    let Some(q) = discharge else {
        paint_note(painter, middle, "No flow of water here");
        return;
    };
    let along = (b - a).normalized();
    let right = Vec2::new(-along.y, along.x);
    let dir = if q < 0.0 { -right } else { right };
    if q != 0.0 {
        paint_arrow(painter, middle, middle + 30.0 * dir, SECTION, 2.0);
    }
    let unit = if analysis == Analysis::Axisymmetric { "m3/s" } else { "m3/s/m" };
    paint_note(painter, b + Vec2::new(6.0, 0.0), &format!("Q = {:.3e} {unit}", q.abs()));
}

fn line(points: impl Iterator<Item = [f64; 2]>, color: Color32, name: &str) -> Line<'static> {
    let points: Vec<[f64; 2]> = points.filter(|p| p[1].is_finite()).collect();
    Line::new(PlotPoints::from(points)).color(color).width(2.0_f32).name(name)
}

/// Axial force and bond along a chosen bolt.
pub fn show_bolt_chart(ui: &mut egui::Ui, layers: &mut Layers, bolts: &[BoltProfile]) {
    let same =
        |b: &&BoltProfile| layers.bolt.as_ref().is_some_and(|c| c.0 == b.tag && c.1 == b.number);
    let Some(shown) = bolts.iter().find(same).or(bolts.first()) else { return };
    let mut chosen = (shown.tag.clone(), shown.number);
    egui::ComboBox::from_label("Bolt").selected_text(shown.label()).show_ui(ui, |ui| {
        for b in bolts {
            ui.selectable_value(&mut chosen, (b.tag.clone(), b.number), b.label());
        }
    });
    if chosen != (shown.tag.clone(), shown.number) {
        layers.bolt = Some(chosen);
    }

    let parts = &shown.segments;
    // The part closest to yielding; the free length and the grout may have different limits.
    let used = |s: &tensolyth_post::BoltSegment| {
        if s.axial_limit > 0.0 {
            s.axial.abs() / s.axial_limit
        } else {
            0.0
        }
    };
    let Some(most) = parts.iter().max_by(|a, b| used(a).total_cmp(&used(b))) else { return };
    let share = 100.0 * used(most);
    ui.label(format!(
        "Length {:.2} m. Largest use: {:.1} of {:.1} kN per bolt ({share:.0} %){}",
        shown.length(),
        most.axial,
        most.axial_limit,
        if most.yields() { ", yields" } else { "" },
    ));
    Plot::new("bolt_axial")
        .height(150.0)
        .x_axis_label("Distance from head [m]")
        .y_axis_label("Axial force [kN]")
        .link_axis("bolt_distance", [true, false])
        .include_y(0.0)
        .show(ui, |plot| {
            let steps = parts.iter().flat_map(|p| p.s.map(|s| [s, p.axial]));
            plot.line(line(steps, BLUE, "Axial force [kN]"));
            // The limit would flatten the curve where the force is far below it.
            if share > 50.0 {
                let limit = HLine::new(most.axial_limit.copysign(most.axial)).color(YIELD);
                plot.hline(limit.style(LineStyle::dashed_loose()).name("Yield"));
            }
        });
    let grouted: Vec<_> = parts.iter().filter(|p| p.grouted).collect();
    if grouted.is_empty() {
        return;
    }
    if grouted.iter().any(|p| p.bond.is_none()) {
        ui.weak("This file is from an older version. Solve again to see the grout bond.");
        return;
    }
    let bond = || grouted.iter().flat_map(|p| p.s.into_iter().zip(p.bond.unwrap_or_default()));
    let largest = bond().map(|(_, q)| q.abs()).fold(0.0, f64::max);
    let limits =
        || grouted.iter().filter_map(|p| Some(p.s.into_iter().zip(p.bond_limit?))).flatten();
    let mut has_limit = false;
    let mut used = 0.0_f64;
    for p in &grouted {
        if let (Some(b), Some(l)) = (p.bond, p.bond_limit) {
            has_limit = true;
            for (q, lim) in b.into_iter().zip(l) {
                if lim > 0.0 {
                    used = used.max(q.abs() / lim);
                }
            }
        }
    }
    let slips = if grouted.iter().any(|p| p.slips()) { ", slips" } else { "" };
    if has_limit {
        ui.label(format!(
            "Largest bond: {largest:.1} kN/m. Largest use: {:.0} %{slips}",
            100.0 * used
        ));
    } else {
        ui.label(format!("Largest bond: {largest:.1} kN/m.{slips}"));
    }
    Plot::new("bolt_bond")
        .height(150.0)
        .x_axis_label("Distance from head [m]")
        .y_axis_label("Bond [kN/m]")
        .link_axis("bolt_distance", [true, false])
        .include_x(0.0)
        .include_y(0.0)
        .show(ui, |plot| {
            plot.line(line(bond().map(|(s, q)| [s, q.abs()]), AQUA, "Grout bond [kN/m]"));
            if has_limit && used > 0.5 {
                let limit = line(limits().map(|(s, l)| [s, l]), YIELD, "Bond strength");
                plot.line(limit.style(LineStyle::dashed_loose()));
            }
        });
}

/// Tractions and movements along a chosen interface.
pub fn show_interface_chart(ui: &mut egui::Ui, layers: &mut Layers, profiles: &[InterfaceProfile]) {
    if profiles.is_empty() {
        return;
    }
    layers.interface = layers.interface.min(profiles.len() - 1);
    let label = |i: usize| {
        // Several runs of one tag are told apart by a number.
        let runs = |p: &[InterfaceProfile]| p.iter().filter(|p| p.tag == profiles[i].tag).count();
        match runs(profiles) {
            1 => profiles[i].tag.clone(),
            _ => format!("{} #{}", profiles[i].tag, runs(&profiles[..=i])),
        }
    };
    egui::ComboBox::from_label("Interface").selected_text(label(layers.interface)).show_ui(
        ui,
        |ui| {
            for i in 0..profiles.len() {
                ui.selectable_value(&mut layers.interface, i, label(i));
            }
        },
    );
    let points = &profiles[layers.interface].points;
    let along = |f: fn(&InterfacePoint) -> f64| points.iter().map(move |p| [p.s, f(p)]);
    let plot = |id: &str, y: &str| {
        Plot::new(id.to_owned())
            .legend(Legend::default())
            .height(160.0)
            .x_axis_label("Distance along the interface [m]")
            .y_axis_label(y.to_owned())
    };
    plot("interface_stress", "Stress [kPa]").show(ui, |plot| {
        plot.line(line(along(|p| p.row.pressure), BLUE, "Normal pressure"));
        plot.line(line(along(|p| p.row.shear), ORANGE, "Shear stress"));
    });
    plot("interface_movement", "Movement [mm]").show(ui, |plot| {
        plot.line(line(along(|p| 1000.0 * p.row.gap), BLUE, "Gap (+ open)"));
        plot.line(line(along(|p| 1000.0 * p.row.slip), ORANGE, "Slip"));
        plot.line(line(along(|p| 1000.0 * p.row.plastic_slip), AQUA, "Plastic slip"));
    });
    if points.iter().any(|p| p.row.plastic_slip.is_nan()) {
        ui.weak("This file is from an older version. Solve again to see the plastic slip.");
    }
}
