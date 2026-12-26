//! What is below the pointer on the results canvas.

use crate::contour::Faces;
use eframe::egui;
use egui::Pos2;
use tensolyth_core::ElemType;
use tensolyth_fem::StageResult;
use tensolyth_model::Model;
use tensolyth_post::{bolt_profiles, interface_profiles};

/// Seconds the pointer rests before the tip appears.
pub const REST: f32 = 0.35;
/// How far from a line the pointer may be [px].
const REACH: f32 = 8.0;

/// Distance to a segment and how far along it the nearest point is.
fn to_segment(p: Pos2, [a, b]: [Pos2; 2]) -> (f32, f64) {
    let along = b - a;
    let t = ((p - a).dot(along) / along.length_sq().max(1e-6)).clamp(0.0, 1.0);
    (p.distance(a + t * along), f64::from(t))
}

/// Lines of text about the ground and the supports at a place on the screen. `field` is the name
/// and the nodal values of the contour.
pub fn describe(
    model: &Model,
    (stage, result): (usize, Option<&StageResult>),
    faces: &Faces,
    nodes: &[Pos2],
    field: Option<(&str, &[f64])>,
    p: Pos2,
) -> Vec<String> {
    let mut out = Vec::new();
    if let Some(spot) = faces.find(p, nodes) {
        // The place in the ground before it moved, whatever the scale of the displacements.
        let coords = |k: usize| model.mesh.coords.iter().map(|c| c[k]).collect::<Vec<_>>();
        let [x, y] = [0, 1].map(|k| faces.value(&spot, &coords(k)));
        out.push(format!("x = {x:.3} m, y = {y:.3} m"));
        let material = model.material_in_stage(spot.region, stage);
        let name = material.map_or("no material", |m| m.name.as_str());
        out.push(format!("Region {}: {name}", spot.region));
        if let Some((label, values)) = field {
            let value = faces.value(&spot, values);
            if value.is_finite() {
                let shown = match value.abs() {
                    v if v == 0.0 || (0.01..1e5).contains(&v) => format!("{value:.3}"),
                    _ => format!("{value:.3e}"),
                };
                out.push(format!("{label}: {shown}"));
            }
        }
    }
    let Some(st) = result else { return out };

    // The nearest of each kind of support.
    let near =
        |best: &Option<(f32, String)>, d: f32| d < REACH && best.as_ref().is_none_or(|b| d < b.0);
    let mut liner: Option<(f32, String)> = None;
    for (_, b) in model.mesh.structural_blocks().filter(|(_, b)| b.etype == ElemType::Beam2) {
        let Some((tag, forces)) = b.tag.as_ref().and_then(|t| Some((t, st.beams.get(t)?))) else {
            continue;
        };
        let rings = st.beam_hoop.get(tag);
        for (e, (el, [f, g])) in b.conn.chunks(2).zip(forces).enumerate() {
            let (d, t) = to_segment(p, [nodes[el[0]], nodes[el[1]]]);
            if near(&liner, d) {
                let [n, v, m] = [0, 1, 2].map(|k| f[k] + t * (g[k] - f[k]));
                let mut text =
                    format!("Liner {tag}: N = {n:.1} kN/m, V = {v:.1} kN/m, M = {m:.2} kNm/m");
                if let Some([a, b]) = rings.and_then(|r| r.get(e)) {
                    let hoop = a[0] + t * (b[0] - a[0]);
                    text.push_str(&format!(", hoop N = {hoop:.1} kN/m"));
                }
                liner = Some((d, text));
            }
        }
    }
    let mut bolt = None;
    for b in bolt_profiles(model, st) {
        for s in &b.segments {
            let (d, t) = to_segment(p, s.nodes.map(|n| nodes[n]));
            if near(&bolt, d) {
                let mut text =
                    format!("Bolt {}: T = {:.1} of {:.1} kN", b.label(), s.axial, s.axial_limit);
                if let Some([q, r]) = s.bond {
                    text += &format!(", bond {:.1} kN/m", (q + t * (r - q)).abs());
                }
                bolt = Some((d, text));
            }
        }
    }
    let mut contact = None;
    for profile in interface_profiles(&model.mesh, st) {
        for w in profile.points.chunks(profile.per_element).flat_map(|e| e.windows(2)) {
            let (d, t) = to_segment(p, [nodes[w[0].node], nodes[w[1].node]]);
            if near(&contact, d) {
                let at = |f: fn(&tensolyth_post::ContactPointRow) -> f64| {
                    f(&w[0].row) + t * (f(&w[1].row) - f(&w[0].row))
                };
                let text = format!(
                    "Interface {}: p = {:.1} kPa, tau = {:.1} kPa, gap {:.2} mm, slip {:.2} mm",
                    profile.tag,
                    at(|r| r.pressure),
                    at(|r| r.shear),
                    1000.0 * at(|r| r.gap),
                    1000.0 * at(|r| r.slip)
                );
                contact = Some((d, text));
            }
        }
    }
    out.extend([liner, bolt, contact].into_iter().flatten().map(|(_, text)| text));
    out
}

/// Show the lines next to the pointer.
pub fn show(ctx: &egui::Context, layer: egui::LayerId, lines: &[String]) {
    egui::show_tooltip_at_pointer(ctx, layer, egui::Id::new("data_tip"), |ui| {
        for line in lines {
            ui.label(line);
        }
    });
}
