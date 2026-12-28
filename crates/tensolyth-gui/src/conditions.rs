//! Editors for supports, springs, loads, pore pressures, tunnel cores, and shaking of a stage, and
//! for how liners and bolts yield.

use crate::editors::optional_value;
use egui::{DragValue, Id, RichText, Ui};
use egui_plot::{Line, Plot, PlotPoints};
use std::collections::{BTreeMap, BTreeSet};
use tensolyth_model::{
    lay_liner_layers, BoltSpec, Dynamics, EdgeLoad, Fixity, InitialStress, InitialStressMode,
    LinerSpec, LinerStrength, LoadProfile, Model, PoreRule, PrincipalField, Roller, Spring,
    SpringPlace, Stage, WatchPoint,
};

/// Standard gravity [m/s^2].
const G: f64 = 9.81;

/// What is chosen for the next entry of each list.
pub struct Picks {
    support: Fixity,
    support_set: String,
    spring_set: String,
    bed: bool,
    pore_material: String,
    edge: String,
    damping: f64,
    frequencies: [f64; 2],
    record_error: String,
}

impl Default for Picks {
    fn default() -> Self {
        Self {
            support: Fixity::new("", true, true),
            support_set: "bottom".into(),
            spring_set: "bottom".into(),
            bed: true,
            pore_material: String::new(),
            edge: "left".into(),
            damping: 0.02,
            frequencies: [1.0, 5.0],
            record_error: String::new(),
        }
    }
}

fn combo(ui: &mut Ui, id: impl std::hash::Hash, picked: &mut String, options: &[String]) -> bool {
    let before = picked.clone();
    egui::ComboBox::from_id_salt(id).selected_text(picked.as_str()).show_ui(ui, |ui| {
        for o in options {
            ui.selectable_value(picked, o.clone(), o);
        }
    });
    *picked != before
}

/// Rows with a button that removes them. Returns `true` if something changed.
fn rows<T>(
    ui: &mut Ui,
    items: &mut Vec<T>,
    mut show: impl FnMut(&mut Ui, usize, &mut T) -> bool,
) -> bool {
    let mut changed = false;
    let mut i = 0;
    items.retain_mut(|item| {
        let gone = ui
            .horizontal(|ui| {
                changed |= show(ui, i, item);
                ui.small_button("x").clicked()
            })
            .inner;
        i += 1;
        changed |= gone;
        !gone
    });
    changed
}

fn number(ui: &mut Ui, v: &mut f64, name: &str, speed: f64, least: f64) -> bool {
    ui.add(DragValue::new(v).prefix(name).speed(speed).range(least..=f64::MAX)).changed()
}

/// Points such as `0, 1; 5, 2` or one per line.
pub fn parse_points<const N: usize>(text: &str) -> Option<Vec<[f64; N]>> {
    let point = |t: &str| -> Option<[f64; N]> {
        let values =
            t.split([',', ' ', '\t']).filter(|v| !v.is_empty()).map(|v| v.parse::<f64>().ok());
        let values: Option<Vec<f64>> = values.collect();
        values?.try_into().ok()
    };
    let parts = text.split([';', '\n', '\r']).map(str::trim).filter(|t| !t.is_empty());
    parts.map(point).collect()
}

/// Text field for a list of points, which takes effect as soon as it can be read and is sound.
fn points_edit<const N: usize>(
    ui: &mut Ui,
    id: Id,
    points: &mut Vec<[f64; N]>,
    sound: impl Fn(&[[f64; N]]) -> bool,
) -> bool {
    let write = |points: &[[f64; N]]| {
        let one = |p: &[f64; N]| p.map(|v| v.to_string()).join(", ");
        points.iter().map(one).collect::<Vec<_>>().join("; ")
    };
    let typed: Option<String> = ui.data(|d| d.get_temp(id));
    let mut text = typed.unwrap_or_else(|| write(points));
    let read = |text: &str| parse_points::<N>(text).filter(|p| !p.is_empty() && sound(p));
    let color = read(&text).is_none().then_some(egui::Color32::LIGHT_RED);
    let edit = egui::TextEdit::singleline(&mut text).id(id).desired_width(180.0);
    let response = ui.add(edit.text_color_opt(color));
    let mut changed = false;
    if response.changed() {
        if let Some(new) = read(&text).filter(|new| new != points) {
            *points = new;
            changed = true;
        }
    }
    if response.has_focus() {
        ui.data_mut(|d| d.insert_temp(id, text));
    } else {
        ui.data_mut(|d| d.remove::<String>(id));
    }
    changed
}

fn is_increasing(points: &[[f64; 2]]) -> bool {
    points.windows(2).all(|w| w[0][0] < w[1][0])
}

/// Directions that a support holds. Returns `true` if changed.
pub fn show_directions(ui: &mut Ui, f: &mut Fixity) -> bool {
    let mut changed = false;
    if f.roller.is_none() {
        changed |= ui.checkbox(&mut f.ux, "x").changed();
        changed |= ui.checkbox(&mut f.uy, "y").changed();
    }
    changed |= ui.checkbox(&mut f.rz, "rotation").changed();
    let label = match f.roller {
        None => "Along axes",
        Some(Roller::Normal) => "Across surface",
        Some(Roller::Along(_)) => "At angle",
    };
    egui::ComboBox::from_id_salt(ui.next_auto_id()).selected_text(label).show_ui(ui, |ui| {
        for (name, roller) in [
            ("Along axes", None),
            ("Across surface", Some(Roller::Normal)),
            ("At angle", Some(Roller::Along(45.0))),
        ] {
            if ui.selectable_label(name == label, name).clicked() && name != label {
                f.roller = roller;
                (f.ux, f.uy) = (roller.is_none(), roller.is_none());
                changed = true;
            }
        }
    });
    if let Some(Roller::Along(angle)) = &mut f.roller {
        let drag = DragValue::new(angle).suffix("°").range(-180.0..=180.0);
        changed |= ui.add(drag).on_hover_text("Held direction, from the x axis").changed();
    }
    changed
}

/// Supports and springs that belong to one stage. Returns `true` if changed.
fn show_supports(
    ui: &mut Ui,
    st: &mut Stage,
    base: &[Fixity],
    [node_sets, edge_sets]: [&[String]; 2],
    picks: &mut Picks,
) -> bool {
    let mut changed = false;
    ui.label("Supports of the model that hold in this stage:");
    ui.horizontal_wrapped(|ui| {
        let sets: BTreeSet<&String> = base.iter().map(|f| &f.node_set).collect();
        for set in sets {
            let mut on = !st.released.contains(set);
            if ui.checkbox(&mut on, set).changed() {
                st.released.retain(|s| s != set);
                if !on {
                    st.released.push(set.clone());
                }
                changed = true;
            }
        }
    });
    ui.horizontal(|ui| {
        combo(ui, "stage_support", &mut picks.support_set, node_sets);
        show_directions(ui, &mut picks.support);
        let holds = picks.support.ux
            || picks.support.uy
            || picks.support.rz
            || picks.support.roller.is_some();
        let known = holds && node_sets.contains(&picks.support_set);
        let hint = "Holds the nodes where they are when the stage begins, in this stage only";
        if ui.add_enabled(known, egui::Button::new("+ Support")).on_hover_text(hint).clicked() {
            let support = Fixity { node_set: picks.support_set.clone(), ..picks.support.clone() };
            st.fixities.push(support);
            changed = true;
        }
    });
    changed |= rows(ui, &mut st.fixities, |ui, _, f| {
        ui.label(&f.node_set);
        show_directions(ui, f)
    });
    ui.horizontal(|ui| {
        ui.selectable_value(&mut picks.bed, true, "Bed along edges");
        ui.selectable_value(&mut picks.bed, false, "Springs at nodes");
        let sets = if picks.bed { edge_sets } else { node_sets };
        combo(ui, "spring_set", &mut picks.spring_set, sets);
        let known = sets.contains(&picks.spring_set);
        if ui.add_enabled(known, egui::Button::new("+ Spring")).clicked() {
            let set = picks.spring_set.clone();
            let name = (1..).map(|k| format!("spring_{k}"));
            let name = name.into_iter().find(|n| st.springs.iter().all(|s| s.name != *n));
            st.springs.push(Spring {
                name: name.unwrap_or_default(),
                place: if picks.bed { SpringPlace::Bed(set) } else { SpringPlace::Nodes(set) },
                stiffness: [1e4, 0.0],
                compression_only: false,
            });
            changed = true;
        }
    });
    changed |= rows(ui, &mut st.springs, |ui, _, s| {
        ui.label(format!("{} on {}", s.name, s.place.set()));
        let bed = matches!(s.place, SpringPlace::Bed(_));
        let names = if bed { ["kn [kPa/m]: ", "ks: "] } else { ["kx [kN/m]: ", "ky: "] };
        let mut changed = false;
        let other = s.stiffness[1];
        // At least one of both must remain.
        changed |=
            number(ui, &mut s.stiffness[0], names[0], 100.0, if other > 0.0 { 0.0 } else { 1.0 });
        let other = s.stiffness[0];
        changed |=
            number(ui, &mut s.stiffness[1], names[1], 100.0, if other > 0.0 { 0.0 } else { 1.0 });
        if bed {
            changed |= ui.checkbox(&mut s.compression_only, "Compression only").changed();
        }
        changed
    });
    changed
}

/// Traction in world axes and the course of an edge load. Returns `true` if changed.
pub fn show_edge_load(ui: &mut Ui, id: Id, load: &mut EdgeLoad) -> bool {
    let mut changed = false;
    for (v, name) in load.q.iter_mut().zip(["qx: ", "qy: "]) {
        changed |= ui.add(DragValue::new(v).prefix(name)).changed();
    }
    let mut varies = load.profile.is_some();
    let hint =
        "Triangular, trapezoidal, or growing with depth: coordinate and factor of each point";
    if ui.checkbox(&mut varies, "Varies").on_hover_text(hint).changed() {
        let points = vec![[0.0, 1.0], [10.0, 0.0]];
        load.profile = varies.then_some(LoadProfile { vertical: false, points });
        changed = true;
    }
    if let Some(p) = &mut load.profile {
        changed |= ui.selectable_value(&mut p.vertical, false, "x").changed();
        changed |= ui.selectable_value(&mut p.vertical, true, "y").changed();
        changed |= points_edit(ui, id, &mut p.points, is_increasing);
    }
    changed
}

/// Pore pressures that some materials have on their own. Returns `true` if changed.
fn show_pore_rules(
    ui: &mut Ui,
    id: Id,
    rules: &mut BTreeMap<String, PoreRule>,
    materials: &[String],
    picked: &mut String,
) -> bool {
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.label("Pore pressure by material:");
        combo(ui, id.with("material"), picked, materials);
        let can = materials.contains(picked) && !rules.contains_key(picked);
        if ui.add_enabled(can, egui::Button::new("+ Rule")).clicked() {
            rules.insert(picked.clone(), PoreRule::Dry);
            changed = true;
        }
    });
    rules.retain(|material, rule| {
        ui.horizontal(|ui| {
            ui.label(material);
            let kinds = [
                ("Dry", PoreRule::Dry),
                ("Own line", PoreRule::Line { polyline: vec![[0.0, 0.0]], hu: Some(1.0) }),
                ("Ru", PoreRule::Overburden { ru: 0.2 }),
                ("Points", PoreRule::Grid { points: vec![[0.0; 3]] }),
            ];
            for (name, kind) in kinds {
                let on = std::mem::discriminant(&kind) == std::mem::discriminant(rule);
                if ui.selectable_label(on, name).clicked() && !on {
                    *rule = kind;
                    changed = true;
                }
            }
            match rule {
                PoreRule::Dry => {}
                PoreRule::Line { polyline, hu } => {
                    changed |= points_edit(ui, id.with(material), polyline, is_increasing);
                    changed |= optional_value(ui, "Hu", hu, 1.0, 0.01, 0.0..=1.0);
                    if hu.is_none() {
                        ui.weak("from the slope of the line");
                    }
                }
                PoreRule::Overburden { ru } => {
                    let drag = DragValue::new(ru).speed(0.01).range(0.0..=1.0);
                    let hint = "Pore pressure over the weight of the ground above";
                    changed |= ui.add(drag).on_hover_text(hint).changed();
                }
                PoreRule::Grid { points } => {
                    changed |= points_edit(ui, id.with(material), points, |_| true);
                    ui.weak("x, y, p [kPa]; ...");
                }
            }
            let gone = ui.small_button("x").clicked();
            changed |= gone;
            !gone
        })
        .inner
    });
    changed
}

/// Pressure left by excavated regions and softening of those to be excavated. Returns `true` if
/// changed.
fn show_core(ui: &mut Ui, st: &mut Stage, regions: &[i32]) -> bool {
    let mut changed = false;
    let mut share =
        |ui: &mut Ui, shares: &mut BTreeMap<i32, f64>, region: i32, start: f64, least: f64| {
            let mut on = shares.contains_key(&region);
            if ui.checkbox(&mut on, format!("R{region}")).changed() {
                if on {
                    shares.insert(region, start);
                } else {
                    shares.remove(&region);
                }
                changed = true;
            }
            if let Some(v) = shares.get_mut(&region) {
                changed |= ui.add(DragValue::new(v).suffix(" %").range(least..=100.0)).changed();
            }
        };
    let active = |r: &i32| st.active_regions.as_ref().is_none_or(|a| a.contains(r));
    let (inside, gone): (Vec<i32>, Vec<i32>) = regions.iter().partition(|r| active(r));
    // Regions that were put back keep their entry until it is removed here.
    let back: Vec<i32> = st.core_support.keys().copied().filter(|r| !gone.contains(r)).collect();
    if !gone.is_empty() || !back.is_empty() {
        ui.label("Pressure that excavated regions still exert:");
        ui.horizontal_wrapped(|ui| {
            gone.iter().for_each(|&r| share(ui, &mut st.core_support, r, 60.0, 0.0));
            for &r in &back {
                share(ui, &mut st.core_support, r, 60.0, 0.0);
                ui.colored_label(egui::Color32::LIGHT_RED, "is not excavated, please uncheck");
            }
        });
    }
    ui.label("Regions softened before their excavation, stiffness left:");
    ui.horizontal_wrapped(|ui| {
        inside.iter().for_each(|&r| share(ui, &mut st.core_softening, r, 40.0, 0.1));
    });
    changed
}

/// Time and acceleration from a text file with two numbers per line. Other lines are skipped.
fn parse_record(text: &str, unit: f64) -> Result<Vec<[f64; 2]>, String> {
    let line =
        |l: &str| parse_points::<2>(&l.replace(';', " ")).filter(|p| p.len() == 1).map(|p| p[0]);
    let mut points: Vec<[f64; 2]> = text.lines().filter_map(line).collect();
    points.iter_mut().for_each(|p| p[1] *= unit);
    if points.len() < 2 {
        return Err("The file needs lines with a time and an acceleration.".into());
    }
    if !is_increasing(&points) || points.iter().flatten().any(|v| !v.is_finite()) {
        return Err("The times in the file must increase.".into());
    }
    Ok(points)
}

fn show_record(ui: &mut Ui, name: &str, record: &mut Vec<[f64; 2]>, error: &mut String) -> bool {
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.label(name);
        for (label, unit) in [("Load [m/s2]...", 1.0), ("Load [g]...", G)] {
            let hint = "Text or CSV file with a time [s] and an acceleration on each line";
            if !ui.button(label).on_hover_text(hint).clicked() {
                continue;
            }
            let dialog = rfd::FileDialog::new().add_filter("Record", &["csv", "txt", "dat"]);
            let Some(path) = dialog.pick_file() else { continue };
            let text = std::fs::read_to_string(path).map_err(|e| e.to_string());
            match text.and_then(|t| parse_record(&t, unit)) {
                Ok(points) => {
                    *record = points;
                    error.clear();
                    changed = true;
                }
                Err(e) => *error = e,
            }
        }
        if !record.is_empty() && ui.button("Clear").clicked() {
            record.clear();
            changed = true;
        }
        let peak = record.iter().map(|p| p[1].abs()).fold(0.0, f64::max);
        let end = record.last().map_or(0.0, |p| p[0]);
        ui.weak(format!("{} points, {end:.2} s, peak {peak:.2} m/s2", record.len()));
    });
    changed
}

/// Shaking of a stage. Returns `true` if changed.
fn show_dynamics(ui: &mut Ui, st: &mut Stage, edges: &[String], picks: &mut Picks) -> bool {
    let mut changed = false;
    let mut on = st.dynamics.is_some();
    let hint = "Plane strain only. Loads of the stage grow over its duration";
    if ui.checkbox(&mut on, "Dynamic stage").on_hover_text(hint).changed() {
        st.dynamics = on.then(|| Dynamics::new(10.0, 1000));
        if on {
            st.time = None;
        }
        changed = true;
    }
    let Some(d) = &mut st.dynamics else { return changed };
    ui.horizontal(|ui| {
        let drag = DragValue::new(&mut d.duration).suffix(" s").speed(0.1);
        changed |= ui.add(drag.range(1e-3..=1e4)).changed();
        changed |=
            ui.add(DragValue::new(&mut d.steps).prefix("steps: ").range(1..=1_000_000)).changed();
        ui.weak(format!("dt = {:.4} s", d.duration / d.steps as f64));
    });
    changed |= show_record(ui, "Horizontal:", &mut d.record, &mut picks.record_error);
    changed |= show_record(ui, "Vertical:", &mut d.vertical_record, &mut picks.record_error);
    if !picks.record_error.is_empty() {
        ui.colored_label(egui::Color32::LIGHT_RED, &picks.record_error);
    }
    if !d.record.is_empty() {
        Plot::new("base_record").height(90.0).allow_scroll(false).show(ui, |plot| {
            let points: PlotPoints = d.record.iter().copied().collect();
            plot.line(Line::new(points).name("Base acceleration [m/s2]"));
        });
    }

    ui.horizontal(|ui| {
        combo(ui, "dynamic_edge", &mut picks.edge, edges);
        let known = edges.contains(&picks.edge) && !d.open_edges().any(|e| *e == picks.edge);
        ui.add_enabled_ui(known, |ui| {
            let edge = || picks.edge.clone();
            if ui.button("+ Free field").on_hover_text("Vertical side of the model").clicked() {
                d.free_field.push(edge());
                changed = true;
            }
            if ui.button("+ Viscous").on_hover_text("Takes up the waves that reach it").clicked() {
                d.viscous.push(edge());
                changed = true;
            }
            let hint = "Waves leave downwards here, and the record is that of a rock outcrop";
            if ui.button("Compliant base").on_hover_text(hint).clicked() {
                d.compliant_base = Some(edge());
                changed = true;
            }
        });
    });
    changed |= rows(ui, &mut d.free_field, |ui, _, e| {
        ui.label(format!("{e} (free field)"));
        false
    });
    changed |= rows(ui, &mut d.viscous, |ui, _, e| {
        ui.label(format!("{e} (viscous)"));
        false
    });
    let mut base: Vec<String> = d.compliant_base.take().into_iter().collect();
    changed |= rows(ui, &mut base, |ui, _, e| {
        ui.label(format!("{e} (compliant base)"));
        false
    });
    d.compliant_base = base.pop();

    ui.horizontal(|ui| {
        ui.label("Rayleigh:");
        changed |= number(ui, &mut d.rayleigh[0], "mass [1/s]: ", 0.01, 0.0);
        changed |= number(ui, &mut d.rayleigh[1], "stiffness [s]: ", 1e-4, 0.0);
        let hht = DragValue::new(&mut d.hht).prefix("HHT: ").speed(0.01).range(-1.0 / 3.0..=0.0);
        changed |= ui.add(hht).on_hover_text("Numerical damping of fast vibrations").changed();
    });
    ui.horizontal(|ui| {
        ui.add(
            DragValue::new(&mut picks.damping)
                .prefix("Damping ratio: ")
                .speed(0.005)
                .range(0.0..=0.5),
        );
        let [a, b] = &mut picks.frequencies;
        ui.label("at");
        ui.add(DragValue::new(a).suffix(" Hz").speed(0.1).range(0.01..=100.0));
        ui.add(DragValue::new(b).suffix(" Hz").speed(0.1).range(0.01..=100.0));
        if ui.button("Set factors").clicked() {
            d.rayleigh = Dynamics::rayleigh_for(picks.damping, picks.frequencies);
            changed = true;
        }
    });
    if ui.button("+ Watched point").on_hover_text("Its motion is recorded").clicked() {
        let mut k = d.watch.len() + 1;
        let name = loop {
            let candidate = format!("point_{k}");
            if !d.watch.iter().any(|w| w.name == candidate) {
                break candidate;
            }
            k += 1;
        };
        d.watch.push(WatchPoint { name, at: [0.0; 2] });
        changed = true;
    }
    changed |= rows(ui, &mut d.watch, |ui, _, w| {
        let mut changed =
            ui.add(egui::TextEdit::singleline(&mut w.name).desired_width(90.0)).changed();
        for (v, name) in w.at.iter_mut().zip(["x: ", "y: "]) {
            changed |= ui.add(DragValue::new(v).prefix(name).speed(0.1)).changed();
        }
        changed
    });
    changed
}

/// Everything about a stage that most stages do not need. Returns `true` if changed.
pub fn show_stage_conditions(
    ui: &mut Ui,
    model: &mut Model,
    selected: usize,
    picks: &mut Picks,
) -> bool {
    let regions = model.mesh.regions();
    let node_sets: Vec<String> = model.mesh.node_sets.keys().cloned().collect();
    let edge_sets: Vec<String> = model.mesh.edge_sets.keys().cloned().collect();
    let materials: Vec<String> = model.materials.keys().cloned().collect();
    let Some(st) = model.stages.get_mut(selected) else { return false };
    let mut changed = false;
    let mut section =
        |ui: &mut Ui, title: &str, used: usize, show: &mut dyn FnMut(&mut Ui) -> bool| {
            let text = match used {
                0 => RichText::new(title),
                n => RichText::new(format!("{title} ({n})")).strong(),
            };
            egui::CollapsingHeader::new(text).id_salt(title).show(ui, |ui| changed |= show(ui));
        };
    let used = st.fixities.len() + st.released.len() + st.springs.len();
    section(ui, "Supports and springs of this stage", used, &mut |ui| {
        show_supports(ui, st, &model.fixities, [&node_sets, &edge_sets], picks)
    });
    section(ui, "Pore pressure rules", st.pore_rules.len(), &mut |ui| {
        let id = Id::new("stage_pore").with(selected);
        show_pore_rules(ui, id, &mut st.pore_rules, &materials, &mut picks.pore_material)
    });
    let used = st.core_support.len() + st.core_softening.len();
    section(ui, "Tunnel core", used, &mut |ui| show_core(ui, st, &regions));
    let used = usize::from(st.dynamics.is_some());
    section(ui, "Shaking", used, &mut |ui| show_dynamics(ui, st, &edge_sets, picks));
    changed
}

/// Principal stresses, stresses locked in, and pore pressure rules before the first stage. Returns
/// `true` if changed.
pub fn show_initial_details(
    ui: &mut Ui,
    initial: &mut InitialStress,
    materials: &[String],
    picked: &mut String,
) -> bool {
    let mut changed = false;
    match initial.mode {
        InitialStressMode::K0Field => {
            ui.horizontal(|ui| {
                let label = "Another K0 out of plane";
                changed |= optional_value(ui, label, &mut initial.k0_z, 0.5, 0.01, 0.0..=5.0);
                for (v, name) in initial.locked.iter_mut().zip(["Locked in, in plane: ", "out: "]) {
                    let drag = DragValue::new(v).prefix(name).suffix(" kPa");
                    let hint = "Horizontal pressure at any depth, such as that of tectonics";
                    changed |= ui.add(drag).on_hover_text(hint).changed();
                }
            });
        }
        InitialStressMode::Field => {
            ui.horizontal(|ui| {
                let mut on = initial.principal.is_some();
                if ui.checkbox(&mut on, "By principal stresses instead").changed() {
                    let start = PrincipalField { s1: 200.0, s3: 100.0, sz: 150.0, angle: 0.0 };
                    initial.principal = on.then_some(start);
                    changed = true;
                }
                let Some(p) = &mut initial.principal else { return };
                changed |= ui
                    .add(DragValue::new(&mut p.s1).prefix("s1: ").range(p.s3..=f64::MAX))
                    .changed();
                changed |= ui
                    .add(DragValue::new(&mut p.s3).prefix("s3: ").range(f64::MIN..=p.s1))
                    .changed();
                changed |= ui.add(DragValue::new(&mut p.sz).prefix("sz: ")).changed();
                let angle = DragValue::new(&mut p.angle).prefix("s1 at: ").suffix("°");
                changed |= ui.add(angle.range(-180.0..=180.0)).changed();
                ui.weak("kPa, compression positive");
            });
        }
        InitialStressMode::Gravity | InitialStressMode::None => {}
    }
    if initial.mode != InitialStressMode::None {
        let id = Id::new("initial_pore");
        changed |= show_pore_rules(ui, id, &mut initial.pore_rules, materials, picked);
    }
    changed
}

/// Position, layers, and strength of a liner. Returns `true` if changed.
pub fn show_liner_details(ui: &mut Ui, l: &mut LinerSpec) -> bool {
    let mut changed = false;
    ui.horizontal(|ui| {
        if let Some(base) = &l.layer_of {
            ui.weak(format!("layer on {base}"));
        }
        let offset =
            DragValue::new(&mut l.offset).prefix("offset [m]: ").speed(0.01).range(-5.0..=5.0);
        let hint = "From the drawn line to the middle of the section, to the left of its direction";
        changed |= ui.add(offset).on_hover_text(hint).changed();
        let given = match l.yields_at {
            Some(LinerStrength::Given { .. }) => l.yields_at,
            _ => Some(LinerStrength::Given { compression: 5000.0, tension: 500.0, moment: 200.0 }),
        };
        for (name, kind) in [
            ("Elastic", None),
            ("Yields: section", Some(LinerStrength::Section)),
            ("Yields: given", given),
        ] {
            changed |= ui.selectable_value(&mut l.yields_at, kind, name).changed();
        }
    });
    if let Some(LinerStrength::Given { compression, tension, moment }) = &mut l.yields_at {
        ui.horizontal(|ui| {
            changed |= number(ui, compression, "compression [kN/m]: ", 50.0, 1.0);
            changed |= number(ui, tension, "tension: ", 10.0, 1.0);
            changed |= number(ui, moment, "moment [kNm/m]: ", 5.0, 0.1);
        });
    }
    changed
}

/// Put another liner on the line of `tag`, installed by no stage yet. Returns its name.
pub fn add_layer(model: &mut Model, tag: &str) -> Option<String> {
    let first = model.liners.get(tag)?;
    let line = first.layer_of.clone().unwrap_or_else(|| tag.to_owned());
    let name = (2..).map(|k| format!("{line}_layer{k}")).find(|n| !model.liners.contains_key(n))?;
    let mut layer = first.clone();
    layer.name.clone_from(&name);
    layer.layer_of = Some(line);
    model.liners.insert(name.clone(), layer);
    lay_liner_layers(&mut model.mesh, &model.liners);
    Some(name)
}

/// Take a layer away again, with its elements.
pub fn remove_layer(model: &mut Model, tag: &str) {
    if model.liners.get(tag).is_none_or(|l| l.layer_of.is_none()) {
        return;
    }
    model.liners.remove(tag);
    model.mesh.blocks.retain(|b| b.tag.as_deref() != Some(tag));
    if let Some(active) = &mut model.initial.active_structures {
        active.remove(tag);
    }
    for stage in &mut model.stages {
        stage.active_structures.remove(tag);
        stage.liner_capacity.remove(tag);
    }
}

/// Slack and friction of a bolt. Returns `true` if changed.
pub fn show_bolt_details(ui: &mut Ui, b: &mut BoltSpec) -> bool {
    let mut changed = false;
    ui.horizontal(|ui| {
        let hint = "Goes slack instead of taking compression, like cables and geogrids";
        changed |= ui.checkbox(&mut b.tension_only, "Tension only").on_hover_text(hint).changed();
        let Some(bond) = &mut b.bond else { return };
        let mut rubs = bond.friction > 0.0;
        let hint =
            "Strength grows with the pressure of the ground: Swellex, Split Set, cable bolts";
        if ui.checkbox(&mut rubs, "Friction").on_hover_text(hint).changed() {
            (bond.friction, bond.perimeter) = if rubs { (30.0, 0.15) } else { (0.0, 0.0) };
            bond.strength = if rubs { bond.strength } else { bond.strength.max(1.0) };
            changed = true;
        }
        if rubs {
            let angle = DragValue::new(&mut bond.friction).suffix("°").range(0.1..=89.0);
            changed |= ui.add(angle).changed();
            let around = DragValue::new(&mut bond.perimeter).prefix("perimeter [m]: ").speed(0.01);
            changed |= ui.add(around.range(0.001..=10.0)).changed();
        }
    });
    changed
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn records_and_points_are_read_from_text() {
        let text = "Station 1\ntime, a\n0.00, 0.1\n0.01;-0.2\n0.02\t0.3\n";
        let record = parse_record(text, 10.0).unwrap();
        assert_eq!(record, [[0.0, 1.0], [0.01, -2.0], [0.02, 3.0]]);
        assert!(parse_record("0 1\n0 2", 1.0).is_err());
        assert!(parse_record("nothing", 1.0).is_err());
        assert_eq!(parse_points::<2>("0,1; 5, 2;"), Some(vec![[0.0, 1.0], [5.0, 2.0]]));
        assert_eq!(parse_points::<3>("0,1; 5, 2"), None);
    }

    #[test]
    fn layers_come_and_go_with_their_elements() {
        let mut model = tensolyth_examples::lined_tunnel().unwrap();
        let first = model.liners.keys().next().unwrap().clone();
        let blocks = model.mesh.blocks.len();
        let name = add_layer(&mut model, &first).unwrap();
        assert_eq!(model.mesh.blocks.len(), blocks + 1);
        let last = model.stages.last_mut().unwrap();
        last.active_structures.insert(name.clone());
        model.validate().unwrap();
        // A layer of a layer lies on the same line.
        let third = add_layer(&mut model, &name).unwrap();
        assert_eq!(model.liners[&third].layer_of.as_ref(), Some(&first));
        remove_layer(&mut model, &third);
        remove_layer(&mut model, &name);
        remove_layer(&mut model, &first);
        assert_eq!(model.mesh.blocks.len(), blocks);
        assert!(model.liners.contains_key(&first), "only layers can be removed");
        model.validate().unwrap();
    }
}
