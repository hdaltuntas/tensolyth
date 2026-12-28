//! Full Material Library, RS2-style Stage Manager, Boundary/Load, and Structure Editors.

use crate::conditions::{
    add_layer, parse_points, remove_layer, show_bolt_details, show_directions, show_edge_load,
    show_initial_details, show_liner_details, show_stage_conditions, Picks,
};
use crate::law_editor::{show_advanced_law, show_interface_law, show_weakening};
use crate::stage_bar::add_stage;
use std::collections::{BTreeMap, BTreeSet};
use tensolyth_cad::bond_tag;
use tensolyth_core::{Analysis, Drainage};
use tensolyth_fem::materials::hoek_brown::hb_parameters;
use tensolyth_model::{
    hoek_diederichs_ratio, BoltSpec, ConstitutiveParams, Displacement, DpMatch, EdgeLoad, Fixity,
    FluxBC, GaussOrder, HeadBC, InitialStressMode, InterfaceSpec, LinerSpec, MaterialSpec, Model,
    NonlinearMethod, Stage, StageLoad, StageTime, Suction, WaterCondition,
};

pub struct EditorWindows {
    pub show_materials: bool,
    pub show_stages: bool,
    pub show_boundaries: bool,
    pub show_structures: bool,
    pub show_project_props: bool,

    pub selected_mat: String,
    pub new_mat_name: String,
    pub new_mat_kind: usize, // 0=Elastic, 1=MC, 2=HB, 3=MCC, 4=DP, 5=VM, 6=HS, 7=SS, 8=layered
    pub disturbance_d: f64,

    pub new_stage_name: String,
    pub new_load_edge: String,
    pub new_load_qn: f64,
    pub new_load_qt: f64,
    pub piezo_y: f64,
    pub piezo_poly_text: String,
    pub new_head_set: String,
    pub new_head_val: f64,
    pub new_flux_edge: String,
    pub new_flux_q: f64,
    pub new_sf_set: String,
    pub new_drain_set: String,
    pub new_disp_set: String,
    pub new_disp_ux: String,
    pub new_disp_uy: String,
    pub override_region: i32,
    pub override_mat: String,

    pub new_fix_set: String,
    pub new_fix_ux: bool,
    pub new_fix_uy: bool,
    pub new_fix_rz: bool,

    pub new_iface_name: String,
    pub new_iface_r: f64,
    pub new_iface_tv: f64,
    /// Material to derive an interface from. Empty takes the ground along the interface.
    pub new_iface_soil: String,
    pub iface_error: String,
    pub piezo_error: String,

    pub initial_level: f64,
    pub picks: Picks,
    pub initial_pore_material: String,
}

impl Default for EditorWindows {
    fn default() -> Self {
        Self {
            show_materials: false,
            show_stages: false,
            show_boundaries: false,
            show_structures: false,
            show_project_props: false,
            selected_mat: String::new(),
            new_mat_name: "new_soil".into(),
            new_mat_kind: 1,
            disturbance_d: 0.7,
            new_stage_name: "excavate".into(),
            new_load_edge: "top".into(),
            new_load_qn: 50.0,
            new_load_qt: 0.0,
            piezo_y: 5.0,
            piezo_poly_text: "0,8; 20,4".into(),
            new_head_set: "left".into(),
            new_head_val: 8.0,
            new_flux_edge: "top".into(),
            new_flux_q: 0.0,
            new_sf_set: "right".into(),
            new_drain_set: "bottom".into(),
            new_disp_set: "top".into(),
            new_disp_ux: String::new(),
            new_disp_uy: "-0.01".into(),
            override_region: 1,
            override_mat: String::new(),
            new_fix_set: "bottom".into(),
            new_fix_ux: true,
            new_fix_uy: true,
            new_fix_rz: false,
            new_iface_name: "if_wall".into(),
            new_iface_r: 0.67,
            new_iface_tv: 0.1,
            new_iface_soil: String::new(),
            iface_error: String::new(),
            piezo_error: String::new(),
            initial_level: 0.0,
            picks: Picks::default(),
            initial_pore_material: String::new(),
        }
    }
}

/// Checkbox for a value that is worked out automatically unless given. Returns `true` if changed.
pub fn optional_value(
    ui: &mut egui::Ui,
    label: &str,
    value: &mut Option<f64>,
    start: f64,
    speed: f64,
    range: std::ops::RangeInclusive<f64>,
) -> bool {
    let mut given = value.is_some();
    let mut changed = ui.checkbox(&mut given, label).changed();
    if changed {
        *value = given.then_some(start);
    }
    if let Some(v) = value {
        changed |= ui.add(egui::DragValue::new(v).speed(speed).range(range)).changed();
    }
    changed
}

/// Settings of the stresses before the first stage. Returns `true` if changed.
fn show_initial_stress(
    ui: &mut egui::Ui,
    level: &mut f64,
    model: &mut Model,
    selected: usize,
) -> bool {
    let mut changed = false;
    let initial = &mut model.initial;
    match initial.mode {
        InitialStressMode::Gravity => {
            ui.weak("Self-weight on elastic ground: horizontal stress follows from nu.");
        }
        InitialStressMode::K0Field => {
            ui.horizontal(|ui| {
                let k0 = "One K0 for all";
                changed |= optional_value(ui, k0, &mut initial.k0, 0.5, 0.01, 0.0..=5.0);
                if initial.k0.is_none() {
                    ui.weak("K0 of each material is used.");
                }
            });
            ui.horizontal(|ui| {
                let y = "Surface level y [m]";
                let any = f64::MIN..=f64::MAX;
                changed |= optional_value(ui, y, &mut initial.surface_y, 0.0, 0.1, any);
                if initial.surface_y.is_none() {
                    ui.weak("Top of the ground above each point.");
                }
            });
        }
        InitialStressMode::Field => {
            let field = initial.field.get_or_insert([-100.0, -100.0, -100.0, 0.0]);
            ui.horizontal(|ui| {
                for (v, name) in field.iter_mut().zip(["sxx: ", "syy: ", "szz: ", "txy: "]) {
                    changed |= ui.add(egui::DragValue::new(v).prefix(name)).changed();
                }
                ui.weak("kPa, compression negative");
            });
            let weight = "The ground has self-weight in the stages";
            changed |= ui.checkbox(&mut initial.gravity, weight).changed();
        }
        InitialStressMode::None => return false,
    }

    ui.horizontal(|ui| {
        ui.label("Initial water:");
        let summary = match &initial.water {
            WaterCondition::None => "dry".to_string(),
            WaterCondition::PiezoLine { polyline } => match polyline[..] {
                [[_, y]] => format!("level y = {y:.2} m"),
                _ => format!("piezometric line of {} points", polyline.len()),
            },
            WaterCondition::Seepage { .. } => "seepage".to_string(),
        };
        ui.strong(summary);
        if ui.button("Dry").clicked() && initial.water != WaterCondition::None {
            initial.water = WaterCondition::None;
            changed = true;
        }
        ui.add(egui::DragValue::new(level).prefix("y: ").speed(0.1));
        if ui.button("Set level").clicked() {
            if let Ok(water) = WaterCondition::piezo(vec![[0.0, *level]]) {
                initial.water = water;
                changed = true;
            }
        }
        if let Some(stage) = model.stages.get(selected) {
            let hint = "Copy the piezometric line or seepage conditions of the selected stage";
            let copy = ui.button(format!("As in stage {}", selected + 1)).on_hover_text(hint);
            if copy.clicked() && initial.water != stage.water {
                initial.water = stage.water.clone();
                changed = true;
            }
        }
    });
    changed
}

/// Stiffness of the shotcrete linings installed in a stage. Returns `true` if changed.
fn show_curing(
    ui: &mut egui::Ui,
    stages: &mut [Stage],
    selected: usize,
    liners: &std::collections::BTreeMap<String, LinerSpec>,
) -> bool {
    let mut changed = false;
    let cures = |l: &LinerSpec| l.shotcrete_ea > 0.0 || l.shotcrete_ei > 0.0;
    for (tag, liner) in liners.iter().filter(|(_, l)| cures(l)) {
        if !stages[selected].active_structures.contains(tag) {
            continue;
        }
        let earlier = stages[..selected].iter().any(|s| s.active_structures.contains(tag));
        let own = if earlier { 100.0 } else { liner.initial_capacity_percent };
        ui.horizontal(|ui| {
            let mut value = stages[selected].liner_capacity.get(tag).copied();
            let label = format!("Shotcrete stiffness of {tag} [%]");
            if optional_value(ui, &label, &mut value, own, 1.0, 1.0..=100.0) {
                match value {
                    Some(v) => stages[selected].liner_capacity.insert(tag.clone(), v),
                    None => stages[selected].liner_capacity.remove(tag),
                };
                changed = true;
            }
            if value.is_none() {
                ui.weak(format!("{own:.0}"));
            }
        });
    }
    changed
}

/// Interactive Material Editor (all 6 constitutive models + drainage + hydraulics +
/// Hoek-Brown live preview & blast disturbance copy wizard + region material assignment).
/// Returns `true` if model was modified.
pub fn show_material_editor(
    ctx: &egui::Context,
    ed: &mut EditorWindows,
    model: &mut Model,
) -> bool {
    if !ed.show_materials {
        return false;
    }
    let mut modified = false;
    let mut open = ed.show_materials;
    egui::Window::new("Material Library & Region Assignment")
        .open(&mut open)
        .default_size([520.0, 440.0])
        .show(ctx, |ui| {
            // Add new material bar.
            ui.horizontal(|ui| {
                ui.label("New:");
                ui.add(egui::TextEdit::singleline(&mut ed.new_mat_name).desired_width(110.0));
                let kinds = [
                    "Elastic",
                    "Mohr-Coulomb",
                    "Hoek-Brown",
                    "Modified Cam-Clay",
                    "Drucker-Prager",
                    "Von Mises",
                    "Hardening Soil",
                    "Soft Soil",
                    "Layered elastic",
                ];
                egui::ComboBox::from_id_salt("new_mat_kind")
                    .selected_text(kinds[ed.new_mat_kind])
                    .show_ui(ui, |ui| {
                        for (i, k) in kinds.iter().enumerate() {
                            ui.selectable_value(&mut ed.new_mat_kind, i, *k);
                        }
                    });
                if ui.button("Add").clicked() && !ed.new_mat_name.trim().is_empty() {
                    let name = unused_name(&model.materials, ed.new_mat_name.trim());
                    let spec = match ed.new_mat_kind {
                        0 => MaterialSpec::elastic(&name, 3e4, 0.3, 18.0),
                        1 => MaterialSpec::mohr_coulomb(&name, 5e4, 0.3, 15.0, 28.0, 0.0, 19.0)
                            .with_rankine_apex(true),
                        2 => MaterialSpec::hoek_brown(
                            &name, 2e6, 0.25, 2e4, 45.0, 10.0, 0.0, 5.0, 25.0,
                        ),
                        3 => MaterialSpec::mcc(
                            &name,
                            0.25,
                            1.2,
                            0.2,
                            0.04,
                            1.0,
                            1.2,
                            18.0,
                            19.0,
                            Drainage::Drained,
                        ),
                        4 => MaterialSpec::drucker_prager(
                            &name,
                            5e4,
                            0.3,
                            15.0,
                            28.0,
                            0.0,
                            DpMatch::PlaneStrain,
                            19.0,
                        ),
                        5 => MaterialSpec::von_mises(&name, 5e4, 0.3, 100.0, 0.0, 19.0),
                        6 => MaterialSpec::hardening_soil(&name, 3e4, 5.0, 32.0, 19.0),
                        7 => MaterialSpec::soft_soil(&name, 0.1, 0.02, 5.0, 25.0, 16.0),
                        _ => MaterialSpec::elastic(&name, 0.0, 0.0, 25.0).with_params(
                            ConstitutiveParams::TransverselyIsotropic {
                                e: 1e7,
                                e_n: 5e6,
                                nu: 0.2,
                                nu_n: 0.2,
                                g_n: 2e6,
                                angle: 0.0,
                            },
                        ),
                    };
                    ed.selected_mat = name.clone();
                    model.materials.insert(name, spec);
                    modified = true;
                }
            });
            ui.separator();

            // Select material to edit.
            let names: Vec<String> = model.materials.keys().cloned().collect();
            if !names.contains(&ed.selected_mat) {
                ed.selected_mat = names.first().cloned().unwrap_or_default();
            }
            ui.horizontal(|ui| {
                for n in &names {
                    ui.selectable_value(&mut ed.selected_mat, n.clone(), n);
                }
            });
            ui.separator();

            let mut clone_hb_spec: Option<MaterialSpec> = None;
            if let Some(mat) = model.materials.get_mut(&ed.selected_mat) {
                ui.horizontal(|ui| {
                    if ui
                        .add(
                            egui::DragValue::new(&mut mat.gamma_unsat)
                                .prefix("gamma_unsat: ")
                                .range(0.0..=50.0),
                        )
                        .changed()
                    {
                        modified = true;
                    }
                    if ui
                        .add(
                            egui::DragValue::new(&mut mat.gamma_sat)
                                .prefix("gamma_sat: ")
                                .range(0.0..=50.0),
                        )
                        .changed()
                    {
                        modified = true;
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Drainage:");
                    for d in [
                        Drainage::Drained,
                        Drainage::UndrainedA,
                        Drainage::UndrainedB,
                        Drainage::UndrainedC,
                    ] {
                        if ui.selectable_value(&mut mat.drainage, d, format!("{d:?}")).changed() {
                            modified = true;
                        }
                    }
                });
                ui.horizontal(|ui| {
                    if ui
                        .add(
                            egui::DragValue::new(&mut mat.k_sat[0])
                                .prefix("kx [m/s]: ")
                                .speed(1e-7)
                                .range(0.0..=1.0),
                        )
                        .changed()
                    {
                        modified = true;
                    }
                    if ui
                        .add(
                            egui::DragValue::new(&mut mat.k_sat[1])
                                .prefix("ky [m/s]: ")
                                .speed(1e-7)
                                .range(0.0..=1.0),
                        )
                        .changed()
                    {
                        modified = true;
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Unsaturated flow:");
                    let [alpha, n, kr_min] = &mut mat.vg;
                    for (v, name, speed, range) in [
                        (alpha, "alpha [1/m]: ", 0.05, 0.001..=100.0),
                        (n, "n: ", 0.02, 1.01..=20.0),
                        (kr_min, "kr min: ", 1e-4, 1e-9..=1.0),
                    ] {
                        let drag = egui::DragValue::new(v).prefix(name).speed(speed).range(range);
                        modified |= ui.add(drag).changed();
                    }
                })
                .response
                .on_hover_text("van Genuchten-Mualem parameters");
                ui.horizontal(|ui| {
                    ui.label("Water storage:");
                    for (v, name, speed, range) in [
                        (&mut mat.k_angle, "kx tilt [deg]: ", 1.0, -90.0..=90.0),
                        (&mut mat.storage, "Ss [1/m]: ", 1e-5, 0.0..=1.0),
                        (&mut mat.porosity, "porosity: ", 0.01, 0.01..=0.95),
                        (&mut mat.residual_saturation, "residual: ", 0.01, 0.0..=0.95),
                    ] {
                        let drag = egui::DragValue::new(v).prefix(name).speed(speed).range(range);
                        modified |= ui.add(drag.max_decimals(7)).changed();
                    }
                })
                .response
                .on_hover_text("Tilt of the permeability axes, and what transient seepage stores");
                modified |= show_suction(ui, mat);
                ui.horizontal(|ui| {
                    let own = mat.default_k0();
                    let label = "K0 (used by the K0 initial stresses)";
                    modified |= optional_value(ui, label, &mut mat.k0, own, 0.01, 0.05..=5.0);
                    if mat.k0.is_none() {
                        ui.weak(format!("{own:.3}"));
                    }
                });
                ui.separator();

                match &mut mat.params {
                    ConstitutiveParams::Elastic { e, nu } => {
                        modified |= ui
                            .add(egui::DragValue::new(e).prefix("E [kPa]: ").speed(500.0))
                            .changed();
                        modified |= ui
                            .add(
                                egui::DragValue::new(nu)
                                    .prefix("nu: ")
                                    .speed(0.01)
                                    .range(-0.9..=0.495),
                            )
                            .changed();
                    }
                    ConstitutiveParams::MohrCoulomb {
                        e, nu, c, phi, psi, rankine_at_apex, ..
                    } => {
                        modified |= ui
                            .add(egui::DragValue::new(e).prefix("E [kPa]: ").speed(500.0))
                            .changed();
                        modified |= ui
                            .add(
                                egui::DragValue::new(nu)
                                    .prefix("nu: ")
                                    .speed(0.01)
                                    .range(-0.9..=0.495),
                            )
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(c).prefix("c [kPa]: ").range(0.0..=1e6))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(phi).prefix("phi [deg]: ").range(0.0..=89.0))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(psi).prefix("psi [deg]: ").range(0.0..=*phi))
                            .changed();
                        modified |= ui
                            .checkbox(rankine_at_apex, "Rankine tension cutoff at apex")
                            .changed();
                    }
                    ConstitutiveParams::HoekBrown { e, nu, sigci, gsi, mi, d, psi } => {
                        modified |= ui
                            .add(egui::DragValue::new(e).prefix("Erm [kPa]: ").speed(1e4))
                            .changed();
                        modified |= ui
                            .add(
                                egui::DragValue::new(nu)
                                    .prefix("nu: ")
                                    .speed(0.01)
                                    .range(-0.9..=0.495),
                            )
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(sigci).prefix("sigci [kPa]: ").speed(500.0))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(gsi).prefix("GSI: ").range(1.0..=100.0))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(mi).prefix("mi: ").range(1.0..=40.0))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(d).prefix("D: ").speed(0.05).range(0.0..=1.0))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(psi).prefix("psi [deg]: ").range(0.0..=45.0))
                            .changed();
                        let (mb, s, a) = hb_parameters(*gsi, *mi, *d);
                        let ratio = hoek_diederichs_ratio(*gsi, *d);
                        ui.colored_label(
                            egui::Color32::LIGHT_BLUE,
                            format!("Live HB: mb={mb:.3}, s={s:.5}, a={a:.3}, Erm/Ei={ratio:.3}"),
                        );
                        ui.horizontal(|ui| {
                            ui.add(
                                egui::DragValue::new(&mut ed.disturbance_d)
                                    .prefix("Blast copy D: ")
                                    .speed(0.05)
                                    .range(0.0..=1.0),
                            );
                            if ui.button("Create Disturbed Copy").clicked() {
                                if let Ok(copy) = mat.with_disturbance(ed.disturbance_d, None) {
                                    clone_hb_spec = Some(copy);
                                }
                            }
                        });
                    }
                    ConstitutiveParams::ModifiedCamClay { nu, m, lam, kappa, e0, ocr, .. } => {
                        modified |= ui
                            .add(
                                egui::DragValue::new(nu)
                                    .prefix("nu: ")
                                    .speed(0.01)
                                    .range(-0.9..=0.495),
                            )
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(m).prefix("M: ").speed(0.05).range(0.1..=3.0))
                            .changed();
                        modified |= ui
                            .add(
                                egui::DragValue::new(lam)
                                    .prefix("lambda: ")
                                    .speed(0.01)
                                    .range(0.01..=1.0),
                            )
                            .changed();
                        modified |= ui
                            .add(
                                egui::DragValue::new(kappa)
                                    .prefix("kappa: ")
                                    .speed(0.005)
                                    .range(0.001..=*lam),
                            )
                            .changed();
                        modified |= ui
                            .add(
                                egui::DragValue::new(e0)
                                    .prefix("e0: ")
                                    .speed(0.05)
                                    .range(0.1..=5.0),
                            )
                            .changed();
                        modified |= ui
                            .add(
                                egui::DragValue::new(ocr)
                                    .prefix("OCR: ")
                                    .speed(0.1)
                                    .range(1.0..=20.0),
                            )
                            .changed();
                    }
                    ConstitutiveParams::DruckerPrager { e, nu, c, phi, psi, .. } => {
                        modified |= ui
                            .add(egui::DragValue::new(e).prefix("E [kPa]: ").speed(500.0))
                            .changed();
                        modified |= ui
                            .add(
                                egui::DragValue::new(nu)
                                    .prefix("nu: ")
                                    .speed(0.01)
                                    .range(-0.9..=0.495),
                            )
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(c).prefix("c [kPa]: ").range(0.0..=1e6))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(phi).prefix("phi [deg]: ").range(0.0..=89.0))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(psi).prefix("psi [deg]: ").range(0.0..=*phi))
                            .changed();
                    }
                    ConstitutiveParams::VonMises { e, nu, sy, h } => {
                        modified |= ui
                            .add(egui::DragValue::new(e).prefix("E [kPa]: ").speed(500.0))
                            .changed();
                        modified |= ui
                            .add(
                                egui::DragValue::new(nu)
                                    .prefix("nu: ")
                                    .speed(0.01)
                                    .range(-0.9..=0.495),
                            )
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(sy).prefix("sy [kPa]: ").range(1.0..=1e6))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(h).prefix("H [kPa]: ").speed(100.0))
                            .changed();
                    }
                    params => modified |= show_advanced_law(ui, params),
                }
                modified |= show_weakening(ui, mat);
            }
            if let Some(copy) = clone_hb_spec {
                let n = copy.name.clone();
                model.materials.insert(n.clone(), copy);
                ed.selected_mat = n;
                modified = true;
            }

            ui.separator();
            ui.strong("Region Material Assignment");
            let mat_names: Vec<String> = model.materials.keys().cloned().collect();
            for r in model.mesh.regions() {
                let current = model
                    .region_material
                    .entry(r)
                    .or_insert_with(|| mat_names.first().cloned().unwrap_or_default());
                ui.horizontal(|ui| {
                    ui.label(format!("Region {r}:"));
                    egui::ComboBox::from_id_salt(format!("reg_mat_{r}"))
                        .selected_text(current.as_str())
                        .show_ui(ui, |ui| {
                            for mn in &mat_names {
                                if ui.selectable_value(current, mn.clone(), mn).changed() {
                                    modified = true;
                                }
                            }
                        });
                });
            }
        });
    ed.show_materials = open;
    modified
}

/// RS2-style Stage Manager (initial stress + ordered stages with timeline, region excavation,
/// support activation, load_split, seismic kh/kv, piezo water, loads, and solver settings).
pub fn show_stage_manager(
    ctx: &egui::Context,
    ed: &mut EditorWindows,
    model: &mut Model,
    selected_stage: &mut usize,
) -> bool {
    if !ed.show_stages {
        return false;
    }
    let mut modified = false;
    let mut open = ed.show_stages;
    let all_regions = model.mesh.regions();
    let all_structs: Vec<String> =
        model.mesh.structural_blocks().filter_map(|(_, b)| b.tag.clone()).collect();
    let edge_sets: Vec<String> = model.mesh.edge_sets.keys().cloned().collect();
    let node_sets: Vec<String> = model.mesh.node_sets.keys().cloned().collect();
    let mat_names: Vec<String> = model.materials.keys().cloned().collect();
    if ed.override_mat.is_empty() {
        ed.override_mat = mat_names.first().cloned().unwrap_or_default();
    }

    egui::Window::new("Stage Manager & Solver Settings")
        .open(&mut open)
        .default_size([560.0, 480.0])
        .show(ctx, |ui| {
            // Initial Stress section.
            ui.strong("Initial Stress State");
            ui.horizontal(|ui| {
                for mode in [
                    InitialStressMode::Gravity,
                    InitialStressMode::K0Field,
                    InitialStressMode::Field,
                    InitialStressMode::None,
                ] {
                    if ui
                        .selectable_value(&mut model.initial.mode, mode, format!("{mode:?}"))
                        .changed()
                    {
                        // FIX (GUI #5): reset `gravity` cleanly when switching away from Field.
                        if mode != InitialStressMode::Field {
                            model.initial.gravity = false;
                        }
                        if mode == InitialStressMode::Field && model.initial.field.is_none() {
                            model.initial.field = Some([-100.0, -100.0, -100.0, 0.0]);
                        }
                        modified = true;
                    }
                }
            });
            modified |= show_initial_stress(ui, &mut ed.initial_level, model, *selected_stage);
            let picked = &mut ed.initial_pore_material;
            modified |= show_initial_details(ui, &mut model.initial, &mat_names, picked);
            ui.separator();

            // Stage timeline strip.
            ui.horizontal_wrapped(|ui| {
                for (i, st) in model.stages.iter().enumerate() {
                    ui.selectable_value(selected_stage, i, format!("{}. {}", i + 1, st.name));
                }
                ui.add(egui::TextEdit::singleline(&mut ed.new_stage_name).desired_width(90.0));
                if ui.button("+ Add Stage").clicked() {
                    add_stage(&mut model.stages, ed.new_stage_name.trim());
                    *selected_stage = model.stages.len() - 1;
                    modified = true;
                }
            });
            ui.separator();

            if *selected_stage < model.stages.len() {
                modified |= show_stage_conditions(ui, model, *selected_stage, &mut ed.picks);
                modified |= show_curing(ui, &mut model.stages, *selected_stage, &model.liners);
            }
            if let Some(st) = model.stages.get_mut(*selected_stage) {
                ui.horizontal(|ui| {
                    ui.label("Stage Name:");
                    // Results stay valid under another name, like when renaming in the tabs.
                    ui.text_edit_singleline(&mut st.name);
                    modified |= ui
                        .add(
                            egui::DragValue::new(&mut st.load_split)
                                .prefix("load_split: ")
                                .speed(0.05)
                                .range(0.05..=1.0),
                        )
                        .changed();
                });
                ui.horizontal(|ui| {
                    modified |= ui.checkbox(&mut st.reset_displacements, "Reset disp").changed();
                    if ui.checkbox(&mut st.drained, "Drained (consolidate)").changed() {
                        // Either everything dissipates at once, or it takes its time.
                        st.time = None;
                        modified = true;
                    }
                    modified |= ui
                        .add(
                            egui::DragValue::new(&mut st.seismic_kh)
                                .prefix("kh: ")
                                .speed(0.01)
                                .range(-1.0..=1.0),
                        )
                        .changed();
                    modified |= ui
                        .add(
                            egui::DragValue::new(&mut st.seismic_kv)
                                .prefix("kv: ")
                                .speed(0.01)
                                .range(-1.0..=1.0),
                        )
                        .changed();
                });

                // Active continuum regions (excavation toggles).
                ui.label("Active Regions (uncheck to excavate):");
                let all: BTreeSet<i32> = all_regions.iter().copied().collect();
                let mut active_set = st.active_regions.clone().unwrap_or_else(|| all.clone());
                ui.horizontal_wrapped(|ui| {
                    for &r in &all_regions {
                        let mut on = active_set.contains(&r);
                        if ui.checkbox(&mut on, format!("R{r}")).changed() {
                            if on {
                                active_set.insert(r);
                            } else {
                                active_set.remove(&r);
                            }
                            st.active_regions = (active_set != all).then(|| active_set.clone());
                            modified = true;
                        }
                    }
                });

                // Active structures.
                if !all_structs.is_empty() {
                    ui.label("Active Structures:");
                    ui.horizontal_wrapped(|ui| {
                        for tag in &all_structs {
                            // The grout of a tieback comes and goes with its tendon.
                            let main = tag.strip_suffix("_bond");
                            if main.is_some_and(|m| all_structs.iter().any(|t| t == m)) {
                                continue;
                            }
                            let grout = bond_tag(tag);
                            let parts =
                                [tag, &grout].into_iter().filter(|t| all_structs.contains(t));
                            let mut on = st.active_structures.contains(tag);
                            if ui.checkbox(&mut on, tag).changed() {
                                for part in parts {
                                    if on {
                                        st.active_structures.insert(part.clone());
                                    } else {
                                        st.active_structures.remove(part);
                                    }
                                }
                                modified = true;
                            }
                        }
                    });
                }

                // Water (Dry / Piezo line / Seepage).
                ui.horizontal(|ui| {
                    let is_dry = matches!(st.water, WaterCondition::None);
                    if ui.selectable_label(is_dry, "Dry").clicked() && !is_dry {
                        st.water = WaterCondition::None;
                        modified = true;
                    }
                    ui.add(egui::DragValue::new(&mut ed.piezo_y).prefix("Water y [m]: "));
                    if ui.button("Set Piezo").clicked() {
                        if let Ok(w) = WaterCondition::piezo(vec![[0.0, ed.piezo_y]]) {
                            st.water = w;
                            modified = true;
                        }
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Piezo Poly (x,y; ...):");
                    ui.add(
                        egui::TextEdit::singleline(&mut ed.piezo_poly_text).desired_width(140.0),
                    );
                    if ui.button("Apply Poly").clicked() {
                        // A line that misses a point would be another water table.
                        let points = parse_points::<2>(&ed.piezo_poly_text)
                            .ok_or_else(|| "cannot read all points, expected x,y; x,y".to_string());
                        let line = points
                            .and_then(|p| WaterCondition::piezo(p).map_err(|e| e.to_string()));
                        ed.piezo_error.clear();
                        match line {
                            Ok(w) => {
                                st.water = w;
                                modified = true;
                            }
                            Err(e) => ed.piezo_error = e,
                        }
                    }
                });
                if !ed.piezo_error.is_empty() {
                    ui.colored_label(egui::Color32::LIGHT_RED, &ed.piezo_error);
                }
                ui.horizontal(|ui| {
                    ui.label("Seepage Head:");
                    egui::ComboBox::from_id_salt("seep_head_ns")
                        .selected_text(&ed.new_head_set)
                        .show_ui(ui, |ui| {
                            for ns in &node_sets {
                                ui.selectable_value(&mut ed.new_head_set, ns.clone(), ns);
                            }
                        });
                    ui.add(egui::DragValue::new(&mut ed.new_head_val).prefix("h: "));
                    if ui.button("+ Head").clicked() && node_sets.contains(&ed.new_head_set) {
                        let bc =
                            HeadBC { node_set: ed.new_head_set.clone(), head: ed.new_head_val };
                        match &mut st.water {
                            WaterCondition::Seepage { head_bcs, .. } => head_bcs.push(bc),
                            _ => {
                                st.water = WaterCondition::Seepage {
                                    head_bcs: vec![bc],
                                    flux_bcs: Vec::new(),
                                    seepage_faces: Vec::new(),
                                };
                            }
                        }
                        modified = true;
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Flux / Face:");
                    egui::ComboBox::from_id_salt("seep_flux_es")
                        .selected_text(&ed.new_flux_edge)
                        .show_ui(ui, |ui| {
                            for es in &edge_sets {
                                ui.selectable_value(&mut ed.new_flux_edge, es.clone(), es);
                            }
                        });
                    ui.add(egui::DragValue::new(&mut ed.new_flux_q).prefix("q: ").speed(1e-6));
                    if ui.button("+ Flux").clicked() && edge_sets.contains(&ed.new_flux_edge) {
                        let fbc = FluxBC { edge_set: ed.new_flux_edge.clone(), q: ed.new_flux_q };
                        if let WaterCondition::Seepage { flux_bcs, .. } = &mut st.water {
                            flux_bcs.push(fbc);
                            modified = true;
                        }
                    }
                    egui::ComboBox::from_id_salt("seep_face_ns")
                        .selected_text(&ed.new_sf_set)
                        .show_ui(ui, |ui| {
                            for ns in &node_sets {
                                ui.selectable_value(&mut ed.new_sf_set, ns.clone(), ns);
                            }
                        });
                    if ui.button("+ Face").clicked() && node_sets.contains(&ed.new_sf_set) {
                        match &mut st.water {
                            WaterCondition::Seepage { seepage_faces, .. } => {
                                if !seepage_faces.contains(&ed.new_sf_set) {
                                    seepage_faces.push(ed.new_sf_set.clone());
                                }
                            }
                            _ => {
                                st.water = WaterCondition::Seepage {
                                    head_bcs: Vec::new(),
                                    flux_bcs: Vec::new(),
                                    seepage_faces: vec![ed.new_sf_set.clone()],
                                };
                            }
                        }
                        modified = true;
                    }
                });
                modified |= show_seepage_conditions(ui, &mut st.water);
                modified |= show_time(ui, st, &node_sets, &mut ed.new_drain_set);

                // Per-stage Material Overrides.
                ui.separator();
                ui.horizontal(|ui| {
                    ui.label("Material Override:");
                    ui.add(egui::DragValue::new(&mut ed.override_region).prefix("R"));
                    egui::ComboBox::from_id_salt("override_mat_cb")
                        .selected_text(&ed.override_mat)
                        .show_ui(ui, |ui| {
                            for mn in &mat_names {
                                ui.selectable_value(&mut ed.override_mat, mn.clone(), mn);
                            }
                        });
                    if ui.button("Set").clicked() && mat_names.contains(&ed.override_mat) {
                        st.material_override.insert(ed.override_region, ed.override_mat.clone());
                        modified = true;
                    }
                    if !st.material_override.is_empty() && ui.button("Clear").clicked() {
                        st.material_override.clear();
                        modified = true;
                    }
                });

                // Prescribed Stage Displacements.
                ui.horizontal(|ui| {
                    ui.label("Imposed Disp:");
                    egui::ComboBox::from_id_salt("stage_disp_ns")
                        .selected_text(&ed.new_disp_set)
                        .show_ui(ui, |ui| {
                            for ns in &node_sets {
                                ui.selectable_value(&mut ed.new_disp_set, ns.clone(), ns);
                            }
                        });
                    ui.add(
                        egui::TextEdit::singleline(&mut ed.new_disp_ux)
                            .hint_text("ux")
                            .desired_width(48.0),
                    );
                    ui.add(
                        egui::TextEdit::singleline(&mut ed.new_disp_uy)
                            .hint_text("uy")
                            .desired_width(48.0),
                    );
                    if ui.button("+ Disp").clicked() && node_sets.contains(&ed.new_disp_set) {
                        let ux =
                            ed.new_disp_ux.trim().parse::<f64>().ok().filter(|v| v.is_finite());
                        let uy =
                            ed.new_disp_uy.trim().parse::<f64>().ok().filter(|v| v.is_finite());
                        if ux.is_some() || uy.is_some() {
                            st.displacements.push(Displacement {
                                node_set: ed.new_disp_set.clone(),
                                ux,
                                uy,
                            });
                            modified = true;
                        }
                    }
                });
                let mut remove_disp: Option<usize> = None;
                for (di, d) in st.displacements.iter().enumerate() {
                    ui.horizontal(|ui| {
                        ui.monospace(format!("{}: ux={:?}, uy={:?}", d.node_set, d.ux, d.uy));
                        if ui.small_button("x").clicked() {
                            remove_disp = Some(di);
                        }
                    });
                }
                if let Some(di) = remove_disp {
                    st.displacements.remove(di);
                    modified = true;
                }

                // Stage edge loads.
                ui.separator();
                ui.label(format!("Stage Loads ({})", st.loads.len()));
                ui.horizontal(|ui| {
                    egui::ComboBox::from_id_salt("stage_load_edge")
                        .selected_text(&ed.new_load_edge)
                        .show_ui(ui, |ui| {
                            for es in &edge_sets {
                                ui.selectable_value(&mut ed.new_load_edge, es.clone(), es);
                            }
                        });
                    ui.add(egui::DragValue::new(&mut ed.new_load_qn).prefix("qn [kPa]: "));
                    ui.add(egui::DragValue::new(&mut ed.new_load_qt).prefix("qt: "));
                    if ui.button("+ Add Load").clicked() && edge_sets.contains(&ed.new_load_edge) {
                        st.loads.push(StageLoad::Edge(EdgeLoad {
                            edge_set: ed.new_load_edge.clone(),
                            qn: ed.new_load_qn,
                            qt: ed.new_load_qt,
                            ..EdgeLoad::default()
                        }));
                        modified = true;
                    }
                });
                let mut del_load = None;
                for (li, ld) in st.loads.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        let mut value = |ui: &mut egui::Ui, v: &mut f64, name: &str| {
                            modified |= ui.add(egui::DragValue::new(v).prefix(name)).changed();
                        };
                        match ld {
                            StageLoad::Edge(el) => {
                                ui.label(&el.edge_set);
                                value(ui, &mut el.qn, "qn: ");
                                value(ui, &mut el.qt, "qt: ");
                                let id = egui::Id::new(("load_profile", *selected_stage, li));
                                modified |= show_edge_load(ui, id, el);
                            }
                            StageLoad::Point(pl) => {
                                ui.label(match pl.at {
                                    Some([x, y]) => format!("Point ({x:.2}, {y:.2})"),
                                    None => format!("Node {}", pl.node),
                                });
                                value(ui, &mut pl.fx, "Fx: ");
                                value(ui, &mut pl.fy, "Fy: ");
                            }
                        }
                        if ui.small_button("x").clicked() {
                            del_load = Some(li);
                        }
                    });
                }
                if let Some(li) = del_load {
                    st.loads.remove(li);
                    modified = true;
                }
            }

            ui.separator();
            ui.strong("Nonlinear Solver Settings");
            ui.horizontal(|ui| {
                for m in [
                    NonlinearMethod::NewtonRaphson,
                    NonlinearMethod::ModifiedNewton,
                    NonlinearMethod::Hybrid,
                    NonlinearMethod::InitialStiffness,
                ] {
                    modified |= ui
                        .selectable_value(&mut model.settings.method, m, format!("{m:?}"))
                        .changed();
                }
                modified |= ui.checkbox(&mut model.settings.line_search, "Line search").changed();
            });
        });
    ed.show_stages = open;
    modified
}

/// How suction strengthens a material. Returns `true` if changed.
fn show_suction(ui: &mut egui::Ui, mat: &mut MaterialSpec) -> bool {
    let mut changed = false;
    let frictional = mat.friction_angle().is_some_and(|phi| phi > 0.0);
    if !frictional && matches!(mat.suction, Suction::Angle { .. }) {
        mat.suction = Suction::Ignored;
        changed = true;
    }
    ui.horizontal(|ui| {
        ui.label("Suction strength:");
        let limit = match mat.suction {
            Suction::Ignored => 100.0,
            Suction::Saturation { limit } | Suction::Angle { limit, .. } => limit,
        };
        let phi_b = 0.5 * mat.friction_angle().unwrap_or(0.0);
        let mut kinds = vec![
            (Suction::Ignored, "None"),
            (Suction::Saturation { limit }, "Bishop (saturation)"),
        ];
        if frictional {
            kinds.push((Suction::Angle { phi_b, limit }, "phi_b"));
        }
        for (kind, name) in kinds {
            let on = std::mem::discriminant(&kind) == std::mem::discriminant(&mat.suction);
            if ui.selectable_label(on, name).clicked() && !on {
                mat.suction = kind;
                changed = true;
            }
        }
        if let Suction::Angle { phi_b, .. } = &mut mat.suction {
            let drag = egui::DragValue::new(phi_b).prefix("phi_b [deg]: ").speed(0.5);
            changed |= ui.add(drag.range(0.0..=60.0)).changed();
        }
        if let Suction::Saturation { limit } | Suction::Angle { limit, .. } = &mut mat.suction {
            let drag = egui::DragValue::new(limit).prefix("at most [kPa]: ");
            changed |= ui.add(drag.range(0.0..=1e4)).changed();
        }
    });
    changed
}

/// Duration, drains, and sealed surfaces of a stage. Returns `true` if changed.
fn show_time(ui: &mut egui::Ui, st: &mut Stage, sets: &[String], picked: &mut String) -> bool {
    const DAY: f64 = 86_400.0;
    let mut changed = false;
    ui.horizontal(|ui| {
        let mut lasts = st.time.is_some();
        let hint =
            "Excess pore pressures of undrained materials dissipate by flow during the stage";
        if ui.checkbox(&mut lasts, "Takes time").on_hover_text(hint).changed() {
            st.time = lasts.then(|| StageTime::new(30.0 * DAY));
            st.drained &= !lasts;
            changed = true;
        }
        let Some(time) = &mut st.time else { return };
        let mut days = time.duration / DAY;
        let speed = 0.02 * days.max(0.01);
        let drag = egui::DragValue::new(&mut days).suffix(" days").speed(speed);
        if ui.add(drag.range(1e-6..=1e7).max_decimals(4)).changed() {
            time.duration = days * DAY;
            changed = true;
        }
        let drag = egui::DragValue::new(&mut time.steps).prefix("steps: ").range(1..=1000);
        changed |= ui.add(drag).changed();
        let seeps = matches!(st.water, WaterCondition::Seepage { .. });
        if !seeps && time.transient_seepage {
            time.transient_seepage = false;
            changed = true;
        }
        let transient = egui::Checkbox::new(&mut time.transient_seepage, "Transient seepage");
        let hint =
            "Heads start from the stage before instead of being steady at once. For drained \
                    materials: in undrained ones it would count the delay twice";
        changed |= ui.add_enabled(seeps, transient).on_hover_text(hint).changed();
    });
    ui.horizontal(|ui| {
        ui.label("Drains:");
        egui::ComboBox::from_id_salt("drain_set").selected_text(picked.as_str()).show_ui(
            ui,
            |ui| {
                for set in sets {
                    ui.selectable_value(picked, set.clone(), set);
                }
            },
        );
        let known = sets.contains(picked);
        let hint = "The head does not rise above the given one here, and excess pressure leaves";
        if ui.add_enabled(known, egui::Button::new("+ Drain")).on_hover_text(hint).clicked() {
            st.drains.push(HeadBC { node_set: picked.clone(), head: 0.0 });
            changed = true;
        }
        let hint = "Excess pressure does not leave through this free surface";
        let button = ui.add_enabled(known, egui::Button::new("+ Sealed")).on_hover_text(hint);
        if button.clicked() && !st.sealed.contains(picked) {
            st.sealed.push(picked.clone());
            changed = true;
        }
    });
    st.drains.retain_mut(|d| {
        ui.horizontal(|ui| {
            ui.label(format!("{} (drain)", d.node_set));
            changed |=
                ui.add(egui::DragValue::new(&mut d.head).prefix("head: ").speed(0.1)).changed();
            let gone = ui.small_button("x").clicked();
            changed |= gone;
            !gone
        })
        .inner
    });
    st.sealed.retain(|set| {
        ui.horizontal(|ui| {
            ui.label(format!("{set} (sealed)"));
            let gone = ui.small_button("x").clicked();
            changed |= gone;
            !gone
        })
        .inner
    });
    changed
}

/// List the seepage conditions of a stage for editing and deleting. Returns `true` if changed.
fn show_seepage_conditions(ui: &mut egui::Ui, water: &mut WaterCondition) -> bool {
    let WaterCondition::Seepage { head_bcs, flux_bcs, seepage_faces } = water else {
        return false;
    };
    let mut changed = false;
    let mut row = |ui: &mut egui::Ui, set: &str, value: Option<(&mut f64, &str, f64)>| {
        let mut keep = true;
        ui.horizontal(|ui| {
            ui.label(set);
            match value {
                Some((v, name, speed)) => {
                    let drag = egui::DragValue::new(v).prefix(name).speed(speed);
                    changed |= ui.add(drag).changed();
                }
                None => {
                    ui.weak("seepage face");
                }
            }
            if ui.small_button("x").clicked() {
                keep = false;
                changed = true;
            }
        });
        keep
    };
    head_bcs.retain_mut(|h| row(ui, &h.node_set, Some((&mut h.head, "head: ", 0.1))));
    flux_bcs.retain_mut(|f| row(ui, &f.edge_set, Some((&mut f.q, "flux: ", 1e-6))));
    seepage_faces.retain(|s| row(ui, s, None));
    if head_bcs.is_empty() && flux_bcs.is_empty() && seepage_faces.is_empty() {
        *water = WaterCondition::None;
    }
    changed
}

/// Boundary Fixities Editor.
pub fn show_boundary_editor(
    ctx: &egui::Context,
    ed: &mut EditorWindows,
    model: &mut Model,
) -> bool {
    if !ed.show_boundaries {
        return false;
    }
    let mut modified = false;
    let mut open = ed.show_boundaries;
    let node_sets: Vec<String> = model.mesh.node_sets.keys().cloned().collect();
    egui::Window::new("Boundary Fixities").open(&mut open).default_width(380.0).show(ctx, |ui| {
        ui.horizontal(|ui| {
            egui::ComboBox::from_id_salt("fix_set_cb").selected_text(&ed.new_fix_set).show_ui(
                ui,
                |ui| {
                    for ns in &node_sets {
                        ui.selectable_value(&mut ed.new_fix_set, ns.clone(), ns);
                    }
                },
            );
            ui.checkbox(&mut ed.new_fix_ux, "ux");
            ui.checkbox(&mut ed.new_fix_uy, "uy");
            ui.checkbox(&mut ed.new_fix_rz, "rz");
            if ui.button("Add").clicked() && node_sets.contains(&ed.new_fix_set) {
                model.fixities.push(
                    Fixity::new(&ed.new_fix_set, ed.new_fix_ux, ed.new_fix_uy)
                        .with_rz(ed.new_fix_rz),
                );
                modified = true;
            }
        });
        ui.separator();
        let mut rem = None;
        for (i, fx) in model.fixities.iter_mut().enumerate() {
            ui.horizontal(|ui| {
                ui.label(format!("{}:", fx.node_set));
                modified |= show_directions(ui, fx);
                if ui.small_button("x").clicked() {
                    rem = Some(i);
                }
            });
        }
        if let Some(i) = rem {
            model.fixities.remove(i);
            modified = true;
        }
    });
    ed.show_boundaries = open;
    modified
}

/// `wanted`, or that with a number if the name is taken.
fn unused_name<V>(taken: &BTreeMap<String, V>, wanted: &str) -> String {
    let names = (2..).map(|k| format!("{wanted}_{k}"));
    let mut names = std::iter::once(wanted.to_string()).chain(names);
    names.find(|n| !taken.contains_key(n)).unwrap_or_default()
}

/// First free name out of `prefix_1`, `prefix_2`, and so on, counted from how many there are.
fn numbered_name<V>(taken: &BTreeMap<String, V>, prefix: &str) -> String {
    let mut names = (taken.len() + 1..).map(|k| format!("{prefix}_{k}"));
    names.find(|n| !taken.contains_key(n)).unwrap_or_default()
}

/// Interface with a share `r` of the strength of a material, or without one of the weakest ground
/// along the interface of this name.
fn interface_from_soil(
    model: &Model,
    name: &str,
    material: &str,
    r: f64,
    t_v: f64,
) -> Result<InterfaceSpec, String> {
    if name.is_empty() {
        return Err("The interface needs a name.".into());
    }
    let soils: Vec<&MaterialSpec> = match material {
        "" => tensolyth_cad::ground_along(model, name),
        _ => model.materials.get(material).into_iter().collect(),
    };
    if soils.is_empty() {
        return Err(format!("No ground lies along '{name}' in the mesh. Choose a material."));
    }
    let known: Vec<&MaterialSpec> =
        soils.iter().copied().filter(|m| m.has_cohesion_and_friction()).collect();
    if known.is_empty() {
        return Err(format!(
            "'{}' has no cohesion and friction angle to derive a strength from. Choose another \
             material.",
            soils[0].name
        ));
    }
    let specs = known.iter().map(|m| InterfaceSpec::from_soil(name, m, r, t_v, None));
    let specs: Vec<InterfaceSpec> = specs.collect::<Result<_, _>>().map_err(|e| e.to_string())?;
    // Strengths compare at a normal stress of 100 kPa.
    let strength = |s: &InterfaceSpec| s.c + 100.0 * s.phi.to_radians().tan();
    let weakest = specs.into_iter().min_by(|a, b| strength(a).total_cmp(&strength(b)));
    weakest.ok_or_else(|| "No strength was found.".into())
}

/// Structure & Interface Property Editor (Liners, Bolts, Interfaces with `from_soil`).
pub fn show_structure_editor(
    ctx: &egui::Context,
    ed: &mut EditorWindows,
    model: &mut Model,
) -> bool {
    if !ed.show_structures {
        return false;
    }
    let mat_names: Vec<String> = model.materials.keys().cloned().collect();
    let mut modified = false;
    let mut open = ed.show_structures;
    egui::Window::new("Structure & Interface Properties")
        .open(&mut open)
        .default_width(500.0)
        .show(ctx, |ui| {
            if ui
                .button("Sync Missing Mesh Structure / Interface Tags")
                .on_hover_text("Create default property specs for any CAD piles, bolt patterns, or interfaces in the mesh")
                .clicked()
            {
                tensolyth_cad::populate_missing_structure_specs(model);
                modified = true;
            }
            ui.separator();
            ui.strong(format!("Liners ({})", model.liners.len()));
            let mut layer = None;
            for (tag, l) in &mut model.liners {
                // The shotcrete keeps its share of the section.
                let share = [l.shotcrete_ea / (l.e * l.a), l.shotcrete_ei / (l.e * l.i)];
                ui.horizontal(|ui| {
                    ui.label(tag);
                    let mut value = |v: &mut f64, name: &str, speed: f64, least: f64| {
                        let drag = egui::DragValue::new(v).prefix(name).speed(speed);
                        ui.add(drag.range(least..=f64::MAX)).changed()
                    };
                    let mut section = value(&mut l.e, "E: ", 1e5, 1.0);
                    section |= value(&mut l.a, "A: ", 0.01, 1e-6);
                    section |= value(&mut l.i, "I: ", 1e-4, 1e-9);
                    modified |= section | value(&mut l.unit_weight, "gam: ", 0.5, 0.0);
                    if section {
                        l.shotcrete_ea = share[0] * l.e * l.a;
                        l.shotcrete_ei = share[1] * l.e * l.i;
                    }
                });
                ui.horizontal(|ui| {
                    let mut cures = l.shotcrete_ea > 0.0 || l.shotcrete_ei > 0.0;
                    if ui.checkbox(&mut cures, "Shotcrete, cures").changed() {
                        l.set_curing(cures);
                        modified = true;
                    }
                    modified |= ui.checkbox(&mut l.permeable, "Lets water through").changed();
                    if cures {
                        let drag = egui::DragValue::new(&mut l.initial_capacity_percent)
                            .prefix("when installed [%]: ")
                            .range(1.0..=100.0);
                        modified |= ui.add(drag).changed();
                    }
                    let hint = "Another lining along the same line, with stages of its own";
                    if ui.small_button("+ Layer").on_hover_text(hint).clicked() {
                        layer = Some((tag.clone(), true));
                    }
                    if l.layer_of.is_some() && ui.small_button("Remove layer").clicked() {
                        layer = Some((tag.clone(), false));
                    }
                });
                modified |= show_liner_details(ui, l);
            }
            if let Some((tag, add)) = layer {
                if add {
                    add_layer(model, &tag);
                } else {
                    remove_layer(model, &tag);
                }
                modified = true;
            }
            if ui.button("+ Default Liner").clicked() {
                let n = numbered_name(&model.liners, "liner");
                model.liners.insert(
                    n.clone(),
                    LinerSpec {
                        name: n,
                        e: 2.5e7,
                        nu: 0.2,
                        a: 0.25,
                        i: 0.25_f64.powi(3) / 12.0,
                        a_s: (5.0 / 6.0) * 0.25,
                        unit_weight: 24.0,
                        shotcrete_ea: 0.0,
                        shotcrete_ei: 0.0,
                        initial_capacity_percent: 100.0,
                        section: None,
                        permeable: false,
                        yields_at: None,
                        offset: 0.0,
                        layer_of: None,
                    },
                );
                modified = true;
            }
            ui.separator();
            ui.strong(format!("Bolts ({})", model.bolts.len()));
            for (tag, b) in &mut model.bolts {
                ui.horizontal(|ui| {
                    ui.label(tag);
                    modified |= ui.add(egui::DragValue::new(&mut b.ea).prefix("EA: ").speed(1e3)).changed();
                    modified |= ui.add(egui::DragValue::new(&mut b.t_yield).prefix("Ty: ").speed(10.0)).changed();
                    modified |= ui.add(egui::DragValue::new(&mut b.pretension).prefix("Pre: ").speed(5.0)).changed();
                    modified |= ui
                        .add(
                            egui::DragValue::new(&mut b.spacing_out_of_plane)
                                .prefix("Sp: ")
                                .speed(0.1)
                                .range(0.1..=20.0),
                        )
                        .changed();
                });
                modified |= show_bolt_details(ui, b);
                if let Some(ref mut bond) = b.bond {
                    ui.horizontal(|ui| {
                        ui.weak("  grout bond:");
                        modified |= ui
                            .add(egui::DragValue::new(&mut bond.stiffness).prefix("kb: ").speed(1e3))
                            .changed();
                        modified |= ui
                            .add(egui::DragValue::new(&mut bond.strength).prefix("tau: ").speed(5.0))
                            .changed();
                    });
                }
            }
            if ui.button("+ Default Bolt").clicked() {
                let n = numbered_name(&model.bolts, "bolt");
                model.bolts.insert(
                    n.clone(),
                    BoltSpec {
                        name: n,
                        ea: 1e5,
                        t_yield: 250.0,
                        pretension: 0.0,
                        spacing_out_of_plane: 1.5,
                        bond: None,
                        tension_only: false,
                    },
                );
                modified = true;
            }
            ui.separator();
            ui.strong(format!("Interfaces ({})", model.interfaces.len()));
            ui.horizontal(|ui| {
                ui.add(egui::TextEdit::singleline(&mut ed.new_iface_name).desired_width(90.0));
                ui.add(egui::DragValue::new(&mut ed.new_iface_r).prefix("R: ").speed(0.05).range(0.05..=1.0));
                ui.add(egui::DragValue::new(&mut ed.new_iface_tv).prefix("tv: ").speed(0.01).range(0.01..=1.0));
                let along = "ground along it";
                let shown = match ed.new_iface_soil.as_str() {
                    "" => along,
                    name => name,
                };
                egui::ComboBox::from_id_salt("iface_soil").selected_text(shown).show_ui(ui, |ui| {
                    ui.selectable_value(&mut ed.new_iface_soil, String::new(), along);
                    for name in &mat_names {
                        ui.selectable_value(&mut ed.new_iface_soil, name.clone(), name);
                    }
                });
                if ui.button("+ From Soil").clicked() {
                    ed.iface_error.clear();
                    let made = interface_from_soil(
                        model,
                        ed.new_iface_name.trim(),
                        &ed.new_iface_soil,
                        ed.new_iface_r,
                        ed.new_iface_tv,
                    );
                    match made {
                        Ok(spec) => {
                            model.interfaces.insert(spec.name.clone(), spec);
                            modified = true;
                        }
                        Err(e) => ed.iface_error = e,
                    }
                }
            });
            if !ed.iface_error.is_empty() {
                ui.colored_label(egui::Color32::LIGHT_RED, &ed.iface_error);
            }
            for (tag, iface) in &mut model.interfaces {
                ui.horizontal(|ui| {
                    ui.label(format!("{tag}:"));
                    modified |= ui
                        .checkbox(&mut iface.impermeable, "Holds water back")
                        .on_hover_text("Even without a wall along it")
                        .changed();
                    modified |= show_interface_law(ui, tag, iface);
                });
            }
        });
    ed.show_structures = open;
    modified
}

/// Project Properties Editor (Analysis type, Gauss order, nonlinear tolerances & step bounds).
pub fn show_project_properties(
    ctx: &egui::Context,
    ed: &mut EditorWindows,
    model: &mut Model,
) -> bool {
    if !ed.show_project_props {
        return false;
    }
    let mut modified = false;
    let mut open = ed.show_project_props;
    egui::Window::new("Project Properties").open(&mut open).default_width(360.0).show(ctx, |ui| {
        ui.horizontal(|ui| {
            ui.label("Analysis:");
            modified |= ui
                .selectable_value(&mut model.analysis, Analysis::PlaneStrain, "Plane Strain")
                .changed();
            modified |= ui
                .selectable_value(&mut model.analysis, Analysis::Axisymmetric, "Axisymmetric")
                .changed();
        });
        ui.horizontal(|ui| {
            ui.label("Gauss Order:");
            modified |= ui
                .selectable_value(&mut model.settings.gauss_order, GaussOrder::Default, "Default")
                .changed();
            modified |= ui
                .selectable_value(&mut model.settings.gauss_order, GaussOrder::Reduced, "Reduced")
                .on_hover_text("2 x 2 points in Q8, which then does not lock in undrained stages")
                .changed();
            modified |= ui
                .selectable_value(&mut model.settings.gauss_order, GaussOrder::High, "High")
                .changed();
        });
        modified |= ui
            .checkbox(
                &mut model.settings.mixed_undrained,
                "Pore pressures as unknowns when undrained",
            )
            .on_hover_text("Needed for T3 meshes, which are far too stiff without it")
            .changed();
        ui.separator();
        modified |= ui
            .add(
                egui::DragValue::new(&mut model.settings.max_iter)
                    .prefix("max_iter: ")
                    .range(1..=200),
            )
            .changed();
        modified |= ui
            .add(
                egui::DragValue::new(&mut model.settings.tol_force)
                    .prefix("tol_force: ")
                    .speed(1e-4)
                    .range(1e-8..=0.1),
            )
            .changed();
        modified |= ui
            .add(
                egui::DragValue::new(&mut model.settings.dlam0)
                    .prefix("dlam0: ")
                    .speed(0.01)
                    .range(1e-4..=1.0),
            )
            .changed();
        modified |= ui
            .add(
                egui::DragValue::new(&mut model.settings.dlam_min)
                    .prefix("dlam_min: ")
                    .speed(1e-4)
                    .range(1e-6..=0.5),
            )
            .changed();
        modified |= ui
            .add(
                egui::DragValue::new(&mut model.settings.dlam_max)
                    .prefix("dlam_max: ")
                    .speed(0.05)
                    .range(0.01..=1.0),
            )
            .changed();
        if model.settings.dlam_min > model.settings.dlam_max {
            model.settings.dlam_min = model.settings.dlam_max;
        }
        model.settings.dlam0 =
            model.settings.dlam0.clamp(model.settings.dlam_min, model.settings.dlam_max);
        modified |= ui
            .add(
                egui::DragValue::new(&mut model.settings.apex_stiffness_ratio)
                    .prefix("apex_ratio: ")
                    .speed(1e-4)
                    .range(0.0..=1.0),
            )
            .changed();
    });
    ed.show_project_props = open;
    modified
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_entries_do_not_replace_old_ones() {
        let taken = BTreeMap::from([("liner_1".to_string(), ()), ("liner_3".to_string(), ())]);
        assert_eq!(numbered_name(&taken, "liner"), "liner_4");
        assert_eq!(numbered_name(&taken, "bolt"), "bolt_3");
        assert_eq!(unused_name(&taken, "liner_1"), "liner_1_2");
        assert_eq!(unused_name(&taken, "clay"), "clay");
    }

    #[test]
    fn interfaces_come_from_ground_with_a_strength() {
        let mut model = tensolyth_examples::surcharge_elastic().unwrap();
        model.materials.insert("a rock".into(), MaterialSpec::elastic("a rock", 1e6, 0.2, 25.0));
        let clay = MaterialSpec::mohr_coulomb("clay", 1e4, 0.3, 20.0, 25.0, 0.0, 18.0);
        model.materials.insert("clay".into(), clay);
        assert!(interface_from_soil(&model, "seam", "a rock", 0.7, 0.1).is_err());
        assert!(interface_from_soil(&model, "seam", "", 0.7, 0.1).is_err(), "not in the mesh");
        let seam = interface_from_soil(&model, "seam", "clay", 0.5, 0.1).unwrap();
        assert!((seam.c - 10.0).abs() < 1e-9 && seam.phi > 0.0);
    }
}
