//! Window that makes joint networks.

use crate::cad_tools::CadState;
use egui::{Color32, DragValue, Ui};
use tensolyth_cad::{Drawing, JointNetwork, NetworkKind};

/// The network being designed.
pub struct NetworkDesign {
    pub open: bool,
    pub network: JointNetwork,
    pub error: String,
}

impl Default for NetworkDesign {
    fn default() -> Self {
        let kind =
            NetworkKind::Parallel { angle: 30.0, spacing: 2.0, length: 5.0, persistence: 1.0 };
        Self { open: false, network: JointNetwork::new("joints", kind), error: String::new() }
    }
}

fn metres(ui: &mut Ui, v: &mut f64, label: &str) {
    ui.add(DragValue::new(v).prefix(format!("{label} [m]: ")).speed(0.05).range(0.05..=1000.0));
}

fn degrees(ui: &mut Ui, v: &mut f64, label: &str) {
    ui.add(DragValue::new(v).prefix(format!("{label} [deg]: ")).speed(1.0).range(-180.0..=180.0));
}

fn show_kind(ui: &mut Ui, kind: &mut NetworkKind) {
    let starts = [
        (
            "Parallel",
            NetworkKind::Parallel { angle: 30.0, spacing: 2.0, length: 5.0, persistence: 1.0 },
        ),
        (
            "Cross-jointed",
            NetworkKind::CrossJointed { angle: 0.0, spacing: 2.0, cross_spacing: 3.0 },
        ),
        (
            "Baecher",
            NetworkKind::Baecher {
                angle: 45.0,
                angle_deviation: 10.0,
                length: 5.0,
                length_deviation: 1.0,
                intensity: 0.4,
            },
        ),
        ("Voronoi", NetworkKind::Voronoi { size: 3.0 }),
    ];
    ui.horizontal(|ui| {
        for (name, start) in starts {
            let on = std::mem::discriminant(&start) == std::mem::discriminant(kind);
            if ui.selectable_label(on, name).clicked() && !on {
                *kind = start;
            }
        }
    });
    match kind {
        NetworkKind::Parallel { angle, spacing, length, persistence } => {
            degrees(ui, angle, "Angle");
            metres(ui, spacing, "Spacing");
            ui.add(
                DragValue::new(persistence).prefix("Persistence: ").speed(0.01).range(0.05..=1.0),
            )
            .on_hover_text("Jointed share of each row. 1 runs through.");
            if *persistence < 1.0 {
                metres(ui, length, "Joint length");
            }
        }
        NetworkKind::CrossJointed { angle, spacing, cross_spacing } => {
            degrees(ui, angle, "Angle of the beds");
            metres(ui, spacing, "Thickness of the beds");
            metres(ui, cross_spacing, "Spacing of the cross joints");
        }
        NetworkKind::Baecher { angle, angle_deviation, length, length_deviation, intensity } => {
            degrees(ui, angle, "Mean angle");
            ui.add(DragValue::new(angle_deviation).prefix("Deviation [deg]: ").range(0.0..=90.0));
            metres(ui, length, "Mean length");
            let most = *length;
            let drag = DragValue::new(length_deviation).prefix("Deviation [m]: ").speed(0.05);
            ui.add(drag.range(0.0..=most));
            ui.add(
                DragValue::new(intensity)
                    .prefix("Intensity [m/m2]: ")
                    .speed(0.01)
                    .range(0.01..=20.0),
            )
            .on_hover_text("Length of joints in each square metre");
        }
        NetworkKind::Voronoi { size } => metres(ui, size, "Block size"),
        NetworkKind::Drawn { joints } => {
            ui.label(format!("{} drawn joints", joints.len()));
        }
    }
}

/// Show the window. Networks go to the drawing, where they can be opened again from the explorer.
pub fn show_network_window(ctx: &egui::Context, cad: &mut CadState, drawing: &mut Drawing) {
    let design = &mut cad.network;
    let mut open = design.open;
    egui::Window::new("Joint Network").open(&mut open).default_width(330.0).show(ctx, |ui| {
        let network = &mut design.network;
        ui.horizontal(|ui| {
            ui.label("Name:");
            ui.text_edit_singleline(&mut network.name);
        });
        show_kind(ui, &mut network.kind);
        if !matches!(network.kind, NetworkKind::Drawn { .. }) {
            ui.add(
                DragValue::new(&mut network.variation)
                    .prefix("Irregularity: ")
                    .speed(0.01)
                    .range(0.0..=1.0),
            )
            .on_hover_text("Random part of spacings and positions");
            ui.horizontal(|ui| {
                ui.add(DragValue::new(&mut network.seed).prefix("Seed: "));
                if ui.button("Another one").clicked() {
                    network.seed = network.seed.wrapping_add(1);
                }
            });
        }
        let mut limited = !network.area.is_empty();
        if ui.checkbox(&mut limited, "Only in a part of the ground").changed() {
            network.area = if limited { quarter(drawing) } else { Vec::new() };
        }
        if let [a, b, c, d] = &mut network.area[..] {
            // A box given by its lower left and upper right corner.
            for (label, corner) in [("From", &mut *a), ("To", &mut *c)] {
                ui.horizontal(|ui| {
                    ui.label(label);
                    ui.add(DragValue::new(&mut corner[0]).prefix("x: ").speed(0.1));
                    ui.add(DragValue::new(&mut corner[1]).prefix("y: ").speed(0.1));
                });
            }
            (*b, *d) = ([c[0], a[1]], [a[0], c[1]]);
        }

        let existing = drawing.networks.iter().position(|n| n.name == network.name);
        let label = if existing.is_some() { "Update" } else { "Add to the drawing" };
        if ui.button(label).clicked() {
            let result = if network.name.trim().is_empty() {
                Err(tensolyth_core::TensoLythError::Cad("give the joint network a name".into()))
            } else {
                drawing.network_joints(network).and_then(|joints| match existing {
                    _ if joints.is_empty() => {
                        Err(tensolyth_core::TensoLythError::Cad("no joint is in the ground".into()))
                    }
                    Some(i) => {
                        drawing.networks[i] = network.clone();
                        Ok(())
                    }
                    None => drawing.add_network(network.clone()),
                })
            };
            design.error = result.err().map(|e| e.to_string()).unwrap_or_default();
            if let (true, None, Some(added)) =
                (design.error.is_empty(), existing, drawing.networks.last())
            {
                design.network.name.clone_from(&added.name);
            }
        }
        if !design.error.is_empty() {
            ui.colored_label(Color32::LIGHT_RED, &design.error);
        }
        ui.weak(
            "Joints much closer than the element size make the mesh fine and the solution slow. \
             The strength is set under Structures after meshing.",
        );
    });
    design.open = open;
}

/// Box in the middle of the ground, half as wide and high.
fn quarter(drawing: &Drawing) -> Vec<[f64; 2]> {
    let points = || drawing.regions.iter().flat_map(|r| &r.vertices);
    let end = |k: usize, low: bool| {
        let all = points().map(|p| p[k]);
        if low {
            all.fold(f64::INFINITY, f64::min)
        } else {
            all.fold(f64::NEG_INFINITY, f64::max)
        }
    };
    let (lo, hi) = ([end(0, true), end(1, true)], [end(0, false), end(1, false)]);
    if !(lo[0] < hi[0]) {
        return vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    }
    let at = |k: usize, t: f64| lo[k] + t * (hi[k] - lo[k]);
    vec![
        [at(0, 0.25), at(1, 0.25)],
        [at(0, 0.75), at(1, 0.25)],
        [at(0, 0.75), at(1, 0.75)],
        [at(0, 0.25), at(1, 0.75)],
    ]
}
