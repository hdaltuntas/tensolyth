//! Support capacity plots: the forces of a liner against M-N and V-N envelopes of its section.

use eframe::egui;
use egui::Color32;
use egui_plot::{Corner, Legend, Line, MarkerShape, Plot, PlotPoints, Points};
use tensolyth_fem::StageResult;
use tensolyth_model::{ConcreteSection, LinerSection, LinerSpec, Model, SteelSection};
use tensolyth_post::{
    support_capacity, CapacityPoint, SectionPart, Strength, SupportCapacity, SAFETY_FACTORS,
};

/// One hue from light to dark for rising safety factors.
const ENVELOPES: [Color32; 4] = [
    Color32::from_rgb(0x84, 0xb9, 0xf3),
    Color32::from_rgb(0x51, 0x9c, 0xed),
    Color32::from_rgb(0x25, 0x7d, 0xe0),
    Color32::from_rgb(0x17, 0x57, 0xac),
];
const LINER: Color32 = Color32::from_rgb(0xe7, 0x66, 0x24);
const FAILED: Color32 = Color32::from_rgb(235, 40, 40);

pub struct CapacityWindow {
    pub open: bool,
    /// Liner in the plots.
    pub tag: String,
    pub part: SectionPart,
}

impl Default for CapacityWindow {
    fn default() -> Self {
        Self { open: false, tag: String::new(), part: SectionPart::Concrete }
    }
}

impl CapacityWindow {
    /// `stages` are the results up to the stage on display with their index in the model.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        model: Option<&mut Model>,
        stages: &[(usize, &StageResult)],
        locked: bool,
    ) -> bool {
        let mut open = self.open;
        let mut invalidate = false;
        egui::Window::new("Support Capacity (M-N, V-N)").open(&mut open).default_width(720.0).show(
            ctx,
            |ui| {
                let Some(model) = model.filter(|m| !m.liners.is_empty()) else {
                    ui.label("The model has no liners.");
                    return;
                };
                if !model.liners.contains_key(&self.tag) {
                    self.tag = model.liners.keys().next().cloned().unwrap_or_default();
                }
                egui::ComboBox::from_label("Liner").selected_text(self.tag.as_str()).show_ui(
                    ui,
                    |ui| {
                        for tag in model.liners.keys() {
                            ui.selectable_value(&mut self.tag, tag.clone(), tag);
                        }
                    },
                );
                if let Some(liner) = model.liners.get_mut(&self.tag) {
                    let before = liner.section.clone();
                    ui.add_enabled_ui(!locked, |ui| edit_section(ui, liner));
                    if liner.yields_at == Some(tensolyth_model::LinerStrength::Section)
                        && liner.section != before
                    {
                        invalidate = true;
                    }
                }
                self.show_plots(ui, model, stages);
            },
        );
        self.open = open;
        invalidate
    }

    fn show_plots(&mut self, ui: &mut egui::Ui, model: &Model, stages: &[(usize, &StageResult)]) {
        let Some(section) = &model.liners[&self.tag].section else { return };
        if let Err(e) = section.validate() {
            ui.colored_label(FAILED, e.to_string());
            return;
        }
        match (&section.concrete, &section.steel) {
            (Some(_), Some(_)) => {
                ui.horizontal(|ui| {
                    ui.label("Show:");
                    ui.selectable_value(&mut self.part, SectionPart::Concrete, "Concrete");
                    ui.selectable_value(&mut self.part, SectionPart::Steel, "Steel");
                });
            }
            (Some(_), None) => self.part = SectionPart::Concrete,
            (None, Some(_)) => self.part = SectionPart::Steel,
            (None, None) => return,
        }
        let capacity = support_capacity(model, stages, &self.tag, self.part);
        let Some(c) = capacity else {
            ui.weak(
                "This liner carries nothing in the selected stage. Solve or choose another stage.",
            );
            return;
        };
        let per = match self.part {
            SectionPart::Concrete => "/m",
            SectionPart::Steel => " each",
        };
        summary(ui, &c);
        ui.columns(2, |ui| {
            let moment = format!("Moment M [kNm{per}]");
            plot(&mut ui[0], "capacity_mn", (&moment, per), &c, Strength::envelope_mn, |p| {
                ([p.m, p.n], p.factor_mn)
            });
            if c.strength.carries_shear() {
                let shear = format!("Shear V [kN{per}]");
                plot(&mut ui[1], "capacity_vn", (&shear, per), &c, Strength::envelope_vn, |p| {
                    ([p.v, p.n_vn], p.factor_vn)
                });
            } else {
                ui[1].weak("Without a shear area, the concrete carries the shear.");
            }
        });
        ui.weak(
            "N is positive in compression. Concrete and steel share the forces by stiffness and stay \
             elastic; young shotcrete has the strength that goes with its stiffness.",
        );
    }
}

fn summary(ui: &mut egui::Ui, c: &SupportCapacity) {
    let tell = |ui: &mut egui::Ui, name: &str, factor: fn(&CapacityPoint) -> f64| {
        let least = c.points.iter().map(factor).fold(f64::INFINITY, f64::min);
        let beyond = c.points.iter().filter(|p| factor(p) < 1.0).count();
        let text = format!("{name}: smallest FS = {least:.2}");
        if beyond > 0 {
            let of = c.points.len();
            ui.colored_label(
                FAILED,
                format!("{text}, {beyond} of {of} points beyond the strength"),
            );
        } else {
            ui.label(text);
        }
    };
    tell(ui, "M-N", |p| p.factor_mn);
    if c.strength.carries_shear() {
        tell(ui, "V-N", |p| p.factor_vn);
    }
}

fn plot(
    ui: &mut egui::Ui,
    id: &str,
    (x, per): (&str, &str),
    c: &SupportCapacity,
    envelope: fn(&Strength, f64) -> Vec<[f64; 2]>,
    place: fn(&CapacityPoint) -> ([f64; 2], f64),
) {
    Plot::new(id.to_owned())
        // The envelopes leave this corner free.
        .legend(Legend::default().position(Corner::RightBottom))
        .height(320.0)
        .x_axis_label(x.to_owned())
        .y_axis_label(format!("Thrust N [kN{per}]"))
        .show(ui, |plot| {
            for (factor, color) in SAFETY_FACTORS.into_iter().zip(ENVELOPES) {
                let line = Line::new(PlotPoints::from(envelope(&c.strength, factor)));
                plot.line(line.color(color).width(2.0_f32).name(format!("FS = {factor:.1}")));
            }
            let (safe, failed): (Vec<_>, Vec<_>) =
                c.points.iter().map(place).partition(|(_, factor)| *factor >= 1.0);
            let points = |p: Vec<([f64; 2], f64)>| {
                Points::new(PlotPoints::from(p.into_iter().map(|p| p.0).collect::<Vec<_>>()))
            };
            plot.points(points(safe).radius(3.0_f32).color(LINER).name("Liner"));
            if !failed.is_empty() {
                let failed = points(failed).radius(5.0_f32).color(FAILED).shape(MarkerShape::Cross);
                plot.points(failed.name("Beyond strength"));
            }
        });
}

/// Edit what the section is made of. The solver does not use it, so results stay valid.
fn edit_section(ui: &mut egui::Ui, liner: &mut LinerSpec) {
    let Some(section) = &mut liner.section else {
        ui.label("This liner has no strengths yet.");
        if ui
            .button("Enter Strengths")
            .on_hover_text("Starts from a plain section with the A and I of the liner")
            .clicked()
        {
            liner.section = Some(LinerSection::plain(liner));
        }
        return;
    };
    let value = |ui: &mut egui::Ui, v: &mut f64, name: &str, speed: f64, least: f64| {
        let drag = egui::DragValue::new(v).prefix(format!("{name}: ")).speed(speed);
        ui.add(drag.range(least..=1e12).max_decimals(8));
    };
    egui::CollapsingHeader::new("Section and strengths").default_open(true).show(ui, |ui| {
        let mut on = section.concrete.is_some();
        if ui.checkbox(&mut on, "Concrete / shotcrete").changed() {
            section.concrete = on.then_some(ConcreteSection {
                thickness: 0.25,
                e: 2.5e7,
                compressive: 25e3,
                tensile: 2.5e3,
            });
        }
        if let Some(c) = &mut section.concrete {
            ui.horizontal(|ui| {
                value(ui, &mut c.thickness, "t [m]", 0.01, 0.01);
                value(ui, &mut c.e, "E [kPa]", 1e5, 1.0);
                value(ui, &mut c.compressive, "fc [kPa]", 100.0, 1.0);
                value(ui, &mut c.tensile, "ft [kPa]", 10.0, 0.0);
            });
        }
        let mut on = section.steel.is_some();
        if ui.checkbox(&mut on, "Steel ribs, reinforcement, or sheet piles").changed() {
            // HEB 140 in the middle.
            section.steel = on.then_some(SteelSection {
                e: 2.1e8,
                area: 0.004,
                inertia: 1.5e-5,
                height: 0.14,
                shear_area: 0.0013,
                yield_strength: 275e3,
                spacing: 1.5,
                offset: 0.0,
            });
        }
        if let Some(s) = &mut section.steel {
            ui.horizontal(|ui| {
                value(ui, &mut s.area, "A [m2]", 1e-4, 1e-6);
                value(ui, &mut s.inertia, "I [m4]", 1e-6, 1e-10);
                value(ui, &mut s.height, "Height [m]", 0.005, 1e-3);
                value(ui, &mut s.shear_area, "Shear area [m2]", 1e-4, 0.0);
            });
            ui.horizontal(|ui| {
                value(ui, &mut s.e, "E [kPa]", 1e5, 1.0);
                value(ui, &mut s.yield_strength, "fy [kPa]", 1e3, 1.0);
                value(ui, &mut s.spacing, "Spacing [m]", 0.05, 0.01);
                value(ui, &mut s.offset, "Off the middle [m]", 0.005, 0.0);
            });
        }
    });
    if section.concrete.is_none() && section.steel.is_none() {
        liner.section = None;
        return;
    }
    let [ea, ei] = section.stiffness();
    let apart = |a: f64, b: f64| (a / b - 1.0).abs() > 0.05;
    if apart(ea, liner.e * liner.a) || apart(ei, liner.e * liner.i) {
        ui.colored_label(
            Color32::from_rgb(210, 142, 5),
            format!(
                "Solved with EA = {:.2e} kN/m and EI = {:.2e} kNm2/m, but this section has {ea:.2e} \
                 and {ei:.2e}.",
                liner.e * liner.a,
                liner.e * liner.i
            ),
        );
    }
}
