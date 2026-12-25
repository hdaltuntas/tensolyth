//! Strength reduction: what to run it with, its trials as they finish, and the SRF curve.

use eframe::egui;
use egui::Color32;
use egui_plot::{Legend, Line, LineStyle, Plot, PlotPoints, Points, VLine};
use std::collections::BTreeSet;
use tensolyth_fem::{SrfOptions, SrfResult, SrfTrial};
use tensolyth_model::Model;

const STABLE: Color32 = Color32::from_rgb(40, 160, 80);
const FAILED: Color32 = Color32::from_rgb(220, 60, 50);

#[derive(Default)]
pub struct SrfState {
    pub open: bool,
    pub options: SrfOptions,
    /// Trials of the last analysis, filled while it runs.
    pub trials: Vec<SrfTrial>,
    /// Show the critical state in place of the last stage.
    pub show_critical: bool,
    pub picking_area: bool,
    pub first_corner: Option<[f64; 2]>,
}

impl SrfState {
    /// The state that goes with a result from a file.
    pub fn of(result: Option<&SrfResult>) -> Self {
        Self {
            options: result.and_then(|r| r.options.clone()).unwrap_or_default(),
            trials: result.map(|r| r.trials.clone()).unwrap_or_default(),
            ..Default::default()
        }
    }

    pub fn stop_picking(&mut self) {
        self.picking_area = false;
        self.first_corner = None;
    }

    pub fn pick_area_corner(&mut self, at: [f64; 2]) {
        match self.first_corner {
            None => self.first_corner = Some(at),
            Some(first) => {
                self.options.search_area = Some([first, at]);
                self.stop_picking();
            }
        }
    }

    /// Returns `true` if the analysis is to be started.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        model: Option<&Model>,
        result: Option<&SrfResult>,
        running: bool,
    ) -> bool {
        let mut open = self.open;
        let mut run = false;
        egui::Window::new("SRF Stability")
            .open(&mut open)
            .default_width(460.0)
            .show(ctx, |ui| {
                ui.add_enabled_ui(!running, |ui| self.show_options(ui, model));
                let valid = self.options.validate();
                if let Err(e) = &valid {
                    ui.colored_label(FAILED, e.to_string());
                }
                let ready = !running && model.is_some() && valid.is_ok();
                run = ui.add_enabled(ready, egui::Button::new("Run SRF")).clicked();
                ui.separator();
                self.show_curve(ui, result);
            });
        if self.open && !open {
            self.stop_picking();
        }
        self.open = open;
        run
    }

    fn show_options(&mut self, ui: &mut egui::Ui, model: Option<&Model>) {
        let o = &mut self.options;
        let factor = |v, name: &str| {
            egui::DragValue::new(v).speed(0.01).range(0.01..=1000.0).prefix(format!("{name}: "))
        };
        ui.horizontal(|ui| {
            ui.add(factor(&mut o.f_first, "First")).on_hover_text("Factor of the first trial");
            ui.add(factor(&mut o.f_min, "Min")).on_hover_text("Smallest factor to try");
            ui.add(factor(&mut o.f_max, "Max")).on_hover_text("Largest factor to try");
        });
        ui.horizontal(|ui| {
            let tol = egui::DragValue::new(&mut o.tol).speed(0.001).range(0.001..=1.0);
            ui.add(tol.prefix("Tolerance: ")).on_hover_text("Width of the final bracket");
            let growth = egui::DragValue::new(&mut o.growth).speed(0.01).range(1.01..=10.0);
            ui.add(growth.prefix("Growth: "))
                .on_hover_text("Ratio between trials until one of them fails");
            let max = egui::DragValue::new(&mut o.max_bisect).range(0..=60);
            ui.add(max.prefix("Max bisections: "));
        });

        ui.horizontal(|ui| {
            let mut limited = o.search_area.is_some();
            let area = ui.checkbox(&mut limited, "Search area");
            area.on_hover_text("Elements centered outside keep their full strength");
            if limited && o.search_area.is_none() {
                o.search_area = model.and_then(bounds);
            } else if !limited {
                o.search_area = None;
            }
            if let Some([a, b]) = &mut o.search_area {
                for (v, name) in a.iter_mut().zip(["x1: ", "y1: "]) {
                    ui.add(egui::DragValue::new(v).speed(0.1).prefix(name));
                }
                for (v, name) in b.iter_mut().zip(["x2: ", "y2: "]) {
                    ui.add(egui::DragValue::new(v).speed(0.1).prefix(name));
                }
            }
            let pick = ui.toggle_value(&mut self.picking_area, "Pick");
            if pick.on_hover_text("Click two corners in Mesh & Results").clicked() {
                self.first_corner = None;
            }
        });

        let Some(model) = model else { return };
        let mut keep = |title: &str, names: Vec<&String>, kept: &mut BTreeSet<String>| {
            if names.is_empty() {
                return;
            }
            ui.horizontal_wrapped(|ui| {
                ui.label(title);
                for name in names {
                    let mut on = kept.contains(name);
                    if ui.checkbox(&mut on, name).changed() {
                        if on {
                            kept.insert(name.clone());
                        } else {
                            kept.remove(name);
                        }
                    }
                }
            });
        };
        let plastic = model.materials.iter().filter(|(_, m)| m.is_plastic()).map(|(n, _)| n);
        keep("Keep strength of:", plastic.collect(), &mut o.excluded_materials);
        keep("and interfaces:", model.interfaces.keys().collect(), &mut o.excluded_interfaces);
    }

    fn show_curve(&self, ui: &mut egui::Ui, result: Option<&SrfResult>) {
        if self.trials.is_empty() {
            ui.weak("Trials appear here while the analysis runs.");
            return;
        }
        if let Some(r) = result {
            let (lo, hi) = r.bracket;
            ui.strong(format!("Critical SRF = {:.3} (fails at {hi:.3}, stable at {lo:.3})", r.factor));
        }
        let (stable, failed) = curve(&self.trials);
        Plot::new("srf_curve")
            .legend(Legend::default().position(egui_plot::Corner::LeftTop))
            .height(230.0)
            .x_axis_label("SRF")
            .y_axis_label("Max displacement [m]")
            .show(ui, |plot| {
                let line = Line::new(PlotPoints::from(stable.clone())).color(STABLE);
                plot.line(line.name("Stable"));
                let points = |p: Vec<[f64; 2]>| Points::new(PlotPoints::from(p)).radius(4.5_f32);
                plot.points(points(stable).color(STABLE).name("Stable"));
                plot.points(points(failed).color(FAILED).name("No equilibrium"));
                if let Some(r) = result {
                    let line = VLine::new(r.factor).color(Color32::GRAY);
                    plot.vline(line.style(LineStyle::dashed_loose()).name("Critical SRF"));
                }
            });
        ui.weak(
            "Displacements count from the undeformed ground. Without equilibrium there is none, \
             so those trials are marked along the top.",
        );
    }
}

/// Opposite corners of the box around the mesh.
fn bounds(model: &Model) -> Option<[[f64; 2]; 2]> {
    let mut points = model.mesh.coords.iter().copied();
    let first = points.next()?;
    Some(points.fold([first; 2], |[lo, hi], p| {
        [
            [lo[0].min(p[0]), lo[1].min(p[1])],
            [hi[0].max(p[0]), hi[1].max(p[1])],
        ]
    }))
}

/// Stable trials in the order of their factors, and the failed ones above them.
fn curve(trials: &[SrfTrial]) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
    let (stable, failed): (Vec<&SrfTrial>, Vec<_>) = trials.iter().partition(|t| t.converged);
    let mut stable: Vec<_> = stable.iter().map(|t| [t.factor, t.max_disp]).collect();
    stable.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let largest = stable.iter().map(|p| p[1]).fold(0.0, f64::max);
    let top = if largest > 0.0 { 1.1 * largest } else { 1.0 };
    (stable, failed.iter().map(|t| [t.factor, top]).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curve_is_sorted_with_failures_on_top() {
        let trial = |factor, max_disp: f64| SrfTrial {
            factor,
            converged: max_disp.is_finite(),
            max_disp,
        };
        let trials = [trial(1.0, 0.1), trial(2.0, f64::NAN), trial(1.7, 0.5), trial(1.5, 0.2)];
        let (stable, failed) = curve(&trials);
        assert_eq!(stable, [[1.0, 0.1], [1.5, 0.2], [1.7, 0.5]]);
        assert_eq!(failed, [[2.0, 0.55]]);
        assert_eq!(curve(&trials[1..2]).1, [[2.0, 1.0]]);
    }
}
