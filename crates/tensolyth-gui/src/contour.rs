//! Contours on the mesh: palettes, bands, contour lines, and the range of the colour scale.
//!
//! Elements are split into triangles that share their vertices and go to the GPU as one mesh.
//! A vertex carries its value as a texture coordinate into a one-dimensional palette, so colours
//! and band limits are right inside an element too, which mixing vertex colours would not give.

use crate::PostCache;
use eframe::egui;
use egui::epaint::{Mesh as Triangles, Vertex};
use egui::{Color32, Pos2, Shape, Stroke, TextureHandle, TextureOptions};
use std::collections::HashMap;
use tensolyth_fem::StageResult;
use tensolyth_model::Mesh;
use tensolyth_post::{
    crossing, level_crossings, scale_number as number, widen, OnSide, ScalarField, StressSign,
    Surface,
};
pub use tensolyth_post::{Palette, Range};

/// Texels of a palette without bands.
const SMOOTH: usize = 256;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fill {
    Smooth,
    Bands,
    /// Material colours, for contour lines alone.
    Off,
}

/// Where the ends of the colour scale come from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RangeMode {
    Stage,
    AllStages,
    Custom,
}

/// How contours are drawn.
pub struct ContourSettings {
    pub fill: Fill,
    pub lines: bool,
    /// Number of bands; contour lines run between them.
    pub levels: usize,
    pub palette: Palette,
    /// Palette of pore pressures and heads.
    pub water_palette: Palette,
    pub range: RangeMode,
    /// Custom ranges, each starting out as the range over all stages.
    pub custom: HashMap<(ScalarField, StressSign), Range>,
    /// The palette on the GPU, with the bands it was made for.
    texture: Option<(Palette, Option<usize>, TextureHandle)>,
}

impl Default for ContourSettings {
    fn default() -> Self {
        Self {
            fill: Fill::Smooth,
            lines: false,
            levels: 10,
            palette: Palette::Turbo,
            water_palette: Palette::Blues,
            range: RangeMode::Stage,
            custom: HashMap::new(),
            texture: None,
        }
    }
}

impl ContourSettings {
    pub fn palette_mut(&mut self, field: ScalarField) -> &mut Palette {
        match field {
            ScalarField::Pore | ScalarField::ExcessPore | ScalarField::Head => {
                &mut self.water_palette
            }
            _ => &mut self.palette,
        }
    }

    /// What to draw for a solved stage; `None` if the field has no values to scale it by.
    pub fn prepare(
        &mut self,
        ctx: &egui::Context,
        cache: &mut PostCache,
        mesh: &Mesh,
        stages: &[StageResult],
        stage: usize,
        (field, sign): (ScalarField, StressSign),
    ) -> Option<Contour> {
        let (source, factor) = sign.source(field);
        let signed = |r: Range| if factor < 0.0 { (-r.1, -r.0) } else { r };
        let key = (field, sign);
        let all_needed = match self.range {
            RangeMode::Stage => false,
            RangeMode::AllStages => true,
            RangeMode::Custom => !self.custom.contains_key(&key),
        };
        let mut all: Option<Range> = None;
        if all_needed {
            for i in 0..stages.len() {
                if let Some(r) = cache.field(mesh, stages, i, source).range {
                    all = Some(all.map_or(r, |a| (a.0.min(r.0), a.1.max(r.1))));
                }
            }
        }
        let nodal = cache.field(mesh, stages, stage, source);
        let range = match self.range {
            RangeMode::Stage => signed(nodal.range?),
            RangeMode::AllStages => signed(all?),
            RangeMode::Custom => match self.custom.get(&key) {
                Some(&r) => r,
                None => *self.custom.entry(key).or_insert(widen(signed(all?))),
            },
        };
        let values = nodal.values.iter().map(|v| v * factor).collect();
        let palette = *self.palette_mut(field);
        let levels = self.levels.max(2);
        let bands = (self.fill != Fill::Smooth).then_some(levels);
        Some(Contour {
            values,
            range: widen(range),
            levels,
            fill: self.fill,
            lines: self.lines,
            palette,
            texture: self.texture(ctx, palette, bands),
        })
    }

    fn texture(
        &mut self,
        ctx: &egui::Context,
        palette: Palette,
        bands: Option<usize>,
    ) -> TextureHandle {
        if let Some((p, b, texture)) = &self.texture {
            if (*p, *b) == (palette, bands) {
                return texture.clone();
            }
        }
        let n = bands.unwrap_or(SMOOTH);
        let pixels = (0..n).map(|i| color(palette, i as f64 / (n - 1) as f64)).collect();
        let image = egui::ColorImage { size: [n, 1], pixels };
        let options = match bands {
            Some(_) => TextureOptions::NEAREST,
            None => TextureOptions::LINEAR,
        };
        let texture = ctx.load_texture("contour palette", image, options);
        self.texture = Some((palette, bands, texture.clone()));
        texture
    }

    /// Forget the palette on the GPU, which belongs to one window.
    pub fn drop_texture(&mut self) {
        self.texture = None;
    }

    pub fn show(&mut self, ui: &mut egui::Ui, field: ScalarField, sign: StressSign) {
        ui.horizontal(|ui| {
            ui.label("Palette:");
            let palette = self.palette_mut(field);
            egui::ComboBox::from_id_salt("palette_combo").selected_text(palette.label()).show_ui(
                ui,
                |ui| {
                    for p in Palette::ALL {
                        ui.selectable_value(palette, p, p.label());
                    }
                },
            );
        });
        ui.horizontal(|ui| {
            ui.label("Fill:");
            ui.selectable_value(&mut self.fill, Fill::Smooth, "Smooth");
            ui.selectable_value(&mut self.fill, Fill::Bands, "Bands");
            ui.selectable_value(&mut self.fill, Fill::Off, "Off");
        });
        ui.horizontal(|ui| {
            ui.checkbox(&mut self.lines, "Contour lines");
            if self.lines || self.fill == Fill::Bands {
                ui.add(egui::DragValue::new(&mut self.levels).range(2..=40).prefix("Bands: "));
            }
        });
        ui.horizontal(|ui| {
            ui.label("Scale:");
            ui.selectable_value(&mut self.range, RangeMode::Stage, "Stage")
                .on_hover_text("Range of the selected stage");
            ui.selectable_value(&mut self.range, RangeMode::AllStages, "All stages")
                .on_hover_text("One range for all stages, so that they can be compared");
            ui.selectable_value(&mut self.range, RangeMode::Custom, "Custom")
                .on_hover_text("Range you set, kept for each field");
        });
        if self.range == RangeMode::Custom {
            let mut refit = false;
            if let Some((lo, hi)) = self.custom.get_mut(&(field, sign)) {
                ui.horizontal(|ui| {
                    let span = (*hi - *lo).abs();
                    let speed = if span.is_finite() { (span * 0.005).max(1e-9) } else { 1.0 };
                    ui.add(
                        egui::DragValue::new(lo).speed(speed).range(-1e12..=1e12).prefix("min: "),
                    );
                    ui.add(
                        egui::DragValue::new(hi).speed(speed).range(-1e12..=1e12).prefix("max: "),
                    );
                    refit = ui.button("Fit").on_hover_text("Range over all stages").clicked();
                });
            }
            if refit {
                self.custom.remove(&(field, sign));
            }
        }
    }
}

/// The active elements on the screen.
pub struct Faces(Surface);

/// A place inside one of the triangles.
pub struct Spot {
    pub region: i32,
    corners: [usize; 3],
    weights: [f64; 3],
}

impl std::ops::Deref for Faces {
    type Target = Surface;

    fn deref(&self) -> &Surface {
        &self.0
    }
}

impl Faces {
    pub fn new(mesh: &Mesh, regions: Vec<i32>) -> Self {
        Self(Surface::new(mesh, regions))
    }

    /// Lines where nodal values pass the given levels, each with the index of its level.
    pub fn level_lines(
        &self,
        nodal: &[f64],
        nodes: &[Pos2],
        levels: &[f64],
    ) -> Vec<(usize, [Pos2; 2])> {
        let at = self.place(nodes);
        let values = self.values(nodal);
        let mut lines = Vec::new();
        for (t, _) in &self.triangles {
            for (k, ends) in level_crossings(t.map(|n| values[n]), levels) {
                lines.push((k, ends.map(|(i, j, s)| at[t[i]].lerp(at[t[j]], s as f32))));
            }
        }
        lines
    }

    /// The ground below a point on the screen.
    pub fn find(&self, p: Pos2, nodes: &[Pos2]) -> Option<Spot> {
        let at = self.place(nodes);
        self.triangles.iter().find_map(|&(t, region)| {
            let [a, b, c] = t.map(|n| at[n]);
            let cross = |u: egui::Vec2, v: egui::Vec2| u.x * v.y - u.y * v.x;
            let area = cross(b - a, c - a);
            let w = [cross(b - p, c - p), cross(c - p, a - p), cross(a - p, b - p)];
            let w = w.map(|w| f64::from(w / area));
            let inside = area != 0.0 && w.iter().all(|&w| w >= -1e-4);
            inside.then_some(Spot { region, corners: t, weights: w })
        })
    }

    /// Nodal values at a place in the ground.
    pub fn value(&self, spot: &Spot, nodal: &[f64]) -> f64 {
        let values = self.values(nodal);
        (0..3).map(|i| spot.weights[i] * values[spot.corners[i]]).sum()
    }

    /// Places of all vertices, with the centers of quadrilaterals.
    fn place(&self, nodes: &[Pos2]) -> Vec<Pos2> {
        self.with_centers(nodes, |terms| {
            let sum = terms.iter().fold(egui::Vec2::ZERO, |s, (p, w)| s + p.to_vec2() * *w as f32);
            sum.to_pos2()
        })
    }

    /// Draw the elements at the given places of the nodes on the screen. Without a contour, or
    /// where it has no values, they get the colour of their region.
    pub fn paint(
        &self,
        painter: &egui::Painter,
        nodes: &[Pos2],
        contour: Option<&Contour>,
        region_color: impl Fn(i32) -> Color32,
        show_edges: bool,
    ) {
        let at = self.place(nodes);
        let values = contour.map(|c| self.values(&c.values));
        let has_values =
            |t: &[usize; 3]| values.as_ref().is_some_and(|v| t.iter().all(|&n| v[n].is_finite()));
        let filled = contour.filter(|c| c.fill != Fill::Off);

        let colors: HashMap<i32, Color32> =
            self.regions.iter().map(|&r| (r, region_color(r))).collect();
        let mut plain = Triangles::default();
        for (t, region) in &self.triangles {
            if filled.is_none() || !has_values(t) {
                let first = plain.vertices.len() as u32;
                for &n in t {
                    plain.colored_vertex(at[n], colors[region]);
                }
                plain.add_triangle(first, first + 1, first + 2);
            }
        }
        if !plain.is_empty() {
            painter.add(Shape::mesh(plain));
        }

        if let (Some(c), Some(v)) = (filled, &values) {
            let mut mesh = Triangles::with_texture(c.texture.id());
            mesh.vertices = at
                .iter()
                .zip(v)
                .map(|(&pos, &v)| Vertex {
                    pos,
                    uv: c.uv(if v.is_finite() { v } else { c.range.0 }),
                    color: Color32::WHITE,
                })
                .collect();
            for (t, _) in self.triangles.iter().filter(|(t, _)| has_values(t)) {
                mesh.indices.extend(t.map(|n| n as u32));
            }
            if !mesh.is_empty() {
                painter.add(Shape::mesh(mesh));
            }
        }

        if show_edges {
            let stroke = Stroke::new(0.6_f32, Color32::from_rgba_unmultiplied(15, 20, 25, 160));
            let line = |e: &Vec<usize>| Shape::line(e.iter().map(|&n| at[n]).collect(), stroke);
            painter.extend(self.edges.iter().map(line));
        }

        if let (Some(c), Some(v)) = (contour.filter(|c| c.lines), &values) {
            for (t, _) in self.triangles.iter().filter(|(t, _)| has_values(t)) {
                for (k, ends) in c.crossings(t.map(|n| v[n])) {
                    let ends = ends.map(|(i, j, s)| at[t[i]].lerp(at[t[j]], s as f32));
                    painter.line_segment(ends, c.line_stroke(k));
                }
            }
        }
    }
}

/// The contour of one stage, ready to be drawn.
pub struct Contour {
    pub values: Vec<f64>,
    pub range: Range,
    levels: usize,
    fill: Fill,
    lines: bool,
    palette: Palette,
    texture: TextureHandle,
}

impl Contour {
    /// Place of a value in the palette. Values beyond the range get the colour at its end.
    fn uv(&self, value: f64) -> Pos2 {
        let t = (value - self.range.0) / (self.range.1 - self.range.0);
        let u = match self.fill {
            // The first and last colours sit at the centers of their texels.
            Fill::Smooth => (0.5 + t * (SMOOTH - 1) as f64) / SMOOTH as f64,
            _ => t,
        };
        egui::pos2(u as f32, 0.5)
    }

    /// Value of the contour line between bands `k - 1` and `k`.
    fn level(&self, k: usize) -> f64 {
        self.range.0 + (self.range.1 - self.range.0) * k as f64 / self.levels as f64
    }

    fn line_stroke(&self, k: usize) -> Stroke {
        match self.fill {
            Fill::Off => {
                let color = color(self.palette, k as f64 / self.levels as f64);
                Stroke::new(1.6_f32, color)
            }
            _ => Stroke::new(1.0_f32, Color32::from_rgba_unmultiplied(10, 15, 20, 210)),
        }
    }

    /// Contour lines through a triangle with these values at its corners.
    fn crossings(&self, v: [f64; 3]) -> Vec<(usize, [OnSide; 2])> {
        let lowest = v[0].min(v[1]).min(v[2]);
        let highest = v[0].max(v[1]).max(v[2]);
        let step = (self.range.1 - self.range.0) / self.levels as f64;
        // Levels outside the triangle are skipped without looking at each.
        let first = ((lowest - self.range.0) / step).floor().max(1.0) as usize;
        let mut lines = Vec::new();
        for k in first..self.levels {
            let level = self.level(k);
            if level > highest {
                break;
            }
            lines.extend(crossing(v, level).map(|ends| (k, ends)));
        }
        lines
    }

    /// The colour scale at the top right of the canvas.
    pub fn paint_legend(&self, painter: &egui::Painter, rect: egui::Rect, title: &str, note: &str) {
        let min = rect.right_top() + egui::vec2(-128.0, 28.0);
        let frame = egui::Rect::from_min_size(min, egui::vec2(116.0, 236.0));
        painter.rect_filled(frame, 4.0, Color32::from_rgba_unmultiplied(15, 20, 28, 220));
        let text = |y: f32, text: &str, size: f32, color| {
            painter.text(
                frame.left_top() + egui::vec2(8.0, y),
                egui::Align2::LEFT_TOP,
                text,
                egui::FontId::proportional(size),
                color,
            );
        };
        text(6.0, title, 11.0, Color32::WHITE);
        text(20.0, note, 9.5, Color32::LIGHT_GRAY);

        let bar = egui::Rect::from_min_size(
            frame.left_top() + egui::vec2(10.0, 42.0),
            egui::vec2(16.0, 182.0),
        );
        // The same palette lookup as on the mesh.
        let mut mesh = Triangles::with_texture(self.texture.id());
        for (y, value) in [(bar.top(), self.range.1), (bar.bottom(), self.range.0)] {
            for x in [bar.left(), bar.right()] {
                mesh.vertices.push(Vertex {
                    pos: egui::pos2(x, y),
                    uv: self.uv(value),
                    color: Color32::WHITE,
                });
            }
        }
        mesh.add_triangle(0, 1, 2);
        mesh.add_triangle(1, 3, 2);
        painter.add(Shape::mesh(mesh));

        // Ticks are at band limits where there are bands.
        let banded = self.lines || self.fill != Fill::Smooth;
        let parts = if banded { self.levels.max(2) } else { 5 };
        let every = parts.div_ceil(10).max(1);
        for k in (0..=parts).step_by(every) {
            let t = k as f64 / parts as f64;
            let y = bar.bottom() - t as f32 * bar.height();
            let tick = [egui::pos2(bar.right(), y), egui::pos2(bar.right() + 4.0, y)];
            painter.line_segment(tick, Stroke::new(1.0_f32, Color32::LIGHT_GRAY));
            painter.text(
                egui::pos2(bar.right() + 7.0, y),
                egui::Align2::LEFT_CENTER,
                number(self.range.0 + t * (self.range.1 - self.range.0), self.range),
                egui::FontId::monospace(9.5),
                Color32::LIGHT_GRAY,
            );
        }
    }
}

/// Colour of a palette at `t` from 0 to 1.
fn color(palette: Palette, t: f64) -> Color32 {
    let [r, g, b] = palette.color(t);
    Color32::from_rgb(r, g, b)
}

#[cfg(test)]
mod tests {
    use super::*;
    use tensolyth_cad::{Drawing, ElementShape};

    fn contour(values: Vec<f64>, range: Range, levels: usize) -> Contour {
        let mut settings = ContourSettings::default();
        Contour {
            values,
            range,
            levels,
            fill: Fill::Bands,
            lines: true,
            palette: Palette::Turbo,
            texture: settings.texture(&egui::Context::default(), Palette::Turbo, Some(levels)),
        }
    }

    #[test]
    fn palettes_run_from_low_to_high() {
        let light = |c: Color32| {
            0.2126 * f64::from(c.r()) + 0.7152 * f64::from(c.g()) + 0.0722 * f64::from(c.b())
        };
        for i in 0..50 {
            let (a, b) = (i as f64 / 50.0, (i + 1) as f64 / 50.0);
            assert!(light(color(Palette::Viridis, a)) < light(color(Palette::Viridis, b)));
            assert!(light(color(Palette::Blues, a)) > light(color(Palette::Blues, b)));
        }
        assert_eq!(color(Palette::Viridis, 0.0), Color32::from_rgb(0x44, 0x01, 0x54));
        assert_eq!(color(Palette::Coolwarm, 0.5), Color32::from_rgb(0xdd, 0xdd, 0xdd));
        assert_eq!(color(Palette::Blues, 7.0), Color32::from_rgb(0x08, 0x30, 0x6b));
        for p in [Palette::Turbo, Palette::Jet] {
            let (lo, mid, hi) = (color(p, 0.1), color(p, 0.5), color(p, 0.9));
            assert!(lo.b() > lo.r() && mid.g() > mid.r() && hi.r() > hi.b(), "{p:?}");
        }
    }

    #[test]
    fn triangles_cover_every_element_type() {
        for shape in [ElementShape::T3, ElementShape::T6, ElementShape::Q4, ElementShape::Q8] {
            let mut d = Drawing::new(2.0);
            d.add_rectangle("soil", 1, 0.0, 0.0, 6.0, 4.0);
            let mesh = d.to_mesh(shape.into()).unwrap();
            let faces = Faces::new(&mesh, Surface::active(&mesh, |_| true));
            let at = |p: [f64; 2]| egui::pos2(p[0] as f32, p[1] as f32);
            let nodes: Vec<Pos2> = mesh.coords.iter().map(|&p| at(p)).collect();
            let at = faces.with_centers(&nodes, |t| {
                let sum = t.iter().fold(egui::Vec2::ZERO, |s, (p, w)| s + p.to_vec2() * *w as f32);
                sum.to_pos2()
            });
            let area: f32 = faces
                .triangles
                .iter()
                .map(|(t, _)| {
                    let (u, v) = (at[t[1]] - at[t[0]], at[t[2]] - at[t[0]]);
                    let area = 0.5 * (u.x * v.y - u.y * v.x);
                    assert!(area > 0.0, "{shape:?}");
                    area
                })
                .sum();
            assert!((area - 24.0).abs() < 1e-3, "{shape:?}: {area}");
            let ne: usize = mesh.continuum_blocks().map(|(_, b)| b.ne()).sum();
            let parts = match shape {
                ElementShape::T3 => 1,
                ElementShape::T6 | ElementShape::Q4 => 4,
                ElementShape::Q8 => 8,
            };
            assert_eq!(faces.triangles.len(), parts * ne, "{shape:?}");
            assert!(Faces::new(&mesh, vec![]).triangles.is_empty());
        }
    }

    #[test]
    fn contour_lines_run_between_bands() {
        let c = contour(vec![], (0.0, 10.0), 5);
        // Levels 2, 4, 6, 8; the triangle spans 3 to 7.
        let lines = c.crossings([3.0, 7.0, 3.0]);
        assert_eq!(lines.iter().map(|l| l.0).collect::<Vec<_>>(), [2, 3]);
        assert_eq!(lines[0].1, [(0, 1, 0.25), (1, 2, 0.75)]);
        // A corner exactly on a level or a flat triangle makes no stray points.
        assert_eq!(c.crossings([4.0, 6.0, 5.0]).len(), 1);
        assert!(c.crossings([4.0, 4.0, 4.0]).is_empty());
        assert!(c.crossings([-9.0, -8.0, -7.0]).is_empty());
        assert!(c.crossings([19.0, 18.0, 17.0]).is_empty());
        // Bands change exactly at the levels.
        assert!((c.uv(4.0).x - 0.4).abs() < 1e-6);
    }

    #[test]
    fn scales_are_never_empty() {
        assert_eq!(widen((3.0, -1.0)), (-1.0, 3.0));
        assert_eq!(widen((0.0, 0.0)), (0.0, 1.0));
        assert_eq!(widen((-100.0, -100.0 + 1e-10)).0, -150.0);
        assert_eq!(number(-0.0001, (-10.0, 90.0)), "0.0");
        assert_eq!(number(-52.34, (-100.0, 0.0)), "-52.3");
        assert_eq!(number(0.00123, (0.0, 0.002)), "1.23e-3");
    }
}
