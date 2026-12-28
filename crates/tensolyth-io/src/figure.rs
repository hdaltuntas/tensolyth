//! Drawings of results: contours of a stage as SVG or DXF, and line charts as SVG.

use crate::report::escape_html as escape;
use dxf::entities::{Entity, EntityType, LwPolyline};
use dxf::enums::{AcadVersion, Units};
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write;
use std::path::Path;
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_fem::StageResult;
use tensolyth_model::{Mesh, Model};
use tensolyth_post::{
    borders, chains, level_crossings, nodal_scalar_field, pressure_head, scale_number, value_range,
    widen, Palette, Range, ScalarField, StressSign, Surface,
};

/// What a figure shows and how.
#[derive(Debug, Clone)]
pub struct Figure {
    pub title: String,
    pub field: ScalarField,
    pub sign: StressSign,
    pub palette: Palette,
    /// Number of colour bands.
    pub levels: usize,
    /// Range of the scale; that of the stage if there is none.
    pub range: Option<Range>,
}

impl Figure {
    pub fn new(title: impl Into<String>, field: ScalarField) -> Self {
        Self {
            title: title.into(),
            field,
            sign: StressSign::default(),
            palette: Palette::Turbo,
            levels: 12,
            range: None,
        }
    }

    fn values(&self, mesh: &Mesh, stage: &StageResult) -> Vec<f64> {
        let (source, factor) = self.sign.source(self.field);
        nodal_scalar_field(mesh, stage, source).into_iter().map(|v| v * factor).collect()
    }

    fn label(&self) -> String {
        match self.sign.note(self.field) {
            "" => self.field.label().into(),
            note => format!("{} ({note})", self.field.label()),
        }
    }
}

/// Part of a triangle whose value is between two levels.
fn band(corners: [([f64; 2], f64); 3], lo: f64, hi: f64) -> Vec<[f64; 2]> {
    let clip = |shape: Vec<([f64; 2], f64)>, level: f64, sign: f64| {
        let mut out = Vec::with_capacity(shape.len() + 1);
        for (i, &(p, v)) in shape.iter().enumerate() {
            let (q, w) = shape[(i + 1) % shape.len()];
            let (a, b) = (sign * (v - level), sign * (w - level));
            if a >= 0.0 {
                out.push((p, v));
            }
            if (a >= 0.0) != (b >= 0.0) {
                let t = a / (a - b);
                out.push(([0, 1].map(|k| p[k] + t * (q[k] - p[k])), level));
            }
        }
        out
    };
    let shape = clip(corners.to_vec(), lo, 1.0);
    clip(shape, hi, -1.0).into_iter().map(|(p, _)| p).collect()
}

const WIDTH: f64 = 1000.0;
const MARGIN: f64 = 24.0;
const LEGEND: f64 = 130.0;
const HEADER: f64 = 52.0;
const FOOTER: f64 = 44.0;

/// Length for a scale bar: 1, 2, or 5 times a power of ten, at most `limit`.
pub fn round_length(limit: f64) -> f64 {
    if !limit.is_finite() || !(limit > 0.0) {
        return 1.0;
    }
    let power = 10_f64.powf(limit.log10().floor());
    [5.0, 2.0, 1.0].map(|m| m * power).into_iter().find(|&l| l <= limit).unwrap_or(power)
}

/// Draw a stage with its contour, supports, water table, scale, and title.
pub fn stage_svg(model: &Model, stage: &StageResult, figure: &Figure) -> String {
    let mesh = &model.mesh;
    let surface = Surface::new(mesh, stage.active_regions.iter().copied().collect());
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    // The whole ground gives the frame, so all stages of a model line up.
    for (_, b) in mesh.continuum_blocks() {
        for &n in &b.conn {
            for k in 0..2 {
                lo[k] = lo[k].min(mesh.coords[n][k]);
                hi[k] = hi[k].max(mesh.coords[n][k]);
            }
        }
    }
    if lo[0] > hi[0] {
        (lo, hi) = ([0.0; 2], [1.0; 2]);
    }
    let size = [0, 1].map(|k| (hi[k] - lo[k]).max(1e-9));
    let scale = ((WIDTH - 2.0 * MARGIN - LEGEND) / size[0]).min(1200.0 / size[1]);
    let height = HEADER + size[1] * scale + FOOTER;
    let place = |p: [f64; 2]| [MARGIN + (p[0] - lo[0]) * scale, HEADER + (hi[1] - p[1]) * scale];
    let path = |points: &[[f64; 2]], close: bool| {
        let mut d = String::new();
        for (i, &p) in points.iter().enumerate() {
            let [x, y] = place(p);
            let _ = write!(d, "{}{x:.2} {y:.2}", if i == 0 { "M" } else { "L" });
        }
        d + if close { "Z" } else { "" }
    };

    let mut out = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {WIDTH} {height:.0}\" font-family=\"system-ui, sans-serif\">\n<rect width=\"{WIDTH}\" height=\"{height:.0}\" fill=\"#ffffff\"/>\n"
    );
    let text = |out: &mut String, x: f64, y: f64, size: f64, anchor: &str, text: &str| {
        let _ = writeln!(
            out,
            "<text x=\"{x:.1}\" y=\"{y:.1}\" font-size=\"{size}\" text-anchor=\"{anchor}\" fill=\"#1e293b\">{}</text>",
            escape(text)
        );
    };
    text(&mut out, MARGIN, 22.0, 17.0, "start", &figure.title);
    text(&mut out, MARGIN, 40.0, 12.0, "start", &format!("{} | {}", stage.name, figure.label()));

    let nodal = figure.values(mesh, stage);
    let shown = value_range(surface.nodes().map(|n| nodal[n]));
    let range = figure.range.or(shown).map(widen);
    let levels = figure.levels.max(2);
    let at = surface.positions(&mesh.coords);
    let values = surface.values(&nodal);
    let mut bands = vec![String::new(); levels];
    let mut blank = String::new();
    for (t, _) in &surface.triangles {
        let corners = t.map(|n| (at[n], values[n]));
        let Some((a, b)) = range.filter(|_| corners.iter().all(|c| c.1.is_finite())) else {
            blank += &path(&corners.map(|c| c.0), true);
            continue;
        };
        let level = |k: usize| a + (b - a) * k as f64 / levels as f64;
        for (k, shapes) in bands.iter_mut().enumerate() {
            // The outer bands take in what is beyond a given range.
            let from = if k == 0 { f64::MIN } else { level(k) };
            let to = if k + 1 == levels { f64::MAX } else { level(k + 1) };
            if corners.iter().all(|c| c.1 < from) || corners.iter().all(|c| c.1 > to) {
                continue;
            }
            let shape = band(corners, from, to);
            if shape.len() > 2 {
                *shapes += &path(&shape, true);
            }
        }
    }
    let color = |k: usize| {
        let [r, g, b] = figure.palette.color(k as f64 / (levels - 1) as f64);
        format!("#{r:02x}{g:02x}{b:02x}")
    };
    // Outlines in the colour of the fill close the hairline gaps between neighbours.
    let mut fill = |d: &str, color: &str| {
        if !d.is_empty() {
            let _ = writeln!(
                out,
                "<path d=\"{d}\" fill=\"{color}\" stroke=\"{color}\" stroke-width=\"0.5\"/>"
            );
        }
    };
    fill(&blank, "#d6d3cb");
    for (k, shapes) in bands.iter().enumerate() {
        fill(shapes, &color(k));
    }

    let mut lines = |d: &str, color: &str, width: f64| {
        if !d.is_empty() {
            let _ = writeln!(
                out,
                "<path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{width}\" stroke-linecap=\"round\"/>"
            );
        }
    };
    let nodes = |n: &[usize]| n.iter().map(|&n| mesh.coords[n]).collect::<Vec<_>>();
    let (mut outer, mut inner) = (String::new(), String::new());
    for e in borders(mesh, &stage.active_regions) {
        *(if e.inner { &mut inner } else { &mut outer }) += &path(&nodes(&e.nodes), false);
    }
    lines(&inner, "#475569", 0.7);
    lines(&outer, "#0f172a", 1.6);
    let (mut liners, mut bolts, mut joints) = (String::new(), String::new(), String::new());
    for (_, b) in mesh.structural_blocks() {
        let Some(tag) = b.tag.as_ref().filter(|t| stage.active_structures.contains(*t)) else {
            continue;
        };
        // A wall and its interfaces are at the same place, so an interface shows only alone.
        let (d, known) = match b.etype {
            ElemType::Beam2 => (&mut liners, stage.beams.contains_key(tag)),
            ElemType::Iface4 | ElemType::Iface6 => {
                (&mut joints, stage.interfaces.contains_key(tag))
            }
            _ => (&mut bolts, stage.bars.contains_key(tag)),
        };
        if known {
            b.conn.chunks(b.nen()).for_each(|el| *d += &path(&nodes(&el[..2]), false));
        }
    }
    // A light rim keeps them apart from dark contours.
    for (d, color, width) in
        [(&joints, "#7c2d12", 1.2), (&bolts, "#111827", 2.0), (&liners, "#1e1b4b", 4.0)]
    {
        lines(d, "#ffffff", width + 2.0);
        lines(d, color, width);
    }
    if let Some(water) = pressure_head(model, stage) {
        let water = surface.values(&water);
        let mut table = String::new();
        for (t, _) in &surface.triangles {
            for (_, ends) in level_crossings(t.map(|n| water[n]), &[0.0]) {
                table += &path(&ends.map(|(i, j, s)| between(at[t[i]], at[t[j]], s)), false);
            }
        }
        lines(&table, "#0284c7", 2.0);
    }

    let left = WIDTH - MARGIN - LEGEND + 22.0;
    match range {
        Some((a, b)) => {
            let step = (260.0 / levels as f64).min(20.0);
            for k in 0..levels {
                let y = HEADER + (levels - 1 - k) as f64 * step;
                let _ = writeln!(
                    out,
                    "<rect x=\"{left}\" y=\"{y:.1}\" width=\"18\" height=\"{step:.1}\" fill=\"{}\"/>",
                    color(k)
                );
            }
            for k in 0..=levels {
                let y = HEADER + (levels - k) as f64 * step + 3.5;
                let value = a + (b - a) * k as f64 / levels as f64;
                text(&mut out, left + 24.0, y, 10.5, "start", &scale_number(value, (a, b)));
            }
        }
        None => text(&mut out, left, HEADER + 12.0, 11.0, "start", "no values"),
    }

    let bar = round_length(0.25 * size[0]);
    let y = height - 22.0;
    let _ = writeln!(
        out,
        "<path d=\"M{MARGIN} {a}V{y}H{x:.1}V{a}\" fill=\"none\" stroke=\"#1e293b\" stroke-width=\"1.5\"/>",
        a = y - 6.0,
        x = MARGIN + bar * scale
    );
    text(&mut out, MARGIN + bar * scale + 8.0, y, 11.0, "start", &format!("{bar} m"));
    text(&mut out, WIDTH - MARGIN, y, 10.0, "end", "TensoLyth");
    out.push_str("</svg>\n");
    out
}

fn between(p: [f64; 2], q: [f64; 2], t: f64) -> [f64; 2] {
    [0, 1].map(|k| p[k] + t * (q[k] - p[k]))
}

pub fn export_svg(path: &Path, model: &Model, stage: &StageResult, figure: &Figure) -> Result<()> {
    std::fs::write(path, stage_svg(model, stage, figure))
        .map_err(|e| TensoLythError::Io(format!("SVG write failed: {e}")))
}

/// Contour lines at the limits between the bands, joined up: value and points of each.
fn contour_lines(mesh: &Mesh, stage: &StageResult, figure: &Figure) -> Vec<(f64, Vec<[f64; 2]>)> {
    let surface = Surface::new(mesh, stage.active_regions.iter().copied().collect());
    let nodal = figure.values(mesh, stage);
    let shown = value_range(surface.nodes().map(|n| nodal[n]));
    let Some((a, b)) = figure.range.or(shown).map(widen) else { return Vec::new() };
    let levels: Vec<f64> =
        (1..figure.levels).map(|k| a + (b - a) * k as f64 / figure.levels as f64).collect();
    let at = surface.positions(&mesh.coords);
    let values = surface.values(&nodal);
    let mut pieces: BTreeMap<usize, Vec<[[f64; 2]; 2]>> = BTreeMap::new();
    for (t, _) in &surface.triangles {
        let v = t.map(|n| values[n]);
        for (k, ends) in level_crossings(v, &levels) {
            let mut line = ends.map(|(i, j, s)| between(at[t[i]], at[t[j]], s));
            // Keep the higher side on the same hand, so that pieces run on into each other.
            if v[ends[0].0] < v[ends[0].1] {
                line.reverse();
            }
            if line[0] != line[1] {
                pieces.entry(k).or_default().push(line);
            }
        }
    }
    let mut out = Vec::new();
    for (k, pieces) in pieces {
        let mut points: HashMap<[i64; 2], usize> = HashMap::new();
        let ends: Vec<[usize; 2]> = pieces
            .iter()
            .map(|p| {
                p.map(|p| {
                    let next = points.len();
                    *points.entry(p.map(|v| (v * 1e6).round() as i64)).or_insert(next)
                })
            })
            .collect();
        for chain in chains(&ends) {
            let first = pieces[chain[0]][0];
            let line = std::iter::once(first).chain(chain.iter().map(|&i| pieces[i][1]));
            out.push((levels[k], line.collect()));
        }
    }
    out
}

/// Write contour lines, borders, and supports of a stage as a DXF drawing in metres. Each contour
/// has a layer named after its value, which is also its elevation.
pub fn export_contour_dxf(
    path: &Path,
    model: &Model,
    stage: &StageResult,
    figure: &Figure,
) -> Result<()> {
    let mut out = dxf::Drawing::new();
    // Older versions have no lightweight polylines and drop them silently.
    out.header.version = AcadVersion::R2007;
    out.header.default_drawing_units = Units::Meters;
    let mut add = |layer: &str, elevation: f64, points: &[[f64; 2]]| {
        let mut line = LwPolyline::default();
        let vertex =
            |p: &[f64; 2]| dxf::LwPolylineVertex { x: p[0], y: p[1], ..Default::default() };
        line.vertices = points.iter().map(vertex).collect();
        let mut entity = Entity::new(EntityType::LwPolyline(line));
        entity.common.elevation = elevation;
        entity.common.layer = layer.into();
        out.add_entity(entity);
    };
    let mesh = &model.mesh;
    let lines = contour_lines(mesh, stage, figure);
    let range = value_range(lines.iter().map(|l| l.0)).map(widen).unwrap_or((0.0, 1.0));
    for (value, line) in &lines {
        add(&format!("CONTOUR_{}", scale_number(*value, range)), *value, line);
    }
    let nodes = |n: &[usize]| n.iter().map(|&n| mesh.coords[n]).collect::<Vec<_>>();
    for e in borders(mesh, &stage.active_regions) {
        let layer = match (e.inner, e.excavated) {
            (true, _) => "MATERIAL",
            (_, true) => "EXCAVATION",
            _ => "EXTERNAL",
        };
        add(layer, 0.0, &nodes(&e.nodes));
    }
    for (_, b) in mesh.structural_blocks() {
        let Some(tag) = b.tag.as_ref().filter(|t| stage.active_structures.contains(*t)) else {
            continue;
        };
        let layer = match b.etype {
            ElemType::Beam2 => "LINER",
            ElemType::Iface4 | ElemType::Iface6 => "JOINT",
            _ => "BOLT",
        };
        let layer = format!("{layer}_{tag}")
            .replace(['<', '>', '/', '\\', '"', ':', ';', '?', '*', '|', '=', '`', ','], "_");
        b.conn.chunks(b.nen()).for_each(|el| add(&layer, 0.0, &nodes(&el[..2])));
    }
    let failed = |e: String| TensoLythError::Io(format!("DXF write failed: {e}"));
    let file = std::fs::File::create(path).map_err(|e| failed(e.to_string()))?;
    out.save(&mut std::io::BufWriter::new(file)).map_err(|e| failed(e.to_string()))
}

/// A line of a chart: name, colour, and points. Breaks where a value is missing.
pub(crate) struct Series {
    pub name: String,
    pub color: &'static str,
    pub points: Vec<[f64; 2]>,
    pub dots: bool,
}

/// Round places for the marks of an axis.
fn ticks((lo, hi): Range) -> Vec<f64> {
    let step = round_length((hi - lo) / 3.0);
    let first = (lo / step).ceil() as i64;
    let last = (hi / step + 1e-9).floor() as i64;
    (first..=last).map(|k| k as f64 * step).collect()
}

/// A mark of an axis without needless zeros.
fn tick_label(v: f64, range: Range) -> String {
    let text = scale_number(v, range);
    match text.contains('.') && !text.contains('e') {
        true => text.trim_end_matches('0').trim_end_matches('.').into(),
        false => text,
    }
}

/// A line chart that always shows zero on its vertical axis.
pub(crate) fn chart_svg(title: &str, x: &str, y: &str, series: &[Series]) -> String {
    const SIZE: [f64; 2] = [640.0, 230.0];
    const FROM: [f64; 2] = [74.0, 34.0];
    const TO: [f64; 2] = [624.0, 186.0];
    let all =
        || series.iter().flat_map(|s| &s.points).filter(|p| p[0].is_finite() && p[1].is_finite());
    let xs = widen(value_range(all().map(|p| p[0])).unwrap_or((0.0, 1.0)));
    let ys = widen(value_range(all().map(|p| p[1]).chain([0.0])).unwrap_or((0.0, 1.0)));
    let place = |p: [f64; 2]| {
        [
            FROM[0] + (p[0] - xs.0) / (xs.1 - xs.0) * (TO[0] - FROM[0]),
            TO[1] - (p[1] - ys.0) / (ys.1 - ys.0) * (TO[1] - FROM[1]),
        ]
    };
    let mut out = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {} {}\" font-family=\"system-ui, sans-serif\" font-size=\"11\" fill=\"#1e293b\">\n<text x=\"{}\" y=\"16\" font-size=\"13\">{}</text>\n",
        SIZE[0], SIZE[1], FROM[0], escape(title)
    );
    // Stages and the like have no marks between whole numbers.
    let whole = all().all(|p| p[0].fract() == 0.0);
    for v in ticks(xs).into_iter().filter(|v| !whole || (v - v.round()).abs() < 1e-9) {
        let [px, _] = place([v, ys.0]);
        let _ = writeln!(
            out,
            "<path d=\"M{px:.1} {}V{}\" stroke=\"#e2e8f0\"/><text x=\"{px:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text>",
            FROM[1], TO[1], TO[1] + 15.0, tick_label(v, xs)
        );
    }
    for v in ticks(ys) {
        let [_, py] = place([xs.0, v]);
        let color = if v == 0.0 { "#64748b" } else { "#e2e8f0" };
        let _ = writeln!(
            out,
            "<path d=\"M{} {py:.1}H{}\" stroke=\"{color}\"/><text x=\"{}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>",
            FROM[0], TO[0], FROM[0] - 6.0, py + 4.0, tick_label(v, ys)
        );
    }
    let _ = writeln!(
        out,
        "<text x=\"{:.0}\" y=\"{}\" text-anchor=\"middle\">{}</text>\n<text transform=\"translate(14 {:.0}) rotate(-90)\" text-anchor=\"middle\">{}</text>",
        0.5 * (FROM[0] + TO[0]), SIZE[1] - 10.0, escape(x), 0.5 * (FROM[1] + TO[1]), escape(y)
    );
    for (i, s) in series.iter().enumerate() {
        let mut d = String::new();
        let mut pen = "M";
        for &p in &s.points {
            if !p[0].is_finite() || !p[1].is_finite() {
                pen = "M";
                continue;
            }
            let [px, py] = place(p);
            if s.dots {
                let _ = writeln!(
                    out,
                    "<circle cx=\"{px:.1}\" cy=\"{py:.1}\" r=\"4\" fill=\"{}\"/>",
                    s.color
                );
            }
            let _ = write!(d, "{pen}{px:.1} {py:.1}");
            pen = "L";
        }
        if !s.dots {
            let _ = writeln!(
                out,
                "<path d=\"{d}\" fill=\"none\" stroke=\"{}\" stroke-width=\"2\"/>",
                s.color
            );
        }
        // One series is named by the title.
        if series.len() > 1 {
            let left = TO[0] - 120.0 * (series.len() - i) as f64;
            let _ = writeln!(
                out,
                "<rect x=\"{left}\" y=\"20\" width=\"12\" height=\"4\" fill=\"{}\"/><text x=\"{}\" y=\"26\">{}</text>",
                s.color, left + 17.0, escape(&s.name)
            );
        }
    }
    out.push_str("</svg>\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bands_share_out_a_triangle() {
        let corners = [([0.0, 0.0], 0.0), ([4.0, 0.0], 4.0), ([0.0, 3.0], 1.0)];
        let area = |s: &[[f64; 2]]| {
            let next = |i: usize| s[(i + 1) % s.len()];
            (0..s.len()).map(|i| s[i][0] * next(i)[1] - next(i)[0] * s[i][1]).sum::<f64>() / 2.0
        };
        let limits = [f64::MIN, 0.5, 1.0, 2.5, f64::MAX];
        let parts = limits.windows(2).map(|w| area(&band(corners, w[0], w[1])));
        assert!((parts.sum::<f64>() - 6.0).abs() < 1e-12);
        assert!(band(corners, 5.0, 6.0).is_empty());
    }

    #[test]
    fn scale_lengths_and_ticks_are_round() {
        assert_eq!([0.7, 1.0, 4.9, 60.0].map(round_length), [0.5, 1.0, 2.0, 50.0]);
        assert_eq!(ticks((-1.0, 5.0)), [0.0, 2.0, 4.0]);
    }
}
