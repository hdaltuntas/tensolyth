//! DXF import and export. Layer names say what a shape is, and both directions use the same ones:
//!
//! | Layer | Closed shape | Open shape |
//! |---|---|---|
//! | `EXTERNAL`, `MATERIAL`, `EXCAVATION` | region | split line |
//! | `VOID` | void | split line |
//! | `LINER`, `PILE`, `JOINT`, `GEOGRID` | closed line | line |
//! | `GEOGRID_SLIP` | geogrid with interfaces on both sides | same |
//! | `LINER_IF_{ring}` | liner with an unbroken interface on its right side | same |
//! | `BOLT_{tag}`, `BOND_{tag}` | - | bolt from head to anchor; `BOND` is grouted over its length |
//! | `XBOLT_{tag}`, `XBOND_{tag}` | - | the same for bolts that cross the mesh |
//! | `NETWORK_{name}` | its sides are joints of a network | same |
//! | `WATER` | - | piezometric line |
//! | any other | region | constraint line |
//!
//! A bolt with a third point between its ends is a tieback that is grouted from there on.

use crate::geom::{dist, extent, is_simple_polygon};
use crate::{BoltKind, CadLineKind, Drawing, JointNetwork, NetworkKind};
use dxf::entities::{Entity, EntityType, LwPolyline, Spline};
use dxf::enums::{AcadVersion, Units};
use std::collections::BTreeMap;
use std::path::Path;
use tensolyth_core::{Result, TensoLythError};
use tensolyth_model::{Model, WaterCondition};

/// Largest turn between two pieces of a curve [rad].
const MAX_TURN: f64 = std::f64::consts::PI / 18.0;

/// Contents of a DXF file.
#[derive(Debug, Clone, Default)]
pub struct DxfImport {
    pub drawing: Drawing,
    /// Piezometric line. It belongs to the stages of a model, not to the drawing.
    pub water: Vec<[f64; 2]>,
    /// What was left out or looks wrong.
    pub notes: Vec<String>,
}

#[derive(Debug, Clone, PartialEq)]
enum LayerKind {
    External,
    Material,
    Excavation,
    Void,
    /// Name of the ring, if it has an interface.
    Liner(Option<String>),
    Pile,
    Joint,
    /// Name of a joint network.
    Network(String),
    /// Kind, tag, and whether it crosses the mesh.
    Bolt(BoltKind, String, bool),
    /// Whether it slips in the ground.
    Geogrid(bool),
    Water,
    Other,
}

/// The rest of a layer name after a keyword, which may be in the plural: `BOLTS-1` gives `1`.
fn after_keyword<'a>(layer: &'a str, keyword: &str) -> Option<&'a str> {
    let head = layer.get(..keyword.len())?;
    if !head.eq_ignore_ascii_case(keyword) {
        return None;
    }
    let rest = &layer[keyword.len()..];
    let rest = rest.strip_prefix(['s', 'S']).unwrap_or(rest);
    if rest.starts_with(char::is_alphabetic) {
        return None;
    }
    Some(rest.trim_start_matches(|c: char| !c.is_alphanumeric()))
}

fn layer_kind(layer: &str) -> LayerKind {
    let layer = layer.trim();
    let is = |keyword| after_keyword(layer, keyword);
    if is("EXTERNAL").is_some() {
        LayerKind::External
    } else if is("MATERIAL").is_some() {
        LayerKind::Material
    } else if is("EXCAVATION").is_some() {
        LayerKind::Excavation
    } else if is("VOID").is_some() {
        LayerKind::Void
    } else if let Some(rest) = is("LINER") {
        let ring = after_keyword(rest, "IF").filter(|r| !r.is_empty());
        LayerKind::Liner(ring.map(str::to_string))
    } else if is("PILE").is_some() {
        LayerKind::Pile
    } else if is("JOINT").is_some() {
        LayerKind::Joint
    } else if let Some(name) = is("NETWORK") {
        LayerKind::Network(name.to_string())
    } else if let Some(tag) = is("BOLT") {
        LayerKind::Bolt(BoltKind::EndAnchored, tag.to_string(), false)
    } else if let Some(tag) = is("BOND") {
        LayerKind::Bolt(BoltKind::FullyBonded, tag.to_string(), false)
    } else if let Some(tag) = is("XBOLT") {
        LayerKind::Bolt(BoltKind::EndAnchored, tag.to_string(), true)
    } else if let Some(tag) = is("XBOND") {
        LayerKind::Bolt(BoltKind::FullyBonded, tag.to_string(), true)
    } else if let Some(rest) = is("GEOGRID") {
        LayerKind::Geogrid(after_keyword(rest, "SLIP").is_some())
    } else if is("WATER").is_some() {
        LayerKind::Water
    } else {
        LayerKind::Other
    }
}

/// Points of an arc without its first one. `sweep` is positive counterclockwise.
fn arc_points(center: [f64; 2], radius: f64, start: f64, sweep: f64) -> Vec<[f64; 2]> {
    let n = (sweep.abs() / MAX_TURN - 1e-9).ceil().max(1.0) as usize;
    (1..=n)
        .map(|i| {
            let angle = start + sweep * i as f64 / n as f64;
            [center[0] + radius * angle.cos(), center[1] + radius * angle.sin()]
        })
        .collect()
}

/// Polyline with arcs for bulges: the tangent of a quarter of the arc angle to the next vertex.
fn bulged_points(vertices: &[([f64; 2], f64)], closed: bool) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = vertices.first().map(|v| v.0).into_iter().collect();
    let next = vertices.iter().cycle().skip(1);
    let pieces = if closed { vertices.len() } else { vertices.len().saturating_sub(1) };
    for (&(a, bulge), &(b, _)) in vertices.iter().zip(next).take(pieces) {
        if bulge.abs() > 1e-9 && a != b {
            let shift = (1.0 - bulge * bulge) / (4.0 * bulge);
            let center = [
                0.5 * (a[0] + b[0]) - shift * (b[1] - a[1]),
                0.5 * (a[1] + b[1]) + shift * (b[0] - a[0]),
            ];
            let start = (a[1] - center[1]).atan2(a[0] - center[0]);
            let arc = arc_points(center, dist(a, center), start, 4.0 * bulge.atan());
            out.extend(&arc[..arc.len() - 1]);
        }
        out.push(b);
    }
    out
}

/// Point of a (rational) B-spline by de Boor's algorithm. `span` is its knot interval.
fn spline_point(s: &Spline, degree: usize, span: usize, t: f64) -> [f64; 2] {
    let knots = &s.knot_values;
    let mut d: Vec<[f64; 3]> = (span - degree..=span)
        .map(|i| {
            let (p, w) = (&s.control_points[i], s.weight_values.get(i).copied().unwrap_or(1.0));
            [p.x * w, p.y * w, w]
        })
        .collect();
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            let i = j + span - degree;
            let (lo, hi) = (knots[i], knots[i + degree + 1 - r]);
            let a = if hi > lo { (t - lo) / (hi - lo) } else { 0.0 };
            d[j] = [0, 1, 2].map(|k| (1.0 - a) * d[j - 1][k] + a * d[j][k]);
        }
    }
    [d[degree][0] / d[degree][2], d[degree][1] / d[degree][2]]
}

fn spline_points(s: &Spline) -> Option<Vec<[f64; 2]>> {
    let n = s.control_points.len();
    if n == 0 {
        let fit: Vec<[f64; 2]> = s.fit_points.iter().map(|p| [p.x, p.y]).collect();
        return (fit.len() >= 2).then_some(fit);
    }
    let degree = usize::try_from(s.degree_of_curve).ok().filter(|&p| p >= 1 && p < n)?;
    let knots = &s.knot_values;
    if knots.len() != n + degree + 1 || knots.windows(2).any(|w| w[0] > w[1]) {
        return None;
    }
    const PER_SPAN: usize = 32;
    let mut fine = Vec::new();
    for span in (degree..n).filter(|&i| knots[i + 1] > knots[i]) {
        let (lo, hi) = (knots[span], knots[span + 1]);
        let first = usize::from(!fine.is_empty());
        fine.extend(
            (first..=PER_SPAN).map(|i| {
                spline_point(s, degree, span, lo + (hi - lo) * i as f64 / PER_SPAN as f64)
            }),
        );
    }
    Some(thinned(&fine))
}

/// Keep only as many points as the curve needs to turn less than `MAX_TURN` at each.
fn thinned(points: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = points.first().copied().into_iter().collect();
    let mut turned = 0.0;
    for w in points.windows(3) {
        let (a, b) =
            ([w[1][0] - w[0][0], w[1][1] - w[0][1]], [w[2][0] - w[1][0], w[2][1] - w[1][1]]);
        turned += (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1]).abs();
        if turned >= MAX_TURN {
            out.push(w[1]);
            turned = 0.0;
        }
    }
    out.extend(points.last().filter(|_| points.len() > 1));
    out
}

struct Shape {
    points: Vec<[f64; 2]>,
    /// A line or curve that may be one of several forming an outline.
    piece: bool,
}

/// Points of an entity, the first one repeated at the end if it is closed. `None` if the entity is
/// not a line or cannot be read.
fn entity_shape(entity: &EntityType) -> Option<Shape> {
    // Entities drawn on the back of the plane are stored mirrored.
    let mirrored = |points: Vec<[f64; 2]>, normal_z: f64| {
        let sign = if normal_z < 0.0 { -1.0 } else { 1.0 };
        points.into_iter().map(|p| [sign * p[0], p[1]]).collect()
    };
    let (points, piece) = match entity {
        EntityType::Line(l) => (vec![[l.p1.x, l.p1.y], [l.p2.x, l.p2.y]], true),
        EntityType::LwPolyline(p) => {
            let vertices: Vec<_> = p.vertices.iter().map(|v| ([v.x, v.y], v.bulge)).collect();
            let points = bulged_points(&vertices, p.is_closed());
            (mirrored(points, p.extrusion_direction.z), false)
        }
        EntityType::Polyline(p) if !p.is_3d_polygon_mesh() && !p.is_polyface_mesh() => {
            let drawn = p.vertices().filter(|v| !v.is_spline_frame_control_point());
            let vertices: Vec<_> = drawn.map(|v| ([v.location.x, v.location.y], v.bulge)).collect();
            (mirrored(bulged_points(&vertices, p.is_closed()), p.normal.z), false)
        }
        EntityType::Arc(a) => {
            let start = a.start_angle.to_radians();
            let sweep = (a.end_angle - a.start_angle).rem_euclid(360.0);
            let sweep = if sweep == 0.0 { 360.0 } else { sweep }.to_radians();
            let center = [a.center.x, a.center.y];
            let first = [center[0] + a.radius * start.cos(), center[1] + a.radius * start.sin()];
            let mut points = vec![first];
            points.extend(arc_points(center, a.radius, start, sweep));
            (mirrored(points, a.normal.z), true)
        }
        EntityType::Circle(c) => {
            let points = arc_points([c.center.x, c.center.y], c.radius, 0.0, std::f64::consts::TAU);
            let first = points.last().copied();
            let points = first.into_iter().chain(points).collect();
            (mirrored(points, c.normal.z), false)
        }
        EntityType::Spline(s) => (spline_points(s)?, true),
        _ => return None,
    };
    let finite = points.iter().flatten().all(|v| v.is_finite());
    (points.len() >= 2 && finite).then_some(Shape { points, piece })
}

/// Join pieces of one layer whose ends meet. Where more than two meet, they stay apart.
fn join_pieces(mut pieces: Vec<Vec<[f64; 2]>>, tol: f64) -> Vec<Vec<[f64; 2]>> {
    let mut ends: Vec<[f64; 2]> = Vec::new();
    for p in &pieces {
        ends.extend([p[0], p[p.len() - 1]]);
    }
    let meets_one = |p: [f64; 2]| ends.iter().filter(|&&e| dist(e, p) <= tol).count() == 2;
    let mut out = Vec::new();
    while !pieces.is_empty() {
        let mut path = pieces.remove(0);
        // Grow at the end, then turn around and grow at the other end.
        for _ in 0..2 {
            loop {
                let (first, last) = (path[0], path[path.len() - 1]);
                if dist(first, last) <= tol || !meets_one(last) {
                    break;
                }
                let next = pieces
                    .iter()
                    .position(|q| dist(q[0], last) <= tol || dist(q[q.len() - 1], last) <= tol);
                let Some(i) = next else { break };
                let mut piece = pieces.remove(i);
                if dist(piece[0], last) > tol {
                    piece.reverse();
                }
                path.extend(&piece[1..]);
            }
            path.reverse();
        }
        out.push(path);
    }
    out
}

/// Import lines, polylines, arcs, circles, and splines. Coordinates are multiplied by `scale` and
/// then taken as metres.
pub fn import_dxf(path: &Path, scale: f64) -> Result<DxfImport> {
    if !scale.is_finite() || !(scale > 0.0) {
        return Err(TensoLythError::Cad("DXF scale must be finite and positive".into()));
    }
    let file = dxf::Drawing::load_file(path)
        .map_err(|e| TensoLythError::Cad(format!("DXF load failed: {e}")))?;
    let mut out = DxfImport { drawing: Drawing::new(1.0), ..Default::default() };
    let units = file.header.default_drawing_units;
    if !matches!(units, Units::Unitless | Units::Meters) && scale == 1.0 {
        out.notes.push(format!("the file is in {units:?}, but coordinates were read as metres"));
    }

    let mut layers: Vec<(String, Vec<Shape>)> = Vec::new();
    let mut skipped: BTreeMap<String, usize> = BTreeMap::new();
    for entity in file.entities().filter(|e| !e.common.is_in_paper_space) {
        let Some(mut shape) = entity_shape(&entity.specific) else {
            let name = format!("{:?}", entity.specific);
            let name = name.split(['(', ' ']).next().unwrap_or_default().to_uppercase();
            *skipped.entry(name).or_default() += 1;
            continue;
        };
        shape.points.iter_mut().flatten().for_each(|v| *v *= scale);
        if shape.points.iter().flatten().any(|v| !v.is_finite()) {
            continue;
        }
        let layer = &entity.common.layer;
        match layers.iter_mut().find(|(name, _)| name == layer) {
            Some((_, shapes)) => shapes.push(shape),
            None => layers.push((layer.clone(), vec![shape])),
        }
    }
    if !skipped.is_empty() {
        let list: Vec<String> = skipped.iter().map(|(name, n)| format!("{n} {name}")).collect();
        out.notes.push(format!("not imported: {}", list.join(", ")));
    }

    let all = layers.iter().flat_map(|(_, shapes)| shapes).flat_map(|s| &s.points);
    let tol = 1e-5 * extent(all);
    for (layer, shapes) in layers {
        out.add_layer(&layer_kind(&layer), shapes, tol);
    }
    Ok(out)
}

impl DxfImport {
    fn add_layer(&mut self, kind: &LayerKind, shapes: Vec<Shape>, tol: f64) {
        if let LayerKind::Bolt(bolt, tag, across) = kind {
            for s in shapes {
                self.add_bolt(*bolt, tag, *across, &s.points);
            }
            return;
        }
        if let LayerKind::Network(name) = kind {
            let sides = |s: &Shape| s.points.windows(2).map(|w| [w[0], w[1]]).collect::<Vec<_>>();
            let kind = NetworkKind::Drawn { joints: shapes.iter().flat_map(sides).collect() };
            let name = if name.is_empty() { "network" } else { name };
            if let Err(e) = self.drawing.add_network(JointNetwork::new(name, kind)) {
                self.notes.push(e.to_string());
            }
            return;
        }
        let is_outline =
            matches!(kind, LayerKind::External | LayerKind::Excavation | LayerKind::Void);
        let (pieces, whole): (Vec<Shape>, Vec<Shape>) =
            shapes.into_iter().partition(|s| s.piece || is_outline || *kind == LayerKind::Water);
        let joined = join_pieces(pieces.into_iter().map(|s| s.points).collect(), tol);
        for mut points in whole.into_iter().map(|s| s.points).chain(joined) {
            points.dedup_by(|b, a| dist(*a, *b) <= tol);
            let closed = points.len() >= 4 && dist(points[0], points[points.len() - 1]) <= tol;
            if closed {
                let last = points.len() - 1;
                points[last] = points[0];
            }
            if points.len() >= 2 {
                self.add_path(kind, points, closed);
            }
        }
    }

    fn add_path(&mut self, kind: &LayerKind, mut points: Vec<[f64; 2]>, closed: bool) {
        let d = &mut self.drawing;
        let region = match kind {
            LayerKind::External => Some("external"),
            LayerKind::Material => Some("material"),
            LayerKind::Excavation => Some("excavation"),
            LayerKind::Void => Some("void"),
            LayerKind::Other => Some("dxf_region"),
            _ => None,
        };
        if let Some(name) = region.filter(|_| closed) {
            points.pop();
            let number = d.regions.len() + 1;
            let name = format!("{name}_{number}");
            if !is_simple_polygon(&points) {
                self.notes.push(format!("the edges of '{name}' cross or touch each other"));
            }
            let hole = *kind == LayerKind::Void;
            let id = if hole { 0 } else { d.next_region_id() };
            d.add_polygon(name, id, points, hole);
            return;
        }
        let (name, line) = match kind {
            LayerKind::Liner(_) => ("liner", CadLineKind::Liner),
            LayerKind::Pile => ("pile", CadLineKind::Pile),
            LayerKind::Joint => ("joint", CadLineKind::Joint),
            LayerKind::Geogrid(_) => ("geogrid", CadLineKind::Geogrid),
            LayerKind::Other => ("dxf_line", CadLineKind::Constraint),
            LayerKind::Water => {
                if self.water.is_empty() && !closed {
                    points.sort_by(|a, b| a[0].total_cmp(&b[0]));
                    points.dedup_by(|b, a| (b[0] - a[0]).abs() <= 1e-9);
                    self.water = points;
                } else {
                    self.notes.push("only one open line on layer WATER is used".into());
                }
                return;
            }
            _ => ("split", CadLineKind::Split),
        };
        let name = format!("{name}_{}", d.lines.len() + 1);
        if matches!(kind, LayerKind::External | LayerKind::Excavation | LayerKind::Void) {
            self.notes.push(format!("'{name}' is not closed, so it is a line instead of a region"));
        }
        d.add_line(name, points, line);
        if let (LayerKind::Liner(Some(ring)), Some(line)) = (kind, d.lines.last_mut()) {
            line.ring = Some(ring.clone());
        }
        if let (LayerKind::Geogrid(true), Some(line)) = (kind, d.lines.last_mut()) {
            line.add_interfaces = true;
        }
    }

    fn add_bolt(&mut self, kind: BoltKind, tag: &str, across: bool, points: &[[f64; 2]]) {
        let (kind, bonded) = match points {
            [_, _] => (kind, 0.0),
            [_, start, anchor] => (BoltKind::Tieback, dist(*start, *anchor)),
            _ => {
                self.notes.push("a bolt must be a line with two or three points".into());
                return;
            }
        };
        let axis = (points[0], points[points.len() - 1]);
        let tag = if tag.is_empty() { "bolt" } else { tag };
        match self.drawing.add_bolts(tag, kind, bonded, &[axis]) {
            Ok(_) => self
                .drawing
                .bolts
                .iter_mut()
                .next_back()
                .into_iter()
                .for_each(|b| b.across = across),
            Err(e) => self.notes.push(e.to_string()),
        }
    }
}

/// Layer name without the characters DXF forbids.
fn layer_name(name: String) -> String {
    name.replace(['<', '>', '/', '\\', '"', ':', ';', '?', '*', '|', '=', '`', ','], "_")
}

/// Export a drawing. With a model and one of its stages, regions excavated in any stage go to
/// `EXCAVATION` and the piezometric line of that stage to `WATER`.
pub fn export_dxf(path: &Path, drawing: &Drawing, model: Option<(&Model, usize)>) -> Result<()> {
    let mut out = dxf::Drawing::new();
    // Older versions have no lightweight polylines and drop them silently.
    out.header.version = AcadVersion::R2007;
    out.header.default_drawing_units = Units::Meters;
    let mut add = |layer: String, points: &[[f64; 2]], closed: bool| {
        let mut line = LwPolyline::default();
        line.vertices = points
            .iter()
            .map(|p| dxf::LwPolylineVertex { x: p[0], y: p[1], ..Default::default() })
            .collect();
        line.set_is_closed(closed);
        let mut entity = Entity::new(EntityType::LwPolyline(line));
        entity.common.layer = layer_name(layer);
        out.add_entity(entity);
    };

    let faces = drawing.region_faces(None).unwrap_or_default();
    let nested = drawing.excavation_outlines(&faces);
    let layers = (0..drawing.regions.len()).filter(|i| !nested.contains(i)).count();
    let excavated = |id: i32| {
        model.is_some_and(|(m, _)| {
            let exists = m.mesh.regions().contains(&id);
            let mut active = m.stages.iter().filter_map(|s| s.active_regions.as_ref());
            exists && active.any(|a| !a.contains(&id))
        })
    };
    for (i, r) in drawing.regions.iter().enumerate() {
        let layer = if r.hole {
            "VOID"
        } else if excavated(r.id) {
            "EXCAVATION"
        } else if layers == 1 && !nested.contains(&i) {
            "EXTERNAL"
        } else {
            "MATERIAL"
        };
        add(layer.into(), &r.vertices, true);
    }
    for l in &drawing.lines {
        let layer = match (l.kind, &l.ring) {
            (CadLineKind::Constraint, _) => "CONSTRAINT".into(),
            (CadLineKind::Split, _) => "MATERIAL".into(),
            (CadLineKind::Liner, Some(ring)) => format!("LINER_IF_{ring}"),
            (CadLineKind::Liner, None) => "LINER".into(),
            (CadLineKind::Pile, _) => "PILE".into(),
            (CadLineKind::Joint, _) => "JOINT".into(),
            (CadLineKind::Geogrid, _) if l.add_interfaces => "GEOGRID_SLIP".into(),
            (CadLineKind::Geogrid, _) => "GEOGRID".into(),
        };
        add(layer, &l.vertices, false);
    }
    for n in &drawing.networks {
        for joint in drawing.network_joints(n)? {
            add(format!("NETWORK_{}", n.name), &joint, false);
        }
    }
    for b in &drawing.bolts {
        let x = if b.across { "X" } else { "" };
        match (b.kind, b.bonded_part()) {
            (BoltKind::Tieback, Some([start, anchor])) => {
                add(format!("{x}BOLT_{}", b.tag()), &[b.head, start, anchor], false);
            }
            (BoltKind::FullyBonded, _) => {
                add(format!("{x}BOND_{}", b.tag()), &[b.head, b.anchor], false);
            }
            _ => add(format!("{x}BOLT_{}", b.tag()), &[b.head, b.anchor], false),
        }
    }
    let water = model.and_then(|(m, stage)| m.stages.get(stage)).map(|s| &s.water);
    if let Some(WaterCondition::PiezoLine { polyline }) = water {
        add("WATER".into(), polyline, false);
    }
    out.save_file(path).map_err(|e| TensoLythError::Cad(format!("DXF save failed: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;
    use dxf::entities::{Arc, Circle, Line, Polyline, Text, Vertex};
    use dxf::{Point, Vector};
    use std::f64::consts::PI;
    use tensolyth_core::ElemType;
    use tensolyth_mesh::polygon_signed_area;

    /// File in the temporary directory that is deleted afterwards.
    struct TempFile(std::path::PathBuf);

    impl TempFile {
        fn new(name: &str) -> Self {
            let name = format!("tensolyth_{}_{name}.dxf", std::process::id());
            Self(std::env::temp_dir().join(name))
        }
    }

    impl Drop for TempFile {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    fn import(name: &str, entities: Vec<(&str, EntityType)>) -> DxfImport {
        let file = TempFile::new(name);
        let mut d = dxf::Drawing::new();
        d.header.version = AcadVersion::R2007;
        for (layer, specific) in entities {
            let mut e = Entity::new(specific);
            e.common.layer = layer.into();
            d.add_entity(e);
        }
        d.save_file(&file.0).unwrap();
        import_dxf(&file.0, 1.0).unwrap()
    }

    fn point(x: f64, y: f64) -> Point {
        Point::new(x, y, 0.0)
    }

    fn line(a: [f64; 2], b: [f64; 2]) -> EntityType {
        EntityType::Line(Line::new(point(a[0], a[1]), point(b[0], b[1])))
    }

    fn area(d: &Drawing, region: usize) -> f64 {
        polygon_signed_area(&d.regions[region].vertices).abs()
    }

    #[test]
    fn exported_drawing_comes_back_with_its_object_types() {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 40.0, 20.0);
        d.add_rectangle("pit", 2, 0.0, 15.0, 8.0, 5.0);
        d.add_rectangle("lens", 3, 30.0, 2.0, 4.0, 2.0);
        d.add_circular_tunnel("hole", 25.0, 14.0, 2.0, 16);
        d.add_line("wall", vec![[8.0, 20.0], [8.0, 11.0]], CadLineKind::Pile);
        d.add_line("layer", vec![[0.0, 8.0], [40.0, 9.0]], CadLineKind::Split);
        d.add_line("fault", vec![[12.0, 0.0], [20.0, 6.0]], CadLineKind::Joint);
        d.add_line("hint", vec![[35.0, 12.0], [38.0, 12.0]], CadLineKind::Constraint);
        d.add_line("lining", vec![[22.0, 4.0], [24.0, 4.0]], CadLineKind::Liner);
        d.lines[4].ring = Some("tünel".into());
        d.add_line("grid", vec![[32.0, 18.0], [38.0, 18.0]], CadLineKind::Geogrid);
        d.add_line("slipping", vec![[32.0, 16.0], [38.0, 16.0]], CadLineKind::Geogrid);
        d.lines.last_mut().unwrap().add_interfaces = true;
        let rows = [([8.0, 18.0], [16.0, 15.0]), ([8.0, 16.0], [16.0, 13.0])];
        d.add_bolts("row", BoltKind::Tieback, 4.0, &rows).unwrap();
        d.add_bolts("nail", BoltKind::FullyBonded, 0.0, &[([30.0, 20.0], [31.0, 15.0])]).unwrap();
        d.add_bolts("end", BoltKind::EndAnchored, 0.0, &[([34.0, 20.0], [35.0, 15.0])]).unwrap();

        d.bolts.last_mut().unwrap().across = true;

        let beds =
            NetworkKind::Parallel { angle: 0.0, spacing: 1.0, length: 0.0, persistence: 1.0 };
        let mut cracks = JointNetwork::new("cracks", beds);
        cracks.area = vec![[26.0, 1.0], [29.0, 1.0], [29.0, 7.0], [26.0, 7.0]];
        d.add_network(cracks).unwrap();

        let mut model = tensolyth_examples::surcharge_elastic().unwrap();
        model.mesh = d.to_mesh(ElemType::T3).unwrap();
        let mut active =
            model.mesh.regions().into_iter().collect::<std::collections::BTreeSet<_>>();
        active.remove(&2);
        model.stages[0].active_regions = Some(active);
        let water = vec![[0.0, 12.0], [40.0, 14.0]];
        model.stages[0].water = WaterCondition::piezo(water.clone()).unwrap();

        let file = TempFile::new("round_trip");
        export_dxf(&file.0, &d, Some((&model, 0))).unwrap();
        let back = import_dxf(&file.0, 1.0).unwrap();
        assert_eq!(back.notes, Vec::<String>::new());
        assert_eq!(back.water, water);
        let e = back.drawing;
        let layers: Vec<&str> =
            e.regions.iter().map(|r| r.name.split('_').next().unwrap()).collect();
        assert_eq!(layers, ["external", "excavation", "material", "void"]);
        for (a, b) in d.regions.iter().zip(&e.regions) {
            // Coordinates are written with twelve decimals.
            let close = |(p, q): (&[f64; 2], &[f64; 2])| dist(*p, *q) < 1e-9;
            assert!(a.vertices.iter().zip(&b.vertices).all(close));
            assert_eq!((a.vertices.len(), a.hole), (b.vertices.len(), b.hole));
        }
        // Lines come back in the order of their layers.
        assert_eq!(e.lines.len(), d.lines.len());
        for a in &d.lines {
            let same = |b: &&crate::CadLine| {
                (&b.vertices, b.kind, b.add_interfaces, &b.ring)
                    == (&a.vertices, a.kind, a.add_interfaces, &a.ring)
            };
            assert!(e.lines.iter().any(|b| same(&b)), "{}", a.name);
        }
        let bolts = |d: &Drawing| -> Vec<_> {
            let of = |b: &crate::CadBolt| (b.tag().to_string(), b.kind, b.head, b.anchor, b.across);
            d.bolts.iter().map(of).collect()
        };
        assert_eq!(bolts(&e), bolts(&d));
        let joints = |d: &Drawing| d.network_joints(&d.networks[0]).unwrap();
        assert_eq!((e.networks.len(), e.networks[0].name.as_str()), (1, "cracks"));
        assert_eq!(joints(&e).len(), joints(&d).len());
        assert!(e.bolts[..2].iter().all(|b| (b.bonded_length - 4.0).abs() < 1e-9));
        assert!(e.to_mesh(ElemType::T3).is_ok());
    }

    #[test]
    fn curves_become_polylines() {
        // Half circle over a square, by bulge, once drawn on the back of the plane.
        let bulged = |normal: Vector| {
            let mut p = LwPolyline::default();
            let corners = [(0.0, 0.0, 0.0), (4.0, 0.0, 0.0), (4.0, 4.0, 1.0), (0.0, 4.0, 0.0)];
            p.vertices = corners
                .map(|(x, y, bulge)| dxf::LwPolylineVertex { x, y, bulge, ..Default::default() })
                .to_vec();
            p.set_is_closed(true);
            p.extrusion_direction = normal;
            EntityType::LwPolyline(p)
        };
        let circle = |r: f64| EntityType::Circle(Circle::new(point(20.0, 0.0), r));
        let r = import(
            "curves",
            vec![
                ("0", bulged(Vector::z_axis())),
                ("0", bulged(Vector::new(0.0, 0.0, -1.0))),
                ("VOID", circle(3.0)),
            ],
        );
        let d = &r.drawing;
        assert_eq!(d.regions.len(), 3);
        let half = 16.0 + 0.5 * PI * 4.0;
        assert!((area(d, 0) / half - 1.0).abs() < 0.01, "{}", area(d, 0));
        let top = d.regions[0].vertices.iter().map(|p| p[1]).fold(0.0, f64::max);
        assert!((top - 6.0).abs() < 1e-9, "bulges outward");
        assert!(d.regions[1].vertices.iter().all(|p| p[0] <= 1e-9), "mirrored");
        assert!((area(d, 1) - area(d, 0)).abs() < 1e-9);
        assert!(d.regions[2].hole && d.regions[2].vertices.len() == 36);
        assert!((area(d, 2) / (9.0 * PI) - 1.0).abs() < 0.01);
    }

    #[test]
    fn splines_are_followed() {
        // A quarter circle as a rational quadratic spline, and a cubic with an inner knot.
        let quarter = Spline {
            degree_of_curve: 2,
            knot_values: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            weight_values: vec![1.0, 0.5_f64.sqrt(), 1.0],
            control_points: vec![point(5.0, 0.0), point(5.0, 5.0), point(0.0, 5.0)],
            ..Default::default()
        };
        let cubic = Spline {
            degree_of_curve: 3,
            knot_values: vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0],
            control_points: [(0.0, 0.0), (2.0, 1.0), (4.0, 2.0), (6.0, 3.0), (8.0, 4.0)]
                .map(|(x, y)| point(x, y))
                .to_vec(),
            ..Default::default()
        };
        let broken = Spline { knot_values: vec![0.0; 3], ..cubic.clone() };
        let r = import(
            "splines",
            vec![
                ("LINER", EntityType::Spline(quarter)),
                ("JOINT", EntityType::Spline(cubic)),
                ("JOINT", EntityType::Spline(broken)),
            ],
        );
        let [arc, straight] = &r.drawing.lines[..] else { panic!("{:?}", r.drawing.lines) };
        assert!(arc.vertices.len() >= 8 && arc.vertices.len() <= 12);
        assert!(arc.vertices.iter().all(|p| (p[0].hypot(p[1]) - 5.0).abs() < 1e-9));
        assert_eq!(straight.vertices, [[0.0, 0.0], [8.0, 4.0]], "no needless vertices");
        assert_eq!(r.notes, ["not imported: 1 SPLINE"]);
    }

    #[test]
    fn single_lines_and_arcs_are_joined_to_outlines() {
        let mut cap = Arc::default();
        (cap.center, cap.radius) = (point(5.0, 5.0), 5.0);
        (cap.start_angle, cap.end_angle) = (0.0, 180.0);
        let r = import(
            "joined",
            vec![
                ("External Boundary", line([0.0, 0.0], [10.0, 0.0])),
                ("External Boundary", EntityType::Arc(cap)),
                ("External Boundary", line([10.0, 5.0], [10.0, 0.0])),
                ("External Boundary", line([0.0, 5.0], [0.0, 1e-6])),
                ("Excavation", line([2.0, 2.0], [4.0, 2.0])),
                ("bolts", line([5.0, 5.0], [7.0, 6.0])),
                ("bolts", line([7.0, 6.0], [9.0, 6.0])),
                ("boltzone", line([1.0, 4.0], [2.0, 4.0])),
                ("0", EntityType::Text(Text::default())),
            ],
        );
        let d = &r.drawing;
        assert_eq!(d.regions.len(), 1);
        assert!((area(d, 0) / (50.0 + 12.5 * PI) - 1.0).abs() < 0.01);
        assert_eq!(d.bolts.len(), 2, "bolts are not joined");
        assert!(d.bolts.iter().all(|b| b.tag() == "bolt"));
        let kinds: Vec<CadLineKind> = d.lines.iter().map(|l| l.kind).collect();
        assert_eq!(kinds, [CadLineKind::Split, CadLineKind::Constraint]);
        assert_eq!(r.notes.len(), 2, "{:?}", r.notes);
        assert!(r.notes[0].contains("1 TEXT") && r.notes[1].contains("not closed"));
    }

    #[test]
    fn classic_polylines_are_read() {
        let file = TempFile::new("classic");
        let mut d = dxf::Drawing::new();
        let mut p = Polyline::default();
        for (x, y) in [(0.0, 0.0), (3000.0, 0.0), (3000.0, 2000.0)] {
            p.add_vertex(&mut d, Vertex::new(point(x, y)));
        }
        p.set_is_closed(true);
        d.header.default_drawing_units = Units::Millimeters;
        d.header.version = AcadVersion::R2000;
        d.add_entity(Entity::new(EntityType::Polyline(p)));
        d.save_file(&file.0).unwrap();
        let scaled = import_dxf(&file.0, 1e-3).unwrap();
        assert!((area(&scaled.drawing, 0) - 3.0).abs() < 1e-9 && scaled.notes.is_empty());
        let raw = import_dxf(&file.0, 1.0).unwrap();
        assert!(raw.notes[0].contains("Millimeters"));
    }
}
