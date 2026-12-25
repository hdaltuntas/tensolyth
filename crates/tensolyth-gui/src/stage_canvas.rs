//! Drawing the configuration of a stage on the canvas, before anything is solved: materials,
//! excavated regions, installed supports, restraints, loads, and the piezometric line.

use egui::{Color32, FontId, Painter, Pos2, Shape, Stroke, Vec2};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use tensolyth_cad::{BoundarySegment, CadLineKind, Drawing, EdgeSpan, RegionFace};
use tensolyth_core::ElemType;
use tensolyth_mesh::point_in_polygon;
use tensolyth_model::{EdgeLoad, Mesh, Model, SpringPlace, Stage, StageLoad, WaterCondition};

const MATERIAL_COLORS: [Color32; 8] = [
    Color32::from_rgb(58, 92, 126),
    Color32::from_rgb(108, 88, 62),
    Color32::from_rgb(66, 108, 82),
    Color32::from_rgb(112, 74, 98),
    Color32::from_rgb(120, 110, 60),
    Color32::from_rgb(60, 112, 116),
    Color32::from_rgb(124, 78, 66),
    Color32::from_rgb(88, 94, 118),
];
const GHOST: Color32 = Color32::from_rgb(120, 128, 140);
/// Light enough to read over contours and the canvas alike.
pub const UNDEFORMED: Color32 = Color32::from_rgb(200, 204, 210);
const BEAM: Color32 = Color32::YELLOW;
const BOLT: Color32 = Color32::from_rgb(120, 240, 140);
const SPRING: Color32 = Color32::from_rgb(130, 210, 255);
const INTERFACE: Color32 = Color32::from_rgb(255, 150, 90);
const WATER: Color32 = Color32::from_rgb(70, 190, 255);
const LOAD: Color32 = Color32::from_rgb(255, 110, 110);
const PICKED: Color32 = Color32::from_rgb(255, 90, 220);

/// Per-region geometry of a mesh, rebuilt only when the mesh changes.
pub struct MeshOutlines {
    regions: BTreeMap<i32, RegionOutline>,
    /// Boundary edges by undirected node pair: the regions beside them and their direction there.
    sides: HashMap<(usize, usize), Vec<(i32, [usize; 2])>>,
    /// Continuum regions touching each node.
    node_regions: Vec<Vec<i32>>,
    /// Boundary edges by position with the regions beside them, so the two faces of an interface
    /// are one edge.
    places: Vec<([[f64; 2]; 2], BTreeSet<i32>)>,
}

struct RegionOutline {
    edges: Vec<[usize; 2]>,
    label_at: [f64; 2],
}

impl MeshOutlines {
    pub fn new(mesh: &Mesh) -> Self {
        let mut regions = BTreeMap::new();
        let mut sides: HashMap<(usize, usize), Vec<(i32, [usize; 2])>> = HashMap::new();
        let mut node_regions: Vec<Vec<i32>> = vec![Vec::new(); mesh.nn()];
        for region in mesh.regions() {
            // Elements are counter-clockwise, so an edge inside the region appears in both
            // directions and a boundary edge has the region on its left.
            let mut directed: BTreeMap<(usize, usize), Vec<[usize; 2]>> = BTreeMap::new();
            let mut centers: Vec<[f64; 2]> = Vec::new();
            for (_, b) in mesh.continuum_blocks() {
                if b.region != Some(region) {
                    continue;
                }
                let nc = corner_count(b.etype);
                for e in 0..b.ne() {
                    let el = b.elem(e);
                    for &n in el {
                        if node_regions[n].last() != Some(&region) {
                            node_regions[n].push(region);
                        }
                    }
                    for i in 0..nc {
                        let edge = [el[i], el[(i + 1) % nc]];
                        directed.entry(key(edge)).or_default().push(edge);
                    }
                    centers.push(mean(el[..nc].iter().map(|&n| mesh.coords[n])));
                }
            }
            let edges: Vec<[usize; 2]> =
                directed.into_values().filter(|uses| uses.len() == 1).map(|uses| uses[0]).collect();
            for &edge in &edges {
                sides.entry(key(edge)).or_default().push((region, edge));
            }
            // The region centre may lie outside a concave region, so label the nearest element.
            let middle = mean(centers.iter().copied());
            let label_at = centers
                .into_iter()
                .min_by(|a, b| distance(*a, middle).total_cmp(&distance(*b, middle)))
                .unwrap_or(middle);
            regions.insert(region, RegionOutline { edges, label_at });
        }
        let mut places: BTreeMap<[[u64; 2]; 2], ([[f64; 2]; 2], BTreeSet<i32>, usize)> =
            BTreeMap::new();
        for (region, edge) in sides.values().flatten() {
            let ends = edge.map(|n| mesh.coords[n]);
            // Adding zero turns -0 into 0, which has other bits.
            let mut at = ends.map(|p| p.map(|v| (v + 0.0).to_bits()));
            at.sort_unstable();
            let place = places.entry(at).or_insert_with(|| (ends, BTreeSet::new(), 0));
            place.1.insert(*region);
            place.2 += 1;
        }
        // Both sides in one region: a joint through it, which bounds nothing.
        let bounds = |(ends, beside, uses): (_, BTreeSet<i32>, usize)| {
            (uses == beside.len()).then_some((ends, beside))
        };
        let places = places.into_values().filter_map(bounds).collect();
        Self { regions, sides, node_regions, places }
    }

    /// Regions lying entirely inside a window.
    pub fn regions_in(&self, mesh: &Mesh, window: Window) -> Vec<i32> {
        let inside = |e: &[usize; 2]| e.iter().all(|&n| in_window(window, mesh.coords[n]));
        let regions = self.regions.iter();
        regions.filter(|(_, o)| o.edges.iter().all(inside)).map(|(&r, _)| r).collect()
    }

    /// Whether a node still exists in a stage. Nodes of structures alone always do.
    pub fn node_is_active(&self, node: usize, stage: Option<&Stage>) -> bool {
        let regions = &self.node_regions[node];
        regions.is_empty() || regions.iter().any(|&r| is_active(stage, r))
    }

    /// Where the outer boundary and the edges of excavated regions were before deforming.
    fn undeformed<'a>(
        &'a self,
        active: &'a BTreeSet<i32>,
    ) -> impl Iterator<Item = [[f64; 2]; 2]> + 'a {
        let inside = |beside: &BTreeSet<i32>| beside.len() > 1 && beside.is_subset(active);
        self.places.iter().filter(move |(_, beside)| !inside(beside)).map(|(ends, _)| *ends)
    }

    /// Unit normal of a loaded edge pointing out of the active soil, or `None` if there is none.
    fn outward(&self, mesh: &Mesh, edge: [usize; 2], stage: &Stage) -> Option<[f64; 2]> {
        let beside = self.sides.get(&key(edge))?;
        let (_, [a, b]) = beside.iter().find(|(r, _)| is_active(Some(stage), *r))?;
        let (a, b) = (mesh.coords[*a], mesh.coords[*b]);
        let len = distance(a, b);
        (len > 0.0).then(|| [(b[1] - a[1]) / len, (a[0] - b[0]) / len])
    }
}

/// Region of the mesh at a point.
pub fn mesh_region_at(mesh: &Mesh, p: [f64; 2]) -> Option<i32> {
    let hit = |etype: ElemType, el: &[usize]| {
        let corners: Vec<[f64; 2]> =
            el[..corner_count(etype)].iter().map(|&n| mesh.coords[n]).collect();
        point_in_polygon(p, &corners)
    };
    mesh.continuum_blocks()
        .find(|(_, b)| b.conn.chunks(b.nen()).any(|el| hit(b.etype, el)))
        .and_then(|(_, b)| b.region)
}

/// Two opposite corners of a selection window in world coordinates.
pub type Window = [[f64; 2]; 2];

pub fn in_window([a, b]: Window, p: [f64; 2]) -> bool {
    (0..2).all(|k| a[k].min(b[k]) <= p[k] && p[k] <= a[k].max(b[k]))
}

fn key(edge: [usize; 2]) -> (usize, usize) {
    (edge[0].min(edge[1]), edge[0].max(edge[1]))
}

fn distance(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn mean(points: impl Iterator<Item = [f64; 2]>) -> [f64; 2] {
    let (sum, n) = points.fold(([0.0; 2], 0.0), |(s, n), p| ([s[0] + p[0], s[1] + p[1]], n + 1.0));
    [sum[0] / n, sum[1] / n]
}

pub fn corner_count(etype: ElemType) -> usize {
    match etype {
        ElemType::Q4 | ElemType::Q8 => 4,
        _ => 3,
    }
}

/// Whether a region exists in a stage; every region does when the stage lists none.
pub fn is_active(stage: Option<&Stage>, region: i32) -> bool {
    stage.and_then(|s| s.active_regions.as_ref()).is_none_or(|active| active.contains(&region))
}

/// Material of a region in a stage, including the stage's override.
fn material_in_stage<'a>(
    model: &'a Model,
    stage: Option<&'a Stage>,
    region: i32,
) -> Option<&'a str> {
    stage
        .and_then(|s| s.material_override.get(&region))
        .or_else(|| model.region_material.get(&region))
        .map(String::as_str)
}

/// Fill colour of a region in a stage. Regions with the same material look the same.
pub fn region_color(model: &Model, stage: Option<&Stage>, region: i32) -> Color32 {
    material_in_stage(model, stage, region)
        .and_then(|name| model.materials.keys().position(|k| k == name))
        .map_or(GHOST, |i| MATERIAL_COLORS[i % MATERIAL_COLORS.len()])
}

fn faint(color: Color32) -> Color32 {
    color.gamma_multiply(0.25)
}

fn paint_region_label(
    painter: &Painter,
    at: Pos2,
    region: i32,
    material: Option<&str>,
    active: bool,
) {
    let (state, color) = if active {
        (material.unwrap_or("no material"), Color32::WHITE)
    } else {
        ("excavated", GHOST)
    };
    let text = format!("R{region} · {state}");
    let galley = painter.layout_no_wrap(text, FontId::proportional(12.0), color);
    let rect = egui::Rect::from_center_size(at, galley.size());
    let back = Color32::from_rgba_unmultiplied(18, 22, 28, 170);
    painter.rect_filled(rect.expand(3.0), 3.0, back);
    painter.galley(rect.min, galley, color);
}

fn paint_ghost(painter: &Painter, path: &[Pos2]) {
    painter.extend(Shape::dashed_line(path, Stroke::new(1.2_f32, GHOST), 6.0, 5.0));
}

/// A face of the CAD drawing with triangles for filling it.
pub struct CadFace {
    face: RegionFace,
    triangles: Vec<[[f64; 2]; 3]>,
}

/// What a drawing consists of once its lines are resolved, and the drawing it was computed from.
pub struct CadGeometry {
    pub drawing: Drawing,
    pub faces: Vec<CadFace>,
    pub segments: Vec<BoundarySegment>,
    /// Joints of each network of the drawing.
    joints: Vec<Vec<[[f64; 2]; 2]>>,
}

impl CadGeometry {
    pub fn new(drawing: &Drawing, previous: Option<&Mesh>) -> Self {
        Self {
            drawing: drawing.clone(),
            faces: cad_faces(drawing, previous),
            segments: drawing.boundary_segments().unwrap_or_default(),
            joints: (drawing.networks.iter())
                .map(|n| drawing.network_joints(n).unwrap_or_default())
                .collect(),
        }
    }

    pub fn region_at(&self, p: [f64; 2]) -> Option<i32> {
        visible_faces(&self.drawing, &self.faces)
            .find(|f| f.face.face.contains(p))
            .map(|f| f.face.region)
    }

    /// Regions lying entirely inside a window.
    pub fn regions_in(&self, window: Window) -> Vec<i32> {
        visible_faces(&self.drawing, &self.faces)
            .filter(|f| f.face.face.outline.iter().all(|&p| in_window(window, p)))
            .map(|f| f.face.region)
            .collect()
    }
}

/// Regions the drawing would be meshed into. Empty while the geometry cannot be resolved.
fn cad_faces(drawing: &Drawing, previous: Option<&Mesh>) -> Vec<CadFace> {
    let faces = drawing.region_faces(previous).unwrap_or_default();
    faces
        .into_iter()
        .map(|face| CadFace { triangles: face.face.triangulate().unwrap_or_default(), face })
        .collect()
}

/// Fill the regions of the drawing as they are in `stage`. A face drawn since the last mesh shows
/// the assignments it will inherit.
pub fn paint_cad_regions(
    painter: &Painter,
    drawing: &Drawing,
    faces: &[CadFace],
    model: Option<&Model>,
    stage: Option<&Stage>,
    to_screen: impl Fn([f64; 2]) -> Pos2,
) {
    for f in visible_faces(drawing, faces) {
        let source = f.face.previous.unwrap_or(f.face.region);
        if is_active(stage, source) {
            let fill = model.map_or(GHOST, |m| region_color(m, stage, source));
            let mut mesh = egui::Mesh::default();
            for p in f.triangles.iter().flatten() {
                let i = mesh.vertices.len() as u32;
                mesh.colored_vertex(to_screen(*p), fill.gamma_multiply(0.75));
                mesh.indices.push(i);
            }
            painter.add(mesh);
        } else {
            for lp in std::iter::once(&f.face.face.outline).chain(&f.face.face.holes) {
                let mut path: Vec<Pos2> = lp.iter().map(|&p| to_screen(p)).collect();
                path.extend(path.first().copied());
                paint_ghost(painter, &path);
            }
        }
    }
}

fn visible_faces<'a>(
    drawing: &'a Drawing,
    faces: &'a [CadFace],
) -> impl Iterator<Item = &'a CadFace> {
    faces.iter().filter(|f| drawing.regions[f.face.source].visible)
}

/// Label the regions of the drawing. Drawn after everything that could cover the text.
pub fn paint_cad_labels(
    painter: &Painter,
    drawing: &Drawing,
    faces: &[CadFace],
    model: Option<&Model>,
    stage: Option<&Stage>,
    to_screen: impl Fn([f64; 2]) -> Pos2,
) {
    for f in visible_faces(drawing, faces) {
        let source = f.face.previous.unwrap_or(f.face.region);
        let material = model.and_then(|m| material_in_stage(m, stage, source));
        let active = is_active(stage, source);
        let at = to_screen(f.face.face.seed);
        paint_region_label(painter, at, f.face.region, material, active);
    }
}

/// Draw CAD lines, joint networks, and bolts, faint while they are not installed in `stage`.
pub fn paint_cad_supports(
    painter: &Painter,
    drawing: &Drawing,
    geometry: Option<&CadGeometry>,
    model: Option<&Model>,
    stage: Option<&Stage>,
    to_screen: impl Fn([f64; 2]) -> Pos2,
) {
    // A support drawn since the last mesh is not in the model yet and has no stage.
    let known = |tag: &str| {
        model
            .is_some_and(|m| m.mesh.structural_blocks().any(|(_, b)| b.tag.as_deref() == Some(tag)))
    };
    let installed =
        |tag: &str| !known(tag) || stage.is_some_and(|s| s.active_structures.contains(tag));

    for (n, joints) in drawing.networks.iter().zip(geometry.map_or(&[][..], |g| &g.joints)) {
        let shade = if installed(&n.name) { INTERFACE } else { faint(INTERFACE) };
        for joint in joints.iter().filter(|_| n.visible) {
            painter.line_segment(joint.map(&to_screen), Stroke::new(1.5_f32, shade));
        }
    }
    for l in drawing.lines.iter().filter(|l| l.visible) {
        let path: Vec<Pos2> = l.vertices.iter().map(|&p| to_screen(p)).collect();
        if l.kind == CadLineKind::Joint {
            let shade = if installed(&l.name) { INTERFACE } else { faint(INTERFACE) };
            painter.extend(Shape::dashed_line(&path, Stroke::new(2.5_f32, shade), 10.0, 4.0));
            continue;
        }
        if l.kind == CadLineKind::Geogrid {
            let shade = if installed(&l.name) { BOLT } else { faint(BOLT) };
            painter.extend(Shape::dashed_line(&path, Stroke::new(2.5_f32, shade), 5.0, 3.0));
            continue;
        }
        if !matches!(l.kind, CadLineKind::Liner | CadLineKind::Pile) {
            painter.add(Shape::line(path, Stroke::new(1.5_f32, Color32::LIGHT_GRAY)));
            continue;
        }
        let sides: &[(&str, f32)] = match (l.add_interfaces, &l.ring) {
            (true, _) => &[("ifL", 1.0), ("ifR", -1.0)],
            (false, Some(_)) => &[("ifR", -1.0)],
            (false, None) => &[],
        };
        for &(suffix, side) in sides {
            let color = if installed(&format!("{}_{suffix}", l.name)) {
                INTERFACE
            } else {
                faint(INTERFACE)
            };
            for w in path.windows(2) {
                paint_beside(painter, w[0], w[1], side, color);
            }
        }
        let color = if installed(&l.name) { BEAM } else { faint(BEAM) };
        painter.add(Shape::line(path, Stroke::new(2.5_f32, color)));
    }
    for b in drawing.bolts.iter().filter(|b| b.visible) {
        let color = if installed(b.tag()) { BOLT } else { faint(BOLT) };
        painter.line_segment([to_screen(b.head), to_screen(b.anchor)], Stroke::new(2.0_f32, color));
        if let Some(part) = b.bonded_part() {
            painter.line_segment(part.map(&to_screen), Stroke::new(5.0_f32, color));
        }
    }
}

/// Thin line 3 px beside `a -> b`: on the left (`side = 1`) or right (`side = -1`) as seen in world
/// coordinates, where y points up.
fn paint_beside(painter: &Painter, a: Pos2, b: Pos2, side: f32, color: Color32) {
    let dir = (b - a).normalized();
    let shift = side * 3.0 * Vec2::new(dir.y, -dir.x);
    painter.line_segment([a + shift, b + shift], Stroke::new(1.2_f32, color));
}

/// Outline the excavated regions of the mesh.
pub fn paint_mesh_ghosts(
    painter: &Painter,
    mesh: &Mesh,
    outlines: &MeshOutlines,
    stage: Option<&Stage>,
    to_screen: impl Fn([f64; 2]) -> Pos2,
) {
    for (&region, outline) in &outlines.regions {
        if !is_active(stage, region) {
            for e in &outline.edges {
                paint_ghost(painter, &e.map(|n| to_screen(mesh.coords[n])));
            }
        }
    }
}

/// Draw the outer and excavation boundaries where they were before the ground deformed.
///
/// Drawn over the contours, as ground moving into an excavation would cover them.
pub fn paint_undeformed(
    painter: &Painter,
    outlines: &MeshOutlines,
    active: &BTreeSet<i32>,
    to_screen: impl Fn([f64; 2]) -> Pos2,
) {
    let stroke = Stroke::new(1.0_f32, UNDEFORMED);
    for ends in outlines.undeformed(active) {
        painter.line_segment(ends.map(&to_screen), stroke);
    }
}

/// Label the regions of the mesh. Drawn after everything that could cover the text.
pub fn paint_mesh_labels(
    painter: &Painter,
    model: &Model,
    outlines: &MeshOutlines,
    stage: Option<&Stage>,
    to_screen: impl Fn([f64; 2]) -> Pos2,
) {
    for (&region, outline) in &outlines.regions {
        let material = material_in_stage(model, stage, region);
        let active = is_active(stage, region);
        paint_region_label(painter, to_screen(outline.label_at), region, material, active);
    }
}

/// Draw the structural elements of the mesh, faint while they are not installed in `stage`.
pub fn paint_mesh_supports(
    painter: &Painter,
    mesh: &Mesh,
    stage: Option<&Stage>,
    node_pos: impl Fn(usize) -> Pos2,
) {
    for (_, b) in mesh.structural_blocks() {
        let installed =
            b.tag.as_ref().is_some_and(|t| stage.is_some_and(|s| s.active_structures.contains(t)));
        let shade = |c: Color32| if installed { c } else { faint(c) };
        for e in 0..b.ne() {
            let el = b.elem(e);
            let (p, q) = (node_pos(el[0]), node_pos(el[1]));
            match b.etype {
                ElemType::Beam2 => {
                    painter.line_segment([p, q], Stroke::new(2.5_f32, shade(BEAM)));
                }
                ElemType::Bar2 | ElemType::Bond4 | ElemType::Tendon3 => {
                    painter.line_segment([p, q], Stroke::new(2.0_f32, shade(BOLT)));
                }
                // Face 2 is on the left of face 1.
                ElemType::Iface4 | ElemType::Iface6 => {
                    paint_beside(painter, p, q, 1.0, shade(INTERFACE));
                }
                _ => {}
            }
        }
    }
}

/// Traction of an edge load at a place in world axes, with the solver's sign convention: positive `qn` pushes
/// into the soil and positive `qt` acts 90° counter-clockwise from the outward normal.
fn traction(load: &EdgeLoad, outward: [f64; 2], at: [f64; 2]) -> [f64; 2] {
    let factor = load.profile.as_ref().map_or(1.0, |p| p.factor(at));
    [
        factor * (load.q[0] - load.qn * outward[0] - load.qt * outward[1]),
        factor * (load.q[1] - load.qn * outward[1] + load.qt * outward[0]),
    ]
}

/// Draw the edge and point loads of `stage` as arrows in the direction they act.
pub fn paint_loads(
    painter: &Painter,
    model: &Model,
    outlines: &MeshOutlines,
    stage: &Stage,
    node_pos: impl Fn(usize) -> Pos2,
) {
    for load in &stage.loads {
        match load {
            StageLoad::Edge(el) => {
                let edges = model.mesh.edge_sets.get(&el.edge_set);
                let edges = edges.into_iter().flatten().map(|e| [e[0], e[1]]);
                let pushed = |ends: [usize; 2]| {
                    let outward = outlines.outward(&model.mesh, ends, stage)?;
                    let at = mean(ends.iter().map(|&n| model.mesh.coords[n]));
                    Some((ends, traction(el, outward, at)))
                };
                let arrows: Vec<_> = edges.filter_map(pushed).collect();
                let size = |q: [f64; 2]| q[0].hypot(q[1]);
                let largest = arrows.iter().map(|a| size(a.1)).fold(0.0, f64::max);
                for &(ends, q) in arrows.iter().step_by((arrows.len() / 16).max(1)) {
                    let tip = node_pos(ends[0]).lerp(node_pos(ends[1]), 0.5);
                    // Longer where a load with a profile is larger.
                    paint_arrow(painter, tip, q, 6.0 + 12.0 * (size(q) / largest) as f32);
                }
            }
            StageLoad::Point(pl) => {
                if pl.node < model.mesh.nn() && outlines.node_is_active(pl.node, Some(stage)) {
                    paint_arrow(painter, node_pos(pl.node), [pl.fx, pl.fy], 30.0);
                }
            }
        }
    }
}

/// Draw the springs of a stage as zigzags behind the nodes or edges they hold.
pub fn paint_springs(
    painter: &Painter,
    model: &Model,
    outlines: &MeshOutlines,
    stage: &Stage,
    node_pos: impl Fn(usize) -> Pos2,
) {
    let zigzag = |at: Pos2, away: Vec2| {
        let side = away.rot90();
        let point = |i: usize| {
            let wide = if i == 0 || i == 6 { 0.0 } else { [3.0, -3.0][i % 2] };
            at + 2.5 * i as f32 * away + wide * side
        };
        painter.add(Shape::line((0..=6).map(point).collect(), Stroke::new(1.2_f32, SPRING)));
    };
    for s in &stage.springs {
        match &s.place {
            SpringPlace::Nodes(set) => {
                let nodes = model.mesh.node_sets.get(set).map_or(&[][..], |n| &n[..]);
                for &n in nodes.iter().step_by((nodes.len() / 24).max(1)) {
                    if outlines.node_is_active(n, Some(stage)) {
                        let upright = s.stiffness[1] >= s.stiffness[0];
                        let away = if upright { Vec2::new(0.0, 1.0) } else { Vec2::new(-1.0, 0.0) };
                        zigzag(node_pos(n), away);
                    }
                }
            }
            SpringPlace::Bed(set) => {
                let edges = model.mesh.edge_sets.get(set).map_or(&[][..], |e| &e[..]);
                for e in edges.iter().step_by((edges.len() / 24).max(1)) {
                    let ends = [e[0], e[1]];
                    if let Some(out) = outlines.outward(&model.mesh, ends, stage) {
                        let at = node_pos(ends[0]).lerp(node_pos(ends[1]), 0.5);
                        zigzag(at, Vec2::new(out[0] as f32, -out[1] as f32));
                    }
                }
            }
        }
    }
}

/// Arrow of fixed screen length ending at `tip`, pointing along the world vector `force`.
fn paint_arrow(painter: &Painter, tip: Pos2, force: [f64; 2], length: f32) {
    let size = force[0].hypot(force[1]);
    if size < 1e-12 {
        return;
    }
    let dir = Vec2::new((force[0] / size) as f32, (-force[1] / size) as f32);
    let stroke = Stroke::new(1.6_f32, LOAD);
    painter.line_segment([tip - length * dir, tip], stroke);
    for side in [1.0_f32, -1.0] {
        let barb = -6.0 * dir + 3.5 * side * dir.rot90();
        painter.line_segment([tip + barb, tip], stroke);
    }
}

/// Water level of a piezometric line between `x0` and `x1`, extended level beyond its ends.
fn piezo_path(water: &WaterCondition, x0: f64, x1: f64) -> Vec<[f64; 2]> {
    let WaterCondition::PiezoLine { polyline } = water else {
        return Vec::new();
    };
    let inner = polyline.iter().map(|p| p[0]).filter(|&x| x > x0 && x < x1);
    std::iter::once(x0).chain(inner).chain([x1]).map(|x| [x, water.head_at(x)]).collect()
}

/// Draw the piezometric line of a stage across the model with the usual water table marker.
pub fn paint_piezo_line(
    painter: &Painter,
    water: &WaterCondition,
    x_range: (f64, f64),
    to_screen: impl Fn([f64; 2]) -> Pos2,
) {
    let path = piezo_path(water, x_range.0, x_range.1);
    if path.is_empty() {
        return;
    }
    let stroke = Stroke::new(1.8_f32, WATER);
    let screen: Vec<Pos2> = path.iter().map(|&p| to_screen(p)).collect();
    painter.extend(Shape::dashed_line(&screen, stroke, 10.0, 4.0));
    let x = x_range.0 + 0.1 * (x_range.1 - x_range.0);
    let at = to_screen([x, water.head_at(x)]);
    painter.add(Shape::closed_line(
        vec![at, at + Vec2::new(-6.0, -10.0), at + Vec2::new(6.0, -10.0)],
        stroke,
    ));
}

/// Handles for dragging the vertices of a piezometric line.
pub fn paint_piezo_handles(
    painter: &Painter,
    water: &WaterCondition,
    to_screen: impl Fn([f64; 2]) -> Pos2,
) {
    if let WaterCondition::PiezoLine { polyline } = water {
        for &p in polyline {
            painter.circle_filled(to_screen(p), 4.0, WATER);
        }
    }
}

/// Highlight the picked boundary pieces.
pub fn paint_picks(
    painter: &Painter,
    segments: &[BoundarySegment],
    picked: &[EdgeSpan],
    to_screen: impl Fn([f64; 2]) -> Pos2,
) {
    for s in segments {
        if picked.contains(&s.span) {
            painter.line_segment(s.ends.map(&to_screen), Stroke::new(4.0_f32, PICKED));
        }
        for end in [0, 1] {
            if picked.contains(&s.end_span(end)) {
                painter.circle_filled(to_screen(s.ends[end]), 5.0, PICKED);
            }
        }
    }
}

pub fn paint_window(painter: &Painter, a: Pos2, b: Pos2) {
    let rect = egui::Rect::from_two_pos(a, b);
    painter.rect_filled(rect, 0.0, PICKED.gamma_multiply(0.12));
    let stroke = Stroke::new(1.0_f32, PICKED);
    painter.rect_stroke(rect, 0.0, stroke, egui::StrokeKind::Middle);
}

/// Smallest and largest x of a set of points, or `None` if there are none.
pub fn x_range<'a>(points: impl IntoIterator<Item = &'a [f64; 2]>) -> Option<(f64, f64)> {
    points.into_iter().fold(None, |range, p| {
        let (lo, hi) = range.unwrap_or((p[0], p[0]));
        Some((lo.min(p[0]), hi.max(p[0])))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pit_model() -> Model {
        let mut drawing = Drawing::new(2.0);
        drawing.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        drawing.add_rectangle("pit", 2, 6.0, 6.0, 6.0, 4.0);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mesh = drawing.remesh(ElemType::T6, Some(&base.mesh)).unwrap();
        tensolyth_cad::transfer_model(&base, mesh)
    }

    fn edge_load(qn: f64, qt: f64) -> EdgeLoad {
        EdgeLoad { edge_set: String::new(), qn, qt, ..EdgeLoad::default() }
    }

    #[test]
    fn loads_follow_the_edge_and_the_excavation() {
        let model = pit_model();
        let outlines = MeshOutlines::new(&model.mesh);
        let all = Stage::new("all");
        let dug = Stage { active_regions: Some(BTreeSet::from([1])), ..Stage::new("dug") };
        let edge = |set: &str| {
            let e = &model.mesh.edge_sets[set][0];
            [e[0], e[1]]
        };
        let outward = |set: &str, stage: &Stage| outlines.outward(&model.mesh, edge(set), stage);
        let close = |a: [f64; 2], b: [f64; 2]| distance(a, b) < 1e-9;

        assert!(close(outward("left", &all).unwrap(), [-1.0, 0.0]));
        // The floor is exposed upwards once the pit is gone, and its surface no longer exists.
        assert!(close(outward("pit_edge_1", &dug).unwrap(), [0.0, 1.0]));
        assert!(close(outward("pit_edge_3", &all).unwrap(), [0.0, 1.0]));
        assert!(outward("pit_edge_3", &dug).is_none());

        // Pressure on the left side pushes right; shear there is 90 degrees from the normal.
        assert!(close(traction(&edge_load(5.0, 0.0), [-1.0, 0.0], [0.0; 2]), [5.0, 0.0]));
        assert!(close(traction(&edge_load(0.0, 5.0), [-1.0, 0.0], [0.0; 2]), [0.0, -5.0]));
        // Half of a sideways load that fades out over 10 m of height.
        let points = vec![[0.0, 1.0], [10.0, 0.0]];
        let fading = EdgeLoad {
            q: [8.0, 0.0],
            profile: Some(tensolyth_model::LoadProfile { vertical: true, points }),
            ..edge_load(0.0, 0.0)
        };
        assert!(close(traction(&fading, [-1.0, 0.0], [0.0, 5.0]), [4.0, 0.0]));
    }

    #[test]
    fn nodes_and_materials_follow_the_stage() {
        let mut model = pit_model();
        let outlines = MeshOutlines::new(&model.mesh);
        let node_at = |x: f64, y: f64| {
            let near = |c: &[f64; 2]| distance(*c, [x, y]) < 1e-9;
            model.mesh.coords.iter().position(near).unwrap()
        };
        let mut dug = Stage { active_regions: Some(BTreeSet::from([1])), ..Stage::new("dug") };
        let inside_top = model.mesh.edge_sets["pit_edge_3"][0][2];
        assert!(!outlines.node_is_active(inside_top, Some(&dug)));
        assert!(outlines.node_is_active(inside_top, None));
        assert!(outlines.node_is_active(node_at(6.0, 6.0), Some(&dug)));

        let soil = model.region_material[&1].clone();
        let mut grout = model.materials[&soil].clone();
        grout.name = "zz_grout".into();
        model.materials.insert("zz_grout".into(), grout);
        assert_eq!(material_in_stage(&model, Some(&dug), 1), Some(soil.as_str()));
        let before = region_color(&model, Some(&dug), 1);
        dug.material_override.insert(1, "zz_grout".into());
        assert_eq!(material_in_stage(&model, Some(&dug), 1), Some("zz_grout"));
        assert_ne!(region_color(&model, Some(&dug), 1), before);
    }

    #[test]
    fn piezo_line_spans_the_model() {
        let water = WaterCondition::piezo(vec![[-5.0, 9.0], [5.0, 8.0], [10.0, 4.0]]).unwrap();
        assert_eq!(
            piezo_path(&water, 0.0, 20.0),
            [[0.0, 8.5], [5.0, 8.0], [10.0, 4.0], [20.0, 4.0]]
        );
        assert!(piezo_path(&WaterCondition::None, 0.0, 20.0).is_empty());
    }

    #[test]
    fn undeformed_outline_is_the_outer_boundary_and_excavations() {
        let mut model = pit_model();
        let length = |mesh: &Mesh, active: &[i32]| -> f64 {
            let active = active.iter().copied().collect();
            MeshOutlines::new(mesh).undeformed(&active).map(|[a, b]| distance(a, b)).sum()
        };
        // The pit is open at the top: 60 m around the ground, 14 m along its walls and floor.
        assert!((length(&model.mesh, &[1, 2]) - 60.0).abs() < 1e-9);
        assert!((length(&model.mesh, &[1]) - 74.0).abs() < 1e-9);

        // An interface along a wall doubles its nodes but not the outline.
        let wall: Vec<usize> = {
            let on_wall = |p: &[f64; 2]| (p[0] - 6.0).abs() < 1e-9 && p[1] > 6.0 - 1e-9;
            let nodes = model.mesh.coords.iter().enumerate().filter(|(_, p)| on_wall(p));
            let mut nodes: Vec<_> = nodes.map(|(i, p)| (i, p[1])).collect();
            nodes.sort_by(|a, b| a.1.total_cmp(&b.1));
            nodes.into_iter().map(|(i, _)| i).collect()
        };
        let edges = wall.as_chunks::<2>().0.iter().zip(wall[2..].iter().step_by(2));
        let edges: Vec<Vec<usize>> = edges.map(|(c, &b)| vec![c[0], b, c[1]]).collect();
        let before = model.mesh.nn();
        model.mesh.edge_sets.insert("wall".into(), edges);
        let side = tensolyth_mesh::InterfaceSide::Left;
        model.mesh = tensolyth_mesh::insert_interface(&model.mesh, "wall", "wall", side).unwrap();
        assert!(model.mesh.nn() > before);
        assert!((length(&model.mesh, &[1, 2]) - 60.0).abs() < 1e-9);
        assert!((length(&model.mesh, &[1]) - 74.0).abs() < 1e-9);
    }
}
