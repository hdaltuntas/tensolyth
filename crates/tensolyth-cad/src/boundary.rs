//! Picking pieces of the drawing's boundaries for restraints, loads, and seepage conditions.
//!
//! A picked piece is stored relative to the polygon edge or line it lies on, so it follows when
//! vertices are dragged and still covers its whole extent when a new line cuts it.

use crate::Drawing;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashSet};
use tensolyth_core::Result;
use tensolyth_mesh::Domain;
use tensolyth_model::{Fixity, Mesh, Model, StageLoad, WaterCondition};

/// Part of a named edge between two fractions of its length. Equal fractions denote a point.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EdgeSpan {
    pub edge: String,
    pub from: f64,
    pub to: f64,
}

impl EdgeSpan {
    pub fn is_point(&self) -> bool {
        self.from == self.to
    }
}

/// Picked pieces that become one named edge and node set of the mesh.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BoundaryGroup {
    pub name: String,
    pub spans: Vec<EdgeSpan>,
}

/// Piece of a boundary between two junctions, the smallest one that can be picked.
#[derive(Debug, Clone, PartialEq)]
pub struct BoundarySegment {
    pub span: EdgeSpan,
    pub ends: [[f64; 2]; 2],
    /// Junction at each end; segments meeting there have the same number.
    pub junctions: [usize; 2],
}

impl BoundarySegment {
    /// Span of one end point.
    pub fn end_span(&self, end: usize) -> EdgeSpan {
        let at = [self.span.from, self.span.to][end];
        EdgeSpan { edge: self.span.edge.clone(), from: at, to: at }
    }
}

type Segments = Vec<([f64; 2], [f64; 2])>;

fn length((a, b): &([f64; 2], [f64; 2])) -> f64 {
    (b[0] - a[0]).hypot(b[1] - a[1])
}

/// The straight pieces of every named edge in drawing order.
fn named_edges(domain: &Domain) -> BTreeMap<String, Segments> {
    let mut out: BTreeMap<String, Segments> = BTreeMap::new();
    for (a, b, name) in domain.segments() {
        if let Some(name) = name {
            out.entry(name.to_string()).or_default().push((a, b));
        }
    }
    out
}

/// Fraction of the edge length at the point of `edge` closest to `p`.
fn fraction_at(edge: &Segments, p: [f64; 2]) -> f64 {
    let total: f64 = edge.iter().map(length).sum();
    let mut before = 0.0;
    let mut best = (f64::INFINITY, 0.0);
    for seg in edge {
        let (a, b) = seg;
        let len = length(seg);
        if len > 0.0 {
            let d = [(b[0] - a[0]) / len, (b[1] - a[1]) / len];
            let along = ((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]).clamp(0.0, len);
            let off = (a[0] + along * d[0] - p[0]).hypot(a[1] + along * d[1] - p[1]);
            if off < best.0 {
                best = (off, (before + along) / total);
            }
        }
        before += len;
    }
    best.1
}

/// Point at a fraction of the edge length.
fn point_at(edge: &Segments, fraction: f64) -> [f64; 2] {
    let mut left = fraction * edge.iter().map(length).sum::<f64>();
    for (i, seg) in edge.iter().enumerate() {
        let len = length(seg);
        if left <= len || i + 1 == edge.len() {
            let t = if len > 0.0 { (left / len).min(1.0) } else { 0.0 };
            let (a, b) = seg;
            return [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
        }
        left -= len;
    }
    [f64::NAN; 2]
}

/// Fraction of an edge's length after an edit for a fraction before it. A place keeps its share of the
/// straight piece it is on. If a vertex was taken out, it goes to the closest place instead.
fn refit(old: &Segments, new: &Segments, fraction: f64) -> f64 {
    if fraction <= 0.0 || fraction >= 1.0 {
        return fraction;
    }
    if old.len() != new.len() {
        return fraction_at(new, point_at(old, fraction));
    }
    let total: f64 = new.iter().map(length).sum();
    let mut left = fraction * old.iter().map(length).sum::<f64>();
    let mut before = 0.0;
    for (was, is) in old.iter().zip(new) {
        let len = length(was);
        if left <= len {
            let share = if len > 0.0 { left / len } else { 0.0 };
            return (before + share * length(is)) / total;
        }
        left -= len;
        before += length(is);
    }
    1.0
}

/// Mesh edges lying on a span.
fn span_edges(edges: &BTreeMap<String, Segments>, mesh: &Mesh, span: &EdgeSpan) -> Vec<Vec<usize>> {
    let (Some(line), Some(set)) = (edges.get(&span.edge), mesh.edge_sets.get(&span.edge)) else {
        return Vec::new();
    };
    set.iter()
        .filter(|e| {
            let (a, b) = (mesh.coords[e[0]], mesh.coords[e[1]]);
            let at = fraction_at(line, [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]);
            span.from < at && at < span.to
        })
        .cloned()
        .collect()
}

/// Mesh node at a point span.
fn span_node(edges: &BTreeMap<String, Segments>, mesh: &Mesh, span: &EdgeSpan) -> Option<usize> {
    let p = point_at(edges.get(&span.edge)?, span.from);
    let off = |n: usize| (mesh.coords[n][0] - p[0]).hypot(mesh.coords[n][1] - p[1]);
    let nodes = mesh.node_sets.get(&span.edge)?;
    nodes.iter().copied().min_by(|&a, &b| off(a).total_cmp(&off(b)))
}

fn key(edge: &[usize]) -> (usize, usize) {
    (edge[0].min(edge[1]), edge[0].max(edge[1]))
}

/// Add an edge and node set for every boundary group of the drawing.
pub(crate) fn add_group_sets(drawing: &Drawing, domain: &Domain, mesh: &mut Mesh) {
    if drawing.boundary_groups.is_empty() {
        return;
    }
    let edges = named_edges(domain);
    for group in &drawing.boundary_groups {
        let mut seen = HashSet::new();
        let mut set: Vec<Vec<usize>> = Vec::new();
        let mut nodes: Vec<usize> = Vec::new();
        for span in &group.spans {
            if span.is_point() {
                nodes.extend(span_node(&edges, mesh, span));
            } else {
                let on_span = span_edges(&edges, mesh, span);
                set.extend(on_span.into_iter().filter(|e| seen.insert(key(e))));
            }
        }
        nodes.extend(set.iter().flatten());
        nodes.sort_unstable();
        nodes.dedup();
        if !set.is_empty() {
            mesh.edge_sets.insert(group.name.clone(), set);
        }
        if !nodes.is_empty() {
            mesh.node_sets.insert(group.name.clone(), nodes);
        }
    }
}

impl Drawing {
    /// All boundaries, cut wherever they meet. A piece shared by several edges is listed once.
    pub fn boundary_segments(&self) -> Result<Vec<BoundarySegment>> {
        // Bolts may end on a boundary without cutting it into pieces to pick.
        let mut domain = self.domain();
        domain.points.clear();
        domain.embedded.clear();
        let arr = domain.arrangement()?;
        let edges = named_edges(&domain);
        let mut seen = HashSet::new();
        let mut out = Vec::new();
        for ((_, _, name), chain) in domain.segments().into_iter().zip(&arr.chains) {
            let Some(name) = name else { continue };
            let line = &edges[name];
            for w in chain.windows(2) {
                if !seen.insert(key(w)) {
                    continue;
                }
                let ends = [arr.nodes[w[0]], arr.nodes[w[1]]];
                // The middle is unambiguous even where an edge closes on itself.
                let mid = [0.5 * (ends[0][0] + ends[1][0]), 0.5 * (ends[0][1] + ends[1][1])];
                let half = 0.5 * length(&(ends[0], ends[1])) / line.iter().map(length).sum::<f64>();
                let at = fraction_at(line, mid);
                out.push(BoundarySegment {
                    span: EdgeSpan { edge: name.to_string(), from: at - half, to: at + half },
                    ends,
                    junctions: [w[0], w[1]],
                });
            }
        }
        Ok(out)
    }

    /// Position of a point span.
    pub fn point_of(&self, span: &EdgeSpan) -> Option<[f64; 2]> {
        let edges = named_edges(&self.domain());
        edges.get(&span.edge).map(|e| point_at(e, span.from))
    }

    /// Store picked pieces under a new name, which the next mesh has as edge and node set.
    pub fn add_boundary_group(&mut self, prefix: &str, spans: Vec<EdgeSpan>) -> String {
        let name = self.unused_name(&format!("{prefix}_{}", self.boundary_groups.len() + 1));
        self.boundary_groups.push(BoundaryGroup { name: name.clone(), spans });
        name
    }

    /// Keep picked pieces where they were between the vertices of their edges after an edit of
    /// `before`. They are stored as shares of the whole length, which changes with every piece.
    pub(crate) fn refit_boundary_groups(&mut self, before: &Drawing) {
        if self.boundary_groups.is_empty() {
            return;
        }
        let [old, new] = [before, &*self].map(|d| named_edges(&d.domain()));
        for span in self.boundary_groups.iter_mut().flat_map(|g| &mut g.spans) {
            let (Some(old), Some(new)) = (old.get(&span.edge), new.get(&span.edge)) else {
                continue;
            };
            if old == new || (old.len() == 1 && new.len() == 1) {
                continue;
            }
            let [from, to] = [span.from, span.to].map(|f| refit(old, new, f));
            if from < to || span.is_point() {
                (span.from, span.to) = (from, to);
            }
        }
    }

    /// Drop groups `model` no longer refers to.
    pub fn prune_boundary_groups(&mut self, model: &Model) {
        let used = referenced_sets(model);
        self.boundary_groups.retain(|g| used.contains(g.name.as_str()));
    }

    /// Give the picked pieces exactly this restraint, free if neither direction is fixed. Restraints
    /// that covered them before keep the rest of their extent.
    ///
    /// `model` must have been meshed from this drawing; mesh again afterwards.
    pub fn restrain(
        &mut self,
        model: &mut Model,
        picked: &[EdgeSpan],
        ux: bool,
        uy: bool,
    ) -> Result<()> {
        let edges = named_edges(&self.domain());
        let mesh = &model.mesh;
        let keys = |span: &EdgeSpan| -> Vec<(usize, usize)> {
            span_edges(&edges, mesh, span).iter().map(|e| key(e)).collect()
        };
        let taken: HashSet<(usize, usize)> = picked.iter().flat_map(&keys).collect();
        let taken_nodes: HashSet<usize> = picked
            .iter()
            .filter(|s| s.is_point())
            .filter_map(|s| span_node(&edges, mesh, s))
            .collect();
        let segments: Vec<(EdgeSpan, Vec<(usize, usize)>)> = self
            .boundary_segments()?
            .into_iter()
            .map(|s| (s.span.clone(), keys(&s.span)))
            .filter(|(_, k)| !k.is_empty())
            .collect();

        let mut kept: Vec<Fixity> = Vec::new();
        for mut fixity in std::mem::take(&mut model.fixities) {
            let rest: Vec<EdgeSpan> = if let Some(set) = model.mesh.edge_sets.get(&fixity.node_set)
            {
                let covered: HashSet<(usize, usize)> = set.iter().map(|e| key(e)).collect();
                if covered.is_disjoint(&taken) {
                    kept.push(fixity);
                    continue;
                }
                segments
                    .iter()
                    .filter(|(_, k)| k.iter().all(|e| covered.contains(e) && !taken.contains(e)))
                    .map(|(span, _)| span.clone())
                    .collect()
            } else {
                // Restrained points.
                let group = self.boundary_groups.iter().find(|g| g.name == fixity.node_set);
                let is_taken = |s: &EdgeSpan| {
                    span_node(&edges, &model.mesh, s).is_some_and(|n| taken_nodes.contains(&n))
                };
                match group {
                    Some(g) if g.spans.iter().any(is_taken) => {
                        g.spans.iter().filter(|s| !is_taken(s)).cloned().collect()
                    }
                    _ => {
                        kept.push(fixity);
                        continue;
                    }
                }
            };
            if !rest.is_empty() {
                let before = std::mem::take(&mut fixity.node_set);
                fixity.node_set = self.add_boundary_group("restraint", rest);
                for stage in &mut model.stages {
                    if stage.released.contains(&before) {
                        stage.released.push(fixity.node_set.clone());
                    }
                }
                kept.push(fixity);
            }
        }
        if (ux || uy) && !picked.is_empty() {
            let name = self.add_boundary_group("restraint", picked.to_vec());
            kept.push(Fixity::new(name, ux, uy));
        }
        model.fixities = kept;
        self.prune_boundary_groups(model);
        Ok(())
    }
}

/// Names of all node and edge sets a model refers to.
fn referenced_sets(model: &Model) -> HashSet<&str> {
    fn of_water<'a>(water: &'a WaterCondition, out: &mut HashSet<&'a str>) {
        if let WaterCondition::Seepage { head_bcs, flux_bcs, seepage_faces } = water {
            out.extend(head_bcs.iter().map(|h| h.node_set.as_str()));
            out.extend(flux_bcs.iter().map(|f| f.edge_set.as_str()));
            out.extend(seepage_faces.iter().map(String::as_str));
        }
    }
    let mut out = HashSet::new();
    out.extend(model.fixities.iter().map(|f| f.node_set.as_str()));
    out.extend(model.displacements.iter().map(|d| d.node_set.as_str()));
    of_water(&model.initial.water, &mut out);
    for stage in &model.stages {
        out.extend(stage.displacements.iter().map(|d| d.node_set.as_str()));
        out.extend(stage.loads.iter().filter_map(|l| match l {
            StageLoad::Edge(e) => Some(e.edge_set.as_str()),
            StageLoad::Point(_) => None,
        }));
        out.extend(stage.drains.iter().map(|d| d.node_set.as_str()));
        out.extend(stage.sealed.iter().map(String::as_str));
        out.extend(stage.fixities.iter().map(|f| f.node_set.as_str()));
        out.extend(stage.springs.iter().map(|s| s.place.set()));
        out.extend(stage.dynamics.iter().flat_map(|d| d.open_edges()).map(String::as_str));
        of_water(&stage.water, &mut out);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{transfer_model, CadHandle, CadLineKind, CadObject};
    use tensolyth_core::ElemType;
    use tensolyth_model::EdgeLoad;

    /// 20 x 10 m block with a wall that cuts the top at x = 8 m.
    fn block() -> (Drawing, Model) {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        d.add_line("cut", vec![[8.0, 10.0], [8.0, 5.0]], CadLineKind::Split);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mesh = d.remesh(ElemType::T6, Some(&base.mesh)).unwrap();
        (d, transfer_model(&base, mesh))
    }

    fn remesh(d: &Drawing, m: &Model) -> Model {
        transfer_model(m, d.remesh(ElemType::T6, Some(&m.mesh)).unwrap())
    }

    fn segment(d: &Drawing, near: [f64; 2]) -> BoundarySegment {
        let mid = |s: &BoundarySegment| {
            let [a, b] = s.ends;
            (0.5 * (a[0] + b[0]) - near[0]).hypot(0.5 * (a[1] + b[1]) - near[1])
        };
        let all = d.boundary_segments().unwrap();
        all.into_iter().min_by(|a, b| mid(a).total_cmp(&mid(b))).unwrap()
    }

    fn set_range(m: &Model, set: &str, axis: usize) -> (f64, f64) {
        let values = m.mesh.edge_sets[set].iter().flatten().map(|&n| m.mesh.coords[n][axis]);
        values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (lo.min(v), hi.max(v)))
    }

    /// Whether the node at a position is held in x and y.
    fn held(m: &Model, at: [f64; 2]) -> (bool, bool) {
        let near = |c: &[f64; 2]| (c[0] - at[0]).hypot(c[1] - at[1]) < 1e-6;
        let node = m.mesh.coords.iter().position(near).unwrap();
        let on = m.fixities.iter().filter(|f| m.mesh.node_sets[&f.node_set].contains(&node));
        on.fold((false, false), |(x, y), f| (x || f.ux, y || f.uy))
    }

    #[test]
    fn picked_piece_follows_the_geometry() {
        let (mut d, mut m) = block();
        let right = segment(&d, [14.0, 10.0]);
        assert_eq!(right.ends.map(|p| p[1]), [10.0, 10.0]);
        let name = d.add_boundary_group("load", vec![right.span]);
        m.stages[0].loads = vec![StageLoad::Edge(EdgeLoad {
            edge_set: name.clone(),
            qn: 50.0,
            qt: 0.0,
            ..EdgeLoad::default()
        })];
        let m = remesh(&d, &m);
        assert_eq!(set_range(&m, &name, 0), (8.0, 20.0));
        assert_eq!(m.stages[0].loads.len(), 1);

        // Raising the surface and cutting the loaded part keep all of it loaded.
        d.regions[0].vertices[2][1] = 12.0;
        d.regions[0].vertices[3][1] = 12.0;
        d.lines[0].vertices[0][1] = 12.0;
        d.add_line("cut_2", vec![[15.0, 12.0], [15.0, 3.0]], CadLineKind::Split);
        let m = remesh(&d, &m);
        assert_eq!(set_range(&m, &name, 0), (8.0, 20.0));
        assert_eq!(set_range(&m, &name, 1), (12.0, 12.0));
    }

    #[test]
    fn pieces_of_a_bent_line_stay_between_its_vertices() {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 40.0, 40.0);
        let bent = vec![[5.0, 5.0], [15.0, 5.0], [15.0, 15.0]];
        d.add_line("bent", bent, CadLineKind::Split);
        let level = segment(&d, [10.0, 5.0]).span;
        let corner = segment(&d, [15.0, 10.0]);
        let corner = corner.end_span(usize::from(corner.ends[1][1] == 5.0));
        d.add_boundary_group("load", vec![level]);
        d.add_boundary_group("fixed", vec![corner]);
        let end = CadHandle { object: CadObject::Line(0), point: 2 };
        let d = d.move_handle(end, [15.0, 35.0]).unwrap().drawing;
        let mesh = d.to_mesh(ElemType::T3).unwrap();
        let on = |set: &str| mesh.node_sets[set].iter().map(|&n| mesh.coords[n]);
        assert!(on("load_1").all(|p| (p[1] - 5.0).abs() < 1e-9));
        assert_eq!(on("load_1").count(), mesh.edge_sets["load_1"].len() + 1);
        assert!(on("load_1").any(|p| p == [5.0, 5.0]) && on("load_1").any(|p| p == [15.0, 5.0]));
        assert_eq!(on("fixed_2").collect::<Vec<_>>(), [[15.0, 5.0]]);

        // Taking the end away leaves the level piece as it is.
        let mut d = d;
        d.lines[0].vertices.push([20.0, 35.0]);
        d.boundary_groups[0].spans[0] = segment(&d, [10.0, 5.0]).span;
        assert!(d.remove_line_vertex(0, 3));
        let span = &d.boundary_groups[0].spans[0];
        assert!(span.from.abs() < 1e-12 && (span.to - 0.25).abs() < 1e-12);
    }

    #[test]
    fn restraint_replaces_only_what_was_picked() {
        let (mut d, _) = block();
        d.add_line("bench", vec![[0.0, 6.0], [8.0, 6.0]], CadLineKind::Split);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mut m = remesh(&d, &base);
        assert_eq!(held(&m, [0.0, 8.0]), (true, false));

        // Free the left side above the bench, then fix the same piece fully.
        let upper = segment(&d, [0.0, 8.0]).span;
        d.restrain(&mut m, std::slice::from_ref(&upper), false, false).unwrap();
        let mut m = remesh(&d, &m);
        assert_eq!(held(&m, [0.0, 10.0]), (false, false));
        assert_eq!(held(&m, [0.0, 3.0]), (true, false));
        assert_eq!(held(&m, [20.0, 5.0]), (true, false));
        assert_eq!(held(&m, [10.0, 0.0]), (true, true));
        d.restrain(&mut m, &[upper], true, true).unwrap();
        let m = remesh(&d, &m);
        assert_eq!(held(&m, [0.0, 10.0]), (true, true));
        assert_eq!(held(&m, [0.0, 3.0]), (true, false));
        assert_eq!(d.boundary_groups.len(), 2, "unused groups are dropped");
    }

    #[test]
    fn single_corner_can_be_fixed_and_freed() {
        let (mut d, mut m) = block();
        let top = segment(&d, [14.0, 10.0]);
        let end = if top.ends[0][0] == 8.0 { 0 } else { 1 };
        let corner = top.end_span(end);
        assert_eq!(d.point_of(&corner), Some([8.0, 10.0]));
        d.restrain(&mut m, std::slice::from_ref(&corner), false, true).unwrap();
        let mut m = remesh(&d, &m);
        assert_eq!(held(&m, [8.0, 10.0]), (false, true));
        assert_eq!(held(&m, [9.0, 10.0]), (false, false));
        d.restrain(&mut m, &[corner], false, false).unwrap();
        let m = remesh(&d, &m);
        assert_eq!(held(&m, [8.0, 10.0]), (false, false));
        assert!(d.boundary_groups.is_empty());
    }

    #[test]
    fn freeing_everything_stays_free_after_meshing() {
        let (mut d, mut m) = block();
        let all: Vec<EdgeSpan> =
            d.boundary_segments().unwrap().into_iter().map(|s| s.span).collect();
        d.restrain(&mut m, &all, false, false).unwrap();
        assert!(remesh(&d, &m).fixities.is_empty());
    }

    #[test]
    fn void_outline_is_pickable_piece_by_piece() {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        d.add_circular_tunnel("void", 10.0, 5.0, 2.0, 12);
        let on_void = |s: &&BoundarySegment| s.span.edge == "void";
        let all = d.boundary_segments().unwrap();
        assert_eq!(all.iter().filter(on_void).count(), 12);
        for s in all.iter().filter(on_void) {
            let name = d.add_boundary_group("load", vec![s.span.clone()]);
            let mesh = d.to_mesh(ElemType::T3).unwrap();
            let picked = &mesh.edge_sets[&name];
            let sum: f64 =
                picked.iter().map(|e| length(&(mesh.coords[e[0]], mesh.coords[e[1]]))).sum();
            assert!((sum - length(&(s.ends[0], s.ends[1]))).abs() < 1e-9);
        }
    }
}
