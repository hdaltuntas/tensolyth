//! Selecting, dragging, and deleting objects of a `Drawing`.
//!
//! Dragging a region vertex takes along everything attached to the boundary: other vertices at the
//! same place, and vertices, bolt heads, and point loads lying on an edge that moves. Dragging a
//! line takes other lines and bolt heads along but leaves the ground as it is.

use crate::geom::{dist, extent, is_simple_polygon, off, Segment};
use crate::{CadBolt, Drawing};
use tensolyth_core::{Result, TensoLythError};

/// Index into the list of its kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CadObject {
    Region(usize),
    Line(usize),
    Bolt(usize),
    Zone(usize),
}

/// Point of an object that can be dragged: a vertex, the head (0) or anchor (1) of a bolt, or the
/// center (0) or rim (1) of a refinement zone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CadHandle {
    pub object: CadObject,
    pub point: usize,
}

/// Old and new position of a point.
type Shift = ([f64; 2], [f64; 2]);

/// Drawing after dragging a handle.
#[derive(Debug, Clone)]
pub struct HandleMove {
    pub drawing: Drawing,
    /// Point loads that moved along.
    pub load_points: Vec<Shift>,
}

/// Who takes whom along: an edge moves points of its own rank or a lower one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Rank {
    /// Bolt heads and point loads.
    Attached,
    Line,
    Region,
}

/// New place of `q` on an edge that moved from `old` to `new`. It keeps its coordinate along the
/// edge, and stays where it is if the edge no longer reaches it.
fn follow(old: Segment, new: Segment, q: [f64; 2]) -> Option<[f64; 2]> {
    let k = usize::from((old[1][1] - old[0][1]).abs() > (old[1][0] - old[0][0]).abs());
    let [a, b] = new;
    let t = (q[k] - a[k]) / (b[k] - a[k]);
    if !(0.0..=1.0).contains(&t) {
        return None;
    }
    let mut p = q;
    p[1 - k] = a[1 - k] + t * (b[1 - k] - a[1 - k]);
    Some(p)
}

fn region_edges(vertices: &[[f64; 2]]) -> impl Iterator<Item = Segment> + '_ {
    let next = vertices.iter().cycle().skip(1);
    vertices.iter().zip(next).map(|(&a, &b)| [a, b])
}

impl Drawing {
    /// Points closer than this are one, as for meshing.
    fn tolerance(&self) -> f64 {
        let regions = self.regions.iter().flat_map(|r| &r.vertices);
        let lines = self.lines.iter().flat_map(|l| &l.vertices);
        1e-6 * extent(regions.chain(lines))
    }

    pub fn has_object(&self, object: CadObject) -> bool {
        match object {
            CadObject::Region(i) => i < self.regions.len(),
            CadObject::Line(i) => i < self.lines.len(),
            CadObject::Bolt(i) => i < self.bolts.len(),
            CadObject::Zone(i) => i < self.refinement_zones.len(),
        }
    }

    pub fn object_name(&self, object: CadObject) -> &str {
        match object {
            CadObject::Region(i) => &self.regions[i].name,
            CadObject::Line(i) => &self.lines[i].name,
            CadObject::Bolt(i) => &self.bolts[i].name,
            CadObject::Zone(i) => &self.refinement_zones[i].name,
        }
    }

    /// Points to drag an object by, without the rim of a zone.
    pub fn handle_points(&self, object: CadObject) -> Vec<[f64; 2]> {
        match object {
            CadObject::Region(i) => self.regions[i].vertices.clone(),
            CadObject::Line(i) => self.lines[i].vertices.clone(),
            CadObject::Bolt(i) => vec![self.bolts[i].head, self.bolts[i].anchor],
            CadObject::Zone(i) => vec![self.refinement_zones[i].center],
        }
    }

    fn visible_objects(&self) -> Vec<CadObject> {
        let regions = self.regions.iter().enumerate().filter(|(_, r)| r.visible);
        let lines = self.lines.iter().enumerate().filter(|(_, l)| l.visible);
        let bolts = self.bolts.iter().enumerate().filter(|(_, b)| b.visible);
        let zones = 0..self.refinement_zones.len();
        let mut out: Vec<CadObject> = regions.map(|(i, _)| CadObject::Region(i)).collect();
        out.extend(lines.map(|(i, _)| CadObject::Line(i)));
        out.extend(bolts.map(|(i, _)| CadObject::Bolt(i)));
        out.extend(zones.map(CadObject::Zone));
        out
    }

    /// Handle to drag at `p`. Where several objects have one, the `selected` object goes first,
    /// then regions, lines, and bolts.
    pub fn handle_at(
        &self,
        p: [f64; 2],
        tolerance: f64,
        selected: Option<CadObject>,
    ) -> Option<CadHandle> {
        let mut objects = self.visible_objects();
        objects.sort_by_key(|&o| Some(o) != selected);
        let mut best: Option<(f64, CadHandle)> = None;
        for &object in &objects {
            for (point, at) in self.handle_points(object).into_iter().enumerate() {
                let d = dist(at, p);
                if d <= tolerance && best.is_none_or(|(b, _)| d < b) {
                    best = Some((d, CadHandle { object, point }));
                }
            }
        }
        let on_rim = |object: &CadObject| match *object {
            CadObject::Zone(i) => self.off_rim(i, p) <= tolerance,
            _ => false,
        };
        let rim = || objects.iter().copied().find(on_rim);
        best.map(|(_, h)| h).or_else(|| rim().map(|object| CadHandle { object, point: 1 }))
    }

    fn off_rim(&self, zone: usize, p: [f64; 2]) -> f64 {
        let z = &self.refinement_zones[zone];
        (dist(z.center, p) - z.radius).abs()
    }

    /// Visible objects with an outline or handle at `p`, those lying on others first.
    pub fn objects_at(&self, p: [f64; 2], tolerance: f64) -> Vec<CadObject> {
        let near = |s: Segment| off(s, p) <= tolerance;
        let hit = |o: &CadObject| match *o {
            CadObject::Region(i) => region_edges(&self.regions[i].vertices).any(near),
            CadObject::Line(i) => self.lines[i].vertices.windows(2).any(|w| near([w[0], w[1]])),
            CadObject::Bolt(i) => near([self.bolts[i].head, self.bolts[i].anchor]),
            CadObject::Zone(i) => {
                self.off_rim(i, p) <= tolerance
                    || dist(self.refinement_zones[i].center, p) <= tolerance
            }
        };
        let mut out: Vec<CadObject> = self.visible_objects().into_iter().filter(hit).collect();
        out.sort_by_key(|o| match o {
            CadObject::Bolt(_) => 0,
            CadObject::Line(_) => 1,
            CadObject::Region(_) => 2,
            CadObject::Zone(_) => 3,
        });
        out
    }

    /// The drawing with a handle dragged to `to`. Refused if a polygon would cross itself or an
    /// object would lose its length.
    pub fn move_handle(&self, handle: CadHandle, to: [f64; 2]) -> Result<HandleMove> {
        let mut drawing = self.clone();
        let mut load_points = Vec::new();
        let rank = match handle.object {
            CadObject::Zone(i) => {
                let zone = &mut drawing.refinement_zones[i];
                if handle.point == 0 {
                    zone.center = to;
                } else {
                    zone.radius = dist(zone.center, to).max(0.1);
                }
                return Ok(HandleMove { drawing, load_points });
            }
            CadObject::Bolt(i) => {
                let bolt = &mut drawing.bolts[i];
                if handle.point == 0 {
                    bolt.head = to;
                } else {
                    bolt.anchor = to;
                }
                self.check_edit(&drawing)?;
                return Ok(HandleMove { drawing, load_points });
            }
            CadObject::Line(_) => Rank::Line,
            CadObject::Region(_) => Rank::Region,
        };

        let from = self.handle_points(handle.object)[handle.point];
        let moved = self.moved_points(from, to, rank);
        let tol = self.tolerance();
        let shift = |p: &mut [f64; 2]| {
            if let Some((_, new)) = moved.iter().find(|(old, _)| dist(*old, *p) <= tol) {
                *p = *new;
            }
        };
        if rank == Rank::Region {
            drawing.regions.iter_mut().flat_map(|r| &mut r.vertices).for_each(shift);
            for p in &mut drawing.load_points {
                let old = *p;
                shift(p);
                if *p != old {
                    load_points.push((old, *p));
                }
            }
        }
        drawing.lines.iter_mut().flat_map(|l| &mut l.vertices).for_each(shift);
        drawing.bolts.iter_mut().for_each(|b| shift(&mut b.head));
        self.check_edit(&drawing)?;
        Ok(HandleMove { drawing, load_points })
    }

    /// Every point that moves when the one at `from` does.
    fn moved_points(&self, from: [f64; 2], to: [f64; 2], rank: Rank) -> Vec<Shift> {
        let tol = self.tolerance();
        // Lines come first: a bolt head on a wall along an excavation belongs to the wall.
        let mut points: Vec<(Rank, [f64; 2])> = Vec::new();
        let mut edges: Vec<(Rank, Segment)> = Vec::new();
        for l in &self.lines {
            points.extend(l.vertices.iter().map(|&v| (Rank::Line, v)));
            edges.extend(l.vertices.windows(2).map(|w| (Rank::Line, [w[0], w[1]])));
        }
        points.extend(self.bolts.iter().map(|b| (Rank::Attached, b.head)));
        if rank == Rank::Region {
            for r in &self.regions {
                points.extend(r.vertices.iter().map(|&v| (Rank::Region, v)));
                edges.extend(region_edges(&r.vertices).map(|e| (Rank::Region, e)));
            }
            points.extend(self.load_points.iter().map(|&p| (Rank::Attached, p)));
        }

        let mut moved = vec![(from, to)];
        let place = |moved: &[Shift], p: [f64; 2]| {
            moved.iter().find(|(old, _)| dist(*old, p) <= tol).map(|m| m.1)
        };
        // Points on a moved edge move too, and with them the edges that end there.
        let mut done = 0;
        while done < moved.len() {
            let latest = moved[done].0;
            done += 1;
            for &(edge_rank, [a, b]) in &edges {
                if dist(a, latest) > tol && dist(b, latest) > tol {
                    continue;
                }
                let new = [a, b].map(|p| place(&moved, p).unwrap_or(p));
                for &(point_rank, q) in &points {
                    let inside = point_rank <= edge_rank
                        && off([a, b], q) <= tol
                        && dist(a, q) > tol
                        && dist(b, q) > tol;
                    if !inside || place(&moved, q).is_some() {
                        continue;
                    }
                    if let Some(p) = follow([a, b], new, q).filter(|&p| dist(p, q) > tol) {
                        moved.push((q, p));
                    }
                }
            }
        }
        moved
    }

    /// Whether everything that was sound in `self` still is in `edited`.
    fn check_edit(&self, edited: &Self) -> Result<()> {
        let tol = self.tolerance();
        for (old, new) in self.regions.iter().zip(&edited.regions) {
            if old.vertices != new.vertices
                && !is_simple_polygon(&new.vertices)
                && is_simple_polygon(&old.vertices)
            {
                return Err(TensoLythError::Cad(format!(
                    "the edges of '{}' must not cross or touch each other",
                    new.name
                )));
            }
        }
        let collapsed = |v: &[[f64; 2]]| {
            let n = v.len();
            for i in 0..n {
                for j in (i + 1)..n {
                    if i == 0 && j + 1 == n && n >= 4 {
                        continue; // Closing vertex of a closed polyline loop.
                    }
                    if dist(v[i], v[j]) <= tol {
                        return true;
                    }
                }
            }
            false
        };
        for (old, new) in self.lines.iter().zip(&edited.lines) {
            if collapsed(&new.vertices) && !collapsed(&old.vertices) {
                return Err(TensoLythError::Cad(format!(
                    "'{}' must not have two vertices at one place",
                    new.name
                )));
            }
        }
        let sound = |b: &CadBolt| {
            if b.length() <= tol {
                return Err(TensoLythError::Cad(format!("bolt '{}' has no length", b.name)));
            }
            b.validate()
        };
        for (old, new) in self.bolts.iter().zip(&edited.bolts) {
            if sound(old).is_ok() {
                sound(new)?;
            }
        }
        Ok(())
    }

    pub fn remove_object(&mut self, object: CadObject) {
        match object {
            CadObject::Region(i) => {
                let removed = self.regions.remove(i);
                self.material_assignments.remove(&removed.name);
                self.disturbance_regions.retain(|n| n != &removed.name);
            }
            CadObject::Line(i) => drop(self.lines.remove(i)),
            CadObject::Bolt(i) => drop(self.bolts.remove(i)),
            CadObject::Zone(i) => drop(self.refinement_zones.remove(i)),
        }
    }

    /// Take a vertex out of a line. Returns `false` if too little would be left of it.
    pub fn remove_line_vertex(&mut self, line: usize, vertex: usize) -> bool {
        let v = &mut self.lines[line].vertices;
        let closed = v.len() > 3 && v.first() == v.last();
        if vertex >= v.len() || v.len() <= if closed { 4 } else { 2 } {
            return false;
        }
        if closed && (vertex == 0 || vertex + 1 == v.len()) {
            v.pop();
            v[0] = v[v.len() - 1];
        } else {
            v.remove(vertex);
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BoltKind, CadLineKind};
    use tensolyth_core::ElemType;

    /// 20 x 10 m block with a pit cut into its surface, a wall on the pit's right side that a joint
    /// runs into, an anchor on the wall, and a point load on the surface.
    fn site() -> Drawing {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        d.add_rectangle("pit", 2, 2.0, 6.0, 6.0, 4.0);
        d.add_line("wall", vec![[8.0, 10.0], [8.0, 3.0]], CadLineKind::Pile);
        d.add_line("joint", vec![[8.0, 5.0], [15.0, 5.0]], CadLineKind::Joint);
        d.add_bolts("tie", BoltKind::Tieback, 3.0, &[([8.0, 8.0], [15.0, 7.0])]).unwrap();
        d.load_points.push([14.0, 10.0]);
        d
    }

    fn drag(d: &Drawing, object: CadObject, from: [f64; 2], to: [f64; 2]) -> Result<HandleMove> {
        let handle = d.handle_at(from, 1e-9, Some(object)).unwrap();
        assert_eq!(handle.object, object);
        d.move_handle(handle, to)
    }

    fn same(a: [f64; 2], b: [f64; 2]) -> bool {
        dist(a, b) < 1e-12
    }

    #[test]
    fn raising_the_surface_takes_everything_on_it_along() {
        let d = site();
        let m = drag(&d, CadObject::Region(0), [20.0, 10.0], [20.0, 14.0]).unwrap();
        let on_slope = |x: f64| [x, 10.0 + 4.0 * x / 20.0];
        let e = &m.drawing;
        assert_eq!(e.regions[0].vertices[2], [20.0, 14.0]);
        assert!(same(e.regions[1].vertices[2], on_slope(8.0)));
        assert!(same(e.regions[1].vertices[3], on_slope(2.0)));
        assert_eq!(e.regions[1].vertices[0], [2.0, 6.0], "the pit floor stays");
        assert!(same(e.lines[0].vertices[0], on_slope(8.0)));
        assert_eq!(e.lines[0].vertices[1], [8.0, 3.0]);
        assert_eq!(m.load_points, [([14.0, 10.0], e.load_points[0])]);
        assert!(same(e.load_points[0], on_slope(14.0)));
        assert_eq!((&e.bolts, &e.lines[1]), (&d.bolts, &d.lines[1]));
        let regions = |d: &Drawing| d.region_faces(None).unwrap().len();
        assert_eq!(regions(e), regions(&d));
        assert!(e.to_mesh(ElemType::T6).is_ok());
    }

    #[test]
    fn widening_the_model_leaves_what_stands_on_it() {
        let d = site();
        let m = drag(&d, CadObject::Region(0), [20.0, 10.0], [30.0, 10.0]).unwrap();
        let mut rest = m.drawing;
        rest.regions[0].vertices[2] = [20.0, 10.0];
        assert_eq!(rest, d);
    }

    #[test]
    fn a_wall_moves_its_supports_but_not_the_ground() {
        let d = site();
        let m = drag(&d, CadObject::Line(0), [8.0, 10.0], [9.0, 10.0]).unwrap();
        let e = &m.drawing;
        assert_eq!(e.regions, d.regions);
        assert_eq!(e.lines[0].vertices[0], [9.0, 10.0]);
        let on_wall = |y: f64| [8.0 + (y - 3.0) / 7.0, y];
        assert!(same(e.bolts[0].head, on_wall(8.0)));
        assert!(same(e.lines[1].vertices[0], on_wall(5.0)));
        assert_eq!(e.bolts[0].anchor, d.bolts[0].anchor);

        // Without a selection the region goes first and takes the wall along, and the anchor stays
        // on the wall instead of the edge of the pit.
        let handle = d.handle_at([8.0, 10.0], 0.1, None).unwrap();
        assert_eq!(handle.object, CadObject::Region(1));
        let e = d.move_handle(handle, [9.0, 10.0]).unwrap().drawing;
        assert_eq!(e.lines[0].vertices[0], [9.0, 10.0]);
        assert!(same(e.bolts[0].head, on_wall(8.0)));
    }

    #[test]
    fn broken_shapes_are_refused() {
        let d = site();
        let soil = CadObject::Region(0);
        assert!(drag(&d, soil, [20.0, 10.0], [-5.0, 5.0]).is_err(), "crosses itself");
        assert!(drag(&d, soil, [20.0, 10.0], [20.0, 0.0]).is_err(), "onto its neighbour");
        let wall = CadObject::Line(0);
        assert!(drag(&d, wall, [8.0, 3.0], [8.0, 10.0]).is_err());
        let tie = CadObject::Bolt(0);
        assert!(drag(&d, tie, [15.0, 7.0], [10.0, 8.0]).is_err(), "shorter than its grout");
        assert!(drag(&d, tie, [15.0, 7.0], [16.0, 6.0]).is_ok());
    }

    #[test]
    fn zones_are_moved_and_resized() {
        let mut d = site();
        d.add_refinement_zone("fine", [10.0, 3.0], 2.0, 0.3);
        let zone = CadObject::Zone(0);
        let rim = d.handle_at([12.05, 3.0], 0.1, None).unwrap();
        assert_eq!(rim, CadHandle { object: zone, point: 1 });
        let e = d.move_handle(rim, [13.0, 3.0]).unwrap().drawing;
        assert_eq!(e.refinement_zones[0].radius, 3.0);
        let e = drag(&e, zone, [10.0, 3.0], [11.0, 4.0]).unwrap().drawing;
        let z = &e.refinement_zones[0];
        assert_eq!((z.center, z.radius), ([11.0, 4.0], 3.0));
        d.remove_object(zone);
        assert!(d.refinement_zones.is_empty() && !d.has_object(zone));
    }

    #[test]
    fn stacked_objects_are_all_found_and_line_vertices_removed() {
        let mut d = site();
        let at = d.objects_at([8.0, 8.0], 0.1);
        assert_eq!(at, [CadObject::Bolt(0), CadObject::Line(0), CadObject::Region(1)]);
        d.lines[0].visible = false;
        assert_eq!(d.objects_at([8.0, 4.0], 0.1), []);

        assert!(!d.remove_line_vertex(0, 1), "a line needs two");
        let ring = vec![[1.0, 1.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0], [1.0, 1.0]];
        d.add_line("ring", ring, CadLineKind::Liner);
        assert!(d.remove_line_vertex(2, 0));
        assert_eq!(d.lines[2].vertices, [[1.0, 3.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0]]);
        assert!(!d.remove_line_vertex(2, 1), "a ring needs three");
    }
}
