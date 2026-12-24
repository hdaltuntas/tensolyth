//! Region numbering of the planar faces enclosed by a `Drawing`.
//!
//! A polygon cut by lines or other polygons covers several faces. One of them has the polygon's own
//! ID; the others have derived IDs. Faces are matched to the regions of the previous mesh by area
//! overlap, so a face keeps its ID (and with it its material and stage assignments) across edits.

use crate::Drawing;
use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{ElemType, Result};
use tensolyth_mesh::{point_in_polygon, polygon_signed_area, Domain, PlanarFace};
use tensolyth_model::Mesh;

/// First ID used for faces that do not keep their polygon's ID. Polygon IDs count up from 1, so a
/// polygon drawn later is not mistaken for an existing derived region.
pub const DERIVED_REGION_BASE: i32 = 1001;

/// A minimal closed face of the drawing and the mesh region it becomes.
#[derive(Debug, Clone, PartialEq)]
pub struct RegionFace {
    pub region: i32,
    /// Index into `Drawing::regions` of the polygon the face belongs to.
    pub source: usize,
    /// Region of the previous mesh whose assignments the face keeps or inherits.
    pub previous: Option<i32>,
    pub face: PlanarFace,
}

impl Drawing {
    /// ID for the next polygon added to the drawing.
    pub fn next_region_id(&self) -> i32 {
        self.regions.iter().map(|r| r.id).max().unwrap_or(0) + 1
    }

    /// Solid faces of the drawing with their region IDs. Pass the mesh generated before the latest
    /// edits as `previous` to keep existing IDs stable.
    pub fn region_faces(&self, previous: Option<&Mesh>) -> Result<Vec<RegionFace>> {
        self.number_faces(&self.domain(), previous)
    }

    pub(crate) fn number_faces(
        &self,
        domain: &Domain,
        previous: Option<&Mesh>,
    ) -> Result<Vec<RegionFace>> {
        let mut faces: Vec<RegionFace> = domain
            .arrangement()?
            .faces
            .into_iter()
            .filter_map(|face| {
                let source = domain.covering_polygon(face.seed)?;
                (!self.regions[source].hole).then_some(RegionFace {
                    region: 0,
                    source,
                    previous: None,
                    face,
                })
            })
            .collect();
        let overlap = previous.map_or_else(
            || vec![BTreeMap::new(); faces.len()],
            |mesh| old_region_overlap(&faces, mesh),
        );

        let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); self.regions.len()];
        for (i, f) in faces.iter().enumerate() {
            faces_of[f.source].push(i);
        }
        let polygon_ids: BTreeSet<i32> = self.regions.iter().map(|r| r.id).collect();
        let mut ids: Vec<Option<i32>> = vec![None; faces.len()];
        let mut has_own_id = vec![false; self.regions.len()];

        // An uncut polygon always has its own ID, wherever it was moved.
        for (source, own) in faces_of.iter().enumerate() {
            if let [only] = own[..] {
                ids[only] = Some(self.regions[source].id);
                has_own_id[source] = true;
            }
        }

        // Faces of cut polygons reclaim old IDs, largest overlap first: the ID of their polygon or
        // a derived one.
        let mut claims: Vec<(f64, usize, i32)> = Vec::new();
        for (i, by_region) in overlap.iter().enumerate() {
            let own_id = self.regions[faces[i].source].id;
            for (&region, &area) in by_region {
                let derived = region >= DERIVED_REGION_BASE && !polygon_ids.contains(&region);
                if region == own_id || derived {
                    claims.push((area, i, region));
                }
            }
        }
        claims.sort_by(|a, b| b.0.total_cmp(&a.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        let mut claimed = BTreeSet::new();
        for (_, i, region) in claims {
            if ids[i].is_some() {
                continue;
            }
            let source = faces[i].source;
            let free = if region == self.regions[source].id {
                !std::mem::replace(&mut has_own_id[source], true)
            } else {
                claimed.insert(region)
            };
            if free {
                ids[i] = Some(region);
            }
        }

        // A cut polygon whose own ID was not reclaimed gives it to its largest face, preferably a
        // new one.
        for (source, own) in faces_of.iter().enumerate() {
            if has_own_id[source] {
                continue;
            }
            let main = own.iter().copied().max_by(|&a, &b| {
                (ids[a].is_none().cmp(&ids[b].is_none()))
                    .then(faces[a].face.area.total_cmp(&faces[b].face.area))
                    .then(b.cmp(&a))
            });
            if let Some(i) = main {
                ids[i] = Some(self.regions[source].id);
            }
        }

        let used = previous.map(Mesh::regions).unwrap_or_default();
        let mut next = polygon_ids
            .into_iter()
            .chain(used.iter().copied())
            .max()
            .map_or(DERIVED_REGION_BASE, |m| (m + 1).max(DERIVED_REGION_BASE));
        for ((f, id), by_region) in faces.iter_mut().zip(ids).zip(&overlap) {
            f.region = id.unwrap_or_else(|| {
                next += 1;
                next - 1
            });
            f.previous = if used.contains(&f.region) {
                Some(f.region)
            } else {
                by_region
                    .iter()
                    .max_by(|a, b| a.1.total_cmp(b.1))
                    .map(|(&region, _)| region)
            };
        }
        Ok(faces)
    }
}

/// Area of each old region covered by each face, sampled at the old element centroids.
fn old_region_overlap(faces: &[RegionFace], old: &Mesh) -> Vec<BTreeMap<i32, f64>> {
    let mut overlap = vec![BTreeMap::new(); faces.len()];
    for (region, corners) in element_corners(old) {
        let c = centroid(&corners);
        if let Some(i) = faces.iter().position(|f| f.face.contains(c)) {
            *overlap[i].entry(region).or_insert(0.0) += polygon_signed_area(&corners).abs();
        }
    }
    // A face smaller than the old elements may contain no centroid at all.
    let locator = RegionLocator::new(old);
    for (f, by_region) in faces.iter().zip(&mut overlap) {
        if by_region.is_empty() {
            if let Some(region) = locator.region_at(f.face.seed) {
                by_region.insert(region, f.face.area);
            }
        }
    }
    overlap
}

/// For each region of `new`, the region of `old` that covers most of its area.
pub(crate) fn covering_old_regions(old: &Mesh, new: &Mesh) -> BTreeMap<i32, i32> {
    let locator = RegionLocator::new(old);
    let mut overlap: BTreeMap<i32, BTreeMap<i32, f64>> = BTreeMap::new();
    for (region, corners) in element_corners(new) {
        if let Some(old_region) = locator.region_at(centroid(&corners)) {
            *overlap
                .entry(region)
                .or_default()
                .entry(old_region)
                .or_insert(0.0) += polygon_signed_area(&corners).abs();
        }
    }
    overlap
        .into_iter()
        .filter_map(|(region, areas)| {
            let (old_region, _) = areas.into_iter().max_by(|a, b| a.1.total_cmp(&b.1))?;
            Some((region, old_region))
        })
        .collect()
}

/// Region and corner coordinates of every continuum element.
fn element_corners(mesh: &Mesh) -> impl Iterator<Item = (i32, Vec<[f64; 2]>)> + '_ {
    mesh.continuum_blocks().flat_map(move |(_, b)| {
        let corners = match b.etype {
            ElemType::Q4 | ElemType::Q8 => 4,
            _ => 3,
        };
        (0..b.ne()).filter_map(move |e| {
            let pts = b.elem(e)[..corners]
                .iter()
                .map(|&n| mesh.coords[n])
                .collect();
            Some((b.region?, pts))
        })
    })
}

/// Regions whose elements lie in a polygon that no element crosses.
pub(crate) fn regions_inside(mesh: &Mesh, polygon: &[[f64; 2]]) -> BTreeSet<i32> {
    element_corners(mesh)
        .filter(|(_, corners)| point_in_polygon(centroid(corners), polygon))
        .map(|(region, _)| region)
        .collect()
}

fn centroid(pts: &[[f64; 2]]) -> [f64; 2] {
    let n = pts.len() as f64;
    [
        pts.iter().map(|p| p[0]).sum::<f64>() / n,
        pts.iter().map(|p| p[1]).sum::<f64>() / n,
    ]
}

/// Uniform-grid point location over the continuum elements of a mesh.
struct RegionLocator {
    elements: Vec<(i32, Vec<[f64; 2]>)>,
    origin: [f64; 2],
    cell: [f64; 2],
    per_side: usize,
    cells: Vec<Vec<usize>>,
}

impl RegionLocator {
    fn new(mesh: &Mesh) -> Self {
        let elements: Vec<_> = element_corners(mesh).collect();
        let (lo, hi) = bounds(elements.iter().flat_map(|(_, pts)| pts));
        let per_side = ((elements.len() as f64).sqrt().ceil() as usize).max(1);
        let mut locator = Self {
            origin: lo,
            cell: [0, 1].map(|k| ((hi[k] - lo[k]) / per_side as f64).max(f64::MIN_POSITIVE)),
            per_side,
            cells: vec![Vec::new(); per_side * per_side],
            elements,
        };
        for (e, (_, pts)) in locator.elements.iter().enumerate() {
            let (lo, hi) = bounds(pts);
            let (from, to) = (locator.cell_of(lo), locator.cell_of(hi));
            for row in from[1]..=to[1] {
                for col in from[0]..=to[0] {
                    locator.cells[row * per_side + col].push(e);
                }
            }
        }
        locator
    }

    /// Grid cell of `p`, clamped to the grid.
    fn cell_of(&self, p: [f64; 2]) -> [usize; 2] {
        [0, 1].map(|k| {
            let i = (p[k] - self.origin[k]) / self.cell[k];
            (i.max(0.0) as usize).min(self.per_side - 1)
        })
    }

    fn region_at(&self, p: [f64; 2]) -> Option<i32> {
        let [col, row] = self.cell_of(p);
        self.cells[row * self.per_side + col]
            .iter()
            .map(|&e| &self.elements[e])
            .find(|(_, pts)| point_in_polygon(p, pts))
            .map(|&(region, _)| region)
    }
}

fn bounds<'a>(pts: impl IntoIterator<Item = &'a [f64; 2]>) -> ([f64; 2], [f64; 2]) {
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for p in pts {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    (lo, hi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{transfer_model, CadLineKind};
    use tensolyth_core::Analysis;
    use tensolyth_model::{InitialStress, MaterialSpec, Model, SolverSettings, Stage};

    fn soil_block() -> Drawing {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        d
    }

    fn region_at(d: &Drawing, previous: Option<&Mesh>, pt: [f64; 2]) -> i32 {
        d.region_faces(previous)
            .unwrap()
            .into_iter()
            .find(|f| f.face.contains(pt))
            .unwrap()
            .region
    }

    fn mesh(d: &Drawing, previous: Option<&Mesh>) -> Mesh {
        d.remesh(ElemType::T3, previous).unwrap()
    }

    /// One material per region, named after it, and one stage with every region active.
    fn model(mesh: Mesh) -> Model {
        let regions = mesh.regions();
        let name = |r: &i32| format!("mat_{r}");
        Model {
            analysis: Analysis::PlaneStrain,
            materials: regions
                .iter()
                .map(|r| (name(r), MaterialSpec::elastic(&name(r), 1e4, 0.3, 19.0)))
                .collect(),
            region_material: regions.iter().map(|r| (*r, name(r))).collect(),
            mesh,
            fixities: Vec::new(),
            displacements: Vec::new(),
            stages: vec![Stage {
                active_regions: Some(regions.into_iter().collect()),
                ..Stage::new("s1")
            }],
            initial: InitialStress::none(),
            settings: SolverSettings::default(),
            liners: BTreeMap::new(),
            bolts: BTreeMap::new(),
            interfaces: BTreeMap::new(),
        }
    }

    #[test]
    fn split_line_makes_two_assignable_regions() {
        let mut d = soil_block();
        assert_eq!(mesh(&d, None).regions(), [1]);
        d.add_line("layer", vec![[0.0, 4.0], [20.0, 4.0]], CadLineKind::Split);
        assert_eq!(mesh(&d, None).regions(), [1, 1001]);
        assert_eq!(region_at(&d, None, [10.0, 8.0]), 1, "larger part keeps the ID");
        assert_eq!(region_at(&d, None, [10.0, 2.0]), 1001);
    }

    #[test]
    fn wall_and_bench_line_enclose_a_pit() {
        let mut d = soil_block();
        d.add_line("wall", vec![[8.0, 10.0], [8.0, 3.0]], CadLineKind::Pile);
        d.add_line("bench", vec![[0.0, 6.0], [8.0, 6.0]], CadLineKind::Split);
        let m = mesh(&d, None);
        assert_eq!(m.regions(), [1, 1001]);
        assert_eq!(region_at(&d, None, [4.0, 8.0]), 1001);
        assert!(m.edge_sets.contains_key("wall_ifL:face2"));
    }

    #[test]
    fn derived_ids_survive_later_edits() {
        let mut d = soil_block();
        d.add_line("a", vec![[0.0, 4.0], [20.0, 4.0]], CadLineKind::Split);
        let first = mesh(&d, None);

        // Drawn before "a" in the list, so numbering by order alone would swap the IDs.
        d.add_line("b", vec![[0.0, 8.0], [20.0, 8.0]], CadLineKind::Split);
        d.lines.swap(0, 1);
        let second = mesh(&d, Some(&first));
        assert_eq!(region_at(&d, Some(&first), [10.0, 2.0]), 1001);
        assert_eq!(region_at(&d, Some(&first), [10.0, 6.0]), 1);
        assert_eq!(region_at(&d, Some(&first), [10.0, 9.0]), 1002);

        // Moving a line keeps every ID even though the middle layer becomes the smallest.
        d.lines[1].vertices = vec![[0.0, 6.5], [20.0, 7.0]];
        assert_eq!(region_at(&d, Some(&second), [10.0, 3.0]), 1001);
        assert_eq!(region_at(&d, Some(&second), [10.0, 7.4]), 1);
        assert_eq!(region_at(&d, Some(&second), [10.0, 9.0]), 1002);

        // A new polygon is not confused with a derived region.
        assert_eq!(d.next_region_id(), 2);

        // Without any line the polygon is whole again and has its own ID.
        d.lines.clear();
        assert_eq!(mesh(&d, Some(&second)).regions(), [1]);
    }

    #[test]
    fn new_faces_inherit_material_and_excavation() {
        let mut d = soil_block();
        d.add_line("a", vec![[0.0, 4.0], [20.0, 4.0]], CadLineKind::Split);
        let mut old = model(mesh(&d, None));
        old.stages[0].active_regions = Some(BTreeSet::from([1]));
        old.stages[0].material_override.insert(1001, "mat_1".into());
        old.initial.active_regions = Some(BTreeSet::from([1, 1001]));

        // Cut the excavated lower layer in two and add a polygon in the active upper one.
        d.add_line("b", vec![[12.0, 0.0], [12.0, 4.0]], CadLineKind::Split);
        d.add_polygon(
            "lens",
            d.next_region_id(),
            vec![[2.0, 6.0], [6.0, 6.0], [6.0, 8.0], [2.0, 8.0]],
            false,
        );
        let previous: BTreeMap<i32, Option<i32>> = d
            .region_faces(Some(&old.mesh))
            .unwrap()
            .iter()
            .map(|f| (f.region, f.previous))
            .collect();
        assert_eq!(
            previous,
            BTreeMap::from([
                (1, Some(1)),
                (2, Some(1)),
                (1001, Some(1001)),
                (1002, Some(1001))
            ])
        );
        let new = transfer_model(&old, mesh(&d, Some(&old.mesh)));
        assert_eq!(new.mesh.regions(), [1, 2, 1001, 1002]);
        assert_eq!(new.region_material[&1002], "mat_1001");
        assert_eq!(new.region_material[&2], "mat_1");
        assert_eq!(new.stages[0].active_regions, Some(BTreeSet::from([1, 2])));
        assert_eq!(new.stages[0].material_override[&1002], "mat_1");
        assert!(!new.stages[0].material_override.contains_key(&2));
        assert_eq!(
            new.initial.active_regions,
            Some(BTreeSet::from([1, 2, 1001, 1002]))
        );
    }

    #[test]
    fn face_thinner_than_the_old_elements_still_inherits() {
        let mut d = soil_block();
        d.mesh_size = 4.0;
        d.add_line("a", vec![[0.0, 5.0], [20.0, 5.0]], CadLineKind::Split);
        let old = model(mesh(&d, None));
        let lower = region_at(&d, None, [10.0, 2.0]);
        d.mesh_size = 0.5;
        d.add_line("seam", vec![[0.0, 0.2], [20.0, 0.2]], CadLineKind::Split);
        let new = transfer_model(&old, mesh(&d, Some(&old.mesh)));
        let seam = region_at(&d, Some(&old.mesh), [10.0, 0.1]);
        assert_ne!(seam, lower);
        assert_eq!(new.region_material[&seam], format!("mat_{lower}"));
    }

    #[test]
    fn moved_polygon_keeps_its_own_assignment() {
        let mut d = soil_block();
        d.add_polygon(
            "tunnel",
            2,
            vec![[2.0, 2.0], [5.0, 2.0], [5.0, 5.0], [2.0, 5.0]],
            false,
        );
        let mut old = model(mesh(&d, None));
        old.stages[0].active_regions = Some(BTreeSet::from([1]));
        for v in &mut d.regions[1].vertices {
            v[0] += 10.0;
        }
        let new = transfer_model(&old, mesh(&d, Some(&old.mesh)));
        assert_eq!(new.region_material[&2], "mat_2");
        assert_eq!(new.stages[0].active_regions, Some(BTreeSet::from([1])));
    }
}
