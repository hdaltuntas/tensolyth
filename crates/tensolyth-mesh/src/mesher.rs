//! Unstructured triangular mesh generation (Constrained Delaunay + Ruppert refinement)
//! using `spade`, supporting multi-region polygons, holes, embedded lines, and T3/T6 output.

use crate::arcs::{arc_centers, onto_arc};
use crate::planar::PlanarArrangement;
use crate::quads::{to_quadratic, triangles_to_quads, ArcEdges};
use crate::radial::{rays, ring_nodes};
use crate::smoothing::{corner_quality, key, smooth_mesh, Triangles};
use crate::structured::node_sets_from_edges;
use spade::{ConstrainedDelaunayTriangulation, Point2, RefinementParameters, Triangulation};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_model::{ElementBlock, Mesh};

/// Generate a closed polygonal circle approximation.
pub fn circle(cx: f64, cy: f64, r: f64, n: usize) -> Vec<[f64; 2]> {
    let n = n.max(8);
    (0..n)
        .map(|i| {
            let theta = 2.0 * std::f64::consts::PI * (i as f64) / (n as f64);
            [cx + r * theta.cos(), cy + r * theta.sin()]
        })
        .collect()
}

#[derive(Debug, Clone)]
pub struct PolygonDef {
    pub vertices: Vec<[f64; 2]>,
    pub region: i32,
    pub hole: bool,
    pub name: Option<String>,
    pub edge_names: Vec<Option<String>>,
}

#[derive(Debug, Clone)]
pub struct LineDef {
    pub vertices: Vec<[f64; 2]>,
    pub name: String,
}

#[derive(Debug, Clone)]
pub struct PointDef {
    pub coord: [f64; 2],
    pub name: String,
}

/// Assigns `region` to the whole planar face containing `point`.
#[derive(Debug, Clone)]
pub struct RegionSeed {
    pub point: [f64; 2],
    pub region: i32,
}

/// Planar Straight-Line Graph (PSLG) domain definition.
///
/// Polygons and lines may cross or overlap. Each minimal face they enclose takes the region of its
/// `RegionSeed` if it has one, otherwise of the smallest polygon covering it.
#[derive(Debug, Clone, Default)]
pub struct Domain {
    pub polygons: Vec<PolygonDef>,
    pub lines: Vec<LineDef>,
    /// Lines the mesh follows without separating the regions beside them, such as grouted bolts.
    pub embedded: Vec<LineDef>,
    pub points: Vec<PointDef>,
    pub seeds: Vec<RegionSeed>,
    /// Put the nodes between the vertices of arcs (see `arc_centers`) on the arc.
    pub curved: bool,
    /// Indices of polygons with rings of nodes around them, and the largest number of rings.
    pub rings: Vec<(usize, usize)>,
}

impl Domain {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_polygon(
        &mut self,
        vertices: Vec<[f64; 2]>,
        region: i32,
        hole: bool,
        name: Option<String>,
        edge_names: Vec<Option<String>>,
    ) -> &mut Self {
        self.polygons.push(PolygonDef { vertices, region, hole, name, edge_names });
        self
    }

    pub fn add_line(&mut self, vertices: Vec<[f64; 2]>, name: impl Into<String>) -> &mut Self {
        self.lines.push(LineDef { vertices, name: name.into() });
        self
    }

    pub fn add_embedded_line(
        &mut self,
        vertices: Vec<[f64; 2]>,
        name: impl Into<String>,
    ) -> &mut Self {
        self.embedded.push(LineDef { vertices, name: name.into() });
        self
    }

    pub fn add_point(&mut self, coord: [f64; 2], name: impl Into<String>) -> &mut Self {
        self.points.push(PointDef { coord, name: name.into() });
        self
    }

    pub fn add_seed(&mut self, point: [f64; 2], region: i32) -> &mut Self {
        self.seeds.push(RegionSeed { point, region });
        self
    }

    /// All boundary segments with their edge-set name, polygons first.
    pub fn segments(&self) -> Vec<([f64; 2], [f64; 2], Option<&str>)> {
        let mut out = Vec::new();
        for poly in self.polygons.iter().filter(|p| p.vertices.len() >= 3) {
            for (i, &a) in poly.vertices.iter().enumerate() {
                let b = poly.vertices[(i + 1) % poly.vertices.len()];
                let name =
                    poly.edge_names.get(i).and_then(|o| o.as_deref()).or(poly.name.as_deref());
                out.push((a, b, name));
            }
        }
        for line in &self.lines {
            for w in line.vertices.windows(2) {
                out.push((w[0], w[1], Some(&line.name)));
            }
        }
        out
    }

    /// Center of the arc behind each of `segments`.
    fn segment_arcs(&self) -> Vec<Option<[f64; 2]>> {
        let polygons = self.polygons.iter().filter(|p| p.vertices.len() >= 3);
        let mut out: Vec<_> = polygons.flat_map(|p| arc_centers(&p.vertices, true)).collect();
        out.extend(self.lines.iter().flat_map(|l| arc_centers(&l.vertices, false)));
        out
    }

    fn embedded_segments(&self) -> Vec<([f64; 2], [f64; 2], Option<&str>)> {
        let segments = |line: &'_ LineDef| line.vertices.windows(2).map(|w| (w[0], w[1])).collect();
        self.embedded
            .iter()
            .flat_map(|line| {
                let of_line: Vec<_> = segments(line);
                of_line.into_iter().map(|(a, b)| (a, b, Some(line.name.as_str())))
            })
            .collect()
    }

    /// Planar subdivision of all polygons, lines, and points. Gaps below one millionth of the
    /// model size are closed.
    pub fn arrangement(&self) -> Result<PlanarArrangement> {
        let segments: Vec<_> = self.segments().iter().map(|&(a, b, _)| (a, b)).collect();
        let embedded = self.embedded_segments();
        let embedded: Vec<_> = embedded.iter().map(|&(a, b, _)| (a, b)).collect();
        let points: Vec<_> = self.points.iter().map(|p| p.coord).collect();
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        let ends = segments.iter().chain(&embedded).flat_map(|(a, b)| [a, b]);
        for p in ends.chain(&points) {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let span = if lo[0].is_finite() && hi[0].is_finite() {
            (hi[0] - lo[0]).hypot(hi[1] - lo[1])
        } else {
            0.0
        };
        let tol = (1e-6 * span).max(1e-9);
        PlanarArrangement::build(&segments, &embedded, &points, tol)
    }

    /// Index of the smallest polygon covering `pt` (the innermost one when polygons are nested).
    pub fn covering_polygon(&self, pt: [f64; 2]) -> Option<usize> {
        self.polygons
            .iter()
            .enumerate()
            .filter(|(_, p)| point_in_polygon(pt, &p.vertices))
            .min_by(|(_, a), (_, b)| {
                polygon_signed_area(&a.vertices)
                    .abs()
                    .total_cmp(&polygon_signed_area(&b.vertices).abs())
            })
            .map(|(i, _)| i)
    }

    /// Region of each face of `arr`; `None` for voids and faces outside every polygon.
    fn face_regions(&self, arr: &PlanarArrangement) -> Vec<Option<i32>> {
        let mut regions: Vec<Option<i32>> = arr
            .faces
            .iter()
            .map(|f| {
                let poly = &self.polygons[self.covering_polygon(f.seed)?];
                (!poly.hole).then_some(poly.region)
            })
            .collect();
        for seed in &self.seeds {
            if let Some(f) = arr.locate(seed.point) {
                regions[f] = Some(seed.region);
            }
        }
        regions
    }
}

/// Point-in-polygon ray casting test (handles arbitrary simple polygons).
pub fn point_in_polygon(pt: [f64; 2], poly: &[[f64; 2]]) -> bool {
    let n = poly.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let xi = poly[i][0];
        let yi = poly[i][1];
        let xj = poly[j][0];
        let yj = poly[j][1];
        let intersect = ((yi > pt[1]) != (yj > pt[1]))
            && (pt[0] < (xj - xi) * (pt[1] - yi) / (yj - yi + 1e-300) + xi);
        if intersect {
            inside = !inside;
        }
        j = i;
    }
    inside
}

/// Signed area of a polygon (coordinate-translated to avoid catastrophic cancellation).
pub fn polygon_signed_area(poly: &[[f64; 2]]) -> f64 {
    if poly.len() < 3 {
        return 0.0;
    }
    let p0 = poly[0];
    let mut s = 0.0;
    for i in 1..poly.len() - 1 {
        let ax = poly[i][0] - p0[0];
        let ay = poly[i][1] - p0[1];
        let bx = poly[i + 1][0] - p0[0];
        let by = poly[i + 1][1] - p0[1];
        s += ax * by - ay * bx;
    }
    0.5 * s
}

/// Generate a conforming unstructured T3 or T6 mesh from a `Domain` with uniform target size `h`.
pub fn unstructured_mesh(domain: &Domain, h: f64, etype: ElemType) -> Result<Mesh> {
    if !h.is_finite() || h <= 0.0 {
        return Err(TensoLythError::Mesh("target mesh size h must be finite and positive".into()));
    }
    unstructured_mesh_sized(domain, &crate::sizing::ConstantSize(h), etype)
}

/// A size field multiplied by a factor.
struct Scaled<'a>(&'a dyn crate::sizing::SizeField, f64);

impl crate::sizing::SizeField for Scaled<'_> {
    fn size_at(&self, x: f64, y: f64) -> f64 {
        self.1 * self.0.size_at(x, y)
    }
    fn min_size(&self) -> f64 {
        self.1 * self.0.min_size()
    }
    fn max_size(&self) -> f64 {
        self.1 * self.0.max_size()
    }
}

/// Generate a conforming unstructured mesh from a `Domain` using a graded `SizeField`
/// (e.g., `DistanceSize` or `CompositeSize` with local circular `RefinementZone`s). `Q4` and `Q8`
/// elements come from joining and dividing triangles of twice the size.
pub fn unstructured_mesh_sized(
    domain: &Domain,
    size_field: &dyn crate::sizing::SizeField,
    etype: ElemType,
) -> Result<Mesh> {
    let h_min = size_field.min_size();
    let h_max = size_field.max_size();
    if !h_min.is_finite() || h_min <= 0.0 || !h_max.is_finite() || h_max < h_min {
        return Err(TensoLythError::Mesh("size_field must produce finite positive sizes".into()));
    }
    let quads = match etype {
        ElemType::T3 | ElemType::T6 => false,
        ElemType::Q4 | ElemType::Q8 => true,
        _ => {
            return Err(TensoLythError::Mesh(
                "unstructured_mesh only produces T3, T6, Q4, or Q8 elements".into(),
            ));
        }
    };
    let coarse = Scaled(size_field, 2.0);
    let (size_field, h_min, h_max): (&dyn crate::sizing::SizeField, f64, f64) =
        if quads { (&coarse, 2.0 * h_min, 2.0 * h_max) } else { (size_field, h_min, h_max) };
    if domain.polygons.is_empty() {
        return Err(TensoLythError::Mesh("domain must contain at least one polygon".into()));
    }

    let arr = domain.arrangement()?;
    let face_regions = domain.face_regions(&arr);
    let classify_point = |pt: [f64; 2]| -> Option<i32> { face_regions[arr.locate(pt)?] };

    let mut cdt = ConstrainedDelaunayTriangulation::<Point2<f64>>::new();
    let insert_pt = |cdt: &mut ConstrainedDelaunayTriangulation<Point2<f64>>, p: [f64; 2]| {
        cdt.insert(Point2::new(p[0], p[1]))
            .map_err(|e| TensoLythError::Mesh(format!("CDT vertex insert failed: {e}")))
    };
    let handles = arr.nodes.iter().map(|&p| insert_pt(&mut cdt, p)).collect::<Result<Vec<_>>>()?;

    // March along each arrangement edge once with the local size_field step so graded boundaries
    // refine smoothly and regions sharing an edge share its subdivision.
    let mut between: HashMap<(usize, usize), Vec<[f64; 2]>> = HashMap::new();
    for &(i, j) in &arr.edges {
        let points = march(arr.nodes[i], arr.nodes[j], size_field, h_min);
        let mut prev = handles[i];
        for &p in &points {
            let curr = insert_pt(&mut cdt, p)?;
            cdt.add_constraint_and_split(prev, curr, |pos| pos);
            prev = curr;
        }
        cdt.add_constraint_and_split(prev, handles[j], |pos| pos);
        between.insert((i, j), points);
    }

    let arcs = if domain.curved { domain.segment_arcs() } else { Vec::new() };
    let arcs = chains_on_arcs(&arr, &arcs);
    let mut in_ring = Vec::new();
    for &(polygon, layers) in &domain.rings {
        if polygon >= domain.polygons.len() {
            return Err(TensoLythError::Mesh(format!(
                "ring references polygon {polygon}, but domain has only {} polygons",
                domain.polygons.len()
            )));
        }
        let front = outline_nodes(domain, polygon, &arr, &between);
        let is_free = |p: [f64; 2], gap: f64| {
            classify_point(p).is_some()
                && arr.edges.iter().all(|&(i, j)| off_segment(p, arr.nodes[i], arr.nodes[j]) > gap)
                && arr.nodes.iter().all(|n| (n[0] - p[0]).hypot(n[1] - p[1]) > gap)
        };
        for p in ring_nodes(front, layers, size_field, is_free) {
            in_ring.push(insert_pt(&mut cdt, p)?);
        }
    }

    // Push the convex hull clear of the model. Otherwise the slivers between a gently undulating
    // surface and the hull are refined to the angle limit and flood the surface with nodes.
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for p in &arr.nodes {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k] - 2.0 * h_max);
            hi[k] = hi[k].max(p[k] + 2.0 * h_max);
        }
    }
    for corner in [lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]] {
        insert_pt(&mut cdt, corner)?;
    }

    // Each named segment records `(sequence_index, start_pt, end_pt, set_name)` so resulting mesh
    // edges are ordered topologically from start to end with consistent `start -> end` orientation.
    let mut named_segments: Vec<(usize, [f64; 2], [f64; 2], String)> = Vec::new();
    let segments = domain.segments().into_iter().chain(domain.embedded_segments());
    for ((_, _, name), chain) in segments.zip(&arr.chains) {
        let Some(name) = name else { continue };
        for w in chain.windows(2) {
            let (a, b) = (arr.nodes[w[0]], arr.nodes[w[1]]);
            named_segments.push((named_segments.len(), a, b, name.to_string()));
        }
    }

    // Ruppert Delaunay refinement up to h_max first. `exclude_outer_faces` must stay off: it peels
    // constraint layers by parity, so faces nested in or adjacent to other faces would be skipped.
    // The vertex budget covers the area limit; spade's default depends only on the boundary nodes
    // and stops early on fine meshes.
    let max_area = 0.65 * h_max * h_max;
    let area_vertices = (hi[0] - lo[0]) * (hi[1] - lo[1]) / max_area;
    let refine = |cdt: &mut ConstrainedDelaunayTriangulation<Point2<f64>>| -> Result<()> {
        let budget = 10 * (cdt.num_vertices() + area_vertices.ceil() as usize);
        let outcome = cdt.refine(
            RefinementParameters::<f64>::new()
                .with_max_allowed_area(max_area)
                .with_angle_limit(spade::AngleLimit::from_deg(25.0))
                .with_max_additional_vertices(budget),
        );
        if !outcome.refinement_complete {
            return Err(TensoLythError::Mesh(
                "mesh refinement did not converge; look for nearly coincident lines or very sharp \
                 corners in the geometry"
                    .into(),
            ));
        }
        Ok(())
    };
    refine(&mut cdt)?;

    // If graded (h_min < h_max), iteratively insert centroids of oversized active triangles and re-refine angles.
    if h_min < h_max * (1.0 - 1e-6) {
        for _pass in 0..12 {
            let mut to_insert = Vec::new();
            for face in cdt.inner_faces() {
                let v = face.vertices();
                let p0 = v[0].position();
                let p1 = v[1].position();
                let p2 = v[2].position();
                let cx = (p0.x + p1.x + p2.x) / 3.0;
                let cy = (p0.y + p1.y + p2.y) / 3.0;
                if classify_point([cx, cy]).is_none() {
                    continue;
                }
                let area =
                    0.5 * ((p1.x - p0.x) * (p2.y - p0.y) - (p2.x - p0.x) * (p1.y - p0.y)).abs();
                let h_loc = size_field.size_at(cx, cy).max(h_min);
                if area > 0.75 * h_loc * h_loc {
                    to_insert.push(Point2::new(cx, cy));
                }
            }
            if to_insert.is_empty() {
                break;
            }
            for pt in to_insert {
                let _ = cdt.insert(pt);
            }
            refine(&mut cdt)?;
        }
    }
    let h = h_min;

    // Extract vertices & classify faces by centroid.
    let mut v_to_id: HashMap<_, usize> = HashMap::new();
    let mut coords: Vec<[f64; 2]> = Vec::new();
    let mut cells: Vec<([usize; 3], i32)> = Vec::new();

    for face in cdt.inner_faces() {
        let verts = face.vertices();
        let p0 = verts[0].position();
        let p1 = verts[1].position();
        let p2 = verts[2].position();
        let cx = (p0.x + p1.x + p2.x) / 3.0;
        let cy = (p0.y + p1.y + p2.y) / 3.0;

        let Some(reg) = classify_point([cx, cy]) else {
            continue;
        };

        let mut ids = [0usize; 3];
        for (k, v) in verts.iter().enumerate() {
            let fix = v.fix();
            ids[k] = *v_to_id.entry(fix).or_insert_with(|| {
                let id = coords.len();
                let pos = v.position();
                coords.push([pos.x, pos.y]);
                id
            });
        }
        // Ensure CCW winding.
        let a = coords[ids[0]];
        let b = coords[ids[1]];
        let c = coords[ids[2]];
        let area2 = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
        if area2 < 0.0 {
            ids.swap(1, 2);
        }
        if area2.abs() > 1e-18 {
            cells.push((ids, reg));
        }
    }

    if cells.is_empty() {
        return Err(TensoLythError::Mesh(
            "unstructured_mesh produced no triangles inside domain".into(),
        ));
    }

    let id = |v: spade::handles::FixedVertexHandle| v_to_id.get(&v).copied();
    let constraints = cdt.undirected_edges().filter(|e| e.is_constraint_edge());
    let kept: BTreeSet<(usize, usize)> = constraints
        .filter_map(|e| {
            let [a, b] = e.vertices().map(|v| id(v.fix()));
            Some(key(a?, b?))
        })
        .collect();
    let mut fixed = vec![false; coords.len()];
    let on_lines = kept.iter().flat_map(|&(a, b)| [a, b]);
    for n in on_lines.chain(handles.iter().chain(&in_ring).filter_map(|&v| id(v))) {
        fixed[n] = true;
    }
    let mut triangles = Triangles { coords, cells, kept, fixed, max_area };
    triangles.improve();
    let Triangles { coords, cells, kept, mut fixed, .. } = triangles;

    // Use BTreeMap for `edge_counts` so edge order is 100% deterministic across runs.
    let mut region_tris: BTreeMap<i32, Vec<usize>> = BTreeMap::new();
    let mut edge_counts: BTreeMap<(usize, usize), (usize, usize, usize)> = BTreeMap::new();
    for (tri, reg) in cells {
        region_tris.entry(reg).or_default().extend(tri);
        for i in 0..3 {
            let (u, v) = (tri[i], tri[(i + 1) % 3]);
            edge_counts.entry(key(u, v)).and_modify(|e| e.2 += 1).or_insert((u, v, 1));
        }
    }
    let blocks = region_tris
        .into_iter()
        .map(|(reg, conn)| ElementBlock::new(ElemType::T3, conn, Some(reg), None))
        .collect::<Result<Vec<_>>>()?;

    // Build boundary and topologically ordered, direction-consistent named edge sets.
    let mut edge_sets: BTreeMap<String, Vec<Vec<usize>>> = BTreeMap::new();
    let mut named_buckets: BTreeMap<String, Vec<(usize, f64, (usize, usize), Vec<usize>)>> =
        BTreeMap::new();
    let seg_tol = (h * 1e-4).max(1e-7);
    let strips = Strips::new(&named_segments, seg_tol);

    for (&(k0, k1), &(u, v, count)) in &edge_counts {
        if count == 1 {
            edge_sets.entry("boundary".into()).or_default().push(vec![u, v]);
        }
        let pu = coords[k0];
        let pv = coords[k1];
        let mx = 0.5 * (pu[0] + pv[0]);
        let my = 0.5 * (pu[1] + pv[1]);
        let edx = pv[0] - pu[0];
        let edy = pv[1] - pu[1];

        for &(seg_seq, sa, sb, ref name) in strips.at(mx).map(|i| &named_segments[i]) {
            if point_on_segment(pu, sa, sb, seg_tol) && point_on_segment(pv, sa, sb, seg_tol) {
                let sdx = sb[0] - sa[0];
                let sdy = sb[1] - sa[1];
                let len2 = (sdx * sdx + sdy * sdy).max(1e-30);
                // Orient sub-edge strictly along `sa -> sb` (NOT random first-triangle order!).
                let (u_dir, v_dir) = if edx * sdx + edy * sdy >= 0.0 { (k0, k1) } else { (k1, k0) };
                let t_mid = ((mx - sa[0]) * sdx + (my - sa[1]) * sdy) / len2;
                named_buckets.entry(name.clone()).or_default().push((
                    seg_seq,
                    t_mid,
                    (k0, k1),
                    vec![u_dir, v_dir],
                ));
            }
        }
    }

    for (name, mut bucket) in named_buckets {
        bucket.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.total_cmp(&b.1)));
        let mut seen: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
        let mut ordered = Vec::with_capacity(bucket.len());
        for (_, _, key, edge) in bucket {
            if seen.insert(key) {
                ordered.push(edge);
            }
        }
        edge_sets.insert(name, ordered);
    }

    let mut node_sets = node_sets_from_edges(&edge_sets);
    for pt in &domain.points {
        // Find nearest node.
        if let Some((nid, _)) = coords.iter().enumerate().min_by(|(_, a), (_, b)| {
            let da = (a[0] - pt.coord[0]).hypot(a[1] - pt.coord[1]);
            let db = (b[0] - pt.coord[0]).hypot(b[1] - pt.coord[1]);
            da.total_cmp(&db)
        }) {
            let entry = node_sets.entry(pt.name.clone()).or_default();
            if !entry.contains(&nid) {
                entry.push(nid);
            }
        }
    }
    node_sets.insert("all".into(), (0..coords.len()).collect());

    let mut mesh = Mesh::new(coords, blocks, node_sets, edge_sets);
    let mut arc_edges = put_on_arcs(&mut mesh, &arcs, &kept, seg_tol);
    if quads {
        mesh = triangles_to_quads(&mesh, &kept, &mut arc_edges, &mut fixed)?;
    }
    if quads || !arc_edges.is_empty() {
        smooth_mesh(&mut mesh, &fixed);
    }
    match etype {
        ElemType::T6 | ElemType::Q8 => to_quadratic(&mesh, &arc_edges),
        _ => Ok(mesh),
    }
}

/// Points dividing the segment from `a` to `b` into pieces of about the local size.
fn march(
    a: [f64; 2],
    b: [f64; 2],
    size: &dyn crate::sizing::SizeField,
    least: f64,
) -> Vec<[f64; 2]> {
    let d = [b[0] - a[0], b[1] - a[1]];
    let len = d[0].hypot(d[1]);
    let at = |s: f64| [a[0] + s / len * d[0], a[1] + s / len * d[1]];
    let mut s = 0.0_f64;
    let mut out = Vec::new();
    loop {
        let [x, y] = at(s);
        let h = size.size_at(x, y).max(least);
        if len - s <= 1.35 * h {
            return out;
        }
        s += h;
        out.push(at(s));
    }
}

/// Edges of the arrangement on arcs as `(start, end, center)`. Where another line ends on the chord
/// of an arc, the edges beside that point stay straight.
type ArcPieces = Vec<([f64; 2], [f64; 2], [f64; 2])>;

fn chains_on_arcs(arr: &PlanarArrangement, centers: &[Option<[f64; 2]>]) -> ArcPieces {
    let mut out = ArcPieces::new();
    for (chain, center) in arr.chains.iter().zip(centers) {
        let (Some(c), Some(&first)) = (*center, chain.first()) else { continue };
        let radius = |n: usize| (arr.nodes[n][0] - c[0]).hypot(arr.nodes[n][1] - c[1]);
        let r = radius(first);
        let on = |n: usize| (radius(n) - r).abs() < 1e-3 * r;
        let pieces = chain.windows(2).filter(|w| on(w[0]) && on(w[1]));
        out.extend(pieces.map(|w| (arr.nodes[w[0]], arr.nodes[w[1]], c)));
    }
    out
}

/// Nodes along a polygon with the direction away from it.
fn outline_nodes(
    domain: &Domain,
    polygon: usize,
    arr: &PlanarArrangement,
    between: &HashMap<(usize, usize), Vec<[f64; 2]>>,
) -> crate::radial::Rays {
    let sides = |p: &PolygonDef| if p.vertices.len() >= 3 { p.vertices.len() } else { 0 };
    let first: usize = domain.polygons[..polygon].iter().map(sides).sum();
    let poly = &domain.polygons[polygon];
    let centers = arc_centers(&poly.vertices, true);
    let mut points = Vec::new();
    for (chain, center) in arr.chains[first..first + sides(poly)].iter().zip(centers) {
        for w in chain.windows(2) {
            points.push((arr.nodes[w[0]], center));
            let forward = between.get(&(w[0], w[1])).cloned();
            let backward = || {
                let mut points = between.get(&(w[1], w[0])).cloned().unwrap_or_default();
                points.reverse();
                points
            };
            let start = arr.nodes[w[0]];
            points.extend(
                forward
                    .unwrap_or_else(backward)
                    .into_iter()
                    .map(|p| (center.map_or(p, |c| onto_arc(p, c, start)), center)),
            );
        }
    }
    if polygon_signed_area(&poly.vertices) < 0.0 {
        points.reverse();
    }
    rays(&points)
}

/// Move the nodes between the ends of arc pieces onto the arc. Returns the mesh edges on arcs.
fn put_on_arcs(
    mesh: &mut Mesh,
    pieces: &ArcPieces,
    kept: &BTreeSet<(usize, usize)>,
    tol: f64,
) -> ArcEdges {
    let mut edges = ArcEdges::new();
    let mut targets: BTreeMap<usize, [f64; 2]> = BTreeMap::new();
    for &(a, b, center) in pieces {
        let on = |n: usize| point_on_segment(mesh.coords[n], a, b, tol);
        for &(u, v) in kept.iter().filter(|&&(u, v)| on(u) && on(v)) {
            edges.insert((u, v), center);
            for n in [u, v] {
                let p = mesh.coords[n];
                let is_end = |e: [f64; 2]| (p[0] - e[0]).hypot(p[1] - e[1]) <= tol;
                if !is_end(a) && !is_end(b) {
                    targets.insert(n, onto_arc(p, center, a));
                }
            }
        }
    }
    let old = mesh.coords.clone();
    for (&n, &p) in &targets {
        mesh.coords[n] = p;
    }
    // Drawn with few vertices and meshed finely, an arc may bulge past the nearest nodes.
    loop {
        let mut spoiled = BTreeSet::new();
        for t in mesh.blocks.iter().flat_map(|b| b.conn.chunks(3)) {
            let moved = || t.iter().copied().filter(|&n| mesh.coords[n] != old[n]);
            let pts = [t[0], t[1], t[2]].map(|n| mesh.coords[n]);
            if moved().next().is_some() && corner_quality(&pts) < 0.15 {
                spoiled.extend(moved());
            }
        }
        if spoiled.is_empty() {
            break;
        }
        for n in spoiled {
            mesh.coords[n] = old[n];
            edges.retain(|&(u, v), _| u != n && v != n);
        }
    }
    edges
}

/// Distance of a point from a segment.
fn off_segment(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    let len2 = (d[0] * d[0] + d[1] * d[1]).max(f64::MIN_POSITIVE);
    let t = (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / len2).clamp(0.0, 1.0);
    (p[0] - a[0] - t * d[0]).hypot(p[1] - a[1] - t * d[1])
}

fn point_on_segment(p: [f64; 2], a: [f64; 2], b: [f64; 2], tol: f64) -> bool {
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let len2 = dx * dx + dy * dy;
    if len2 < 1e-24 {
        return (p[0] - a[0]).hypot(p[1] - a[1]) <= tol;
    }
    let t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / len2;
    if t < -tol / len2.sqrt() || t > 1.0 + tol / len2.sqrt() {
        return false;
    }
    let proj_x = a[0] + t.clamp(0.0, 1.0) * dx;
    let proj_y = a[1] + t.clamp(0.0, 1.0) * dy;
    (p[0] - proj_x).hypot(p[1] - proj_y) <= tol
}

/// Upright strips of equal width with the segments that pass through each, so that an edge does not
/// have to be compared with every segment of a large drawing.
struct Strips {
    left: f64,
    width: f64,
    segments: Vec<Vec<usize>>,
}

impl Strips {
    fn new(segments: &[(usize, [f64; 2], [f64; 2], String)], reach: f64) -> Self {
        let bounds = |s: &(usize, [f64; 2], [f64; 2], String)| {
            [s.1[0].min(s.2[0]) - reach, s.1[0].max(s.2[0]) + reach]
        };
        let left = segments.iter().map(|s| bounds(s)[0]).fold(f64::INFINITY, f64::min);
        let right = segments.iter().map(|s| bounds(s)[1]).fold(f64::NEG_INFINITY, f64::max);
        let count = segments.len().max(1);
        let width = ((right - left) / count as f64).max(1e-12);
        let mut strips = Self { left, width, segments: vec![Vec::new(); count] };
        for (i, s) in segments.iter().enumerate() {
            let [first, last] = bounds(s).map(|x| strips.index(x));
            strips.segments[first..=last].iter_mut().for_each(|list| list.push(i));
        }
        strips
    }

    fn index(&self, x: f64) -> usize {
        let i = ((x - self.left) / self.width).floor().max(0.0) as usize;
        i.min(self.segments.len() - 1)
    }

    /// Segments that may pass `x`, in their order.
    fn at(&self, x: f64) -> impl Iterator<Item = usize> + '_ {
        self.segments[self.index(x)].iter().copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quality::mesh_quality;

    fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<[f64; 2]> {
        vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
    }

    fn region_areas(mesh: &Mesh) -> BTreeMap<i32, f64> {
        let mut out = BTreeMap::new();
        for (_, b) in mesh.continuum_blocks() {
            for e in 0..b.ne() {
                let tri: Vec<[f64; 2]> = b.elem(e)[..3].iter().map(|&n| mesh.coords[n]).collect();
                *out.entry(b.region.unwrap()).or_insert(0.0) += polygon_signed_area(&tri);
            }
        }
        out
    }

    fn assert_refined(domain: &Domain, h: f64) {
        let mesh = unstructured_mesh(domain, h, ElemType::T3).unwrap();
        let quality = mesh_quality(&mesh);
        assert!(quality.min_angle_deg > 24.0, "min angle {}", quality.min_angle_deg);
        for (_, b) in mesh.continuum_blocks() {
            for e in 0..b.ne() {
                let tri: Vec<[f64; 2]> = b.elem(e).iter().map(|&n| mesh.coords[n]).collect();
                let area = polygon_signed_area(&tri);
                assert!(area <= 0.66 * h * h, "element area {area} at h = {h}");
            }
        }
    }

    #[test]
    fn every_face_is_refined_to_the_target_size() {
        // Interior split lines.
        let mut dom = Domain::new();
        dom.add_polygon(rect(0.0, 0.0, 30.0, 20.0), 1, false, None, vec![]);
        dom.add_line(vec![[0.0, 10.0], [30.0, 10.0]], "layer");
        dom.add_line(vec![[10.0, 0.0], [10.0, 20.0]], "a");
        dom.add_line(vec![[20.0, 0.0], [20.0, 20.0]], "b");
        assert_refined(&dom, 1.0);

        // A region nested inside another one.
        let mut dom = Domain::new();
        dom.add_polygon(rect(-40.0, -40.0, 40.0, 40.0), 1, false, None, vec![]);
        dom.add_polygon(circle(0.0, 0.0, 20.0, 48), 2, false, None, vec![]);
        assert_refined(&dom, 2.0);

        // Many more interior than boundary nodes.
        let mut dom = Domain::new();
        dom.add_polygon(rect(0.0, 0.0, 30.0, 20.0), 1, false, None, vec![]);
        assert_refined(&dom, 0.2);

        // Undulating ground surface just below its convex hull.
        let mut surface = vec![[0.0, 0.0], [100.0, 0.0]];
        surface.extend((0..=50).map(|i| {
            let x = 100.0 - 2.0 * i as f64;
            [x, 20.0 + 0.3 * (0.35 * x).sin()]
        }));
        let mut dom = Domain::new();
        dom.add_polygon(surface, 1, false, None, vec![]);
        assert_refined(&dom, 2.0);
    }

    #[test]
    fn faces_take_seed_region_or_smallest_covering_polygon() {
        let mut dom = Domain::new();
        dom.add_polygon(rect(0.0, 0.0, 10.0, 10.0), 1, false, None, vec![]);
        dom.add_polygon(rect(6.0, 6.0, 14.0, 9.0), 2, false, None, vec![]);
        dom.add_polygon(rect(1.0, 1.0, 3.0, 3.0), 0, true, None, vec![]);
        let areas = region_areas(&unstructured_mesh(&dom, 1.0, ElemType::T6).unwrap());
        assert_eq!(areas.keys().copied().collect::<Vec<_>>(), [1, 2]);
        assert!((areas[&1] - (100.0 - 12.0 - 4.0)).abs() < 1e-6);
        assert!((areas[&2] - 24.0).abs() < 1e-6);

        // Only the part of polygon 2 outside polygon 1 is reassigned.
        dom.add_seed([12.0, 7.0], 7);
        let areas = region_areas(&unstructured_mesh(&dom, 1.0, ElemType::T6).unwrap());
        assert!((areas[&2] - 12.0).abs() < 1e-6);
        assert!((areas[&7] - 12.0).abs() < 1e-6);
    }

    /// A round tunnel in a block, with a layer boundary crossing the ground above it.
    fn tunnel(curved: bool, layers: usize) -> Domain {
        let mut dom = Domain::new();
        dom.add_polygon(rect(-20.0, -20.0, 20.0, 20.0), 1, false, None, vec![]);
        dom.add_polygon(circle(0.0, 0.0, 4.0, 24), 0, true, Some("wall".into()), vec![]);
        dom.add_line(vec![[-20.0, 11.0], [20.0, 11.0]], "layer");
        dom.curved = curved;
        dom.rings = vec![(1, layers)];
        dom
    }

    fn radius(p: [f64; 2]) -> f64 {
        p[0].hypot(p[1])
    }

    #[test]
    fn quadrilaterals_are_well_shaped_and_keep_lines() {
        for etype in [ElemType::Q4, ElemType::Q8] {
            let mesh = unstructured_mesh(&tunnel(false, 0), 1.0, etype).unwrap();
            mesh.validate().unwrap();
            assert!(mesh.blocks.iter().all(|b| b.etype == etype));
            let q = mesh_quality(&mesh);
            assert!(q.min_angle_deg > 25.0 && q.max_angle_deg < 155.0, "{q:?}");
            // Most nodes inside the ground join four elements.
            let mut joins = vec![0; mesh.nn()];
            for b in &mesh.blocks {
                for el in b.conn.chunks(b.nen()) {
                    el[..4].iter().for_each(|&n| joins[n] += 1);
                }
            }
            let corners = joins.iter().filter(|&&j| j > 0).count();
            let regular = joins.iter().filter(|&&j| j == 4).count();
            assert!(10 * regular > 6 * corners, "{regular} of {corners}");
            let length: f64 = mesh.edge_sets["layer"]
                .iter()
                .map(|e| {
                    let (a, b) = (mesh.coords[e[0]], mesh.coords[e[1]]);
                    assert_eq!((a[1], b[1]), (11.0, 11.0));
                    b[0] - a[0]
                })
                .sum();
            assert!((length - 40.0).abs() < 1e-9);
        }
    }

    #[test]
    fn boundary_nodes_lie_on_the_true_arc() {
        for etype in [ElemType::T3, ElemType::T6, ElemType::Q4, ElemType::Q8] {
            for h in [2.0, 0.4] {
                let on_wall = |curved: bool| {
                    let mesh = unstructured_mesh(&tunnel(curved, 0), h, etype).unwrap();
                    mesh.validate().unwrap();
                    let off = |&n: &usize| (radius(mesh.coords[n]) - 4.0).abs();
                    mesh.node_sets["wall"].iter().map(off).fold(0.0, f64::max)
                };
                assert!(on_wall(true) < 1e-9, "{etype:?} {h}: {}", on_wall(true));
                if etype != ElemType::T3 || h < 1.0 {
                    assert!(on_wall(false) > 0.01);
                }
            }
        }
    }

    #[test]
    fn rings_give_a_radial_mesh() {
        for etype in [ElemType::T3, ElemType::Q8] {
            let mesh = unstructured_mesh(&tunnel(true, 3), 2.0, etype).unwrap();
            mesh.validate().unwrap();
            let mut rings: BTreeMap<i64, usize> = BTreeMap::new();
            for (_, b) in mesh.continuum_blocks() {
                let nodes: BTreeSet<usize> = b.conn.iter().copied().collect();
                for n in nodes {
                    let r = radius(mesh.coords[n]);
                    *rings.entry((1e6 * r).round() as i64).or_default() += 1;
                }
            }
            let full: Vec<f64> =
                rings.iter().filter(|(_, n)| **n >= 24).map(|(r, _)| 1e-6 * *r as f64).collect();
            assert!(full.len() >= 4, "{etype:?}: {rings:?}");
            assert!((full[0] - 4.0).abs() < 1e-6 && full[3] < 11.0);
        }
        // Rings stop at the layer boundary instead of crowding it.
        let mesh = unstructured_mesh(&tunnel(true, 30), 2.0, ElemType::T6).unwrap();
        mesh.validate().unwrap();
        let q = mesh_quality(&mesh);
        assert!(q.min_angle_deg > 24.0, "{q:?}");
    }
}
