//! Weight of the ground above a point.

use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{ElemType, GAMMA_W};
use tensolyth_model::Mesh;

type Point = [f64; 2];

struct Triangle {
    /// `[xmin, xmax, ymin, ymax]`
    bounds: [f64; 4],
    corners: [Point; 3],
    region: i32,
    heads: [f64; 3],
}

/// Column of active ground up to the surface.
pub(crate) struct Overburden {
    triangles: Vec<Triangle>,
    /// Triangles over each of the equal strips from `left` on, which are `width` wide.
    strips: Vec<Vec<usize>>,
    left: f64,
    width: f64,
    /// Segments of the surface from left to right.
    top: Vec<(Point, Point)>,
    /// Level of the surface if it was given, else the highest node for places without a surface.
    level: f64,
    given: bool,
}

/// Part of the column above a point.
pub(crate) struct Slice {
    pub at: Point,
    /// Region there, or `None` above the mesh.
    pub region: Option<i32>,
    /// Total head there, or `NaN` without seepage.
    pub head: f64,
}

/// Places left of the first strip count as in it.
fn strip_of(x: f64, left: f64, width: f64) -> usize {
    ((x - left) / width).floor().max(0.0) as usize
}

/// Parts that the column above a point is cut into.
const SLICES: usize = 64;

impl Overburden {
    pub fn new(
        mesh: &Mesh,
        regions: &BTreeSet<i32>,
        heads: Option<&[f64]>,
        surface_y: Option<f64>,
    ) -> Self {
        let mut triangles = Vec::new();
        let mut edges: BTreeMap<(usize, usize), (usize, Point, Point, Point)> = BTreeMap::new();
        for (_, b) in mesh.continuum_blocks() {
            let Some(region) = b.region.filter(|r| regions.contains(r)) else { continue };
            let nc = if matches!(b.etype, ElemType::Q4 | ElemType::Q8) { 4 } else { 3 };
            for el in b.conn.chunks(b.nen()) {
                let sum = el[..nc]
                    .iter()
                    .fold([0.0; 2], |s, &n| [s[0] + mesh.coords[n][0], s[1] + mesh.coords[n][1]]);
                let center = sum.map(|v| v / nc as f64);
                for i in 0..nc {
                    let (u, v) = (el[i], el[(i + 1) % nc]);
                    edges.entry((u.min(v), u.max(v))).and_modify(|e| e.0 += 1).or_insert((
                        1,
                        mesh.coords[u],
                        mesh.coords[v],
                        center,
                    ));
                }
                for third in 2..nc {
                    let nodes = [el[0], el[third - 1], el[third]];
                    let corners = nodes.map(|n| mesh.coords[n]);
                    let least =
                        |k: usize| corners.iter().map(|c| c[k]).fold(f64::INFINITY, f64::min);
                    let most =
                        |k: usize| corners.iter().map(|c| c[k]).fold(f64::NEG_INFINITY, f64::max);
                    triangles.push(Triangle {
                        bounds: [least(0) - 1e-7, most(0) + 1e-7, least(1) - 1e-7, most(1) + 1e-7],
                        corners,
                        region,
                        heads: nodes.map(|n| heads.map_or(f64::NAN, |h| h[n])),
                    });
                }
            }
        }
        let faces_up = |&(count, a, b, center): &(usize, Point, Point, Point)| {
            let d = [b[0] - a[0], b[1] - a[1]];
            let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            // The ground is below an edge that faces up.
            let turn = d[0] * (center[1] - mid[1]) - d[1] * (center[0] - mid[0]);
            count == 1 && d[0].abs() > 1e-9 && turn * d[0] < 0.0
        };
        let top = edges.into_values().filter(faces_up);
        let top = top.map(|(_, a, b, _)| if a[0] <= b[0] { (a, b) } else { (b, a) }).collect();
        let highest = mesh.coords.iter().map(|c| c[1]).fold(f64::NEG_INFINITY, f64::max);
        let left = triangles.iter().map(|t| t.bounds[0]).fold(f64::INFINITY, f64::min);
        let right = triangles.iter().map(|t| t.bounds[1]).fold(f64::NEG_INFINITY, f64::max);
        let count = ((triangles.len() as f64).sqrt().ceil() as usize).max(1);
        let width = ((right - left) / count as f64).max(1e-12);
        let mut strips = vec![Vec::new(); count];
        for (i, t) in triangles.iter().enumerate() {
            let [first, last] =
                [t.bounds[0], t.bounds[1]].map(|x| strip_of(x, left, width).min(count - 1));
            strips[first..=last].iter_mut().for_each(|s| s.push(i));
        }
        Self {
            triangles,
            strips,
            left,
            width,
            top,
            level: surface_y.unwrap_or(highest),
            given: surface_y.is_some(),
        }
    }

    pub fn surface_at(&self, x: f64) -> f64 {
        if self.given {
            return self.level;
        }
        let over = self.top.iter().filter(|(a, b)| a[0] - 1e-7 <= x && x <= b[0] + 1e-7);
        let levels =
            over.map(|(a, b)| a[1] + ((x - a[0]) / (b[0] - a[0])).clamp(0.0, 1.0) * (b[1] - a[1]));
        let highest = levels.fold(f64::NEG_INFINITY, f64::max);
        if highest.is_finite() {
            highest
        } else {
            self.level
        }
    }

    fn slice(&self, at: Point) -> Slice {
        let [x, y] = at;
        let strip = self.strips.get(strip_of(x, self.left, self.width).min(self.strips.len() - 1));
        for t in strip.into_iter().flatten().map(|&i| &self.triangles[i]) {
            let [x0, x1, y0, y1] = t.bounds;
            if x < x0 || x > x1 || y < y0 || y > y1 {
                continue;
            }
            let [a, b, c] = t.corners;
            let det = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
            if det.abs() <= 1e-24 {
                continue;
            }
            let u = ((x - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (y - a[1])) / det;
            let v = ((b[0] - a[0]) * (y - a[1]) - (x - a[0]) * (b[1] - a[1])) / det;
            if u >= -1e-6 && v >= -1e-6 && u + v <= 1.0 + 1e-6 {
                let head = (1.0 - u - v) * t.heads[0] + u * t.heads[1] + v * t.heads[2];
                return Slice { at, region: Some(t.region), head };
            }
        }
        Slice { at, region: None, head: f64::NAN }
    }

    /// Pressure of the water that stands on the ground at `x`, where `level` gives its head, or
    /// `None` to take that of the seepage. Nothing is known about it above a given surface.
    pub fn pond_at(&self, x: f64, level: Option<f64>) -> f64 {
        if self.given {
            return 0.0;
        }
        let top = self.surface_at(x);
        let head = level.unwrap_or_else(|| self.slice([x, top]).head);
        if head > top {
            GAMMA_W * (head - top)
        } else {
            0.0
        }
    }

    /// Vertical pressure from the unit weights that `weight` gives for the ground above a point.
    pub fn stress_at(&self, p: Point, weight: impl Fn(&Slice) -> f64) -> f64 {
        let step = (self.surface_at(p[0]) - p[1]).max(0.0) / SLICES as f64;
        if step == 0.0 {
            return 0.0;
        }
        let part = |i: usize| step * weight(&self.slice([p[0], p[1] + (i as f64 + 0.5) * step]));
        (0..SLICES).map(part).sum()
    }
}
