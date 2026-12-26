//! Joint networks: sets of rock joints made from a few statistics.
//!
//! The joints of a network follow from its values and the drawing, so they adapt to later edits. All
//! of them share one interface with the name of the network, and the blocks between them stay in the
//! region they are in.

use crate::Drawing;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use tensolyth_core::{Result, TensoLythError};
use tensolyth_mesh::{point_in_polygon, Domain};

pub type Segment = [[f64; 2]; 2];

/// Most joints in a network. More would take hours to solve.
const MOST_JOINTS: usize = 5000;

/// Angles are counterclockwise from the x axis [deg].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum NetworkKind {
    /// Rows of parallel joints. They run through if `persistence` is 1. Otherwise they are `length`
    /// long, with bridges of rock that leave this share of each row open.
    Parallel { angle: f64, spacing: f64, length: f64, persistence: f64 },
    /// Beds with joints across them, which end at the beds and are staggered.
    CrossJointed { angle: f64, spacing: f64, cross_spacing: f64 },
    /// Joints at random places (Baecher), with normally distributed angles and lengths. `intensity`
    /// is their length for each area [1/m].
    Baecher { angle: f64, angle_deviation: f64, length: f64, length_deviation: f64, intensity: f64 },
    /// Polygonal blocks of the mean width `size`.
    Voronoi { size: f64 },
    /// Given joints, such as those mapped on a face.
    Drawn { joints: Vec<Segment> },
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct JointNetwork {
    pub name: String,
    #[serde(flatten)]
    pub kind: NetworkKind,
    /// Random part of spacings and of the places of blocks, from 0 to 1.
    #[serde(default)]
    pub variation: f64,
    /// Another seed gives another network with the same statistics.
    #[serde(default)]
    pub seed: u64,
    /// Polygon with the joints, or all of the ground if empty.
    #[serde(default)]
    pub area: Vec<[f64; 2]>,
    #[serde(default = "crate::default_true")]
    pub visible: bool,
}

/// Random numbers that are the same on every machine (SplitMix64).
struct Random(u64);

impl Random {
    /// Between 0 and 1.
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// Between -0.5 and 0.5.
    fn around_zero(&mut self) -> f64 {
        self.next() - 0.5
    }

    /// Standard normal, at most three deviations off.
    fn normal(&mut self) -> f64 {
        let radius = (-2.0 * (1.0 - self.next()).ln()).sqrt();
        (radius * (std::f64::consts::TAU * self.next()).cos()).clamp(-3.0, 3.0)
    }
}

fn distance(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn point_at(s: &Segment, t: f64) -> [f64; 2] {
    [0, 1].map(|k| s[0][k] + t * (s[1][k] - s[0][k]))
}

/// Shares along `s` and `other` where their lines cross.
fn crossing(s: &Segment, other: &Segment) -> Option<(f64, f64)> {
    let r = [s[1][0] - s[0][0], s[1][1] - s[0][1]];
    let o = [other[1][0] - other[0][0], other[1][1] - other[0][1]];
    let between = [other[0][0] - s[0][0], other[0][1] - s[0][1]];
    let det = r[0] * o[1] - r[1] * o[0];
    if det.abs() <= 1e-9 * r[0].hypot(r[1]) * o[0].hypot(o[1]) {
        return None;
    }
    let t = (between[0] * o[1] - between[1] * o[0]) / det;
    let u = (between[0] * r[1] - between[1] * r[0]) / det;
    Some((t, u))
}

fn distance_to(p: [f64; 2], s: &Segment) -> f64 {
    let d = [s[1][0] - s[0][0], s[1][1] - s[0][1]];
    let len2 = (d[0] * d[0] + d[1] * d[1]).max(f64::MIN_POSITIVE);
    let t = ((p[0] - s[0][0]) * d[0] + (p[1] - s[0][1]) * d[1]) / len2;
    distance(p, point_at(s, t.clamp(0.0, 1.0)))
}

fn edges(ring: &[[f64; 2]]) -> impl Iterator<Item = Segment> + '_ {
    (0..ring.len()).map(|i| [ring[i], ring[(i + 1) % ring.len()]])
}

impl JointNetwork {
    pub fn new(name: impl Into<String>, kind: NetworkKind) -> Self {
        Self { name: name.into(), kind, variation: 0.0, seed: 1, area: Vec::new(), visible: true }
    }

    pub fn validate(&self) -> Result<()> {
        let positive = |values: &[f64]| values.iter().all(|v| v.is_finite() && *v > 0.0);
        let sound = match self.kind {
            NetworkKind::Parallel { angle, spacing, length, persistence } => {
                let through = persistence == 1.0;
                angle.is_finite()
                    && positive(&[spacing, persistence])
                    && persistence <= 1.0
                    && (through || positive(&[length]))
            }
            NetworkKind::CrossJointed { angle, spacing, cross_spacing } => {
                angle.is_finite() && positive(&[spacing, cross_spacing])
            }
            NetworkKind::Baecher {
                angle,
                angle_deviation,
                length,
                length_deviation,
                intensity,
            } => {
                angle.is_finite()
                    && positive(&[length, intensity])
                    && (0.0..=90.0).contains(&angle_deviation)
                    && (0.0..=length).contains(&length_deviation)
            }
            NetworkKind::Voronoi { size } => positive(&[size]),
            NetworkKind::Drawn { ref joints } => {
                joints.iter().flatten().flatten().all(|v| v.is_finite())
            }
        };
        if sound && (0.0..=1.0).contains(&self.variation) && !matches!(self.area.len(), 1 | 2) {
            return Ok(());
        }
        Err(TensoLythError::Cad(format!(
            "joint network '{}': spacings, lengths, and sizes must be positive, and shares from 0 to 1",
            self.name
        )))
    }

    /// Joints that cover the box from `lo` to `hi`, without regard to the ground.
    fn raw(&self, lo: [f64; 2], hi: [f64; 2]) -> Result<Vec<Segment>> {
        let mut random = Random(self.seed);
        let center = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
        let reach = 0.5 * distance(lo, hi);
        let too_many = |count: f64| {
            if count <= MOST_JOINTS as f64 {
                return Ok(());
            }
            Err(TensoLythError::Cad(format!(
                "joint network '{}' would have about {count:.0} joints; use wider spacings or a \
                 smaller area (the limit is {MOST_JOINTS})",
                self.name
            )))
        };
        // Along and across the joints.
        let place = |angle: f64, along: f64, across: f64| {
            let (s, c) = angle.to_radians().sin_cos();
            [center[0] + along * c - across * s, center[1] + along * s + across * c]
        };
        let mut out = Vec::new();
        match self.kind {
            NetworkKind::Parallel { angle, spacing, length, persistence } => {
                let period = if persistence < 1.0 { length / persistence } else { 2.0 * reach };
                let row_count = (2.0 * (reach / spacing).ceil() + 1.0).max(1.0);
                let per_row =
                    if persistence < 1.0 { (2.0 * reach / period + 2.0).max(1.0) } else { 1.0 };
                too_many(row_count * per_row)?;
                let rows = (reach / spacing).ceil() as i64;
                for row in -rows..=rows {
                    let across = (row as f64 + self.variation * random.around_zero()) * spacing;
                    if persistence >= 1.0 {
                        out.push([place(angle, -reach, across), place(angle, reach, across)]);
                        continue;
                    }
                    let mut start = -reach - period * random.next();
                    while start < reach {
                        let shift = self.variation * random.around_zero() * (period - length);
                        let from = start + shift;
                        out.push([place(angle, from, across), place(angle, from + length, across)]);
                        start += period;
                    }
                }
            }
            NetworkKind::CrossJointed { angle, spacing, cross_spacing } => {
                let row_count = (2.0 * (reach / spacing).ceil() + 1.0).max(1.0);
                let col_count = (2.0 * ((reach / cross_spacing).ceil() + 1.0) + 1.0).max(1.0);
                too_many(row_count + (row_count - 1.0).max(0.0) * col_count)?;
                let rows = (reach / spacing).ceil() as i64;
                let mut bed = || -> Vec<f64> {
                    let row = |r: i64| (r as f64 + self.variation * random.around_zero()) * spacing;
                    (-rows..=rows).map(row).collect()
                };
                let beds = bed();
                for &across in &beds {
                    out.push([place(angle, -reach, across), place(angle, reach, across)]);
                }
                let columns = (reach / cross_spacing).ceil() as i64 + 1;
                for (i, pair) in beds.windows(2).enumerate() {
                    let stagger = 0.5 * (i % 2) as f64;
                    for column in -columns..=columns {
                        let shift = self.variation * random.around_zero();
                        let along = (column as f64 + stagger + shift) * cross_spacing;
                        out.push([place(angle, along, pair[0]), place(angle, along, pair[1])]);
                    }
                }
            }
            NetworkKind::Baecher {
                angle,
                angle_deviation,
                length,
                length_deviation,
                intensity,
            } => {
                // Joints centered outside reach into the box as well.
                let half = [0, 1].map(|k| 0.5 * (hi[k] - lo[k] + length));
                let area = 4.0 * half[0] * half[1];
                too_many(area * intensity / length)?;
                let mut left = area * intensity;
                while left > 0.0 {
                    let long = (length + length_deviation * random.normal()).max(0.1 * length);
                    let turn = angle + angle_deviation * random.normal();
                    let (s, c) = turn.to_radians().sin_cos();
                    let mid = [0, 1].map(|k| center[k] + 2.0 * half[k] * random.around_zero());
                    let end = |t: f64| [mid[0] + t * long * c, mid[1] + t * long * s];
                    out.push([end(-0.5), end(0.5)]);
                    left -= long;
                }
            }
            NetworkKind::Voronoi { size } => {
                let row_height = size * 0.75_f64.sqrt();
                let cols = ((hi[0] - lo[0]) / size).ceil() + 4.0;
                let rows = ((hi[1] - lo[1]) / row_height).ceil() + 4.0;
                too_many(3.0 * cols * rows)?;
                out = voronoi(size, self.variation, lo, hi, &mut random);
            }
            NetworkKind::Drawn { ref joints } => {
                too_many(joints.len() as f64)?;
                out.clone_from(joints);
            }
        }
        Ok(out)
    }
}

/// Edges of the cells around points that are off a triangular grid by a random part.
fn voronoi(
    size: f64,
    variation: f64,
    lo: [f64; 2],
    hi: [f64; 2],
    random: &mut Random,
) -> Vec<Segment> {
    let row_height = size * 0.75_f64.sqrt();
    let columns = ((hi[0] - lo[0]) / size).ceil() as i64 + 4;
    let rows = ((hi[1] - lo[1]) / row_height).ceil() as i64 + 4;
    let mut cells: BTreeMap<(i64, i64), [f64; 2]> = BTreeMap::new();
    for row in 0..rows {
        for column in 0..columns {
            let stagger = 0.5 * (row % 2) as f64;
            let off = [0, 1].map(|_| 0.8 * variation * random.around_zero());
            let x = lo[0] + (column as f64 - 1.5 + stagger + off[0]) * size;
            let y = lo[1] + (row as f64 - 1.5 + off[1]) * row_height;
            cells.insert((row, column), [x, y]);
        }
    }
    // Corners closer than this become one, so that no tiny edges are left.
    let least = 0.15 * size;
    let mut corners: Vec<[f64; 2]> = Vec::new();
    let mut corner = |p: [f64; 2]| {
        let found = corners.iter().position(|c| distance(*c, p) < least);
        found.unwrap_or_else(|| {
            corners.push(p);
            corners.len() - 1
        })
    };
    let mut pairs: std::collections::BTreeSet<(usize, usize)> = Default::default();
    for (&(row, column), &own) in &cells {
        // Cell cut from a square by the middle lines to its neighbors. Each edge knows its neighbor.
        let far = 3.0 * size;
        let square = [[-far, -far], [far, -far], [far, far], [-far, far]];
        let mut cell: Vec<([f64; 2], Option<(i64, i64)>)> =
            square.iter().map(|c| ([own[0] + c[0], own[1] + c[1]], None)).collect();
        for (dr, dc) in (-3..=3).flat_map(|r| (-3..=3).map(move |c| (r, c))) {
            let id = (row + dr, column + dc);
            let Some(other) = cells.get(&id).filter(|_| (dr, dc) != (0, 0)) else { continue };
            let side = |p: [f64; 2]| distance(p, own).powi(2) - distance(p, *other).powi(2);
            let mut cut = Vec::new();
            for (i, &(p, neighbor)) in cell.iter().enumerate() {
                let q = cell[(i + 1) % cell.len()].0;
                let (at_p, at_q) = (side(p), side(q));
                if at_p <= 0.0 {
                    cut.push((p, neighbor));
                }
                if (at_p <= 0.0) != (at_q <= 0.0) {
                    let meet = point_at(&[p, q], at_p / (at_p - at_q));
                    // Leaving the cell starts the new edge, and coming back goes on with the old.
                    cut.push((meet, if at_p <= 0.0 { Some(id) } else { neighbor }));
                }
            }
            cell = cut;
        }
        for (i, &(p, neighbor)) in cell.iter().enumerate() {
            if neighbor.is_some_and(|n| n > (row, column)) {
                let (a, b) = (corner(p), corner(cell[(i + 1) % cell.len()].0));
                if a != b {
                    pairs.insert((a.min(b), a.max(b)));
                }
            }
        }
    }
    pairs.into_iter().map(|(a, b)| [corners[a], corners[b]]).collect()
}

impl Drawing {
    /// Add a network under its name, or a numbered variant if that is taken.
    pub fn add_network(&mut self, mut network: JointNetwork) -> Result<()> {
        network.validate()?;
        network.name = self.unused_name(&network.name);
        self.networks.push(network);
        Ok(())
    }

    /// Joints of a network in the ground. Ends that nearly reach another joint or a drawn line are
    /// cut or extended to it, and joints that nearly lie on another are left out, because the mesh
    /// between them would have tiny elements.
    pub fn network_joints(&self, network: &JointNetwork) -> Result<Vec<Segment>> {
        network.validate()?;
        let ground = self.regions.iter().filter(|r| !r.hole && r.vertices.len() >= 3);
        let corners = || {
            let all: Vec<[f64; 2]> = if network.area.is_empty() {
                ground.clone().flat_map(|r| r.vertices.iter().copied()).collect()
            } else {
                network.area.clone()
            };
            all
        };
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in corners() {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        if !(lo[0] < hi[0] && lo[1] < hi[1]) {
            return Ok(Vec::new());
        }

        let mut drawn: Vec<Segment> = Vec::new();
        for r in self.regions.iter().filter(|r| r.vertices.len() >= 3) {
            drawn.extend(edges(&r.vertices));
        }
        for line in &self.lines {
            drawn.extend(line.vertices.windows(2).map(|w| [w[0], w[1]]));
        }
        let bounds: Vec<Segment> = drawn.iter().copied().chain(edges(&network.area)).collect();
        let dom = self.domain();
        let inside = |p: [f64; 2]| {
            let polygon = dom.covering_polygon(p).map(|i| &self.regions[i]);
            polygon.is_some_and(|r| !r.hole)
                && (network.area.is_empty() || point_in_polygon(p, &network.area))
        };

        let blocks = matches!(network.kind, NetworkKind::Voronoi { .. });
        let gap = 0.2 * self.mesh_size;
        let mut lines = drawn;
        let count = lines.len();
        for raw in network.raw(lo, hi)? {
            for mut piece in clip(&raw, &bounds, inside) {
                if !blocks {
                    piece = fit_ends(piece, &lines, gap);
                }
                let long = distance(piece[0], piece[1]);
                let doubled = |l: &Segment| {
                    let near = |t: f64| distance_to(point_at(&piece, t), l) < gap;
                    // Crossing or meeting a line brings one part of a joint near it, not three.
                    [0.1, 0.3, 0.5, 0.7, 0.9].into_iter().filter(|t| near(*t)).count() >= 3
                };
                let others = if blocks { &lines[..count] } else { &lines[..] };
                if long > 2.0 * gap && !others.iter().any(doubled) {
                    lines.push(piece);
                }
            }
        }
        Ok(lines.split_off(count))
    }

    pub(crate) fn add_networks_to_domain(&self, dom: &mut Domain) -> Result<()> {
        for network in &self.networks {
            for joint in self.network_joints(network)? {
                dom.add_embedded_line(joint.to_vec(), network.name.clone());
            }
        }
        Ok(())
    }
}

/// Parts of `s` between `bounds` whose middle is `inside`.
fn clip(s: &Segment, bounds: &[Segment], inside: impl Fn([f64; 2]) -> bool) -> Vec<Segment> {
    let mut cuts = vec![0.0, 1.0];
    for b in bounds {
        if let Some((t, u)) = crossing(s, b) {
            if 0.0 < t && t < 1.0 && (-1e-9..=1.0 + 1e-9).contains(&u) {
                cuts.push(t);
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    let mut parts: Vec<[f64; 2]> = Vec::new();
    for w in cuts.windows(2).filter(|w| w[1] - w[0] > 1e-12) {
        if !inside(point_at(s, 0.5 * (w[0] + w[1]))) {
            continue;
        }
        match parts.last_mut() {
            Some(last) if last[1] == w[0] => last[1] = w[1],
            _ => parts.push([w[0], w[1]]),
        }
    }
    parts.iter().map(|p| p.map(|t| point_at(s, t))).collect()
}

/// Move the ends of `s` along it to a line that they miss or pass by less than `gap`.
fn fit_ends(s: Segment, lines: &[Segment], gap: f64) -> Segment {
    let long = distance(s[0], s[1]).max(1e-12);
    let near = gap / long;
    let mut ends = [0.0, 1.0];
    for line in lines {
        let Some((t, u)) = crossing(&s, line) else { continue };
        if !(0.0..=1.0).contains(&u) {
            continue;
        }
        for (end, own) in ends.iter_mut().zip([0.0, 1.0]) {
            // Of several lines, the one nearest to the end counts.
            if (t - own).abs() < near && (*end == own || (t - own).abs() < (*end - own).abs()) {
                *end = t;
            }
        }
    }
    ends.map(|t| point_at(&s, t))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CadLineKind, ElementShape};
    use tensolyth_model::Mesh;

    fn ground(mesh_size: f64) -> Drawing {
        let mut d = Drawing::new(mesh_size);
        d.add_rectangle("rock", 1, 0.0, 0.0, 20.0, 12.0);
        d
    }

    const KINDS: [NetworkKind; 5] = [
        NetworkKind::Parallel { angle: 30.0, spacing: 2.0, length: 0.0, persistence: 1.0 },
        NetworkKind::Parallel { angle: -50.0, spacing: 2.0, length: 4.0, persistence: 0.6 },
        NetworkKind::CrossJointed { angle: 10.0, spacing: 2.0, cross_spacing: 3.0 },
        NetworkKind::Baecher {
            angle: 45.0,
            angle_deviation: 15.0,
            length: 5.0,
            length_deviation: 1.0,
            intensity: 0.5,
        },
        NetworkKind::Voronoi { size: 2.5 },
    ];

    fn length(joints: &[Segment]) -> f64 {
        joints.iter().map(|s| distance(s[0], s[1])).sum()
    }

    fn area(mesh: &Mesh) -> f64 {
        let mut sum = 0.0;
        for (_, b) in mesh.continuum_blocks() {
            for el in b.conn.chunks(b.nen()) {
                let ring: Vec<_> = el[..3].iter().map(|&n| mesh.coords[n]).collect();
                sum += tensolyth_mesh::polygon_signed_area(&ring);
            }
        }
        sum
    }

    #[test]
    fn networks_have_their_statistics() {
        let d = ground(0.5);
        let joints = |kind| d.network_joints(&JointNetwork::new("n", kind)).unwrap();
        for (kind, share) in
            KINDS.into_iter().zip([1.0 / 2.0, 0.6 / 2.0, 1.0 / 2.0 + 1.0 / 3.0, 0.5])
        {
            let found = length(&joints(kind.clone())) / 240.0;
            assert!((found / share - 1.0).abs() < 0.2, "{kind:?}: {found} {share}");
        }
        // Regular hexagons of width 2.5.
        let hexagons = length(&joints(KINDS[4].clone())) / 240.0;
        assert!(
            (hexagons / (3.0_f64.sqrt() * 2.0 / 3.0 / 2.5 * 1.5) - 1.0).abs() < 0.15,
            "{hexagons}"
        );
    }

    #[test]
    fn a_seed_gives_the_same_network_again() {
        let d = ground(0.5);
        for kind in KINDS {
            let mut n = JointNetwork { variation: 0.5, ..JointNetwork::new("n", kind) };
            let first = d.network_joints(&n).unwrap();
            assert_eq!(first, d.network_joints(&n).unwrap());
            n.seed = 2;
            assert_ne!(first, d.network_joints(&n).unwrap());
        }
    }

    #[test]
    fn joints_stay_in_their_area_and_the_ground() {
        let mut d = ground(0.5);
        d.add_circular_tunnel("void", 10.0, 6.0, 2.0, 24);
        for kind in KINDS {
            let mut n = JointNetwork::new("n", kind);
            n.area = vec![[4.0, 2.0], [16.0, 2.0], [16.0, 14.0], [4.0, 14.0]];
            let joints = d.network_joints(&n).unwrap();
            assert!(joints.len() > 5);
            for s in &joints {
                for t in [0.05, 0.5, 0.95] {
                    let [x, y] = point_at(s, t);
                    assert!((3.9..16.1).contains(&x) && (1.9..12.0).contains(&y), "{x} {y}");
                    assert!((x - 10.0).hypot(y - 6.0) > 1.9);
                }
            }
        }
    }

    #[test]
    fn meshes_keep_regions_and_area() {
        for variation in [0.0, 0.6] {
            for kind in KINDS {
                for shape in [ElementShape::T6, ElementShape::Q4] {
                    let mut d = ground(1.0);
                    d.add_rectangle("pit", 2, 6.0, 8.0, 5.0, 4.0);
                    d.add_line("layer", vec![[0.0, 3.0], [20.0, 5.0]], CadLineKind::Split);
                    let plain = d.to_mesh(shape.into()).unwrap();
                    d.add_network(JointNetwork {
                        variation,
                        ..JointNetwork::new("joints", kind.clone())
                    })
                    .unwrap();
                    let mesh = d.remesh(shape.into(), Some(&plain)).unwrap();
                    mesh.validate().unwrap();
                    assert_eq!(mesh.regions(), plain.regions(), "{kind:?}");
                    if shape == ElementShape::T6 {
                        assert!((area(&mesh) - 240.0).abs() < 1e-6);
                    }
                    let tag =
                        |b: &&tensolyth_model::ElementBlock| b.tag.as_deref() == Some("joints");
                    assert_eq!(mesh.blocks.iter().filter(tag).count(), 1);
                    assert!(mesh.nn() < 40 * plain.nn(), "{kind:?}: {} {}", mesh.nn(), plain.nn());
                }
            }
        }
    }

    #[test]
    fn bad_networks_are_refused() {
        let mut d = ground(1.0);
        let bad = NetworkKind::Voronoi { size: 0.0 };
        assert!(d.add_network(JointNetwork::new("n", bad)).is_err());
        let dense = NetworkKind::Voronoi { size: 0.01 };
        assert!(d.network_joints(&JointNetwork::new("n", dense)).is_err());
        d.add_network(JointNetwork::new("rock", KINDS[0].clone())).unwrap();
        assert_eq!(d.networks[0].name, "rock_2");
    }
}
