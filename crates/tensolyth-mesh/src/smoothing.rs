//! Mesh improvement: removal of flat triangles and quality-guarded Laplacian smoothing.

use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::ElemType;
use tensolyth_model::Mesh;

/// Smallest gain in quality worth a change.
const GAIN: f64 = 1e-4;
const PASSES: usize = 8;

pub(crate) fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// Smallest sine of the corner angles, negative at corners turned inside out.
pub(crate) fn corner_quality(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let (p, a, b) = (pts[i], pts[(i + 1) % n], pts[(i + n - 1) % n]);
            let (u, v) = ([a[0] - p[0], a[1] - p[1]], [b[0] - p[0], b[1] - p[1]]);
            let l = u[0].hypot(u[1]) * v[0].hypot(v[1]);
            if l > 0.0 {
                (u[0] * v[1] - u[1] * v[0]) / l
            } else {
                -1.0
            }
        })
        .fold(f64::INFINITY, f64::min)
}

fn quality(coords: &[[f64; 2]], cell: &[usize]) -> f64 {
    let mut pts = [[0.0; 2]; 4];
    for (p, &n) in pts.iter_mut().zip(cell) {
        *p = coords[n];
    }
    corner_quality(&pts[..cell.len()])
}

fn area(coords: &[[f64; 2]], cell: &[usize]) -> f64 {
    let p = coords[cell[0]];
    let part = |w: &[usize]| {
        let (a, b) = (coords[w[0]], coords[w[1]]);
        (a[0] - p[0]) * (b[1] - p[1]) - (b[0] - p[0]) * (a[1] - p[1])
    };
    0.5 * cell[1..].windows(2).map(part).sum::<f64>()
}

/// Move each node without `fixed` towards the mean of its neighbors if the worst element around it
/// gets better, so no element is ever turned inside out, and the largest does not grow.
fn relax(coords: &mut [[f64; 2]], cells: &[&[usize]], fixed: &[bool]) {
    let mut around: Vec<Vec<usize>> = vec![Vec::new(); coords.len()];
    let mut near: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); coords.len()];
    for (c, cell) in cells.iter().enumerate() {
        for (i, &n) in cell.iter().enumerate() {
            around[n].push(c);
            near[n].insert(cell[(i + 1) % cell.len()]);
            near[n].insert(cell[(i + cell.len() - 1) % cell.len()]);
        }
    }
    let worst = |coords: &[[f64; 2]], n: usize| {
        around[n].iter().map(|&c| quality(coords, cells[c])).fold(f64::INFINITY, f64::min)
    };
    let largest = |coords: &[[f64; 2]], n: usize| {
        around[n].iter().map(|&c| area(coords, cells[c])).fold(0.0, f64::max)
    };
    for _ in 0..PASSES {
        let mut moved = false;
        for n in 0..coords.len() {
            if fixed[n] || around[n].is_empty() {
                continue;
            }
            let from = coords[n];
            let mean = |k: usize| {
                near[n].iter().map(|&m| coords[m][k]).sum::<f64>() / near[n].len() as f64
            };
            let to = [mean(0), mean(1)];
            let before = worst(coords, n);
            let limit = largest(coords, n) * (1.0 + 1e-9);
            let better = [1.0, 0.5, 0.25].into_iter().any(|t| {
                coords[n] = [from[0] + t * (to[0] - from[0]), from[1] + t * (to[1] - from[1])];
                worst(coords, n) > before + GAIN && largest(coords, n) <= limit
            });
            if !better {
                coords[n] = from;
            }
            moved |= better;
        }
        if !moved {
            break;
        }
    }
}

/// Smooth a mesh of `T3` or `Q4` elements; nodes with `fixed` stay.
pub fn smooth_mesh(mesh: &mut Mesh, fixed: &[bool]) {
    let linear = |e: ElemType| matches!(e, ElemType::T3 | ElemType::Q4);
    let blocks = mesh.blocks.iter().filter(|b| linear(b.etype));
    let cells: Vec<&[usize]> = blocks.flat_map(|b| b.conn.chunks(b.nen())).collect();
    relax(&mut mesh.coords, &cells, fixed);
}

/// Triangles of a mesh under construction.
pub(crate) struct Triangles {
    pub coords: Vec<[f64; 2]>,
    /// Corners and region.
    pub cells: Vec<([usize; 3], i32)>,
    /// Edges that must stay.
    pub kept: BTreeSet<(usize, usize)>,
    pub fixed: Vec<bool>,
    /// Largest area a new triangle may have.
    pub max_area: f64,
}

impl Triangles {
    fn quality(&self, t: [usize; 3]) -> f64 {
        quality(&self.coords, &t)
    }

    fn fits(&self, ts: &[[usize; 3]]) -> bool {
        ts.iter().all(|t| area(&self.coords, t) <= self.max_area)
    }

    /// Replace flat triangles by turning edges and dropping nodes with few neighbors, then smooth.
    pub fn improve(&mut self) {
        for _ in 0..3 {
            let changed = self.turn_edges() | self.drop_nodes();
            let cells: Vec<&[usize]> = self.cells.iter().map(|(t, _)| &t[..]).collect();
            relax(&mut self.coords, &cells, &self.fixed);
            if !changed {
                break;
            }
        }
    }

    /// Turn the edge between two triangles where that makes the worse one better.
    fn turn_edges(&mut self) -> bool {
        let mut changed = false;
        for _ in 0..PASSES {
            let mut sides: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
            for (c, (t, _)) in self.cells.iter().enumerate() {
                for i in 0..3 {
                    sides.entry(key(t[i], t[(i + 1) % 3])).or_default().push(c);
                }
            }
            let mut touched = vec![false; self.cells.len()];
            let mut turned = false;
            for (&(a, b), pair) in &sides {
                let &[c, d] = &pair[..] else { continue };
                let ((t, region), (s, other)) = (self.cells[c], self.cells[d]);
                if touched[c] || touched[d] || region != other || self.kept.contains(&(a, b)) {
                    continue;
                }
                // `t` runs p, q, r with the shared edge q-r; `s` has the apex o.
                let Some(i) = t.iter().position(|&n| n != a && n != b) else { continue };
                let Some(&o) = s.iter().find(|&&n| n != a && n != b) else { continue };
                let (p, q, r) = (t[i], t[(i + 1) % 3], t[(i + 2) % 3]);
                let new = [[p, q, o], [p, o, r]];
                let before = self.quality(t).min(self.quality(s));
                let after = self.quality(new[0]).min(self.quality(new[1]));
                if after > before + GAIN && self.fits(&new) {
                    self.cells[c].0 = new[0];
                    self.cells[d].0 = new[1];
                    touched[c] = true;
                    touched[d] = true;
                    turned = true;
                }
            }
            changed |= turned;
            if !turned {
                break;
            }
        }
        changed
    }

    /// Drop free nodes with three or four triangles where the ones filling the gap are better.
    fn drop_nodes(&mut self) -> bool {
        let mut around: Vec<Vec<usize>> = vec![Vec::new(); self.coords.len()];
        for (c, (t, _)) in self.cells.iter().enumerate() {
            t.iter().for_each(|&n| around[n].push(c));
        }
        let mut touched = vec![false; self.cells.len()];
        let mut gone = BTreeSet::new();
        for n in 0..self.coords.len() {
            let cells = &around[n];
            if self.fixed[n] || !(3..=4).contains(&cells.len()) || cells.iter().any(|&c| touched[c])
            {
                continue;
            }
            let next: BTreeMap<usize, usize> = cells
                .iter()
                .filter_map(|&c| {
                    let t = self.cells[c].0;
                    let i = t.iter().position(|&m| m == n)?;
                    Some((t[(i + 1) % 3], t[(i + 2) % 3]))
                })
                .collect();
            let Some((&start, _)) = next.first_key_value() else { continue };
            let mut ring = vec![start];
            while let Some(&m) = ring.last().and_then(|m| next.get(m)) {
                if m == start || ring.len() > 4 {
                    break;
                }
                ring.push(m);
            }
            if ring.len() != cells.len() {
                continue;
            }
            let fillings: Vec<Vec<[usize; 3]>> = match ring[..] {
                [a, b, c] => vec![vec![[a, b, c]]],
                [a, b, c, d] => vec![vec![[a, b, c], [a, c, d]], vec![[b, c, d], [b, d, a]]],
                _ => continue,
            };
            let worst = |ts: &[[usize; 3]]| {
                ts.iter().map(|&t| self.quality(t)).fold(f64::INFINITY, f64::min)
            };
            let old: Vec<[usize; 3]> = cells.iter().map(|&c| self.cells[c].0).collect();
            let Some(best) = fillings.into_iter().max_by(|x, y| worst(x).total_cmp(&worst(y)))
            else {
                continue;
            };
            if worst(&best) <= worst(&old) + GAIN || !self.fits(&best) {
                continue;
            }
            for (i, &c) in cells.iter().enumerate() {
                touched[c] = true;
                match best.get(i) {
                    Some(&t) => self.cells[c].0 = t,
                    None => {
                        gone.insert(c);
                    }
                }
            }
        }
        let mut c = 0;
        self.cells.retain(|_| {
            c += 1;
            !gone.contains(&(c - 1))
        });
        if !gone.is_empty() {
            self.compact();
        }
        !gone.is_empty()
    }

    /// Forget nodes no triangle uses.
    fn compact(&mut self) {
        let mut id = vec![usize::MAX; self.coords.len()];
        for (t, _) in &self.cells {
            t.iter().for_each(|&n| id[n] = 0);
        }
        let present = id.iter_mut().filter(|i| **i == 0);
        present.enumerate().for_each(|(count, i)| *i = count);
        let used = |n: &usize| id[*n] != usize::MAX;
        self.coords = (0..id.len()).filter(used).map(|n| self.coords[n]).collect();
        self.fixed = (0..id.len()).filter(used).map(|n| self.fixed[n]).collect();
        self.cells.iter_mut().for_each(|(t, _)| *t = t.map(|n| id[n]));
        let kept = self.kept.iter().filter(|(a, b)| used(a) && used(b));
        self.kept = kept.map(|&(a, b)| key(id[a], id[b])).collect();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn total_area(t: &Triangles) -> f64 {
        t.cells.iter().map(|c| area(&t.coords, &c.0)).sum()
    }

    /// A square whose only inner node almost lies on its lower side.
    fn flat() -> Triangles {
        Triangles {
            coords: vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.5, 0.01]],
            cells: vec![([0, 1, 4], 1), ([1, 2, 4], 1), ([2, 3, 4], 1), ([3, 0, 4], 1)],
            kept: BTreeSet::new(),
            fixed: vec![true, true, true, true, false],
            max_area: 1.0,
        }
    }

    #[test]
    fn flat_triangles_disappear() {
        let mut t = flat();
        t.improve();
        let worst = t.cells.iter().map(|c| t.quality(c.0)).fold(1.0, f64::min);
        assert!(worst > 0.7, "{worst}");
        assert_eq!(t.coords.len(), 4, "the node was dropped");
        assert!((total_area(&t) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn edges_are_turned_unless_they_must_stay() {
        let mut t = Triangles {
            coords: vec![[0.0, 0.0], [4.0, 0.0], [2.0, 0.5], [2.0, -0.5]],
            cells: vec![([0, 1, 2], 1), ([1, 0, 3], 1)],
            kept: BTreeSet::from([(0, 1)]),
            fixed: vec![true; 4],
            max_area: 1.0,
        };
        let long_edge =
            |t: &Triangles| t.cells.iter().all(|c| c.0.contains(&0) && c.0.contains(&1));
        t.improve();
        assert!(long_edge(&t));
        t.kept.clear();
        t.improve();
        assert!(!long_edge(&t));
        assert!((total_area(&t) - 2.0).abs() < 1e-12);
    }

    #[test]
    fn smoothing_centers_a_free_node_only() {
        let t = flat();
        let conn = t.cells.iter().flat_map(|c| c.0).collect();
        let block = tensolyth_model::ElementBlock::new(ElemType::T3, conn, Some(1), None).unwrap();
        let mut mesh = Mesh::new(t.coords.clone(), vec![block], BTreeMap::new(), BTreeMap::new());
        smooth_mesh(&mut mesh, &[true; 5]);
        assert_eq!(mesh.coords, t.coords);
        smooth_mesh(&mut mesh, &t.fixed);
        assert!((mesh.coords[4][1] - 0.5).abs() < 0.05, "{:?}", mesh.coords[4]);
        assert_eq!(mesh.coords[..4], t.coords[..4]);
    }
}
