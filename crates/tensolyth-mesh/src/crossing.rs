//! Bolts and anchors that cross the ground elements anywhere, without mesh nodes along them.
//!
//! The bolt has a node in the middle of its pass through each element, which follows the element.
//! One node per element keeps the bond from holding more points than the element can move.

use crate::structures::{add_bar, add_unbonded_tendon};
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_model::shapes::shape_functions;
use tensolyth_model::{ElementBlock, HangingNode, Mesh};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CrossingKind<'a> {
    /// Held at both ends only.
    Ends,
    /// Bonded over its whole length.
    Bonded,
    /// Free from the head to the last `bonded` metres, which get their own tag.
    Tieback { bonded: f64, bond_tag: &'a str },
}

/// Local coordinates of a point in an element, if it lies in it or on its edge.
fn local_position(mesh: &Mesh, etype: ElemType, el: &[usize], p: [f64; 2]) -> Option<[f64; 2]> {
    let triangle = matches!(etype, ElemType::T3 | ElemType::T6);
    let mut at = if triangle { [1.0 / 3.0; 2] } else { [0.0; 2] };
    for _ in 0..30 {
        let (n, dx, dy) = shape_functions(etype, at[0], at[1]);
        let sum = |f: &[f64], k: usize| -> f64 {
            el.iter().zip(f).map(|(&i, v)| v * mesh.coords[i][k]).sum()
        };
        let off = [p[0] - sum(&n, 0), p[1] - sum(&n, 1)];
        let j = [[sum(&dx, 0), sum(&dy, 0)], [sum(&dx, 1), sum(&dy, 1)]];
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if det.abs() < 1e-300 {
            return None;
        }
        let step = [
            (off[0] * j[1][1] - off[1] * j[0][1]) / det,
            (off[1] * j[0][0] - off[0] * j[1][0]) / det,
        ];
        at = [at[0] + step[0], at[1] + step[1]];
        if at.iter().any(|v| v.abs() > 10.0) {
            return None;
        }
        if step[0].hypot(step[1]) < 1e-12 {
            break;
        }
    }
    const EDGE: f64 = 1e-7;
    let inside = if triangle {
        at[0] >= -EDGE && at[1] >= -EDGE && at[0] + at[1] <= 1.0 + EDGE
    } else {
        at.iter().all(|v| v.abs() <= 1.0 + EDGE)
    };
    inside.then_some(at)
}

/// Shares of the line from `a` to `b` that lie in a convex polygon.
fn pass_through(corners: &[[f64; 2]], a: [f64; 2], b: [f64; 2]) -> Option<[f64; 2]> {
    let d = [b[0] - a[0], b[1] - a[1]];
    let length = d[0].hypot(d[1]);
    let area: f64 = (0..corners.len())
        .map(|i| {
            let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
            p[0] * q[1] - p[1] * q[0]
        })
        .sum();
    let (mut from, mut to) = (0.0_f64, 1.0_f64);
    for i in 0..corners.len() {
        let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
        let edge = [(q[0] - p[0]) * area.signum(), (q[1] - p[1]) * area.signum()];
        let size = edge[0].hypot(edge[1]);
        // Distance to the inner side of the edge, as a linear function of the share.
        let start = (edge[0] * (a[1] - p[1]) - edge[1] * (a[0] - p[0])) / size;
        let slope = (edge[0] * d[1] - edge[1] * d[0]) / size;
        if slope.abs() < 1e-9 * length {
            if start < -1e-9 * length {
                return None;
            }
        } else if slope > 0.0 {
            from = from.max(-start / slope);
        } else {
            to = to.min(-start / slope);
        }
    }
    (to > from).then_some([from, to])
}

/// Node that follows the ground at a point of the given element. Existing nodes are used as such.
fn follow(mesh: &mut Mesh, block: usize, element: usize, p: [f64; 2]) -> Option<usize> {
    let etype = mesh.blocks[block].etype;
    let el = mesh.blocks[block].elem(element);
    let at = local_position(mesh, etype, el, p)?;
    let (shares, ..) = shape_functions(etype, at[0], at[1]);
    if let Some(i) = shares.iter().position(|s| (s - 1.0).abs() < 1e-7) {
        return Some(el[i]);
    }
    let hosts = el.iter().copied().zip(shares).filter(|(_, s)| s.abs() > 1e-12).collect();
    mesh.coords.push(p);
    let node = mesh.coords.len() - 1;
    mesh.hanging.push(HangingNode { node, hosts });
    Some(node)
}

/// Add a bolt from `head` to `anchor`. The head is `head_node` if given, such as one on a wall, and
/// follows the ground otherwise.
pub fn add_crossing_bolt(
    mesh: &Mesh,
    head: [f64; 2],
    anchor: [f64; 2],
    head_node: Option<usize>,
    kind: CrossingKind,
    tag: &str,
) -> Result<Mesh> {
    let fail = |what: &str| Err(TensoLythError::Mesh(format!("bolt '{tag}': {what}")));
    let length = (anchor[0] - head[0]).hypot(anchor[1] - head[1]);
    let bonded = match kind {
        CrossingKind::Ends => 0.0,
        CrossingKind::Bonded => length,
        CrossingKind::Tieback { bonded, .. } => bonded,
    };
    let held = kind == CrossingKind::Ends || bonded > 1e-9;
    if !(length > 1e-9 && bonded <= length && held) {
        return fail("it needs a length, and a bonded part no longer than that");
    }
    let mut out = mesh.clone();
    let point = |t: f64| [0, 1].map(|k| head[k] + t * (anchor[k] - head[k]));

    // Passes through the elements, in order along the bolt.
    let mut passes: Vec<([f64; 2], usize, usize)> = Vec::new();
    for (bi, b) in mesh.continuum_blocks() {
        let nc = if matches!(b.etype, ElemType::Q4 | ElemType::Q8) { 4 } else { 3 };
        for (e, el) in b.conn.chunks(b.nen()).enumerate() {
            let corners: Vec<[f64; 2]> = el[..nc].iter().map(|&n| mesh.coords[n]).collect();
            passes.extend(pass_through(&corners, head, anchor).map(|t| (t, bi, e)));
        }
    }
    passes.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]).then(b.0[1].total_cmp(&a.0[1])));
    // Along a line of the mesh, the elements on both sides are passed at once.
    let mut path: Vec<([f64; 2], usize, usize)> = Vec::new();
    let mut end = 0.0;
    let mut missed = 0.0;
    for (mut t, bi, e) in passes {
        missed += (t[0] - end).max(0.0);
        t[0] = t[0].max(end);
        if t[1] - t[0] > 1e-9 {
            path.push((t, bi, e));
            end = t[1];
        }
    }
    missed += 1.0 - end;
    if missed > 1e-3 {
        return fail("it must lie in the ground over its whole length");
    }

    let first = path[0];
    let last = path[path.len() - 1];
    let ground = |out: &mut Mesh, t: f64, of: ([f64; 2], usize, usize)| {
        // The end of a pass can lie a rounding error outside of its element, or in a curved arc
        // crescent belonging to an adjacent quadratic element.
        let p = point(t);
        let inward = t + 1e-9 * (0.5 * (of.0[0] + of.0[1]) - t).signum();
        let node = follow(out, of.1, of.2, p)
            .or_else(|| follow(out, of.1, of.2, point(inward)))
            .or_else(|| {
                for (bi, b) in mesh.continuum_blocks() {
                    let nen = b.nen();
                    for e in 0..b.ne() {
                        let el = &b.conn[e * nen..(e + 1) * nen];
                        let (mut xmin, mut xmax) = (f64::INFINITY, f64::NEG_INFINITY);
                        let (mut ymin, mut ymax) = (f64::INFINITY, f64::NEG_INFINITY);
                        for &n in el {
                            let c = mesh.coords[n];
                            xmin = xmin.min(c[0]);
                            xmax = xmax.max(c[0]);
                            ymin = ymin.min(c[1]);
                            ymax = ymax.max(c[1]);
                        }
                        let pad = 0.05 * (xmax - xmin).hypot(ymax - ymin).max(1e-6);
                        if p[0] >= xmin - pad
                            && p[0] <= xmax + pad
                            && p[1] >= ymin - pad
                            && p[1] <= ymax + pad
                        {
                            if let Some(id) = follow(out, bi, e, p) {
                                return Some(id);
                            }
                        }
                    }
                }
                None
            });
        node.ok_or_else(|| {
            TensoLythError::Mesh(format!("bolt '{tag}': no ground at {:.2} m", t * length))
        })
    };
    let head_node = |out: &mut Mesh| match head_node {
        Some(id) if id < out.nn() => Ok(id),
        Some(id) => Err(TensoLythError::Mesh(format!(
            "bolt '{tag}': head node {id} is out of range (nn={})",
            out.nn()
        ))),
        None => ground(out, 0.0, first),
    };
    if kind == CrossingKind::Ends {
        let nodes = [head_node(&mut out)?, ground(&mut out, 1.0, last)?];
        out = add_bar(&out, nodes[0], nodes[1], tag)?;
        sync_all(&mut out);
        return Ok(out);
    }

    let start = 1.0 - bonded / length;
    let part: Vec<_> = path.iter().filter(|(t, ..)| t[1] > start + 1e-9).copied().collect();
    let whole = start < 1e-9;
    if !whole && part.is_empty() {
        return fail("its bonded part is too short for the mesh");
    }
    let mean = (1.0 - start) / part.len().max(1) as f64;
    let mut hosts: Vec<usize> = Vec::with_capacity(part.len() + 2);
    hosts.push(if whole { head_node(&mut out)? } else { ground(&mut out, start, part[0])? });
    let mut before = start;
    for &(t, bi, e) in &part {
        let middle = 0.5 * (t[0].max(start) + t[1]);
        // Corners that the bolt only just cuts off add nothing but very short parts.
        let spare = (middle - before).min(1.0 - middle) < 0.1 * mean;
        if !spare {
            hosts.push(ground(&mut out, middle, (t, bi, e))?);
            before = middle;
        }
    }
    hosts.push(ground(&mut out, 1.0, last)?);
    hosts.dedup();
    if hosts.len() < 2 {
        return fail("its bonded part is too short for the mesh");
    }

    let slip = out.coords.len();
    for &h in &hosts {
        out.coords.push(out.coords[h]);
    }
    let conn = (1..hosts.len()).flat_map(|i| [hosts[i - 1], hosts[i], slip + i - 1, slip + i]);
    let bond_tag = match kind {
        CrossingKind::Tieback { bond_tag, .. } => bond_tag,
        _ => tag,
    };
    out.blocks.push(ElementBlock::new(
        ElemType::Bond4,
        conn.collect(),
        None,
        Some(bond_tag.into()),
    )?);
    if !whole {
        let head = head_node(&mut out)?;
        if head != hosts[0] {
            out = add_unbonded_tendon(&out, head, hosts[0], slip, tag)?;
        }
    }
    sync_all(&mut out);
    Ok(out)
}

fn sync_all(mesh: &mut Mesh) {
    mesh.node_sets.insert("all".into(), (0..mesh.coords.len()).collect());
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rectangle;

    #[test]
    fn nodes_follow_a_linear_field() {
        for etype in [ElemType::T3, ElemType::T6, ElemType::Q4, ElemType::Q8] {
            let mesh = rectangle(10.0, 6.0, 7, 5, etype).unwrap();
            let (head, anchor) = ([1.1, 5.3], [8.7, 0.9]);
            let mesh =
                add_crossing_bolt(&mesh, head, anchor, None, CrossingKind::Bonded, "b").unwrap();
            mesh.validate().unwrap();
            let bolt = mesh.blocks.last().unwrap();
            assert!(bolt.ne() >= 7, "{etype:?}: {}", bolt.ne());
            for h in &mesh.hanging {
                for k in 0..2 {
                    let led: f64 = h.hosts.iter().map(|&(n, w)| w * mesh.coords[n][k]).sum();
                    assert!((led - mesh.coords[h.node][k]).abs() < 1e-9);
                }
            }
            let ends = [bolt.conn[0], bolt.conn[bolt.conn.len() - 3]].map(|n| mesh.coords[n]);
            assert!((ends[0][0] - 1.1).abs() < 1e-9 && (ends[1][0] - 8.7).abs() < 1e-9);
        }
    }

    #[test]
    fn bolts_along_mesh_lines_and_out_of_the_ground() {
        let mesh = rectangle(4.0, 4.0, 4, 4, ElemType::Q4).unwrap();
        let kind = CrossingKind::Tieback { bonded: 2.0, bond_tag: "a_bond" };
        let along = add_crossing_bolt(&mesh, [0.0, 2.0], [4.0, 2.0], None, kind, "a").unwrap();
        along.validate().unwrap();
        let of = |tag: &str| along.blocks.iter().find(|b| b.tag.as_deref() == Some(tag)).unwrap();
        assert_eq!((of("a").etype, of("a").ne()), (ElemType::Tendon3, 1));
        assert_eq!(of("a_bond").ne(), 3);
        let out = add_crossing_bolt(&mesh, [3.0, 2.0], [6.0, 2.0], None, CrossingKind::Ends, "a");
        assert!(out.is_err());
        for bonded in [0.0, -1.0, f64::NAN] {
            let kind = CrossingKind::Tieback { bonded, bond_tag: "a_bond" };
            assert!(add_crossing_bolt(&mesh, [0.5, 2.5], [3.5, 1.5], None, kind, "a").is_err());
        }
        assert!(add_crossing_bolt(
            &mesh,
            [0.5, 2.5],
            [3.5, 1.5],
            Some(mesh.nn() + 10),
            CrossingKind::Ends,
            "bad_head",
        )
        .is_err());
        let tiny = CrossingKind::Tieback { bonded: 1e-12, bond_tag: "tiny_bond" };
        assert!(add_crossing_bolt(&mesh, [0.5, 2.5], [3.5, 1.5], None, tiny, "tiny").is_err());
    }
}
