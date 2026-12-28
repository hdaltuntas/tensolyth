//! Mesh boundary topology helpers.

use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::ElemType;
use tensolyth_model::Mesh;

/// Extract all exterior boundary edges of continuum blocks, in the order of their nodes.
pub fn boundary_edges(mesh: &Mesh) -> Vec<Vec<usize>> {
    let mut counts: BTreeMap<(usize, usize), (Vec<usize>, usize)> = BTreeMap::new();
    for (_, b) in mesh.continuum_blocks() {
        for e in 0..b.ne() {
            let el = b.elem(e);
            let edges: Vec<Vec<usize>> = match b.etype {
                ElemType::T3 => vec![vec![el[0], el[1]], vec![el[1], el[2]], vec![el[2], el[0]]],
                ElemType::T6 => vec![
                    vec![el[0], el[1], el[3]],
                    vec![el[1], el[2], el[4]],
                    vec![el[2], el[0], el[5]],
                ],
                ElemType::Q4 => vec![
                    vec![el[0], el[1]],
                    vec![el[1], el[2]],
                    vec![el[2], el[3]],
                    vec![el[3], el[0]],
                ],
                ElemType::Q8 => vec![
                    vec![el[0], el[1], el[4]],
                    vec![el[1], el[2], el[5]],
                    vec![el[2], el[3], el[6]],
                    vec![el[3], el[0], el[7]],
                ],
                _ => continue,
            };
            for edge in edges {
                let key = if edge[0] < edge[1] { (edge[0], edge[1]) } else { (edge[1], edge[0]) };
                counts.entry(key).and_modify(|entry| entry.1 += 1).or_insert((edge, 1));
            }
        }
    }
    counts.into_values().filter_map(|(edge, c)| if c == 1 { Some(edge) } else { None }).collect()
}

/// Extract exterior boundary nodes of continuum blocks.
///
/// If `join_interfaces` is true, nodes belonging to paired interface faces are excluded from
/// being classified as exterior boundaries (useful for region-aware SPR).
pub fn boundary_nodes(mesh: &Mesh, join_interfaces: bool) -> BTreeSet<usize> {
    let mut iface_edges = BTreeSet::new();
    if join_interfaces {
        for (_, b) in mesh.structural_blocks() {
            if b.is_interface() {
                let half = b.nen() / 2;
                for el in b.conn.chunks(b.nen()) {
                    for face in el.chunks(half) {
                        let (a, c) = (face[0], face[1]);
                        iface_edges.insert(if a < c { (a, c) } else { (c, a) });
                    }
                }
            }
        }
    }
    let mut out = BTreeSet::new();
    for edge in boundary_edges(mesh) {
        let key = if edge[0] < edge[1] { (edge[0], edge[1]) } else { (edge[1], edge[0]) };
        if join_interfaces && iface_edges.contains(&key) {
            continue;
        }
        for n in edge {
            out.insert(n);
        }
    }
    out
}
