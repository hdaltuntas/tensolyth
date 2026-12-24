//! Rock joints and other contacts between ground and ground.
//!
//! All joints are opened together. Around each node on a joint, the elements that stay connected
//! without crossing a joint form one group, and every group gets its own node. So blocks come apart
//! where joints cross or meet, while the ground around a buried joint tip stays whole.

use crate::structures::continuum_elem_edges;
use std::collections::{BTreeMap, HashMap, HashSet};
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_model::{ElementBlock, Mesh};

type Key = (usize, usize);

fn key(edge: &[usize]) -> Key {
    (edge[0].min(edge[1]), edge[0].max(edge[1]))
}

fn group_of(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Insert interface elements along edge sets, given as `(edge_set, tag)`, with ground on both
/// sides. Existing walls and linings that a joint crosses stay in one piece, so insert them first.
pub fn insert_joints(mesh: &Mesh, joints: &[(&str, &str)]) -> Result<Mesh> {
    let mut elements_at: HashMap<Key, Vec<(usize, usize)>> = HashMap::new();
    for (bi, b) in mesh.continuum_blocks() {
        for e in 0..b.ne() {
            for edge in continuum_elem_edges(b.etype, b.elem(e)) {
                elements_at.entry(key(&edge)).or_default().push((bi, e));
            }
        }
    }

    // An edge shared by several joints belongs to the first one.
    let mut open: HashSet<Key> = HashSet::new();
    let mut lines: Vec<(&str, &str, Vec<Vec<usize>>)> = Vec::new();
    for &(set, tag) in joints {
        let edges = mesh.edge_sets.get(set).ok_or_else(|| {
            TensoLythError::Mesh(format!("insert_joints: unknown edge_set '{set}'"))
        })?;
        if edges.iter().any(|e| elements_at.get(&key(e)).map_or(0, Vec::len) != 2) {
            return Err(TensoLythError::Mesh(format!(
                "joint '{set}' must have ground on both sides over its whole length"
            )));
        }
        let own = edges.iter().filter(|e| open.insert(key(e))).cloned().collect();
        lines.push((set, tag, own));
    }

    let mut around: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for n in lines.iter().flat_map(|(_, _, edges)| edges).flatten() {
        around.entry(*n).or_default();
    }
    for (bi, b) in mesh.continuum_blocks() {
        for e in 0..b.ne() {
            for n in b.elem(e) {
                if let Some(elements) = around.get_mut(n) {
                    elements.push((bi, e));
                }
            }
        }
    }

    let mut out = mesh.clone();
    // Node that replaces a joint node in an element, and all copies of each node.
    let mut own_node: HashMap<(usize, usize, usize), usize> = HashMap::new();
    let mut copies: HashMap<usize, Vec<usize>> = HashMap::new();
    for (&node, elements) in &around {
        let mut parent: Vec<usize> = (0..elements.len()).collect();
        let mut first_at: HashMap<Key, usize> = HashMap::new();
        for (i, &(bi, e)) in elements.iter().enumerate() {
            let b = &mesh.blocks[bi];
            for edge in continuum_elem_edges(b.etype, b.elem(e)) {
                if !edge.contains(&node) || open.contains(&key(&edge)) {
                    continue;
                }
                let j = *first_at.entry(key(&edge)).or_insert(i);
                let (a, b) = (group_of(&mut parent, i), group_of(&mut parent, j));
                parent[a.max(b)] = a.min(b);
            }
        }
        // The first group keeps the node.
        let mut node_of: HashMap<usize, usize> = HashMap::from([(0, node)]);
        for (i, &(bi, e)) in elements.iter().enumerate() {
            let group = group_of(&mut parent, i);
            let id = *node_of.entry(group).or_insert_with(|| {
                out.coords.push(mesh.coords[node]);
                copies.entry(node).or_default().push(out.coords.len() - 1);
                out.coords.len() - 1
            });
            own_node.insert((bi, e, node), id);
        }
    }
    let in_element = |(bi, e): (usize, usize), nodes: &[usize]| -> Vec<usize> {
        let own = |n: &usize| own_node.get(&(bi, e, *n)).copied().unwrap_or(*n);
        nodes.iter().map(own).collect()
    };

    let mut beams: HashSet<Key> = HashSet::new();
    let mut kept_sets: HashSet<&str> = HashSet::new();
    for (_, b) in mesh.structural_blocks().filter(|(_, b)| !b.is_interface()) {
        kept_sets.extend(b.tag.as_deref());
        if b.etype == ElemType::Beam2 {
            beams.extend(b.conn.chunks(2).map(key));
        }
    }
    // Beams run on through a joint, and so does the interface face they lie on. Other edges follow
    // the ground beside them.
    let moved = |edge: &[usize]| -> Vec<usize> {
        let on_beam = beams.contains(&key(edge))
            || (edge.len() == 3 && beams.contains(&key(&[edge[0], edge[2]])));
        match elements_at.get(&key(edge)) {
            Some(beside) if !on_beam => in_element(beside[0], edge),
            _ => edge.to_vec(),
        }
    };
    for (bi, block) in out.blocks.iter_mut().enumerate() {
        let nen = block.nen();
        if block.is_continuum() {
            for (e, el) in block.conn.chunks_mut(nen).enumerate() {
                let new = in_element((bi, e), el);
                el.copy_from_slice(&new);
            }
        } else if block.is_interface() {
            for face in block.conn.chunks_mut(nen / 2) {
                let new = moved(face);
                face.copy_from_slice(&new);
            }
        }
    }
    for (name, edges) in &mut out.edge_sets {
        if !kept_sets.contains(name.as_str()) {
            edges.iter_mut().for_each(|e| *e = moved(e));
        }
    }
    for (name, nodes) in &mut out.node_sets {
        // Bolts end on one node.
        if kept_sets.contains(name.as_str()) || name.starts_with("__") {
            continue;
        }
        let added: Vec<usize> = nodes.iter().filter_map(|n| copies.get(n)).flatten().copied().collect();
        nodes.extend(added);
        nodes.sort_unstable();
        nodes.dedup();
    }

    for (set, tag, edges) in lines {
        let Some(first) = edges.first() else { continue };
        let etype = if first.len() == 3 {
            ElemType::Iface6
        } else {
            ElemType::Iface4
        };
        // The normal of an interface points to the left of its first face, to the second face.
        let mut faces: [Vec<Vec<usize>>; 2] = Default::default();
        for edge in &edges {
            let beside = &elements_at[&key(edge)];
            let (a, b) = (mesh.coords[edge[0]], mesh.coords[edge[1]]);
            let el = mesh.blocks[beside[0].0].elem(beside[0].1);
            let side = |n: &usize| {
                let p = mesh.coords[*n];
                (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
            };
            let first_is_left = el.iter().map(side).sum::<f64>() > 0.0;
            let (left, right) = if first_is_left {
                (beside[0], beside[1])
            } else {
                (beside[1], beside[0])
            };
            faces[0].push(in_element(right, edge));
            faces[1].push(in_element(left, edge));
        }
        let conn = faces[0].iter().zip(&faces[1]).flat_map(|(r, l)| [r, l]).flatten().copied();
        let block = ElementBlock::new(etype, conn.collect(), None, Some(tag.to_string()))?;
        out.blocks.push(block);
        for (i, face) in faces.into_iter().enumerate() {
            let name = format!("{tag}:face{}", i + 1);
            let mut nodes: Vec<usize> = face.iter().flatten().copied().collect();
            nodes.sort_unstable();
            nodes.dedup();
            out.node_sets.insert(name.clone(), nodes);
            if i == 0 {
                out.edge_sets.insert(set.to_string(), face.clone());
            }
            out.edge_sets.insert(name, face);
        }
    }
    out.node_sets.insert("all".into(), (0..out.coords.len()).collect());
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{add_beams, insert_interface, unstructured_mesh, Domain, InterfaceSide};

    fn block_with(lines: &[(&str, [[f64; 2]; 2])]) -> Mesh {
        let mut d = Domain::new();
        let outline = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let sides = ["bottom", "right", "top", "left"].map(|s| Some(s.to_string()));
        d.add_polygon(outline, 1, false, None, sides.into());
        for (name, ends) in lines {
            d.add_line(ends.to_vec(), *name);
        }
        unstructured_mesh(&d, 2.0, ElemType::T6).unwrap()
    }

    fn nodes_at(mesh: &Mesh, p: [f64; 2]) -> usize {
        let at = |c: &&[f64; 2]| (c[0] - p[0]).hypot(c[1] - p[1]) < 1e-9;
        mesh.coords.iter().filter(at).count()
    }

    /// Number of pieces the ground consists of.
    fn pieces(mesh: &Mesh) -> usize {
        let mut parent: Vec<usize> = (0..mesh.nn()).collect();
        let mut used = HashSet::new();
        for (_, b) in mesh.continuum_blocks() {
            for el in b.conn.chunks(b.nen()) {
                for &n in el {
                    used.insert(n);
                    let (a, b) = (group_of(&mut parent, el[0]), group_of(&mut parent, n));
                    parent[a.max(b)] = a.min(b);
                }
            }
        }
        let roots: HashSet<usize> = used.iter().map(|&n| group_of(&mut parent, n)).collect();
        roots.len()
    }

    #[test]
    fn crossing_joints_free_all_four_blocks() {
        let lines = [("a", [[0.0, 4.0], [10.0, 6.0]]), ("b", [[5.0, 0.0], [5.0, 10.0]])];
        let mesh = insert_joints(&block_with(&lines), &[("a", "a"), ("b", "b")]).unwrap();
        assert_eq!(pieces(&mesh), 4);
        assert_eq!(nodes_at(&mesh, [5.0, 5.0]), 4);
        // Both nodes on the outside belong to the sides.
        assert_eq!(nodes_at(&mesh, [5.0, 0.0]), 2);
        let on_joint = |n: &&usize| (mesh.coords[**n][0] - 5.0).abs() < 1e-9;
        assert_eq!(mesh.node_sets["bottom"].iter().filter(on_joint).count(), 2);
        for edge in mesh.edge_sets["bottom"].iter().chain(&mesh.edge_sets["top"]) {
            let owned = mesh.continuum_blocks().any(|(_, b)| {
                b.conn.chunks(b.nen()).any(|el| edge.iter().all(|n| el.contains(n)))
            });
            assert!(owned, "loads must act on the ground");
        }
    }

    #[test]
    fn a_joint_ending_on_another_frees_the_wedge() {
        let lines = [("a", [[0.0, 2.0], [10.0, 8.0]]), ("b", [[5.0, 5.0], [5.0, 10.0]])];
        let mesh = insert_joints(&block_with(&lines), &[("a", "a"), ("b", "b")]).unwrap();
        assert_eq!(pieces(&mesh), 3);
        assert_eq!(nodes_at(&mesh, [5.0, 5.0]), 3);
    }

    #[test]
    fn ground_around_a_buried_tip_stays_whole() {
        let lines = [("a", [[3.0, 5.0], [10.0, 5.0]])];
        let mesh = insert_joints(&block_with(&lines), &[("a", "a")]).unwrap();
        assert_eq!(pieces(&mesh), 1);
        assert_eq!(nodes_at(&mesh, [3.0, 5.0]), 1);
        let joint = mesh.blocks.last().unwrap();
        for el in joint.conn.chunks(6) {
            let (f1, f2) = el.split_at(3);
            assert!(f1.iter().zip(f2).all(|(&a, &b)| mesh.coords[a] == mesh.coords[b]));
        }
    }

    #[test]
    fn a_wall_crossed_by_a_joint_stays_in_one_piece() {
        let lines = [("wall", [[5.0, 10.0], [5.0, 2.0]]), ("a", [[0.0, 6.0], [10.0, 6.0]])];
        let mesh = add_beams(&block_with(&lines), "wall", "wall").unwrap();
        let mesh = insert_interface(&mesh, "wall", "wall_ifL", InterfaceSide::Left).unwrap();
        let mesh = insert_interface(&mesh, "wall", "wall_ifR", InterfaceSide::Right).unwrap();
        let cut = insert_joints(&mesh, &[("a", "a")]).unwrap();
        // The wall node and two nodes of ground on either side of it.
        assert_eq!(nodes_at(&cut, [5.0, 6.0]), 5);
        let block = |m: &Mesh, tag: &str| {
            let mut found = m.blocks.iter().filter(|b| b.tag.as_deref() == Some(tag));
            found.next().unwrap().conn.clone()
        };
        assert_eq!(block(&cut, "wall"), block(&mesh, "wall"));
        let beam: HashSet<usize> = block(&cut, "wall").into_iter().collect();
        let ground: HashSet<usize> =
            cut.continuum_blocks().flat_map(|(_, b)| b.conn.clone()).collect();
        for tag in ["wall_ifL", "wall_ifR"] {
            for el in block(&cut, tag).chunks(6) {
                assert!(el[..3].iter().all(|n| beam.contains(n)));
                assert!(el[3..].iter().all(|n| ground.contains(n)));
            }
        }
    }

    #[test]
    fn a_joint_on_the_outside_is_refused() {
        let lines = [("a", [[0.0, 0.0], [10.0, 0.0]])];
        assert!(insert_joints(&block_with(&lines), &[("a", "a")]).is_err());
    }
}
