//! Structural and interface element insertion (`add_beams`, `add_bar`, `add_embedded_bonded_bar`,
//! `insert_interface`).
//!
//! Fixes audited bugs:
//! - Preserves structural wall/pile edge sets and prior `:face1` / `:face2` interface sets under
//!   double-sided `insert_interface`.
//! - Keeps buried internal dead-end polyline tip nodes (e.g., sheet-pile toes inside a continuum
//!   layer) welded as hinged tips so the continuum below the pile tip is never torn apart.
//! - Uses true point-to-segment projection distance (with corner tangent averaging) when classifying
//!   continuum elements onto `InterfaceSide::Left` vs `InterfaceSide::Right`.
//! - Synchronizes exterior/region boundary `node_sets` and `edge_sets` when boundary-intersecting
//!   interface nodes are duplicated so roller/pin fixities and surface loads remain conforming.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_model::{ElementBlock, Mesh};

/// Add Timoshenko `BEAM2` elements along a named edge set.
pub fn add_beams(mesh: &Mesh, edge_set: &str, tag: &str) -> Result<Mesh> {
    let edges = mesh
        .edge_sets
        .get(edge_set)
        .ok_or_else(|| TensoLythError::Mesh(format!("add_beams: unknown edge_set '{edge_set}'")))?;
    let mut conn = Vec::with_capacity(edges.len() * 2);
    for e in edges {
        if e.len() == 3 {
            // Subdivide quadratic edge into two BEAM2 segments (corner -> mid -> corner).
            conn.extend_from_slice(&[e[0], e[2], e[2], e[1]]);
        } else {
            conn.extend_from_slice(&[e[0], e[1]]);
        }
    }
    let mut out = mesh.clone();
    out.blocks.push(ElementBlock::new(ElemType::Beam2, conn, None, Some(tag.to_string()))?);
    Ok(out)
}

/// Add `BAR2` elements along a named edge set, such as those of a geogrid. They stick to the ground
/// unless there are interfaces between them.
pub fn add_bars_along(mesh: &Mesh, edge_set: &str, tag: &str) -> Result<Mesh> {
    let mut out = add_beams(mesh, edge_set, tag)?;
    if let Some(block) = out.blocks.last_mut() {
        block.etype = ElemType::Bar2;
    }
    Ok(out)
}

/// Add a single 2-node `BAR2` (end-anchored bolt/anchor) between `head_node` and `anchor_node`.
pub fn add_bar(mesh: &Mesh, head_node: usize, anchor_node: usize, tag: &str) -> Result<Mesh> {
    if head_node >= mesh.nn() || anchor_node >= mesh.nn() || head_node == anchor_node {
        return Err(TensoLythError::Mesh("add_bar: invalid or identical node indices".into()));
    }
    let mut out = mesh.clone();
    out.blocks.push(ElementBlock::new(
        ElemType::Bar2,
        vec![head_node, anchor_node],
        None,
        Some(tag.to_string()),
    )?);
    Ok(out)
}

/// Add embedded bonded bar (`BOND4`) along an edge set, appending colocated scalar-slip nodes
/// and keeping `node_sets["all"]` synchronized.
pub fn add_embedded_bonded_bar(mesh: &Mesh, edge_set: &str, tag: &str) -> Result<Mesh> {
    let edges = mesh.edge_sets.get(edge_set).ok_or_else(|| {
        TensoLythError::Mesh(format!("add_embedded_bonded_bar: unknown edge_set '{edge_set}'"))
    })?;
    let mut out = mesh.clone();
    let mut host_to_slip: HashMap<usize, usize> = HashMap::new();
    let mut conn = Vec::new();

    let mut get_slip = |host: usize, coords: &mut Vec<[f64; 2]>| -> usize {
        *host_to_slip.entry(host).or_insert_with(|| {
            let id = coords.len();
            coords.push(coords[host]);
            id
        })
    };

    for e in edges {
        let segs: Vec<(usize, usize)> =
            if e.len() == 3 { vec![(e[0], e[2]), (e[2], e[1])] } else { vec![(e[0], e[1])] };
        for (h0, h1) in segs {
            let s0 = get_slip(h0, &mut out.coords);
            let s1 = get_slip(h1, &mut out.coords);
            conn.extend_from_slice(&[h0, h1, s0, s1]);
        }
    }
    out.blocks.push(ElementBlock::new(ElemType::Bond4, conn, None, Some(tag.to_string()))?);
    out.node_sets.insert("all".into(), (0..out.coords.len()).collect());
    Ok(out)
}

/// Add an unbonded tieback tendon (`TENDON3`) connecting `head_node` (on a wall/face) to
/// the bonded-tail anchor node `(tail_host_node, tail_slip_node)` in series.
pub fn add_unbonded_tendon(
    mesh: &Mesh,
    head_node: usize,
    tail_host_node: usize,
    tail_slip_node: usize,
    tag: &str,
) -> Result<Mesh> {
    if head_node >= mesh.nn()
        || tail_host_node >= mesh.nn()
        || tail_slip_node >= mesh.nn()
        || head_node == tail_host_node
    {
        return Err(TensoLythError::Mesh("add_unbonded_tendon: invalid node indices".into()));
    }
    let mut out = mesh.clone();
    out.blocks.push(ElementBlock::new(
        ElemType::Tendon3,
        vec![head_node, tail_host_node, tail_slip_node],
        None,
        Some(tag.to_string()),
    )?);
    Ok(out)
}

/// Join bolt and tendon blocks of the same type and tag. Forces are stored per tag, so a tag must not
/// be spread over several blocks.
pub fn merge_bolt_blocks(mesh: &mut Mesh) {
    let mut merged: Vec<ElementBlock> = Vec::with_capacity(mesh.blocks.len());
    for block in std::mem::take(&mut mesh.blocks) {
        let joins = matches!(block.etype, ElemType::Bar2 | ElemType::Bond4 | ElemType::Tendon3);
        let same = |b: &&mut ElementBlock| b.etype == block.etype && b.tag == block.tag;
        match merged.iter_mut().find(|b| joins && same(b)) {
            Some(first) => first.conn.extend(block.conn),
            None => merged.push(block),
        }
    }
    mesh.blocks = merged;
}

/// Side of a named edge set on which to duplicate nodes for `insert_interface`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InterfaceSide {
    Left,
    Right,
}

/// Extract the boundary sub-edges of a continuum element as `Vec<Vec<usize>>` (`[c0, c1]` or `[c0, c1, mid]`).
pub(crate) fn continuum_elem_edges(etype: ElemType, el: &[usize]) -> Vec<Vec<usize>> {
    match etype {
        ElemType::T3 => vec![vec![el[0], el[1]], vec![el[1], el[2]], vec![el[2], el[0]]],
        ElemType::T6 => {
            vec![vec![el[0], el[1], el[3]], vec![el[1], el[2], el[4]], vec![el[2], el[0], el[5]]]
        }
        ElemType::Q4 => {
            vec![vec![el[0], el[1]], vec![el[1], el[2]], vec![el[2], el[3]], vec![el[3], el[0]]]
        }
        ElemType::Q8 => vec![
            vec![el[0], el[1], el[4]],
            vec![el[1], el[2], el[5]],
            vec![el[2], el[3], el[6]],
            vec![el[3], el[0], el[7]],
        ],
        _ => Vec::new(),
    }
}

/// Identify all nodes lying on true exterior continuum boundaries (`count == 1`, excluding
/// already-split internal interface faces).
fn collect_exterior_nodes(
    mesh: &Mesh,
    split_edge_keys: &HashSet<(usize, usize)>,
) -> HashSet<usize> {
    let mut internal_iface_edges: HashSet<(usize, usize)> = split_edge_keys.clone();
    for (_, b) in mesh.structural_blocks() {
        if b.is_interface() {
            let n_face = if b.etype == ElemType::Iface6 { 3 } else { 2 };
            for e in 0..b.ne() {
                let el = b.elem(e);
                for base in [0usize, n_face] {
                    let u = el[base];
                    let v = el[base + 1];
                    let k = if u < v { (u, v) } else { (v, u) };
                    internal_iface_edges.insert(k);
                }
            }
        }
    }

    // key = (min(c0, c1), max(c0, c1)) -> (count, sample_nodes)
    let mut edge_info: HashMap<(usize, usize), (usize, Vec<usize>)> = HashMap::new();
    for (_, b) in mesh.continuum_blocks() {
        for e in 0..b.ne() {
            for sub in continuum_elem_edges(b.etype, b.elem(e)) {
                let key = if sub[0] < sub[1] { (sub[0], sub[1]) } else { (sub[1], sub[0]) };
                edge_info.entry(key).and_modify(|entry| entry.0 += 1).or_insert((1, sub));
            }
        }
    }

    let mut nodes = HashSet::new();
    for (key, (count, sub)) in edge_info {
        if count == 1 && !internal_iface_edges.contains(&key) {
            for nid in sub {
                nodes.insert(nid);
            }
        }
    }
    nodes
}

/// Insert zero-thickness Goodman / unilateral contact interface (`IFACE4` or `IFACE6`)
/// along `edge_set`, duplicating nodes on `side`.
pub fn insert_interface(
    mesh: &Mesh,
    edge_set: &str,
    tag: &str,
    side: InterfaceSide,
) -> Result<Mesh> {
    let edges = mesh
        .edge_sets
        .get(edge_set)
        .ok_or_else(|| {
            TensoLythError::Mesh(format!("insert_interface: unknown edge_set '{edge_set}'"))
        })?
        .clone();
    if edges.is_empty() {
        return Err(TensoLythError::Mesh(format!(
            "insert_interface: edge_set '{edge_set}' is empty"
        )));
    }
    let is_quad = edges[0].len() == 3;
    let mut out = mesh.clone();

    // Collect all nodes lying on the split line and count corner-endpoint valence along `edges`.
    let mut line_nodes: HashSet<usize> = HashSet::new();
    let mut corner_degree: HashMap<usize, usize> = HashMap::new();
    let mut split_edge_keys: HashSet<(usize, usize)> = HashSet::with_capacity(edges.len());
    for e in &edges {
        for &n in e {
            line_nodes.insert(n);
        }
        *corner_degree.entry(e[0]).or_insert(0) += 1;
        *corner_degree.entry(e[1]).or_insert(0) += 1;
        let k = if e[0] < e[1] { (e[0], e[1]) } else { (e[1], e[0]) };
        split_edge_keys.insert(k);
    }

    // Buried dead-end tip nodes (degree-1 open-polyline endpoints that are not on the exterior)
    // stay welded so the continuum below a buried pile/wall toe is never torn open. This includes
    // a toe resting on a layer or excavation line, where the soil is still continuous.
    let exterior_nodes = collect_exterior_nodes(&out, &split_edge_keys);

    let mut seg_dirs: Vec<([f64; 2], [f64; 2])> = Vec::with_capacity(edges.len());
    for e in &edges {
        seg_dirs.push((out.coords[e[0]], out.coords[e[1]]));
    }

    // Duplicate line nodes for the chosen side (keeping buried dead-end tips welded).
    let mut orig_to_copy: HashMap<usize, usize> = HashMap::new();
    let mut sorted_line_nodes: Vec<usize> = line_nodes.iter().copied().collect();
    sorted_line_nodes.sort_unstable();
    for &nid in &sorted_line_nodes {
        let is_buried_tip = corner_degree.get(&nid) == Some(&1) && !exterior_nodes.contains(&nid);
        if is_buried_tip {
            orig_to_copy.insert(nid, nid);
        } else {
            let copy_id = out.coords.len();
            out.coords.push(out.coords[nid]);
            orig_to_copy.insert(nid, copy_id);
        }
    }

    // Track non-split continuum edges whose endpoint(s) were remapped on `side`, so exterior
    // boundary `edge_sets` (e.g., `top`, `bottom`, `left`, `right`, `boundary`) stay conforming.
    // Maps old undirected corner key `(min(u,v), max(u,v))` -> `(old_u, old_v, new_sub_edge)`.
    let mut remapped_non_split_edges: HashMap<(usize, usize), (usize, usize, Vec<usize>)> =
        HashMap::new();

    // Reassign continuum elements on `side` of the edge set to use the duplicated nodes.
    for block in &mut out.blocks {
        if !block.is_continuum() {
            continue;
        }
        let etype = block.etype;
        let nen = block.nen();
        let n_elems = ElementBlock::ne(block);
        for e in 0..n_elems {
            let slice = &mut block.conn[e * nen..(e + 1) * nen];
            if !slice.iter().any(|n| orig_to_copy.get(n).is_some_and(|&c| c != *n)) {
                continue;
            }
            // Centroid of the element.
            let mut cx = 0.0;
            let mut cy = 0.0;
            for &nid in slice.iter() {
                cx += out.coords[nid][0];
                cy += out.coords[nid][1];
            }
            cx /= nen as f64;
            cy /= nen as f64;

            // True point-to-segment projection distance (with corner tangent averaging on ties).
            let mut best_d2 = f64::INFINITY;
            let mut accum_tx = 0.0_f64;
            let mut accum_ty = 0.0_f64;
            let mut ref_a = [0.0_f64; 2];

            for &(a, b) in &seg_dirs {
                let abx = b[0] - a[0];
                let aby = b[1] - a[1];
                let ab2 = (abx * abx + aby * aby).max(1e-30);
                let ab_len = ab2.sqrt();
                let t = (((cx - a[0]) * abx + (cy - a[1]) * aby) / ab2).clamp(0.0, 1.0);
                let px = a[0] + t * abx;
                let py = a[1] + t * aby;
                let d2 = (cx - px).powi(2) + (cy - py).powi(2);
                let tie_tol = 1e-10 * ab2;

                if d2 + tie_tol < best_d2 {
                    best_d2 = d2;
                    accum_tx = abx / ab_len;
                    accum_ty = aby / ab_len;
                    ref_a = [px, py];
                } else if (d2 - best_d2).abs() <= tie_tol {
                    accum_tx += abx / ab_len;
                    accum_ty += aby / ab_len;
                }
            }
            let best_cross = accum_tx * (cy - ref_a[1]) - accum_ty * (cx - ref_a[0]);
            let on_target_side = match side {
                InterfaceSide::Left => best_cross > 0.0,
                InterfaceSide::Right => best_cross < 0.0,
            };
            if on_target_side {
                let old_edges = continuum_elem_edges(etype, slice);
                for nid in slice.iter_mut() {
                    if let Some(&copy) = orig_to_copy.get(nid) {
                        *nid = copy;
                    }
                }
                let new_edges = continuum_elem_edges(etype, slice);
                for (old_sub, new_sub) in old_edges.into_iter().zip(new_edges) {
                    if old_sub != new_sub {
                        let key = if old_sub[0] < old_sub[1] {
                            (old_sub[0], old_sub[1])
                        } else {
                            (old_sub[1], old_sub[0])
                        };
                        if !split_edge_keys.contains(&key) {
                            remapped_non_split_edges.insert(key, (old_sub[0], old_sub[1], new_sub));
                        }
                    }
                }
            }
        }
    }

    // Faces of earlier interfaces that rest on this ground follow it. Those along a beam stay on it.
    let beams: HashSet<(usize, usize)> = out
        .blocks
        .iter()
        .filter(|b| b.etype == ElemType::Beam2)
        .flat_map(|b| b.conn.chunks(2).map(|el| (el[0].min(el[1]), el[0].max(el[1]))))
        .collect();
    let follow = |edge: &mut [usize]| {
        let end = if edge.len() == 3 { edge[2] } else { edge[1] };
        let on_beam = beams.contains(&(edge[0].min(end), edge[0].max(end)));
        let key = (edge[0].min(edge[1]), edge[0].max(edge[1]));
        if let Some((u, _, new)) = remapped_non_split_edges.get(&key).filter(|_| !on_beam) {
            let turned = edge[0] != *u;
            edge.copy_from_slice(new);
            if turned {
                edge.swap(0, 1);
            }
        }
    };
    for b in out.blocks.iter_mut().filter(|b| b.is_interface()) {
        let half = b.nen() / 2;
        b.conn.chunks_mut(half).for_each(follow);
    }
    for (name, edges) in &mut out.edge_sets {
        if name.ends_with(":face1") || name.ends_with(":face2") {
            edges.iter_mut().for_each(|e| follow(e));
            let nodes: BTreeSet<usize> = edges.iter().flatten().copied().collect();
            out.node_sets.insert(name.clone(), nodes.into_iter().collect());
        }
    }

    // Build IFACE4 or IFACE6 connectivity:
    // IFACE4: [f1_0, f1_1, f2_0, f2_1]
    // IFACE6: [f1_0, f1_1, f1_m, f2_0, f2_1, f2_m]
    // Note: `structural::assemble_interface` defines `n_unit` as 90-deg CCW (to the Left) of
    // `f1_0 -> f1_1` and measures opening `gap_n = (u_f2 - u_f1) . n_unit`. Thus on `InterfaceSide::Right`,
    // we reverse segment endpoints `(b -> a)` so `n_unit` always points FROM `face1` TOWARD `face2`!
    let mut iface_conn = Vec::new();
    let mut face1_edges = Vec::with_capacity(edges.len());
    let mut face2_edges = Vec::with_capacity(edges.len());

    for e in &edges {
        if is_quad {
            let (a, b, m) = match side {
                InterfaceSide::Left => (e[0], e[1], e[2]),
                InterfaceSide::Right => (e[1], e[0], e[2]),
            };
            let (ca, cb, cm) = (orig_to_copy[&a], orig_to_copy[&b], orig_to_copy[&m]);
            iface_conn.extend_from_slice(&[a, b, m, ca, cb, cm]);
            face1_edges.push(vec![a, b, m]);
            face2_edges.push(vec![ca, cb, cm]);
        } else {
            let (a, b) = match side {
                InterfaceSide::Left => (e[0], e[1]),
                InterfaceSide::Right => (e[1], e[0]),
            };
            let (ca, cb) = (orig_to_copy[&a], orig_to_copy[&b]);
            iface_conn.extend_from_slice(&[a, b, ca, cb]);
            face1_edges.push(vec![a, b]);
            face2_edges.push(vec![ca, cb]);
        }
    }

    let iface_etype = if is_quad { ElemType::Iface6 } else { ElemType::Iface4 };
    out.blocks.push(ElementBlock::new(iface_etype, iface_conn, None, Some(tag.to_string()))?);

    // Protected structural/interface set names that must NOT be mutated by boundary synchronization.
    let mut protected_sets: HashSet<String> = HashSet::new();
    protected_sets.insert(edge_set.to_string());
    for b in &out.blocks {
        if !b.is_continuum() {
            if let Some(ref t) = b.tag {
                protected_sets.insert(t.clone());
            }
        }
    }
    let is_protected = |name: &str| -> bool {
        name == "all"
            || protected_sets.contains(name)
            || name.contains(":face1")
            || name.contains(":face2")
            || name.starts_with("__bolt_")
    };

    // Update non-protected exterior/region boundary `edge_sets` whose owning element was remapped.
    for (set_name, set_edges) in &mut out.edge_sets {
        if is_protected(set_name) {
            continue;
        }
        for edge in set_edges.iter_mut() {
            let key = if edge[0] < edge[1] { (edge[0], edge[1]) } else { (edge[1], edge[0]) };
            if let Some((ref_u, ref_v, new_sub)) = remapped_non_split_edges.get(&key) {
                if edge[0] == *ref_u && edge[1] == *ref_v {
                    *edge = new_sub.clone();
                } else {
                    // Preserve reversed winding if the edge set stored `v -> u`.
                    let mut rev = new_sub.clone();
                    rev.swap(0, 1);
                    *edge = rev;
                }
            }
        }
    }

    // Propagate duplicated boundary nodes into non-protected `node_sets` (e.g., `left`, `right`,
    // `top`, `bottom`, `boundary`) so fixities/rollers/head BCs remain active on both sides.
    // Where both faces of a wall come apart from the ground, its own node stays in the sets, so
    // that a wall standing on the base of the model does not lose its support.
    let mut standing_nodes: HashSet<usize> = HashSet::new();
    let of_structures =
        out.blocks.iter().filter(|b| matches!(b.etype, ElemType::Beam2 | ElemType::Bar2));
    for b in out.continuum_blocks().map(|(_, b)| b).chain(of_structures) {
        standing_nodes.extend(&b.conn);
    }
    for (set_name, set_nodes) in &mut out.node_sets {
        if is_protected(set_name) {
            continue;
        }
        let mut additions = Vec::new();
        for &nid in set_nodes.iter() {
            if let Some(&copy_id) = orig_to_copy.get(&nid) {
                if copy_id != nid && standing_nodes.contains(&copy_id) {
                    additions.push(copy_id);
                }
            }
        }
        if !additions.is_empty() {
            set_nodes.retain(|n| standing_nodes.contains(n));
            set_nodes.extend(additions);
            set_nodes.sort_unstable();
            set_nodes.dedup();
        }
    }

    // Record explicit face1/face2 edge and node sets WITHOUT clobbering `edge_set` or prior `:face1` sets!
    let mut f1_nodes: Vec<usize> = face1_edges.iter().flat_map(|e| e.iter().copied()).collect();
    f1_nodes.sort_unstable();
    f1_nodes.dedup();
    let mut f2_nodes: Vec<usize> = face2_edges.iter().flat_map(|e| e.iter().copied()).collect();
    f2_nodes.sort_unstable();
    f2_nodes.dedup();

    out.edge_sets.insert(format!("{tag}:face1"), face1_edges);
    out.edge_sets.insert(format!("{tag}:face2"), face2_edges);
    out.node_sets.insert(format!("{tag}:face1"), f1_nodes);
    out.node_sets.insert(format!("{tag}:face2"), f2_nodes);
    out.node_sets.insert("all".into(), (0..out.coords.len()).collect());

    Ok(out)
}

/// Insert one interface along several connected edge sets, given as `(edge_set, tag)`, with a block
/// for each tag. Unlike separate `insert_interface` calls, the faces also come apart where one edge
/// set meets the next.
pub fn insert_joined_interface(
    mesh: &Mesh,
    parts: &[(&str, &str)],
    side: InterfaceSide,
) -> Result<Mesh> {
    const JOINED: &str = "__joined";
    let mut joined = mesh.clone();
    let mut edges: Vec<Vec<usize>> = Vec::new();
    let mut counts = Vec::with_capacity(parts.len());
    for (set, _) in parts {
        let part = mesh.edge_sets.get(*set).ok_or_else(|| {
            TensoLythError::Mesh(format!("insert_joined_interface: unknown edge_set '{set}'"))
        })?;
        counts.push(part.len());
        edges.extend_from_slice(part);
    }
    joined.edge_sets.insert(JOINED.into(), edges);

    let mut out = insert_interface(&joined, JOINED, JOINED, side)?;
    out.edge_sets.remove(JOINED);
    let faces = [1, 2].map(|f| {
        let set = format!("{JOINED}:face{f}");
        out.node_sets.remove(&set);
        out.edge_sets.remove(&set).unwrap_or_default()
    });
    let Some(whole) = out.blocks.pop() else {
        return Ok(out);
    };
    let mut start = 0;
    for ((_, tag), count) in parts.iter().zip(counts) {
        let range = start..start + count;
        start += count;
        let conn = whole.conn[range.start * whole.nen()..range.end * whole.nen()].to_vec();
        let block = ElementBlock::new(whole.etype, conn, None, Some(tag.to_string()))?;
        out.blocks.push(block);
        for (f, all) in faces.iter().enumerate() {
            let own = all[range.clone()].to_vec();
            let mut nodes: Vec<usize> = own.iter().flatten().copied().collect();
            nodes.sort_unstable();
            nodes.dedup();
            out.node_sets.insert(format!("{tag}:face{}", f + 1), nodes);
            out.edge_sets.insert(format!("{tag}:face{}", f + 1), own);
        }
    }
    Ok(out)
}

/// Put the first faces of an interface on the edges `held`, those of the structure it lies along,
/// if it was inserted along `ground`, the same edges on nodes of the ground.
pub fn hold_interface(mesh: &mut Mesh, tag: &str, ground: &[Vec<usize>], held: &[Vec<usize>]) {
    let of_ground = ground.iter().flatten().copied();
    let mut onto: HashMap<usize, usize> = of_ground.zip(held.iter().flatten().copied()).collect();
    onto.retain(|from, to| from != to);
    if onto.is_empty() {
        return;
    }
    let shift = |n: &mut usize| *n = onto.get(n).copied().unwrap_or(*n);
    let own = |b: &&mut ElementBlock| b.is_interface() && b.tag.as_deref() == Some(tag);
    for b in mesh.blocks.iter_mut().filter(own) {
        let half = b.nen() / 2;
        b.conn.chunks_mut(half).step_by(2).flatten().for_each(shift);
    }
    let face = format!("{tag}:face1");
    if let Some(edges) = mesh.edge_sets.get_mut(&face) {
        edges.iter_mut().flatten().for_each(shift);
        let nodes: BTreeSet<usize> = edges.iter().flatten().copied().collect();
        mesh.node_sets.insert(face, nodes.into_iter().collect());
    }
}

/// Summary of node/edge sets for convenience.
pub fn list_sets(mesh: &Mesh) -> BTreeMap<String, usize> {
    mesh.node_sets.iter().map(|(k, v)| (k.clone(), v.len())).collect()
}
