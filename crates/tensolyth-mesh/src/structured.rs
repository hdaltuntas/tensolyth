//! Structured mesh generators (T3, T6, Q4, Q8) and proximity-based mesh merging.

use std::collections::{BTreeMap, HashMap};
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_model::{ElementBlock, Mesh};

/// Generate a structured rectangular mesh on `[0, lx] x [0, ly]` (or `[x0, x0+lx] x [y0, y0+ly]`).
///
/// Edge and node sets created: `bottom`, `top`, `left`, `right`, `boundary`, `all`.
pub fn rectangle(lx: f64, ly: f64, nx: usize, ny: usize, etype: ElemType) -> Result<Mesh> {
    rectangle_at(0.0, 0.0, lx, ly, nx, ny, etype, 1)
}

#[allow(clippy::too_many_arguments)]
pub fn rectangle_at(
    x0: f64,
    y0: f64,
    lx: f64,
    ly: f64,
    nx: usize,
    ny: usize,
    etype: ElemType,
    region: i32,
) -> Result<Mesh> {
    if !x0.is_finite()
        || !y0.is_finite()
        || !lx.is_finite()
        || !ly.is_finite()
        || !(lx > 0.0 && ly > 0.0)
        || nx == 0
        || ny == 0
    {
        return Err(TensoLythError::Mesh(
            "rectangle requires finite lx > 0, ly > 0, nx >= 1, ny >= 1".into(),
        ));
    }
    match etype {
        ElemType::T3 | ElemType::Q4 => build_linear_rect(x0, y0, lx, ly, nx, ny, etype, region),
        ElemType::T6 | ElemType::Q8 => build_quad_rect(x0, y0, lx, ly, nx, ny, etype, region),
        _ => Err(TensoLythError::Mesh(format!(
            "rectangle requires continuum element type, got {etype:?}"
        ))),
    }
}

#[allow(clippy::too_many_arguments)]
fn build_linear_rect(
    x0: f64,
    y0: f64,
    lx: f64,
    ly: f64,
    nx: usize,
    ny: usize,
    etype: ElemType,
    region: i32,
) -> Result<Mesh> {
    let npx = nx + 1;
    let npy = ny + 1;
    let mut coords = Vec::with_capacity(npx * npy);
    for j in 0..npy {
        let y = y0 + ly * (j as f64) / (ny as f64);
        for i in 0..npx {
            let x = x0 + lx * (i as f64) / (nx as f64);
            coords.push([x, y]);
        }
    }
    let idx = |i: usize, j: usize| j * npx + i;
    let mut conn = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let n00 = idx(i, j);
            let n10 = idx(i + 1, j);
            let n11 = idx(i + 1, j + 1);
            let n01 = idx(i, j + 1);
            if etype == ElemType::Q4 {
                conn.extend_from_slice(&[n00, n10, n11, n01]);
            } else if (i + j) % 2 == 0 {
                conn.extend_from_slice(&[n00, n10, n11, n00, n11, n01]);
            } else {
                conn.extend_from_slice(&[n00, n10, n01, n10, n11, n01]);
            }
        }
    }
    let block = ElementBlock::new(etype, conn, Some(region), None)?;

    let mut edge_sets: BTreeMap<String, Vec<Vec<usize>>> = BTreeMap::new();
    let bottom: Vec<Vec<usize>> = (0..nx).map(|i| vec![idx(i, 0), idx(i + 1, 0)]).collect();
    let top: Vec<Vec<usize>> = (0..nx).map(|i| vec![idx(i + 1, ny), idx(i, ny)]).collect();
    let left: Vec<Vec<usize>> = (0..ny).map(|j| vec![idx(0, j + 1), idx(0, j)]).collect();
    let right: Vec<Vec<usize>> = (0..ny).map(|j| vec![idx(nx, j), idx(nx, j + 1)]).collect();
    let mut boundary = Vec::new();
    boundary.extend(bottom.iter().cloned());
    boundary.extend(right.iter().cloned());
    boundary.extend(top.iter().cloned());
    boundary.extend(left.iter().cloned());

    edge_sets.insert("bottom".into(), bottom);
    edge_sets.insert("top".into(), top);
    edge_sets.insert("left".into(), left);
    edge_sets.insert("right".into(), right);
    edge_sets.insert("boundary".into(), boundary);

    let mut node_sets = node_sets_from_edges(&edge_sets);
    node_sets.insert("all".into(), (0..coords.len()).collect());

    Ok(Mesh::new(coords, vec![block], node_sets, edge_sets))
}

#[allow(clippy::too_many_arguments)]
fn build_quad_rect(
    x0: f64,
    y0: f64,
    lx: f64,
    ly: f64,
    nx: usize,
    ny: usize,
    etype: ElemType,
    region: i32,
) -> Result<Mesh> {
    let gx = 2 * nx + 1;
    let gy = 2 * ny + 1;
    let mut grid_to_node: Vec<Option<usize>> = vec![None; gx * gy];
    let mut coords = Vec::new();
    let gidx = |i: usize, j: usize| j * gx + i;

    for j in 0..gy {
        let y = y0 + ly * (j as f64) / ((2 * ny) as f64);
        for i in 0..gx {
            // Q8 skips cell center nodes (odd, odd); T6 uses them on the diagonal.
            if etype == ElemType::Q8 && (i % 2 == 1) && (j % 2 == 1) {
                continue;
            }
            let x = x0 + lx * (i as f64) / ((2 * nx) as f64);
            let nid = coords.len();
            coords.push([x, y]);
            grid_to_node[gidx(i, j)] = Some(nid);
        }
    }
    let node = |i: usize, j: usize| grid_to_node[gidx(i, j)].unwrap();
    let mut conn = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let ix = 2 * i;
            let jy = 2 * j;
            let n00 = node(ix, jy);
            let n20 = node(ix + 2, jy);
            let n22 = node(ix + 2, jy + 2);
            let n02 = node(ix, jy + 2);
            let n10 = node(ix + 1, jy);
            let n21 = node(ix + 2, jy + 1);
            let n12 = node(ix + 1, jy + 2);
            let n01 = node(ix, jy + 1);
            if etype == ElemType::Q8 {
                conn.extend_from_slice(&[n00, n20, n22, n02, n10, n21, n12, n01]);
            } else {
                let n11 = node(ix + 1, jy + 1);
                if (i + j) % 2 == 0 {
                    // (n00, n20, n22) with midsides (n10, n21, n11)
                    // (n00, n22, n02) with midsides (n11, n12, n01)
                    conn.extend_from_slice(&[n00, n20, n22, n10, n21, n11]);
                    conn.extend_from_slice(&[n00, n22, n02, n11, n12, n01]);
                } else {
                    // (n00, n20, n02) with midsides (n10, n11, n01)
                    // (n20, n22, n02) with midsides (n21, n12, n11)
                    conn.extend_from_slice(&[n00, n20, n02, n10, n11, n01]);
                    conn.extend_from_slice(&[n20, n22, n02, n21, n12, n11]);
                }
            }
        }
    }
    let block = ElementBlock::new(etype, conn, Some(region), None)?;

    let mut edge_sets: BTreeMap<String, Vec<Vec<usize>>> = BTreeMap::new();
    let bottom: Vec<Vec<usize>> =
        (0..nx).map(|i| vec![node(2 * i, 0), node(2 * i + 2, 0), node(2 * i + 1, 0)]).collect();
    let top: Vec<Vec<usize>> = (0..nx)
        .map(|i| vec![node(2 * i + 2, 2 * ny), node(2 * i, 2 * ny), node(2 * i + 1, 2 * ny)])
        .collect();
    let left: Vec<Vec<usize>> =
        (0..ny).map(|j| vec![node(0, 2 * j + 2), node(0, 2 * j), node(0, 2 * j + 1)]).collect();
    let right: Vec<Vec<usize>> = (0..ny)
        .map(|j| vec![node(2 * nx, 2 * j), node(2 * nx, 2 * j + 2), node(2 * nx, 2 * j + 1)])
        .collect();
    let mut boundary = Vec::new();
    boundary.extend(bottom.iter().cloned());
    boundary.extend(right.iter().cloned());
    boundary.extend(top.iter().cloned());
    boundary.extend(left.iter().cloned());

    edge_sets.insert("bottom".into(), bottom);
    edge_sets.insert("top".into(), top);
    edge_sets.insert("left".into(), left);
    edge_sets.insert("right".into(), right);
    edge_sets.insert("boundary".into(), boundary);

    let mut node_sets = node_sets_from_edges(&edge_sets);
    node_sets.insert("all".into(), (0..coords.len()).collect());

    Ok(Mesh::new(coords, vec![block], node_sets, edge_sets))
}

pub(crate) fn node_sets_from_edges(
    edge_sets: &BTreeMap<String, Vec<Vec<usize>>>,
) -> BTreeMap<String, Vec<usize>> {
    let mut out = BTreeMap::new();
    for (k, edges) in edge_sets {
        let mut nodes: Vec<usize> = edges.iter().flat_map(|e| e.iter().copied()).collect();
        nodes.sort_unstable();
        nodes.dedup();
        out.insert(k.clone(), nodes);
    }
    out
}

/// Merge multiple meshes by welding coincident nodes within `tol` using a spatial hash
/// neighborhood search + Union-Find (fixes the half-integer grid-quantization seam bug).
pub fn merge_meshes(meshes: &[Mesh], tol: f64) -> Result<Mesh> {
    if meshes.is_empty() {
        return Err(TensoLythError::Mesh("cannot merge empty mesh list".into()));
    }
    if !tol.is_finite() || tol < 0.0 {
        return Err(TensoLythError::Mesh("merge_meshes requires finite tol >= 0".into()));
    }
    let mut all_coords = Vec::new();
    let mut offsets = Vec::with_capacity(meshes.len());
    for m in meshes {
        offsets.push(all_coords.len());
        all_coords.extend_from_slice(&m.coords);
    }
    let n = all_coords.len();
    let mut parent: Vec<usize> = (0..n).collect();

    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    fn union(p: &mut [usize], a: usize, b: usize) {
        let ra = find(p, a);
        let rb = find(p, b);
        if ra != rb {
            if ra < rb {
                p[rb] = ra;
            } else {
                p[ra] = rb;
            }
        }
    }

    // Translate relative to the bounding origin so large UTM coordinates do not overflow `i64`.
    let origin =
        all_coords.iter().fold([f64::INFINITY; 2], |[ox, oy], c| [ox.min(c[0]), oy.min(c[1])]);
    let ox = if origin[0].is_finite() { origin[0] } else { 0.0 };
    let oy = if origin[1].is_finite() { origin[1] } else { 0.0 };
    let span =
        all_coords.iter().fold(0.0_f64, |m, c| m.max((c[0] - ox).abs()).max((c[1] - oy).abs()));
    // Spatial hash with 3x3 cell neighborhood search avoids half-integer boundary artifacts.
    let cell = tol.max(1e-12).max(span / 1e15);
    let mut buckets: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    let tol2 = tol * tol;
    for (i, c) in all_coords.iter().enumerate() {
        let gx = ((c[0] - ox) / cell).floor() as i64;
        let gy = ((c[1] - oy) / cell).floor() as i64;
        for dx in -1_i64..=1 {
            for dy in -1_i64..=1 {
                if let (Some(kx), Some(ky)) = (gx.checked_add(dx), gy.checked_add(dy)) {
                    if let Some(list) = buckets.get(&(kx, ky)) {
                        for &j in list {
                            let ddx = c[0] - all_coords[j][0];
                            let ddy = c[1] - all_coords[j][1];
                            if ddx * ddx + ddy * ddy <= tol2 {
                                union(&mut parent, i, j);
                            }
                        }
                    }
                }
            }
        }
        buckets.entry((gx, gy)).or_default().push(i);
    }

    let mut remap = vec![0usize; n];
    let mut new_coords = Vec::new();
    let mut root_to_new: HashMap<usize, usize> = HashMap::new();
    for i in 0..n {
        let r = find(&mut parent, i);
        let nid = *root_to_new.entry(r).or_insert_with(|| {
            let id = new_coords.len();
            new_coords.push(all_coords[r]);
            id
        });
        remap[i] = nid;
    }

    let mut blocks = Vec::new();
    let mut node_sets: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    let mut edge_sets: BTreeMap<String, Vec<Vec<usize>>> = BTreeMap::new();

    for (mi, m) in meshes.iter().enumerate() {
        let off = offsets[mi];
        for b in &m.blocks {
            let conn = b.conn.iter().map(|&id| remap[off + id]).collect();
            blocks.push(ElementBlock::new(b.etype, conn, b.region, b.tag.clone())?);
        }
        for (k, ns) in &m.node_sets {
            let entry = node_sets.entry(k.clone()).or_default();
            entry.extend(ns.iter().map(|&id| remap[off + id]));
        }
        for (k, es) in &m.edge_sets {
            let entry = edge_sets.entry(k.clone()).or_default();
            for e in es {
                entry.push(e.iter().map(|&id| remap[off + id]).collect());
            }
        }
    }
    for ns in node_sets.values_mut() {
        ns.sort_unstable();
        ns.dedup();
    }
    node_sets.insert("all".into(), (0..new_coords.len()).collect());

    let mut hanging = Vec::new();
    for (mi, m) in meshes.iter().enumerate() {
        let off = offsets[mi];
        for h in &m.hanging {
            hanging.push(tensolyth_model::HangingNode {
                node: remap[off + h.node],
                hosts: h.hosts.iter().map(|&(n, w)| (remap[off + n], w)).collect(),
            });
        }
    }
    let mut out = Mesh::new(new_coords, blocks, node_sets, edge_sets);
    out.hanging = hanging;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh_quality;

    #[test]
    fn merge_meshes_handles_utm_coordinates_and_concave_quad_detection() {
        let a = rectangle_at(500_000.0, 4_500_000.0, 2.0, 2.0, 2, 2, ElemType::Q4, 1).unwrap();
        let b = rectangle_at(500_002.0, 4_500_000.0, 2.0, 2.0, 2, 2, ElemType::Q4, 2).unwrap();
        let merged = merge_meshes(&[a, b], 1e-6).unwrap();
        assert_eq!(merged.nn(), 15);
        assert!(merge_meshes(std::slice::from_ref(&merged), -1.0).is_err());
        assert!(merge_meshes(&[merged], f64::NAN).is_err());

        // Concave quad (arrowhead) must be reported as invalid with reflex max_angle > 180.
        let concave = Mesh::new(
            vec![[0.0, 0.0], [2.0, 0.0], [0.5, 0.5], [0.0, 2.0]],
            vec![ElementBlock::new(ElemType::Q4, vec![0, 1, 2, 3], Some(1), None).unwrap()],
            BTreeMap::new(),
            BTreeMap::new(),
        );
        let q = mesh_quality(&concave);
        assert_eq!(q.invalid_elements, 1);
        assert!(q.max_angle_deg > 180.0, "max_angle_deg={}", q.max_angle_deg);
    }
}
