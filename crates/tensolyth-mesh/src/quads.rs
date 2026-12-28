//! Quadrilateral and quadratic meshes made from triangles.

use crate::arcs::onto_arc;
use crate::smoothing::{corner_quality, key};
use crate::structured::node_sets_from_edges;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_model::{jacobian_range, ElementBlock, Mesh};

/// Centers of the arcs that mesh edges lie on.
pub(crate) type ArcEdges = BTreeMap<(usize, usize), [f64; 2]>;

/// Smallest sine of the corner angles of a quadrilateral made of two triangles.
const MIN_QUALITY: f64 = 0.3;

/// Pairs of triangles that form good quadrilaterals. `None` marks triangles left alone.
fn pair_triangles(mesh: &Mesh, kept: &BTreeSet<(usize, usize)>) -> Vec<Option<usize>> {
    let blocks = mesh.blocks.iter();
    let cells: Vec<(&[usize], Option<i32>)> =
        blocks.flat_map(|b| b.conn.chunks(3).map(|t| (t, b.region))).collect();
    let mut sides: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (c, (t, _)) in cells.iter().enumerate() {
        for i in 0..3 {
            sides.entry(key(t[i], t[(i + 1) % 3])).or_default().push(c);
        }
    }
    let mut candidates: Vec<(f64, usize, usize)> = Vec::new();
    for (edge, pair) in &sides {
        let &[c, d] = &pair[..] else { continue };
        if cells[c].1 != cells[d].1 || kept.contains(edge) {
            continue;
        }
        let quad = joined(cells[c].0, cells[d].0).map(|n| mesh.coords[n]);
        let q = corner_quality(&quad);
        if q >= MIN_QUALITY {
            candidates.push((q, c, d));
        }
    }
    candidates.sort_by(|a, b| b.0.total_cmp(&a.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    let mut mate: Vec<Option<usize>> = vec![None; cells.len()];
    let mut near: Vec<Vec<usize>> = vec![Vec::new(); cells.len()];
    for &(_, c, d) in &candidates {
        near[c].push(d);
        near[d].push(c);
        if mate[c].is_none() && mate[d].is_none() {
            mate[c] = Some(d);
            mate[d] = Some(c);
        }
    }
    // Two lonely triangles on either side of a pair can each take one of its triangles.
    loop {
        let mut improved = false;
        for t in 0..cells.len() {
            if mate[t].is_some() {
                continue;
            }
            let swap = near[t].iter().find_map(|&u| {
                let v = mate[u]?;
                let w = near[v].iter().copied().find(|&w| w != t && mate[w].is_none())?;
                Some((u, v, w))
            });
            if let Some((u, v, w)) = swap {
                (mate[t], mate[u]) = (Some(u), Some(t));
                (mate[v], mate[w]) = (Some(w), Some(v));
                improved = true;
            }
        }
        if !improved {
            return mate;
        }
    }
}

/// Corners of two triangles with a common edge, counterclockwise.
fn joined(t: &[usize], s: &[usize]) -> [usize; 4] {
    let i = (0..3).find(|&i| !s.contains(&t[i])).unwrap_or(0);
    let apex = s.iter().copied().find(|n| !t.contains(n)).unwrap_or(s[0]);
    [t[i], t[(i + 1) % 3], apex, t[(i + 2) % 3]]
}

/// Nodes in the middle of edges, each made once.
struct Middles<'a> {
    nodes: HashMap<(usize, usize), usize>,
    arcs: &'a ArcEdges,
}

impl Middles<'_> {
    fn between(&mut self, coords: &mut Vec<[f64; 2]>, a: usize, b: usize) -> usize {
        *self.nodes.entry(key(a, b)).or_insert_with(|| {
            let (p, q) = (coords[a], coords[b]);
            let m = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])];
            coords.push(self.arcs.get(&key(a, b)).map_or(m, |&c| onto_arc(m, c, p)));
            coords.len() - 1
        })
    }
}

/// Mesh of `Q4` elements about half as large as the `T3` elements of `mesh`.
///
/// Pairs of triangles are joined to quadrilaterals, which are divided into four; triangles left
/// alone are divided into three. Edges in `kept` stay edges. Nodes between nodes with `fixed` are
/// fixed as well.
pub(crate) fn triangles_to_quads(
    mesh: &Mesh,
    kept: &BTreeSet<(usize, usize)>,
    arcs: &mut ArcEdges,
    fixed: &mut Vec<bool>,
) -> Result<Mesh> {
    if mesh.blocks.iter().any(|b| b.etype != ElemType::T3) {
        return Err(TensoLythError::Mesh(
            "only meshes of T3 elements can be divided into quadrilaterals".into(),
        ));
    }
    let mate = pair_triangles(mesh, kept);
    let mut coords = mesh.coords.clone();
    let mut middles = Middles { nodes: HashMap::new(), arcs };
    let mut centers: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut blocks = Vec::with_capacity(mesh.blocks.len());
    let all: Vec<&[usize]> = mesh.blocks.iter().flat_map(|b| b.conn.chunks(3)).collect();
    let mut c = 0;
    for b in &mesh.blocks {
        let mut conn = Vec::with_capacity(8 * b.ne());
        for t in b.conn.chunks(3) {
            let corners = match mate[c] {
                Some(d) if d < c => Vec::new(),
                Some(d) => joined(t, all[d]).to_vec(),
                None => t.to_vec(),
            };
            c += 1;
            let n = corners.len();
            if n == 0 {
                continue;
            }
            let mids: Vec<usize> = (0..n)
                .map(|i| middles.between(&mut coords, corners[i], corners[(i + 1) % n]))
                .collect();
            let mean = |k: usize| corners.iter().map(|&m| coords[m][k]).sum::<f64>() / n as f64;
            let center = [mean(0), mean(1)];
            coords.push(center);
            let center = coords.len() - 1;
            for i in 0..n {
                conn.extend([corners[i], mids[i], center, mids[(i + n - 1) % n]]);
            }
            centers.push((center, corners));
        }
        blocks.push(ElementBlock::new(ElemType::Q4, conn, b.region, b.tag.clone())?);
    }

    let mut edge_sets = mesh.edge_sets.clone();
    for edges in edge_sets.values_mut() {
        for e in std::mem::take(edges) {
            let m = middles.between(&mut coords, e[0], e[1]);
            edges.extend([vec![e[0], m], vec![m, e[1]]]);
        }
    }

    let nodes = middles.nodes;
    // If an arc midpoint intrudes past a neighbouring quad center, straighten that edge back to its chord.
    let mut bad_mids = Vec::new();
    for b in &blocks {
        for el in b.conn.chunks(4) {
            let c = [coords[el[0]], coords[el[1]], coords[el[2]], coords[el[3]]];
            let invalid = (0..4).any(|i| {
                let p = c[(i + 3) % 4];
                let q = c[i];
                let r = c[(i + 1) % 4];
                (r[0] - q[0]) * (p[1] - q[1]) - (r[1] - q[1]) * (p[0] - q[0]) <= 0.0
            });
            if invalid {
                bad_mids.push(el[1]);
                bad_mids.push(el[3]);
            }
        }
    }
    let mut straightened = BTreeSet::new();
    if !bad_mids.is_empty() {
        let bad: BTreeSet<usize> = bad_mids.into_iter().collect();
        for (&(a, b), &m) in &nodes {
            if bad.contains(&m) && arcs.contains_key(&(a, b)) {
                coords[m] =
                    [0.5 * (coords[a][0] + coords[b][0]), 0.5 * (coords[a][1] + coords[b][1])];
                straightened.insert((a, b));
            }
        }
    }
    fixed.resize(coords.len(), false);
    let mut halves = ArcEdges::new();
    for (&(a, b), &m) in &nodes {
        fixed[m] = fixed[a] && fixed[b];
        if !straightened.contains(&(a, b)) {
            if let Some(&center) = arcs.get(&(a, b)) {
                halves.insert(key(a, m), center);
                halves.insert(key(m, b), center);
            }
        }
    }
    *arcs = halves;
    for (center, corners) in centers {
        fixed[center] = corners.iter().all(|&n| fixed[n]);
    }
    Ok(with_sets(mesh, coords, blocks, edge_sets))
}

/// Mesh with the point sets of `from`, whose nodes keep their numbers.
fn with_sets(
    from: &Mesh,
    coords: Vec<[f64; 2]>,
    blocks: Vec<ElementBlock>,
    edge_sets: BTreeMap<String, Vec<Vec<usize>>>,
) -> Mesh {
    let mut node_sets = from.node_sets.clone();
    node_sets.extend(node_sets_from_edges(&edge_sets));
    node_sets.insert("all".into(), (0..coords.len()).collect());
    Mesh::new(coords, blocks, node_sets, edge_sets)
}

/// `T6` or `Q8` version of a mesh of `T3` or `Q4` elements. Nodes of edges in `arcs` go onto the arc
/// unless that would spoil an element.
pub(crate) fn to_quadratic(mesh: &Mesh, arcs: &ArcEdges) -> Result<Mesh> {
    let mut coords = mesh.coords.clone();
    let mut middles = Middles { nodes: HashMap::new(), arcs };
    let mut blocks = Vec::with_capacity(mesh.blocks.len());
    for b in &mesh.blocks {
        let (etype, n) = match b.etype {
            ElemType::T3 => (ElemType::T6, 3),
            ElemType::Q4 => (ElemType::Q8, 4),
            _ => return Err(TensoLythError::Mesh("only T3 and Q4 have quadratic versions".into())),
        };
        let mut conn = Vec::with_capacity(2 * b.conn.len());
        for el in b.conn.chunks(n) {
            conn.extend(el);
            for i in 0..n {
                conn.push(middles.between(&mut coords, el[i], el[(i + 1) % n]));
            }
        }
        blocks.push(ElementBlock::new(etype, conn, b.region, b.tag.clone())?);
    }
    let nodes = middles.nodes;
    loop {
        let mut straightened = false;
        for b in &blocks {
            let n = b.nen() / 2;
            for el in b.conn.chunks(2 * n) {
                let curved = (0..n).any(|i| arcs.contains_key(&key(el[i], el[(i + 1) % n])));
                if !curved {
                    continue;
                }
                let pts: Vec<[f64; 2]> = el.iter().map(|&m| coords[m]).collect();
                let (least, most) = jacobian_range(b.etype, &pts);
                if least < 0.2 * most {
                    for i in 0..n {
                        let (p, q) = (coords[el[i]], coords[el[(i + 1) % n]]);
                        let mid = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])];
                        if (coords[el[n + i]][0] - mid[0]).hypot(coords[el[n + i]][1] - mid[1])
                            > 1e-12
                        {
                            coords[el[n + i]] = mid;
                            straightened = true;
                        }
                    }
                }
            }
        }
        if !straightened {
            break;
        }
    }
    let mut edge_sets = mesh.edge_sets.clone();
    for e in edge_sets.values_mut().flatten() {
        if e.len() == 2 {
            if let Some(&mid) = nodes.get(&key(e[0], e[1])) {
                e.push(mid);
            }
        }
    }
    Ok(with_sets(mesh, coords, blocks, edge_sets))
}
