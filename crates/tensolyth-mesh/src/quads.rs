//! Conversion of triangle meshes to quadrilaterals.

use crate::structured::node_sets_from_edges;
use std::collections::HashMap;
use tensolyth_core::{ElemType, Result, TensoLythError};
use tensolyth_model::{ElementBlock, Mesh};

/// Divide every `T3` element into three `Q4` or `Q8` elements meeting at its centroid. The result
/// conforms and its edges are about half as long.
pub fn triangles_to_quads(mesh: &Mesh, etype: ElemType) -> Result<Mesh> {
    let quadratic = match etype {
        ElemType::Q4 => false,
        ElemType::Q8 => true,
        _ => return Err(TensoLythError::Mesh("only Q4 and Q8 are quadrilaterals".into())),
    };
    if mesh.blocks.iter().any(|b| b.etype != ElemType::T3) {
        return Err(TensoLythError::Mesh(
            "only meshes of T3 elements can be divided into quadrilaterals".into(),
        ));
    }
    let mut coords = mesh.coords.clone();
    let mut middles: HashMap<(usize, usize), usize> = HashMap::new();
    let mut middle = |coords: &mut Vec<[f64; 2]>, a: usize, b: usize| -> usize {
        *middles.entry((a.min(b), a.max(b))).or_insert_with(|| {
            let (p, q) = (coords[a], coords[b]);
            coords.push([0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])]);
            coords.len() - 1
        })
    };

    let mut blocks = Vec::with_capacity(mesh.blocks.len());
    for b in &mesh.blocks {
        let mut conn = Vec::with_capacity(3 * b.ne() * etype.nen());
        for el in b.conn.chunks(3) {
            let mids = [0, 1, 2].map(|i| middle(&mut coords, el[i], el[(i + 1) % 3]));
            let center = coords.len();
            let mean = |k: usize| el.iter().map(|&n| coords[n][k]).sum::<f64>() / 3.0;
            coords.push([mean(0), mean(1)]);
            for i in 0..3 {
                let quad = [el[i], mids[i], center, mids[(i + 2) % 3]];
                conn.extend(quad);
                if quadratic {
                    for k in 0..4 {
                        conn.push(middle(&mut coords, quad[k], quad[(k + 1) % 4]));
                    }
                }
            }
        }
        blocks.push(ElementBlock::new(etype, conn, b.region, b.tag.clone())?);
    }

    let mut edge_sets = mesh.edge_sets.clone();
    for edges in edge_sets.values_mut() {
        for e in std::mem::take(edges) {
            let m = middle(&mut coords, e[0], e[1]);
            for [a, b] in [[e[0], m], [m, e[1]]] {
                let mut edge = vec![a, b];
                if quadratic {
                    edge.push(middle(&mut coords, a, b));
                }
                edges.push(edge);
            }
        }
    }
    // Sets of single points keep their node.
    let mut node_sets = mesh.node_sets.clone();
    node_sets.extend(node_sets_from_edges(&edge_sets));
    node_sets.insert("all".into(), (0..coords.len()).collect());
    Ok(Mesh::new(coords, blocks, node_sets, edge_sets))
}
