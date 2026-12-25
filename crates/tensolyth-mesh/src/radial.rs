//! Rings of nodes around tunnels, which give the ground there a radial mesh.

use crate::sizing::SizeField;

/// Points of a closed outline with the direction away from it.
pub(crate) type Rays = Vec<([f64; 2], [f64; 2])>;

/// Direction away from a counterclockwise outline at each of its points. Points on arcs point away
/// from the center.
pub(crate) fn rays(points: &[([f64; 2], Option<[f64; 2]>)]) -> Rays {
    let n = points.len();
    let unit = |v: [f64; 2]| {
        let l = v[0].hypot(v[1]).max(f64::MIN_POSITIVE);
        [v[0] / l, v[1] / l]
    };
    (0..n)
        .map(|i| {
            let (p, center) = points[i];
            let (a, b) = (points[(i + n - 1) % n].0, points[(i + 1) % n].0);
            let (u, v) = (unit([p[0] - a[0], p[1] - a[1]]), unit([b[0] - p[0], b[1] - p[1]]));
            let outward = unit([u[1] + v[1], -u[0] - v[0]]);
            let radial = center.map(|c| unit([p[0] - c[0], p[1] - c[1]]));
            // Not for arcs that bulge into the opening.
            let radial = radial.filter(|r| r[0] * outward[0] + r[1] * outward[1] > 0.5);
            (p, radial.unwrap_or(outward))
        })
        .collect()
}

/// Nodes of up to `layers` rings of nearly square cells around an outline. A ray ends where
/// `is_free(point, gap)` finds something else within `gap`, where it meets other rays, and where the
/// cells would outgrow the size field.
pub(crate) fn ring_nodes(
    mut front: Rays,
    layers: usize,
    size: &dyn SizeField,
    is_free: impl Fn([f64; 2], f64) -> bool,
) -> Vec<[f64; 2]> {
    let n = front.len();
    let mut alive = vec![true; n];
    let mut out: Vec<[f64; 2]> = Vec::new();
    let off = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).hypot(a[1] - b[1]);
    for _ in 0..layers {
        if n < 3 {
            break;
        }
        let width = (0..n).map(|i| off(front[i].0, front[(i + 1) % n].0)).sum::<f64>() / n as f64;
        for i in 0..n {
            let (p, d) = front[i];
            let h = size.size_at(p[0], p[1]);
            let step = width.min(h);
            let q = [p[0] + step * d[0], p[1] + step * d[1]];
            front[i].0 = q;
            alive[i] &= width <= 1.3 * h
                && is_free(q, 0.6 * step)
                && out.iter().all(|&o| off(o, q) > 0.6 * step);
            if alive[i] {
                out.push(q);
            }
        }
    }
    out
}
