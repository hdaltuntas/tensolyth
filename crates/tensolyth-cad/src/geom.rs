//! Small plane geometry shared by snapping, editing, and DXF exchange.

pub(crate) type Segment = [[f64; 2]; 2];

pub(crate) fn dist(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

/// Point of a segment closest to `p`.
pub(crate) fn closest([a, b]: Segment, p: [f64; 2]) -> [f64; 2] {
    let d = [b[0] - a[0], b[1] - a[1]];
    let len2 = d[0] * d[0] + d[1] * d[1];
    if len2 == 0.0 {
        return a;
    }
    let t = ((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / len2;
    let t = t.clamp(0.0, 1.0);
    [a[0] + t * d[0], a[1] + t * d[1]]
}

/// Distance from `p` to a segment.
pub(crate) fn off(segment: Segment, p: [f64; 2]) -> f64 {
    dist(closest(segment, p), p)
}

/// Where two segments that are not parallel meet.
pub(crate) fn crossing([a, b]: Segment, [c, d]: Segment) -> Option<[f64; 2]> {
    let (r, s) = ([b[0] - a[0], b[1] - a[1]], [d[0] - c[0], d[1] - c[1]]);
    let den = r[0] * s[1] - r[1] * s[0];
    if den.abs() <= 1e-12 * r[0].hypot(r[1]) * s[0].hypot(s[1]) {
        return None;
    }
    let ac = [c[0] - a[0], c[1] - a[1]];
    let t = (ac[0] * s[1] - ac[1] * s[0]) / den;
    let u = (ac[0] * r[1] - ac[1] * r[0]) / den;
    let on = -1e-9..=1.0 + 1e-9;
    (on.contains(&t) && on.contains(&u)).then(|| [a[0] + t * r[0], a[1] + t * r[1]])
}

/// Larger side of the box around some points.
pub(crate) fn extent<'a>(points: impl IntoIterator<Item = &'a [f64; 2]>) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in points {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    (hi[0] - lo[0]).max(hi[1] - lo[1]).max(0.0)
}

/// Whether the edges of a closed polygon meet only at its corners.
pub fn is_simple_polygon(vertices: &[[f64; 2]]) -> bool {
    let n = vertices.len();
    if n < 3 {
        return false;
    }
    let tol = 1e-6 * extent(vertices);
    let edge = |i: usize| [vertices[i], vertices[(i + 1) % n]];
    let apart = |a: Segment, b: Segment| {
        (0..2).any(|k| {
            a[0][k].max(a[1][k]) + tol < b[0][k].min(b[1][k])
                || b[0][k].max(b[1][k]) + tol < a[0][k].min(a[1][k])
        })
    };
    for i in 0..n {
        let e = edge(i);
        let next = edge((i + 1) % n);
        // An edge without length, or one that folds back onto the previous one.
        if dist(e[0], e[1]) <= tol || off(e, next[1]) <= tol || off(next, e[0]) <= tol {
            return false;
        }
        for j in i + 2..n {
            if (j + 1) % n == i {
                continue;
            }
            let f = edge(j);
            let touch = || {
                crossing(e, f).is_some()
                    || e.iter().any(|&p| off(f, p) <= tol)
                    || f.iter().any(|&p| off(e, p) <= tol)
            };
            if !apart(e, f) && touch() {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simple_polygons_are_told_from_crossing_ones() {
        let square = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        assert!(is_simple_polygon(&square));
        assert!(is_simple_polygon(&square[..3]));
        assert!(!is_simple_polygon(&square[..2]));
        assert!(!is_simple_polygon(&[square[0], square[2], square[1], square[3]]), "bow tie");
        let spike = [[0.0, 0.0], [4.0, 0.0], [2.0, 0.0], [2.0, 3.0]];
        assert!(!is_simple_polygon(&spike), "folds back");
        let pinched = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [2.0, 0.0], [0.0, 4.0]];
        assert!(!is_simple_polygon(&pinched), "a corner on another edge");
    }
}
