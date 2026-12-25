//! True arcs behind the straight pieces of a drawn outline.
//!
//! Drawings store circles and vaults as polylines. Where consecutive vertices lie on one circle, the
//! mesh nodes between them belong on the circle rather than on its chords.

/// Vertices that must lie on one circle. Four do on any symmetric trapezoid.
const WINDOW: usize = 5;
/// Directions of consecutive pieces of an arc differ by less than this [degrees].
const MAX_TURN: f64 = 35.0;

fn sub(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn circumcenter(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> [f64; 2] {
    let (u, v) = (sub(b, a), sub(c, a));
    let d = 2.0 * cross(u, v);
    let (uu, vv) = (u[0] * u[0] + u[1] * u[1], v[0] * v[0] + v[1] * v[1]);
    [a[0] + (v[1] * uu - u[1] * vv) / d, a[1] + (u[0] * vv - v[0] * uu) / d]
}

/// Center of the circle through all of `pts` if they follow an arc.
fn common_center(pts: &[[f64; 2]; WINDOW]) -> Option<[f64; 2]> {
    let mut side = 0.0;
    for w in pts.windows(3) {
        let (u, v) = (sub(w[1], w[0]), sub(w[2], w[1]));
        let turn = cross(u, v).atan2(u[0] * v[0] + u[1] * v[1]).to_degrees();
        if !(0.05..MAX_TURN).contains(&turn.abs()) || turn * side < 0.0 {
            return None;
        }
        side = turn;
    }
    let center = circumcenter(pts[0], pts[2], pts[4]);
    let radius = |p: [f64; 2]| (p[0] - center[0]).hypot(p[1] - center[1]);
    let r = radius(pts[0]);
    // The rise of the arc above its chords must stand out from the scatter of the vertices.
    let rise = pts.windows(2).map(|w| {
        let half = 0.5 * (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]);
        r - (r * r - half * half).max(0.0).sqrt()
    });
    let tol = 0.05 * rise.fold(f64::INFINITY, f64::min);
    pts.iter().all(|&p| (radius(p) - r).abs() <= tol).then_some(center)
}

/// Center of the arc each piece of a polyline belongs to, or `None` for straight pieces.
pub fn arc_centers(vertices: &[[f64; 2]], closed: bool) -> Vec<Option<[f64; 2]>> {
    let n = vertices.len();
    let pieces = if closed { n } else { n.saturating_sub(1) };
    let mut out = vec![None; pieces];
    if n < WINDOW {
        return out;
    }
    let starts = if closed { n } else { n + 1 - WINDOW };
    for s in 0..starts {
        let window = std::array::from_fn(|k| vertices[(s + k) % n]);
        if let Some(center) = common_center(&window) {
            for k in 0..WINDOW - 1 {
                out[(s + k) % n].get_or_insert(center);
            }
        }
    }
    out
}

/// `p` moved along its radius to the distance `like` has from `center`.
pub(crate) fn onto_arc(p: [f64; 2], center: [f64; 2], like: [f64; 2]) -> [f64; 2] {
    let r = (like[0] - center[0]).hypot(like[1] - center[1]);
    let d = sub(p, center);
    let k = r / d[0].hypot(d[1]);
    [center[0] + k * d[0], center[1] + k * d[1]]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circle;

    #[test]
    fn arcs_are_told_from_polygons() {
        for center in arc_centers(&circle(3.0, -4.0, 2.5, 24), true) {
            let c = center.unwrap();
            assert!((c[0] - 3.0).hypot(c[1] + 4.0) < 1e-9);
        }
        assert!(arc_centers(&circle(0.0, 0.0, 1.0, 8), true).iter().all(Option::is_none));
        // An embankment with symmetric berms, and a straight line.
        let bank = [[0.0, 0.0], [10.0, 1.0], [20.0, 1.0], [30.0, 0.0]];
        assert!(arc_centers(&bank, false).iter().all(Option::is_none));
        let line: Vec<[f64; 2]> = (0..9).map(|i| [i as f64, 2.0 * i as f64]).collect();
        assert!(arc_centers(&line, false).iter().all(Option::is_none));

        // A vault on straight walls.
        let mut vault = vec![[5.0, -4.0]];
        vault.extend((0..=12).map(|i| {
            let a = (15.0 * i as f64).to_radians();
            [5.0 * a.cos(), 5.0 * a.sin()]
        }));
        vault.push([-5.0, -4.0]);
        let centers = arc_centers(&vault, true);
        assert_eq!(centers.iter().filter(|c| c.is_some()).count(), 12);
        assert!(centers[0].is_none() && centers[13].is_none() && centers[14].is_none());
    }
}
