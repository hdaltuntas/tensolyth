//! Shape functions and quadrature rules of the continuum elements and their edges.

use crate::stages::GaussOrder;
use tensolyth_core::ElemType;

/// Quadrature point in reference coordinates `(xi, eta)` with weight `w`.
#[derive(Debug, Clone, Copy)]
pub struct QuadPt {
    pub xi: f64,
    pub eta: f64,
    pub w: f64,
}

/// 1D Gauss-Legendre rule on `[-1, 1]`.
pub fn gauss_1d(n: usize) -> Vec<(f64, f64)> {
    match n {
        1 => vec![(0.0, 2.0)],
        2 => {
            let a = 1.0 / 3.0_f64.sqrt();
            vec![(-a, 1.0), (a, 1.0)]
        }
        3 => {
            let a = (3.0_f64 / 5.0).sqrt();
            vec![(-a, 5.0 / 9.0), (0.0, 8.0 / 9.0), (a, 5.0 / 9.0)]
        }
        _ => {
            let a = (3.0_f64 / 7.0 - 2.0 / 7.0 * (6.0_f64 / 5.0).sqrt()).sqrt();
            let b = (3.0_f64 / 7.0 + 2.0 / 7.0 * (6.0_f64 / 5.0).sqrt()).sqrt();
            let wa = (18.0 + 30.0_f64.sqrt()) / 36.0;
            let wb = (18.0 - 30.0_f64.sqrt()) / 36.0;
            vec![(-b, wb), (-a, wa), (a, wa), (b, wb)]
        }
    }
}

/// Quadrature rule for a 2D continuum element type.
pub fn elem_quadrature(etype: ElemType, order: GaussOrder) -> Vec<QuadPt> {
    match etype {
        ElemType::T3 => match order {
            GaussOrder::Reduced | GaussOrder::Default => {
                vec![QuadPt { xi: 1.0 / 3.0, eta: 1.0 / 3.0, w: 0.5 }]
            }
            GaussOrder::High => {
                let a = 1.0 / 6.0;
                let b = 2.0 / 3.0;
                let w = 1.0 / 6.0;
                vec![
                    QuadPt { xi: a, eta: a, w },
                    QuadPt { xi: b, eta: a, w },
                    QuadPt { xi: a, eta: b, w },
                ]
            }
        },
        ElemType::T6 => match order {
            GaussOrder::Reduced | GaussOrder::Default => {
                let a = 1.0 / 6.0;
                let b = 2.0 / 3.0;
                let w = 1.0 / 6.0;
                vec![
                    QuadPt { xi: a, eta: a, w },
                    QuadPt { xi: b, eta: a, w },
                    QuadPt { xi: a, eta: b, w },
                ]
            }
            GaussOrder::High => {
                // Dunavant 6-point degree-4 rule on reference triangle.
                let a1 = 0.091576213509771;
                let b1 = 1.0 - 2.0 * a1;
                let w1 = 0.054975871827661;
                let a2 = 0.445948490915965;
                let b2 = 1.0 - 2.0 * a2;
                let w2 = 0.111690794839005;
                vec![
                    QuadPt { xi: a1, eta: a1, w: w1 },
                    QuadPt { xi: b1, eta: a1, w: w1 },
                    QuadPt { xi: a1, eta: b1, w: w1 },
                    QuadPt { xi: a2, eta: a2, w: w2 },
                    QuadPt { xi: b2, eta: a2, w: w2 },
                    QuadPt { xi: a2, eta: b2, w: w2 },
                ]
            }
        },
        ElemType::Q4 => {
            let n = match order {
                GaussOrder::Reduced | GaussOrder::Default => 2,
                GaussOrder::High => 3,
            };
            let g = gauss_1d(n);
            let mut pts = Vec::with_capacity(n * n);
            for &(xi, wx) in &g {
                for &(eta, wy) in &g {
                    pts.push(QuadPt { xi, eta, w: wx * wy });
                }
            }
            pts
        }
        ElemType::Q8 => {
            let n = if order == GaussOrder::Reduced { 2 } else { 3 };
            let g = gauss_1d(n);
            let mut pts = Vec::with_capacity(n * n);
            for &(xi, wx) in &g {
                for &(eta, wy) in &g {
                    pts.push(QuadPt { xi, eta, w: wx * wy });
                }
            }
            pts
        }
        _ => Vec::new(),
    }
}

/// Evaluate shape functions `N` and reference derivatives `(dNdxi, dNdeta)`.
pub fn shape_functions(etype: ElemType, xi: f64, eta: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    match etype {
        ElemType::T3 => {
            let l0 = 1.0 - xi - eta;
            (vec![l0, xi, eta], vec![-1.0, 1.0, 0.0], vec![-1.0, 0.0, 1.0])
        }
        ElemType::T6 => {
            let l0 = 1.0 - xi - eta;
            let l1 = xi;
            let l2 = eta;
            let n = vec![
                l0 * (2.0 * l0 - 1.0),
                l1 * (2.0 * l1 - 1.0),
                l2 * (2.0 * l2 - 1.0),
                4.0 * l0 * l1,
                4.0 * l1 * l2,
                4.0 * l2 * l0,
            ];
            let dxi =
                vec![-(4.0 * l0 - 1.0), 4.0 * l1 - 1.0, 0.0, 4.0 * (l0 - l1), 4.0 * l2, -4.0 * l2];
            let deta =
                vec![-(4.0 * l0 - 1.0), 0.0, 4.0 * l2 - 1.0, -4.0 * l1, 4.0 * l1, 4.0 * (l0 - l2)];
            (n, dxi, deta)
        }
        ElemType::Q4 => {
            let xm = 1.0 - xi;
            let xp = 1.0 + xi;
            let ym = 1.0 - eta;
            let yp = 1.0 + eta;
            let n = vec![0.25 * xm * ym, 0.25 * xp * ym, 0.25 * xp * yp, 0.25 * xm * yp];
            let dxi = vec![-0.25 * ym, 0.25 * ym, 0.25 * yp, -0.25 * yp];
            let deta = vec![-0.25 * xm, -0.25 * xp, 0.25 * xp, 0.25 * xm];
            (n, dxi, deta)
        }
        ElemType::Q8 => {
            let xm = 1.0 - xi;
            let xp = 1.0 + xi;
            let ym = 1.0 - eta;
            let yp = 1.0 + eta;
            let x2 = 1.0 - xi * xi;
            let y2 = 1.0 - eta * eta;
            let n = vec![
                0.25 * xm * ym * (-xi - eta - 1.0),
                0.25 * xp * ym * (xi - eta - 1.0),
                0.25 * xp * yp * (xi + eta - 1.0),
                0.25 * xm * yp * (-xi + eta - 1.0),
                0.5 * x2 * ym,
                0.5 * xp * y2,
                0.5 * x2 * yp,
                0.5 * xm * y2,
            ];
            let dxi = vec![
                0.25 * ym * (2.0 * xi + eta),
                0.25 * ym * (2.0 * xi - eta),
                0.25 * yp * (2.0 * xi + eta),
                0.25 * yp * (2.0 * xi - eta),
                -xi * ym,
                0.5 * y2,
                -xi * yp,
                -0.5 * y2,
            ];
            let deta = vec![
                0.25 * xm * (xi + 2.0 * eta),
                0.25 * xp * (-xi + 2.0 * eta),
                0.25 * xp * (xi + 2.0 * eta),
                0.25 * xm * (-xi + 2.0 * eta),
                -0.5 * x2,
                -eta * xp,
                0.5 * x2,
                -eta * xm,
            ];
            (n, dxi, deta)
        }
        _ => (Vec::new(), Vec::new(), Vec::new()),
    }
}

/// 1D shape functions and derivatives on `s in [-1, 1]` for 2-node or 3-node edge.
pub fn edge_shape_1d(n_nodes: usize, s: f64) -> (Vec<f64>, Vec<f64>) {
    if n_nodes == 3 {
        // Node ordering: [end0, end1, mid]
        let n = vec![0.5 * s * (s - 1.0), 0.5 * s * (s + 1.0), 1.0 - s * s];
        let ds = vec![s - 0.5, s + 0.5, -2.0 * s];
        (n, ds)
    } else {
        let n = vec![0.5 * (1.0 - s), 0.5 * (1.0 + s)];
        let ds = vec![-0.5, 0.5];
        (n, ds)
    }
}
