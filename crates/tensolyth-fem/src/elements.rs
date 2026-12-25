//! 2D continuum isoparametric elements (T3, T6, Q4 B-bar, Q8) and quadrature rules.

use tensolyth_core::{Analysis, ElemType, Result, TensoLythError};
use tensolyth_model::{ElementBlock, GaussOrder, Mesh};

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
            GaussOrder::Reduced | GaussOrder::Default => vec![QuadPt {
                xi: 1.0 / 3.0,
                eta: 1.0 / 3.0,
                w: 0.5,
            }],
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
                    pts.push(QuadPt {
                        xi,
                        eta,
                        w: wx * wy,
                    });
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
                    pts.push(QuadPt {
                        xi,
                        eta,
                        w: wx * wy,
                    });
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
            let dxi = vec![
                -(4.0 * l0 - 1.0),
                4.0 * l1 - 1.0,
                0.0,
                4.0 * (l0 - l1),
                4.0 * l2,
                -4.0 * l2,
            ];
            let deta = vec![
                -(4.0 * l0 - 1.0),
                0.0,
                4.0 * l2 - 1.0,
                -4.0 * l1,
                4.0 * l1,
                4.0 * (l0 - l2),
            ];
            (n, dxi, deta)
        }
        ElemType::Q4 => {
            let xm = 1.0 - xi;
            let xp = 1.0 + xi;
            let ym = 1.0 - eta;
            let yp = 1.0 + eta;
            let n = vec![
                0.25 * xm * ym,
                0.25 * xp * ym,
                0.25 * xp * yp,
                0.25 * xm * yp,
            ];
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

/// Precomputed kinematic data for a single continuum element block.
#[derive(Debug, Clone)]
pub struct BlockGeometry {
    pub etype: ElemType,
    pub ne: usize,
    pub nen: usize,
    pub ngp: usize,
    /// Shape functions at each GP: `[ngp][nen]`.
    pub n_gp: Vec<Vec<f64>>,
    /// Global derivatives `dNdx` and `dNdy` at `[e * ngp + g][a]`.
    pub dndx: Vec<Vec<f64>>,
    pub dndy: Vec<Vec<f64>>,
    /// Strain-displacement matrix `B` (4 x 2*nen, row-major) at `[e * ngp + g]`.
    /// Rows: `[exx, eyy, ezz, gxy]`.
    pub b_mat: Vec<Vec<f64>>,
    /// Integration weight `w * detJ` (or `w * detJ * r` for axisymmetric) at `[e * ngp + g]`.
    pub wdet: Vec<f64>,
    /// Physical Gauss point coordinates `[x, y]` at `[e * ngp + g]`.
    pub gp_xy: Vec<[f64; 2]>,
}

impl BlockGeometry {
    pub fn build(
        mesh: &Mesh,
        block: &ElementBlock,
        analysis: Analysis,
        order: GaussOrder,
    ) -> Result<Self> {
        let etype = block.etype;
        let ne = block.ne();
        let nen = block.nen();
        let quad = elem_quadrature(etype, order);
        let ngp = quad.len();

        let mut n_gp = Vec::with_capacity(ngp);
        let mut dxi_gp = Vec::with_capacity(ngp);
        let mut deta_gp = Vec::with_capacity(ngp);
        for q in &quad {
            let (n, dxi, deta) = shape_functions(etype, q.xi, q.eta);
            n_gp.push(n);
            dxi_gp.push(dxi);
            deta_gp.push(deta);
        }

        let total = ne * ngp;
        let mut dndx = vec![vec![0.0; nen]; total];
        let mut dndy = vec![vec![0.0; nen]; total];
        let mut b_mat = vec![vec![0.0; 4 * 2 * nen]; total];
        let mut wdet = vec![0.0; total];
        let mut gp_xy = vec![[0.0; 2]; total];

        let ndof = 2 * nen;
        for e in 0..ne {
            let el = block.elem(e);
            for g in 0..ngp {
                let idx = e * ngp + g;
                let mut j00 = 0.0;
                let mut j01 = 0.0;
                let mut j10 = 0.0;
                let mut j11 = 0.0;
                let mut xg = 0.0;
                let mut yg = 0.0;
                for a in 0..nen {
                    let c = mesh.coords[el[a]];
                    xg += n_gp[g][a] * c[0];
                    yg += n_gp[g][a] * c[1];
                    j00 += dxi_gp[g][a] * c[0];
                    j01 += dxi_gp[g][a] * c[1];
                    j10 += deta_gp[g][a] * c[0];
                    j11 += deta_gp[g][a] * c[1];
                }
                let det = j00 * j11 - j01 * j10;
                if !det.is_finite() || det <= 0.0 {
                    return Err(TensoLythError::Mesh(format!(
                        "non-positive Jacobian det={det:.3e} in element {e} ({etype:?}) at GP {g}"
                    )));
                }
                let inv_det = 1.0 / det;
                let ij00 = j11 * inv_det;
                let ij01 = -j01 * inv_det;
                let ij10 = -j10 * inv_det;
                let ij11 = j00 * inv_det;

                for a in 0..nen {
                    let gx = ij00 * dxi_gp[g][a] + ij01 * deta_gp[g][a];
                    let gy = ij10 * dxi_gp[g][a] + ij11 * deta_gp[g][a];
                    dndx[idx][a] = gx;
                    dndy[idx][a] = gy;
                    let b = &mut b_mat[idx];
                    // Row 0: exx = dux/dx
                    b[2 * a] = gx;
                    // Row 1: eyy = duy/dy
                    b[ndof + 2 * a + 1] = gy;
                    // Row 2: ezz = ux / r (axisymmetric) or 0 (plane strain)
                    if analysis == Analysis::Axisymmetric {
                        if xg <= 0.0 {
                            return Err(TensoLythError::Mesh(format!(
                                "axisymmetric GP radius r={xg:.3e} <= 0 in element {e}"
                            )));
                        }
                        b[2 * ndof + 2 * a] = n_gp[g][a] / xg;
                    }
                    // Row 3: gxy = dux/dy + duy/dx
                    b[3 * ndof + 2 * a] = gy;
                    b[3 * ndof + 2 * a + 1] = gx;
                }
                gp_xy[idx] = [xg, yg];
                wdet[idx] = if analysis == Analysis::Axisymmetric {
                    quad[g].w * det * xg
                } else {
                    quad[g].w * det
                };
            }

            // Apply B-bar volumetric averaging for Q4 elements to prevent volumetric locking.
            if etype == ElemType::Q4 {
                let mut vol = 0.0;
                let mut bvol_bar = vec![0.0; ndof];
                let n_vol_rows = if analysis == Analysis::Axisymmetric { 3 } else { 2 };
                for g in 0..ngp {
                    let idx = e * ngp + g;
                    let wd = wdet[idx];
                    vol += wd;
                    let b = &b_mat[idx];
                    for col in 0..ndof {
                        let mut bv = b[col] + b[ndof + col];
                        if n_vol_rows == 3 {
                            bv += b[2 * ndof + col];
                        }
                        bvol_bar[col] += wd * bv;
                    }
                }
                for v in &mut bvol_bar {
                    *v /= vol;
                }
                let inv_r = 1.0 / (n_vol_rows as f64);
                for g in 0..ngp {
                    let idx = e * ngp + g;
                    let b = &mut b_mat[idx];
                    for col in 0..ndof {
                        let mut bv = b[col] + b[ndof + col];
                        if n_vol_rows == 3 {
                            bv += b[2 * ndof + col];
                        }
                        let diff = (bvol_bar[col] - bv) * inv_r;
                        b[col] += diff;
                        b[ndof + col] += diff;
                        if n_vol_rows == 3 {
                            b[2 * ndof + col] += diff;
                        }
                    }
                }
            }
        }

        Ok(Self {
            etype,
            ne,
            nen,
            ngp,
            n_gp,
            dndx,
            dndy,
            b_mat,
            wdet,
            gp_xy,
        })
    }
}

/// Helper for post-processing to build continuum block geometries without aborting on errors.
pub fn build_geoms_for_post(
    mesh: &Mesh,
    analysis: Analysis,
    order: GaussOrder,
) -> Vec<Option<BlockGeometry>> {
    mesh.blocks
        .iter()
        .map(|b| {
            if b.is_continuum() {
                BlockGeometry::build(mesh, b, analysis, order).ok()
            } else {
                None
            }
        })
        .collect()
}
