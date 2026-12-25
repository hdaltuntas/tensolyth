//! 2D continuum isoparametric elements (T3, T6, Q4 B-bar, Q8) and quadrature rules.

use tensolyth_core::{Analysis, ElemType, Result, TensoLythError};
pub use tensolyth_model::shapes::*;
use tensolyth_model::{ElementBlock, GaussOrder, Mesh};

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

        Ok(Self { etype, ne, nen, ngp, n_gp, dndx, dndy, b_mat, wdet, gp_xy })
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
