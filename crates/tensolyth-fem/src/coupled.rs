//! Pore pressures as unknowns next to the displacements (Biot's `u-p` equations).
//!
//! The excess pore pressure of undrained ground lives at the corners of the elements (`T6P3`,
//! `Q8P4`). `T3` and `Q4` have no fewer pressures than that allows, so they get the
//! pressure-projection term of Bochev and Dohrmann (White and Borja 2008 for porous media). With
//! time, water flows through the ground and out of it; without, only its volume counts.
//!
//! For a step `dt` from the last converged state, with the signs of the solver (stress tension
//! positive, pressure compression positive):
//!
//! ```text
//! int B^T (sigma' - m p) dV             = f
//! int N^T (m^T d_eps + n/Kw dp) dV + dt int grad N^T (k/gamma_w) grad p dV = 0
//! ```
//!
//! The second row is multiplied by `-scale`, and the unknown is `p / scale`. The matrix stays
//! symmetric, and its rows have the size of forces.

use crate::elements::BlockGeometry;
use crate::linsolve::{SparseBuilder, SparseLU};
use crate::seepage::WaterNodes;
use std::collections::BTreeSet;
use tensolyth_core::{ElemType, Result, GAMMA_W};
use tensolyth_model::{ElementBlock, MaterialSpec, Mesh};

/// Stiffness that the matrices of an element depend on.
pub(crate) struct Stiffness {
    /// Bulk stiffness of the pore water `Kw / n` [kPa].
    pub water: f64,
    /// Shear modulus of the ground [kPa].
    pub shear: f64,
}

struct PressureElement {
    /// Global displacement unknowns, two for each node.
    u: Vec<usize>,
    /// Pressure unknowns of the corners, counted from the first one.
    p: Vec<usize>,
    /// `int m^T B dV` by corner and displacement: volume strain seen by the pressures.
    volume: Vec<f64>,
    /// Water stored for a change of the pressures, with the stabilizing term.
    storage: Vec<f64>,
    /// Water flowing for a second.
    flow: Vec<f64>,
}

/// The pore pressure unknowns of a stage. They come after those of the displacements.
pub(crate) struct Coupling {
    first: usize,
    nodes: WaterNodes,
    scale: f64,
    elements: Vec<PressureElement>,
    /// Blocks with these pressures.
    blocks: Vec<usize>,
    /// Values at the start of the stage [kPa].
    start: Vec<f64>,
    /// Unknowns without excess pressure from the start of the stage on.
    open: BTreeSet<usize>,
}

/// Corners of an element, and the corners on both sides of each mid-side node.
fn corners(etype: ElemType) -> (usize, &'static [(usize, usize)]) {
    match etype {
        ElemType::T6 => (3, &[(0, 1), (1, 2), (2, 0)]),
        ElemType::Q8 => (4, &[(0, 1), (1, 2), (2, 3), (3, 0)]),
        ElemType::Q4 => (4, &[]),
        _ => (3, &[]),
    }
}

/// The nodes of a block that have a pressure of their own.
pub(crate) fn corner_nodes(b: &ElementBlock) -> impl Iterator<Item = usize> + '_ {
    let (count, _) = corners(b.etype);
    b.conn.chunks(b.nen()).flat_map(move |el| el[..count].iter().copied())
}

/// Values at the corners of a function given by its nodal shape functions, or their derivatives,
/// if it is linear between the corners.
fn at_corners(etype: ElemType, nodal: &[f64]) -> Vec<f64> {
    let (count, sides) = corners(etype);
    let mut out = nodal[..count].to_vec();
    for (k, &(a, b)) in sides.iter().enumerate() {
        out[a] += 0.5 * nodal[count + k];
        out[b] += 0.5 * nodal[count + k];
    }
    out
}

impl Coupling {
    /// Set up the pressures of `blocks`. `stiffness` gives that of an element, `points` are the
    /// excess pressures at the Gauss points, and `nodal` those at the nodes if they are known.
    /// The pressure at the nodes in `open` is zero.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        mesh: &Mesh,
        geoms: &[Option<BlockGeometry>],
        first: usize,
        u_dof: &[[usize; 2]],
        blocks: Vec<(usize, &MaterialSpec)>,
        nodes: WaterNodes,
        stiffness: impl Fn(usize, usize) -> Stiffness,
        points: &[Vec<f64>],
        nodal: Option<&[f64]>,
        open: &BTreeSet<usize>,
    ) -> Result<Self> {
        let mut elements = Vec::new();
        let mut scale = 0.0;
        let mut mass = SparseBuilder::new(nodes.count());
        let mut load = vec![0.0; nodes.count()];
        for &(bi, material) in &blocks {
            let (b, Some(geom)) = (&mesh.blocks[bi], &geoms[bi]) else { continue };
            let (nc, _) = corners(b.etype);
            let nu = 2 * geom.nen;
            let [kxx, kxy, kyy] = material.permeability().map(|k| k / GAMMA_W);
            for e in 0..b.ne() {
                let el = b.elem(e);
                let Stiffness { water, shear } = stiffness(bi, e);
                scale += water.min(3.0 * shear);
                let p: Vec<usize> = el[..nc].iter().map(|&n| nodes.dof[n]).collect();
                let mut out = PressureElement {
                    u: el.iter().flat_map(|&n| u_dof[n]).collect(),
                    p,
                    volume: vec![0.0; nc * nu],
                    storage: vec![0.0; nc * nc],
                    flow: vec![0.0; nc * nc],
                };
                let at = |g: usize| e * geom.ngp + g;
                let shape: Vec<_> =
                    geom.n_gp.iter().map(|n| at_corners(b.etype, n)).collect();
                let size: f64 = (0..geom.ngp).map(|g| geom.wdet[at(g)]).sum();
                let mean = |a: usize| {
                    (0..geom.ngp).map(|g| shape[g][a] * geom.wdet[at(g)]).sum::<f64>() / size
                };
                let mean: Vec<f64> = (0..nc).map(mean).collect();
                let stable = matches!(b.etype, ElemType::T6 | ElemType::Q8);
                let projected = if stable { 0.0 } else { 0.5 / shear };
                for (g, n) in shape.iter().enumerate() {
                    let (w, bmat) = (geom.wdet[at(g)], &geom.b_mat[at(g)]);
                    let gx = at_corners(b.etype, &geom.dndx[at(g)]);
                    let gy = at_corners(b.etype, &geom.dndy[at(g)]);
                    for a in 0..nc {
                        for c in 0..nu {
                            let volume = bmat[c] + bmat[nu + c] + bmat[2 * nu + c];
                            out.volume[a * nu + c] += n[a] * volume * w;
                        }
                        for c in 0..nc {
                            let own = n[a] * n[c] * w;
                            let rest = (n[a] - mean[a]) * (n[c] - mean[c]) * w;
                            out.storage[a * nc + c] += own / water + projected * rest;
                            out.flow[a * nc + c] += w
                                * (gx[a] * (kxx * gx[c] + kxy * gy[c])
                                    + gy[a] * (kxy * gx[c] + kyy * gy[c]));
                            mass.add(out.p[a], out.p[c], own);
                        }
                        load[out.p[a]] += n[a] * points[bi][at(g)] * w;
                    }
                    // One point leaves a triangle's pressures undetermined.
                    if geom.ngp == 1 {
                        for a in 0..nc {
                            for c in 0..nc {
                                let exact = size * if a == c { 1.0 / 6.0 } else { 1.0 / 12.0 };
                                let more = exact - n[a] * n[c] * w;
                                mass.add(out.p[a], out.p[c], more);
                                out.storage[a * nc + c] += more * (1.0 / water + projected);
                            }
                        }
                    }
                }
                elements.push(out);
            }
        }
        scale /= elements.len().max(1) as f64;

        let mut start = SparseLU::factorize(&mass.to_csc()?)?.solve(&load)?;
        for (d, &n) in nodes.owner.iter().enumerate() {
            if let Some(p) = nodal.map(|p| p[n]).filter(|p| p.is_finite()) {
                start[d] = p;
            }
        }
        let unknown = |&n: &usize| Some(nodes.dof[n]).filter(|&d| d != usize::MAX);
        let open = open.iter().filter_map(unknown).collect();
        let blocks = blocks.iter().map(|b| b.0).collect();
        Ok(Self { first, nodes, scale, elements, blocks, start, open })
    }

    pub fn count(&self) -> usize {
        self.start.len()
    }

    /// Unknowns at the start of the stage, which follow those of the displacements.
    pub fn initial(&self) -> impl Iterator<Item = f64> + '_ {
        self.start.iter().map(|p| p / self.scale)
    }

    /// Unknowns that become zero, with the change that takes.
    pub fn prescribed(&self) -> impl Iterator<Item = (usize, f64)> + '_ {
        self.open.iter().map(|&d| (self.first + d, -self.start[d] / self.scale))
    }

    /// Add the pressures and the flow in `dt` seconds. `u` are the unknowns, and `du` is their
    /// change since the last converged state.
    pub fn assemble(
        &self,
        u: &[f64],
        du: &[f64],
        dt: f64,
        f_int: &mut [f64],
        mut k: Option<&mut SparseBuilder>,
    ) {
        let s = self.scale;
        for el in &self.elements {
            let (np, nu) = (el.p.len(), el.u.len());
            for a in 0..np {
                let row = self.first + el.p[a];
                let mut sum = 0.0;
                for c in 0..nu {
                    let volume = s * el.volume[a * nu + c];
                    f_int[el.u[c]] -= volume * u[row];
                    sum += volume * du[el.u[c]];
                    if let Some(k) = k.as_deref_mut() {
                        k.add(el.u[c], row, -volume);
                        k.add(row, el.u[c], -volume);
                    }
                }
                for c in 0..np {
                    let column = self.first + el.p[c];
                    let storage = s * s * el.storage[a * np + c];
                    let flow = s * s * dt * el.flow[a * np + c];
                    sum += storage * du[column] + flow * u[column];
                    if let Some(k) = k.as_deref_mut() {
                        k.add(row, column, -(storage + flow));
                    }
                }
                f_int[row] -= sum;
            }
        }
    }

    /// Pressure at each node [kPa], `NaN` where there is none.
    pub fn nodal(&self, mesh: &Mesh, u: &[f64]) -> Vec<f64> {
        let mut out = vec![f64::NAN; mesh.nn()];
        for &bi in &self.blocks {
            let b = &mesh.blocks[bi];
            let (nc, sides) = corners(b.etype);
            for el in b.conn.chunks(b.nen()) {
                let p = |k: usize| u[self.first + self.nodes.dof[el[k]]] * self.scale;
                (0..nc).for_each(|k| out[el[k]] = p(k));
                for (k, &(a, c)) in sides.iter().enumerate() {
                    out[el[nc + k]] = 0.5 * (p(a) + p(c));
                }
            }
        }
        out
    }

    /// Put the pressures at the Gauss points.
    pub fn write_points(
        &self,
        mesh: &Mesh,
        geoms: &[Option<BlockGeometry>],
        u: &[f64],
        points: &mut [Vec<f64>],
    ) {
        let nodal = self.nodal(mesh, u);
        for &bi in &self.blocks {
            let (b, Some(geom)) = (&mesh.blocks[bi], &geoms[bi]) else { continue };
            for (i, p) in points[bi].iter_mut().enumerate() {
                let el = b.elem(i / geom.ngp);
                *p = el.iter().zip(&geom.n_gp[i % geom.ngp]).map(|(&n, w)| w * nodal[n]).sum();
            }
        }
    }

    /// Largest pressure in size [kPa].
    pub fn largest(&self, u: &[f64]) -> f64 {
        let own = &u[self.first..self.first + self.count()];
        own.iter().fold(0.0, |m, p| p.abs().max(m)) * self.scale
    }
}
