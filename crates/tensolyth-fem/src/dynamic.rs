//! Dynamic stages: inertia, damping, absorbing and free-field boundaries, and time integration by
//! the method of Hilber, Hughes, and Taylor (Newmark's for a factor of 0).
//!
//! With a rigid base, displacements are relative to it and its acceleration acts on the mass. With a
//! compliant one they are absolute, and the motion comes in as a traction on the base.

use crate::assembly::{edge_key, DofMap};
use crate::elements::{edge_shape_1d, gauss_1d, BlockGeometry};
use crate::linsolve::{CscMatrix, SparseBuilder, SparseLU};
use crate::springs::{add_edge_matrix, edge_points, EdgePoint};
use serde::{Deserialize, Serialize};
use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};
use tensolyth_core::{Analysis, ElemType, Result, Tangent4, TensoLythError};
use tensolyth_model::{Dynamics, LinerSpec, Mesh};

/// Motion of the watched positions, and the largest acceleration everywhere.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct DynamicHistory {
    /// Ends of the time steps since the start of the stage [s].
    pub time: Vec<f64>,
    /// `[ux, uy, vx, vy, ax, ay]` at each time by name. Accelerations are absolute, displacements
    /// and velocities relative to a rigid base.
    pub points: BTreeMap<String, Vec<[f64; 6]>>,
    /// Largest absolute acceleration of each node [m/s^2].
    pub peak_acceleration: Vec<f64>,
}

/// Small-strain stiffness and density of a ground element.
#[derive(Clone, Copy)]
pub(crate) struct Ground {
    pub stiffness: Tangent4,
    pub density: f64,
}

impl Ground {
    /// Resistance to waves across (`normal`) and along a surface [kPa per m/s].
    fn impedance(&self, normal: [f64; 2]) -> [f64; 2] {
        let [nx, ny] = normal;
        let d = &self.stiffness;
        let d_nn = nx.powi(4) * d[0][0]
            + ny.powi(4) * d[1][1]
            + 2.0 * nx * nx * ny * ny * (d[0][1] + 2.0 * d[3][3])
            + 4.0 * nx * ny * (nx * nx * d[0][3] + ny * ny * d[1][3]);
        [d_nn, d[3][3]].map(|m| (m * self.density).max(0.0).sqrt())
    }
}

#[derive(Clone)]
pub(crate) struct MotionState {
    pub v: Vec<f64>,
    pub a: Vec<f64>,
    /// Internal, damping, and base forces at the end of the last step.
    held: Vec<f64>,
    columns: Vec<ColumnState>,
}

#[derive(Clone)]
struct ColumnState {
    u: Vec<f64>,
    v: Vec<f64>,
    a: Vec<f64>,
    held: Vec<f64>,
}

/// Ground beyond a side of the model, whose level ground moves the same way at every x. It has two
/// unknowns per node of the side, which numbers them.
struct Column {
    dofs: Vec<usize>,
    mass: CscMatrix,
    damping: CscMatrix,
    stiffness: CscMatrix,
    /// Forces of a unit base velocity or acceleration along x and y.
    drive: [Vec<f64>; 2],
    fixed: Vec<bool>,
    /// Forces on the side of the model from the displacements of the column.
    traction: CscMatrix,
    /// The same from its velocities.
    dashpot: CscMatrix,
    solver: RefCell<Option<(f64, SparseLU)>>,
}

/// Factors of the time integration.
#[derive(Clone, Copy)]
struct Scheme {
    alpha: f64,
    beta: f64,
    gamma: f64,
}

impl Scheme {
    fn new(alpha: f64) -> Self {
        Self { alpha, beta: 0.25 * (1.0 - alpha).powi(2), gamma: 0.5 - alpha }
    }

    /// Velocity and acceleration after moving by `du` in `dt`.
    fn advance(&self, du: f64, v: f64, a: f64, dt: f64) -> (f64, f64) {
        let next = du / (self.beta * dt * dt) - v / (self.beta * dt) - (0.5 / self.beta - 1.0) * a;
        (v + dt * ((1.0 - self.gamma) * a + self.gamma * next), next)
    }
}

pub(crate) struct Motion<'a> {
    spec: &'a Dynamics,
    scheme: Scheme,
    mass: CscMatrix,
    damping: CscMatrix,
    drive: [Vec<f64>; 2],
    columns: Vec<Column>,
}

fn add_vec(to: &mut [f64], by: &[f64], factor: f64) {
    to.iter_mut().zip(by).for_each(|(t, b)| *t += factor * b);
}

impl<'a> Motion<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        spec: &'a Dynamics,
        mesh: &Mesh,
        geoms: &[Option<BlockGeometry>],
        dm: &DofMap,
        interior: &HashMap<(usize, usize), [f64; 2]>,
        ground: &BTreeMap<usize, Vec<Ground>>,
        liners: &BTreeMap<String, LinerSpec>,
        is_fixed: &dyn Fn(usize) -> bool,
    ) -> Result<Self> {
        let mut mass = SparseBuilder::new(dm.ndof);
        let mut damping = SparseBuilder::new(dm.ndof);
        let [by_mass, by_stiffness] = spec.rayleigh;
        for (&bi, elements) in ground {
            let (b, Some(geom)) = (&mesh.blocks[bi], &geoms[bi]) else { continue };
            for (e, soil) in elements.iter().enumerate() {
                let el = b.elem(e);
                for g in 0..geom.ngp {
                    let w = geom.wdet[e * geom.ngp + g];
                    let n = &geom.n_gp[g];
                    for i in 0..geom.nen {
                        for j in 0..geom.nen {
                            let m = w * soil.density * n[i] * n[j];
                            for k in 0..2 {
                                mass.add(dm.u_dof[el[i]][k], dm.u_dof[el[j]][k], m);
                            }
                        }
                    }
                }
                if by_stiffness > 0.0 {
                    let count = 2 * geom.nen;
                    for g in 0..geom.ngp {
                        let (w, bm) = (geom.wdet[e * geom.ngp + g], &geom.b_mat[e * geom.ngp + g]);
                        for j in 0..count {
                            let db: [f64; 4] = std::array::from_fn(|r| {
                                (0..4).map(|k| soil.stiffness[r][k] * bm[k * count + j]).sum()
                            });
                            for i in 0..count {
                                let v: f64 = (0..4).map(|r| bm[r * count + i] * db[r]).sum();
                                let dof = |a: usize| dm.u_dof[el[a / 2]][a % 2];
                                damping.add(dof(i), dof(j), by_stiffness * w * v);
                            }
                        }
                    }
                }
            }
        }
        for b in mesh.blocks.iter().filter(|b| b.etype == ElemType::Beam2) {
            let Some(liner) = b.tag.as_ref().and_then(|t| liners.get(t)) else { continue };
            for el in b.conn.chunks(2) {
                let (p, q) = (mesh.coords[el[0]], mesh.coords[el[1]]);
                let half = 0.5 * liner.unit_weight * liner.a * (q[0] - p[0]).hypot(q[1] - p[1]);
                for d in el.iter().flat_map(|&n| dm.u_dof[n]) {
                    mass.add(d, d, half / tensolyth_core::GRAVITY);
                }
            }
        }

        // Ground behind the edges of a set.
        let mut behind: HashMap<(usize, usize), Ground> = HashMap::new();
        for (&bi, elements) in ground {
            let b = &mesh.blocks[bi];
            let nc = if matches!(b.etype, ElemType::Q4 | ElemType::Q8) { 4 } else { 3 };
            for (el, soil) in b.conn.chunks(b.nen()).zip(elements) {
                for i in 0..nc {
                    behind.insert(edge_key(el[i], el[(i + 1) % nc]), *soil);
                }
            }
        }
        let edges_of = |set: &String| -> Vec<(&Vec<usize>, Ground)> {
            let edges = mesh.edge_sets.get(set).into_iter().flatten();
            edges.filter_map(|e| Some((e, *behind.get(&edge_key(e[0], e[1]))?))).collect()
        };
        let points = |edge: &[usize]| edge_points(mesh, Analysis::PlaneStrain, edge, interior);

        let mut drive = [vec![0.0; dm.ndof], vec![0.0; dm.ndof]];
        for set in spec.open_edges() {
            for (edge, soil) in edges_of(set) {
                for p in points(edge) {
                    let c = across_and_along(p.normal, soil.impedance(p.normal));
                    add_edge_matrix(&mut damping, dm, edge, &p, c);
                    if spec.compliant_base.as_ref() == Some(set) {
                        for (n, shape) in edge.iter().zip(&p.shape) {
                            for k in 0..2 {
                                for i in 0..2 {
                                    drive[k][dm.u_dof[*n][i]] -= p.weight * shape * c[i][k];
                                }
                            }
                        }
                    }
                }
            }
        }
        let mass = mass.to_csc()?;
        let mut all_damping = damping;
        add_matrix(&mut all_damping, &mass, by_mass);
        if spec.compliant_base.is_none() {
            for (k, drive) in drive.iter_mut().enumerate() {
                let mut unit = vec![0.0; dm.ndof];
                dm.u_dof.iter().filter(|d| d[0] != usize::MAX).for_each(|d| unit[d[k]] = 1.0);
                *drive = mass.mul_vec(&unit);
            }
        }
        let columns = spec
            .free_field
            .iter()
            .map(|set| Column::new(spec, mesh, dm, set, &edges_of(set), &points, is_fixed));
        Ok(Self {
            spec,
            scheme: Scheme::new(spec.hht),
            columns: columns.collect::<Result<_>>()?,
            mass,
            damping: all_damping.to_csc()?,
            drive,
        })
    }

    /// Rest, with the internal forces `f_int`.
    pub fn at_rest(&self, f_int: &[f64]) -> MotionState {
        let rest = |n: usize| vec![0.0; n];
        let mut held = f_int.to_vec();
        self.add_base(&self.drive, 0.0, &mut held);
        let columns = self.columns.iter().map(|c| {
            let n = c.dofs.len();
            let mut held = rest(n);
            self.add_base(&c.drive, 0.0, &mut held);
            ColumnState { u: rest(n), v: rest(n), a: rest(n), held }
        });
        MotionState { v: rest(f_int.len()), a: rest(f_int.len()), held, columns: columns.collect() }
    }

    fn add_base(&self, drive: &[Vec<f64>; 2], time: f64, to: &mut [f64]) {
        let motion = match self.spec.compliant_base {
            None => self.spec.acceleration(time),
            Some(_) => self.spec.velocity(time),
        };
        for (by, factor) in drive.iter().zip(motion) {
            if factor != 0.0 {
                add_vec(to, by, factor);
            }
        }
    }

    /// Turn the internal forces at the displacements `u` into those that balance the external ones
    /// at the end of a step of `dt` up to `time`, and add their derivatives to `k`. `du` is the
    /// movement in the step and `load` the change of the external forces in it.
    #[allow(clippy::too_many_arguments)]
    pub fn assemble(
        &self,
        before: &MotionState,
        du: &[f64],
        load: impl Fn(usize) -> f64,
        time: f64,
        dt: f64,
        f_int: &mut [f64],
        k: Option<CscMatrix>,
    ) -> Result<(MotionState, Option<CscMatrix>)> {
        let Scheme { alpha, beta, gamma } = self.scheme;
        if dt <= 0.0 {
            // The state at the start of a step, for the reactions.
            f_int.copy_from_slice(&before.held);
            add_vec(f_int, &self.mass.mul_vec(&before.a), 1.0);
            return Ok((before.clone(), k));
        }
        let columns: Vec<ColumnState> = self
            .columns
            .iter()
            .zip(&before.columns)
            .map(|(c, s)| c.step(self, s, time, dt))
            .collect::<Result<_>>()?;
        let (v, a): (Vec<f64>, Vec<f64>) =
            (0..du.len()).map(|d| self.scheme.advance(du[d], before.v[d], before.a[d], dt)).unzip();
        let mut held = f_int.to_vec();
        add_vec(&mut held, &self.damping.mul_vec(&v), 1.0);
        self.add_base(&self.drive, time, &mut held);
        for (column, state) in self.columns.iter().zip(&columns) {
            let mut push = column.traction.mul_vec(&state.u);
            add_vec(&mut push, &column.traction.mul_vec(&state.v), self.spec.rayleigh[1]);
            add_vec(&mut push, &column.dashpot.mul_vec(&state.v), 1.0);
            column.dofs.iter().zip(push).for_each(|(&d, p)| held[d] -= p);
        }
        let inertia = self.mass.mul_vec(&a);
        for d in 0..f_int.len() {
            f_int[d] = inertia[d] + (1.0 + alpha) * held[d] - alpha * (before.held[d] + load(d));
        }
        let k = k.map(|k| {
            let mut sum =
                SparseBuilder::with_capacity(k.n, k.values.len() + 2 * self.mass.values.len());
            add_matrix(&mut sum, &k, 1.0 + alpha);
            add_matrix(&mut sum, &self.mass, 1.0 / (beta * dt * dt));
            add_matrix(&mut sum, &self.damping, (1.0 + alpha) * gamma / (beta * dt));
            sum.to_csc()
        });
        Ok((MotionState { v, a, held, columns }, k.transpose()?))
    }

    /// Acceleration of the frame that displacements are measured in.
    pub fn frame(&self, time: f64) -> [f64; 2] {
        match self.spec.compliant_base {
            None => self.spec.acceleration(time),
            Some(_) => [0.0; 2],
        }
    }
}

fn add_matrix(to: &mut SparseBuilder, m: &CscMatrix, factor: f64) {
    for c in 0..m.n {
        for p in m.col_ptr[c]..m.col_ptr[c + 1] {
            to.add(m.row_idx[p], c, factor * m.values[p]);
        }
    }
}

/// Matrix that acts by the first factor along the unit vector `n` and by the second across it.
fn across_and_along(n: [f64; 2], [across, along]: [f64; 2]) -> [[f64; 2]; 2] {
    let t = [-n[1], n[0]];
    std::array::from_fn(|i| std::array::from_fn(|j| across * n[i] * n[j] + along * t[i] * t[j]))
}

impl Column {
    fn new(
        spec: &Dynamics,
        mesh: &Mesh,
        dm: &DofMap,
        set: &str,
        edges: &[(&Vec<usize>, Ground)],
        points: &dyn Fn(&[usize]) -> Vec<EdgePoint>,
        is_fixed: &dyn Fn(usize) -> bool,
    ) -> Result<Self> {
        let fail =
            |what: &str| Err(TensoLythError::Model(format!("free field at '{set}': {what}")));
        if edges.is_empty() {
            return fail("there is no active ground along it");
        }
        let mut dofs: Vec<usize> = Vec::new();
        let mut local: HashMap<usize, usize> = HashMap::new();
        let mut lowest = edges[0].0[0];
        for &n in edges.iter().flat_map(|(e, _)| e.iter()) {
            for d in dm.u_dof[n] {
                local.entry(d).or_insert_with(|| {
                    dofs.push(d);
                    dofs.len() - 1
                });
            }
            if mesh.coords[n][1] < mesh.coords[lowest][1] {
                lowest = n;
            }
        }
        let n = dofs.len();
        let [by_mass, by_stiffness] = spec.rayleigh;
        let new = || SparseBuilder::new(n);
        let (mut mass, mut damping, mut stiffness) = (new(), new(), new());
        let (mut traction, mut dashpot) = (new(), new());
        for (edge, soil) in edges {
            let (p, q) = (mesh.coords[edge[0]], mesh.coords[edge[1]]);
            if (q[0] - p[0]).abs() > 0.02 * (q[1] - p[1]).abs() {
                return fail("the side must be vertical");
            }
            let side = points(edge).first().map_or(1.0, |p| p.normal[0].signum());
            let [across, along] = soil.impedance([1.0, 0.0]);
            let c = &soil.stiffness;
            for (s, w) in gauss_1d(3) {
                let (shape, slope) = edge_shape_1d(edge.len(), s);
                let dy: f64 = edge.iter().zip(&slope).map(|(&n, d)| d * mesh.coords[n][1]).sum();
                let w = w * dy.abs();
                for (i, &a) in edge.iter().enumerate() {
                    for (j, &b) in edge.iter().enumerate() {
                        let at = |n: usize, k: usize| local[&dm.u_dof[n][k]];
                        let (nn, bb, nb) = (
                            w * shape[i] * shape[j],
                            w * slope[i] * slope[j] / (dy * dy),
                            w * shape[i] * slope[j] / dy,
                        );
                        for (k, m) in [c[3][3], c[1][1]].into_iter().enumerate() {
                            mass.add(at(a, k), at(b, k), soil.density * nn);
                            stiffness.add(at(a, k), at(b, k), m * bb);
                        }
                        if c[1][3] != 0.0 {
                            stiffness.add(at(a, 0), at(b, 1), c[1][3] * bb);
                            stiffness.add(at(a, 1), at(b, 0), c[1][3] * bb);
                        }
                        // Shear stress pulls the side up or down, and level stress pushes it.
                        traction.add(at(a, 1), at(b, 0), side * c[3][3] * nb);
                        traction.add(at(a, 0), at(b, 1), side * c[0][1] * nb);
                        if c[0][3] != 0.0 {
                            traction.add(at(a, 0), at(b, 0), side * c[0][3] * nb);
                        }
                        if c[1][3] != 0.0 {
                            traction.add(at(a, 1), at(b, 1), side * c[1][3] * nb);
                        }
                        dashpot.add(at(a, 0), at(b, 0), across * nn);
                        dashpot.add(at(a, 1), at(b, 1), along * nn);
                    }
                }
            }
        }
        let mut fixed = vec![false; n];
        let mut drive = [vec![0.0; n], vec![0.0; n]];
        let base = dm.u_dof[lowest].map(|d| local[&d]);
        let bottom = edges.iter().find(|(e, _)| e.contains(&lowest)).map_or(edges[0].1, |e| e.1);
        let mass = mass.to_csc()?;
        if spec.compliant_base.is_some() {
            let [across, along] = bottom.impedance([0.0, 1.0]);
            for (k, c) in [along, across].into_iter().enumerate() {
                damping.add(base[k], base[k], c);
                drive[k][base[k]] = -c;
            }
        } else {
            if !dm.u_dof[lowest].iter().any(|&d| is_fixed(d)) {
                return fail("its lowest node must rest on a rigid or compliant base");
            }
            base.iter().for_each(|&b| fixed[b] = true);
            for (k, drive) in drive.iter_mut().enumerate() {
                let mut unit = vec![0.0; n];
                (0..n).filter(|i| i % 2 == k).for_each(|i| unit[i] = 1.0);
                *drive = mass.mul_vec(&unit);
            }
        }
        let stiffness = stiffness.to_csc()?;
        add_matrix(&mut damping, &mass, by_mass);
        add_matrix(&mut damping, &stiffness, by_stiffness);
        Ok(Self {
            dofs,
            mass,
            damping: damping.to_csc()?,
            stiffness,
            drive,
            fixed,
            traction: traction.to_csc()?,
            dashpot: dashpot.to_csc()?,
            solver: RefCell::new(None),
        })
    }

    fn step(
        &self,
        motion: &Motion,
        before: &ColumnState,
        time: f64,
        dt: f64,
    ) -> Result<ColumnState> {
        let scheme = motion.scheme;
        let Scheme { alpha, beta, gamma } = scheme;
        let n = self.dofs.len();
        let state = |du: &[f64]| {
            let (v, a): (Vec<f64>, Vec<f64>) =
                (0..n).map(|d| scheme.advance(du[d], before.v[d], before.a[d], dt)).unzip();
            let u: Vec<f64> = before.u.iter().zip(du).map(|(u, d)| u + d).collect();
            let mut held = self.stiffness.mul_vec(&u);
            add_vec(&mut held, &self.damping.mul_vec(&v), 1.0);
            motion.add_base(&self.drive, time, &mut held);
            ColumnState { u, v, a, held }
        };
        let still = state(&vec![0.0; n]);
        let mut rest = self.mass.mul_vec(&still.a);
        add_vec(&mut rest, &still.held, 1.0 + alpha);
        add_vec(&mut rest, &before.held, -alpha);
        for (r, _) in rest.iter_mut().zip(&self.fixed).filter(|(_, fixed)| **fixed) {
            *r = 0.0;
        }
        rest.iter_mut().for_each(|r| *r = -*r);
        let mut solver = self.solver.borrow_mut();
        if solver.as_ref().is_none_or(|(of, _)| (of - dt).abs() > 1e-9 * dt) {
            let mut sum = SparseBuilder::new(n);
            add_matrix(&mut sum, &self.mass, 1.0 / (beta * dt * dt));
            add_matrix(&mut sum, &self.damping, (1.0 + alpha) * gamma / (beta * dt));
            add_matrix(&mut sum, &self.stiffness, 1.0 + alpha);
            let free = |i: usize| !self.fixed[i];
            let mut held = SparseBuilder::new(n);
            for i in 0..sum.vals.len() {
                if free(sum.rows[i]) && free(sum.cols[i]) {
                    held.add(sum.rows[i], sum.cols[i], sum.vals[i]);
                }
            }
            (0..n).filter(|&i| !free(i)).for_each(|i| held.add(i, i, 1.0));
            *solver = Some((dt, SparseLU::factorize(&held.to_csc()?)?));
        }
        let Some((_, lu)) = solver.as_ref() else { unreachable!() };
        Ok(state(&lu.solve(&rest)?))
    }
}
