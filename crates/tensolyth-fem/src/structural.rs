//! Structural and interface elements:
//! - Timoshenko `BEAM2` (exact Przemieniecki 1968 stiffness, zero shear locking, self-weight), a
//!   ring with hoop forces in axisymmetric models
//! - `BAR2` end-anchored bolt/anchor (incremental elasto-plastic history, pretension, yield)
//! - `BOND4` embedded bonded bar with incremental elasto-plastic bond-slip & pretension
//! - `TENDON3` unbonded tieback free-length tendon in series with `BOND4`
//! - `IFACE4`/`IFACE6` zero-thickness Goodman interface (exact dilatant return mapping with
//!   persistent plastic slip/uplift history & joint pore water pressure) + `UnilateralNormal`

use crate::assembly::DofMap;
use crate::elements::{edge_shape_1d, gauss_1d};
use crate::linsolve::SparseBuilder;
use tensolyth_core::{Analysis, ElemType, PlasticFlag, Result, Stress4, TensoLythError};
use tensolyth_model::{BoltSpec, ElementBlock, InterfaceLaw, InterfaceSpec, LinerSpec, Mesh};

/// Shear strength gained per unit of compression just after an interface closes. Where friction and
/// adhesion give less, they govern.
const SEPARATION_SLOPE: f64 = 1.5;

/// End forces `[N, V, M]` at start and end of each `BEAM2` element.
pub type BeamEndForces = [[f64; 3]; 2];

/// Compute Przemieniecki (1968) exact Timoshenko beam 6x6 global stiffness matrix and
/// local force recovery for a single `BEAM2` element.
pub fn beam2_stiffness_and_forces(
    p0: [f64; 2],
    p1: [f64; 2],
    spec: &LinerSpec,
    u_elem: &[f64; 6],
) -> Result<([[f64; 6]; 6], BeamEndForces, [f64; 6])> {
    let dx = p1[0] - p0[0];
    let dy = p1[1] - p0[1];
    let l = dx.hypot(dy);
    if l <= 1e-12 {
        return Err(TensoLythError::Mesh("zero-length BEAM2 element".into()));
    }
    let c = dx / l;
    let s = dy / l;

    // Plane-strain effective modulus E_eff = E / (1 - nu^2).
    let e_eff = spec.e / (1.0 - spec.nu * spec.nu);
    let ea = e_eff * spec.a;
    let ei = e_eff * spec.i;
    let g = spec.e / (2.0 * (1.0 + spec.nu));
    let phi = if spec.a_s > 0.0 { 12.0 * ei / (g * spec.a_s * l * l) } else { 0.0 };
    let op = 1.0 + phi;
    let k_ax = ea / l;
    let k_12 = 12.0 * ei / (op * l * l * l);
    let k_6 = 6.0 * ei / (op * l * l);
    let k_4 = (4.0 + phi) * ei / (op * l);
    let k_2 = (2.0 - phi) * ei / (op * l);

    let k_loc = [
        [k_ax, 0.0, 0.0, -k_ax, 0.0, 0.0],
        [0.0, k_12, k_6, 0.0, -k_12, k_6],
        [0.0, k_6, k_4, 0.0, -k_6, k_2],
        [-k_ax, 0.0, 0.0, k_ax, 0.0, 0.0],
        [0.0, -k_12, -k_6, 0.0, k_12, -k_6],
        [0.0, k_6, k_2, 0.0, -k_6, k_4],
    ];

    // Transformation T (local = T * global). Turning a node moves an axis on its left backwards.
    let e = spec.offset;
    let t = [
        [c, s, -e, 0.0, 0.0, 0.0],
        [-s, c, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, c, s, -e],
        [0.0, 0.0, 0.0, -s, c, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
    ];

    let mut u_loc = [0.0; 6];
    for i in 0..6 {
        for j in 0..6 {
            u_loc[i] += t[i][j] * u_elem[j];
        }
    }
    let mut f_loc = [0.0; 6];
    for i in 0..6 {
        for j in 0..6 {
            f_loc[i] += k_loc[i][j] * u_loc[j];
        }
    }
    let mut f_glob = [0.0; 6];
    for i in 0..6 {
        for j in 0..6 {
            f_glob[i] += t[j][i] * f_loc[j];
        }
    }

    let mut kt = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            let mut sum = 0.0;
            for m in 0..6 {
                sum += k_loc[i][m] * t[m][j];
            }
            kt[i][j] = sum;
        }
    }
    let mut k_glob = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            let mut sum = 0.0;
            for m in 0..6 {
                sum += t[m][i] * kt[m][j];
            }
            k_glob[i][j] = sum;
        }
    }

    let end_forces = [[-f_loc[0], -f_loc[1], -f_loc[2]], [f_loc[3], f_loc[4], f_loc[5]]];
    Ok((k_glob, end_forces, f_glob))
}

/// What the hoop direction adds to a `BEAM2` element of an axisymmetric model, which is a ring.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct RingForces {
    /// Hoop force and hoop moment `[N, M]` at both ends, per metre along the element.
    pub hoop: [[f64; 2]; 2],
    /// Shares of `N` and `M` along the element that come from the hoop strain.
    along: [[f64; 2]; 2],
    /// Internal nodal forces for one radian from all of the above.
    nodal: [f64; 6],
}

/// Stiffness and forces of a `BEAM2` ring besides those of `beam2_stiffness_and_forces`, for one
/// radian. Together they are a shell of revolution: `N = C (e + nu h)`, with `h = u_r / r` around
/// the axis and `e` along the element, and the moments alike with the turn `c theta / r`.
fn ring_stiffness_and_forces(
    p0: [f64; 2],
    p1: [f64; 2],
    spec: &LinerSpec,
    u_elem: &[f64; 6],
) -> ([[f64; 6]; 6], RingForces) {
    let l = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
    let (c, s) = ((p1[0] - p0[0]) / l, (p1[1] - p0[1]) / l);
    let e_eff = spec.e / (1.0 - spec.nu * spec.nu);
    let (membrane, bending) = (e_eff * spec.a, e_eff * spec.i);
    let g = spec.e / (2.0 * (1.0 + spec.nu));
    let phi = if spec.a_s > 0.0 { 12.0 * bending / (g * spec.a_s * l * l) } else { 0.0 };
    let o = spec.offset;
    // Turns nodal displacements into those along and across the element.
    let local = |along: [f64; 2], across: [f64; 4]| -> [f64; 6] {
        let [u0, u1] = along;
        let [w0, t0, w1, t1] = across;
        [
            c * u0 - s * w0,
            s * u0 + c * w0,
            t0 - o * u0,
            c * u1 - s * w1,
            s * u1 + c * w1,
            t1 - o * u1,
        ]
    };
    // Strain along the element, radial displacement, curvature, and `c theta` at the share `x`.
    let rows = |x: f64| -> [[f64; 6]; 4] {
        let op = 1.0 + phi;
        let w = [
            (1.0 - 3.0 * x * x + 2.0 * x.powi(3) + phi * (1.0 - x)) / op,
            l * (x - 2.0 * x * x + x.powi(3) + 0.5 * phi * (x - x * x)) / op,
            (3.0 * x * x - 2.0 * x.powi(3) + phi * x) / op,
            l * (x.powi(3) - x * x - 0.5 * phi * (x - x * x)) / op,
        ];
        let turn = [
            6.0 * (x * x - x) / (l * op),
            (1.0 - 4.0 * x + 3.0 * x * x + phi * (1.0 - x)) / op,
            6.0 * (x - x * x) / (l * op),
            (3.0 * x * x - 2.0 * x + phi * x) / op,
        ];
        let bend = [
            6.0 * (2.0 * x - 1.0) / (l * l * op),
            (6.0 * x - 4.0 - phi) / (l * op),
            6.0 * (1.0 - 2.0 * x) / (l * l * op),
            (6.0 * x - 2.0 + phi) / (l * op),
        ];
        [
            local([-1.0 / l, 1.0 / l], [0.0; 4]),
            local([c * (1.0 - x), c * x], w.map(|v| -s * v)),
            local([0.0; 2], bend),
            local([0.0; 2], turn.map(|v| c * v)),
        ]
    };
    // Of the middle of the section, which may be off the line.
    let radius = |x: f64| p0[0] + x * (p1[0] - p0[0]) - s * o;
    let least = 1e-9 * l;
    let middle = radius(0.5).max(0.0);

    let mut k = [[0.0; 6]; 6];
    for (at, weight) in gauss_1d(3) {
        let x = 0.5 * (1.0 + at);
        let r = radius(x);
        if r <= least {
            continue;
        }
        let [stretch, out, bend, turn] = rows(x);
        let w = 0.5 * l * weight;
        // The stiffness along the element is that at the radius of its middle. Near the axis, it
        // matters where along the element it bends.
        let shift = r - middle;
        for i in 0..6 {
            for j in 0..6 {
                k[i][j] += w
                    * (membrane
                        * (shift * stretch[i] * stretch[j]
                            + out[i] * out[j] / r
                            + spec.nu * (stretch[i] * out[j] + out[i] * stretch[j]))
                        + bending
                            * (shift * bend[i] * bend[j]
                                + turn[i] * turn[j] / r
                                + spec.nu * (bend[i] * turn[j] + turn[i] * bend[j])));
            }
        }
    }
    let dot = |row: &[f64; 6]| row.iter().zip(u_elem).map(|(a, b)| a * b).sum::<f64>();
    let mut forces = RingForces { nodal: k.map(|row| dot(&row)), ..Default::default() };
    for (end, x) in [0.0, 1.0].into_iter().enumerate() {
        let [stretch, out, bend, turn] = rows(x).map(|row| dot(&row));
        let r = radius(x);
        // On the axis, both directions deform alike.
        let (h, k_h) = if r > least { (out / r, turn / r) } else { (stretch, bend) };
        forces.hoop[end] = [membrane * (h + spec.nu * stretch), bending * (k_h + spec.nu * bend)];
        forces.along[end] = [membrane * spec.nu * h, bending * spec.nu * k_h];
    }
    (k, forces)
}

/// Forces in the elements of a liner. `rings` is empty in plane strain.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BeamForces {
    pub ends: Vec<BeamEndForces>,
    pub rings: Vec<RingForces>,
}

#[inline]
fn seg_radius_factor(analysis: Analysis, p0: [f64; 2], p1: [f64; 2]) -> f64 {
    if analysis == Analysis::Axisymmetric {
        (0.5 * (p0[0] + p1[0])).max(0.0)
    } else {
        1.0
    }
}

#[inline]
fn liner_radius_factor(analysis: Analysis, p0: [f64; 2], p1: [f64; 2], offset: f64) -> f64 {
    if analysis == Analysis::Axisymmetric {
        let l = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
        let s = if l > 1e-12 { (p1[1] - p0[1]) / l } else { 0.0 };
        (0.5 * (p0[0] + p1[0]) - s * offset).max(0.0)
    } else {
        1.0
    }
}

/// Assemble gravity + seismic self-weight of active `BEAM2` liners into `f_ext`.
#[allow(clippy::too_many_arguments)]
pub fn add_liner_body_forces(
    mesh: &Mesh,
    block: &ElementBlock,
    spec: &LinerSpec,
    analysis: Analysis,
    dm: &DofMap,
    kh: f64,
    kv: f64,
    f_ext: &mut [f64],
) {
    if spec.unit_weight == 0.0 || spec.a == 0.0 {
        return;
    }
    let w_per_len = spec.unit_weight * spec.a;
    for e in 0..block.ne() {
        let el = block.elem(e);
        let p0 = mesh.coords[el[0]];
        let p1 = mesh.coords[el[1]];
        let l = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
        if l <= 1e-12 {
            continue;
        }
        let r_fac = liner_radius_factor(analysis, p0, p1, spec.offset);
        let half_mass = 0.5 * w_per_len * l * r_fac;
        let fx = half_mass * kh;
        let fy = -half_mass * (1.0 - kv);
        for &nid in &[el[0], el[1]] {
            let d = dm.u_dof[nid];
            if d[0] != usize::MAX {
                f_ext[d[0]] += fx;
                f_ext[d[1]] += fy;
            }
            // Weight beside the line also turns it.
            let turn = dm.rz_dof[nid];
            if turn != usize::MAX {
                let (c, s) = ((p1[0] - p0[0]) / l, (p1[1] - p0[1]) / l);
                f_ext[turn] -= spec.offset * (s * fy + c * fx);
            }
        }
    }
}

/// Assemble active `BEAM2` block into global tangent `k_builder` and internal force `f_int`.
///
/// `locked` holds the forces the elements carry at `u_rel = 0`, if any.
#[allow(clippy::too_many_arguments)]
pub fn assemble_beams(
    mesh: &Mesh,
    block: &ElementBlock,
    spec: &LinerSpec,
    analysis: Analysis,
    dm: &DofMap,
    u_rel: &[f64],
    locked: Option<&BeamForces>,
    k_builder: Option<&mut SparseBuilder>,
    f_int: &mut [f64],
) -> Result<BeamForces> {
    let mut forces = BeamForces::default();
    let mut kb = k_builder;
    for e in 0..block.ne() {
        let el = block.elem(e);
        let n0 = el[0];
        let n1 = el[1];
        let dofs = [
            dm.u_dof[n0][0],
            dm.u_dof[n0][1],
            dm.rz_dof[n0],
            dm.u_dof[n1][0],
            dm.u_dof[n1][1],
            dm.rz_dof[n1],
        ];
        let mut ue = [0.0; 6];
        for i in 0..6 {
            if dofs[i] != usize::MAX {
                ue[i] = u_rel[dofs[i]];
            }
        }
        let p0 = mesh.coords[n0];
        let p1 = mesh.coords[n1];
        let r_fac = liner_radius_factor(analysis, p0, p1, spec.offset);
        let (kg, mut ef, mut fg) = beam2_stiffness_and_forces(p0, p1, spec, &ue)?;
        let ring = (analysis == Analysis::Axisymmetric)
            .then(|| ring_stiffness_and_forces(p0, p1, spec, &ue));
        let locked_ring = locked.and_then(|l| l.rings.get(e)).copied().unwrap_or_default();
        if let Some(locked) = locked.and_then(|l| l.ends.get(e)) {
            let l = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
            let (c, s) = ((p1[0] - p0[0]) / l, (p1[1] - p0[1]) / l);
            for (end, sign) in [(0, -1.0), (1, 1.0)] {
                // The ring brings its own share of these forces.
                let [n0, m0] = locked_ring.along[end];
                let [n, v, m] = [locked[end][0] - n0, locked[end][1], locked[end][2] - m0];
                fg[3 * end] += sign * (c * n - s * v);
                fg[3 * end + 1] += sign * (s * n + c * v);
                fg[3 * end + 2] += sign * (m - spec.offset * n);
                for (f, f0) in ef[end].iter_mut().zip([n, v, m]) {
                    *f += f0;
                }
            }
        }
        let mut k_ring = [[0.0; 6]; 6];
        let mut f_ring = [0.0; 6];
        if let Some((k, mut now)) = ring {
            for (a, b) in now.nodal.iter_mut().zip(locked_ring.nodal) {
                *a += b;
            }
            let ends = now.hoop.as_flattened_mut().iter_mut();
            ends.zip(locked_ring.hoop.as_flattened()).for_each(|(a, b)| *a += b);
            let along = now.along.as_flattened_mut().iter_mut();
            along.zip(locked_ring.along.as_flattened()).for_each(|(a, b)| *a += b);
            for (end, [n, m]) in ef.iter_mut().zip(now.along) {
                end[0] += n;
                end[2] += m;
            }
            (k_ring, f_ring) = (k, now.nodal);
            forces.rings.push(now);
        }
        forces.ends.push(ef);
        for i in 0..6 {
            if dofs[i] != usize::MAX {
                f_int[dofs[i]] += fg[i] * r_fac + f_ring[i];
            }
        }
        if let Some(ref mut b) = kb {
            for i in 0..6 {
                if dofs[i] == usize::MAX {
                    continue;
                }
                for j in 0..6 {
                    if dofs[j] != usize::MAX {
                        b.add(dofs[i], dofs[j], kg[i][j] * r_fac + k_ring[i][j]);
                    }
                }
            }
        }
    }
    Ok(forces)
}

/// Forces and moments in the elements of a liner that yields, and how far its ends have turned
/// plastically [rad].
#[derive(Debug, Clone, Default)]
pub struct HingedBeams {
    pub forces: Vec<BeamEndForces>,
    pub hinges: Vec<[f64; 2]>,
}

/// Bring the forces `trial` back to the sides `a . s <= limit` along the shortest way in the energy
/// of the stiffness `k`. Returns the forces, the plastic deformation, and the remaining stiffness.
#[allow(clippy::type_complexity)]
fn return_to_sides(
    k: [[f64; 3]; 3],
    trial: [f64; 3],
    sides: &[([f64; 3], f64)],
) -> Option<([f64; 3], [f64; 3], [[f64; 3]; 3])> {
    let dot = |a: &[f64; 3], b: &[f64; 3]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let through = |a: &[f64; 3]| k.map(|row| dot(&row, a));
    let scale = sides.iter().map(|s| s.1.abs()).fold(1e-9, f64::max);
    let mut active: Vec<usize> = Vec::new();
    for _ in 0..200 {
        // Multipliers of the active sides: `(A k A^T) m = A trial - limit`.
        let n = active.len();
        let mut m = vec![vec![0.0; 2 * n + 1]; n];
        for (i, &si) in active.iter().enumerate() {
            let ka = through(&sides[si].0);
            for (j, &sj) in active.iter().enumerate() {
                m[i][j] = dot(&sides[sj].0, &ka);
            }
            m[i][n + i] = 1.0;
            m[i][2 * n] = dot(&sides[si].0, &trial) - sides[si].1;
        }
        let largest = m.iter().enumerate().map(|(i, r)| r[i]).fold(0.0, f64::max);
        let mut dependent = false;
        for i in 0..n {
            let pivot =
                (i..n).max_by(|&a, &b| m[a][i].abs().total_cmp(&m[b][i].abs())).unwrap_or(i);
            m.swap(i, pivot);
            if m[i][i].abs() < 1e-10 * largest {
                dependent = true;
                break;
            }
            for r in (0..n).filter(|&r| r != i) {
                let f = m[r][i] / m[i][i];
                for c in 0..=2 * n {
                    m[r][c] -= f * m[i][c];
                }
            }
        }
        if dependent {
            active.remove(0);
            continue;
        }
        let of = |i: usize, c: usize| m[i][c] / m[i][i];
        let pulls = (0..n).filter(|&i| of(i, 2 * n) < -1e-12 * scale / largest.max(1e-300));
        if let Some(i) = pulls.min_by(|&a, &b| of(a, 2 * n).total_cmp(&of(b, 2 * n))) {
            active.remove(i);
            continue;
        }
        let mut plastic = [0.0; 3];
        for (i, &si) in active.iter().enumerate() {
            (0..3).for_each(|c| plastic[c] += of(i, 2 * n) * sides[si].0[c]);
        }
        let back = through(&plastic);
        let s: [f64; 3] = std::array::from_fn(|c| trial[c] - back[c]);
        let beyond = |i: usize| dot(&sides[i].0, &s) - sides[i].1;
        let outside =
            (0..sides.len()).filter(|i| !active.contains(i) && beyond(*i) > 1e-10 * scale);
        if let Some(worst) = outside.max_by(|&a, &b| beyond(a).total_cmp(&beyond(b))) {
            active.push(worst);
            continue;
        }
        let mut left = k;
        for (i, &si) in active.iter().enumerate() {
            let ka = through(&sides[si].0);
            for (j, &sj) in active.iter().enumerate() {
                let kb = through(&sides[sj].0);
                for r in 0..3 {
                    for c in 0..3 {
                        left[r][c] -= ka[r] * of(i, n + j) * kb[c];
                    }
                }
            }
        }
        return Some((s, plastic, left));
    }
    None
}

/// Assemble a `BEAM2` block whose ends yield under axial force and moment within `sides`, from the
/// forces and hinges `before` and the displacements `du` since then.
#[allow(clippy::too_many_arguments)]
pub fn assemble_hinged_beams(
    mesh: &Mesh,
    block: &ElementBlock,
    spec: &LinerSpec,
    sides: &[[f64; 3]],
    analysis: Analysis,
    dm: &DofMap,
    du: &[f64],
    before: Option<&HingedBeams>,
    mut kb: Option<&mut SparseBuilder>,
    f_int: &mut [f64],
) -> Result<HingedBeams> {
    // The moment at the start turns the element the way that its left side is pulled, the one at
    // the end the other way.
    let ends: Vec<([f64; 3], f64)> = sides
        .iter()
        .flat_map(|&[n, m, limit]| [([n, m, 0.0], limit), ([n, 0.0, -m], limit)])
        .collect();
    let mut out = HingedBeams::default();
    for e in 0..block.ne() {
        let el = block.elem(e);
        let (p0, p1) = (mesh.coords[el[0]], mesh.coords[el[1]]);
        let l = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
        let elastic = beam2_stiffness_and_forces(p0, p1, spec, &[0.0; 6])?.0;
        let (c, s) = ((p1[0] - p0[0]) / l, (p1[1] - p0[1]) / l);
        let o = spec.offset;
        // Stretch, and turns of both ends against the chord, from the nodal displacements.
        let b: [[f64; 6]; 3] = [
            [-c, -s, o, c, s, -o],
            [-s / l, c / l, 1.0, s / l, -c / l, 0.0],
            [-s / l, c / l, 0.0, s / l, -c / l, 1.0],
        ];
        // Loads that deform the element by one unit of each: the chord stays where it is.
        let unit: [[f64; 6]; 3] = [
            [0.0, 0.0, 0.0, c, s, 0.0],
            [0.0, 0.0, 1.0, -o * c, -o * s, 0.0],
            [0.0, 0.0, 0.0, o * c, o * s, 1.0],
        ];
        let k: [[f64; 3]; 3] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let f: [f64; 6] =
                    std::array::from_fn(|r| (0..6).map(|q| elastic[r][q] * unit[j][q]).sum());
                (0..6).map(|r| unit[i][r] * f[r]).sum()
            })
        });
        let dofs = [
            dm.u_dof[el[0]][0],
            dm.u_dof[el[0]][1],
            dm.rz_dof[el[0]],
            dm.u_dof[el[1]][0],
            dm.u_dof[el[1]][1],
            dm.rz_dof[el[1]],
        ];
        let [start, end] = before.map_or([[0.0; 3]; 2], |b| b.forces[e]);
        let mut trial = [end[0], -start[2], end[2]];
        for i in 0..3 {
            let bend = |r: usize| (0..6).map(|q| b[r][q] * du[dofs[q]]).sum::<f64>();
            trial[i] += (0..3).map(|r| k[i][r] * bend(r)).sum::<f64>();
        }
        let Some((forces, plastic, left)) = return_to_sides(k, trial, &ends) else {
            return Err(TensoLythError::MaterialIntegration(format!(
                "the liner '{}' finds no forces within its strength",
                spec.name
            )));
        };
        let r_fac = seg_radius_factor(analysis, p0, p1);
        for (r, &d) in dofs.iter().enumerate() {
            f_int[d] += r_fac * (0..3).map(|i| b[i][r] * forces[i]).sum::<f64>();
            if let Some(kb) = kb.as_deref_mut() {
                for (q, &d2) in dofs.iter().enumerate() {
                    let v: f64 = (0..3)
                        .flat_map(|i| (0..3).map(move |j| (i, j)))
                        .map(|(i, j)| b[i][r] * left[i][j] * b[j][q])
                        .sum();
                    // Ends that turn freely on both sides still need some stiffness.
                    let least = if r == q && r % 3 == 2 { 1e-9 * elastic[r][r] } else { 0.0 };
                    kb.add(d, d2, r_fac * (v + least));
                }
            }
        }
        let shear = -(forces[1] + forces[2]) / l;
        out.forces.push([[forces[0], shear, -forces[1]], [forces[0], shear, forces[2]]]);
        let turned = before.map_or([0.0; 2], |b| b.hinges[e]);
        out.hinges.push([turned[0] + plastic[1].abs(), turned[1] + plastic[2].abs()]);
    }
    Ok(out)
}

/// Assemble active `BAR2` block using incremental displacement `du = u_curr - u_sub_base`
/// from committed axial force `prev_n` (preserving irreversible plastic elongation on unloading).
#[allow(clippy::too_many_arguments)]
pub fn assemble_bars(
    mesh: &Mesh,
    block: &ElementBlock,
    spec: &BoltSpec,
    analysis: Analysis,
    dm: &DofMap,
    du: &[f64],
    prev_n: &[f64],
    k_builder: Option<&mut SparseBuilder>,
    f_int: &mut [f64],
) -> Result<Vec<f64>> {
    let mut axial = Vec::with_capacity(block.ne());
    let mut kb = k_builder;
    let ea_2d = spec.ea / spec.spacing_out_of_plane;
    let ty_2d = spec.t_yield / spec.spacing_out_of_plane;
    let pre_2d = spec.pretension / spec.spacing_out_of_plane;

    for e in 0..block.ne() {
        let el = block.elem(e);
        let n0 = el[0];
        let n1 = el[1];
        if !dm.grounded[n0] || !dm.grounded[n1] {
            axial.push(0.0);
            continue;
        }
        let p0 = mesh.coords[n0];
        let p1 = mesh.coords[n1];
        let dx = p1[0] - p0[0];
        let dy = p1[1] - p0[1];
        let l = dx.hypot(dy);
        if l <= 1e-12 {
            return Err(TensoLythError::Mesh("zero-length BAR2 element".into()));
        }
        let c = dx / l;
        let s = dy / l;
        let r_fac = seg_radius_factor(analysis, p0, p1);
        let dofs = [dm.u_dof[n0][0], dm.u_dof[n0][1], dm.u_dof[n1][0], dm.u_dof[n1][1]];
        let ddl = (du[dofs[2]] - du[dofs[0]]) * c + (du[dofs[3]] - du[dofs[1]]) * s;
        let n_old = prev_n.get(e).copied().unwrap_or(pre_2d);
        let n_trial = n_old + (ea_2d / l) * ddl;
        let (n_kept, k_ax) = if n_trial > ty_2d {
            (ty_2d, 0.0)
        } else if spec.tension_only {
            (n_trial, if n_trial > 0.0 { ea_2d / l } else { 0.0 })
        } else if n_trial < -ty_2d {
            (-ty_2d, 0.0)
        } else {
            (n_trial, ea_2d / l)
        };
        axial.push(n_kept);
        let n_force = if spec.tension_only { n_kept.max(0.0) } else { n_kept };
        let bvec = [-c, -s, c, s];
        for i in 0..4 {
            f_int[dofs[i]] += bvec[i] * n_force * r_fac;
        }
        if let Some(ref mut b) = kb {
            if k_ax > 0.0 {
                for i in 0..4 {
                    for j in 0..4 {
                        b.add(dofs[i], dofs[j], k_ax * r_fac * bvec[i] * bvec[j]);
                    }
                }
            }
        }
    }
    Ok(axial)
}

/// Assemble embedded bonded bar (`BOND4`) with incremental axial & bond-slip plastic history.
/// `ground` holds the effective stresses of the ground at the nodes for bolts held by friction, and
/// may be empty for others. The result is the axial forces, the bond forces, and their limits.
///
/// The axial force of a slack cable is kept as a negative number, which tells how slack it is.
#[allow(clippy::too_many_arguments)]
pub fn assemble_bonded_bars(
    mesh: &Mesh,
    block: &ElementBlock,
    spec: &BoltSpec,
    analysis: Analysis,
    dm: &DofMap,
    du: &[f64],
    prev_n: &[f64],
    prev_q_bond: &[[f64; 2]],
    ground: &[Stress4],
    k_builder: Option<&mut SparseBuilder>,
    f_int: &mut [f64],
) -> Result<(Vec<f64>, Vec<[f64; 2]>, Vec<[f64; 2]>)> {
    let mut limits = Vec::with_capacity(block.ne());
    let mut axial = Vec::with_capacity(block.ne());
    let mut bond_out = Vec::with_capacity(block.ne());
    let mut kb = k_builder;
    let ea_2d = spec.ea / spec.spacing_out_of_plane;
    let ty_2d = spec.t_yield / spec.spacing_out_of_plane;
    let pre_2d = spec.pretension / spec.spacing_out_of_plane;
    let k_bond = spec.bond.as_ref().map_or(1e6, |b| b.stiffness) / spec.spacing_out_of_plane;

    for e in 0..block.ne() {
        let el = block.elem(e);
        let (h0, h1, s0, s1) = (el[0], el[1], el[2], el[3]);
        let p0 = mesh.coords[h0];
        let p1 = mesh.coords[h1];
        let dx = p1[0] - p0[0];
        let dy = p1[1] - p0[1];
        let l = dx.hypot(dy);
        if l <= 1e-12 || !dm.grounded[h0] || !dm.grounded[h1] {
            axial.push(0.0);
            bond_out.push([0.0, 0.0]);
            limits.push([0.0, 0.0]);
            continue;
        }
        let c = dx / l;
        let s = dy / l;
        let r_fac = seg_radius_factor(analysis, p0, p1);

        let dofs = [
            dm.u_dof[h0][0],
            dm.u_dof[h0][1],
            dm.u_dof[h1][0],
            dm.u_dof[h1][1],
            dm.slip_dof[s0],
            dm.slip_dof[s1],
        ];
        let dub0 = du[dofs[0]] * c + du[dofs[1]] * s + du[dofs[4]];
        let dub1 = du[dofs[2]] * c + du[dofs[3]] * s + du[dofs[5]];
        let ddl = dub1 - dub0;
        let n_old = prev_n.get(e).copied().unwrap_or(pre_2d);
        let n_trial = n_old + (ea_2d / l) * ddl;
        let (n_kept, k_ax) = if spec.tension_only && n_trial < 0.0 {
            (n_trial, 1e-9 * (ea_2d / l))
        } else if n_trial.abs() > ty_2d {
            (ty_2d.copysign(n_trial), 1e-9 * (ea_2d / l))
        } else {
            (n_trial, ea_2d / l)
        };
        axial.push(n_kept);
        let n_force = if spec.tension_only { n_kept.max(0.0) } else { n_kept };

        let b_bar = [-c, -s, c, s, -1.0, 1.0];
        for i in 0..6 {
            f_int[dofs[i]] += b_bar[i] * n_force * r_fac;
        }
        if let Some(ref mut b) = kb {
            for i in 0..6 {
                for j in 0..6 {
                    b.add(dofs[i], dofs[j], k_ax * r_fac * b_bar[i] * b_bar[j]);
                }
            }
        }

        // Lumped 2-point Newton-Cotes bond-slip springs at s0 and s1 (weight L/2 each).
        let limit = |node: usize| match &spec.bond {
            Some(b) => {
                // Mean pressure around the bar, from across it in the plane and out of the plane.
                let around = ground.get(node).map_or(0.0, |t| {
                    -0.5 * (t[0] * s * s + t[1] * c * c - 2.0 * t[3] * s * c + t[2])
                });
                b.strength_under(around) / spec.spacing_out_of_plane
            }
            None => 1e12,
        };
        let most = [limit(h0), limit(h1)];
        limits.push(most);
        let q_old = prev_q_bond.get(e).copied().unwrap_or([0.0, 0.0]);
        let mut q_new = [0.0; 2];
        for (end_i, (slip_idx, w)) in [(4usize, 0.5 * l), (5usize, 0.5 * l)].into_iter().enumerate()
        {
            let dslip = du[dofs[slip_idx]];
            let q_tr = q_old[end_i] + k_bond * dslip;
            // Small tangent regularization (`1e-9 * k_bond`) ONLY in tangent matrix `kb` prevents
            // passive pullout rigid-body zero pivots without altering internal force `q_bond`!
            let (q_bond, dq_ds) = if q_tr.abs() > most[end_i] {
                (most[end_i].copysign(q_tr), 1e-9 * k_bond)
            } else {
                (q_tr, k_bond)
            };
            q_new[end_i] = q_bond;
            f_int[dofs[slip_idx]] += w * q_bond * r_fac;
            if let Some(ref mut b) = kb {
                b.add(dofs[slip_idx], dofs[slip_idx], w * dq_ds * r_fac);
            }
        }
        bond_out.push(q_new);
    }
    Ok((axial, bond_out, limits))
}

/// Assemble unbonded tieback tendon (`TENDON3`) with incremental elasto-plastic history.
#[allow(clippy::too_many_arguments)]
pub fn assemble_unbonded_tendons(
    mesh: &Mesh,
    block: &ElementBlock,
    spec: &BoltSpec,
    analysis: Analysis,
    dm: &DofMap,
    du: &[f64],
    prev_n: &[f64],
    k_builder: Option<&mut SparseBuilder>,
    f_int: &mut [f64],
) -> Result<Vec<f64>> {
    let mut axial = Vec::with_capacity(block.ne());
    let mut kb = k_builder;
    let ea_2d = spec.ea / spec.spacing_out_of_plane;
    let ty_2d = spec.t_yield / spec.spacing_out_of_plane;
    let pre_2d = spec.pretension / spec.spacing_out_of_plane;

    for e in 0..block.ne() {
        let el = block.elem(e);
        let (h_node, t_host, t_slip) = (el[0], el[1], el[2]);
        if !dm.grounded[h_node] || !dm.grounded[t_host] {
            axial.push(0.0);
            continue;
        }
        let p0 = mesh.coords[h_node];
        let p1 = mesh.coords[t_host];
        let dx = p1[0] - p0[0];
        let dy = p1[1] - p0[1];
        let l = dx.hypot(dy);
        if l <= 1e-12 {
            return Err(TensoLythError::Mesh("zero-length TENDON3 element".into()));
        }
        let c = dx / l;
        let s = dy / l;
        let r_fac = seg_radius_factor(analysis, p0, p1);
        let dofs = [
            dm.u_dof[h_node][0],
            dm.u_dof[h_node][1],
            dm.u_dof[t_host][0],
            dm.u_dof[t_host][1],
            dm.slip_dof[t_slip],
        ];
        let ddl = (du[dofs[2]] - du[dofs[0]]) * c + (du[dofs[3]] - du[dofs[1]]) * s + du[dofs[4]];
        let n_old = prev_n.get(e).copied().unwrap_or(pre_2d);
        let n_trial = n_old + (ea_2d / l) * ddl;
        let (n_kept, k_ax) = if n_trial > ty_2d {
            (ty_2d, 0.0)
        } else if spec.tension_only {
            (n_trial, if n_trial > 0.0 { ea_2d / l } else { 0.0 })
        } else if n_trial < -ty_2d {
            (-ty_2d, 0.0)
        } else {
            (n_trial, ea_2d / l)
        };
        axial.push(n_kept);
        let n_force = if spec.tension_only { n_kept.max(0.0) } else { n_kept };
        let bvec = [-c, -s, c, s, 1.0];
        for i in 0..5 {
            f_int[dofs[i]] += bvec[i] * n_force * r_fac;
        }
        if let Some(ref mut b) = kb {
            if k_ax > 0.0 {
                for i in 0..5 {
                    for j in 0..5 {
                        b.add(dofs[i], dofs[j], k_ax * r_fac * bvec[i] * bvec[j]);
                    }
                }
            }
        }
    }
    Ok(axial)
}

/// Per-integration-point state for an interface block.
#[derive(Debug, Clone)]
pub struct InterfacePointResult {
    /// Effective traction `[sigma_n', tau_s]` (tension positive for `sigma_n'`).
    pub traction: [f64; 2],
    /// Total relative displacement `[gap_n, slip_s]` since activation (opening positive).
    pub rel_disp: [f64; 2],
    /// Accumulated plastic relative displacement `[gn_p, gs_p]`.
    pub plastic_disp: [f64; 2],
    pub flag: PlasticFlag,
}

/// Traction of a joint, and how it changes with the opening and the slip.
struct JointState {
    traction: [f64; 2],
    tangent: [[f64; 2]; 2],
    /// Irreversible opening and slip in this step.
    plastic: [f64; 2],
    flag: PlasticFlag,
}

/// Goodman joint under the elastic trial traction: exact return to the strength at the final normal
/// stress, with dilation. A joint that opens less than its slip lifts it stays in contact, so the
/// traction has no jump at separation.
fn goodman_joint(spec: &InterfaceSpec, sn_tr: f64, ts_tr: f64) -> JointState {
    let (kn, ks) = (spec.kn, spec.ks);
    let [tan_phi, tan_psi] = [spec.phi, spec.psi].map(|a| a.to_radians().tan());
    // Friction and cohesion may give out before the tensile strength does.
    let sig_t = if tan_phi > 0.0 { spec.sig_t.min(spec.c / tan_phi) } else { spec.sig_t };
    // The strength fades out towards separation, which leaves no shear. A sudden drop would leave
    // load levels without any equilibrium.
    let rise = SEPARATION_SLOPE.max(2.0 * tan_phi);
    let slip_to = |(at_zero, slope): (f64, f64)| {
        let give = (ks + kn * slope * tan_psi).max(1e-30);
        ((ts_tr.abs() - (at_zero - sn_tr * slope)) / give, give, slope)
    };
    let [a, b] = [(spec.c, tan_phi), (sig_t * rise, rise)].map(slip_to);
    let (slip, give, slope) = if b.0 >= a.0 { b } else { a };
    if sn_tr > sig_t && (ks == 0.0 || slip * ks >= ts_tr.abs()) {
        // Separation. The faces slide freely, so the joint closes again without shear.
        return JointState {
            traction: [sig_t, 0.0],
            tangent: [[0.0; 2]; 2],
            plastic: [0.0, if ks > 0.0 { ts_tr / ks } else { 0.0 }],
            flag: PlasticFlag::Tension,
        };
    }
    if slip <= 0.0 {
        return JointState {
            traction: [sn_tr, ts_tr],
            tangent: [[kn, 0.0], [0.0, ks]],
            plastic: [0.0; 2],
            flag: PlasticFlag::Elastic,
        };
    }
    // Dilatant slip opens the joint irreversibly, which INCREASES the normal compression.
    let sign = if ts_tr >= 0.0 { 1.0 } else { -1.0 };
    let both = kn * ks / give;
    JointState {
        traction: [sn_tr - slip * kn * tan_psi, ts_tr - sign * slip * ks],
        tangent: [[both, -sign * both * tan_psi], [-sign * both * slope, both * slope * tan_psi]],
        plastic: [slip * tan_psi, sign * slip],
        flag: PlasticFlag::Shear,
    }
}

/// Barton-Bandis joint under the elastic trial traction. The strength is that at the final normal
/// stress and the dilation that at the trial one. The strength starts from zero at separation. A
/// joint that opens less than its slip lifts it stays in contact.
fn rough_joint(spec: &InterfaceSpec, sn_tr: f64, ts_tr: f64) -> JointState {
    let (kn, ks) = (spec.kn, spec.ks);
    let (n, tau) = (-sn_tr, ts_tr.abs());
    let (dilation, bend) = spec.barton_dilation(n);
    if n <= 0.0 && (tau == 0.0 || n * ks + kn * tau * dilation <= 0.0) {
        return JointState {
            traction: [0.0; 2],
            tangent: [[0.0; 2]; 2],
            plastic: [0.0, if ks > 0.0 { ts_tr / ks } else { 0.0 }],
            flag: PlasticFlag::Tension,
        };
    }
    if tau <= spec.barton_strength(n).0 {
        return JointState {
            traction: [sn_tr, ts_tr],
            tangent: [[kn, 0.0], [0.0, ks]],
            plastic: [0.0; 2],
            flag: PlasticFlag::Elastic,
        };
    }
    // The shear stress falls and the strength rises with the slip, so they meet once.
    let (mut lo, mut hi) = (0.0, tau / ks);
    if n < 0.0 && dilation > 0.0 {
        // The slip that brings an open joint back into contact.
        lo = -n / (kn * dilation);
    }
    let mut slip = lo;
    for _ in 0..100 {
        let (strength, slope) = spec.barton_strength(n + kn * slip * dilation);
        let excess = tau - ks * slip - strength;
        if excess.abs() <= 1e-12 * tau.max(1.0) {
            break;
        }
        if excess > 0.0 {
            lo = slip;
        } else {
            hi = slip;
        }
        let next = slip + excess / (ks + slope * kn * dilation);
        slip = if lo < next && next < hi { next } else { 0.5 * (lo + hi) };
    }
    let slope = spec.barton_strength(n + kn * slip * dilation).1;
    let sign = if ts_tr < 0.0 { -1.0 } else { 1.0 };
    // Change of the slip and the normal pressure with the trial pressure and shear stress.
    let give = ks + slope * kn * dilation;
    let through = 1.0 + kn * slip * bend;
    let slip_over = [-slope * through / give, 1.0 / give];
    let n_over = [through + kn * dilation * slip_over[0], kn * dilation * slip_over[1]];
    let tau_over = [-ks * slip_over[0], 1.0 - ks * slip_over[1]];
    JointState {
        traction: [-(n + kn * slip * dilation), sign * (tau - ks * slip)],
        tangent: [
            [n_over[0] * kn, -n_over[1] * sign * ks],
            [-sign * tau_over[0] * kn, tau_over[1] * ks],
        ],
        plastic: [slip * dilation, sign * slip],
        flag: PlasticFlag::Shear,
    }
}

/// Assemble active `IFACE4` / `IFACE6` block (Goodman Mohr-Coulomb with dilatant return mapping,
/// persistent plastic uplift/slip history, and joint pore pressure; OR Unilateral Normal Contact).
///
/// Gap and slip are measured from `u_ref`. Elements that are not `live` transmit nothing. Their points are reported as open.
#[allow(clippy::too_many_arguments)]
pub fn assemble_interface<'a>(
    mesh: &Mesh,
    block: &ElementBlock,
    spec_of: impl Fn(usize) -> &'a InterfaceSpec,
    analysis: Analysis,
    dm: &DofMap,
    u_curr: &[f64],
    u_ref: &[f64],
    init_tractions: &[[f64; 2]],
    prev_plastic: &[[f64; 2]],
    live: &[bool],
    nodal_pore: &[f64],
    k_builder: Option<&mut SparseBuilder>,
    f_int: &mut [f64],
) -> Result<Vec<InterfacePointResult>> {
    let n_face = if block.etype == ElemType::Iface6 { 3 } else { 2 };
    let nc_pts: Vec<(f64, f64)> = if n_face == 3 {
        vec![(-1.0, 1.0 / 3.0), (0.0, 4.0 / 3.0), (1.0, 1.0 / 3.0)]
    } else {
        vec![(-1.0, 1.0), (1.0, 1.0)]
    };

    let mut results = Vec::with_capacity(block.ne() * nc_pts.len());
    let mut kb = k_builder;

    for e in 0..block.ne() {
        let spec = spec_of(e);
        let el = block.elem(e);
        let f1 = &el[0..n_face];
        let f2 = &el[n_face..2 * n_face];

        for (gp_i, &(s, w)) in nc_pts.iter().enumerate() {
            let gp_global = e * nc_pts.len() + gp_i;
            let gp_p_old = prev_plastic.get(gp_global).copied().unwrap_or([0.0, 0.0]);
            if !live[e] {
                results.push(InterfacePointResult {
                    traction: [0.0, 0.0],
                    rel_disp: [0.0, 0.0],
                    plastic_disp: gp_p_old,
                    flag: PlasticFlag::Tension,
                });
                continue;
            }
            let (n, dnds) = edge_shape_1d(n_face, s);
            let mut tx = 0.0;
            let mut ty = 0.0;
            let mut xg = 0.0;
            let mut pj = 0.0;
            for a in 0..n_face {
                let c = mesh.coords[f1[a]];
                tx += dnds[a] * c[0];
                ty += dnds[a] * c[1];
                xg += n[a] * c[0];
                let p1 = nodal_pore.get(f1[a]).copied().unwrap_or(f64::NAN);
                let p2 = nodal_pore.get(f2[a]).copied().unwrap_or(f64::NAN);
                let p_node = match (p1.is_finite(), p2.is_finite()) {
                    (true, true) => 0.5 * (p1 + p2),
                    (true, false) => p1,
                    (false, true) => p2,
                    (false, false) => 0.0,
                };
                pj += n[a] * p_node;
            }
            let jac = tx.hypot(ty);
            if jac <= 1e-15 {
                results.push(InterfacePointResult {
                    traction: [0.0, 0.0],
                    rel_disp: [0.0, 0.0],
                    plastic_disp: gp_p_old,
                    flag: PlasticFlag::Elastic,
                });
                continue;
            }
            let t_unit = [tx / jac, ty / jac];
            let n_unit = [-t_unit[1], t_unit[0]];

            let mut du_x = 0.0;
            let mut du_y = 0.0;
            for a in 0..n_face {
                let d1 = dm.u_dof[f1[a]];
                let d2 = dm.u_dof[f2[a]];
                let moved = |d: usize| u_curr[d] - u_ref[d];
                du_x += n[a] * (moved(d2[0]) - moved(d1[0]));
                du_y += n[a] * (moved(d2[1]) - moved(d1[1]));
            }
            let gap_n = du_x * n_unit[0] + du_y * n_unit[1];
            let slip_s = du_x * t_unit[0] + du_y * t_unit[1];
            let t0 = init_tractions.get(gp_global).copied().unwrap_or([0.0, 0.0]);

            let (sig_n_eff, tau_s, k_loc, gp_p_new, flag, p_water) = match spec.law {
                InterfaceLaw::UnilateralNormal => {
                    let g_eff = gap_n + spec.initial_gap;
                    if g_eff < 0.0 {
                        (
                            spec.kn * g_eff,
                            0.0,
                            [[spec.kn, 0.0], [0.0, 0.0]],
                            [0.0, 0.0],
                            PlasticFlag::Elastic,
                            0.0,
                        )
                    } else {
                        (0.0, 0.0, [[0.0, 0.0], [0.0, 0.0]], [0.0, 0.0], PlasticFlag::Tension, 0.0)
                    }
                }
                InterfaceLaw::BartonBandis => {
                    let sn_tr = t0[0] + spec.kn * (gap_n - gp_p_old[0]);
                    let ts_tr = t0[1] + spec.ks * (slip_s - gp_p_old[1]);
                    let joint = rough_joint(spec, sn_tr, ts_tr);
                    let gp_p = [0, 1].map(|k| gp_p_old[k] + joint.plastic[k]);
                    (joint.traction[0], joint.traction[1], joint.tangent, gp_p, joint.flag, pj)
                }
                InterfaceLaw::Goodman => {
                    // Elastic trial effective tractions relative to accumulated plastic uplift/slip.
                    let sn_tr = t0[0] + spec.kn * (gap_n - gp_p_old[0]);
                    let ts_tr = t0[1] + spec.ks * (slip_s - gp_p_old[1]);
                    let joint = goodman_joint(spec, sn_tr, ts_tr);
                    let gp_p = [0, 1].map(|k| gp_p_old[k] + joint.plastic[k]);
                    (joint.traction[0], joint.traction[1], joint.tangent, gp_p, joint.flag, pj)
                }
            };

            results.push(InterfacePointResult {
                traction: [sig_n_eff, tau_s],
                rel_disp: [gap_n, slip_s],
                plastic_disp: gp_p_new,
                flag,
            });

            let r_fac = if analysis == Analysis::Axisymmetric { xg.max(0.0) } else { 1.0 };
            let wt = w * jac * r_fac;

            // Total normal traction transmitted across joint = effective normal traction - joint pore pressure.
            let sig_n_tot = sig_n_eff - p_water;
            let fx = (sig_n_tot * n_unit[0] + tau_s * t_unit[0]) * wt;
            let fy = (sig_n_tot * n_unit[1] + tau_s * t_unit[1]) * wt;
            for a in 0..n_face {
                let d1 = dm.u_dof[f1[a]];
                let d2 = dm.u_dof[f2[a]];
                f_int[d1[0]] -= n[a] * fx;
                f_int[d1[1]] -= n[a] * fy;
                f_int[d2[0]] += n[a] * fx;
                f_int[d2[1]] += n[a] * fy;
            }

            if let Some(ref mut b) = kb {
                let r = [n_unit, t_unit];
                let mut kg = [[0.0; 2]; 2];
                for i in 0..2 {
                    for j in 0..2 {
                        let mut sum = 0.0;
                        for p in 0..2 {
                            for q in 0..2 {
                                sum += r[p][i] * k_loc[p][q] * r[q][j];
                            }
                        }
                        kg[i][j] = sum * wt;
                    }
                }
                for a in 0..n_face {
                    let na = n[a];
                    let d1a = dm.u_dof[f1[a]];
                    let d2a = dm.u_dof[f2[a]];
                    for b_idx in 0..n_face {
                        let nb = n[b_idx];
                        let d1b = dm.u_dof[f1[b_idx]];
                        let d2b = dm.u_dof[f2[b_idx]];
                        let fac = na * nb;
                        for i in 0..2 {
                            for j in 0..2 {
                                let v = fac * kg[i][j];
                                if v != 0.0 {
                                    b.add(d1a[i], d1b[j], v);
                                    b.add(d2a[i], d2b[j], v);
                                    b.add(d1a[i], d2b[j], -v);
                                    b.add(d2a[i], d1b[j], -v);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    Ok(results)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn joints() -> Vec<(&'static str, InterfaceSpec)> {
        let goodman = |c: f64, phi: f64, psi: f64, sig_t: f64| InterfaceSpec {
            ks: 1e4,
            c,
            phi,
            psi,
            sig_t,
            law: InterfaceLaw::Goodman,
            ..InterfaceSpec::unilateral_normal("joint", 1e5, 0.0)
        };
        vec![
            ("friction", goodman(0.0, 30.0, 10.0, 0.0)),
            ("no dilation", goodman(10.0, 30.0, 0.0, 0.0)),
            ("cohesion", goodman(10.0, 30.0, 10.0, 0.0)),
            ("tension", goodman(10.0, 30.0, 10.0, 5.0)),
            ("more tension than friction allows", goodman(1.0, 30.0, 10.0, 5.0)),
            ("rough", InterfaceSpec::barton_bandis("joint", 1e5, 1e4, 10.0, 5e4, 28.0)),
            ("smooth", InterfaceSpec::barton_bandis("joint", 1e5, 1e4, 0.0, 5e4, 28.0)),
        ]
    }

    fn state(spec: &InterfaceSpec, sn: f64, ts: f64) -> JointState {
        match spec.law {
            InterfaceLaw::BartonBandis => rough_joint(spec, sn, ts),
            _ => goodman_joint(spec, sn, ts),
        }
    }

    /// Newton's method swings back and forth across a jump.
    #[test]
    fn tractions_have_no_jump_at_separation() {
        for (name, spec) in joints() {
            for ts in [-40.0, -3.0, 0.0, 3.0, 40.0] {
                let step = 1e-3;
                let mut last = state(&spec, -20.0, ts);
                for i in 1..220_000 {
                    let now = state(&spec, -20.0 + i as f64 * step, ts);
                    let jump = (0..2).map(|k| (now.traction[k] - last.traction[k]).abs());
                    let jump = jump.fold(0.0, f64::max);
                    assert!(jump < 4.0 * step, "{name}: {jump} at {}", -20.0 + i as f64 * step);
                    last = now;
                }
                assert_eq!(last.flag, PlasticFlag::Tension, "{name}");
                assert_eq!(last.traction[1], 0.0, "{name}");
            }
        }
    }

    #[test]
    fn joint_tangents_match_the_tractions() {
        for (name, spec) in joints() {
            for (sn, ts) in [(-20.0, 3.0), (-20.0, 40.0), (-1.0, -30.0), (2.0, 30.0), (9.0, 1.0)] {
                let at = state(&spec, sn, ts);
                let h = 1e-5;
                for (k, stiff) in [spec.kn, spec.ks].into_iter().enumerate() {
                    let moved = |by: f64| match k {
                        0 => state(&spec, sn + by, ts).traction,
                        _ => state(&spec, sn, ts + by).traction,
                    };
                    let (up, down) = (moved(h), moved(-h));
                    for r in 0..2 {
                        let slope = (up[r] - down[r]) / (2.0 * h) * stiff;
                        let off = (slope - at.tangent[r][k]).abs();
                        assert!(off < 1e-4 * spec.kn, "{name} {sn} {ts}: {r}{k} off by {off}");
                    }
                }
            }
        }
    }

    #[test]
    fn open_joints_close_without_shear() {
        for (name, spec) in joints() {
            // Open by 5 mm and slid by 3 mm.
            let open = state(&spec, 5e-3 * spec.kn, 3e-3 * spec.ks);
            assert_eq!(open.flag, PlasticFlag::Tension, "{name}");
            assert!((open.plastic[1] - 3e-3).abs() < 1e-15 && open.plastic[0] == 0.0, "{name}");
            // Closing by 1 mm without further slip.
            let ts = spec.ks * (3e-3 - open.plastic[1]);
            let closed = state(&spec, spec.kn * (-1e-3 - open.plastic[0]), ts);
            assert_eq!(closed.flag, PlasticFlag::Elastic, "{name}");
            assert!(closed.traction[1].abs() < 1e-9, "{name}: {:?}", closed.traction);
        }
    }
}
