//! Saturated-unsaturated groundwater seepage solver (van Genuchten-Mualem + Picard iteration +
//! seepage-face active-set switching), steady or over time.

use crate::assembly::{active_beam_edges, beam_along};
use crate::elements::{edge_shape_1d, gauss_1d, BlockGeometry};
use crate::linsolve::{SparseBuilder, SparseLU, SymbolicCache};
use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{Analysis, ElemType, Result, TensoLythError};
use tensolyth_model::{ElementBlock, FluxBC, HeadBC, MaterialSpec, Mesh};

/// van Genuchten-Mualem relative permeability `kr(psi)` where `psi = h - y` [m].
pub fn van_genuchten_kr(psi: f64, alpha: f64, n: f64, kr_min: f64) -> f64 {
    if psi >= 0.0 {
        return 1.0;
    }
    let m = 1.0 - 1.0 / n;
    let s_e = (1.0 + (alpha * (-psi)).powf(n)).powf(-m);
    let inner = (1.0 - s_e.powf(1.0 / m)).max(0.0);
    let kr = s_e.sqrt() * (1.0 - inner.powf(m)).powi(2);
    kr.clamp(kr_min, 1.0)
}

/// Share of the drainable pores that are filled at `psi = h - y` [m] (van Genuchten).
pub fn effective_saturation(psi: f64, alpha: f64, n: f64) -> f64 {
    if psi >= 0.0 {
        return 1.0;
    }
    (1.0 + (-alpha * psi).powf(n)).powf(1.0 / n - 1.0)
}

/// Slope of [`effective_saturation`] over `psi` [1/m].
fn saturation_slope(psi: f64, alpha: f64, n: f64) -> f64 {
    if psi >= 0.0 {
        return 0.0;
    }
    let (m, x) = (1.0 - 1.0 / n, -alpha * psi);
    m * n * alpha * x.powf(n - 1.0) * (1.0 + x.powf(n)).powf(-m - 1.0)
}

#[derive(Debug, Clone)]
pub struct SeepageResult {
    /// Total hydraulic head `h` [m] at every mesh node (`NaN` for inactive nodes).
    pub head: Vec<f64>,
    /// Nodal pore water pressure `p = max(gamma_w * (h - y), 0)` [kPa].
    pub nodal_pore: Vec<f64>,
    pub iterations: usize,
}

/// Unknowns at the nodes of the ground that holds water. Nodes on both sides of an interface share
/// one unless something watertight runs along it.
pub(crate) struct WaterNodes {
    /// Unknown of each mesh node (`usize::MAX` if it has none).
    pub dof: Vec<usize>,
    /// A node of each unknown.
    pub owner: Vec<usize>,
}

impl WaterNodes {
    /// `wet` are the nodes that hold water. `tight` are the tags of active liners and interfaces
    /// that do not let water through.
    pub fn new(
        mesh: &Mesh,
        wet: impl IntoIterator<Item = usize>,
        active_structures: &BTreeSet<String>,
        tight: &BTreeSet<String>,
    ) -> Self {
        fn find(p: &mut [usize], mut x: usize) -> usize {
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        }
        let beams = active_beam_edges(mesh, tight);
        let nn = mesh.nn();
        let mut parent: Vec<usize> = (0..nn).collect();
        for b in mesh.blocks.iter().filter(|b| b.is_interface()) {
            let is_in = |set: &BTreeSet<String>| b.tag.as_ref().is_some_and(|t| set.contains(t));
            let (active, filled) = (is_in(active_structures), is_in(tight));
            let half = b.nen() / 2;
            for el in b.conn.chunks(b.nen()) {
                let walled = el.chunks(half).any(|face| beam_along(&beams, face));
                if active && (walled || filled) {
                    continue;
                }
                for k in 0..half {
                    let r1 = find(&mut parent, el[k]);
                    let r2 = find(&mut parent, el[half + k]);
                    if r1 != r2 {
                        parent[r2] = r1;
                    }
                }
            }
        }
        let mut holds = vec![false; nn];
        for n in wet {
            holds[find(&mut parent, n)] = true;
        }
        let mut dof = vec![usize::MAX; nn];
        let mut owner = Vec::new();
        for i in 0..nn {
            let r = find(&mut parent, i);
            if holds[r] && dof[r] == usize::MAX {
                dof[r] = owner.len();
                owner.push(r);
            }
            dof[i] = dof[r];
        }
        Self { dof, owner }
    }

    pub fn count(&self) -> usize {
        self.owner.len()
    }
}

/// Seepage over time.
#[derive(Debug, Clone, Copy)]
pub struct Transient<'a> {
    /// Total head at each mesh node when the stage starts [m], `NaN` where there was no water.
    pub start: &'a [f64],
    /// [s]
    pub duration: f64,
    /// Ends of the time steps as shares of the duration.
    pub schedule: &'a [f64],
}

/// What a stage adds to the seepage conditions of the ground.
#[derive(Debug, Clone, Copy, Default)]
pub struct SeepageStage<'a> {
    pub drains: &'a [HeadBC],
    /// Tags of active liners and interfaces that do not let water through.
    pub tight: Option<&'a BTreeSet<String>>,
    /// Steady if `None`.
    pub transient: Option<Transient<'a>>,
}

/// Solve steady saturated-unsaturated seepage on active continuum regions (treating all structures as active).
#[allow(clippy::too_many_arguments)]
pub fn solve_seepage(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    analysis: Analysis,
    active_regions: &BTreeSet<i32>,
    region_mats: &BTreeMap<i32, &MaterialSpec>,
    head_bcs: &[HeadBC],
    flux_bcs: &[FluxBC],
    seepage_faces: &[String],
) -> Result<SeepageResult> {
    let all_structures: BTreeSet<String> =
        mesh.blocks.iter().filter_map(|b| b.tag.clone()).collect();
    solve_seepage_staged(
        mesh,
        geoms,
        analysis,
        active_regions,
        &all_structures,
        region_mats,
        head_bcs,
        flux_bcs,
        seepage_faces,
        SeepageStage::default(),
    )
}

/// Solve saturated-unsaturated seepage on active continuum regions, tying hydraulic head DOFs
/// across interfaces unless something watertight runs along them: an active wall or lining, or
/// what `stage.tight` says. Joints without one let water through.
#[allow(clippy::too_many_arguments)]
pub fn solve_seepage_staged(
    mesh: &Mesh,
    geoms: &[Option<BlockGeometry>],
    analysis: Analysis,
    active_regions: &BTreeSet<i32>,
    active_structures: &BTreeSet<String>,
    region_mats: &BTreeMap<i32, &MaterialSpec>,
    head_bcs: &[HeadBC],
    flux_bcs: &[FluxBC],
    seepage_faces: &[String],
    stage: SeepageStage,
) -> Result<SeepageResult> {
    let nn = mesh.nn();
    let active = |r: &i32| active_regions.contains(r);
    let blocks: Vec<_> = mesh
        .continuum_blocks()
        .filter_map(|(bi, b)| {
            let region = b.region.filter(active)?;
            Some((b, geoms[bi].as_ref()?, region_mats[&region]))
        })
        .collect();
    let wet = blocks.iter().flat_map(|(b, ..)| b.conn.iter().copied());
    let walls: BTreeSet<String> = mesh
        .blocks
        .iter()
        .filter(|b| b.etype == ElemType::Beam2)
        .filter_map(|b| b.tag.clone().filter(|t| active_structures.contains(t)))
        .collect();
    let nodes = WaterNodes::new(mesh, wet, active_structures, stage.tight.unwrap_or(&walls));
    let ndof = nodes.count();
    if ndof == 0 {
        return Ok(SeepageResult {
            head: vec![f64::NAN; nn],
            nodal_pore: vec![0.0; nn],
            iterations: 0,
        });
    }
    let elevation = |d: usize| mesh.coords[nodes.owner[d]][1];
    let dofs_of = |set: &str| {
        let ids = mesh.node_sets.get(set).map(Vec::as_slice).unwrap_or(&[]);
        ids.iter().map(|&n| nodes.dof[n]).filter(|&d| d != usize::MAX).collect::<Vec<_>>()
    };

    // Seepage faces and drains: the head has a limit there, and water only leaves.
    let mut limits: BTreeMap<usize, f64> = BTreeMap::new();
    for d in seepage_faces.iter().flat_map(|s| dofs_of(s)) {
        limits.insert(d, elevation(d));
    }
    for drain in stage.drains {
        for d in dofs_of(&drain.node_set) {
            let limit = drain.head.max(elevation(d));
            limits.entry(d).and_modify(|l| *l = l.min(limit)).or_insert(limit);
        }
    }
    let mut fixed_head: BTreeMap<usize, f64> = BTreeMap::new();
    for bc in head_bcs {
        for d in dofs_of(&bc.node_set) {
            // Where water stands against a seepage face, the part above it stays one.
            if !(limits.contains_key(&d) && elevation(d) > bc.head) {
                fixed_head.insert(d, bc.head);
            }
        }
    }
    limits.retain(|d, _| !fixed_head.contains_key(d));

    // Assemble flux BCs into RHS vector `q_ext`.
    let mut q_ext = vec![0.0; ndof];
    let gpts = gauss_1d(3);
    for fbc in flux_bcs {
        if let Some(edges) = mesh.edge_sets.get(&fbc.edge_set) {
            for edge in edges {
                let nn_e = edge.len();
                for &(s, w) in &gpts {
                    let (n, dnds) = edge_shape_1d(nn_e, s);
                    let mut tx = 0.0;
                    let mut ty = 0.0;
                    let mut xg = 0.0;
                    for a in 0..nn_e {
                        let c = mesh.coords[edge[a]];
                        tx += dnds[a] * c[0];
                        ty += dnds[a] * c[1];
                        xg += n[a] * c[0];
                    }
                    let jac = tx.hypot(ty);
                    let r_fac = if analysis == Analysis::Axisymmetric { xg.max(0.0) } else { 1.0 };
                    let wt = w * jac * r_fac * fbc.q;
                    for a in 0..nn_e {
                        let d = nodes.dof[edge[a]];
                        if d != usize::MAX {
                            q_ext[d] += n[a] * wt;
                        }
                    }
                }
            }
        }
    }

    let picard =
        Picard { blocks, nodes: &nodes, limits: &limits, fixed: &fixed_head, q_ext: &q_ext };
    let mut cache = SymbolicCache::new();
    let (h, iterations) = match stage.transient {
        None => {
            // Initial head guess: average of prescribed heads (or max y).
            let guess = if !fixed_head.is_empty() {
                fixed_head.values().sum::<f64>() / (fixed_head.len() as f64)
            } else {
                (0..ndof).map(elevation).fold(f64::NEG_INFINITY, f64::max)
            };
            let mut open: BTreeSet<usize> = limits.keys().copied().collect();
            picard.solve(&vec![guess; ndof], None, &mut open, &mut cache)?
        }
        Some(time) => {
            let mut h: Vec<f64> = (0..ndof)
                .map(|d| {
                    // New ground comes moist, without water that could flow out of it.
                    let head = time.start[nodes.owner[d]];
                    if head.is_finite() {
                        head
                    } else {
                        elevation(d) - 1.0
                    }
                })
                .collect();
            for i in 0..nn {
                let d = nodes.dof[i];
                if d != usize::MAX && time.start[i].is_finite() {
                    h[d] = time.start[i];
                }
            }
            let over = |(d, limit): (&usize, &f64)| (h[*d] >= *limit).then_some(*d);
            let mut open: BTreeSet<usize> = limits.iter().filter_map(over).collect();
            let mut iterations = 0;
            let (mut now, mut step) = (0.0, 1.0_f64);
            for &end in time.schedule {
                while end - now > 1e-12 {
                    let share = step.min(end - now);
                    let mut trial = open.clone();
                    let old = Some((&h[..], share * time.duration));
                    match picard.solve(&h, old, &mut trial, &mut cache) {
                        Ok((next, n)) => {
                            (h, open) = (next, trial);
                            iterations += n;
                            now += share;
                            step = (2.0 * step).min(1.0);
                        }
                        Err(TensoLythError::Convergence(_)) if share > 1e-6 => step = 0.5 * share,
                        Err(e) => return Err(e),
                    }
                }
            }
            (h, iterations)
        }
    };

    let mut full_head = vec![f64::NAN; nn];
    let mut nodal_pore = vec![0.0; nn];
    for nid in 0..nn {
        let d = nodes.dof[nid];
        if d != usize::MAX {
            full_head[nid] = h[d];
            let psi = h[d] - mesh.coords[nid][1];
            nodal_pore[nid] = (tensolyth_core::GAMMA_W * psi).max(0.0);
        }
    }
    Ok(SeepageResult { head: full_head, nodal_pore, iterations })
}

struct Picard<'a> {
    blocks: Vec<(&'a ElementBlock, &'a BlockGeometry, &'a MaterialSpec)>,
    nodes: &'a WaterNodes,
    /// Largest heads at seepage faces and drains.
    limits: &'a BTreeMap<usize, f64>,
    fixed: &'a BTreeMap<usize, f64>,
    q_ext: &'a [f64],
}

impl Picard<'_> {
    /// Heads from a guess, steady or `dt` seconds after the heads `old`. `open` are the nodes
    /// where water leaves through a seepage face or drain.
    fn solve(
        &self,
        guess: &[f64],
        old: Option<(&[f64], f64)>,
        open: &mut BTreeSet<usize>,
        cache: &mut SymbolicCache,
    ) -> Result<(Vec<f64>, usize)> {
        const MOST: usize = 60;
        let ndof = guess.len();
        let mut h = guess.to_vec();
        for it in 0..MOST {
            // Hydraulic conductance matrix K(h), with the storage over time.
            let mut kb = SparseBuilder::new(ndof);
            let mut rhs_all = self.q_ext.to_vec();
            for &(b, geom, mat) in &self.blocks {
                let [kxx, kxy, kyy] = mat.permeability();
                let [alpha, n_vg, kr_min] = mat.vg;
                let drainable = mat.porosity * (1.0 - mat.residual_saturation);
                for e in 0..b.ne() {
                    let el = b.elem(e);
                    let dofs: Vec<usize> = el.iter().map(|&nid| self.nodes.dof[nid]).collect();
                    for g in 0..geom.ngp {
                        let idx = e * geom.ngp + g;
                        let n_val = &geom.n_gp[g];
                        let at =
                            |h: &[f64]| (0..geom.nen).map(|a| n_val[a] * h[dofs[a]]).sum::<f64>();
                        let yg = geom.gp_xy[idx][1];
                        let psi = at(&h) - yg;
                        let kr = van_genuchten_kr(psi, alpha, n_vg, kr_min);
                        let wd = geom.wdet[idx];
                        let gx = &geom.dndx[idx];
                        let gy = &geom.dndy[idx];
                        // Change of the water content linearized at `h`, so that no water is lost
                        // however long the step is (Celia et al. 1990).
                        let (mut stored, mut per_head) = (0.0, 0.0);
                        if let Some((before, dt)) = old {
                            let psi_old = at(before) - yg;
                            let filled = |psi| effective_saturation(psi, alpha, n_vg);
                            let elastic = mat.storage * filled(psi);
                            let slope = drainable * saturation_slope(psi, alpha, n_vg);
                            per_head = (slope + elastic) / dt;
                            let gained = drainable * (filled(psi) - filled(psi_old));
                            stored =
                                (slope * psi + elastic * psi_old - gained) / dt + per_head * yg;
                        }
                        for a in 0..geom.nen {
                            rhs_all[dofs[a]] += n_val[a] * stored * wd;
                            for c in 0..geom.nen {
                                let flow = gx[a] * (kxx * gx[c] + kxy * gy[c])
                                    + gy[a] * (kxy * gx[c] + kyy * gy[c]);
                                let v = (kr * flow + per_head * n_val[a] * n_val[c]) * wd;
                                kb.add(dofs[a], dofs[c], v);
                            }
                        }
                    }
                }
            }
            let k_raw = kb.to_csc()?;

            let mut dirichlet = self.fixed.clone();
            dirichlet.extend(open.iter().map(|d| (*d, self.limits[d])));

            // Partition into free DOFs.
            let mut free_map = vec![usize::MAX; ndof];
            let mut free_dofs = Vec::new();
            for d in 0..ndof {
                if !dirichlet.contains_key(&d) {
                    free_map[d] = free_dofs.len();
                    free_dofs.push(d);
                }
            }

            let mut h_new = vec![0.0; ndof];
            for (&d, &val) in &dirichlet {
                h_new[d] = val;
            }
            if !free_dofs.is_empty() {
                let nf = free_dofs.len();
                let mut kff = SparseBuilder::new(nf);
                let mut rhs: Vec<f64> = free_dofs.iter().map(|&d| rhs_all[d]).collect();
                for c in 0..ndof {
                    let fc = free_map[c];
                    for p in k_raw.col_ptr[c]..k_raw.col_ptr[c + 1] {
                        let fr = free_map[k_raw.row_idx[p]];
                        let v = k_raw.values[p];
                        if fr != usize::MAX {
                            if fc != usize::MAX {
                                kff.add(fr, fc, v);
                            } else {
                                rhs[fr] -= v * h_new[c];
                            }
                        }
                    }
                }
                let lu = SparseLU::factorize_with_cache(&kff.to_csc()?, cache)?;
                for (&d, v) in free_dofs.iter().zip(lu.solve(&rhs)?) {
                    h_new[d] = v;
                }
            }

            // Relaxed Picard update.
            let omega = match (old, it) {
                (None, 0..5) => 0.8,
                (Some(_), 15..) => 0.6,
                _ => 1.0,
            };
            let mut max_dh = 0.0_f64;
            for d in 0..ndof {
                let updated = (1.0 - omega) * h[d] + omega * h_new[d];
                max_dh = max_dh.max((updated - h[d]).abs());
                h[d] = updated;
            }

            // Update the active set of seepage faces and drains. Weak form K*h = q_in (inflow
            // positive), so r = K*h - rhs is the required inflow:
            // - r <= 0 means water flows out,
            // - r > 0 means water would have to flow in from air, so the node closes,
            // - a closed node above its limit opens.
            let kh = k_raw.mul_vec(&h);
            let mut changed = false;
            for (&d, &limit) in self.limits {
                if open.contains(&d) {
                    if kh[d] - rhs_all[d] > 1e-12 {
                        open.remove(&d);
                        changed = true;
                    }
                } else if h[d] > limit + 1e-6 {
                    open.insert(d);
                    changed = true;
                }
            }
            if !max_dh.is_finite() || (it + 1 == MOST && (max_dh >= 1e-6 || changed)) {
                return Err(TensoLythError::Convergence(format!(
                    "seepage Picard did not converge after {} iterations (dh={max_dh:.3e})",
                    it + 1
                )));
            }
            if max_dh < 1e-6 && !changed {
                return Ok((h, it + 1));
            }
        }
        unreachable!("the last iteration returns")
    }
}
