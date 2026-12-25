//! Staged construction geotechnical finite element driver (`run_model`).
//!
//! Includes:
//! - True incremental within-stage substep plasticity (advancing committed continuum, structural,
//!   and interface plastic states at every accepted load substep `lam_k`).
//! - Deterministic multi-core `rayon` parallel continuum element constitutive integration & stiffness assembly.
//! - Multi-layer `K0Field` overburden integration up to the actual ground surface profile `y_surf(x)`,
//!   using `MaterialSpec::effective_k0()` (locked across SRF trials).
//! - Stage-aware seepage coupling, joint pore water pressure, shotcrete initial-stage curing,
//!   liner self-weight, and `UndrainedC` total-stress compatibility.

use crate::assembly::DofMap;
use crate::coupled::{corner_nodes, Coupling, Stiffness};
use crate::elements::BlockGeometry;
use crate::linsolve::SparseBuilder;
use crate::loads::{add_body_forces, add_stage_loads, build_edge_interior_map};
use crate::materials::{build_material, ConstitutiveModel};
use crate::nonlinear::{solve_nonlinear, EvalResult, SolveProgress, TimeSteps};
use crate::pore::{
    add_biot_pore_force, add_submerged_boundary_pressure, compute_nodal_pore,
    evaluate_water_staged, free_surface_nodes,
};
use crate::seepage::{SeepageResult, SeepageStage, Transient, WaterNodes};
use crate::structural::{
    add_liner_body_forces, assemble_bars, assemble_beams, assemble_bonded_bars, assemble_interface,
    assemble_unbonded_tendons, BeamEndForces, InterfacePointResult,
};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::cell::{Cell, RefCell};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicBool, Ordering};
use tensolyth_core::{Drainage, ElemType, PlasticFlag, Result, Strain4, Stress4};
use tensolyth_model::{
    ElementBlock, InitialStressMode, InterfaceLaw, MaterialSpec, Mesh, Model, NonlinearMethod, Stage,
    WaterCondition,
};

/// Result of a single solved stage.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StageResult {
    pub name: String,
    /// Nodal displacements `[ux, uy]` (`NaN` for inactive or scalar slip nodes).
    #[serde(deserialize_with = "crate::nan_json::pairs")]
    pub u: Vec<[f64; 2]>,
    /// Nodal rotations `rz` for beam nodes.
    pub rz: Vec<f64>,
    /// Nodal reaction forces `[rx, ry]`.
    pub reactions: Vec<[f64; 2]>,
    /// Per-block Gauss-point effective stresses `[sxx, syy, szz, txy]` (tension positive).
    pub stress: Vec<Vec<Stress4>>,
    /// Per-block Gauss-point plastic flags.
    pub plastic: Vec<Vec<PlasticFlag>>,
    /// Per-block Gauss-point equivalent plastic strain.
    pub eps_p: Vec<Vec<f64>>,
    /// Per-block Gauss-point steady pore pressure `p` [kPa] (compression positive).
    pub pore: Vec<Vec<f64>>,
    /// Per-block Gauss-point undrained excess pore pressure `pe` [kPa] (compression positive).
    pub excess_pore: Vec<Vec<f64>>,
    /// Per-block Gauss-point strains `[exx, eyy, ezz, gxy]` (tension positive) since displacements
    /// were last reset and the ground was placed. Empty in files from before they were kept.
    #[serde(default)]
    pub strain: Vec<Vec<Strain4>>,
    /// Per-block Gauss-point strength factors with the strength the stage was solved with, reduced
    /// or not. A block without a strength or without ground has none, and neither do older files.
    #[serde(default)]
    pub strength_factor: Vec<Vec<f64>>,
    /// Active regions whose `stress` is total already (`UndrainedC`). `None` in older files.
    #[serde(default)]
    pub total_stress_regions: Option<BTreeSet<i32>>,
    /// Nodal total head [m] if seepage was solved in this stage.
    #[serde(default, deserialize_with = "crate::nan_json::optional_list")]
    pub head: Option<Vec<f64>>,
    /// Active `BEAM2` end forces `[N, V, M]` per element, keyed by structure tag.
    pub beams: BTreeMap<String, Vec<BeamEndForces>>,
    /// Active `BAR2`/`BOND4`/`TENDON3` axial forces per element, keyed by structure tag.
    pub bars: BTreeMap<String, Vec<f64>>,
    /// Active interface point tractions & relative displacements, keyed by tag.
    pub interfaces: BTreeMap<String, Vec<([f64; 2], [f64; 2], PlasticFlag)>>,
    /// Force between bar and grout per length at both ends of each active `BOND4` element, keyed by
    /// structure tag. The axial force grows by it along the bar. Missing in older files.
    #[serde(default)]
    pub bonds: BTreeMap<String, Vec<[f64; 2]>>,
    /// Plastic opening and slip of the points in `interfaces` since they last gained ground on
    /// both faces. Missing in older files.
    #[serde(default)]
    pub interface_plastic: BTreeMap<String, Vec<[f64; 2]>>,
    pub active_regions: BTreeSet<i32>,
    pub active_structures: BTreeSet<String>,
    pub steps: usize,
    pub iterations: usize,
    /// Time from the start of the first stage to the end of this one [s].
    #[serde(default)]
    pub time: f64,
    /// Course of the stage, if excess pore pressures dissipated over time.
    #[serde(default)]
    pub time_steps: Vec<TimePoint>,
}

/// State at the end of a time step.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TimePoint {
    /// Since the start of the stage [s].
    pub time: f64,
    /// Largest displacement [m].
    pub max_disp: f64,
    /// Largest excess pore pressure in size [kPa].
    pub max_excess: f64,
}

/// Complete multi-stage solve result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SolveResult {
    pub stages: Vec<StageResult>,
}

impl SolveResult {
    pub fn last(&self) -> Option<&StageResult> {
        self.stages.last()
    }
}

/// Elements that keep the strength of an unreduced model while the rest of it is reduced.
pub(crate) struct KeptStrength<'a> {
    pub model: &'a Model,
    /// Per block and element, whether the strength is kept.
    pub elements: Vec<Vec<bool>>,
}

/// Internal mutable state carried across stages.
#[derive(Clone)]
pub(crate) struct SolverState {
    pub u: Vec<[f64; 2]>,
    pub rz: Vec<f64>,
    pub slip: Vec<f64>,
    /// Undeformed position relative to the current zero of `u`; contact gaps are measured from it.
    pub u_origin: Vec<[f64; 2]>,
    /// Per-block Gauss-point effective stresses.
    pub sig: Vec<Vec<Stress4>>,
    /// Per-block Gauss-point strains since the ground was placed.
    pub strain: Vec<Vec<Strain4>>,
    /// The part of `strain` from before displacements were last reset.
    pub strain_origin: Vec<Vec<Strain4>>,
    /// Per-block Gauss-point internal state variables.
    pub q: Vec<Vec<Vec<f64>>>,
    /// Per-block Gauss-point plastic flags.
    pub flag: Vec<Vec<PlasticFlag>>,
    /// Per-block Gauss-point excess pore pressure (compression positive).
    pub excess_pore: Vec<Vec<f64>>,
    /// Reference displacements & stage index recorded when each structural tag was first activated.
    pub struct_u_ref: BTreeMap<String, Vec<[f64; 2]>>,
    pub struct_rz_ref: BTreeMap<String, Vec<f64>>,
    pub struct_slip_ref: BTreeMap<String, Vec<f64>>,
    pub struct_activation_stage: BTreeMap<String, usize>,
    /// Section and end forces of each `BEAM2` tag at the end of the last stage it was active in.
    pub beam_last: BTreeMap<String, (tensolyth_model::LinerSpec, Vec<BeamEndForces>)>,
    /// Forces carried since before the section last changed, at the reference displacements.
    pub beam_locked: BTreeMap<String, Vec<BeamEndForces>>,
    /// Committed elasto-plastic axial forces for `BAR2`/`BOND4`/`TENDON3` tags.
    pub bar_n: BTreeMap<String, Vec<f64>>,
    /// Committed elasto-plastic bond-slip shear tractions `[q0, q1]` for `BOND4` tags.
    pub bond_q: BTreeMap<String, Vec<[f64; 2]>>,
    /// Initial tractions projected onto each interface tag upon activation.
    pub iface_init_tractions: BTreeMap<String, Vec<[f64; 2]>>,
    /// Committed plastic relative displacements `[gn_p, gs_p]` per interface integration point.
    pub iface_plastic: BTreeMap<String, Vec<[f64; 2]>>,
    /// The part of `iface_plastic` that stands for movement without ground on both faces.
    pub iface_exposed: BTreeMap<String, Vec<[f64; 2]>>,
    /// Interface elements that transmitted traction in the previous stage.
    pub iface_live: BTreeMap<String, Vec<bool>>,
    /// Excess pore pressures at the nodes if the last stage had them as unknowns [kPa].
    pub nodal_excess: Option<Vec<f64>>,
    /// Time at the end of the last stage [s].
    pub time: f64,
    pub prev_active_regions: BTreeSet<i32>,
    pub prev_region_mat: BTreeMap<i32, String>,
}

impl SolverState {
    /// Count displacements from the current position on. The references move along, so forces in
    /// supports and interfaces, which follow from `u - u_ref`, stay as they are.
    fn restart_displacements(&mut self) {
        fn shift(refs: &mut [f64], by: &[f64]) {
            refs.iter_mut().zip(by).for_each(|(r, d)| *r -= d);
        }
        for u_ref in self.struct_u_ref.values_mut().chain([&mut self.u_origin]) {
            shift(u_ref.as_flattened_mut(), self.u.as_flattened());
        }
        for rz_ref in self.struct_rz_ref.values_mut() {
            shift(rz_ref, &self.rz);
        }
        for slip_ref in self.struct_slip_ref.values_mut() {
            shift(slip_ref, &self.slip);
        }
        self.u.fill([0.0; 2]);
        self.strain_origin.clone_from(&self.strain);
        self.rz.fill(0.0);
        self.slip.fill(0.0);
    }

    /// Let the displacements and strains of the last solved stage include those from before resets.
    pub(crate) fn undo_resets(self, last: &mut StageResult) {
        for (u, origin) in last.u.iter_mut().zip(&self.u_origin) {
            *u = [u[0] - origin[0], u[1] - origin[1]];
        }
        last.strain = self.strain;
    }
}

/// Run a complete multi-stage geotechnical FEA model.
pub fn run_model(model: &Model) -> Result<SolveResult> {
    run_model_with_callbacks(model, None, |_| {})
}

/// Run a complete multi-stage model with cooperative cancellation and progress callbacks.
pub fn run_model_with_callbacks<P>(
    model: &Model,
    cancel: Option<&AtomicBool>,
    mut on_progress: P,
) -> Result<SolveResult>
where
    P: FnMut(SolveProgress),
{
    model.validate()?;
    let (stages, _final_state, _seep_cache) =
        run_model_internal(model, cancel, &mut on_progress, None, None)?;
    Ok(SolveResult { stages })
}

pub(crate) fn build_geoms(model: &Model) -> Result<Vec<Option<BlockGeometry>>> {
    let mut geoms = Vec::with_capacity(model.mesh.blocks.len());
    for b in &model.mesh.blocks {
        if b.is_continuum() {
            geoms.push(Some(BlockGeometry::build(
                &model.mesh,
                b,
                model.analysis,
                model.settings.gauss_order,
            )?));
        } else {
            geoms.push(None);
        }
    }
    Ok(geoms)
}

#[allow(clippy::type_complexity)]
pub(crate) fn run_model_internal<P>(
    model: &Model,
    cancel: Option<&AtomicBool>,
    on_progress: &mut P,
    mut cached_seepage: Option<&mut BTreeMap<usize, (Vec<Vec<f64>>, Option<SeepageResult>)>>,
    kept: Option<&KeptStrength>,
) -> Result<(
    Vec<StageResult>,
    SolverState,
    BTreeMap<usize, (Vec<Vec<f64>>, Option<SeepageResult>)>,
)>
where
    P: FnMut(SolveProgress),
{
    let mesh = &model.mesh;
    let geoms = build_geoms(model)?;
    let all_regions: BTreeSet<i32> = mesh.regions().into_iter().collect();
    let nn = mesh.nn();

    let mut state = SolverState {
        u: vec![[0.0; 2]; nn],
        rz: vec![0.0; nn],
        slip: vec![0.0; nn],
        u_origin: vec![[0.0; 2]; nn],
        sig: geoms
            .iter()
            .map(|g| g.as_ref().map(|x| vec![[0.0; 4]; x.ne * x.ngp]).unwrap_or_default())
            .collect(),
        strain: geoms
            .iter()
            .map(|g| g.as_ref().map(|x| vec![[0.0; 4]; x.ne * x.ngp]).unwrap_or_default())
            .collect(),
        strain_origin: geoms
            .iter()
            .map(|g| g.as_ref().map(|x| vec![[0.0; 4]; x.ne * x.ngp]).unwrap_or_default())
            .collect(),
        q: geoms
            .iter()
            .map(|g| g.as_ref().map(|x| vec![vec![0.0; 2]; x.ne * x.ngp]).unwrap_or_default())
            .collect(),
        flag: geoms
            .iter()
            .map(|g| {
                g.as_ref()
                    .map(|x| vec![PlasticFlag::Elastic; x.ne * x.ngp])
                    .unwrap_or_default()
            })
            .collect(),
        excess_pore: geoms
            .iter()
            .map(|g| g.as_ref().map(|x| vec![0.0; x.ne * x.ngp]).unwrap_or_default())
            .collect(),
        struct_u_ref: BTreeMap::new(),
        struct_rz_ref: BTreeMap::new(),
        struct_slip_ref: BTreeMap::new(),
        struct_activation_stage: BTreeMap::new(),
        beam_last: BTreeMap::new(),
        beam_locked: BTreeMap::new(),
        bar_n: BTreeMap::new(),
        bond_q: BTreeMap::new(),
        iface_init_tractions: BTreeMap::new(),
        iface_plastic: BTreeMap::new(),
        iface_exposed: BTreeMap::new(),
        iface_live: BTreeMap::new(),
        nodal_excess: None,
        time: 0.0,
        prev_active_regions: BTreeSet::new(),
        prev_region_mat: BTreeMap::new(),
    };

    let mut seep_out: BTreeMap<usize, (Vec<Vec<f64>>, Option<SeepageResult>)> = BTreeMap::new();
    let mut results = Vec::new();

    // --- Initial Stress Stage ---
    let init_regions = model
        .initial
        .active_regions
        .clone()
        .unwrap_or_else(|| all_regions.clone());
    let init_structs = model.initial.active_structures.clone().unwrap_or_default();

    let init_mats: BTreeMap<i32, &MaterialSpec> = init_regions
        .iter()
        .map(|&r| (r, &model.materials[&model.region_material[&r]]))
        .collect();

    let init_tight = model.watertight(&init_structs);
    let init_seepage = SeepageStage { tight: Some(&init_tight), ..Default::default() };
    let (init_pore, init_seep) = if let Some(ref mut cache) = cached_seepage {
        if let Some(entry) = cache.get(&0) {
            entry.clone()
        } else {
            let v = evaluate_water_staged(
                mesh,
                &geoms,
                model.analysis,
                &init_regions,
                &init_structs,
                &init_mats,
                &model.initial.water,
                init_seepage,
            )?;
            cache.insert(0, v.clone());
            v
        }
    } else {
        evaluate_water_staged(
            mesh,
            &geoms,
            model.analysis,
            &init_regions,
            &init_structs,
            &init_mats,
            &model.initial.water,
            init_seepage,
        )?
    };
    seep_out.insert(0, (init_pore.clone(), init_seep.clone()));

    match model.initial.mode {
        InitialStressMode::None => {
            for &reg in &init_regions {
                state
                    .prev_region_mat
                    .insert(reg, model.region_material[&reg].clone());
            }
            state.prev_active_regions = init_regions.clone();
        }
        InitialStressMode::Field => {
            let f_sig = model.initial.field.unwrap_or([0.0; 4]);
            for (bi, b) in mesh.continuum_blocks() {
                if let Some(reg) = b.region {
                    if init_regions.contains(&reg) {
                        for s in &mut state.sig[bi] {
                            *s = f_sig;
                        }
                        let name = &model.region_material[&reg];
                        let mat = BlockMaterial::new(model, kept, name, bi)?;
                        let per_element = state.q[bi].len() / b.ne().max(1);
                        for (idx, q) in state.q[bi].iter_mut().enumerate() {
                            *q = mat.of(idx / per_element).initial_internal(&f_sig);
                        }
                        state
                            .prev_region_mat
                            .insert(reg, model.region_material[&reg].clone());
                    }
                }
            }
            state.prev_active_regions = init_regions.clone();
        }
        InitialStressMode::K0Field => {
            initialize_k0_field(
                model,
                &geoms,
                &init_regions,
                &init_mats,
                &init_pore,
                init_seep.as_ref(),
                kept,
                &mut state,
            )?;
            for &reg in &init_regions {
                state
                    .prev_region_mat
                    .insert(reg, model.region_material[&reg].clone());
            }
            state.prev_active_regions = init_regions.clone();
        }
        InitialStressMode::Gravity => {
            let mut init_stage = Stage::new("initial");
            init_stage.active_regions = Some(init_regions.clone());
            init_stage.active_structures = init_structs.clone();
            init_stage.water = model.initial.water.clone();
            init_stage.reset_displacements = true;
            init_stage.drained = true;
            let _res = solve_single_stage(
                model,
                &geoms,
                &init_stage,
                0,
                true,
                &init_pore,
                init_seep.as_ref(),
                kept,
                &mut state,
                cancel,
                on_progress,
            )?;
            state.restart_displacements();
        }
    }

    // --- User Stages ---
    let use_gravity = match model.initial.mode {
        InitialStressMode::Gravity | InitialStressMode::K0Field => true,
        InitialStressMode::Field => model.initial.gravity,
        InitialStressMode::None => false,
    };

    for (si, stage) in model.stages.iter().enumerate() {
        let active_regions = stage
            .active_regions
            .clone()
            .unwrap_or_else(|| all_regions.clone());
        let region_mats: BTreeMap<i32, &MaterialSpec> = active_regions
            .iter()
            .map(|&r| {
                let mname = stage
                    .material_override
                    .get(&r)
                    .unwrap_or(&model.region_material[&r]);
                (r, &model.materials[mname])
            })
            .collect();

        let cache_key = si + 1;
        let tight = model.watertight(&stage.active_structures);
        let over_time = stage.time.as_ref().filter(|t| t.transient_seepage);
        let schedule = over_time.map(|t| t.schedule()).unwrap_or_default();
        let before: Vec<f64> = match (over_time, &seep_out[&si].1) {
            (None, _) => Vec::new(),
            (_, Some(steady)) => steady.head.clone(),
            _ => {
                let water = match si {
                    0 => &model.initial.water,
                    _ => &model.stages[si - 1].water,
                };
                mesh.coords.iter().map(|c| water.head_at(c[0])).collect()
            }
        };
        let seepage = SeepageStage {
            drains: &stage.drains,
            tight: Some(&tight),
            transient: over_time.map(|t| Transient {
                start: &before,
                duration: t.duration,
                schedule: &schedule,
            }),
        };
        let (gp_pore, seep_res) = if let Some(ref mut cache) = cached_seepage {
            if let Some(entry) = cache.get(&cache_key) {
                entry.clone()
            } else {
                let v = evaluate_water_staged(
                    mesh,
                    &geoms,
                    model.analysis,
                    &active_regions,
                    &stage.active_structures,
                    &region_mats,
                    &stage.water,
                    seepage,
                )?;
                cache.insert(cache_key, v.clone());
                v
            }
        } else {
            evaluate_water_staged(
                mesh,
                &geoms,
                model.analysis,
                &active_regions,
                &stage.active_structures,
                &region_mats,
                &stage.water,
                seepage,
            )?
        };
        seep_out.insert(cache_key, (gp_pore.clone(), seep_res.clone()));

        let res = solve_single_stage(
            model,
            &geoms,
            stage,
            si + 1,
            use_gravity,
            &gp_pore,
            seep_res.as_ref(),
            kept,
            &mut state,
            cancel,
            on_progress,
        )?;
        results.push(res);
    }

    Ok((results, state, seep_out))
}

/// Multi-layer `K0Field` stress initialization integrating actual overlying active strata unit
/// weights (`gamma_unsat` above water table, `gamma_sat` below) up to the ground surface `y_surf(x)`.
fn initialize_k0_field(
    model: &Model,
    geoms: &[Option<BlockGeometry>],
    init_regions: &BTreeSet<i32>,
    init_mats: &BTreeMap<i32, &MaterialSpec>,
    init_pore: &[Vec<f64>],
    init_seep: Option<&SeepageResult>,
    kept: Option<&KeptStrength>,
    state: &mut SolverState,
) -> Result<()> {
    let mesh = &model.mesh;
    let global_ymax = mesh
        .coords
        .iter()
        .map(|c| c[1])
        .fold(f64::NEG_INFINITY, f64::max);

    // Extract top-facing exterior boundary segments (`ny > 0`) of active initial regions,
    // plus a triangle lookup for multi-layer vertical ray integration.
    let mut edge_cnt: BTreeMap<(usize, usize), (usize, [f64; 2], [f64; 2], [f64; 2])> =
        BTreeMap::new();
    // (bbox [xmin, xmax, ymin, ymax], a, b, c, reg, nodal_heads [ha, hb, hc])
    let mut active_tris: Vec<([f64; 4], [f64; 2], [f64; 2], [f64; 2], i32, [f64; 3])> = Vec::new();

    for (_, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !init_regions.contains(&reg) {
            continue;
        }
        let nc = match b.etype {
            ElemType::T3 | ElemType::T6 => 3,
            ElemType::Q4 | ElemType::Q8 => 4,
            _ => continue,
        };
        for e in 0..b.ne() {
            let el = b.elem(e);
            let mut cx = 0.0;
            let mut cy = 0.0;
            for &nid in &el[..nc] {
                cx += mesh.coords[nid][0];
                cy += mesh.coords[nid][1];
            }
            let cent = [cx / (nc as f64), cy / (nc as f64)];
            for i in 0..nc {
                let u = el[i];
                let v = el[(i + 1) % nc];
                let key = if u < v { (u, v) } else { (v, u) };
                edge_cnt
                    .entry(key)
                    .and_modify(|x| x.0 += 1)
                    .or_insert((1, mesh.coords[u], mesh.coords[v], cent));
            }

            let push_tri = |i0: usize, i1: usize, i2: usize, tris: &mut Vec<_>| {
                let a = mesh.coords[i0];
                let bpt = mesh.coords[i1];
                let c = mesh.coords[i2];
                let bb = [
                    a[0].min(bpt[0]).min(c[0]) - 1e-7,
                    a[0].max(bpt[0]).max(c[0]) + 1e-7,
                    a[1].min(bpt[1]).min(c[1]) - 1e-7,
                    a[1].max(bpt[1]).max(c[1]) + 1e-7,
                ];
                let h_tri = if let Some(sr) = init_seep {
                    [sr.head[i0], sr.head[i1], sr.head[i2]]
                } else {
                    [f64::NAN; 3]
                };
                tris.push((bb, a, bpt, c, reg, h_tri));
            };
            push_tri(el[0], el[1], el[2], &mut active_tris);
            if nc == 4 {
                push_tri(el[0], el[2], el[3], &mut active_tris);
            }
        }
    }

    let mut top_segs: Vec<([f64; 2], [f64; 2])> = Vec::new();
    for (_, (cnt, p0, p1, cent)) in edge_cnt {
        if cnt != 1 {
            continue;
        }
        let dx = p1[0] - p0[0];
        let dy = p1[1] - p0[1];
        if dx.abs() <= 1e-9 {
            continue;
        }
        let mid = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])];
        let mut sign = 1.0;
        if dy * (cent[0] - mid[0]) - dx * (cent[1] - mid[1]) > 0.0 {
            sign = -1.0;
        }
        let ny = -sign * dx;
        if ny > 0.0 {
            if p0[0] <= p1[0] {
                top_segs.push((p0, p1));
            } else {
                top_segs.push((p1, p0));
            }
        }
    }

    let surface_y_at = |x: f64| -> f64 {
        if let Some(y_explicit) = model.initial.surface_y {
            return y_explicit;
        }
        let mut best_y = f64::NEG_INFINITY;
        for &(a, b) in &top_segs {
            if x >= a[0] - 1e-7 && x <= b[0] + 1e-7 {
                let t = ((x - a[0]) / (b[0] - a[0])).clamp(0.0, 1.0);
                let y = a[1] + t * (b[1] - a[1]);
                best_y = best_y.max(y);
            }
        }
        if best_y.is_finite() {
            best_y
        } else {
            global_ymax
        }
    };

    let sample_gamma_at = |x: f64, y: f64, fallback_spec: &MaterialSpec| -> f64 {
        for &(bb, a, b, c, reg, h_tri) in &active_tris {
            if x < bb[0] || x > bb[1] || y < bb[2] || y > bb[3] {
                continue;
            }
            let det = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
            if det.abs() <= 1e-24 {
                continue;
            }
            let u = ((x - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (y - a[1])) / det;
            let v = ((b[0] - a[0]) * (y - a[1]) - (x - a[0]) * (b[1] - a[1])) / det;
            if u >= -1e-6 && v >= -1e-6 && u + v <= 1.0 + 1e-6 {
                let sp = init_mats[&reg];
                let is_wet = match &model.initial.water {
                    WaterCondition::None => false,
                    WaterCondition::PiezoLine { .. } => model.initial.water.head_at(x) > y,
                    WaterCondition::Seepage { .. } => {
                        let w0 = 1.0 - u - v;
                        let h = w0 * h_tri[0] + u * h_tri[1] + v * h_tri[2];
                        h.is_finite() && h > y
                    }
                };
                return if is_wet && sp.gamma_sat > 0.0 {
                    sp.gamma_sat
                } else {
                    sp.gamma_unsat
                };
            }
        }
        let is_wet = matches!(&model.initial.water, WaterCondition::PiezoLine { .. })
            && model.initial.water.head_at(x) > y;
        if is_wet && fallback_spec.gamma_sat > 0.0 {
            fallback_spec.gamma_sat
        } else {
            fallback_spec.gamma_unsat
        }
    };

    for (bi, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !init_regions.contains(&reg) {
            continue;
        }
        let Some(geom) = &geoms[bi] else { continue };
        let spec = init_mats[&reg];
        let k0 = model.initial.k0.unwrap_or_else(|| spec.effective_k0());
        let mat = BlockMaterial::new(model, kept, &model.region_material[&reg], bi)?;
        for idx in 0..(geom.ne * geom.ngp) {
            let [xg, yg] = geom.gp_xy[idx];
            let y_surf = surface_y_at(xg);
            let depth = (y_surf - yg).max(0.0);
            let p = init_pore[bi][idx];
            let n_slices = 16usize;
            let dy = depth / (n_slices as f64);
            let mut sv_tot = 0.0;
            if depth > 0.0 {
                for m in 0..n_slices {
                    let ym = yg + ((m as f64) + 0.5) * dy;
                    sv_tot += dy * sample_gamma_at(xg, ym, spec);
                }
            }
            let sv_eff = -(sv_tot - p).max(0.0);
            let sh_eff = k0 * sv_eff;
            let sig = [sh_eff, sv_eff, sh_eff, 0.0];
            state.sig[bi][idx] = sig;
            state.q[bi][idx] = mat.of(idx / geom.ngp).initial_internal(&sig);
        }
    }
    Ok(())
}

/// Constitutive models of a block, where some elements may keep their unreduced strength.
struct BlockMaterial<'a> {
    model: Box<dyn ConstitutiveModel>,
    kept: Option<(Box<dyn ConstitutiveModel>, &'a [bool])>,
}

impl<'a> BlockMaterial<'a> {
    fn new(
        model: &Model,
        kept: Option<&'a KeptStrength>,
        name: &str,
        block: usize,
    ) -> Result<Self> {
        let apex = model.settings.apex_stiffness_ratio;
        let kept = match kept {
            Some(k) if k.elements[block].contains(&true) => {
                Some((build_material(&k.model.materials[name], apex)?, &k.elements[block][..]))
            }
            _ => None,
        };
        Ok(Self {
            model: build_material(&model.materials[name], apex)?,
            kept,
        })
    }

    fn of(&self, element: usize) -> &dyn ConstitutiveModel {
        match &self.kept {
            Some((model, elements)) if elements[element] => &**model,
            _ => &*self.model,
        }
    }
}

/// Output of evaluating a single continuum element across its Gauss points (used for `rayon` parallelism).
struct ContinuumElemOut {
    fe: Vec<f64>,
    ke: Option<Vec<f64>>,
    gp_states: Option<Vec<(Stress4, Vec<f64>, PlasticFlag, f64)>>,
}

/// Committed substep state inside `solve_single_stage` so multi-substep stages integrate plasticity incrementally.
#[derive(Clone)]
struct SubstepState {
    u_base: Vec<f64>,
    /// Load factor, which is also the share of the time that has passed.
    lam: f64,
    sig: Vec<Vec<Stress4>>,
    q: Vec<Vec<Vec<f64>>>,
    flag: Vec<Vec<PlasticFlag>>,
    pe: Vec<Vec<f64>>,
    bar_n: BTreeMap<String, Vec<f64>>,
    bond_q: BTreeMap<String, Vec<[f64; 2]>>,
    iface_plastic: BTreeMap<String, Vec<[f64; 2]>>,
}

/// Points of brittle rock that broke while the load step looked for equilibrium. Without this they
/// could break and heal in turn from one iteration to the next.
struct Broken {
    /// For each point of a block, or nothing for blocks that are not brittle.
    points: Vec<Vec<AtomicBool>>,
    lam: Cell<f64>,
    tries: Cell<usize>,
}

/// Tries in a load step before points stay broken. Steps with little breaking are done by then.
const FREE_TRIES: usize = 5;

impl Broken {
    fn begin_try(&self, lam: f64) {
        if self.lam.replace(lam) != lam {
            self.tries.set(0);
            let points = self.points.iter().flatten();
            points.for_each(|p| p.store(false, Ordering::Relaxed));
        }
        self.tries.set(self.tries.get() + 1);
    }
}

struct SubstepCommitOut {
    sig: Vec<Vec<Stress4>>,
    q: Vec<Vec<Vec<f64>>>,
    flag: Vec<Vec<PlasticFlag>>,
    pe: Vec<Vec<f64>>,
    bar_n: BTreeMap<String, Vec<f64>>,
    bond_q: BTreeMap<String, Vec<[f64; 2]>>,
    iface_plastic: BTreeMap<String, Vec<[f64; 2]>>,
    beams: BTreeMap<String, Vec<BeamEndForces>>,
    bars: BTreeMap<String, Vec<f64>>,
    ifaces: BTreeMap<String, Vec<InterfacePointResult>>,
}

#[allow(clippy::too_many_arguments)]
fn solve_single_stage<P>(
    model: &Model,
    geoms: &[Option<BlockGeometry>],
    stage: &Stage,
    stage_idx: usize,
    use_gravity: bool,
    gp_pore: &[Vec<f64>],
    seep_res: Option<&SeepageResult>,
    kept: Option<&KeptStrength>,
    state: &mut SolverState,
    cancel: Option<&AtomicBool>,
    on_progress: &mut P,
) -> Result<StageResult>
where
    P: FnMut(SolveProgress),
{
    let mesh = &model.mesh;
    let all_regions: BTreeSet<i32> = mesh.regions().into_iter().collect();
    let active_regions = stage
        .active_regions
        .clone()
        .unwrap_or_else(|| all_regions.clone());
    let active_structures = stage.active_structures.clone();

    if stage.reset_displacements {
        state.restart_displacements();
    }

    // Build constitutive models per active region.
    let mut region_specs: BTreeMap<i32, &MaterialSpec> = BTreeMap::new();
    let mut is_linear = true;
    for &reg in &active_regions {
        let mname = stage
            .material_override
            .get(&reg)
            .unwrap_or(&model.region_material[&reg]);
        let spec = &model.materials[mname];
        if spec.is_plastic() {
            is_linear = false;
        }
        region_specs.insert(reg, spec);
    }
    let mut block_materials: BTreeMap<usize, BlockMaterial> = BTreeMap::new();
    for (bi, b) in mesh.continuum_blocks() {
        if let Some(reg) = b.region.filter(|r| active_regions.contains(r)) {
            let name = stage.material_override.get(&reg).unwrap_or(&model.region_material[&reg]);
            block_materials.insert(bi, BlockMaterial::new(model, kept, name, bi)?);
        }
    }

    // Zero stress & excess pore in newly deactivated (excavated) regions, and ensure internal
    // state vectors `q` match the active constitutive model when a region is newly activated
    // or switches material via `stage.material_override`.
    for (bi, b) in mesh.continuum_blocks() {
        if let Some(reg) = b.region {
            if !active_regions.contains(&reg) {
                state.sig[bi].fill([0.0; 4]);
                state.strain[bi].fill([0.0; 4]);
                state.strain_origin[bi].fill([0.0; 4]);
                state.excess_pore[bi].fill(0.0);
                state.flag[bi].fill(PlasticFlag::Elastic);
            } else {
                if stage.drained {
                    state.excess_pore[bi].fill(0.0);
                }
                let cur_mname = stage
                    .material_override
                    .get(&reg)
                    .unwrap_or(&model.region_material[&reg]);
                let newly_active = !state.prev_active_regions.contains(&reg);
                let mat_changed = state
                    .prev_region_mat
                    .get(&reg)
                    .is_some_and(|prev| prev != cur_mname);
                let materials = &block_materials[&bi];
                let req_nq = materials.model.n_internal();
                let per_element = state.q[bi].len() / b.ne().max(1);
                for idx in 0..state.q[bi].len() {
                    let cmod = materials.of(idx / per_element);
                    if newly_active || mat_changed || state.q[bi][idx].len() != req_nq {
                        let ep_keep = if mat_changed {
                            state.q[bi][idx].first().copied().unwrap_or(0.0)
                        } else {
                            0.0
                        };
                        let mut q_init = cmod.initial_internal(&state.sig[bi][idx]);
                        if !q_init.is_empty() && mat_changed {
                            q_init[0] = ep_keep;
                        }
                        state.q[bi][idx] = q_init;
                    }
                }
                state.prev_region_mat.insert(reg, cur_mname.clone());
            }
        }
    }

    // Initialize reference displacements and internal plastic history for newly activated structures.
    for b in &mesh.blocks {
        if b.is_continuum() {
            continue;
        }
        let Some(ref tag) = b.tag else { continue };
        if active_structures.contains(tag) && !state.struct_u_ref.contains_key(tag) {
            state.struct_u_ref.insert(tag.clone(), state.u.clone());
            state.struct_rz_ref.insert(tag.clone(), state.rz.clone());
            state.struct_slip_ref.insert(tag.clone(), state.slip.clone());
            state.struct_activation_stage.insert(tag.clone(), stage_idx);
            match b.etype {
                ElemType::Bar2 | ElemType::Tendon3 => {
                    let pre_2d = model
                        .bolts
                        .get(tag)
                        .map(|s| s.pretension / s.spacing_out_of_plane)
                        .unwrap_or(0.0);
                    state.bar_n.insert(tag.clone(), vec![pre_2d; b.ne()]);
                }
                ElemType::Bond4 => {
                    let pre_2d = model
                        .bolts
                        .get(tag)
                        .map(|s| s.pretension / s.spacing_out_of_plane)
                        .unwrap_or(0.0);
                    state.bar_n.insert(tag.clone(), vec![pre_2d; b.ne()]);
                    state.bond_q.insert(tag.clone(), vec![[0.0, 0.0]; b.ne()]);
                }
                ElemType::Iface4 | ElemType::Iface6 => {
                    let tr =
                        project_interface_initial_tractions(mesh, b, &active_regions, &state.sig);
                    let n_pts = tr.len();
                    state.iface_init_tractions.insert(tag.clone(), tr);
                    state
                        .iface_plastic
                        .insert(tag.clone(), vec![[0.0, 0.0]; n_pts]);
                }
                _ => {}
            }
        }
    }

    if !active_structures.is_empty() {
        for tag in &active_structures {
            if model.interfaces.contains_key(tag) || model.bolts.contains_key(tag) {
                is_linear = false;
            }
        }
    }

    let dm = DofMap::build(mesh, &active_regions, &active_structures);
    restart_backfilled_interfaces(mesh, &dm, &active_structures, state);
    let nodal_pore = compute_nodal_pore(mesh, &stage.water, seep_res);

    // Precompute effective liner specifications for this stage (honoring initial-stage shotcrete curing).
    let mut active_liner_specs: BTreeMap<String, tensolyth_model::LinerSpec> = BTreeMap::new();
    for (tag, spec) in &model.liners {
        if active_structures.contains(tag) {
            let is_install_stage = state.struct_activation_stage.get(tag) == Some(&stage_idx);
            let own = if is_install_stage {
                spec.initial_capacity_percent
            } else {
                100.0
            };
            let percent = stage.liner_capacity.get(tag).copied().unwrap_or(own);
            let eff_spec = if percent < 100.0 {
                spec.at_shotcrete_capacity(percent)?
            } else {
                spec.clone()
            };
            // A stiffer section takes its share of later deformation only: what the liner carries
            // stays, and deformation counts from here on.
            if let Some((last_spec, forces)) = state.beam_last.get(tag) {
                if *last_spec != eff_spec {
                    state.beam_locked.insert(tag.clone(), forces.clone());
                    state.struct_u_ref.insert(tag.clone(), state.u.clone());
                    state.struct_rz_ref.insert(tag.clone(), state.rz.clone());
                }
            }
            active_liner_specs.insert(tag.clone(), eff_spec);
        }
    }

    // Pore pressures as unknowns: over time, or for stages without it if the settings say so.
    let undrained = |reg: &i32| {
        matches!(region_specs[reg].drainage, Drainage::UndrainedA | Drainage::UndrainedB)
    };
    let mixed = stage.time.is_some() || model.settings.mixed_undrained;
    let coupling = if mixed && !stage.drained && active_regions.iter().any(undrained) {
        let of_region = |bi: usize| mesh.blocks[bi].region.filter(|r| active_regions.contains(r));
        let blocks: Vec<(usize, &MaterialSpec)> = mesh
            .continuum_blocks()
            .filter_map(|(bi, _)| Some((bi, region_specs[&of_region(bi).filter(undrained)?])))
            .collect();
        let tight = model.watertight(&active_structures);
        let wet = blocks.iter().flat_map(|&(bi, _)| corner_nodes(&mesh.blocks[bi]));
        let nodes = WaterNodes::new(mesh, wet, &active_structures, &tight);
        let mut open = BTreeSet::new();
        if stage.time.is_some() {
            let set = |name: &String| mesh.node_sets.get(name).into_iter().flatten().copied();
            open = free_surface_nodes(
                mesh, &dm, &active_regions, &active_structures, &tight, &model.fixities,
            );
            for n in stage.sealed.iter().flat_map(set) {
                open.remove(&n);
            }
            open.extend(stage.drains.iter().flat_map(|d| set(&d.node_set)));
            if let WaterCondition::Seepage { head_bcs, seepage_faces, .. } = &stage.water {
                open.extend(head_bcs.iter().flat_map(|h| set(&h.node_set)));
                open.extend(seepage_faces.iter().flat_map(set));
            }
            // Drained ground takes up the water of the ground next to it.
            for (bi, b) in mesh.continuum_blocks() {
                let drains = |r: &i32| region_specs[r].drainage == Drainage::Drained;
                if of_region(bi).is_some_and(|r| drains(&r)) {
                    open.extend(&b.conn);
                }
            }
        }
        let stiffness = |bi: usize, e: usize| {
            let first = e * geoms[bi].as_ref().map_or(1, |g| g.ngp);
            let (sig, q) = (&state.sig[bi][first], &state.q[bi][first]);
            let cmod = block_materials[&bi].of(e);
            let spec = region_specs[&mesh.blocks[bi].region.unwrap_or_default()];
            Stiffness {
                water: spec.kw_n.unwrap_or(100.0 * cmod.bulk_modulus(sig, q)),
                shear: cmod.elastic_tangent(sig, q)[3][3],
            }
        };
        Some(Coupling::new(
            mesh,
            geoms,
            dm.ndof,
            &dm.u_dof,
            blocks,
            nodes,
            stiffness,
            &state.excess_pore,
            state.nodal_excess.as_deref(),
            &open,
        )?)
    } else {
        None
    };
    let duration = stage.time.as_ref().map_or(0.0, |t| t.duration);
    let ndof = dm.ndof + coupling.as_ref().map_or(0, Coupling::count);

    // Assemble external force vector f_target for this stage.
    let mut f_target = vec![0.0; ndof];
    let interior_map = build_edge_interior_map(mesh, &active_regions);
    if use_gravity {
        add_body_forces(
            mesh,
            geoms,
            &dm,
            &active_regions,
            &region_specs,
            gp_pore,
            stage.seismic_kh,
            stage.seismic_kv,
            &mut f_target,
        );
        for b in &mesh.blocks {
            if b.etype == ElemType::Beam2 {
                if let Some(ref tag) = b.tag {
                    if let Some(spec) = active_liner_specs.get(tag) {
                        add_liner_body_forces(
                            mesh,
                            b,
                            spec,
                            model.analysis,
                            &dm,
                            stage.seismic_kh,
                            stage.seismic_kv,
                            &mut f_target,
                        );
                    }
                }
            }
        }
    }
    add_stage_loads(
        mesh,
        &dm,
        model.analysis,
        &stage.loads,
        &interior_map,
        &mut f_target,
    )?;
    if !matches!(stage.water, WaterCondition::None) {
        add_submerged_boundary_pressure(
            mesh,
            &dm,
            model.analysis,
            &active_regions,
            &active_structures,
            &model.fixities,
            &stage.water,
            seep_res,
            &interior_map,
            &mut f_target,
        );
    }

    let mut u_start = dm.gather_u(&state.u, &state.rz, &state.slip);
    if let Some(c) = &coupling {
        u_start.extend(c.initial());
        c.write_points(mesh, geoms, &u_start, &mut state.excess_pore);
    }

    let sub_cell = RefCell::new(SubstepState {
        u_base: u_start.clone(),
        lam: 0.0,
        sig: state.sig.clone(),
        q: state.q.clone(),
        flag: state.flag.clone(),
        pe: state.excess_pore.clone(),
        bar_n: state.bar_n.clone(),
        bond_q: state.bond_q.clone(),
        iface_plastic: state.iface_plastic.clone(),
    });

    let brittle = |b: &ElementBlock| {
        let spec = b.region.and_then(|r| region_specs.get(&r));
        spec.is_some_and(|m| m.residual.is_some_and(|r| r.strain == 0.0))
    };
    let points = mesh.blocks.iter().zip(&state.sig).map(|(b, sig)| {
        let count = if brittle(b) { sig.len() } else { 0 };
        (0..count).map(|_| AtomicBool::new(false)).collect()
    });
    let broken =
        Broken { points: points.collect(), lam: Cell::new(f64::NAN), tries: Cell::new(0) };

    let eval_from_sub = |u_vec: &[f64],
                         lam: f64,
                         want_k: bool,
                         want_commit: bool,
                         sub: &SubstepState|
     -> Result<(EvalResult, Option<SubstepCommitOut>)> {
        let mut f_int = vec![0.0; ndof];
        let mut kb = if want_k {
            Some(SparseBuilder::new(ndof))
        } else {
            None
        };

        let du_vec: Vec<f64> = u_vec.iter().zip(&sub.u_base).map(|(a, b)| a - b).collect();

        let mut next_sig = if want_commit {
            Some(sub.sig.clone())
        } else {
            None
        };
        let mut next_q = if want_commit {
            Some(sub.q.clone())
        } else {
            None
        };
        let mut next_flag = if want_commit {
            Some(sub.flag.clone())
        } else {
            None
        };
        let mut next_pe = if want_commit {
            Some(sub.pe.clone())
        } else {
            None
        };

        // 1. Continuum blocks (parallelized across elements via `rayon` when `ne >= 32`).
        for (bi, b) in mesh.continuum_blocks() {
            let Some(reg) = b.region else { continue };
            if !active_regions.contains(&reg) {
                continue;
            }
            let Some(geom) = &geoms[bi] else { continue };
            let materials = &block_materials[&bi];
            let spec = region_specs[&reg];
            let undrained_ab = !stage.drained
                && coupling.is_none()
                && matches!(spec.drainage, Drainage::UndrainedA | Drainage::UndrainedB);
            let ndof_e = 2 * geom.nen;
            let days = (lam - sub.lam) * duration / 86_400.0;
            let st_sig_b = &sub.sig[bi];
            let st_q_b = &sub.q[bi];
            let st_pe_b = &sub.pe[bi];
            let broken_b = &broken.points[bi];
            let keep_broken = broken.tries.get() > FREE_TRIES;
            // Where the plastic strain of the rock is, next to that of its joints.
            let rock = usize::from(!spec.joint_sets.is_empty());

            let eval_elem = |e: usize| -> Result<ContinuumElemOut> {
                let cmod = materials.of(e);
                let el = b.elem(e);
                let mut du_e = vec![0.0; ndof_e];
                for a in 0..geom.nen {
                    let d = dm.u_dof[el[a]];
                    du_e[2 * a] = du_vec[d[0]];
                    du_e[2 * a + 1] = du_vec[d[1]];
                }

                let mut fe = vec![0.0; ndof_e];
                let mut ke = if want_k {
                    Some(vec![0.0; ndof_e * ndof_e])
                } else {
                    None
                };
                let mut gp_out = if want_commit {
                    Some(Vec::with_capacity(geom.ngp))
                } else {
                    None
                };
                let mut db = if want_k {
                    vec![0.0; 4 * ndof_e]
                } else {
                    Vec::new()
                };

                for g in 0..geom.ngp {
                    let idx = e * geom.ngp + g;
                    let bmat = &geom.b_mat[idx];
                    let mut deps: Strain4 = [0.0; 4];
                    for r in 0..4 {
                        let mut sum = 0.0;
                        let row = r * ndof_e;
                        for c in 0..ndof_e {
                            sum += bmat[row + c] * du_e[c];
                        }
                        deps[r] = sum;
                    }

                    let old_q = &st_q_b[idx];
                    let point = broken_b.get(idx).filter(|_| keep_broken && old_q[rock] == 0.0);
                    let res = if point.is_some_and(|p| p.load(Ordering::Relaxed)) {
                        let mut q = old_q.clone();
                        q[rock] = f64::MIN_POSITIVE;
                        cmod.integrate_over(&st_sig_b[idx], &deps, &q, days)?
                    } else {
                        cmod.integrate_over(&st_sig_b[idx], &deps, old_q, days)?
                    };
                    if let Some(point) = point.filter(|_| res.q[rock] > 0.0) {
                        point.store(true, Ordering::Relaxed);
                    }
                    let mut sig_tot = res.sig;
                    let mut dep = res.dep;
                    let mut pe_new = st_pe_b[idx];

                    if undrained_ab {
                        let k_eff = cmod.bulk_modulus(&res.sig, &res.q);
                        let kw_n = spec.kw_n.unwrap_or(100.0 * k_eff);
                        let deps_v = deps[0] + deps[1] + deps[2];
                        pe_new -= kw_n * deps_v;
                        sig_tot[0] -= pe_new;
                        sig_tot[1] -= pe_new;
                        sig_tot[2] -= pe_new;
                        for i in 0..3 {
                            for j in 0..3 {
                                dep[i][j] += kw_n;
                            }
                        }
                    }

                    if let Some(ref mut gpo) = gp_out {
                        gpo.push((res.sig, res.q, res.flag, pe_new));
                    }

                    let wd = geom.wdet[idx];
                    for a in 0..geom.nen {
                        let mut fx = 0.0;
                        let mut fy = 0.0;
                        for r in 0..4 {
                            let row = r * ndof_e;
                            fx += bmat[row + 2 * a] * sig_tot[r];
                            fy += bmat[row + 2 * a + 1] * sig_tot[r];
                        }
                        fe[2 * a] += fx * wd;
                        fe[2 * a + 1] += fy * wd;
                    }

                    if let Some(ref mut ke_mat) = ke {
                        for r in 0..4 {
                            for c in 0..ndof_e {
                                let mut s = 0.0;
                                for k in 0..4 {
                                    s += dep[r][k] * bmat[k * ndof_e + c];
                                }
                                db[r * ndof_e + c] = s * wd;
                            }
                        }
                        for ca in 0..ndof_e {
                            for cb in 0..ndof_e {
                                let mut val = 0.0;
                                for r in 0..4 {
                                    val += bmat[r * ndof_e + ca] * db[r * ndof_e + cb];
                                }
                                ke_mat[ca * ndof_e + cb] += val;
                            }
                        }
                    }
                }

                Ok(ContinuumElemOut {
                    fe,
                    ke,
                    gp_states: gp_out,
                })
            };

            let elem_outs: Vec<ContinuumElemOut> = if b.ne() >= 32 {
                (0..b.ne())
                    .into_par_iter()
                    .map(eval_elem)
                    .collect::<Result<Vec<_>>>()?
            } else {
                (0..b.ne()).map(eval_elem).collect::<Result<Vec<_>>>()?
            };

            // Deterministic element-order reduction into global `f_int`, `kb`, and committed GP states.
            for (e, out) in elem_outs.into_iter().enumerate() {
                let el = b.elem(e);
                for a in 0..geom.nen {
                    let d = dm.u_dof[el[a]];
                    f_int[d[0]] += out.fe[2 * a];
                    f_int[d[1]] += out.fe[2 * a + 1];
                }
                if let (Some(ref mut builder), Some(ref ke_mat)) = (&mut kb, &out.ke) {
                    for a in 0..geom.nen {
                        let da = dm.u_dof[el[a]];
                        for b_n in 0..geom.nen {
                            let db_dof = dm.u_dof[el[b_n]];
                            for ia in 0..2 {
                                let ca = 2 * a + ia;
                                for ib in 0..2 {
                                    let cb = 2 * b_n + ib;
                                    let val = ke_mat[ca * ndof_e + cb];
                                    if val != 0.0 {
                                        builder.add(da[ia], db_dof[ib], val);
                                    }
                                }
                            }
                        }
                    }
                }
                if let Some(gps) = out.gp_states {
                    let ns = next_sig.as_mut().unwrap();
                    let nq = next_q.as_mut().unwrap();
                    let nf = next_flag.as_mut().unwrap();
                    let np = next_pe.as_mut().unwrap();
                    for (g, (s_v, q_v, f_v, p_v)) in gps.into_iter().enumerate() {
                        let idx = e * geom.ngp + g;
                        ns[bi][idx] = s_v;
                        nq[bi][idx] = q_v;
                        nf[bi][idx] = f_v;
                        np[bi][idx] = p_v;
                    }
                }
            }
        }

        if let Some(c) = &coupling {
            let dt = (lam - sub.lam) * duration;
            c.assemble(u_vec, &du_vec, dt, &mut f_int, kb.as_mut());
            if let Some(points) = &mut next_pe {
                c.write_points(mesh, geoms, u_vec, points);
            }
        }

        // Biot steady pore pressure force (skipped on UndrainedC total-stress regions).
        add_biot_pore_force(
            mesh,
            geoms,
            &dm,
            &active_regions,
            &region_specs,
            gp_pore,
            &mut f_int,
        );

        // 2. Structural & interface blocks.
        let mut next_bar_n = if want_commit {
            Some(sub.bar_n.clone())
        } else {
            None
        };
        let mut next_bond_q = if want_commit {
            Some(sub.bond_q.clone())
        } else {
            None
        };
        let mut next_iface_p = if want_commit {
            Some(sub.iface_plastic.clone())
        } else {
            None
        };
        let mut out_beams = BTreeMap::new();
        let mut out_bars = BTreeMap::new();
        let mut out_ifaces = BTreeMap::new();

        for (bi, b) in mesh.structural_blocks() {
            let Some(ref tag) = b.tag else { continue };
            if !active_structures.contains(tag) {
                continue;
            }
            let u_ref_g = dm.gather_u(
                &state.struct_u_ref[tag],
                &state.struct_rz_ref[tag],
                &state.struct_slip_ref[tag],
            );

            match b.etype {
                ElemType::Beam2 => {
                    if let Some(spec) = active_liner_specs.get(tag) {
                        let u_rel: Vec<f64> =
                            u_vec.iter().zip(&u_ref_g).map(|(a, b)| a - b).collect();
                        let ef = assemble_beams(
                            mesh,
                            b,
                            spec,
                            model.analysis,
                            &dm,
                            &u_rel,
                            state.beam_locked.get(tag).map(Vec::as_slice).unwrap_or(&[]),
                            kb.as_mut(),
                            &mut f_int,
                        )?;
                        if want_commit {
                            out_beams.insert(tag.clone(), ef);
                        }
                    }
                }
                ElemType::Bar2 => {
                    if let Some(spec) = model.bolts.get(tag) {
                        let prev_n = sub.bar_n.get(tag).map(Vec::as_slice).unwrap_or(&[]);
                        let ax = assemble_bars(
                            mesh,
                            b,
                            spec,
                            model.analysis,
                            &dm,
                            &du_vec,
                            prev_n,
                            kb.as_mut(),
                            &mut f_int,
                        )?;
                        if let Some(ref mut bn) = next_bar_n {
                            bn.insert(tag.clone(), ax.clone());
                            out_bars.insert(tag.clone(), ax);
                        }
                    }
                }
                ElemType::Bond4 => {
                    if let Some(spec) = model.bolts.get(tag) {
                        let prev_n = sub.bar_n.get(tag).map(Vec::as_slice).unwrap_or(&[]);
                        let prev_q = sub.bond_q.get(tag).map(Vec::as_slice).unwrap_or(&[]);
                        let (ax, bq) = assemble_bonded_bars(
                            mesh,
                            b,
                            spec,
                            model.analysis,
                            &dm,
                            &du_vec,
                            prev_n,
                            prev_q,
                            kb.as_mut(),
                            &mut f_int,
                        )?;
                        if let Some(ref mut bn) = next_bar_n {
                            bn.insert(tag.clone(), ax.clone());
                            out_bars.insert(tag.clone(), ax);
                        }
                        if let Some(ref mut bqm) = next_bond_q {
                            bqm.insert(tag.clone(), bq);
                        }
                    }
                }
                ElemType::Tendon3 => {
                    if let Some(spec) = model.bolts.get(tag) {
                        let prev_n = sub.bar_n.get(tag).map(Vec::as_slice).unwrap_or(&[]);
                        let ax = assemble_unbonded_tendons(
                            mesh,
                            b,
                            spec,
                            model.analysis,
                            &dm,
                            &du_vec,
                            prev_n,
                            kb.as_mut(),
                            &mut f_int,
                        )?;
                        if let Some(ref mut bn) = next_bar_n {
                            bn.insert(tag.clone(), ax.clone());
                            out_bars.insert(tag.clone(), ax);
                        }
                    }
                }
                ElemType::Iface4 | ElemType::Iface6 => {
                    if let Some(spec) = model.interfaces.get(tag) {
                        // A contact gap is geometric, so it does not depend on the installation.
                        let u_ref_g = match spec.law {
                            InterfaceLaw::UnilateralNormal => {
                                dm.gather_u(&state.u_origin, &state.rz, &state.slip)
                            }
                            InterfaceLaw::Goodman | InterfaceLaw::BartonBandis => u_ref_g,
                        };
                        let init_tr = state
                            .iface_init_tractions
                            .get(tag)
                            .map(Vec::as_slice)
                            .unwrap_or(&[]);
                        let prev_pl = sub
                            .iface_plastic
                            .get(tag)
                            .map(Vec::as_slice)
                            .unwrap_or(&[]);
                        let full = kept.map(|k| (&k.elements[bi], &k.model.interfaces[tag]));
                        let res = assemble_interface(
                            mesh,
                            b,
                            |e| match full {
                                Some((elements, full)) if elements[e] => full,
                                _ => spec,
                            },
                            model.analysis,
                            &dm,
                            u_vec,
                            &u_ref_g,
                            init_tr,
                            prev_pl,
                            &dm.live_interfaces[bi],
                            &nodal_pore,
                            kb.as_mut(),
                            &mut f_int,
                        )?;
                        if let Some(ref mut ipm) = next_iface_p {
                            ipm.insert(
                                tag.clone(),
                                res.iter().map(|r| r.plastic_disp).collect(),
                            );
                            out_ifaces.insert(tag.clone(), res);
                        }
                    }
                }
                _ => {}
            }
        }

        let k_tan = match kb {
            Some(builder) => Some(builder.to_csc()?),
            None => None,
        };
        let commit_out = if want_commit {
            Some(SubstepCommitOut {
                sig: next_sig.unwrap(),
                q: next_q.unwrap(),
                flag: next_flag.unwrap(),
                pe: next_pe.unwrap(),
                bar_n: next_bar_n.unwrap(),
                bond_q: next_bond_q.unwrap(),
                iface_plastic: next_iface_p.unwrap(),
                beams: out_beams,
                bars: out_bars,
                ifaces: out_ifaces,
            })
        } else {
            None
        };
        Ok((EvalResult { f_int, k_tan }, commit_out))
    };

    // Baseline internal force at u_start (before this stage's loading/excavation).
    let (ev0, init_out) = eval_from_sub(&u_start, 0.0, false, true, &sub_cell.borrow())?;
    let f_base = ev0.f_int;
    let init_commit = init_out.unwrap();
    let mut stage_beams = init_commit.beams;
    let mut stage_bars = init_commit.bars;
    let mut stage_ifaces = init_commit.ifaces;

    // Apply load_split: target force is f_base + load_split * (f_target - f_base).
    let mut f_stage_target = vec![0.0; ndof];
    for d in 0..ndof {
        f_stage_target[d] = f_base[d] + stage.load_split * (f_target[d] - f_base[d]);
    }

    // Collect Dirichlet boundary conditions (fixities + prescribed displacements).
    let mut fixed_map: BTreeMap<usize, f64> = BTreeMap::new();
    for fx in &model.fixities {
        if let Some(nodes) = mesh.node_sets.get(&fx.node_set) {
            for &nid in nodes {
                let ud = dm.u_dof[nid];
                if ud[0] != usize::MAX {
                    if fx.ux {
                        fixed_map.insert(ud[0], 0.0);
                    }
                    if fx.uy {
                        fixed_map.insert(ud[1], 0.0);
                    }
                }
                if fx.rz && dm.rz_dof[nid] != usize::MAX {
                    fixed_map.insert(dm.rz_dof[nid], 0.0);
                }
            }
        }
    }
    for disp in model.displacements.iter().chain(&stage.displacements) {
        if let Some(nodes) = mesh.node_sets.get(&disp.node_set) {
            for &nid in nodes {
                let ud = dm.u_dof[nid];
                if ud[0] != usize::MAX {
                    if let Some(ux) = disp.ux {
                        fixed_map.insert(ud[0], ux - u_start[ud[0]]);
                    }
                    if let Some(uy) = disp.uy {
                        fixed_map.insert(ud[1], uy - u_start[ud[1]]);
                    }
                }
            }
        }
    }
    if let Some(c) = &coupling {
        fixed_map.extend(c.prescribed());
    }
    let fixed_dofs: Vec<(usize, f64)> = fixed_map.into_iter().collect();

    let creeps = region_specs.iter().any(|(r, m)| active_regions.contains(r) && m.creeps());
    let time_steps = stage.time.as_ref().filter(|_| coupling.is_some() || creeps);
    let time_steps = time_steps.map(|t| TimeSteps { ends: t.schedule(), sudden_from: dm.ndof });
    let mut settings = model.settings.clone();
    if coupling.is_some() {
        // The matrix changes with the time step, so it cannot be kept.
        settings.method = NonlinearMethod::NewtonRaphson;
    }
    let mut course = Vec::new();

    let (u_final, react_g, stats) = solve_nonlinear(
        ndof,
        &u_start,
        &f_base,
        &f_stage_target,
        &fixed_dofs,
        &settings,
        is_linear,
        cancel,
        time_steps.as_ref(),
        |u_try, lam, want_k| {
            broken.begin_try(lam);
            let sub = sub_cell.borrow();
            let (ev, _) = eval_from_sub(u_try, lam, want_k, false, &sub)?;
            Ok(ev)
        },
        |u_conv, lam| {
            let out = {
                let sub = sub_cell.borrow();
                let (_, Some(c_out)) = eval_from_sub(u_conv, lam, false, true, &sub)? else {
                    unreachable!()
                };
                c_out
            };
            let mut sub = sub_cell.borrow_mut();
            if time_steps.is_some() {
                let moved = dm.u_dof.iter().filter(|d| d[0] != usize::MAX);
                let moved = moved.map(|d| u_conv[d[0]].hypot(u_conv[d[1]]));
                course.push(TimePoint {
                    time: lam * duration,
                    max_disp: moved.fold(0.0, f64::max),
                    max_excess: coupling.as_ref().map_or(0.0, |c| c.largest(u_conv)),
                });
            }
            sub.u_base = u_conv.to_vec();
            sub.lam = lam;
            sub.sig = out.sig;
            sub.q = out.q;
            sub.flag = out.flag;
            sub.pe = out.pe;
            sub.bar_n = out.bar_n;
            sub.bond_q = out.bond_q;
            sub.iface_plastic = out.iface_plastic;
            stage_beams = out.beams;
            stage_bars = out.bars;
            stage_ifaces = out.ifaces;
            Ok(())
        },
        |lam, iter, rel_force| {
            on_progress(SolveProgress {
                stage_index: stage_idx,
                stage_name: stage.name.clone(),
                lam,
                iter,
                rel_force,
            });
        },
    )?;

    for (&bi, _) in &block_materials {
        let (b, Some(geom)) = (&mesh.blocks[bi], &geoms[bi]) else { continue };
        for (idx, strain) in state.strain[bi].iter_mut().enumerate() {
            let dofs = b.elem(idx / geom.ngp).iter().flat_map(|&n| dm.u_dof[n]);
            for (c, d) in dofs.enumerate() {
                let du = u_final[d] - u_start[d];
                for (r, value) in strain.iter_mut().enumerate() {
                    *value += geom.b_mat[idx][r * 2 * geom.nen + c] * du;
                }
            }
        }
    }

    // Commit converged stage state from final substep.
    let final_sub = sub_cell.into_inner();
    state.sig = final_sub.sig;
    state.q = final_sub.q;
    state.flag = final_sub.flag;
    state.excess_pore = final_sub.pe;
    state.nodal_excess = coupling.as_ref().map(|c| c.nodal(mesh, &u_final));
    state.time += duration;
    state.bar_n = final_sub.bar_n;
    state.bond_q = final_sub.bond_q;
    state.iface_plastic = final_sub.iface_plastic;
    for (tag, spec) in active_liner_specs {
        if let Some(forces) = stage_beams.get(&tag) {
            state.beam_last.insert(tag, (spec, forces.clone()));
        }
    }
    state.prev_active_regions = active_regions.clone();
    dm.scatter_u(&u_final, &mut state.u, &mut state.rz, &mut state.slip);

    // Format output nodal arrays (masking unused & scalar slip nodes to NaN).
    let mut u_out = vec![[f64::NAN; 2]; mesh.nn()];
    let mut react_out = vec![[0.0; 2]; mesh.nn()];
    for i in 0..mesh.nn() {
        if dm.used_nodes[i] && !dm.scalar_nodes[i] {
            u_out[i] = state.u[i];
            let d = dm.u_dof[i];
            if d[0] != usize::MAX {
                react_out[i] = [react_g[d[0]], react_g[d[1]]];
            }
        }
    }

    let eps_p: Vec<Vec<f64>> = state
        .q
        .iter()
        .map(|bq| bq.iter().map(|v| v.first().copied().unwrap_or(0.0)).collect())
        .collect();

    let mut strength_factor = vec![Vec::new(); mesh.blocks.len()];
    for (&bi, material) in &block_materials {
        let per_element = (state.sig[bi].len() / mesh.blocks[bi].ne().max(1)).max(1);
        let points = state.sig[bi].iter().zip(&state.q[bi]).enumerate();
        let factors = points.map(|(i, (sig, q))| material.of(i / per_element).strength_factor(sig, q));
        strength_factor[bi] = factors.collect::<Option<_>>().unwrap_or_default();
    }
    let undrained_c = |r: &i32| region_specs[r].drainage == Drainage::UndrainedC;
    let total_stress_regions = active_regions.iter().copied().filter(undrained_c).collect();

    let interface_plastic = stage_ifaces
        .iter()
        .map(|(tag, points)| {
            let exposed = state.iface_exposed.get(tag);
            let own = |(i, p): (usize, &InterfacePointResult)| {
                let before = exposed.map_or([0.0; 2], |e| e[i]);
                [0, 1].map(|k| p.plastic_disp[k] - before[k])
            };
            (tag.clone(), points.iter().enumerate().map(own).collect())
        })
        .collect();
    let bonds = state.bond_q.iter().filter(|(tag, _)| active_structures.contains(*tag));
    let bonds = bonds.map(|(tag, q)| (tag.clone(), q.clone())).collect();

    let ifaces_out = stage_ifaces
        .into_iter()
        .map(|(k, v)| {
            (
                k,
                v.into_iter()
                    .map(|p| (p.traction, p.rel_disp, p.flag))
                    .collect(),
            )
        })
        .collect();

    Ok(StageResult {
        name: stage.name.clone(),
        u: u_out,
        rz: state.rz.clone(),
        reactions: react_out,
        stress: state.sig.clone(),
        plastic: state.flag.clone(),
        eps_p,
        pore: gp_pore.to_vec(),
        excess_pore: state.excess_pore.clone(),
        strain: state
            .strain
            .iter()
            .zip(&state.strain_origin)
            .map(|(now, origin)| {
                let since = |(a, b): (&Strain4, &Strain4)| std::array::from_fn(|i| a[i] - b[i]);
                now.iter().zip(origin).map(since).collect()
            })
            .collect(),
        strength_factor,
        total_stress_regions: Some(total_stress_regions),
        head: seep_res.map(|s| s.head.clone()),
        beams: stage_beams,
        bars: stage_bars,
        interfaces: ifaces_out,
        bonds,
        interface_plastic,
        active_regions,
        active_structures,
        steps: stats.steps,
        iterations: stats.total_iters,
        time: state.time,
        time_steps: course,
    })
}

/// Start interface elements that regain ground on both faces free of traction, like the fill placed
/// against them. Relative displacements count from the installation of the whole interface, so what
/// happened while the element was exposed is taken out as plastic displacement.
fn restart_backfilled_interfaces(
    mesh: &Mesh,
    dm: &DofMap,
    active_structures: &BTreeSet<String>,
    state: &mut SolverState,
) {
    for (b, live) in mesh.blocks.iter().zip(&dm.live_interfaces) {
        let Some(tag) = b.tag.as_ref().filter(|t| b.is_interface() && active_structures.contains(*t))
        else {
            continue;
        };
        let was_live = state.iface_live.insert(tag.clone(), live.clone());
        let (Some(was_live), Some(u_ref), Some(tractions), Some(plastic)) = (
            was_live,
            state.struct_u_ref.get(tag),
            state.iface_init_tractions.get_mut(tag),
            state.iface_plastic.get_mut(tag),
        ) else {
            continue;
        };
        let exposed = state.iface_exposed.entry(tag.clone());
        let exposed = exposed.or_insert_with(|| vec![[0.0; 2]; plastic.len()]);
        let n_face = b.nen() / 2;
        for (e, el) in b.conn.chunks(b.nen()).enumerate() {
            if !live[e] || was_live[e] {
                continue;
            }
            let (p0, p1) = (mesh.coords[el[0]], mesh.coords[el[1]]);
            let len = (p1[0] - p0[0]).hypot(p1[1] - p0[1]).max(1e-15);
            let t = [(p1[0] - p0[0]) / len, (p1[1] - p0[1]) / len];
            // Integration points sit on the nodes in the order corner, (midside,) corner.
            let order: &[usize] = if n_face == 3 { &[0, 2, 1] } else { &[0, 1] };
            for (g, &a) in order.iter().enumerate() {
                let moved = |n: usize, k: usize| state.u[n][k] - u_ref[n][k];
                let rel = [0, 1].map(|k| moved(el[n_face + a], k) - moved(el[a], k));
                tractions[e * n_face + g] = [0.0, 0.0];
                plastic[e * n_face + g] = [
                    rel[1] * t[0] - rel[0] * t[1],
                    rel[0] * t[0] + rel[1] * t[1],
                ];
                exposed[e * n_face + g] = plastic[e * n_face + g];
            }
        }
    }
}

/// Project initial effective tractions `[sigma_n', tau_s]` onto a newly activated interface block
/// by averaging stresses strictly over **active** continuum elements on both faces. With interfaces
/// on both sides of a wall, the shared face 1 has no ground of its own.
fn project_interface_initial_tractions(
    mesh: &Mesh,
    iface_block: &tensolyth_model::ElementBlock,
    active_regions: &BTreeSet<i32>,
    sig_blocks: &[Vec<Stress4>],
) -> Vec<[f64; 2]> {
    let nn = mesh.nn();
    let mut sum = vec![[0.0; 4]; nn];
    let mut cnt = vec![0usize; nn];

    for (bi, b) in mesh.continuum_blocks() {
        let Some(reg) = b.region else { continue };
        if !active_regions.contains(&reg) {
            continue;
        }
        let sig_b = &sig_blocks[bi];
        let ngp = if b.ne() > 0 { sig_b.len() / b.ne() } else { 0 };
        for e in 0..b.ne() {
            let mut mean = [0.0; 4];
            for g in 0..ngp {
                let s = sig_b[e * ngp + g];
                for k in 0..4 {
                    mean[k] += s[k];
                }
            }
            if ngp > 0 {
                for v in &mut mean {
                    *v /= ngp as f64;
                }
            }
            for &nid in b.elem(e) {
                for k in 0..4 {
                    sum[nid][k] += mean[k];
                }
                cnt[nid] += 1;
            }
        }
    }

    let mean_over = |nodes: [usize; 2]| -> Stress4 {
        let total: usize = nodes.iter().map(|&i| cnt[i]).sum();
        let mut mean = [0.0; 4];
        if total > 0 {
            for (k, m) in mean.iter_mut().enumerate() {
                *m = nodes.iter().map(|&i| sum[i][k]).sum::<f64>() / total as f64;
            }
        }
        mean
    };

    let n_face = if iface_block.etype == ElemType::Iface6 { 3 } else { 2 };
    let mut out = Vec::with_capacity(iface_block.ne() * n_face);
    for e in 0..iface_block.ne() {
        let el = iface_block.elem(e);
        let p0 = mesh.coords[el[0]];
        let p1 = mesh.coords[el[1]];
        let dx = p1[0] - p0[0];
        let dy = p1[1] - p0[1];
        let l = dx.hypot(dy).max(1e-15);
        let tx = dx / l;
        let ty = dy / l;
        let nx = -ty;
        let ny = tx;
        let order: &[usize] = if n_face == 3 { &[0, 2, 1] } else { &[0, 1] };
        for &a in order {
            let s = mean_over([el[a], el[n_face + a]]);
            let tn_x = s[0] * nx + s[3] * ny;
            let tn_y = s[3] * nx + s[1] * ny;
            let sig_n = tn_x * nx + tn_y * ny;
            let tau_s = tn_x * tx + tn_y * ty;
            out.push([sig_n, tau_s]);
        }
    }
    out
}
