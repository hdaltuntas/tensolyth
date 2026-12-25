//! Whole models with the laws beyond Mohr-Coulomb.

use std::collections::BTreeMap;
use tensolyth_cad::{transfer_model, CadLineKind, Drawing, JointNetwork, NetworkKind};
use tensolyth_core::{Analysis, Drainage, ElemType};
use tensolyth_fem::{build_material, run_model, strength_reduction, SolveResult, SrfOptions};
use tensolyth_mesh::rectangle;
use tensolyth_model::{
    ConstitutiveParams, EdgeLoad, Fixity, InitialStress, InterfaceSpec, JointSet, MaterialSpec,
    Mesh, Model, Residual, ResidualStrength, SmallStrain, SolverSettings, Stage, StageLoad,
    StageTime,
};

fn model(mesh: Mesh, soil: MaterialSpec, stages: Vec<Stage>) -> Model {
    Model {
        analysis: Analysis::PlaneStrain,
        region_material: mesh.regions().into_iter().map(|r| (r, soil.name.clone())).collect(),
        mesh,
        materials: BTreeMap::from([(soil.name.clone(), soil)]),
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages,
        initial: InitialStress::k0_field(None, None),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    }
}

fn loaded(name: &str, qn: f64) -> Stage {
    let mut stage = Stage::new(name);
    stage.loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        qn,
        qt: 0.0,
        ..EdgeLoad::default()
    }));
    stage
}

/// Mesh of a drawing, and the regions that are left without the one at `dug`.
fn dig(d: &Drawing, dug: [f64; 2]) -> (Mesh, Stage) {
    let mesh = d.to_mesh(ElemType::T6).unwrap();
    let faces = d.region_faces(Some(&mesh)).unwrap();
    let dug = faces.into_iter().find(|f| f.face.contains(dug)).unwrap().region;
    let mut stage = Stage::new("dig");
    stage.active_regions = Some(mesh.regions().into_iter().filter(|r| *r != dug).collect());
    (mesh, stage)
}

fn settlement(model: &Model, result: &SolveResult, stage: usize) -> f64 {
    let top = &model.mesh.node_sets["top"];
    top.iter().map(|&n| -result.stages[stage].u[n][1]).sum::<f64>() / top.len() as f64
}

fn clay(mu_star: Option<f64>) -> MaterialSpec {
    let mut clay = MaterialSpec::soft_soil("clay", 0.1, 0.02, 2.0, 25.0, 16.0);
    if let ConstitutiveParams::SoftSoil { mu_star: mu, .. } = &mut clay.params {
        *mu = mu_star;
    }
    clay
}

/// Settlement of a column of `clay` by its line of first loading, for a load on top.
fn along_the_line(height: f64, load: f64) -> f64 {
    let k0 = 1.0 - 25.0_f64.to_radians().sin();
    let a = 2.0 / 25.0_f64.to_radians().tan();
    let mean = |sv: f64| sv * (1.0 + 2.0 * k0) / 3.0 + a;
    let part = |i: usize| {
        let sv = 16.0 * height * (i as f64 + 0.5) / 1000.0;
        0.1 * (mean(sv + load) / mean(sv)).ln() * height / 1000.0
    };
    (0..1000).map(part).sum()
}

#[test]
fn soft_ground_settles_along_its_line() {
    let expected = along_the_line(8.0, 60.0);
    for shape in [ElemType::T6, ElemType::Q8] {
        let mesh = rectangle(1.0, 8.0, 1, 32, shape).unwrap();
        let model = model(mesh, clay(None), vec![loaded("load", 60.0)]);
        let s = settlement(&model, &run_model(&model).unwrap(), 0);
        assert!((s / expected - 1.0).abs() < 0.04, "{shape:?}: {s} {expected}");
    }
}

#[test]
fn soft_ground_goes_on_settling() {
    let mu = 0.004;
    let day = 86_400.0;
    let mesh = rectangle(1.0, 8.0, 1, 16, ElemType::T6).unwrap();
    let timed = |name: &str, days: f64| {
        let mut stage = loaded(name, 60.0);
        stage.time = Some(StageTime { steps: 20, ..StageTime::new(days * day) });
        stage
    };
    let stages = vec![timed("load", 1.0), timed("to 100 d", 99.0), timed("to 1000 d", 900.0)];
    for drainage in [Drainage::Drained, Drainage::UndrainedA] {
        let soil = clay(Some(mu))
            .with_drainage(drainage, None)
            .with_hydraulics([1e-6, 1e-6], [1.0, 2.0, 1e-4]);
        let model = model(mesh.clone(), soil, stages.clone());
        let res = run_model(&model).unwrap();
        let s = [0, 1, 2].map(|i| settlement(&model, &res, i));
        let line = along_the_line(8.0, 60.0);
        // Water slows the first day.
        let first = drainage == Drainage::UndrainedA || (s[0] / line - 1.0).abs() < 0.15;
        assert!(first, "{s:?} {line}");
        let creep = mu * 10.0_f64.ln() * 8.0;
        assert!(((s[2] - s[1]) / creep - 1.0).abs() < 0.1, "{s:?} {creep}");
        assert_eq!(res.stages[2].time_steps.len(), 20);
    }
}

fn sand(small: bool) -> MaterialSpec {
    let mut sand = MaterialSpec::hardening_soil("sand", 30_000.0, 1.0, 34.0, 18.0);
    if let ConstitutiveParams::HardeningSoil { psi, small_strain, .. } = &mut sand.params {
        *psi = 4.0;
        *small_strain = small.then_some(SmallStrain { g0: 120_000.0, gamma_07: 1.5e-4 });
    }
    sand
}

/// A pit with steep faces on both sides of the axis of symmetry, 3 m deep.
fn pit(soil: MaterialSpec) -> Model {
    let mut d = Drawing::new(1.0);
    d.add_rectangle("ground", 1, 0.0, 0.0, 24.0, 12.0);
    d.add_line("cut", vec![[0.0, 9.0], [5.0, 9.0], [9.0, 12.0]], CadLineKind::Split);
    let (mesh, stage) = dig(&d, [1.0, 11.0]);
    model(mesh, soil, vec![stage])
}

/// Largest rise of the bottom of the pit and largest settlement behind it.
fn movement(model: &Model, res: &SolveResult) -> (f64, f64) {
    let u = &res.stages.last().unwrap().u;
    let at = |act: &dyn Fn([f64; 2]) -> bool| {
        let nodes = (0..u.len()).filter(|&n| act(model.mesh.coords[n]) && u[n][1].is_finite());
        nodes.map(|n| u[n][1]).collect::<Vec<_>>()
    };
    let rise = at(&|p| p[0] < 4.0 && (p[1] - 9.0).abs() < 1e-6);
    let behind = at(&|p| p[0] > 9.5 && (p[1] - 12.0).abs() < 1e-6);
    (rise.into_iter().fold(0.0, f64::max), behind.into_iter().fold(0.0, f64::min))
}

#[test]
fn unloading_is_stiff_in_hardening_soil() {
    let mut last = f64::MAX;
    let plain = MaterialSpec::mohr_coulomb("sand", 30_000.0, 0.2, 1.0, 34.0, 4.0, 18.0)
        .with_rankine_apex(true);
    for soil in [plain, sand(false), sand(true)] {
        let model = pit(soil);
        let res = run_model(&model).unwrap();
        let (rise, behind) = movement(&model, &res);
        assert!(behind < 0.0);
        assert!(rise > 0.0 && rise < 0.8 * last, "{rise} {last}");
        last = rise;
    }
}

#[test]
fn slope_is_as_safe_in_any_law_with_its_strength() {
    let factor = |soil: MaterialSpec| {
        let mut model = tensolyth_examples::plaxis_bishop_slope().unwrap();
        model.materials.insert("soil".into(), soil);
        let options = SrfOptions { f_first: 1.5, growth: 1.16, tol: 0.3, ..SrfOptions::default() };
        strength_reduction(&model, &options, None).unwrap().factor
    };
    let plain =
        MaterialSpec::mohr_coulomb("soil", 1e5, 0.3, 15.0, 20.0, 0.0, 20.0).with_rankine_apex(true);
    // All hold at 1.5 and fail at 1.74.
    let mut jointed = plain.clone();
    // Joints that dip out of the slope take some of its strength.
    jointed.joint_sets = vec![JointSet { angle: 25.0, c: 5.0, phi: 15.0, psi: 0.0, sig_t: 0.0 }];
    let soils = [
        plain,
        MaterialSpec::hardening_soil("soil", 30_000.0, 15.0, 20.0, 20.0),
        MaterialSpec::soft_soil("soil", 0.05, 0.01, 15.0, 20.0, 20.0),
        jointed,
    ];
    let [expected, hard, soft, jointed] = std::thread::scope(|scope| {
        let runs = soils.map(|soil| scope.spawn(|| factor(soil)));
        runs.map(|run| run.join().unwrap())
    });
    assert!((hard - expected).abs() < 1e-9, "{hard} {expected}");
    assert!((soft - expected).abs() < 1e-9, "{soft} {expected}");
    assert!(jointed < expected - 0.1, "{jointed} {expected}");
}

/// Rock face with a block resting on a rough joint that dips 30 degrees out of the face.
fn block(jrc: f64) -> Model {
    let mut d = Drawing::new(1.0);
    let rise = 10.0 * 30.0_f64.to_radians().tan();
    let outline = vec![
        [0.0, 0.0],
        [16.0, 0.0],
        [16.0, 5.0 + rise],
        [13.0, 7.0 + rise],
        [3.0, 7.0],
        [3.0, 5.0],
        [0.0, 5.0],
    ];
    d.add_polygon("rock", 1, outline, false);
    let joint = vec![[3.0, 5.0], [13.0, 5.0 + rise], [13.0, 7.0 + rise]];
    d.add_line("joint", joint, CadLineKind::Joint);
    let base = tensolyth_examples::surcharge_elastic().unwrap();
    let mut model = transfer_model(&base, d.to_mesh(ElemType::T6).unwrap());
    let name = model.materials.keys().next().unwrap().clone();
    model.materials.insert(name.clone(), MaterialSpec::elastic(&name, 5e6, 0.2, 25.0));
    model.initial = InitialStress::gravity();
    for stage in &mut model.stages {
        stage.loads.clear();
    }
    let rough = InterfaceSpec::barton_bandis("joint", 1e6, 5e5, jrc, 1e4, 24.0);
    model.interfaces.insert("joint".into(), rough);
    model
}

#[test]
fn rough_joints_hold_a_block_by_their_roughness() {
    assert!(run_model(&block(1.0)).is_err(), "nearly smooth joints let it slide");
    let model = block(5.0);
    run_model(&model).unwrap();
    // The block is 2 m thick upright, so this is the pressure across the joint.
    let n = 50.0 * 30.0_f64.to_radians().cos().powi(2);
    let strength = model.interfaces["joint"].barton_strength(n).0 / n;
    let expected = strength / 30.0_f64.to_radians().tan();
    let options = SrfOptions { tol: 0.02, growth: 1.2, ..SrfOptions::default() };
    let f = strength_reduction(&model, &options, None).unwrap().factor;
    assert!((f - expected).abs() < 0.06, "{f} {expected}");
}

/// Closure of a 5 m wide tunnel in rock under 10 MPa from all sides.
fn closure(rock: MaterialSpec) -> [f64; 2] {
    let mut d = Drawing::new(2.0);
    d.add_rectangle("rock", 1, -20.0, -20.0, 40.0, 40.0);
    d.add_polygon("tunnel", 2, tensolyth_mesh::circle(0.0, 0.0, 2.5, 32), false);
    d.add_refinement_zone("around", [0.0, 0.0], 5.0, 0.6);
    let (mesh, stage) = dig(&d, [0.0, 0.0]);
    let mut model = model(mesh, rock, vec![stage]);
    model.initial = InitialStress::constant_field([-1e4, -1e4, -1e4, 0.0], false);
    model.fixities.push(Fixity::new("top", false, true));
    let res = run_model(&model).unwrap();
    let moved = |x: f64, y: f64| {
        let far = |n: &usize| {
            let p = model.mesh.coords[*n];
            (p[0] - x).hypot(p[1] - y)
        };
        let n = (0..model.mesh.nn()).min_by(|a, b| far(a).total_cmp(&far(b))).unwrap();
        let u = res.stages[0].u[n];
        u[0].hypot(u[1])
    };
    [moved(2.5, 0.0), moved(0.0, 2.5)]
}

#[test]
fn tunnels_close_more_in_weaker_rock() {
    let rock = MaterialSpec::mohr_coulomb("rock", 5e6, 0.25, 3000.0, 35.0, 0.0, 0.0)
        .with_rankine_apex(true);
    let whole = closure(rock.clone());
    assert!((whole[0] / whole[1] - 1.0).abs() < 0.03, "{whole:?}");
    let weak = ResidualStrength::MohrCoulomb { c: 1000.0, phi: 30.0, psi: 0.0, sig_t: 0.0 };
    let with = |strain: f64| {
        let mut soft = rock.clone();
        soft.residual = Some(Residual { strength: weak, strain });
        closure(soft)
    };
    let (gradual, sudden) = (with(0.01), with(0.0));
    // Integrated over the broken zone, up to 1.43 radii, in the way of Brown et al. (1983).
    let expected = 12.57e-3;
    assert!(sudden.iter().all(|u| (u / expected - 1.0).abs() < 0.1), "{sudden:?}");
    assert!(whole[0] < gradual[0] && gradual[0] < sudden[0]);
    let mut layered = rock.clone();
    layered.joint_sets = vec![JointSet { angle: 0.0, c: 500.0, phi: 30.0, psi: 0.0, sig_t: 0.0 }];
    let layered = closure(layered);
    assert!(layered.iter().all(|u| *u > 1.1 * whole[0]), "{layered:?} {whole:?}");
    let stiff = ConstitutiveParams::TransverselyIsotropic {
        e: 5e6,
        e_n: 1e6,
        nu: 0.25,
        nu_n: 0.1,
        g_n: 0.8e6,
        angle: 0.0,
    };
    let shale = closure(rock.with_params(stiff));
    assert!(shale[1] > 1.5 * shale[0], "{shale:?}");
}

/// Tunnel through a network of joints with the friction `phi`.
fn jointed_tunnel(kind: NetworkKind, phi: f64) -> Model {
    let mut d = Drawing::new(1.5);
    d.add_rectangle("rock", 1, -12.0, -12.0, 24.0, 24.0);
    d.add_polygon("tunnel", 2, tensolyth_mesh::circle(0.0, 0.0, 2.5, 24), false);
    let mut network = JointNetwork::new("cracks", kind);
    network.variation = 0.4;
    network.area = vec![[-8.0, -8.0], [8.0, -8.0], [8.0, 8.0], [-8.0, 8.0]];
    d.add_network(network).unwrap();
    let (mesh, stage) = dig(&d, [0.0, 0.0]);
    let rock = MaterialSpec::elastic("rock", 1e7, 0.25, 0.0);
    let mut model = model(mesh, rock, vec![Stage::new("before"), stage]);
    model.initial = InitialStress::constant_field([-2e3, -3e3, -2e3, 0.0], false);
    model.fixities.push(Fixity::new("top", false, true));
    tensolyth_cad::populate_missing_structure_specs(&mut model);
    let joint = InterfaceSpec::barton_bandis("cracks", 2e7, 1e7, 8.0, 5e4, phi);
    model.interfaces.insert("cracks".into(), joint);
    model
}

#[test]
fn tunnels_stand_in_joint_networks() {
    let kinds = [
        NetworkKind::Parallel { angle: 40.0, spacing: 2.0, length: 0.0, persistence: 1.0 },
        NetworkKind::CrossJointed { angle: 20.0, spacing: 2.0, cross_spacing: 3.0 },
        NetworkKind::Baecher {
            angle: 45.0,
            angle_deviation: 20.0,
            length: 5.0,
            length_deviation: 1.0,
            intensity: 0.4,
        },
        NetworkKind::Voronoi { size: 2.5 },
    ];
    // Closure of the same tunnel in rock without joints: (1 + nu) / E times the stress and radius.
    let intact = 1.25 / 1e7 * 3e3 * 2.5;
    for kind in kinds {
        let most = |phi: f64| {
            let model = jointed_tunnel(kind.clone(), phi);
            let result = run_model(&model).unwrap();
            let moved = |s: usize| {
                let all = result.stages[s].u.iter().flatten().filter(|v| v.is_finite());
                all.fold(0.0_f64, |m, v| m.max(v.abs()))
            };
            assert!(moved(0) < 1e-9, "{kind:?}: joints carry the stresses of the ground");
            let all = result.stages[1].u.iter().flatten().filter(|v| v.is_finite());
            (moved(1), all.map(|v| v * v).sum::<f64>().sqrt())
        };
        let (rough, smooth) = (most(30.0), most(20.0));
        println!(
            "{kind:?}: {:.3} and {:.3} mm, intact about {:.3}",
            1e3 * rough.0,
            1e3 * smooth.0,
            1e3 * intact
        );
        // The largest movement can be where no joint slips, so compare that of all the ground.
        assert!(rough.0 > intact && smooth.1 > rough.1, "{kind:?}");
    }
}

#[test]
fn laws_survive_files() {
    let mut jointed = MaterialSpec::mohr_coulomb("rock", 5e6, 0.25, 3000.0, 35.0, 0.0, 0.0);
    jointed.joint_sets = vec![JointSet { angle: 20.0, c: 1.0, phi: 20.0, psi: 1.0, sig_t: 0.5 }];
    let strength = ResidualStrength::MohrCoulomb { c: 100.0, phi: 30.0, psi: 0.0, sig_t: 0.0 };
    jointed.residual = Some(Residual { strength, strain: 0.01 });
    let mut broken = MaterialSpec::hoek_brown("hb", 5e6, 0.25, 5e4, 60.0, 10.0, 0.0, 0.0, 0.0);
    broken.residual =
        Some(Residual { strength: ResidualStrength::HoekBrown { gsi: 30.0 }, strain: 0.0 });
    for spec in [clay(Some(0.004)), sand(true), jointed, broken] {
        let text = serde_json::to_string(&spec).unwrap();
        let back: MaterialSpec = serde_json::from_str(&text).unwrap();
        assert_eq!(back, spec);
        build_material(&back, 1e-6).unwrap();
        // Twice as weak, but the stiffness of the ground stays.
        let weak = spec.with_strength_factor(2.0);
        build_material(&weak, 1e-6).unwrap();
    }
    let joint = InterfaceSpec::barton_bandis("joint", 1e6, 5e5, 8.0, 1e4, 28.0);
    let text = serde_json::to_string(&joint).unwrap();
    assert_eq!(serde_json::from_str::<InterfaceSpec>(&text).unwrap(), joint);
    // Files from before know none of this.
    let mut old = serde_json::to_value(MaterialSpec::elastic("old", 1e4, 0.3, 20.0)).unwrap();
    for key in ["residual", "joint_sets"] {
        old.as_object_mut().unwrap().remove(key);
    }
    let old: MaterialSpec = serde_json::from_value(old).unwrap();
    assert!(old.residual.is_none() && old.joint_sets.is_empty() && old.reduction == 1.0);
}
