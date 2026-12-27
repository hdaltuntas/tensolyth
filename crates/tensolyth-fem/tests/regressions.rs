//! Cases that once went wrong without a warning.

use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{Analysis, Drainage, ElemType, PlasticFlag};
use tensolyth_fem::materials::{ConstitutiveModel, DruckerPrager};
use tensolyth_fem::{run_model, strength_reduction, SolveResult, SrfOptions};
use tensolyth_mesh::{add_bar, add_beams, insert_interface, rectangle, InterfaceSide};
use tensolyth_model::{
    BoltSpec, EdgeLoad, Fixity, InitialStress, InitialStressMode, InterfaceSpec, LinerSpec,
    LinerStrength, MaterialSpec, Mesh, Model, SolverSettings, Stage, StageLoad, Suction,
    WaterCondition,
};
use tensolyth_post::compute_contact_resultants;

fn model(mesh: Mesh, soil: MaterialSpec, stages: Vec<Stage>) -> Model {
    let name = soil.name.clone();
    Model {
        analysis: Analysis::PlaneStrain,
        region_material: mesh.regions().into_iter().map(|r| (r, name.clone())).collect(),
        mesh,
        materials: BTreeMap::from([(name, soil)]),
        fixities: vec![
            Fixity::new("bottom", true, true),
            Fixity::new("left", true, false),
            Fixity::new("right", true, false),
        ],
        displacements: Vec::new(),
        stages,
        initial: InitialStress::none(),
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    }
}

fn largest(r: &SolveResult, stage: usize) -> f64 {
    let u = r.stages[stage].u.iter().flatten().filter(|v| v.is_finite());
    u.fold(0.0, |m, v| m.max(v.abs()))
}

fn pushed(name: &str, set: &str, qn: f64) -> Stage {
    let mut stage = Stage::new(name);
    let load = EdgeLoad { edge_set: set.into(), qn, qt: 0.0, ..EdgeLoad::default() };
    stage.loads.push(StageLoad::Edge(load));
    stage
}

/// Ground at rest stays at rest, whatever its drainage, its initial stress, and the water.
#[test]
fn k0_stresses_of_wet_ground_are_in_balance() {
    for drainage in [Drainage::UndrainedA, Drainage::UndrainedC] {
        for mode in [InitialStressMode::K0Field, InitialStressMode::Gravity] {
            for level in [None, Some(10.0), Some(12.0)] {
                let water = level.map_or(WaterCondition::None, |y| {
                    WaterCondition::piezo(vec![[0.0, y]]).unwrap()
                });
                let clay = MaterialSpec::mohr_coulomb("clay", 1e4, 0.3, 200.0, 0.0, 0.0, 18.0)
                    .with_gamma_sat(20.0)
                    .with_drainage(drainage, None);
                let mesh = rectangle(4.0, 10.0, 4, 10, ElemType::Q8).unwrap();
                let rest = Stage { water: water.clone(), ..Stage::new("rest") };
                let mut m = model(mesh, clay, vec![rest]);
                m.initial = InitialStress { mode, water, ..InitialStress::gravity() };
                let moved = largest(&run_model(&m).unwrap(), 0);
                assert!(moved < 1e-7, "{drainage:?} {mode:?} {level:?}: {moved:.2e} m");
            }
        }
    }
}

/// The same with an interface that is installed in such ground.
#[test]
fn interfaces_start_in_balance_in_total_stress_ground() {
    let clay = MaterialSpec::mohr_coulomb("clay", 1e4, 0.3, 200.0, 0.0, 0.0, 20.0)
        .with_gamma_sat(20.0)
        .with_drainage(Drainage::UndrainedC, None);
    let mesh = rectangle(4.0, 10.0, 4, 40, ElemType::Q4).unwrap();
    let mut mesh = mesh;
    let row = |k: usize| k * 5;
    let edges = (0..4).map(|i| vec![row(20) + i, row(20) + i + 1]).collect();
    mesh.edge_sets.insert("seam".into(), edges);
    assert!((mesh.coords[row(20)][1] - 5.0).abs() < 1e-9);
    let mesh = insert_interface(&mesh, "seam", "seam", InterfaceSide::Left).unwrap();
    let water = WaterCondition::piezo(vec![[0.0, 10.0]]).unwrap();
    let mut rest = Stage { water: water.clone(), ..Stage::new("rest") };
    rest.active_structures.insert("seam".into());
    let mut m = model(mesh, clay, vec![rest]);
    m.initial = InitialStress { mode: InitialStressMode::K0Field, water, ..m.initial };
    let soil = MaterialSpec::mohr_coulomb("s", 1e5, 0.3, 50.0, 30.0, 0.0, 20.0);
    let seam = InterfaceSpec::from_soil("seam", &soil, 1.0, 0.1, None).unwrap();
    m.interfaces.insert("seam".into(), seam);
    let moved = largest(&run_model(&m).unwrap(), 0);
    // The column would shrink by centimetres under 50 kPa of water that nothing carries.
    assert!(moved < 2e-4, "{moved:.2e} m");
}

fn liner(name: &str, thickness: f64) -> LinerSpec {
    LinerSpec {
        name: name.into(),
        e: 3e7,
        nu: 0.2,
        a: thickness,
        i: thickness.powi(3) / 12.0,
        a_s: 5.0 / 6.0 * thickness,
        unit_weight: 0.0,
        shotcrete_ea: 0.0,
        shotcrete_ei: 0.0,
        initial_capacity_percent: 100.0,
        section: None,
        permeable: false,
        yields_at: None,
        offset: 0.0,
        layer_of: None,
    }
}

/// Lining of a shaft of radius 3 m with next to no ground behind it, pressed inwards from there.
fn shaft(lining: LinerSpec, stages: Vec<Stage>) -> Model {
    let mut mesh = rectangle(1.0, 6.0, 1, 96, ElemType::Q4).unwrap();
    mesh.coords.iter_mut().for_each(|c| c[0] += 3.0);
    let mesh = add_beams(&mesh, "left", "lining").unwrap();
    let mut m = model(mesh, MaterialSpec::elastic("air", 1e-3, 0.0, 0.0), stages);
    m.analysis = Analysis::Axisymmetric;
    m.fixities = vec![Fixity::new("bottom", false, true)];
    m.liners.insert("lining".into(), lining);
    for s in &mut m.stages {
        s.active_structures.insert("lining".into());
    }
    m
}

#[test]
fn shaft_lining_carries_pressure_around_the_ring() {
    let (r, t, p) = (3.0, 0.3, 100.0);
    let m = shaft(liner("lining", t), vec![pushed("press", "left", -p)]);
    let res = run_model(&m).unwrap();
    // A free tube only shrinks: N = p r around it, and nothing along it.
    let u = -p * r * r / (3e7 * t);
    for &n in &m.mesh.node_sets["left"] {
        let got = res.stages[0].u[n][0];
        assert!((got - u).abs() < 2e-3 * u.abs(), "{got:.4e} {u:.4e}");
    }
    for (ends, ring) in res.stages[0].beams["lining"].iter().zip(&res.stages[0].beam_hoop["lining"])
    {
        for (f, h) in ends.iter().zip(ring) {
            assert!((h[0].abs() - p * r).abs() < 2e-3 * p * r, "{h:?}");
            assert!(f.iter().all(|v| v.abs() < 1.0), "{f:?}");
        }
    }
}

#[test]
fn curing_and_resets_do_not_change_the_forces_of_a_ring() {
    let mut green = liner("lining", 0.3);
    green.set_curing(true);
    green.initial_capacity_percent = 40.0;
    let load = pushed("press", "left", -100.0);
    let cured = Stage { name: "cured".into(), reset_displacements: true, ..load.clone() };
    let mut m = shaft(green, vec![load, cured]);
    // Hold the base, so that the tube bends there as well.
    m.fixities = vec![Fixity::new("bottom", true, true)];
    let res = run_model(&m).unwrap();
    let forces = |i: usize| {
        let s = &res.stages[i];
        let along = s.beams["lining"].as_flattened().as_flattened();
        [along, s.beam_hoop["lining"].as_flattened().as_flattened()].concat()
    };
    let (before, after) = (forces(0), forces(1));
    let most = before.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    assert!(before.iter().zip(&after).all(|(a, b)| (a - b).abs() < 1e-6 * most));
    assert!(largest(&res, 1) < 1e-9, "{}", largest(&res, 1));
}

/// Round plate of radius 4 m under a uniform load, held up along its edge.
#[test]
fn round_plate_bends_in_both_directions() {
    let (a, t, nu, q) = (4.0_f64, 0.1_f64, 0.2, 10.0);
    let stiffness = 3e7 * t.powi(3) / (12.0 * (1.0 - nu * nu));
    for (clamped, factor) in [(true, 1.0), (false, (5.0 + nu) / (1.0 + nu))] {
        let mesh = rectangle(a, 1.0, 40, 1, ElemType::Q4).unwrap();
        let mut mesh = add_beams(&mesh, "top", "plate").unwrap();
        for (set, x) in [("middle", 0.0), ("rim", a)] {
            let node = mesh.coords.iter().position(|c| c[0] == x && c[1] == 1.0).unwrap();
            mesh.node_sets.insert(set.into(), vec![node]);
        }
        let middle = mesh.node_sets["middle"][0];
        let mut stage = pushed("load", "top", q);
        stage.active_structures.insert("plate".into());
        let mut m = model(mesh, MaterialSpec::elastic("air", 1e-3, 0.0, 0.0), vec![stage]);
        m.analysis = Analysis::Axisymmetric;
        m.fixities = vec![
            Fixity::new("middle", true, false).with_rz(true),
            Fixity::new("rim", false, true).with_rz(clamped),
        ];
        m.liners.insert("plate".into(), LinerSpec { a_s: 0.0, ..liner("plate", t) });
        let res = run_model(&m).unwrap();
        let sag = -res.stages[0].u[middle][1];
        let exact = factor * q * a.powi(4) / (64.0 * stiffness);
        assert!((sag / exact - 1.0).abs() < 0.01, "clamped {clamped}: {sag:.4e} {exact:.4e}");
        // In the middle, the moments in both directions are the same.
        let (along, around) =
            (res.stages[0].beams["plate"][0][0][2], res.stages[0].beam_hoop["plate"][0][0][1]);
        let moment = q * a * a / 16.0 * if clamped { 1.0 + nu } else { 3.0 + nu };
        for m in [along, around] {
            assert!((m.abs() / moment - 1.0).abs() < 0.02, "clamped {clamped}: {m} {moment}");
        }
    }
}

#[test]
fn liners_that_yield_need_plane_strain() {
    let given = LinerStrength::Given { compression: 1e3, tension: 1e2, moment: 50.0 };
    let lining = LinerSpec { yields_at: Some(given), ..liner("lining", 0.3) };
    assert!(shaft(lining, vec![Stage::new("one")]).validate().is_err());
}

#[test]
fn hardening_moves_the_tip_of_the_cone() {
    let cone = DruckerPrager::new(1e4, 0.3, 0.2, 0.2, 20.0, 800.0).unwrap();
    let deps = [0.03, 0.012, 0.01, 0.015];
    let tip = |deps: &[f64; 4]| cone.integrate(&[0.0; 4], deps, &[0.01]).unwrap();
    let out = tip(&deps);
    assert_eq!(out.flag, PlasticFlag::Apex);
    // The stress lies on the yield surface of the strength at the end of the step.
    let strength = 20.0 + 800.0 * out.q[0];
    assert!(strength > 30.0);
    let i1: f64 = out.sig[..3].iter().sum();
    assert!((0.2 * i1 - strength).abs() < 1e-9 * strength, "{i1} {strength}");
    let h = 1e-8;
    for c in 0..4 {
        let [up, down] = [h, -h].map(|by| {
            let mut d = deps;
            d[c] += by;
            tip(&d).sig
        });
        for r in 0..4 {
            let slope = (up[r] - down[r]) / (2.0 * h);
            assert!((slope - out.dep[r][c]).abs() < 1e-2, "{r}{c}: {slope} {}", out.dep[r][c]);
        }
    }
}

#[test]
fn reduced_strength_includes_hardening() {
    let cone = MaterialSpec::drucker_prager(
        "cone",
        2e4,
        0.3,
        10.0,
        0.0,
        0.0,
        tensolyth_model::DpMatch::PlaneStrain,
        18.0,
    );
    let mut cone = cone;
    if let tensolyth_model::ConstitutiveParams::DruckerPrager { h, .. } = &mut cone.params {
        *h = 400.0;
    }
    let steel = MaterialSpec::von_mises("steel", 2e4, 0.3, 60.0, 500.0, 18.0);
    for spec in [cone, steel] {
        // Shear far beyond yield, where most of the strength comes from hardening.
        let shear = |spec: &MaterialSpec| {
            let law = tensolyth_fem::materials::build_material(spec, 0.0).unwrap();
            let strength =
                |ep: f64| law.integrate(&[0.0; 4], &[0.0, 0.0, 0.0, 0.5], &[ep]).unwrap();
            let q = strength(0.1).q[0];
            (strength(0.1).sig[3], q)
        };
        let (full, q) = shear(&spec);
        let (reduced, q_reduced) = shear(&spec.with_strength_factor(2.0));
        assert!(q_reduced > q);
        let of = |tau: f64, q: f64, by: f64| tau / (by * (tau_at(&spec, q)));
        assert!((of(full, q, 1.0) - 1.0).abs() < 1e-9);
        assert!((of(reduced, q_reduced, 0.5) - 1.0).abs() < 1e-9);
    }
}

/// Shear strength after the equivalent plastic strain `q` for the materials without friction above.
fn tau_at(spec: &MaterialSpec, q: f64) -> f64 {
    match spec.params {
        tensolyth_model::ConstitutiveParams::DruckerPrager { c, h, .. } => c + h * q,
        tensolyth_model::ConstitutiveParams::VonMises { sy, h, .. } => {
            (sy + h * q) / 3.0_f64.sqrt()
        }
        _ => f64::NAN,
    }
}

#[test]
fn young_shotcrete_keeps_more_tension_than_compression() {
    let given = LinerStrength::Given { compression: 1e3, tension: 1e2, moment: 50.0 };
    let lining = LinerSpec { yields_at: Some(given), ..liner("lining", 0.3) };
    let sides = lining.yield_sides(0.5);
    // Largest axial force along each direction without moment.
    let most = |sign: f64| {
        let limits = sides.iter().filter(|s| s[0] * sign > 1e-12).map(|s| s[2] / (s[0] * sign));
        limits.fold(f64::INFINITY, f64::min)
    };
    assert!((most(1.0) - 50.0).abs() < 1e-9 && (most(-1.0) - 250.0).abs() < 1e-9);
}

#[test]
fn softening_stops_when_the_strength_is_gone() {
    let steel = DruckerPrager::von_mises(1e4, 0.3, 100.0, -2000.0).unwrap();
    let mut state = (vec![0.0; 4], vec![0.049]);
    // Shear strains that carry the trial stress to where the return used to turn it around.
    let g = 1e4 / 2.6;
    let e = 80.0 / (2.0 * g);
    for part in [1.0, 0.3, 0.3] {
        let deps = [part * e, -part * e, 0.0, 0.0];
        let sig: [f64; 4] = state.0.clone().try_into().unwrap();
        let out = steel.integrate(&sig, &deps, &state.1).unwrap();
        assert!(out.sig[0] >= 0.0 && out.sig[1] <= 0.0, "{:?}", out.sig);
        assert!(out.sig[0].abs() < 1e-9, "no strength is left: {:?}", out.sig);
        // The tangent matches: only the volume resists.
        let h = 1e-8;
        for c in 0..4 {
            let moved = |by: f64| {
                let mut d = deps;
                d[c] += by;
                steel.integrate(&sig, &d, &state.1).unwrap().sig
            };
            let (up, down) = (moved(h), moved(-h));
            for r in 0..4 {
                let slope = (up[r] - down[r]) / (2.0 * h);
                assert!((slope - out.dep[r][c]).abs() < 1.0, "{r}{c}: {slope} {}", out.dep[r][c]);
            }
        }
        state = (out.sig.to_vec(), out.q);
    }
    // Pointed cones have no less than nothing at their tip either.
    let cone = DruckerPrager::new(1e4, 0.3, 0.2, 0.2, 20.0, -500.0).unwrap();
    let out = cone.integrate(&[0.0; 4], &[0.05, 0.01, 0.01, 0.02], &[0.03]).unwrap();
    assert!((out.sig[0] + out.sig[1] + out.sig[2]).abs() <= 20.0 / 0.2);
    assert!(out.sig[0] >= -1e-9, "{:?}", out.sig);
}

/// Slope with a stiff block of zero Poisson's ratio in it.
#[test]
fn strength_reduction_takes_ground_without_sideways_strain() {
    let mut m = tensolyth_examples::plaxis_bishop_slope().unwrap();
    m.materials.insert("block".into(), MaterialSpec::elastic("block", 1e6, 0.0, 24.0));
    let reduced = m.materials["block"].with_strength_factor(1.3);
    reduced.validate().unwrap();
    let options = SrfOptions { f_first: 1.0, growth: 3.0, tol: 0.5, ..Default::default() };
    let res = strength_reduction(&m, &options, None).unwrap();
    assert!(res.factor > 0.9);
}

/// The part of the strength that comes from suction goes down with the factor like the rest.
#[test]
fn suction_counts_less_in_a_strength_reduction() {
    let mut sand = MaterialSpec::mohr_coulomb("sand", 1e4, 0.3, 2.0, 35.0, 0.0, 18.0);
    sand.suction = Suction::Angle { phi_b: 20.0, limit: 100.0 };
    let tan = |deg: f64| deg.to_radians().tan();
    for f in [0.7, 1.5, 3.0] {
        let less = sand.with_strength_factor(f);
        less.validate().unwrap();
        let Suction::Angle { phi_b, .. } = less.suction else { panic!() };
        assert!((tan(phi_b) * f / tan(20.0) - 1.0).abs() < 1e-12);
        let share = tan(phi_b) / tan(less.friction_angle().unwrap());
        assert!((share - tan(20.0) / tan(35.0)).abs() < 1e-12);
    }
}

#[test]
fn supports_that_come_back_are_new() {
    let mesh = rectangle(4.0, 4.0, 4, 4, ElemType::Q4).unwrap();
    let node = |x: f64| mesh.coords.iter().position(|c| *c == [x, 4.0]).unwrap();
    let mesh = add_bar(&mesh, node(0.0), node(4.0), "prop").unwrap();
    let mesh = add_beams(&mesh, "right", "wall").unwrap();
    let with = |mut s: Stage, supports: bool| {
        if supports {
            s.active_structures = BTreeSet::from(["prop".into(), "wall".into()]);
        }
        s
    };
    let push = |name: &str, qn: f64| pushed(name, "right", qn);
    let stages = vec![
        with(push("install", 0.0), true),
        with(push("press", 80.0), true),
        with(push("take out", 80.0), false),
        with(push("again", 80.0), true),
        with(push("press more", 120.0), true),
    ];
    let mut m = model(mesh, MaterialSpec::elastic("soil", 1e4, 0.3, 0.0), stages);
    m.fixities = vec![Fixity::new("bottom", true, true)];
    let prop = BoltSpec {
        name: "prop".into(),
        ea: 1e5,
        t_yield: 1e4,
        pretension: 0.0,
        spacing_out_of_plane: 1.0,
        bond: None,
        tension_only: false,
    };
    m.bolts.insert("prop".into(), prop);
    let mut wall = liner("wall", 0.3);
    wall.set_curing(true);
    wall.initial_capacity_percent = 50.0;
    m.liners.insert("wall".into(), wall);
    let res = run_model(&m).unwrap();
    let forces = |i: usize| {
        let s = &res.stages[i];
        let wall = s.beams["wall"].as_flattened().as_flattened().iter();
        wall.fold(s.bars["prop"][0].abs(), |m, v| m.max(v.abs()))
    };
    assert!(forces(1) > 10.0, "{}", forces(1));
    assert!(forces(3) < 1e-6 * forces(1), "nothing changes when they return: {}", forces(3));
    assert!(forces(4) > 1.0);
    let cured: Vec<f64> = (0..5).map(|i| m.shotcrete_percent("wall", i)).collect();
    assert_eq!([cured[0], cured[1], cured[3], cured[4]], [50.0, 100.0, 50.0, 100.0]);
}

/// Column cut by a level interface: the weight above goes through it, per radian around the axis.
#[test]
fn contact_forces_follow_the_kind_of_model() {
    for analysis in [Analysis::PlaneStrain, Analysis::Axisymmetric] {
        let mut mesh = rectangle(2.0, 4.0, 4, 4, ElemType::Q4).unwrap();
        let edges = (0..4).map(|i| vec![10 + i, 11 + i]).collect();
        mesh.edge_sets.insert("seam".into(), edges);
        let mesh = insert_interface(&mesh, "seam", "seam", InterfaceSide::Left).unwrap();
        let mut stage = Stage::new("weight");
        stage.active_structures.insert("seam".into());
        let mut m = model(mesh, MaterialSpec::elastic("rock", 1e6, 0.2, 25.0), vec![stage]);
        m.analysis = analysis;
        m.initial = InitialStress { gravity: true, ..InitialStress::none() };
        m.initial.mode = InitialStressMode::Field;
        m.initial.field = Some([0.0; 4]);
        let rock = MaterialSpec::mohr_coulomb("r", 1e6, 0.2, 10.0, 40.0, 0.0, 25.0);
        let seam = InterfaceSpec::from_soil("seam", &rock, 1.0, 0.1, None).unwrap();
        m.interfaces.insert("seam".into(), seam);
        let res = run_model(&m).unwrap();
        let force = compute_contact_resultants(&m, &res.stages[0])[0].force;
        // Face 1 is the lower one, which the weight presses down on.
        let weight = match analysis {
            Analysis::PlaneStrain => 25.0 * 2.0 * 2.0,
            Analysis::Axisymmetric => 25.0 * 2.0 * 0.5 * 2.0 * 2.0,
        };
        assert!((force[1] + weight).abs() < 1e-3 * weight, "{analysis:?}: {force:?} {weight}");
    }
}

#[test]
fn places_that_do_not_exist_are_told_before_solving() {
    let mesh = || rectangle(2.0, 2.0, 2, 2, ElemType::Q4).unwrap();
    let soil = || MaterialSpec::elastic("soil", 1e4, 0.3, 18.0);
    let fine = model(mesh(), soil(), vec![Stage::new("one")]);
    run_model(&fine).unwrap();
    let broken: [(&str, fn(&mut Model)); 5] = [
        ("region", |m| m.stages[0].active_regions = Some(BTreeSet::from([1, 7]))),
        ("initial region", |m| m.initial.active_regions = Some(BTreeSet::from([7]))),
        ("structure", |m| {
            m.stages[0].active_structures.insert("wal".into());
        }),
        ("displacement", |m| {
            m.displacements.push(tensolyth_model::Displacement {
                node_set: "top".into(),
                ux: Some(f64::NAN),
                uy: None,
            })
        }),
        ("load", |m| {
            let load = tensolyth_model::PointLoad { node: 0, at: None, fx: f64::INFINITY, fy: 0.0 };
            m.stages[0].loads.push(StageLoad::Point(load));
        }),
    ];
    for (what, change) in broken {
        let mut m = fine.clone();
        change(&mut m);
        assert!(run_model(&m).is_err(), "{what}");
    }
    let wet = |kw| soil().with_drainage(Drainage::UndrainedA, Some(kw)).validate();
    assert!(wet(1e6).is_ok() && wet(f64::NAN).is_err() && wet(-1.0).is_err());
}

/// A model of millimetres and newtons is solved as closely as one of metres and kilonewtons.
#[test]
fn small_loads_are_solved_as_closely_as_large_ones() {
    let strength = |scale: f64| {
        let mesh = rectangle(4.0, 2.0, 8, 4, ElemType::Q8).unwrap();
        let mut stage = pushed("load", "left", 0.0);
        stage.loads.clear();
        let load = EdgeLoad { edge_set: "top".into(), qn: 40.0 * scale, ..EdgeLoad::default() };
        stage.loads.push(StageLoad::Edge(load));
        let soil = MaterialSpec::von_mises("clay", 1e4 * scale, 0.3, 50.0 * scale, 0.0, 0.0);
        let mut m = model(mesh, soil, vec![stage]);
        m.fixities = vec![Fixity::new("bottom", true, true)];
        largest(&run_model(&m).unwrap(), 0)
    };
    let (large, small) = (strength(1.0), strength(1e-4));
    assert!((small / large - 1.0).abs() < 1e-6, "{small} {large}");
}

#[test]
fn audit_fixes_drained_override_barton_liner_suction_and_validation() {
    use tensolyth_model::{LinerSection, Suction};

    // 1. Switching from UndrainedA to Drained via material_override clears excess_pore.
    let mesh = rectangle(4.0, 4.0, 2, 2, ElemType::Q4).unwrap();
    let undrained =
        MaterialSpec::elastic("clay_u", 1e4, 0.3, 18.0).with_drainage(Drainage::UndrainedA, None);
    let drained = MaterialSpec::elastic("clay_d", 1e4, 0.3, 18.0);
    let mut s1 = Stage::new("load_undrained");
    s1.loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        qn: 100.0,
        ..EdgeLoad::default()
    }));
    let mut s2 = s1.clone();
    s2.name = "switch_drained".into();
    s2.material_override.insert(1, "clay_d".into());
    let mut m = model(mesh, undrained, vec![s1, s2]);
    m.materials.insert("clay_d".into(), drained);
    let res = run_model(&m).unwrap();
    assert!(res.stages[0].excess_pore[0].iter().any(|&pe| pe.abs() > 1.0));
    assert!(
        res.stages[1].excess_pore[0].iter().all(|&pe| pe == 0.0),
        "stale excess pore remained after drained material_override"
    );

    // 2. LinerSpec::at_shotcrete_capacity never produces NaN/negative area at tiny percent.
    let mut sc = liner("sc", 0.25);
    sc.set_curing(true);
    let tiny = sc.at_shotcrete_capacity(1e-15).unwrap();
    assert!(tiny.a > 0.0 && tiny.i > 0.0 && tiny.unit_weight.is_finite());

    // 3. BartonBandis dilation tangent stays <= reduced friction tangent under SRF.
    let mut joint = InterfaceSpec::barton_bandis("j", 1e6, 1e5, 10.0, 50e3, 30.0);
    joint.reduction = 4.0;
    let (tau, _) = joint.barton_strength(100.0);
    let (tan_psi, _) = joint.barton_dilation(100.0);
    assert!(
        tan_psi > 0.0 && tan_psi <= tau / 100.0 + 1e-12,
        "tan_psi={tan_psi} > tau/n={}",
        tau / 100.0
    );

    // 4. Unsaturated K0Field keeps total horizontal stress non-tensile at shallow depths.
    let mesh_k0 = rectangle(4.0, 10.0, 2, 5, ElemType::Q4).unwrap();
    let mut sand = MaterialSpec::mohr_coulomb("sand", 3e4, 0.3, 0.0, 30.0, 0.0, 18.0);
    sand.suction = Suction::Saturation { limit: 100.0 };
    let mut m_k0 = model(mesh_k0, sand, vec![Stage::new("init")]);
    m_k0.initial.mode = InitialStressMode::K0Field;
    m_k0.initial.water = WaterCondition::piezo(vec![[0.0, 0.0], [4.0, 0.0]]).unwrap();
    m_k0.stages[0].water = m_k0.initial.water.clone();
    let res_k0 = run_model(&m_k0).unwrap();
    let tot_k0 = tensolyth_post::spr_total_stress(&m_k0.mesh, &res_k0.stages[0]);
    for s in &tot_k0 {
        assert!(s[0] <= 1e-1, "spurious horizontal total tension sxx_tot={}", s[0]);
    }

    // 5. Validation guards: empty LinerSection, non-finite surface_y, axisymmetric x < 0.
    assert!(LinerSection { concrete: None, steel: None }.validate().is_err());
    let mut bad_sy = m.clone();
    bad_sy.initial.surface_y = Some(f64::NAN);
    assert!(bad_sy.validate().is_err());
    let mut bad_axi = m.clone();
    bad_axi.analysis = Analysis::Axisymmetric;
    bad_axi.mesh.coords[0][0] = -0.5;
    assert!(bad_axi.validate().is_err());
}
