//! Supports, springs, loads, given pore pressures, and initial stresses against exact solutions.

use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{Analysis, ElemType};
use tensolyth_fem::{run_model, SolveResult};
use tensolyth_mesh::{circle, rectangle, unstructured_mesh, Domain};
use tensolyth_model::{
    EdgeLoad, Fixity, InitialStress, InitialStressMode, LoadProfile, MaterialSpec, Mesh, Model,
    PoreRule, PrincipalField, Roller, SolverSettings, Spring, SpringPlace, Stage, StageLoad,
};

const E: f64 = 20_000.0;
const NU: f64 = 0.3;

fn model(mesh: Mesh, fixities: Vec<Fixity>, stages: Vec<Stage>) -> Model {
    let soil = MaterialSpec::elastic("soil", E, NU, 20.0);
    Model {
        analysis: Analysis::PlaneStrain,
        region_material: mesh.regions().into_iter().map(|r| (r, "soil".to_string())).collect(),
        mesh,
        materials: BTreeMap::from([("soil".to_string(), soil)]),
        fixities,
        displacements: Vec::new(),
        stages,
        initial: InitialStress { mode: InitialStressMode::None, ..Default::default() },
        settings: SolverSettings::default(),
        liners: BTreeMap::new(),
        bolts: BTreeMap::new(),
        interfaces: BTreeMap::new(),
    }
}

fn box_supports() -> Vec<Fixity> {
    vec![
        Fixity::new("bottom", true, true),
        Fixity::new("left", true, false),
        Fixity::new("right", true, false),
    ]
}

fn stage_with(name: &str, load: EdgeLoad) -> Stage {
    let mut stage = Stage::new(name);
    stage.loads.push(StageLoad::Edge(load));
    stage
}

fn pressure(qn: f64) -> EdgeLoad {
    EdgeLoad { edge_set: "top".into(), qn, ..Default::default() }
}

fn mean_uy(model: &Model, result: &SolveResult, stage: usize, set: &str) -> f64 {
    let nodes = &model.mesh.node_sets[set];
    nodes.iter().map(|&n| result.stages[stage].u[n][1]).sum::<f64>() / nodes.len() as f64
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol * b.abs().max(1e-9), "{a} instead of {b}");
}

#[test]
fn oblique_rollers_hold_a_turned_block_like_a_level_one() {
    let (sin, cos) = 0.5_f64.sin_cos();
    for normal in [true, false] {
        let mut mesh = rectangle(2.0, 3.0, 3, 4, ElemType::Q8).unwrap();
        for c in &mut mesh.coords {
            *c = [c[0] * cos - c[1] * sin, c[0] * sin + c[1] * cos];
        }
        let roller = |set: &str, angle: f64| {
            Fixity::sliding(set, if normal { Roller::Normal } else { Roller::Along(angle) })
        };
        let degrees = 0.5_f64.to_degrees();
        let supports = vec![roller("bottom", degrees + 90.0), roller("left", degrees)];
        let model = model(mesh, supports, vec![stage_with("load", pressure(100.0))]);
        let result = run_model(&model).unwrap();
        let (e, nu) = (E / (1.0 - NU * NU), NU / (1.0 - NU));
        for (n, u) in result.stages[0].u.iter().enumerate() {
            let c = model.mesh.coords[n];
            let own = |v: [f64; 2]| [v[0] * cos + v[1] * sin, v[1] * cos - v[0] * sin];
            let (at, moved) = (own(c), own(*u));
            assert!((moved[1] + 100.0 / e * at[1]).abs() < 1e-9);
            assert!((moved[0] - 100.0 * nu / e * at[0]).abs() < 1e-9);
        }
        let reaction =
            result.stages[0].reactions.iter().fold([0.0; 2], |s, r| [s[0] + r[0], s[1] + r[1]]);
        close(reaction[0], -200.0 * sin, 1e-6);
        close(reaction[1], 200.0 * cos, 1e-6);
    }
}

#[test]
fn supports_come_and_go_with_the_stages() {
    let mesh = rectangle(1.0, 4.0, 1, 4, ElemType::Q4).unwrap();
    let mut held = stage_with("held", pressure(50.0));
    held.fixities = vec![Fixity::new("top", false, true)];
    let free = stage_with("free", pressure(50.0));
    let mut loose = stage_with("loose", pressure(50.0));
    loose.released = vec!["left".into(), "right".into()];
    let model = model(mesh, box_supports(), vec![held, free, loose]);
    let result = run_model(&model).unwrap();
    assert!(mean_uy(&model, &result, 0, "top").abs() < 1e-12);
    let oedometric = E * (1.0 - NU) / ((1.0 + NU) * (1.0 - 2.0 * NU));
    close(mean_uy(&model, &result, 1, "top"), -50.0 / oedometric * 4.0, 1e-6);
    assert!(mean_uy(&model, &result, 2, "top") < 1.2 * mean_uy(&model, &result, 1, "top"));
}

#[test]
fn springs_carry_the_load_and_keep_it_over_a_reset() {
    let bed = Spring {
        name: "bed".into(),
        place: SpringPlace::Bed("bottom".into()),
        stiffness: [500.0, 0.0],
        compression_only: true,
    };
    let sides = || vec![Fixity::new("left", true, false), Fixity::new("right", true, false)];
    let mesh = rectangle(2.0, 1.0, 4, 2, ElemType::T6).unwrap();
    let mut one = stage_with("one", pressure(10.0));
    one.springs.push(bed.clone());
    let mut two = one.clone();
    two.name = "two".into();
    two.reset_displacements = true;
    let on_bed = model(mesh.clone(), sides(), vec![one, two]);
    let result = run_model(&on_bed).unwrap();
    close(mean_uy(&on_bed, &result, 0, "bottom"), -10.0 / 500.0, 1e-4);
    assert!(mean_uy(&on_bed, &result, 1, "bottom").abs() < 1e-6);
    for stage in &result.stages {
        close(stage.springs["bed"][1], 20.0, 1e-4);
    }

    // Pulled up, the bed lets go and node springs are left.
    let mut up = stage_with("up", pressure(-10.0));
    let count = mesh.node_sets["bottom"].len() as f64;
    let nodes = Spring {
        name: "nodes".into(),
        place: SpringPlace::Nodes("bottom".into()),
        stiffness: [0.0, 100.0],
        compression_only: false,
    };
    up.springs = vec![bed, nodes];
    let pulled = model(mesh, sides(), vec![up]);
    let result = run_model(&pulled).unwrap();
    assert_eq!(result.stages[0].springs["bed"], [0.0; 2]);
    close(result.stages[0].springs["nodes"][1], -20.0, 1e-4);
    close(mean_uy(&pulled, &result, 0, "bottom"), 20.0 / (100.0 * count), 0.3);
}

#[test]
fn load_profiles_and_global_loads_have_the_right_resultants() {
    let mut mesh = rectangle(6.0, 2.0, 6, 2, ElemType::Q8).unwrap();
    for c in &mut mesh.coords {
        c[1] += 0.25 * c[0] * c[1] / 2.0;
    }
    // Trapezoid from 0 at x = 0 over 1 from x = 2 on, straight down whatever the slope.
    let load = EdgeLoad {
        edge_set: "top".into(),
        q: [0.0, -30.0],
        profile: Some(LoadProfile {
            vertical: false,
            points: vec![[0.0, 0.0], [2.0, 1.0], [6.0, 1.0]],
        }),
        ..Default::default()
    };
    let model =
        model(mesh, vec![Fixity::new("bottom", true, true)], vec![stage_with("load", load)]);
    let result = run_model(&model).unwrap();
    let slope = (1.0_f64 + 0.25 * 0.25).sqrt();
    let reactions = &result.stages[0].reactions;
    let (mut fx, mut fy, mut moment) = (0.0, 0.0, 0.0);
    for (r, c) in reactions.iter().zip(&model.mesh.coords) {
        fx += r[0];
        fy += r[1];
        moment += c[0] * r[1];
    }
    assert!(fx.abs() < 1e-6);
    close(fy, 30.0 * 5.0 * slope, 1e-6);
    close(moment, 30.0 * slope * (2.0 * 2.0 / 3.0 + 4.0 * 4.0), 1e-6);
}

fn k0_model(rule: PoreRule) -> Model {
    let mesh = rectangle(4.0, 10.0, 2, 10, ElemType::Q8).unwrap();
    let mut m = model(mesh, box_supports(), vec![Stage::new("rest")]);
    m.initial = InitialStress::k0_field(Some(0.5), None);
    m.initial.pore_rules.insert("soil".into(), rule.clone());
    m.stages[0].pore_rules.insert("soil".into(), rule);
    m
}

/// Heights and results at the Gauss points.
fn points(m: &Model, r: &SolveResult) -> Vec<(f64, [f64; 4], f64)> {
    let geom = tensolyth_fem::BlockGeometry::build(
        &m.mesh,
        &m.mesh.blocks[0],
        m.analysis,
        m.settings.gauss_order,
    );
    let stage = &r.stages[0];
    let all = geom.unwrap().gp_xy.into_iter().zip(&stage.stress[0]).zip(&stage.pore[0]);
    all.map(|((at, s), p)| (at[1], *s, *p)).collect()
}

#[test]
fn pore_pressures_by_material_stay_in_balance() {
    let line = PoreRule::Line { polyline: vec![[0.0, 8.0], [4.0, 8.0]], hu: Some(0.8) };
    let grid = [0.0, 4.0].iter().flat_map(|&x| [0.0, 5.0, 10.0].map(|y| [x, y, 60.0 - 6.0 * y]));
    let cases: Vec<(PoreRule, fn(f64) -> f64)> = vec![
        (PoreRule::Dry, |_| 0.0),
        (PoreRule::Overburden { ru: 0.3 }, |y| 0.3 * 20.0 * (10.0 - y)),
        (line, |y| 9.81 * 0.8 * (8.0 - y).max(0.0)),
        (PoreRule::Grid { points: grid.collect() }, |y| 60.0 - 6.0 * y),
    ];
    for (rule, expected) in cases {
        let m = k0_model(rule.clone());
        let result = run_model(&m).unwrap();
        for (y, sig, p) in points(&m, &result) {
            assert!((p - expected(y)).abs() < 1e-6, "{rule:?} at {y}: {p}");
            assert!((sig[1] - p + 20.0 * (10.0 - y)).abs() < 0.05, "{rule:?} at {y}: {}", sig[1]);
            assert!((sig[0] - 0.5 * sig[1]).abs() < 0.05);
        }
        let most = result.stages[0].u.iter().map(|u| u[0].hypot(u[1])).fold(0.0, f64::max);
        assert!(most < 1e-6, "{rule:?} moves by {most}");
    }
}

#[test]
fn tectonic_stresses_stay_as_given() {
    let mut m = k0_model(PoreRule::Dry);
    m.initial.k0_z = Some(0.8);
    m.initial.locked = [40.0, 15.0];
    let result = run_model(&m).unwrap();
    for (y, sig, _) in points(&m, &result) {
        let vertical = -20.0 * (10.0 - y);
        assert!((sig[0] - (0.5 * vertical - 40.0)).abs() < 0.05);
        assert!((sig[2] - (0.8 * vertical - 15.0)).abs() < 0.05);
    }

    let field = PrincipalField { s1: 900.0, s3: 300.0, sz: 500.0, angle: 30.0 };
    let s = field.components();
    let (mean, radius) = (0.5 * (s[0] + s[1]), (0.5 * (s[0] - s[1])).hypot(s[3]));
    close(-mean + radius, 900.0, 1e-9);
    close(-mean - radius, 300.0, 1e-9);
    // The major stress acts on the plane across its direction.
    let (sin, cos) = 30.0_f64.to_radians().sin_cos();
    close(s[0] * cos + s[3] * sin, -900.0 * cos, 1e-9);
    m.initial = InitialStress {
        mode: InitialStressMode::Field,
        principal: Some(field),
        ..Default::default()
    };
    m.fixities = vec![Fixity::new("all", true, true)];
    let result = run_model(&m).unwrap();
    assert!(result.stages[0].stress[0].iter().all(|p| (p[3] - s[3]).abs() < 1e-9));
}

/// Largest displacement of each stage around a circular opening in elastic rock.
fn openings(edit: impl Fn(&mut Vec<Stage>)) -> Vec<f64> {
    openings_with(false, edit)
}

fn openings_with(gravity: bool, edit: impl Fn(&mut Vec<Stage>)) -> Vec<f64> {
    let mut domain = Domain::new();
    domain.add_polygon(
        vec![[-8.0, -8.0], [8.0, -8.0], [8.0, 8.0], [-8.0, 8.0]],
        1,
        false,
        None,
        Vec::new(),
    );
    domain.add_polygon(circle(0.0, 0.0, 2.0, 24), 2, false, None, Vec::new());
    let mut mesh = unstructured_mesh(&domain, 1.5, ElemType::T6).unwrap();
    let outer = |c: &[f64; 2]| c[0].abs().max(c[1].abs()) > 7.999;
    let nodes = mesh.coords.iter().enumerate().filter(|(_, c)| outer(c)).map(|(n, _)| n);
    mesh.node_sets.insert("outer".into(), nodes.collect());
    let mut stages = vec![Stage::new("one"), Stage::new("two")];
    stages[1].active_regions = Some(BTreeSet::from([1]));
    edit(&mut stages);
    let mut m = model(mesh, vec![Fixity::new("outer", true, true)], stages);
    m.initial = InitialStress {
        mode: InitialStressMode::Field,
        field: Some([-500.0, -800.0, -600.0, 0.0]),
        gravity,
        ..Default::default()
    };
    let result = run_model(&m).unwrap();
    let most = |s: &tensolyth_fem::StageResult| {
        let rock = m.mesh.blocks.iter().filter(|b| b.region == Some(1)).flat_map(|b| &b.conn);
        rock.map(|&n| s.u[n][0].hypot(s.u[n][1])).fold(0.0, f64::max)
    };
    result.stages.iter().map(most).collect()
}

#[test]
fn core_support_and_softening_release_the_ground_in_part() {
    let full = openings(|_| {})[1];
    assert!(full > 1e-3);
    for percent in [100.0, 40.0] {
        let held = openings(|stages| {
            stages[1].core_support.insert(2, percent);
            let mut last = stages[1].clone();
            last.core_support.clear();
            stages.push(last);
        });
        assert!((held[1] - (1.0 - 0.01 * percent) * full).abs() < 1e-6 * full);
        close(held[2], full, 1e-6);
    }
    let softened = openings(|stages| {
        stages[0].core_softening.insert(2, 30.0);
    });
    assert!(softened[0] > 0.2 * full && softened[0] < 0.7 * full);
    close(softened[1], full, 1e-6);
}

#[test]
fn a_core_that_still_holds_passes_on_its_seismic_forces() {
    let held = openings_with(true, |stages| {
        for stage in stages.iter_mut() {
            (stage.seismic_kh, stage.seismic_kv) = (0.3, 0.2);
        }
        stages[0].reset_displacements = true;
        stages[1].reset_displacements = true;
        stages[1].core_support.insert(2, 100.0);
    });
    assert!(held[0] > 1e-6);
    assert!(held[1] < 1e-9 * held[0].max(1.0), "excavation moves the rock: {held:?}");
}
