//! Liners that yield and consist of layers, bolts across the mesh, friction bolts, and geogrids.

use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{Analysis, ElemType, Result};
use tensolyth_fem::{run_model, SolveResult};
use tensolyth_mesh::{
    add_bars_along, add_beams, add_crossing_bolt, add_embedded_bonded_bar, rectangle, CrossingKind,
};
use tensolyth_model::{
    lay_liner_layers, BoltSpec, BondSlipSpec, EdgeLoad, Fixity, InitialStress, InitialStressMode,
    LinerSpec, LinerStrength, MaterialSpec, Mesh, Model, PointLoad, SolverSettings, Stage,
    StageLoad,
};

fn model(mesh: Mesh, fixities: Vec<Fixity>, stages: Vec<Stage>) -> Model {
    let soil = MaterialSpec::elastic("soil", 20_000.0, 0.3, 20.0);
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

/// A beam of 4 m without ground, held as given at `[ux, uy, rz]` of both ends, with a force at one
/// of its nodes 0.5 m apart.
fn beam(
    liners: Vec<LinerSpec>,
    ends: [[bool; 3]; 2],
    force: [f64; 2],
    at: f64,
) -> Result<(Model, SolveResult)> {
    let mesh = rectangle(4.0, 1.0, 8, 1, ElemType::Q4)?;
    let mut mesh = add_beams(&mesh, "bottom", &liners[0].name)?;
    for (name, x) in [("start", 0.0), ("end", 4.0)] {
        let node = mesh.coords.iter().position(|c| c[0] == x && c[1] == 0.0).unwrap();
        mesh.node_sets.insert(name.into(), vec![node]);
    }
    let node = mesh.coords.iter().position(|c| (c[0] - at).abs() < 1e-9 && c[1] == 0.0).unwrap();
    let mut stage = Stage::new("load");
    stage.active_regions = Some(BTreeSet::new());
    stage.active_structures = liners.iter().map(|l| l.name.clone()).collect();
    stage.loads.push(StageLoad::Point(PointLoad { node, fx: force[0], fy: force[1], at: None }));
    let hold = |set: &str, [ux, uy, rz]: [bool; 3]| Fixity { rz, ..Fixity::new(set, ux, uy) };
    let mut m = model(mesh, vec![hold("start", ends[0]), hold("end", ends[1])], vec![stage]);
    m.liners = liners.into_iter().map(|l| (l.name.clone(), l)).collect();
    lay_liner_layers(&mut m.mesh, &m.liners);
    let result = run_model(&m)?;
    Ok((m, result))
}

fn plain(name: &str, thickness: f64) -> LinerSpec {
    LinerSpec {
        name: name.into(),
        e: 30e6,
        nu: 0.2,
        a: thickness,
        i: thickness.powi(3) / 12.0,
        a_s: thickness * 5.0 / 6.0,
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

#[test]
fn propped_cantilever_collapses_when_the_second_hinge_forms() {
    // Yields first at the clamped end, at 16 M / 3 L, and falls at 6 M / L.
    let given = LinerStrength::Given { compression: 1e5, tension: 1e5, moment: 100.0 };
    let liner = LinerSpec { yields_at: Some(given), ..plain("beam", 0.3) };
    let ends = [[true; 3], [false, true, false]];
    let elastic = |p: f64| beam(vec![plain("beam", 0.3)], ends, [0.0, -p], 2.0).unwrap().1;
    let at = |p: f64| beam(vec![liner.clone()], ends, [0.0, -p], 2.0);

    let below = at(125.0).unwrap().1;
    let same = elastic(125.0);
    for (a, b) in below.stages[0].beams["beam"]
        .iter()
        .flatten()
        .zip(same.stages[0].beams["beam"].iter().flatten())
    {
        assert!((0..3).all(|i| (a[i] - b[i]).abs() < 1e-3), "{a:?} {b:?}");
    }
    assert!(below.stages[0].beam_plastic["beam"].iter().flatten().all(|h| *h == 0.0));

    let near = at(147.0).unwrap().1;
    let stage = &near.stages[0];
    assert!((stage.beams["beam"][0][0][2].abs() - 100.0).abs() < 0.5);
    // Moment at the middle by statics: P L / 4 - M / 2.
    assert!((stage.beams["beam"][3][1][2].abs() - 97.0).abs() < 0.5);
    let hinges = &stage.beam_plastic["beam"];
    assert!(hinges[0][0] > 1e-5 && hinges[3][1] == 0.0);
    assert!(at(153.0).is_err());
}

#[test]
fn axial_force_takes_from_the_moment() {
    // Linear between the pure strengths: half the compression leaves half the moment.
    let given = LinerStrength::Given { compression: 1000.0, tension: 200.0, moment: 100.0 };
    let liner = LinerSpec { yields_at: Some(given), ..plain("beam", 0.3) };
    let ends = [[true; 3], [false; 3]];
    let tip = |fx: f64, fy: f64| beam(vec![liner.clone()], ends, [fx, fy], 4.0);
    assert!(tip(-500.0, 12.2).is_ok());
    assert!(tip(-500.0, 13.5).is_err());
    assert!(tip(-500.0, -12.2).is_ok());
    assert!(tip(100.0, 12.2).is_ok());
    assert!(tip(100.0, 12.8).is_err());
}

#[test]
fn off_centre_section_yields_on_the_right_side() {
    // Concrete without tension: compression off the axis towards one side leaves more moment to
    // the other direction. A liner whose axis is offset turns under a force along the line.
    let ends = [[true; 3], [false; 3]];
    let left = LinerSpec { offset: 0.1, ..plain("beam", 0.3) };
    let (m, r) = beam(vec![left], ends, [-100.0, 0.0], 4.0).unwrap();
    let tip = m.mesh.node_sets["end"][0];
    // Pushed below its axis, the beam bends so that the lower side shortens: the tip goes down.
    // Bending is held back out of the plane.
    let inertia = 0.3_f64.powi(3) / 12.0 / (1.0 - 0.2 * 0.2);
    let expected = -100.0 * 0.1 * 16.0 / (2.0 * 30e6 * inertia);
    let uy = r.stages[0].u[tip][1];
    assert!((uy - expected).abs() < 0.01 * expected.abs(), "{uy} instead of {expected}");
    let end = r.stages[0].beams["beam"][0][0];
    assert!((end[0] + 100.0).abs() < 1e-6 && (end[2].abs() - 10.0).abs() < 1e-6, "{end:?}");
}

#[test]
fn two_layers_side_by_side_bend_like_one_section() {
    let ends = [[true; 3], [false; 3]];
    let whole = beam(vec![plain("a", 0.4)], ends, [0.0, -10.0], 4.0).unwrap();
    let half = |name: &str, offset: f64, of: Option<&str>| LinerSpec {
        offset,
        layer_of: of.map(str::to_string),
        ..plain(name, 0.2)
    };
    let layers = vec![half("a", 0.1, None), half("b", -0.1, Some("a"))];
    let both = beam(layers, ends, [0.0, -10.0], 4.0).unwrap();
    let tip = whole.0.mesh.node_sets["end"][0];
    let sink = |r: &(Model, SolveResult)| r.1.stages[0].u[tip][1];
    // The axial force of a layer is constant in an element, which costs 3 l^2 / 4 L^2.
    let coarse = 1.0 + 0.75 / 64.0;
    assert!(
        (coarse * sink(&whole) / sink(&both) - 1.0).abs() < 1e-3,
        "{} {}",
        sink(&whole),
        sink(&both)
    );
    // Upper one stretched, lower one pressed.
    let forces = &both.1.stages[0].beams;
    assert!(forces["a"][0][0][0] > 50.0);
    assert!((forces["a"][0][0][0] + forces["b"][0][0][0]).abs() < 1e-6);

    // Yielding does not change the stiffness of a layer beside the line.
    let strong = LinerStrength::Given { compression: 1e6, tension: 1e6, moment: 1e6 };
    let layers = vec![half("a", 0.1, None), half("b", -0.1, Some("a"))];
    let layers = layers.into_iter().map(|l| LinerSpec { yields_at: Some(strong), ..l }).collect();
    let hinged = beam(layers, ends, [0.0, -10.0], 4.0).unwrap();
    assert!((sink(&hinged) / sink(&both) - 1.0).abs() < 1e-6);
}

fn bolt(name: &str, bond: Option<BondSlipSpec>) -> BoltSpec {
    BoltSpec {
        name: name.into(),
        ea: 1e5,
        t_yield: 1e4,
        pretension: 0.0,
        spacing_out_of_plane: 1.0,
        bond,
        tension_only: false,
    }
}

fn grout(stiffness: f64, strength: f64) -> BondSlipSpec {
    BondSlipSpec { name: "grout".into(), stiffness, strength, friction: 0.0, perimeter: 0.0 }
}

fn stretched(mesh: Mesh, spec: BoltSpec, qn: f64) -> (Model, SolveResult) {
    let mut stage = Stage::new("pull");
    stage.active_structures.insert(spec.name.clone());
    stage.loads.push(StageLoad::Edge(EdgeLoad {
        edge_set: "top".into(),
        qn,
        ..Default::default()
    }));
    let supports = vec![Fixity::new("bottom", false, true), Fixity::new("left", true, false)];
    let mut m = model(mesh, supports, vec![stage]);
    m.bolts.insert(spec.name.clone(), spec);
    let result = run_model(&m).unwrap();
    (m, result)
}

#[test]
fn bolt_across_the_mesh_works_like_one_along_its_lines() {
    for etype in [ElemType::T6, ElemType::Q8] {
        let bond = || Some(grout(1e6, 1e4));
        let mut mesh = rectangle(4.0, 6.0, 8, 12, etype).unwrap();
        let mut axis: Vec<Vec<usize>> = Vec::new();
        let at = |mesh: &Mesh, y: f64| {
            mesh.coords
                .iter()
                .position(|c| (c[0] - 2.0).abs() < 1e-9 && (c[1] - y).abs() < 1e-9)
                .unwrap()
        };
        for i in 2..10 {
            let y = 0.5 * f64::from(i);
            axis.push(vec![at(&mesh, y), at(&mesh, y + 0.5), at(&mesh, y + 0.25)]);
        }
        mesh.edge_sets.insert("axis".into(), axis);
        let along = add_embedded_bonded_bar(&mesh, "axis", "bolt").unwrap();
        let (_, along) = stretched(along, bolt("bolt", bond()), -200.0);
        let most = |r: &SolveResult| r.stages[0].bars["bolt"].iter().copied().fold(0.0, f64::max);
        for (head, anchor) in [([2.13, 5.0], [2.13, 1.0]), ([2.0, 5.0], [2.0, 1.0])] {
            let kind = CrossingKind::Bonded;
            let across = add_crossing_bolt(&mesh, head, anchor, None, kind, "bolt").unwrap();
            let (_, across) = stretched(across, bolt("bolt", bond()), -200.0);
            let (a, b) = (most(&along), most(&across));
            assert!(a > 100.0 && (a / b - 1.0).abs() < 0.08, "{etype:?}: {a} and {b}");
        }
    }
}

#[test]
fn bolt_in_ground_that_is_dug_away_carries_nothing_there() {
    let mut mesh = rectangle(4.0, 6.0, 8, 12, ElemType::T3).unwrap();
    // The upper 2 m are a region of their own.
    let block = mesh.blocks[0].clone();
    let (mut low, mut high) = (Vec::new(), Vec::new());
    for el in block.conn.chunks(3) {
        let y = el.iter().map(|&n| mesh.coords[n][1]).sum::<f64>() / 3.0;
        if y > 4.0 {
            high.extend(el)
        } else {
            low.extend(el)
        }
    }
    mesh.blocks[0].conn = low;
    mesh.blocks
        .push(tensolyth_model::ElementBlock::new(ElemType::T3, high, Some(9), None).unwrap());
    let kind = CrossingKind::Bonded;
    let mesh = add_crossing_bolt(&mesh, [2.1, 5.7], [1.9, 1.0], None, kind, "bolt").unwrap();
    let bond = grout(1e5, 100.0);
    let mut before = Stage::new("before");
    before.active_structures.insert("bolt".into());
    let mut after = before.clone();
    after.active_regions = Some(mesh.regions().into_iter().filter(|r| *r != 9).collect());
    let supports = vec![Fixity::new("bottom", true, true), Fixity::new("left", true, false)];
    let mut m = model(mesh, supports, vec![before, after]);
    m.initial = InitialStress::k0_field(Some(0.5), None);
    m.bolts.insert("bolt".into(), bolt("bolt", Some(bond)));
    let result = run_model(&m).unwrap();
    let block = m.mesh.blocks.iter().find(|b| b.etype == ElemType::Bond4).unwrap();
    for (el, n) in block.conn.chunks(4).zip(&result.stages[1].bars["bolt"]) {
        if m.mesh.coords[el[0]][1] > 4.0 {
            assert_eq!(*n, 0.0);
        }
    }
    assert!(result.stages[1].bars["bolt"].iter().any(|n| n.abs() > 0.1));
}

#[test]
fn friction_bolt_holds_as_much_as_the_ground_presses_on_it() {
    let mesh = rectangle(4.0, 6.0, 8, 12, ElemType::Q8).unwrap();
    let kind = CrossingKind::Bonded;
    let mesh = add_crossing_bolt(&mesh, [2.1, 5.0], [2.1, 1.0], None, kind, "bolt").unwrap();
    let bond = BondSlipSpec { friction: 30.0, perimeter: 0.12, ..grout(1e6, 0.0) };
    let mut spec = bolt("bolt", Some(bond));
    spec.pretension = 200.0;
    let mut stage = Stage::new("bolt");
    stage.active_structures.insert("bolt".into());
    let supports = vec![
        Fixity::new("bottom", true, true),
        Fixity::new("left", true, false),
        Fixity::new("right", true, false),
    ];
    let mut m = model(mesh, supports, vec![stage]);
    m.initial = InitialStress {
        mode: InitialStressMode::Field,
        field: Some([-300.0, -500.0, -400.0, 0.0]),
        ..Default::default()
    };
    m.fixities.push(Fixity::new("top", true, true));
    m.bolts.insert("bolt".into(), spec);
    let result = run_model(&m).unwrap();
    let stage = &result.stages[0];
    let limit = 30.0_f64.to_radians().tan() * 0.12 * 350.0;
    for [a, b] in &stage.bond_limits["bolt"] {
        assert!((a / limit - 1.0).abs() < 0.1 && (b / limit - 1.0).abs() < 0.1, "{a} {b} {limit}");
    }
    // The pretension is more than half the bolt can pass on.
    let most = stage.bars["bolt"].iter().copied().fold(0.0, f64::max);
    assert!(most < 1.1 * 2.0 * limit && most > 0.7 * 2.0 * limit, "{most} and {limit}");
}

#[test]
fn geogrid_pulls_but_does_not_push() {
    let mesh = rectangle(4.0, 2.0, 8, 4, ElemType::T6).unwrap();
    let mesh = add_bars_along(&mesh, "top", "grid").unwrap();
    let grid = BoltSpec { tension_only: true, ..bolt("grid", None) };
    let forces = |qn: f64| {
        let (_, r) = stretched(mesh.clone(), grid.clone(), qn);
        r.stages[0].bars["grid"].clone()
    };
    // Pressed from above the ground spreads, and pulled it narrows.
    let pressed = forces(100.0);
    assert!(pressed.iter().all(|n| *n > 0.0) && pressed.iter().any(|n| *n > 40.0), "{pressed:?}");
    assert!(forces(-100.0).iter().all(|n| *n == 0.0));
    let loose = stretched(mesh.clone(), grid.clone(), -100.0).1;
    let bare = {
        let mut m = stretched(mesh.clone(), grid, -100.0).0;
        m.stages[0].active_structures.clear();
        run_model(&m).unwrap()
    };
    for (a, b) in loose.stages[0].u.iter().zip(&bare.stages[0].u) {
        assert!((a[0] - b[0]).abs() < 1e-6 && (a[1] - b[1]).abs() < 1e-6);
    }
}
