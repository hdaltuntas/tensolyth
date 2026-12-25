//! Darcy velocities and discharges recovered from seepage analyses.

use tensolyth_cad::{transfer_model, CadLineKind, Drawing, ElementShape};
use tensolyth_core::Analysis;
use tensolyth_fem::run_model;
use tensolyth_model::{HeadBC, Model, Stage, WaterCondition};
use tensolyth_post::{discharge, flow_vectors, pressure_head};

const K: f64 = 1e-5;

/// 20 x 10 m of soil with the given heads on its left and right, solved for one stage.
fn seeping(shape: ElementShape, heads: [f64; 2], wall: bool) -> Model {
    let mut d = Drawing::new(1.0);
    d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
    if wall {
        d.add_line("wall", vec![[10.0, 10.0], [10.0, 4.0]], CadLineKind::Pile);
    }
    let base = tensolyth_examples::surcharge_elastic().unwrap();
    let mut model = transfer_model(&base, d.to_mesh(shape.into()).unwrap());
    let soil = model.materials.values_mut().next().unwrap();
    soil.k_sat = [K, K];
    let head = |set: &str, head| HeadBC { node_set: set.into(), head };
    let heads = vec![head("left", heads[0]), head("right", heads[1])];
    let mut stage = Stage::new("seepage");
    if wall {
        stage.active_structures = ["wall", "wall_ifL", "wall_ifR"].map(String::from).into();
    }
    stage.water = WaterCondition::seepage(heads, vec![], vec![]).unwrap();
    model.stages = vec![stage];
    model
}

#[test]
fn uniform_flow_is_exact_through_any_line() {
    for shape in [ElementShape::T3, ElementShape::T6, ElementShape::Q4, ElementShape::Q8] {
        let model = seeping(shape, [14.0, 12.0], false);
        let res = run_model(&model).unwrap();
        let s = &res.stages[0];
        // i = 2 m / 20 m over a height of 10 m.
        let expected = K * 0.1 * 10.0;
        for v in flow_vectors(&model, 0, s) {
            assert!((v.q[0] / (K * 0.1) - 1.0).abs() < 1e-6 && v.q[1].abs() < 1e-6 * K);
        }
        let through = |a, b| discharge(&model, 0, s, [a, b]).unwrap();
        let up = through([7.3, -1.0], [7.3, 11.0]);
        assert!((up / expected - 1.0).abs() < 1e-6, "{shape:?} {up}");
        // The other way round it goes to the left, and a slanted line lets as much through.
        assert!((through([7.3, 11.0], [7.3, -1.0]) + up).abs() < 1e-9 * up);
        assert!((through([3.0, 0.0], [15.0, 10.0]) / up - 1.0).abs() < 1e-6);
        // Along the edge of the ground, and half of the height.
        assert!((through([20.0, 0.0], [20.0, 10.0]) / up - 1.0).abs() < 1e-6);
        assert!((through([7.0, 0.0], [7.0, 5.0]) / up - 0.5).abs() < 1e-6);
        assert!(discharge(&model, 0, s, [[30.0, 0.0], [30.0, 9.0]]).is_none());
    }
}

#[test]
fn discharge_is_the_same_on_both_sides_of_a_cutoff_wall() {
    let model = seeping(ElementShape::T6, [14.0, 12.0], true);
    let res = run_model(&model).unwrap();
    let through =
        |x: f64, top: f64| discharge(&model, 0, &res.stages[0], [[x, 0.0], [x, top]]).unwrap();
    let (before, near, after) = (through(4.3, 10.0), through(8.8, 10.0), through(16.1, 10.0));
    let under = through(10.0, 4.0);
    println!("{before:.3e} {near:.3e} {under:.3e} {after:.3e}");
    assert!(before < 0.8 * K && before > 0.2 * K, "the wall holds water back");
    assert!((after / before - 1.0).abs() < 0.02);
    assert!((near / before - 1.0).abs() < 0.02);
    // The velocity is unbounded at the toe, so a line through it gives too little on this mesh.
    assert!(under < before && under > 0.8 * before);
}

#[test]
fn unconfined_flow_follows_dupuit() {
    let model = tensolyth_examples::plaxis_dupuit_seepage().unwrap();
    let res = run_model(&model).unwrap();
    let s = &res.stages[0];
    let through = |x: f64| discharge(&model, 0, s, [[x, 0.0], [x, 10.0]]).unwrap();
    let dupuit = 1e-5 * (81.0 - 9.0) / 40.0;
    println!("{:?} of {dupuit:.3e}", [4.0, 10.0, 16.0].map(through));
    for x in [4.0, 10.0, 16.0] {
        assert!((through(x) / dupuit - 1.0).abs() < 0.15);
    }
    // The water table falls from one level to the other.
    let water = pressure_head(&model, s).unwrap();
    assert!(water.iter().any(|&v| v > 0.0) && water.iter().any(|&v| v < 0.0));
}

#[test]
fn axisymmetric_discharge_is_around_the_whole_axis() {
    let mut model = seeping(ElementShape::T6, [14.0, 12.0], false);
    model.analysis = Analysis::Axisymmetric;
    // Upwards through a cylinder of 20 m radius.
    let head = |set: &str, head| HeadBC { node_set: set.into(), head };
    let heads = vec![head("bottom", 14.0), head("top", 12.0)];
    model.stages[0].water = WaterCondition::seepage(heads, vec![], vec![]).unwrap();
    let res = run_model(&model).unwrap();
    let q = discharge(&model, 0, &res.stages[0], [[20.0, 5.2], [0.0, 5.2]]).unwrap();
    let expected = std::f64::consts::PI * 400.0 * K * 0.2;
    assert!((q / expected - 1.0).abs() < 1e-6, "{q} {expected}");
}
