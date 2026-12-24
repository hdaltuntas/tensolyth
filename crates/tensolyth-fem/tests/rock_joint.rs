//! Joints drawn in CAD, checked against sliding on an inclined plane.

use tensolyth_cad::{transfer_model, CadLineKind, Drawing};
use tensolyth_core::ElemType;
use tensolyth_fem::run_model;
use tensolyth_model::{HeadBC, InitialStress, MaterialSpec, Model, Stage, WaterCondition};

const DIP: f64 = 30.0;

/// Rock face with a block resting on a joint that dips out of the face, open behind the block.
fn block_on_a_joint(friction: f64) -> Model {
    let mut d = Drawing::new(1.0);
    let rise = 10.0 * DIP.to_radians().tan();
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
    let rock = MaterialSpec::elastic(&name, 5e6, 0.2, 25.0);
    model.materials.insert(name, rock);
    model.initial = InitialStress::gravity();
    for stage in &mut model.stages {
        stage.loads.clear();
    }
    let joint = model.interfaces.get_mut("joint").unwrap();
    (joint.c, joint.phi, joint.sig_t) = (0.0, friction, 0.0);
    (joint.kn, joint.ks) = (1e6, 5e5);
    model
}

#[test]
fn block_slides_only_if_friction_is_below_the_dip() {
    let rough = block_on_a_joint(DIP + 2.0);
    assert!(rough.stages.iter().all(|s| s.active_structures.contains("joint")));
    let res = run_model(&rough).unwrap();
    let moved = res.stages.last().unwrap().u.iter().flatten();
    let largest = moved.filter(|v| v.is_finite()).fold(0.0_f64, |m, v| m.max(v.abs()));
    println!("held with {:.2} mm", 1000.0 * largest);
    assert!(largest < 5e-3);
    let smooth = run_model(&block_on_a_joint(DIP - 2.0));
    assert!(smooth.is_err(), "nothing holds the block");
}

#[test]
fn water_flows_through_a_joint_but_not_through_a_wall() {
    let head_jump = |kind: CadLineKind| {
        let mut d = Drawing::new(1.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 10.0, 10.0);
        d.add_line("line", vec![[5.0, 10.0], [5.0, 3.0]], kind);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mut model = transfer_model(&base, d.to_mesh(ElemType::T6).unwrap());
        let head = |set: &str, head: f64| HeadBC {
            node_set: set.into(),
            head,
        };
        let heads = vec![head("left", 12.0), head("right", 10.0)];
        let on_line = model.interfaces.keys().chain(model.liners.keys());
        model.stages = vec![Stage {
            active_structures: on_line.cloned().collect(),
            water: WaterCondition::seepage(heads, vec![], vec![]).unwrap(),
            ..Stage::new("flow")
        }];
        let res = run_model(&model).unwrap();
        let heads = res.stages[0].head.as_ref().unwrap();
        let at_line = |n: &&usize| (model.mesh.coords[**n][0] - 5.0).abs() < 1e-9;
        let top = model.mesh.node_sets["top"].iter().filter(at_line).map(|&n| heads[n]);
        let (lo, hi) = top
            .filter(|h| h.is_finite())
            .fold((f64::MAX, f64::MIN), |(lo, hi), h| (lo.min(h), hi.max(h)));
        hi - lo
    };
    assert!(head_jump(CadLineKind::Joint) < 1e-9);
    assert!(head_jump(CadLineKind::Pile) > 0.3);
}
