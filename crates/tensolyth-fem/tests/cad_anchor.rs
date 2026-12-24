//! Tieback anchors drawn in CAD, solved together with the wall they hold.

use std::collections::BTreeSet;
use tensolyth_cad::{transfer_model, BoltKind, CadLineKind, Drawing};
use tensolyth_core::ElemType;
use tensolyth_fem::{run_model, StageResult};
use tensolyth_model::{InitialStress, MaterialSpec, Model, Stage};

const WALL: [&str; 3] = ["wall", "wall_ifL", "wall_ifR"];

/// Wall with a pit 5 m deep in front and a tieback at mid-depth, before any stage is set up.
fn anchored_wall(pretension: f64) -> (Model, BTreeSet<i32>) {
    let mut d = Drawing::new(1.0);
    d.add_rectangle("soil", 1, 0.0, 0.0, 30.0, 14.0);
    d.add_rectangle("pit", 2, 0.0, 9.0, 8.0, 5.0);
    d.add_line("wall", vec![[8.0, 14.0], [8.0, 5.0]], CadLineKind::Pile);
    let axis = [([8.0, 12.0], [20.0, 7.0])];
    d.add_bolts("anchor", BoltKind::Tieback, 5.0, &axis).unwrap();
    let mut base = tensolyth_examples::surcharge_elastic().unwrap();
    let name = base.materials.keys().next().unwrap().clone();
    let soil = MaterialSpec::mohr_coulomb(&name, 4e4, 0.3, 5.0, 30.0, 0.0, 19.0);
    base.materials.insert(name, soil.with_rankine_apex(true));
    base.initial = InitialStress::k0_field(None, None);
    base.stages = vec![Stage::new("initial")];
    let mesh = d.remesh(ElemType::T6, Some(&base.mesh)).unwrap();
    let mut model = transfer_model(&base, mesh);
    model.bolts.get_mut("anchor").unwrap().pretension = pretension;
    model.stages.clear();
    let ground = model.mesh.regions().into_iter().filter(|&r| r != 2).collect();
    (model, ground)
}

fn stage(name: &str, structures: &[&str], active: Option<&BTreeSet<i32>>) -> Stage {
    Stage {
        active_structures: structures.iter().map(|s| s.to_string()).collect(),
        active_regions: active.cloned(),
        ..Stage::new(name)
    }
}

fn wall_head_movement(model: &Model, s: &StageResult) -> f64 {
    let at_head = |c: &[f64; 2]| (c[0] - 8.0).hypot(c[1] - 14.0) < 1e-6;
    let node = model.mesh.coords.iter().position(at_head).unwrap();
    s.u[node][0]
}

#[test]
fn grout_takes_up_the_tendon_force() {
    let (mut model, _) = anchored_wall(150.0);
    let all = [&WALL[..], &["anchor", "anchor_bond"]].concat();
    model.stages = vec![stage("wall", &WALL, None), stage("anchor", &all, None)];
    let res = run_model(&model).unwrap();
    let s = &res.stages[1];
    let tendon = s.bars["anchor"][0];
    let grout = &s.bars["anchor_bond"];
    println!("locked in {tendon:.1} of {:.1} kN/m, grout {grout:.1?}", 150.0 / 1.5);
    assert!(tendon > 0.0);
    assert!(grout[0] <= tendon * (1.0 + 1e-6));
    assert!(grout.windows(2).all(|w| w[1] < w[0]), "force must fall along the grout");
    assert!(grout.last().unwrap() < &(0.25 * tendon));
}

#[test]
fn anchor_holds_the_wall_back() {
    let (mut model, ground) = anchored_wall(150.0);
    let all = [&WALL[..], &["anchor", "anchor_bond"]].concat();
    let mut move_with = |structures: &[&str]| {
        model.stages = vec![
            stage("install", structures, None),
            stage("dig", structures, Some(&ground)),
        ];
        let res = run_model(&model).unwrap();
        let force = res.stages[1].bars.get("anchor").map(|f| f[0]);
        (wall_head_movement(&model, &res.stages[1]), force)
    };
    let (free, _) = move_with(&WALL);
    let (held, force) = move_with(&all);
    println!("head moves {free:.4} m free, {held:.4} m held by {force:?}");
    assert!(free < 0.0, "the wall should lean into the pit");
    assert!(held > 0.7 * free, "held {held}, free {free}");
}
